"""The positive control (PREREG.md 3.8), on tiny synthetic data only.

Four donors give three 2-vs-2 splits. Every donor has control and stimulated
cells; genes 0-9 are planted four times higher in stimulated cells.
"""

from dataclasses import dataclass

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from scdenull.positive_control import POSITIVE_COLUMNS, matched_runs
from scdenull.splits import enumerate_splits

N_GENES = 60
PLANTED = [f"gene{i:03d}" for i in range(10)]
# 12 genes in the set, 11 of them in the file, 10 in the tested universe.
GENE_SET = [*PLANTED, "gene055", "NOT_IN_THE_FILE"]


@dataclass
class TwoConditions:
    counts: sp.csr_matrix
    barcodes: np.ndarray
    donors: np.ndarray
    conditions: np.ndarray  # "ctrl" or "stim" per cell
    genes: list[str]
    universe: list[str]


@pytest.fixture(scope="module")
def data():
    rng = np.random.default_rng(0)
    donor_ids = [f"d{i}" for i in range(4)]
    base = np.exp(rng.uniform(np.log(0.2), np.log(20), N_GENES))
    donor_effect = np.exp(rng.normal(0, 0.3, (4, N_GENES)))
    stim_effect = np.ones(N_GENES)
    stim_effect[:10] = 4.0
    blocks, donors, conditions = [], [], []
    for condition, n_cells, effect in [("ctrl", 40, np.ones(N_GENES)), ("stim", 45, stim_effect)]:
        for i, donor in enumerate(donor_ids):
            cell_size = rng.lognormal(0, 0.3, n_cells)
            blocks.append(rng.poisson(base * donor_effect[i] * effect * cell_size[:, None]))
            donors += [donor] * n_cells
            conditions += [condition] * n_cells
    genes = [f"gene{i:03d}" for i in range(N_GENES)]
    return TwoConditions(
        counts=sp.csr_matrix(np.vstack(blocks)),
        barcodes=np.array([f"cell{i:05d}" for i in range(len(donors))]),
        donors=np.array(donors),
        conditions=np.array(conditions),
        genes=genes,
        universe=genes[:50],
    )


def test_whole_positive_control_is_written_with_per_gene_results(data, tmp_path):
    """Matched runs, then paired runs, to one results table and one per-gene
    file; the stored per-gene results reproduce every row's counts."""
    from scdenull.per_gene import read_per_gene
    from scdenull.positive_control import run_positive_control

    runs_path, per_gene_path = tmp_path / "runs.csv", tmp_path / "per_gene.csv.gz"
    run_positive_control(
        data, GENE_SET, runs_path, per_gene_path, matched_levels=[20], paired_levels=["all"]
    )
    runs = pd.read_csv(runs_path)
    assert list(runs.columns) == POSITIVE_COLUMNS
    assert list(runs["analysis"]) == ["positive_matched"] * 6 + ["positive_paired"] * 2
    assert (runs["status"] == "ok").all()

    per_gene = read_per_gene(per_gene_path)
    assert len(per_gene) == 8 * 50
    matched = per_gene[per_gene["analysis"] == "positive_matched"]
    for row in runs[runs["analysis"] == "positive_matched"].itertuples():
        stored = matched[(matched["arm"] == row.arm) & (matched["split_id"] == int(row.split_id))]
        assert len(stored) == 50
        assert (stored["padj"] < 0.05).sum() == row.n_significant
        in_set = stored[stored["gene"].isin(GENE_SET)]
        up_in_stim = (in_set["padj"] < 0.05) & (in_set["direction"] == "B")
        assert up_in_stim.sum() == row.n_recovered
    paired = per_gene[per_gene["analysis"] == "positive_paired"]
    assert len(paired) == 100 and paired["split_id"].isna().all()  # no split

    with pytest.raises(FileExistsError):  # each real run happens once
        run_positive_control(data, GENE_SET, runs_path, tmp_path / "other.csv.gz")


def test_real_run_writes_next_to_the_null_results():
    """The per-gene file goes to the git-ignored results/per_gene directory."""
    from scdenull import positive_control, run_null

    assert positive_control.RUNS_PATH == run_null.RUNS_PATH.with_name("positive_control_runs.csv")
    assert positive_control.PER_GENE_PATH == run_null.PER_GENE_PATH.with_name(
        "positive_control.csv.gz"
    )


def test_real_inputs_have_the_registered_sizes():
    """Loads the real control and stimulated CD4 T cells and counts cells and
    genes only; no statistical test is run. Numbers as written in PREREG 3.8."""
    from scdenull.positive_control import REGISTERED_SIZES, load_positive_inputs

    inputs = load_positive_inputs()
    # What the real run checks before it starts.
    assert (inputs.counts.shape[0], len(inputs.universe)) == REGISTERED_SIZES == (11238, 6151)
    assert inputs.counts.shape == (11238, 15706)
    assert len(set(inputs.barcodes)) == len(inputs.barcodes) == 11238
    assert len(set(inputs.donors)) == 8
    assert (inputs.conditions == "ctrl").sum() == 5560
    assert set(inputs.conditions) == {"ctrl", "stim"}
    assert len(inputs.universe) == 6151
    # The smallest donor has 199 stimulated CD4 T cells, so 180 is available.
    stim_per_donor = pd.Series(inputs.donors[inputs.conditions == "stim"]).value_counts()
    assert stim_per_donor.min() == 199


def test_paired_runs_use_every_donor_in_both_conditions(data):
    """Secondary analysis: all donors, stimulated vs control. Pseudobulk has one
    sample per donor and condition and the donor in the design; the cell-level
    test cannot use the pairing. The "all" level is recomputed by hand."""
    from scdenull.de import cell_level, pseudobulk_de
    from scdenull.positive_control import paired_runs
    from scdenull.pseudobulk import pseudobulk

    table = pd.DataFrame(
        paired_runs(
            data.counts, data.barcodes, data.donors, data.conditions, data.genes,
            data.universe, GENE_SET, levels=[20, "all"],
        )
    )
    assert list(table.columns) == POSITIVE_COLUMNS
    assert list(table["arm"]) == ["cell_level", "pseudobulk"] * 2
    assert list(table["level"]) == ["20", "20", "all", "all"]
    assert (table["analysis"] == "positive_paired").all() and (table["status"] == "ok").all()
    assert table["split_id"].isna().all()  # no split: every donor is in both groups
    assert (table["donors_a"] == "d0;d1;d2;d3").all() and (table["donors_b"] == "d0;d1;d2;d3").all()
    assert list(table["n_cells_a"]) == [80, 80, 160, 160]  # control cells
    assert list(table["n_cells_b"]) == [80, 80, 180, 180]  # stimulated cells
    assert list(table["balanced"]) == [True, True, False, False]
    assert (table["n_set_in_universe"] == 10).all()

    def recovered(result):
        genes = result.table.loc[PLANTED]
        return int(((genes["padj"] < 0.05) & (genes["direction"] == "B")).sum())

    groups = np.where(data.conditions == "ctrl", "A", "B")
    by_hand = cell_level(data.counts, groups, data.genes, data.universe)
    row = table[(table["arm"] == "cell_level") & (table["level"] == "all")].iloc[0]
    assert row["n_significant"] == by_hand.n_significant
    assert row["n_recovered"] == recovered(by_hand) == 10

    samples = np.char.add(np.char.add(data.donors, "_"), data.conditions)
    sums = pseudobulk(data.counts, samples, data.genes)[data.universe]
    group = pd.Series(["A" if s.endswith("ctrl") else "B" for s in sums.index], index=sums.index)
    replicate = pd.Series([s.split("_")[0] for s in sums.index], index=sums.index)
    by_hand = pseudobulk_de(sums, group, replicate=replicate)
    row = table[(table["arm"] == "pseudobulk") & (table["level"] == "all")].iloc[0]
    assert row["n_significant"] == by_hand.n_significant
    assert row["n_recovered"] == recovered(by_hand) == 10


def test_matched_runs_compare_group_a_control_with_group_b_stimulated(data):
    """One split and level recomputed by hand: control cells of group A's donors
    against stimulated cells of group B's donors, 20 cells per donor."""
    from scdenull.de import cell_level, pseudobulk_de
    from scdenull.pseudobulk import pseudobulk
    from scdenull.subsample import subsample

    table = pd.DataFrame(
        matched_runs(
            data.counts, data.barcodes, data.donors, data.conditions, data.genes,
            data.universe, GENE_SET, levels=[20],
        )
    )
    assert list(table.columns) == POSITIVE_COLUMNS
    assert len(table) == 6 and (table["status"] == "ok").all()  # 3 splits x 2 arms
    assert (table["analysis"] == "positive_matched").all()
    assert (table["n_cells_a"] == 40).all() and (table["n_cells_b"] == 40).all()
    assert (table["n_genes_tested"] == 50).all()
    assert (table["n_set"] == 12).all()
    assert (table["n_set_in_file"] == 11).all()
    assert (table["n_set_in_universe"] == 10).all()

    group_a, group_b = enumerate_splits(set(data.donors))[1]
    is_ctrl = data.conditions == "ctrl"
    keep = np.zeros(len(data.barcodes), dtype=bool)
    for condition_cells, group in [(is_ctrl, group_a), (~is_ctrl, group_b)]:
        chosen = subsample(data.barcodes[condition_cells], data.donors[condition_cells], 20)
        selected = np.flatnonzero(condition_cells)[chosen]
        keep[selected[np.isin(data.donors[selected], group)]] = True
    assert keep.sum() == 80 and set(data.conditions[keep & np.isin(data.donors, group_b)]) == {"stim"}
    groups = np.where(is_ctrl[keep], "A", "B")

    def recovered(result):
        genes = result.table.loc[PLANTED]
        return int(((genes["padj"] < 0.05) & (genes["direction"] == "B")).sum())

    by_hand = cell_level(data.counts[keep], groups, data.genes, data.universe)
    row = table[(table["arm"] == "cell_level") & (table["split_id"] == 1)].iloc[0]
    assert row["n_significant"] == by_hand.n_significant
    assert row["n_recovered"] == recovered(by_hand) == 10

    sums = pseudobulk(data.counts[keep], data.donors[keep], data.genes)[data.universe]
    donor_group = pd.Series({d: "A" for d in group_a} | {d: "B" for d in group_b})
    by_hand = pseudobulk_de(sums, donor_group)
    row = table[(table["arm"] == "pseudobulk") & (table["split_id"] == 1)].iloc[0]
    assert row["n_significant"] == by_hand.n_significant
    assert row["n_no_pvalue"] == by_hand.n_no_pvalue
    assert row["n_recovered"] == recovered(by_hand)
    assert row["donors_a"] == ";".join(group_a) and row["donors_b"] == ";".join(group_b)
