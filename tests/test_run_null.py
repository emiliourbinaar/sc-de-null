"""The run loop of the null analysis, on tiny synthetic data only.

Four donors give three 2-vs-2 splits, which keeps these tests fast.
"""

import pandas as pd
import pytest
from test_de import make_counts

from scdenull.run_null import COLUMNS, null_runs
from scdenull.splits import enumerate_splits

LEVELS = [20, "all"]


@pytest.fixture(scope="module")
def data():
    return make_counts(seed=0, n_donors=4, cells_per_donor=40, n_genes=60, donor_sd=0.5)


@pytest.fixture(scope="module")
def table(data):
    rows = null_runs(
        data.counts, data.barcodes, data.donors, data.genes,
        universe=data.genes[:50], levels=LEVELS, shuffle_levels=["all"],
    )
    return pd.DataFrame(rows)


def test_one_row_per_run_with_the_registered_columns(data, table):
    assert list(table.columns) == COLUMNS
    assert (table["status"] == "ok").all()

    runs = table.groupby(["analysis", "arm", "level"]).size().to_dict()
    assert runs == {
        ("null_split", "cell_level", "20"): 3,
        ("null_split", "cell_level", "all"): 3,
        ("null_split", "pseudobulk", "20"): 3,
        ("null_split", "pseudobulk", "all"): 3,
        ("shuffle", "cell_level", "all"): 3,
    }
    assert (table["n_genes_tested"] == 50).all()

    splits = enumerate_splits(set(data.donors))
    for row in table.itertuples():
        group_a, group_b = splits[row.split_id]
        assert row.donors_a == ";".join(group_a) and row.donors_b == ";".join(group_b)
        per_donor = 20 if row.level == "20" else 40
        assert row.n_cells_a == 2 * per_donor and row.n_cells_b == 2 * per_donor
        assert row.balanced == (row.level != "all")


def test_per_gene_table_of_every_completed_run_is_handed_over(data):
    """Per-gene storage (PREREG amendment 2026-11-16): the loop passes each
    run's row and per-gene table to on_result; the rows themselves are the same
    as without it."""
    universe = data.genes[:50]
    seen = []
    rows = list(
        null_runs(
            data.counts, data.barcodes, data.donors, data.genes,
            universe=universe, levels=["all"], shuffle_levels=["all"],
            on_result=lambda row, table: seen.append((row, table)),
        )
    )
    assert len(seen) == len(rows) == 9  # 3 splits x (2 arms + shuffle)
    for (row, table), expected in zip(seen, rows):
        assert row == expected
        assert list(table.index) == universe
        assert {"pvalue", "padj", "direction"} <= set(table.columns)
        assert (table["padj"] < 0.05).sum() == row["n_significant"]
        assert table["pvalue"].isna().sum() == row["n_no_pvalue"]


def test_runs_of_the_secondary_cell_type_carry_their_own_label(data):
    """PREREG 3.9: the same loop on another cell type, without a shuffle
    control; its rows must not be confused with the primary analysis."""
    rows = list(
        null_runs(
            data.counts, data.barcodes, data.donors, data.genes, universe=data.genes[:50],
            levels=[20], shuffle_levels=[], analysis="null_split_monocytes",
        )
    )
    assert len(rows) == 6  # 3 splits x 2 arms
    assert {row["analysis"] for row in rows} == {"null_split_monocytes"}
    assert all(row["status"] == "ok" for row in rows)


def test_a_level_after_a_shuffle_level_keeps_the_null_label(data):
    """In the real run the "all" level follows 180, which has shuffle runs."""
    rows = list(
        null_runs(
            data.counts, data.barcodes, data.donors, data.genes, universe=data.genes[:50],
            levels=["all", 20], shuffle_levels=["all"],
        )
    )
    labels = [(row["analysis"], row["level"]) for row in rows]
    assert labels.count(("null_split", "all")) == 6
    assert labels.count(("shuffle", "all")) == 3
    assert labels.count(("null_split", "20")) == 6


def test_whole_analysis_is_written_with_per_gene_results(data, tmp_path):
    """What a real run does after loading: one row per run to the results table
    and every run's per-gene table to the per-gene file."""
    from scdenull.per_gene import read_per_gene
    from scdenull.run_null import NullInputs, write_null_analysis

    inputs = NullInputs(data.counts, data.barcodes, data.donors, data.genes, data.genes[:50])
    runs_path, per_gene_path = tmp_path / "runs.csv", tmp_path / "per_gene.csv.gz"
    write_null_analysis(inputs, runs_path, per_gene_path, levels=[20, "all"],
                        shuffle_levels=["all"], analysis="null_split_monocytes")

    runs = pd.read_csv(runs_path)
    assert list(runs.columns) == COLUMNS and len(runs) == 15  # 3 splits x (2 + 2 arms + shuffle)
    assert set(runs["analysis"]) == {"null_split_monocytes", "shuffle"}
    per_gene = read_per_gene(per_gene_path)
    assert len(per_gene) == 15 * 50
    called = per_gene[per_gene["padj"] < 0.05].groupby(["analysis", "arm", "level", "split_id"])
    assert called.size().sum() == runs["n_significant"].sum()


def test_a_real_run_is_logged_at_start_and_end_and_never_repeated(tmp_path):
    """Shared by every real run (null, positive control, monocytes): the log
    gets the start with the code version and the end with the run counts; an
    existing results file or a failed run stops the program."""
    from scdenull.per_gene import per_gene_writer
    from scdenull.run_null import logged_run, write_runs

    ok = dict.fromkeys(COLUMNS, 0) | {"status": "ok", "warnings": ""}
    failed = ok | {"status": "failed: RuntimeError: boom"}
    log = tmp_path / "LOG.md"

    def writing(rows, runs_path, per_gene_path):
        def run():
            with per_gene_writer(per_gene_path):
                write_runs(iter(rows), runs_path)
        return run

    runs, per_gene = tmp_path / "out" / "runs.csv", tmp_path / "out" / "per_gene" / "genes.csv.gz"
    logged_run("the test run", runs, per_gene, log, writing([ok, ok], runs, per_gene),
               details=["a detail line"])
    text = log.read_text()
    assert "started the test run" in text and "a detail line" in text and "code: commit" in text
    assert "finished" in text and "2 runs written: 2 ok, 0 failed" in text
    assert "SHA-256 of the uncompressed content" in text

    with pytest.raises(SystemExit, match="already exists"):
        logged_run("the test run", runs, per_gene, log, writing([ok], runs, per_gene))

    runs, per_gene = tmp_path / "out" / "second.csv", tmp_path / "out" / "per_gene" / "second.csv.gz"
    with pytest.raises(SystemExit, match="a run failed"):
        logged_run("a failing run", runs, per_gene, log, writing([ok, failed], runs, per_gene))
    assert "2 runs written: 1 ok, 1 failed" in log.read_text()


def test_a_failing_run_is_recorded_and_stops_the_loop(data, monkeypatch):
    """No retry and no later runs: the failure is the last row."""
    import scdenull.run_null as run_null

    def broken(*args, **kwargs):
        raise RuntimeError("did not converge")

    monkeypatch.setattr(run_null, "pseudobulk_de", broken)
    rows = list(
        null_runs(
            data.counts, data.barcodes, data.donors, data.genes,
            universe=data.genes[:50], levels=LEVELS, shuffle_levels=["all"],
        )
    )
    # Split 0: the cell-level run succeeds, then the pseudobulk run fails.
    assert [r["status"] for r in rows] == ["ok", "failed: RuntimeError: did not converge"]
    assert rows[1]["arm"] == "pseudobulk" and rows[1]["split_id"] == 0
    assert rows[1]["n_significant"] is None
    assert list(rows[1]) == COLUMNS


def test_warnings_raised_during_a_run_are_kept_in_its_row(data, monkeypatch):
    """E.g. pydeseq2 switching to a mean-based dispersion trend must not pass
    unrecorded."""
    import warnings

    import scdenull.run_null as run_null

    real = run_null.pseudobulk_de

    def noisy(*args, **kwargs):
        warnings.warn("trend fit did not converge\nsecond line", UserWarning)
        warnings.warn("trend fit did not converge\nsecond line", UserWarning)
        return real(*args, **kwargs)

    monkeypatch.setattr(run_null, "pseudobulk_de", noisy)
    rows = null_runs(
        data.counts, data.barcodes, data.donors, data.genes,
        universe=data.genes[:50], levels=[20], shuffle_levels=[],
    )
    cell_row, pseudobulk_row = next(rows), next(rows)
    assert "trend fit did not converge" not in cell_row["warnings"]
    # First line of each distinct message, once.
    assert pseudobulk_row["warnings"].count("UserWarning: trend fit did not converge") == 1
    assert "second line" not in pseudobulk_row["warnings"]
    assert pseudobulk_row["status"] == "ok"


def test_library_deprecation_notices_are_not_kept_as_run_warnings(table):
    """They say nothing about the statistics and would bury the ones that do."""
    assert not table["warnings"].str.contains("deprecated", case=False).any()
    assert not table["warnings"].str.contains("SparseEfficiencyWarning").any()


def test_results_file_is_written_row_by_row_and_never_overwritten(tmp_path):
    """Each real run happens once: an existing results file stops the program,
    and rows already produced survive a crash later in the loop."""
    from scdenull.run_null import write_runs

    def rows():
        yield dict.fromkeys(COLUMNS, 0) | {"status": "ok"}
        yield dict.fromkeys(COLUMNS, 1) | {"status": "ok"}
        raise KeyboardInterrupt  # e.g. the machine is switched off

    path = tmp_path / "null_runs.csv"
    with pytest.raises(KeyboardInterrupt):
        write_runs(rows(), path)
    saved = pd.read_csv(path)
    assert list(saved.columns) == COLUMNS and len(saved) == 2

    with pytest.raises(FileExistsError):
        write_runs(iter([]), path)
    assert len(pd.read_csv(path)) == 2  # untouched


def test_results_file_reads_back_unchanged(table, tmp_path):
    """Found in a synthetic dry run: pandas reads the text "null" as a missing
    value, which silently dropped those rows on re-reading. The label is now
    "null_split"."""
    from scdenull.run_null import write_runs

    path = tmp_path / "runs.csv"
    write_runs(iter(table.to_dict("records")), path)
    read_back = pd.read_csv(path)

    assert read_back["analysis"].notna().all()
    for column in ["analysis", "arm", "split_id", "n_significant", "n_no_pvalue", "status"]:
        assert list(read_back[column]) == list(table[column]), column
    assert list(read_back["level"].astype(str)) == list(table["level"])


def test_rerun_is_compared_with_the_first_run_run_by_run(table):
    """PREREG amendment 2026-11-16: the rerun's counts must equal the first
    run's exactly. A changed count and a missing run are both reported."""
    from scdenull.run_null import compare_runs

    same = compare_runs(table, table.copy())
    assert len(same) == len(table) and same["all_counts_match"].all()
    assert {"n_significant_first", "n_significant_rerun"} <= set(same.columns)

    changed = table.copy()
    row = changed.index[(changed["arm"] == "pseudobulk") & (changed["split_id"] == 2)][0]
    changed.loc[row, "n_no_pvalue"] += 1
    missing = changed.drop(index=changed.index[-1])
    compared = compare_runs(table, missing)

    assert len(compared) == len(table)  # the missing run is still listed
    differing = compared[~compared["all_counts_match"]]
    assert len(differing) == 2
    assert list(differing["split_id"]) == [2, table["split_id"].iloc[-1]]
    assert pd.isna(differing["n_significant_rerun"].iloc[1])


def test_gene_universe_is_the_one_percent_rule_of_prereg_3_2():
    """Kept if count > 0 in at least 1% of the cells. 200 cells: 2 cells is
    exactly 1% (kept), 1 cell is below (dropped)."""
    import numpy as np

    from scdenull.run_null import gene_universe

    counts = np.zeros((200, 4), dtype=int)
    counts[:2, 0] = 5  # detected in 2 cells
    counts[:1, 1] = 9  # detected in 1 cell
    counts[:, 2] = 1  # detected everywhere
    # column 3: never detected
    assert gene_universe(counts, ["two", "one", "every", "never"]) == ["two", "every"]


def test_real_inputs_have_the_registered_sizes():
    """Loads the real control CD4 T cells and counts cells and genes only; no
    statistical test is run. The numbers are those written in PREREG 3.2."""
    from scdenull.run_null import load_null_inputs

    inputs = load_null_inputs()
    assert inputs.counts.shape == (5560, 15706)
    assert len(inputs.barcodes) == len(inputs.donors) == 5560
    assert len(set(inputs.barcodes)) == 5560
    assert len(set(inputs.donors)) == 8
    assert len(inputs.genes) == 15706
    assert len(inputs.universe) == 6196 and "XIST" in inputs.universe


def test_log_summary_names_every_failure_and_counts_warnings():
    from scdenull.run_null import describe_runs

    ok = dict.fromkeys(COLUMNS, 0) | {"status": "ok", "warnings": ""}
    warned = ok | {"warnings": "UserWarning: trend fit did not converge"}
    failed = ok | {
        "analysis": "null_split", "arm": "pseudobulk", "level": "180", "split_id": 12,
        "status": "failed: RuntimeError: boom",
    }
    text = "\n".join(describe_runs([ok, warned, warned, failed]))

    assert "4 runs written: 3 ok, 1 failed" in text
    assert "null_split / pseudobulk / level 180 / split 12: failed: RuntimeError: boom" in text
    assert "2 runs: UserWarning: trend fit did not converge" in text


def test_rows_equal_the_same_runs_done_by_hand(data, table):
    """Split 1 at 20 cells per donor, and its shuffle run at "all", recomputed
    step by step outside the loop."""
    import numpy as np

    from scdenull.de import cell_level, pseudobulk_de
    from scdenull.pseudobulk import pseudobulk
    from scdenull.shuffle import shuffled_groups
    from scdenull.subsample import subsample

    universe = data.genes[:50]
    group_a, group_b = enumerate_splits(set(data.donors))[1]

    def row(analysis, arm, level):
        match = table[
            (table["analysis"] == analysis) & (table["arm"] == arm)
            & (table["level"] == level) & (table["split_id"] == 1)
        ]
        assert len(match) == 1
        return match.iloc[0]

    keep = subsample(data.barcodes, data.donors, 20)
    groups = np.where(np.isin(data.donors[keep], group_a), "A", "B")
    by_hand = cell_level(data.counts[keep], groups, data.genes, universe)
    assert row("null_split", "cell_level", "20")["n_significant"] == by_hand.n_significant

    sums = pseudobulk(data.counts[keep], data.donors[keep], data.genes)[universe]
    donor_group = pd.Series({d: "A" for d in group_a} | {d: "B" for d in group_b})
    by_hand = pseudobulk_de(sums, donor_group)
    found = row("null_split", "pseudobulk", "20")
    assert found["n_significant"] == by_hand.n_significant
    assert found["n_significant_native"] == by_hand.n_significant_native
    assert found["n_no_pvalue"] == by_hand.n_no_pvalue

    groups = np.where(np.isin(data.donors, group_a), "A", "B")
    shuffled = shuffled_groups(data.barcodes, groups, "all", 1)
    by_hand = cell_level(data.counts, shuffled, data.genes, universe)
    assert row("shuffle", "cell_level", "all")["n_significant"] == by_hand.n_significant
    # With donor effects present, the real split finds genes; the shuffle should not.
    assert row("null_split", "cell_level", "all")["n_significant"] > by_hand.n_significant
