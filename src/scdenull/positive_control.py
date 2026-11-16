"""Positive control (PREREG.md 3.8): stimulated vs control CD4 T cells.

Group coding in every run here: "A" = control cells, "B" = stimulated cells.
Direction "B" in the per-gene output therefore means higher in stimulated cells.
"""

from __future__ import annotations

import csv
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from scdenull.de import ALPHA, cell_level, pseudobulk_de
from scdenull.geneset import GENE_SET, GMT_SHA256, GMT_URL, MSIGDB_VERSION, hallmark_ifn_alpha
from scdenull.load import (
    CELLTYPE_COL,
    CONDITION_COL,
    CONTROL_LEVEL,
    DONOR_COL,
    REPO_ROOT,
    load_kang,
    sha256,
)
from scdenull.per_gene import per_gene_writer
from scdenull.pseudobulk import pseudobulk
from scdenull.run_null import (
    COLUMNS,
    append_log,
    describe_runs,
    environment_lines,
    gene_universe,
    run_once,
    write_runs,
)
from scdenull.splits import enumerate_splits
from scdenull.subsample import ALL, subsample

MATCHED = "positive_matched"
PAIRED = "positive_paired"
MATCHED_LEVELS = (25, 180)
PAIRED_LEVELS = (180, ALL)
REGISTERED_SIZES = (11238, 6151)  # ctrl + stim CD4 T cells, universe genes (PREREG 3.8)
RUNS_PATH = REPO_ROOT / "results" / "positive_control_runs.csv"
PER_GENE_PATH = REPO_ROOT / "results" / "per_gene" / "positive_control.csv.gz"
STIM_GROUP = "B"
RECOVERY_COLUMNS = ["n_set", "n_set_in_file", "n_set_in_universe", "n_recovered"]
POSITIVE_COLUMNS = [*COLUMNS[:-2], *RECOVERY_COLUMNS, *COLUMNS[-2:]]  # warnings, status last


@dataclass
class PositiveInputs:
    counts: sp.csr_matrix  # control and stimulated cells x all genes, raw counts
    barcodes: np.ndarray
    donors: np.ndarray
    conditions: np.ndarray  # "ctrl" or "stim" per cell
    genes: list[str]
    universe: list[str]


def load_positive_inputs(cell_type: str = "CD4 T cells") -> PositiveInputs:
    """Control and stimulated cells of one cell type, with the gene universe of
    PREREG 3.8: the 1% rule evaluated on these cells."""
    adata = load_kang()
    cells = adata[(adata.obs[CELLTYPE_COL] == cell_type).to_numpy()]
    counts = sp.csr_matrix(cells.X)
    genes = list(cells.var_names)
    return PositiveInputs(
        counts=counts,
        barcodes=cells.obs_names.to_numpy().astype(str),
        donors=cells.obs[DONOR_COL].to_numpy().astype(str),
        conditions=cells.obs[CONDITION_COL].to_numpy().astype(str),
        genes=genes,
        universe=gene_universe(counts, genes),
    )


def matched_runs(
    counts,
    barcodes: np.ndarray,
    donors: np.ndarray,
    conditions: np.ndarray,
    genes: Sequence[str],
    universe: Sequence[str],
    gene_set: Sequence[str],
    levels: Sequence[int | str],
    on_result: Callable[[dict, pd.DataFrame], None] | None = None,
) -> Iterator[dict]:
    """Yield one row per run of the matched design: for every split, group A's
    control cells against group B's stimulated cells, 4 vs 4 different donors,
    unpaired, both arms with the settings of the null analysis.

    counts: cells x genes raw counts of control and stimulated cells (all
    genes). Each donor's control cells and stimulated cells are subsampled
    separately with the nested scheme of PREREG 3.4.
    """
    counts = sp.csr_matrix(counts)
    barcodes, donors = np.asarray(barcodes), np.asarray(donors)
    genes, universe = list(genes), list(universe)
    is_ctrl = np.asarray(conditions) == CONTROL_LEVEL
    splits = enumerate_splits(set(donors))
    denominators = {
        "n_set": len(gene_set),
        "n_set_in_file": sum(gene in set(genes) for gene in gene_set),
        "n_set_in_universe": sum(gene in set(universe) for gene in gene_set),
    }

    def at_level(condition_cells: np.ndarray, level: int | str) -> np.ndarray:
        """Mask over all cells: this condition's cells kept at this level."""
        index = np.flatnonzero(condition_cells)
        keep = np.zeros(len(barcodes), dtype=bool)
        keep[index[subsample(barcodes[index], donors[index], level)]] = True
        return keep

    for level in levels:
        ctrl_keep, stim_keep = at_level(is_ctrl, level), at_level(~is_ctrl, level)
        ctrl_sums = pseudobulk(counts[ctrl_keep], donors[ctrl_keep], genes)[universe]
        stim_sums = pseudobulk(counts[stim_keep], donors[stim_keep], genes)[universe]

        for split_id, (group_a, group_b) in enumerate(splits):
            cells = (ctrl_keep & np.isin(donors, group_a)) | (stim_keep & np.isin(donors, group_b))
            groups = np.where(is_ctrl[cells], "A", STIM_GROUP)
            donor_counts = pd.concat(
                [ctrl_sums.loc[list(group_a)], stim_sums.loc[list(group_b)]]
            ).sort_index()
            donor_group = pd.Series({d: "A" for d in group_a} | {d: STIM_GROUP for d in group_b})
            tests = {
                "cell_level": lambda: cell_level(counts[cells], groups, genes, universe),
                "pseudobulk": lambda: pseudobulk_de(donor_counts, donor_group),
            }
            for arm, test in tests.items():
                row = dict.fromkeys(POSITIVE_COLUMNS) | denominators | {
                    "analysis": MATCHED,
                    "arm": arm,
                    "level": str(level),
                    "balanced": level != ALL,
                    "split_id": split_id,
                    "donors_a": ";".join(group_a),
                    "donors_b": ";".join(group_b),
                    "n_cells_a": int((groups == "A").sum()),
                    "n_cells_b": int((groups == STIM_GROUP).sum()),
                    "warnings": "",
                    "status": "ok",
                }
                result = run_once(row, test)
                if result is not None:
                    row["n_recovered"] = n_recovered(result.table, gene_set)
                    if on_result is not None:
                        on_result(row, result.table)
                yield row
                if row["status"] != "ok":
                    return  # stop: nothing is run after a failure


def paired_runs(
    counts,
    barcodes: np.ndarray,
    donors: np.ndarray,
    conditions: np.ndarray,
    genes: Sequence[str],
    universe: Sequence[str],
    gene_set: Sequence[str],
    levels: Sequence[int | str],
    on_result: Callable[[dict, pd.DataFrame], None] | None = None,
) -> Iterator[dict]:
    """Yield one row per run of the secondary, descriptive design: all donors,
    stimulated vs control. Pseudobulk sums counts per donor and condition and
    puts the donor in the design (paired); the cell-level test ignores the
    pairing. There is no split, so split_id is empty."""
    counts = sp.csr_matrix(counts)
    barcodes, donors = np.asarray(barcodes), np.asarray(donors).astype(str)
    genes, universe = list(genes), list(universe)
    is_ctrl = np.asarray(conditions) == CONTROL_LEVEL
    all_donors = ";".join(sorted(set(donors)))

    for level in levels:
        keep = np.zeros(len(barcodes), dtype=bool)
        for condition_cells in (is_ctrl, ~is_ctrl):
            index = np.flatnonzero(condition_cells)
            keep[index[subsample(barcodes[index], donors[index], level)]] = True
        level_counts = counts[keep]
        groups = np.where(is_ctrl[keep], "A", STIM_GROUP)
        samples = np.char.add(np.char.add(donors[keep], "_"), groups)
        sample_counts = pseudobulk(level_counts, samples, genes)[universe]
        sample_group = pd.Series(
            [name.rsplit("_", 1)[1] for name in sample_counts.index], index=sample_counts.index
        )
        replicate = pd.Series(
            [name.rsplit("_", 1)[0] for name in sample_counts.index], index=sample_counts.index
        )
        tests = {
            "cell_level": lambda: cell_level(level_counts, groups, genes, universe),
            "pseudobulk": lambda: pseudobulk_de(sample_counts, sample_group, replicate=replicate),
        }
        for arm, test in tests.items():
            row = dict.fromkeys(POSITIVE_COLUMNS) | {
                "analysis": PAIRED,
                "arm": arm,
                "level": str(level),
                "balanced": level != ALL,
                "donors_a": all_donors,
                "donors_b": all_donors,
                "n_cells_a": int((groups == "A").sum()),
                "n_cells_b": int((groups == STIM_GROUP).sum()),
                "n_set": len(gene_set),
                "n_set_in_file": sum(gene in set(genes) for gene in gene_set),
                "n_set_in_universe": sum(gene in set(universe) for gene in gene_set),
                "warnings": "",
                "status": "ok",
            }
            result = run_once(row, test)
            if result is not None:
                row["n_recovered"] = n_recovered(result.table, gene_set)
                if on_result is not None:
                    on_result(row, result.table)
            yield row
            if row["status"] != "ok":
                return  # stop: nothing is run after a failure


def run_positive_control(
    inputs: PositiveInputs,
    gene_set: Sequence[str],
    runs_path: Path,
    per_gene_path: Path,
    matched_levels: Sequence[int | str] = MATCHED_LEVELS,
    paired_levels: Sequence[int | str] = PAIRED_LEVELS,
) -> list[dict]:
    """Run the matched design, then the paired design, once: one row per run to
    runs_path and every run's per-gene table to per_gene_path. Both files must
    be new. Nothing is run after a failed run."""
    arguments = (inputs.counts, inputs.barcodes, inputs.donors, inputs.conditions,
                 inputs.genes, inputs.universe, gene_set)

    def all_runs(store) -> Iterator[dict]:
        failed = False
        for row in matched_runs(*arguments, matched_levels, on_result=store):
            failed = failed or row["status"] != "ok"
            yield row
        if not failed:
            yield from paired_runs(*arguments, paired_levels, on_result=store)

    if runs_path.exists():
        raise FileExistsError(f"{runs_path} already exists: each real run happens once.")
    with per_gene_writer(per_gene_path) as store:
        return write_runs(all_runs(store), runs_path, POSITIVE_COLUMNS)


def main() -> None:
    """Every positive-control run on the real data, once."""
    for path in (RUNS_PATH, PER_GENE_PATH):
        if path.exists():
            raise SystemExit(f"{path} already exists: each real run happens once.")
    inputs = load_positive_inputs()
    sizes = (inputs.counts.shape[0], len(inputs.universe))
    if sizes != REGISTERED_SIZES:
        raise SystemExit(f"cells and universe genes are {sizes}, registered {REGISTERED_SIZES}")
    gene_set = hallmark_ifn_alpha()

    def now() -> str:
        return datetime.now().astimezone().isoformat(timespec="seconds")

    append_log([
        f"{now()}: started `python -m scdenull.positive_control` (PREREG 3.8): matched design "
        f"at {list(MATCHED_LEVELS)}, then paired design at {list(PAIRED_LEVELS)}; {sizes[0]} "
        f"control and stimulated cells, {sizes[1]} universe genes.",
        f"gene set: {GENE_SET}, MSigDB {MSIGDB_VERSION}, from {GMT_URL} (SHA-256 {GMT_SHA256}): "
        f"{len(gene_set)} genes, {sum(g in set(inputs.genes) for g in gene_set)} in the file, "
        f"{sum(g in set(inputs.universe) for g in gene_set)} in the tested universe.",
        *environment_lines(),
    ])
    outcome = "finished"
    PER_GENE_PATH.parent.mkdir(exist_ok=True)
    try:
        run_positive_control(inputs, gene_set, RUNS_PATH, PER_GENE_PATH)
    except BaseException as error:  # also Ctrl-C: the log must say the run stopped
        outcome = f"INTERRUPTED by {type(error).__name__}: {error}"
        raise
    finally:
        with open(RUNS_PATH, newline="") as handle:
            written = list(csv.DictReader(handle))
        append_log([
            f"{now()}: {outcome}. Results: `results/positive_control_runs.csv`; per-gene "
            f"results: `results/per_gene/positive_control.csv.gz` "
            f"(SHA-256 {sha256(PER_GENE_PATH)}).",
            *describe_runs(written),
        ])
    if any(row["status"] != "ok" for row in written):
        raise SystemExit("a run failed; see LOG.md. Nothing was retried.")


def n_recovered(table: pd.DataFrame, gene_set: Sequence[str]) -> int:
    """Gene-set genes in the tested universe with BH-adjusted p < 0.05 and
    higher expression in stimulated cells (PREREG 3.8, "Recovery")."""
    tested = table.loc[[gene for gene in gene_set if gene in table.index]]
    return int(((tested["padj"] < ALPHA) & (tested["direction"] == STIM_GROUP)).sum())


if __name__ == "__main__":
    main()
