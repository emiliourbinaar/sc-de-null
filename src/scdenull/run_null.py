"""Null analysis and shuffle control (PREREG.md 3.3-3.7, section 4)."""

from __future__ import annotations

import csv
import gzip
import hashlib
import platform
import subprocess
import warnings
from collections import Counter
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from datetime import datetime
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from scdenull.de import DEResult, cell_level, pseudobulk_de
from scdenull.load import (
    CELLTYPE_COL,
    CONDITION_COL,
    CONTROL_LEVEL,
    DONOR_COL,
    REPO_ROOT,
    load_kang,
)
from scdenull.per_gene import per_gene_writer
from scdenull.pseudobulk import pseudobulk
from scdenull.shuffle import shuffled_groups
from scdenull.splits import enumerate_splits
from scdenull.subsample import ALL, BALANCED_LEVELS, subsample

LEVELS = (*BALANCED_LEVELS, ALL)  # PREREG 3.4
SHUFFLE_LEVELS = (180, ALL)  # PREREG 3.7
REGISTERED_SIZES = (5560, 6196)  # control CD4 T cells, universe genes (PREREG 3.2)
RESULTS = REPO_ROOT / "results"
RUNS_PATH = RESULTS / "null_runs.csv"  # first run, 2026-11-16; never rewritten
PER_GENE_PATH = RESULTS / "per_gene" / "null_rerun.csv.gz"
LOG_PATH = REPO_ROOT / "LOG.md"

COLUMNS = [
    "analysis",  # "null_split" or "shuffle" (not "null": pandas reads that as missing)
    "arm",  # "cell_level" or "pseudobulk"
    "level",  # cells per donor: "25", "50", "100", "180" or "all"
    "balanced",  # False only for "all", the unbalanced level
    "split_id",
    "donors_a",
    "donors_b",
    "n_cells_a",
    "n_cells_b",
    "n_genes_tested",
    "n_significant",
    "n_no_pvalue",
    "n_significant_native",  # pseudobulk only: pydeseq2's own BH (sensitivity)
    "warnings",
    "status",  # "ok", or "failed: <error>"
]


@dataclass
class NullInputs:
    counts: sp.csr_matrix  # control CD4 T cells x all genes, raw counts
    barcodes: np.ndarray
    donors: np.ndarray
    genes: list[str]
    universe: list[str]


def load_null_inputs(cell_type: str = "CD4 T cells") -> NullInputs:
    """Control cells of one cell type and their gene universe (PREREG 3.1, 3.2)."""
    adata = load_kang()
    keep = (adata.obs[CONDITION_COL] == CONTROL_LEVEL) & (adata.obs[CELLTYPE_COL] == cell_type)
    cells = adata[keep.to_numpy()]
    counts = sp.csr_matrix(cells.X)
    genes = list(cells.var_names)
    return NullInputs(
        counts=counts,
        barcodes=cells.obs_names.to_numpy().astype(str),
        donors=cells.obs[DONOR_COL].to_numpy().astype(str),
        genes=genes,
        universe=gene_universe(counts, genes),
    )


def gene_universe(counts, genes: Sequence[str], min_fraction: float = 0.01) -> list[str]:
    """Genes with count > 0 in at least min_fraction of the cells (PREREG 3.2)."""
    counts = sp.csr_matrix(counts)
    n_detected = np.asarray((counts > 0).sum(axis=0)).ravel()
    keep = n_detected >= min_fraction * counts.shape[0]
    return [gene for gene, kept in zip(genes, keep) if kept]


def environment_lines() -> list[str]:
    """Code version and package versions, for LOG.md."""
    def git(*args: str) -> str:
        return subprocess.run(
            ["git", *args], cwd=REPO_ROOT, capture_output=True, text=True, check=True
        ).stdout.strip()

    uncommitted = git("status", "--porcelain")
    packages = ["numpy", "scipy", "pandas", "anndata", "scanpy", "pydeseq2", "statsmodels"]
    return [
        f"code: commit {git('rev-parse', '--short', 'HEAD')}"
        + (f", with uncommitted changes: {uncommitted.split()[1::2]}" if uncommitted else ""),
        f"python {platform.python_version()} on {platform.system()}; "
        + ", ".join(f"{name} {version(name)}" for name in packages),
    ]


def append_log(lines: Sequence[str], path: Path = LOG_PATH) -> None:
    """Append one bullet (first line) with indented continuation lines to the log."""
    with open(path, "a") as handle:
        handle.write("- " + "\n  ".join(lines) + "\n")


def logged_run(
    title: str,
    runs_path: Path,
    per_gene_path: Path,
    log_path: Path,
    run: Callable[[], object],
    details: Sequence[str] = (),
) -> None:
    """Make one set of real runs, once, with its start and end written to the log.

    run() must write runs_path (one row per run) and per_gene_path. Both must be
    new: each real run happens once. A failed run ends the program.
    """
    for path in (runs_path, per_gene_path):
        if path.exists():
            raise SystemExit(f"{path} already exists: each real run happens once.")

    def now() -> str:
        return datetime.now().astimezone().isoformat(timespec="seconds")

    append_log([f"{now()}: started {title}.", *details, *environment_lines()], log_path)
    per_gene_path.parent.mkdir(parents=True, exist_ok=True)
    outcome = "finished"
    try:
        run()
    except BaseException as error:  # also Ctrl-C: the log must say the run stopped
        outcome = f"INTERRUPTED by {type(error).__name__}: {error}"
        raise
    finally:
        written = []
        if runs_path.exists():
            with open(runs_path, newline="") as handle:
                written = list(csv.DictReader(handle))
        with gzip.open(per_gene_path, "rb") as handle:
            content_hash = hashlib.file_digest(handle, "sha256").hexdigest()
        append_log([
            f"{now()}: {outcome}. Results: `{runs_path.name}`; per-gene results: "
            f"`per_gene/{per_gene_path.name}` (SHA-256 of the uncompressed content "
            f"{content_hash}).",
            *describe_runs(written),
        ], log_path)
    if any(row["status"] != "ok" for row in written):
        raise SystemExit("a run failed; see the log. Nothing was retried.")


def write_null_analysis(
    inputs: NullInputs,
    runs_path: Path,
    per_gene_path: Path,
    levels: Sequence[int | str],
    shuffle_levels: Sequence[int | str],
    analysis: str = "null_split",
) -> list[dict]:
    """Run every split, level and arm once: one row per run to runs_path and
    every run's per-gene table to per_gene_path. Both files must be new."""
    with per_gene_writer(per_gene_path) as store:
        runs = null_runs(inputs.counts, inputs.barcodes, inputs.donors, inputs.genes,
                         inputs.universe, levels, shuffle_levels, on_result=store,
                         analysis=analysis)
        return write_runs(runs, runs_path)


def main(out: Path = RESULTS, log_path: Path = LOG_PATH) -> None:
    """Every primary null run and shuffle run on the real data, once, to
    out/null_runs.csv and out/per_gene/null_rerun.csv.gz.

    In the committed results/ directory, null_runs.csv is the first run of
    2026-11-16, made before per-gene storage existed; null_runs_rerun.csv is
    the rerun with per-gene storage (2026-11-16 amendment) and
    rerun_comparison.csv compares the two run by run. They are identical.
    """
    inputs = load_null_inputs()
    sizes = (inputs.counts.shape[0], len(inputs.universe))
    if sizes != REGISTERED_SIZES:
        raise SystemExit(f"cells and universe genes are {sizes}, registered {REGISTERED_SIZES}")
    runs_path, per_gene_path = out / "null_runs.csv", out / "per_gene" / "null_rerun.csv.gz"
    logged_run(
        f"`python -m scdenull.run_null` (PREREG 3.3-3.7): levels {list(LEVELS)}, shuffle at "
        f"{list(SHUFFLE_LEVELS)}, {sizes[0]} cells, {sizes[1]} universe genes",
        runs_path, per_gene_path, log_path,
        lambda: write_null_analysis(inputs, runs_path, per_gene_path, LEVELS, SHUFFLE_LEVELS),
    )


def describe_runs(rows: Sequence[dict]) -> list[str]:
    """Plain-text lines for LOG.md: how many runs, every failure, every warning."""
    failed = [row for row in rows if row["status"] != "ok"]
    lines = [f"{len(rows)} runs written: {len(rows) - len(failed)} ok, {len(failed)} failed"]
    for row in failed:
        lines.append(
            f"{row['analysis']} / {row['arm']} / level {row['level']} / "
            f"split {row['split_id']}: {row['status']}"
        )
    messages = Counter(
        message for row in rows if row["warnings"] for message in row["warnings"].split(" | ")
    )
    for message, n_runs in messages.items():
        lines.append(f"{n_runs} runs: {message}")
    return lines


def compare_runs(first: pd.DataFrame, rerun: pd.DataFrame) -> pd.DataFrame:
    """One row per run, with every column of the first run and of the rerun side
    by side and all_counts_match: True only if the run exists in both tables and
    every column is equal (PREREG amendment 2026-11-16)."""
    keys = ["analysis", "arm", "level", "split_id"]
    values = [column for column in COLUMNS if column not in keys]

    def prepared(table: pd.DataFrame) -> pd.DataFrame:
        return table[COLUMNS].assign(level=table["level"].astype(str))

    merged = prepared(first).assign(order=range(len(first))).merge(
        prepared(rerun), on=keys, how="outer", suffixes=("_first", "_rerun")
    )
    merged = merged.sort_values("order", na_position="last").drop(columns="order")
    match = pd.Series(True, index=merged.index)
    for column in values:
        a, b = merged[f"{column}_first"], merged[f"{column}_rerun"]
        match &= (a == b) | (a.isna() & b.isna())
    merged["all_counts_match"] = match
    return merged.reset_index(drop=True)


def write_runs(rows: Iterator[dict], path: Path, columns: Sequence[str] = COLUMNS) -> list[dict]:
    """Write rows to a new CSV as they are produced and return them.

    The file must not exist: each real run happens once. Every row is flushed
    to disk when produced, so completed runs survive a later crash.
    """
    written = []
    with open(path, "x", newline="") as handle:  # "x": fail if the file exists
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
            handle.flush()
            written.append(row)
    return written


def run_once(row: dict, test: Callable[[], DEResult]) -> DEResult | None:
    """Run one test once and record its outcome in row, which arrives holding
    the run's description. A failure is recorded in the row, never retried, and
    gives None; a completed run gives its result."""
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = test()
    except Exception as error:
        row["status"] = f"failed: {type(error).__name__}: {error}"
        return None
    # First line of each distinct warning, in order of appearance.
    # Deprecation notices from libraries are not about the statistics.
    notices = (DeprecationWarning, PendingDeprecationWarning, FutureWarning)
    messages = [
        f"{w.category.__name__}: {str(w.message).splitlines()[0]}"
        for w in caught
        if not issubclass(w.category, notices)
    ]
    row["warnings"] = " | ".join(dict.fromkeys(messages))
    row["n_genes_tested"] = result.n_tested
    row["n_significant"] = result.n_significant
    row["n_no_pvalue"] = result.n_no_pvalue
    row["n_significant_native"] = result.n_significant_native
    return result


def null_runs(
    counts,
    barcodes: np.ndarray,
    donors: np.ndarray,
    genes: Sequence[str],
    universe: Sequence[str],
    levels: Sequence[int | str],
    shuffle_levels: Sequence[int | str],
    on_result: Callable[[dict, pd.DataFrame], None] | None = None,
    analysis: str = "null_split",
) -> Iterator[dict]:
    """Yield one result row per run.

    counts: cells x genes raw counts of the cells under study (all genes);
    barcodes, donors: per cell. For every level the cells are subsampled once
    and reused for all splits and both arms. At the levels in shuffle_levels the
    cell-level arm is also run on labels shuffled across cells. on_result, if
    given, receives each completed run's row and its per-gene table.
    """
    counts = sp.csr_matrix(counts)
    barcodes, donors = np.asarray(barcodes), np.asarray(donors)
    genes, universe = list(genes), list(universe)
    splits = enumerate_splits(set(donors))

    for level in levels:
        keep = subsample(barcodes, donors, level)
        level_counts, level_barcodes, level_donors = counts[keep], barcodes[keep], donors[keep]
        donor_counts = pseudobulk(level_counts, level_donors, genes)[universe]

        def run(analysis: str, arm: str, split_id: int, groups: np.ndarray, test) -> dict:
            """Run one test once and describe it as a row. A failure is recorded
            in the row, never retried."""
            group_a, group_b = splits[split_id]
            row = {
                "analysis": analysis,
                "arm": arm,
                "level": str(level),
                "balanced": level != ALL,
                "split_id": split_id,
                "donors_a": ";".join(group_a),
                "donors_b": ";".join(group_b),
                "n_cells_a": int((groups == "A").sum()),
                "n_cells_b": int((groups == "B").sum()),
                "n_genes_tested": None,
                "n_significant": None,
                "n_no_pvalue": None,
                "n_significant_native": None,
                "warnings": "",
                "status": "ok",
            }
            result = run_once(row, test)
            if result is not None and on_result is not None:
                on_result(row, result.table)
            return row

        planned = []
        for split_id, (group_a, group_b) in enumerate(splits):
            groups = np.where(np.isin(level_donors, group_a), "A", "B")
            donor_group = pd.Series({d: "A" if d in group_a else "B" for d in group_a + group_b})
            planned.append((analysis, "cell_level", split_id, groups,
                            lambda g=groups: cell_level(level_counts, g, genes, universe)))
            planned.append((analysis, "pseudobulk", split_id, groups,
                            lambda dg=donor_group: pseudobulk_de(donor_counts, dg)))
        if level in shuffle_levels:
            for split_id, (group_a, _) in enumerate(splits):
                groups = np.where(np.isin(level_donors, group_a), "A", "B")
                shuffled = shuffled_groups(level_barcodes, groups, level, split_id)
                planned.append(("shuffle", "cell_level", split_id, shuffled,
                                lambda g=shuffled: cell_level(level_counts, g, genes, universe)))

        for label, arm, split_id, groups, test in planned:  # not "analysis": the parameter
            row = run(label, arm, split_id, groups, test)
            yield row
            if row["status"] != "ok":
                return  # stop: nothing is run after a failure


if __name__ == "__main__":
    main()
