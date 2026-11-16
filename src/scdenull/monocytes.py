"""Secondary analysis (PREREG.md 3.9): the null analysis on control CD14+
monocytes. Same splits, seed, arms and settings as for CD4 T cells; no shuffle
control and no positive control for this cell type.

Usage: uv run python -m scdenull.monocytes
"""

from __future__ import annotations

from pathlib import Path

from scdenull.run_null import (
    LOG_PATH,
    RESULTS,
    load_null_inputs,
    logged_run,
    write_null_analysis,
)
from scdenull.subsample import ALL

CELL_TYPE = "CD14+ Monocytes"
LEVELS = (25, 50, 100, ALL)  # "all" is unbalanced: 126 to 859 cells per donor
SHUFFLE_LEVELS = ()
ANALYSIS = "null_split_monocytes"
REGISTERED_SIZES = (2932, 6484)  # control CD14+ monocytes, universe genes (PREREG 3.9)


def main(out: Path = RESULTS, log_path: Path = LOG_PATH) -> None:
    """Every monocyte run on the real data, once, to out/monocyte_runs.csv and
    out/per_gene/monocytes.csv.gz."""
    inputs = load_null_inputs(CELL_TYPE)
    sizes = (inputs.counts.shape[0], len(inputs.universe))
    if sizes != REGISTERED_SIZES:
        raise SystemExit(f"cells and universe genes are {sizes}, registered {REGISTERED_SIZES}")
    runs_path, per_gene_path = out / "monocyte_runs.csv", out / "per_gene" / "monocytes.csv.gz"
    logged_run(
        f"`python -m scdenull.monocytes` (PREREG 3.9): control {CELL_TYPE}, levels "
        f"{list(LEVELS)}, no shuffle control, {sizes[0]} cells, {sizes[1]} universe genes",
        runs_path, per_gene_path, log_path,
        lambda: write_null_analysis(
            inputs, runs_path, per_gene_path, LEVELS, SHUFFLE_LEVELS, analysis=ANALYSIS
        ),
    )


if __name__ == "__main__":
    main()
