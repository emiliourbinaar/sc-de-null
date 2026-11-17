"""Write the summary, fallback check, verdict and figure for the null analysis.

Usage: uv run python -m scdenull.report
Reads results/null_runs.csv and, once it exists,
results/positive_control_runs.csv; writes results/null_summary.csv,
results/fallback_check.txt, results/verdict.txt,
results/figures/null_false_discoveries.png and, with the positive control,
results/positive_control_summary.csv.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from scdenull.figure import plot_null, plot_positive
from scdenull.load import CELLTYPE_COL, CONDITION_COL, CONTROL_LEVEL, REPO_ROOT
from scdenull.summary import fallback_triggers, summarise, summarise_positive
from scdenull.verdict import matched_recovery_180, verdict


def write_null_report(
    table: pd.DataFrame,
    out_dir: Path,
    unbalanced_range: tuple[int, int],
    positive: pd.DataFrame | None = None,
    monocytes: pd.DataFrame | None = None,
) -> str:
    """Write every output to out_dir and return the text that was written.

    table: the null and shuffle runs; positive: the positive-control runs, once
    they exist. With them the verdict applies all six steps. monocytes: the
    runs of the secondary analysis (PREREG 3.9), which are added to the summary
    table and to nothing else."""
    summarised = table if monocytes is None else pd.concat([table, monocytes])
    summary = summarise(summarised[summarised["status"] == "ok"])
    summary.to_csv(out_dir / "null_summary.csv", index=False)

    check = fallback_triggers(table)
    yes_no = {True: "YES", False: "no"}
    fallback = "\n".join([
        "Fallback triggers of PREREG 3.6, checked on results/null_runs.csv",
        "(a) pydeseq2 cannot be installed or imported: no (it produced the pseudobulk runs)",
        f"(b) pydeseq2 raised an exception in a primary run: "
        f"{yes_no[check.exception_in_primary_run]}",
        f"(c) no p-value for more than 10% of the gene universe in a primary run at 100, 180 "
        f"or all: {yes_no[check.too_many_without_pvalue]} (largest share in any such run: "
        f"{check.worst_fraction_without_pvalue:.2%})",
        f"Fallback triggered: {yes_no[check.fired]}",
    ]) + "\n"
    (out_dir / "fallback_check.txt").write_text(fallback)

    # Without the positive control, step 5 is reported as pending.
    recovery, positive_text, sources = None, [], "results/null_runs.csv"
    if positive is not None:
        positive_summary = summarise_positive(positive[positive["status"] == "ok"])
        positive_summary.to_csv(out_dir / "positive_control_summary.csv", index=False)
        positive_text = [positive_summary.to_string(index=False), ""]
        recovery = matched_recovery_180(positive)
        sources += " and results/positive_control_runs.csv"
    outcome = verdict(table, matched_recovery_180=recovery)
    verdict_text = "\n".join([
        f"PREREG section 7, verdict level 180 cells per donor, applied to {sources}",
        *outcome.lines,
        "No step matched; step 5 is pending. Verdict: Pending." if outcome.label == "Pending"
        else f"Matched: step {outcome.step}. Verdict: {outcome.label}.",
    ]) + "\n"
    (out_dir / "verdict.txt").write_text(verdict_text)

    (out_dir / "figures").mkdir(exist_ok=True)
    plot_null(table, out_dir / "figures" / "null_false_discoveries.png", unbalanced_range)
    if positive is not None:
        plot_positive(positive, out_dir / "figures" / "positive_control_recovery.png")

    return "\n".join(
        [summary.to_string(index=False), "", *positive_text, fallback, verdict_text]
    )


def main(results: Path = REPO_ROOT / "results") -> None:
    """Read the run tables in `results` and write every summary there."""
    cells = pd.read_csv(results / "cell_counts.csv")
    per_donor = cells.loc[
        (cells[CELLTYPE_COL] == "CD4 T cells") & (cells[CONDITION_COL] == CONTROL_LEVEL), "n_cells"
    ]

    def runs(name: str) -> pd.DataFrame | None:
        return pd.read_csv(results / name) if (results / name).exists() else None

    unbalanced_range = (int(per_donor.min()), int(per_donor.max()))
    print(write_null_report(
        runs("null_runs.csv"), results, unbalanced_range,
        positive=runs("positive_control_runs.csv"), monocytes=runs("monocyte_runs.csv"),
    ))


if __name__ == "__main__":
    main()
