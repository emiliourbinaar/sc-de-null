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

from scdenull.figure import plot_null
from scdenull.load import CELLTYPE_COL, CONDITION_COL, CONTROL_LEVEL, REPO_ROOT
from scdenull.summary import fallback_triggers, summarise, summarise_positive
from scdenull.verdict import matched_recovery_180, verdict


def write_null_report(
    table: pd.DataFrame,
    out_dir: Path,
    unbalanced_range: tuple[int, int],
    positive: pd.DataFrame | None = None,
) -> str:
    """Write every output to out_dir and return the text that was written.

    table: the null and shuffle runs; positive: the positive-control runs, once
    they exist. With them the verdict applies all six steps."""
    summary = summarise(table[table["status"] == "ok"])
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

    return "\n".join(
        [summary.to_string(index=False), "", *positive_text, fallback, verdict_text]
    )


def main() -> None:
    results = REPO_ROOT / "results"
    cells = pd.read_csv(results / "cell_counts.csv")
    per_donor = cells.loc[
        (cells[CELLTYPE_COL] == "CD4 T cells") & (cells[CONDITION_COL] == CONTROL_LEVEL), "n_cells"
    ]
    table = pd.read_csv(results / "null_runs.csv")
    positive_path = results / "positive_control_runs.csv"
    positive = pd.read_csv(positive_path) if positive_path.exists() else None
    unbalanced_range = (int(per_donor.min()), int(per_donor.max()))
    print(write_null_report(table, results, unbalanced_range, positive=positive))


if __name__ == "__main__":
    main()
