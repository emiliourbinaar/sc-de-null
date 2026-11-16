"""Writing the Gate D outputs from a results table (a hand-made one here)."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
from test_figure import fake_table

from scdenull.report import write_null_report


def test_report_writes_summary_fallback_check_verdict_and_figure(tmp_path):
    table = fake_table()
    table["n_no_pvalue"] = 0
    table["n_significant_native"] = np.nan

    def set_counts(analysis, arm, level, value):
        rows = (table["analysis"] == analysis) & (table["arm"] == arm) & (table["level"] == level)
        table.loc[rows, "n_significant"] = value

    set_counts("null_split", "cell_level", "25", 5)
    set_counts("null_split", "cell_level", "180", 40)
    set_counts("null_split", "pseudobulk", "180", 0)
    set_counts("shuffle", "cell_level", "180", 0)

    printed = write_null_report(table, tmp_path, unbalanced_range=(180, 1216))

    summary = pd.read_csv(tmp_path / "null_summary.csv")
    assert len(summary) == 12  # 5 levels x 2 arms + shuffle at 180 and "all"
    fallback = (tmp_path / "fallback_check.txt").read_text()
    assert "Fallback triggered: no" in fallback
    verdict_text = (tmp_path / "verdict.txt").read_text()
    assert "Matched: step 5. Verdict: Pending." in verdict_text
    assert (tmp_path / "figures" / "null_false_discoveries.png").stat().st_size > 10_000
    # Everything written is also returned for printing.
    assert fallback in printed and verdict_text in printed
