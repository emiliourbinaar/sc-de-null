"""Writing the Gate D outputs from a results table (a hand-made one here)."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd
from test_figure import fake_table

from scdenull.report import write_null_report


def null_table(cell_25=5, cell_180=40, pseudobulk_180=0, shuffle_180=0):
    """A complete null results table with the given count in every run of the
    four cells of the table that the verdict reads."""
    table = fake_table()
    table["n_no_pvalue"] = 0
    table["n_significant_native"] = np.nan
    for analysis, arm, level, value in [
        ("null_split", "cell_level", "25", cell_25),
        ("null_split", "cell_level", "180", cell_180),
        ("null_split", "pseudobulk", "180", pseudobulk_180),
        ("shuffle", "cell_level", "180", shuffle_180),
    ]:
        rows = (table["analysis"] == analysis) & (table["arm"] == arm) & (table["level"] == level)
        table.loc[rows, "n_significant"] = value
    return table


def test_report_without_the_positive_control_says_pending_and_never_matched(tmp_path):
    write_null_report(null_table(), tmp_path, unbalanced_range=(180, 1216))
    verdict_text = (tmp_path / "verdict.txt").read_text()
    assert "-> pending" in verdict_text and "MATCHED" not in verdict_text
    assert verdict_text.endswith("No step matched; step 5 is pending. Verdict: Pending.\n")


def test_report_adds_the_monocyte_runs_to_the_summary_only(tmp_path):
    """PREREG 3.9: the secondary analysis appears in the summary table, after
    the primary rows; the verdict does not read it."""
    primary = null_table()
    monocytes = primary[
        (primary["analysis"] == "null_split") & primary["level"].isin(["25", "50", "100", "all"])
    ].assign(analysis="null_split_monocytes", n_significant=1000)

    write_null_report(primary, tmp_path, unbalanced_range=(180, 1216), monocytes=monocytes)

    summary = pd.read_csv(tmp_path / "null_summary.csv")
    assert len(summary) == 12 + 8  # primary rows, then 4 levels x 2 arms
    assert list(summary["analysis"].unique()) == ["null_split", "shuffle", "null_split_monocytes"]
    assert (summary.loc[summary["analysis"] == "null_split_monocytes", "median"] == 1000).all()
    assert "Verdict: Pending." in (tmp_path / "verdict.txt").read_text()  # unchanged


def positive_table():
    """Matched positive-control runs; pseudobulk at 180 recovers a median of 41
    of the 50 gene-set genes in the tested universe."""
    def block(arm, level, recovered):
        return pd.DataFrame(
            {
                "analysis": "positive_matched", "arm": arm, "level": level,
                "split_id": range(35), "n_genes_tested": 6151, "n_significant": 900,
                "n_no_pvalue": 0, "n_set": 97, "n_set_in_file": 90, "n_set_in_universe": 50,
                "n_recovered": recovered, "status": "ok",
            }
        )

    return pd.concat(
        [
            block("cell_level", "25", 50), block("pseudobulk", "25", 20),
            block("cell_level", "180", 50), block("pseudobulk", "180", [40] * 17 + [41] * 18),
        ]
    )


def test_report_with_the_positive_control_draws_its_figure(tmp_path):
    write_null_report(
        null_table(), tmp_path, unbalanced_range=(180, 1216), positive=positive_table()
    )
    figure = tmp_path / "figures" / "positive_control_recovery.png"
    assert figure.stat().st_size > 10_000


def test_report_with_the_positive_control_applies_all_six_steps(tmp_path):
    """Step 5 uses the pseudobulk median recovery (tested-universe denominator)
    of the matched positive control at 180: here 41 of 50 genes."""
    printed = write_null_report(
        null_table(), tmp_path, unbalanced_range=(180, 1216), positive=positive_table()
    )

    verdict_text = (tmp_path / "verdict.txt").read_text()
    assert "at 180 is 82.0% (below 50%?) -> not matched" in verdict_text
    assert verdict_text.endswith("Matched: step 6. Verdict: Replicated.\n")
    summary = pd.read_csv(tmp_path / "positive_control_summary.csv")
    assert len(summary) == 4 and "recovery_of_universe_median" in summary.columns
    assert "positive_matched" in printed and verdict_text in printed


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
    assert "Verdict: Pending." in verdict_text
    assert (tmp_path / "figures" / "null_false_discoveries.png").stat().st_size > 10_000
    # Everything written is also returned for printing.
    assert fallback in printed and verdict_text in printed
