"""README.md and report/report.md are filled from results files by code."""

import pytest

from scdenull.docs import render


def test_documents_are_written_complete_and_with_the_blanks_left_for_emilio(tmp_path):
    from scdenull.docs import write_documents
    from scdenull.run_null import RESULTS

    write_documents(RESULTS, tmp_path)
    readme = (tmp_path / "README.md").read_text()
    report = (tmp_path / "report" / "report.md").read_text()

    for text in (readme, report):
        assert "{{" not in text and "}}" not in text
        assert "novel" not in text.lower() and "benchmark" not in text.lower()
        assert "replication and extension" in text.lower() and "Squair et al. 2021" in text
    assert "results/figures/null_false_discoveries.png" in readme
    assert "uv run python -m scdenull.run_all" in readme
    assert "PREREG.md" in readme and "Amendments" in readme
    # The discussion and the reading of the exploratory tables are Emilio's.
    assert report.count("[EMILIO: interpretation]") == 2
    assert "exactly on its\nthreshold" in report or "exactly on its threshold" in report
    assert "post hoc" in report and "WARS1" in report and "TENT5A" in report


def test_values_are_read_from_the_committed_results_files():
    """Spot checks against the files themselves, read here independently."""
    import pandas as pd

    from scdenull.docs import document_values
    from scdenull.run_null import RESULTS

    values = document_values(RESULTS)

    summary = pd.read_csv(RESULTS / "null_summary.csv").astype({"level": str})
    row = summary[(summary["analysis"] == "null_split") & (summary["arm"] == "cell_level")
                  & (summary["level"] == "180")].iloc[0]
    assert values["null_split.cell_level.180.median"] == f"{row['median']:g}"
    assert values["null_split.cell_level.180.max"] == f"{row['max']:g}"
    assert values["null_split.cell_level.180.median_fraction_of_tested"].endswith("%")

    positive = pd.read_csv(RESULTS / "positive_control_summary.csv").astype({"level": str})
    row = positive[(positive["analysis"] == "positive_matched") & (positive["arm"] == "pseudobulk")
                   & (positive["level"] == "180")].iloc[0]
    assert values["positive_matched.pseudobulk.180.recovery_of_universe_median"] == (
        f"{row['recovery_of_universe_median']:.1%}"
    )
    runs = pd.read_csv(RESULTS / "null_runs.csv")
    assert values["n_genes_tested"] == f"{runs['n_genes_tested'].iloc[0]:,}"
    assert values["n_splits"] == str(runs["split_id"].nunique())

    verdict_text = (RESULTS / "verdict.txt").read_text()
    assert values["verdict_text"].strip() in verdict_text
    assert f"Verdict: {values['verdict_label']}." in verdict_text
    check = pd.read_csv(RESULTS / "predictions_check.csv")
    assert values["predictions_outside"] == str((check["result"] == "outside").sum())
    for table in ["null_table", "monocyte_table", "positive_table", "predictions_misses_table",
                  "exploratory_table"]:
        assert values[table].startswith("| ") and "| --- |" in values[table], table
    assert all(isinstance(value, str) for value in values.values())


def test_every_placeholder_is_filled_or_the_rendering_fails():
    """A number in a document is a {{name}} in its template. A name that the
    code does not provide stops the rendering instead of leaving a gap."""
    text = render("Median {{median}} of {{tested}} genes.", {"median": "27", "tested": "6,196"})
    assert text == "Median 27 of 6,196 genes."

    with pytest.raises(KeyError, match="missing_value"):
        render("Median {{missing_value}}.", {"median": "27"})
