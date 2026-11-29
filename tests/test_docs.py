"""README.md and report/report.md are filled from results files by code."""

import re
import shutil

import pytest

from scdenull.docs import render


def templates_with_blanks(tmp_path, filled):
    """A copy of the real templates whose report has its own two blanks, in place
    of the text of section 6 and the text after the table of section 7, filled
    or not. It is the same before and after Emilio fills the real ones. Other
    [EMILIO: ...] markers are confirmed if filled."""
    from scdenull.docs import BLANK, TEMPLATES

    def own_blanks(report):
        for before, after in [("## 6. Discussion\n\n", "\n\n## 7. "),
                              ("{{exploratory_table}}\n\n", "\n\n## 8. ")]:
            head, rest = report.split(before)
            _, tail = rest.split(after, 1)
            report = head + before + BLANK + after + tail
        return report

    def fill(text):
        return re.sub(r"\[EMILIO:[^\]]*\]", "Confirmed.", text.replace(BLANK, "Emilio's paragraph."))

    copy = tmp_path / "templates"
    copy.mkdir()
    for template in TEMPLATES.glob("*.template.md"):
        text = template.read_text()
        if template.name == "report.template.md":
            text = own_blanks(text)
        (copy / template.name).write_text(fill(text) if filled else text)
    return copy


def test_a_document_with_an_unfilled_blank_is_not_written(tmp_path):
    """The report is refused while an [EMILIO: ...] marker is left: the two
    [EMILIO: interpretation] blanks, and the placeholder in the AI-use statement
    for the sentence saying Emilio wrote the interpretation. The other documents
    are still written; the command fails."""
    from scdenull.docs import UnfilledBlank, write_documents
    from scdenull.run_null import RESULTS

    out = tmp_path / "out"
    with pytest.raises(UnfilledBlank, match="report/report.md"):
        write_documents(RESULTS, out, templates=templates_with_blanks(tmp_path, filled=False))
    assert not (out / "report" / "report.md").exists()
    assert (out / "README.md").exists() and (out / "report" / "supplement.md").exists()


def test_any_remaining_emilio_marker_refuses_the_document(tmp_path):
    """Both interpretation blanks filled, but another marker (such as a sentence
    Emilio has yet to confirm) is left in the report."""
    from scdenull.docs import UnfilledBlank, write_documents
    from scdenull.run_null import RESULTS

    templates = templates_with_blanks(tmp_path, filled=True)
    report = templates / "report.template.md"
    report.write_text(report.read_text() + "\n[EMILIO:\nconfirm this sentence]\n")
    with pytest.raises(UnfilledBlank, match="report/report.md"):
        write_documents(RESULTS, tmp_path / "out", templates=templates)


def test_a_marker_that_comes_in_with_a_value_refuses_the_document(tmp_path):
    """The rendered text is checked, not only the template: here the marker is
    in a results file that the supplement quotes."""
    from scdenull.docs import UnfilledBlank, write_documents
    from scdenull.run_null import RESULTS

    results = tmp_path / "results"
    shutil.copytree(RESULTS, results, ignore=shutil.ignore_patterns("per_gene", "figures"))
    verdict = results / "verdict.txt"
    verdict.write_text("[EMILIO: check]\n" + verdict.read_text())
    with pytest.raises(UnfilledBlank, match="report/supplement.md"):
        write_documents(
            results, tmp_path / "out", templates=templates_with_blanks(tmp_path, filled=True)
        )


def test_documents_are_written_complete_and_with_the_blanks_left_for_emilio(tmp_path):
    from scdenull.docs import write_documents
    from scdenull.run_null import RESULTS

    # The blanks must be filled before the report can be written at all.
    write_documents(RESULTS, tmp_path, templates=templates_with_blanks(tmp_path, filled=True))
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
    assert report.count("Emilio's paragraph.") == 2
    assert "exactly on its\nthreshold" in report or "exactly on its threshold" in report
    assert "post hoc" in report and "WARS1" in report and "TENT5A" in report


def test_report_keeps_one_table_per_analysis_and_the_supplement_has_the_rest(tmp_path):
    from scdenull.docs import write_documents
    from scdenull.run_null import RESULTS

    write_documents(RESULTS, tmp_path, templates=templates_with_blanks(tmp_path, filled=True))
    report = (tmp_path / "report" / "report.md").read_text()
    supplement = (tmp_path / "report" / "supplement.md").read_text()

    # Null, positive control, monocytes, predictions misses, exploratory.
    tables = [line for line in report.splitlines() if line.startswith("| --- |")]
    assert len(tables) == 5
    assert "Paired, 8 donors" not in report and "Paired, 8 donors" in supplement
    assert "Step 1: shuffle control" in supplement and "Step 1:" not in report
    assert "{{" not in supplement and "novel" not in supplement.lower()
    # Monocytes: no registered verdict, and the CD4 limit stated beside them.
    assert "No verdict was registered for this cell type" in report
    assert "8 of 35\nsplits at 100" in report and "9 of 35\nwith all cells" in report
    assert "limit of 7 of 35" in report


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
