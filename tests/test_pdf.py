"""PDF build of the Markdown documents (needs the optional `pdf` dependency group)."""

import pytest

pytest.importorskip("pypandoc")
pytest.importorskip("typst")


def test_markdown_with_a_table_and_a_figure_becomes_a_pdf(tmp_path):
    """The figure path is relative to the document, as in report/report.md."""
    from scdenull.pdf import build_pdf, count_pages
    from scdenull.run_null import RESULTS

    document = tmp_path / "report" / "doc.md"
    document.parent.mkdir()
    figures = tmp_path / "results" / "figures"
    figures.mkdir(parents=True)
    (figures / "plot.png").write_bytes((RESULTS / "figures" / "null_false_discoveries.png").read_bytes())
    document.write_text(
        "<!-- a comment that must not appear -->\n\n# Title\n\nSome text.\n\n"
        "| A | B |\n| --- | --- |\n| 1 | 2 |\n\n"
        "![A figure](../results/figures/plot.png)\n"
    )
    pdf = build_pdf(document, root=tmp_path)

    assert pdf == document.with_suffix(".pdf")
    assert pdf.read_bytes().startswith(b"%PDF")
    assert count_pages(pdf) >= 1
    assert not document.with_suffix(".typ").exists()  # intermediate file removed
