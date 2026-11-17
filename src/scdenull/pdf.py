"""PDF versions of report/report.md and report/supplement.md.

Usage: uv run --group pdf python -m scdenull.pdf   (after scdenull.docs)

Pandoc (the pypandoc-binary wheel) converts each Markdown file to Typst, and
Typst (the typst wheel) compiles it to PDF. Both are pinned in uv.lock in the
optional `pdf` group, so no system install is needed. The PDFs are not part of
`scdenull.run_all`: they hold no number that is not in the Markdown, and a PDF
embeds its creation time, so it cannot be compared byte for byte.
"""

from __future__ import annotations

import re
from pathlib import Path

from scdenull.load import REPO_ROOT

DOCUMENTS = [REPO_ROOT / "report" / "report.md", REPO_ROOT / "report" / "supplement.md"]


def build_pdf(document: Path, root: Path = REPO_ROOT) -> Path:
    """Write document.pdf next to the Markdown document and return its path.

    root: the directory Typst may read files from (figures are referenced
    relative to the document, for example ../results/figures/...).
    """
    import pypandoc
    import typst

    source = document.with_suffix(".typ")
    pypandoc.convert_file(
        str(document), "typst", format="gfm", outputfile=str(source),
        extra_args=[
            "--standalone", "--resource-path", str(document.parent),
            "-V", "fontsize=10pt", "-V", "margin.x=2cm", "-V", "margin.y=2cm",
            # Pandoc wraps each table in a figure, which Typst keeps on one page;
            # letting it break avoids half-empty pages before long tables.
            "-V", "header-includes=#show figure: set block(breakable: true)",
            "-V", "header-includes=#set table(inset: (x: 4pt, y: 3.5pt))",
            "-V", "header-includes=#set image(width: 80%)",
        ],
    )
    try:
        output = document.with_suffix(".pdf")
        typst.compile(str(source), output=str(output), root=str(root))
    finally:
        source.unlink()
    return output


def count_pages(pdf: Path) -> int:
    """Number of pages, from the page objects in the PDF."""
    return len(re.findall(rb"/Type\s*/Page(?![s\w])", pdf.read_bytes()))


def main() -> None:
    for document in DOCUMENTS:
        if not document.exists():
            raise SystemExit(f"{document} does not exist; run `python -m scdenull.docs` first.")
        pdf = build_pdf(document)
        print(f"{pdf.relative_to(REPO_ROOT)}: {count_pages(pdf)} pages")


if __name__ == "__main__":
    main()
