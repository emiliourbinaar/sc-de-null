"""The MSigDB Hallmark interferon-alpha gene set (PREREG.md 3.8)."""

from __future__ import annotations

from pathlib import Path

from scdenull.load import REPO_ROOT, fetch

GENE_SET = "HALLMARK_INTERFERON_ALPHA_RESPONSE"
# The whole Hallmark collection (50 sets, gene symbols) of one MSigDB release.
MSIGDB_VERSION = "2026.1.Hs"
GMT_URL = (
    "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/"
    f"{MSIGDB_VERSION}/h.all.v{MSIGDB_VERSION}.symbols.gmt"
)
GMT_PATH = REPO_ROOT / "data" / f"h.all.v{MSIGDB_VERSION}.symbols.gmt"
# Recorded from the first download on 2026-11-16 (see LOG.md).
GMT_SHA256 = "eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596"


def hallmark_ifn_alpha() -> list[str]:
    """Gene symbols of the registered gene set, from the pinned file (cached)."""
    return read_gene_set(fetch(GMT_URL, GMT_PATH, GMT_SHA256), GENE_SET)


def read_gene_set(path: Path, name: str) -> list[str]:
    """Gene symbols of one set in a .gmt file (set name, URL, symbols; tab-separated)."""
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        if fields[0] == name:
            return fields[2:]
    raise KeyError(f"{name} is not in {path}")
