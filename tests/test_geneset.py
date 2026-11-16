"""Reading one gene set from an MSigDB .gmt file (PREREG 3.8)."""

import pytest

from scdenull.geneset import read_gene_set


def test_registered_gene_set_comes_from_the_pinned_msigdb_file():
    """Downloads the Hallmark collection once (cached under data/) and checks it
    against the SHA-256 recorded in the code and in LOG.md."""
    from scdenull.geneset import GMT_PATH, GMT_SHA256, GMT_URL, MSIGDB_VERSION, hallmark_ifn_alpha
    from scdenull.load import sha256

    genes = hallmark_ifn_alpha()
    assert MSIGDB_VERSION in GMT_URL and MSIGDB_VERSION in GMT_PATH.name
    assert sha256(GMT_PATH) == GMT_SHA256
    assert len(genes) == len(set(genes)) == 97
    assert {"ISG15", "MX1", "IFIT3"} <= set(genes)


def test_gene_set_is_read_from_a_gmt_file(tmp_path):
    """A .gmt line is: set name, a URL, then the gene symbols, tab-separated."""
    path = tmp_path / "sets.gmt"
    path.write_text(
        "HALLMARK_OTHER\thttps://example.org/a\tACTB\tGAPDH\n"
        "HALLMARK_INTERFERON_ALPHA_RESPONSE\thttps://example.org/b\tISG15\tMX1\tIFI6\n"
    )
    assert read_gene_set(path, "HALLMARK_INTERFERON_ALPHA_RESPONSE") == ["ISG15", "MX1", "IFI6"]
    with pytest.raises(KeyError, match="HALLMARK_MISSING"):
        read_gene_set(path, "HALLMARK_MISSING")
