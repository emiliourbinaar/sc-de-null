"""Donor sex inferred from the raw GEO matrices. Runs no statistical test.

Usage: uv run python -m scdenull.donor_sex
Writes results/donor_sex.csv. This check is post-registration (POSTREG.md): it
is not in PREREG.md and enters no analysis, prediction or verdict.

The h5ad the analyses use has no donor sex and none of the Y-linked genes
(results/inspection.md), so the GEO matrices, which keep every gene, are read
here. Sex is inferred from expression. The donors of a condition were captured
in one pool, so ambient XIST could reach a male donor's cells; the per-10k
columns show whether the level is similar across donors.
"""

from __future__ import annotations

import gzip
import io
import tarfile
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from scdenull.load import REPO_ROOT, fetch

Y_LINKED = ["RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "TMSB4Y", "NLGN4Y"]
GENES = ["XIST", *Y_LINKED]

GEO_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/"
GEO_DIR = REPO_ROOT / "data" / "geo"
# SHA-256 recorded from the first download on 2026-11-28 (see LOG.md).
RAW_TAR = "GSE96583_RAW.tar"
GENE_LIST = "GSE96583_batch2.genes.tsv.gz"
METADATA = "GSE96583_batch2.total.tsne.df.tsv.gz"
GEO_SHA256 = {
    RAW_TAR: "e5d41a3248a813f99d68fd5c9eb9773de7f46a83680a67f4a02d683b8955fe80",
    GENE_LIST: "93aa4e9b530ef9d6411ca129b416324c5cc1cc5a01a1fa6ed4f4a845480ed3ca",
    METADATA: "1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09",
}
# Condition -> (matrix, barcodes) inside the tar: GEO samples 2.1 and 2.2.
SAMPLES = {
    "ctrl": ("GSM2560248_2.1.mtx.gz", "GSM2560248_barcodes.tsv.gz"),
    "stim": ("GSM2560249_2.2.mtx.gz", "GSM2560249_barcodes.tsv.gz"),
}


def infer_sex(xist: int, y_linked: int) -> str:
    """One donor's inferred sex from its UMI counts over both conditions."""
    if xist > 0 and y_linked == 0:
        return "female"
    if xist == 0 and y_linked > 0:
        return "male"
    return "undetermined"


def check_aligned(barcodes: Sequence[str], index: Sequence[str]) -> None:
    """The metadata carries no matrix position, only barcodes, so its rows must
    be in matrix order. GEO appends a digit to a barcode that occurs in both
    conditions, hence the prefix."""
    if len(barcodes) != len(index) or not all(
        name.startswith(barcode) for barcode, name in zip(barcodes, index)
    ):
        raise ValueError("the metadata rows do not line up with the matrix barcodes")


def donor_sex_table(
    counts: sp.csr_matrix, symbols: Sequence[str], droplets: pd.DataFrame, genes: Sequence[str]
) -> pd.DataFrame:
    """One row per donor and condition, from the singlets of a genes x droplets
    count matrix. Every gene in `genes` except XIST is Y-linked."""
    symbols = np.asarray(symbols)
    per_droplet = droplets[["donor", "condition"]].copy()
    counts = counts.astype(np.int64)
    per_droplet["total_umis"] = np.asarray(counts.sum(axis=0)).ravel()
    for gene in genes:
        rows = np.flatnonzero(symbols == gene)
        if len(rows) == 0:
            raise KeyError(f"{gene} is not in the gene list")
        per_droplet[gene] = np.asarray(counts[rows].sum(axis=0)).ravel()
    singlets = per_droplet[(droplets["multiplets"] == "singlet").to_numpy()]

    groups = singlets.groupby(["donor", "condition"])
    sums = groups.sum()
    y_linked = [gene for gene in genes if gene != "XIST"]
    table = pd.DataFrame({
        "n_singlets": groups.size(),
        "total_umis": sums["total_umis"],
        "xist_umis": sums["XIST"],
        "y_linked_umis": sums[y_linked].sum(axis=1),
    })
    for gene in genes:
        table[f"{gene}_per_10k"] = sums[gene] / sums["total_umis"] * 1e4
    table = table.reset_index()

    both_conditions = table.groupby("donor")[["xist_umis", "y_linked_umis"]].sum()
    sex = {
        donor: infer_sex(row["xist_umis"], row["y_linked_umis"])
        for donor, row in both_conditions.iterrows()
    }
    table["inferred_sex"] = table["donor"].map(sex)
    return table


def load_geo() -> tuple[sp.csr_matrix, np.ndarray, pd.DataFrame]:
    """Raw counts (genes x droplets, both conditions), gene symbols, and one
    row per droplet with its donor, condition and demuxlet call."""
    paths = {name: fetch(GEO_URL + name, GEO_DIR / name, sha) for name, sha in GEO_SHA256.items()}
    symbols = pd.read_csv(paths[GENE_LIST], sep="\t", header=None)[1].to_numpy()
    metadata = pd.read_csv(paths[METADATA], sep="\t")

    matrices, droplets = [], []
    with tarfile.open(paths[RAW_TAR]) as tar:
        for condition, (matrix_name, barcodes_name) in SAMPLES.items():
            def member(name: str) -> io.BytesIO:
                return io.BytesIO(gzip.decompress(tar.extractfile(name).read()))

            matrix = scipy.io.mmread(member(matrix_name), spmatrix=True).tocsr()
            barcodes = member(barcodes_name).read().decode().split()
            rows = metadata[metadata["stim"] == condition]
            check_aligned(barcodes, list(rows.index))
            if matrix.shape != (len(symbols), len(barcodes)):
                raise ValueError(f"{matrix_name} has shape {matrix.shape}")
            matrices.append(matrix)
            droplets.append(pd.DataFrame({
                "donor": [f"patient_{donor}" for donor in rows["ind"]],
                "condition": condition,
                "multiplets": rows["multiplets"].to_numpy(),
            }))
    return sp.hstack(matrices, format="csr"), symbols, pd.concat(droplets, ignore_index=True)


def main(results: Path = REPO_ROOT / "results") -> None:
    counts, symbols, droplets = load_geo()
    table = donor_sex_table(counts, symbols, droplets, GENES)
    table.to_csv(results / "donor_sex.csv", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
