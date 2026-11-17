"""EXPLORATORY, post hoc description of which genes are called in the null
analysis (PREREG amendment 2026-11-16). Not pre-registered; it does not enter
the section 7 verdict. Every output file name starts with "exploratory_".
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from scdenull.de import ALPHA
from scdenull.pseudobulk import pseudobulk
from scdenull.subsample import ALL, subsample

# (arm, level): pseudobulk at the verdict level and at the unbalanced level,
# and the cell-level arm at the verdict level.
CASES = (("pseudobulk", 180), ("pseudobulk", ALL), ("cell_level", 180))


def write_exploratory(
    per_gene: pd.DataFrame,
    counts,
    barcodes: np.ndarray,
    donors: np.ndarray,
    genes: Sequence[str],
    out_dir: Path,
    cases: Sequence[tuple[str, int | str]] = CASES,
    n_top: int = 20,
) -> str:
    """For each (arm, level) in cases write two files to out_dir and return the
    text that describes them:

    exploratory_<arm>_<level>_called_genes.csv: every gene called in at least
    one null split, with the number of splits;
    exploratory_<arm>_<level>_top_genes_by_donor.csv: the n_top genes called in
    the most splits, with each donor's pseudobulk count and counts per million
    over that level's cells.
    """
    counts = sp.csr_matrix(counts)
    lines = [
        "EXPLORATORY, post hoc (PREREG amendment 2026-11-16): not pre-registered, "
        "does not enter the section 7 verdict. Description only.",
    ]
    for arm, level in cases:
        called = called_genes(per_gene, arm, str(level))
        called.to_csv(out_dir / f"exploratory_{arm}_{level}_called_genes.csv", index=False)
        keep = subsample(barcodes, donors, level)
        top = called.head(n_top)
        values = donor_values(counts[keep], np.asarray(donors)[keep], genes, list(top["gene"]))
        values.insert(1, "n_splits_called", top["n_splits_called"].to_numpy())
        values.to_csv(out_dir / f"exploratory_{arm}_{level}_top_genes_by_donor.csv", index=False)

        per_split = called["n_splits_called"]
        lines += [
            "",
            f"{arm}, level {level}: {len(called)} genes are called in at least one of the 35 "
            f"null splits; {int((per_split == 1).sum())} of them in exactly one split, "
            f"{int((per_split >= 5).sum())} in 5 or more"
            + (f", the most in {int(per_split.max())}." if len(called) else "."),
            f"The {len(top)} genes called in the most splits, with counts per million per donor:",
            values[["gene", "n_splits_called", *[c for c in values if c.startswith("cpm_")]]]
            .round(1).to_string(index=False),
        ]
    return "\n".join(lines) + "\n"


def main(results: Path | None = None) -> None:
    """Usage: uv run python -m scdenull.exploratory (after scdenull.run_null).
    Reads results/per_gene/null_rerun.csv.gz and writes to `results`."""
    from scdenull.per_gene import read_per_gene
    from scdenull.run_null import PER_GENE_PATH, RESULTS, load_null_inputs

    results = RESULTS if results is None else results
    inputs = load_null_inputs()
    per_gene = read_per_gene(results / "per_gene" / PER_GENE_PATH.name)
    text = write_exploratory(
        per_gene, inputs.counts, inputs.barcodes, inputs.donors, inputs.genes, results,
    )
    (results / "exploratory_summary.txt").write_text(text)
    print(text)


def donor_values(
    counts, donors: np.ndarray, genes: Sequence[str], top_genes: Sequence[str]
) -> pd.DataFrame:
    """Per-donor pseudobulk values of top_genes, one row per gene in that order:
    the summed raw count (count_<donor>) and the count per million of the
    donor's total over all genes (cpm_<donor>).

    counts: cells x genes raw counts of one level's cells, all genes.
    """
    sums = pseudobulk(counts, donors, genes)
    cpm = sums.div(sums.sum(axis=1), axis=0) * 1e6
    table = pd.DataFrame({"gene": list(top_genes)})
    for prefix, values in [("count", sums), ("cpm", cpm)]:
        for donor in sums.index:
            table[f"{prefix}_{donor}"] = values.loc[donor, list(top_genes)].to_numpy()
    return table


def called_genes(per_gene: pd.DataFrame, arm: str, level: str) -> pd.DataFrame:
    """Genes called (BH-adjusted p < 0.05) in at least one null split of one arm
    and level, most splits first.

    per_gene: stored per-gene results (scdenull.per_gene.read_per_gene). Group A
    of a split is the group that contains the first donor (PREREG 3.3).
    """
    runs = per_gene[
        (per_gene["analysis"] == "null_split")
        & (per_gene["arm"] == arm)
        & (per_gene["level"] == level)
    ]
    called = runs["padj"] < ALPHA
    rows = []
    for gene, results in runs[runs["gene"].isin(runs.loc[called, "gene"])].groupby("gene"):
        hits = results[results["padj"] < ALPHA]
        rows.append(
            {
                "gene": gene,
                "n_splits_called": len(hits),
                "n_called_higher_in_a": int((hits["direction"] == "A").sum()),
                "n_called_higher_in_b": int((hits["direction"] == "B").sum()),
                "min_padj": hits["padj"].min(),
                "n_splits_without_pvalue": int(results["pvalue"].isna().sum()),
                "split_ids_called": ";".join(str(i) for i in sorted(hits["split_id"])),
            }
        )
    columns = ["gene", "n_splits_called", "n_called_higher_in_a", "n_called_higher_in_b",
               "min_padj", "n_splits_without_pvalue", "split_ids_called"]
    table = pd.DataFrame(rows, columns=columns)  # columns given: there may be no gene
    return table.sort_values(
        ["n_splits_called", "min_padj", "gene"], ascending=[False, True, True]
    ).reset_index(drop=True)


if __name__ == "__main__":
    main()
