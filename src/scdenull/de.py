"""The two differential expression arms (PREREG.md 3.5 and 3.6)."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import false_discovery_control, ttest_ind

ALPHA = 0.05


@dataclass(frozen=True)
class DEResult:
    table: pd.DataFrame  # one row per universe gene: pvalue, padj, direction
    n_tested: int  # size of the gene universe
    n_significant: int  # padj < ALPHA
    n_no_pvalue: int  # tested, counted as not significant
    # pydeseq2 arm only: significant by pydeseq2's own correction (sensitivity).
    n_significant_native: int | None = None


def _result(table: pd.DataFrame) -> DEResult:
    native = None
    if "padj_native" in table:
        native = int((table["padj_native"] < ALPHA).sum())
    return DEResult(
        table=table,
        n_tested=len(table),
        n_significant=int((table["padj"] < ALPHA).sum()),
        n_no_pvalue=int(table["pvalue"].isna().sum()),
        n_significant_native=native,
    )


def _bh_over_universe(pvalue: np.ndarray) -> np.ndarray:
    """BH over every gene given. A gene without a p-value enters the correction
    as p = 1 and keeps a missing adjusted p-value."""
    missing = np.isnan(pvalue)
    padj = false_discovery_control(np.where(missing, 1.0, pvalue), method="bh")
    padj[missing] = np.nan
    return padj


def cell_level(
    counts, groups: np.ndarray, gene_names: Sequence[str], universe: Sequence[str]
) -> DEResult:
    """Wilcoxon rank-sum test, A vs B, each cell one observation (PREREG 3.5).

    counts: cells x genes raw counts for ALL genes in the file (normalisation
    uses every gene); groups: "A" or "B" per cell; universe: genes to test.
    """
    adata = ad.AnnData(
        # float64: in float32, rounding of normalised values creates and breaks
        # ties between cells, which changes rank-based p-values slightly.
        X=sp.csr_matrix(counts).astype(np.float64),
        obs=pd.DataFrame(
            {"group": pd.Categorical(groups, categories=["A", "B"])},
            index=[str(i) for i in range(len(groups))],
        ),
        var=pd.DataFrame(index=list(gene_names)),
    )
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata = adata[:, list(universe)].copy()
    sc.tl.rank_genes_groups(
        adata,
        groupby="group",
        groups=["A"],
        reference="B",
        method="wilcoxon",
        corr_method="benjamini-hochberg",
        tie_correct=True,
        use_raw=False,
    )
    ranked = sc.get.rank_genes_groups_df(adata, group="A").set_index("names")
    ranked = ranked.loc[list(universe)]
    table = pd.DataFrame({"pvalue": ranked["pvals"], "padj": ranked["pvals_adj"]})
    table.index.name = "gene"
    # A gene with the same value in every cell has no defined rank statistic.
    # scanpy reports p = 1 for it and keeps it in the BH correction; here it is
    # marked as having no p-value. The other genes' adjusted p-values are
    # scanpy's, unchanged.
    highest = adata.X.max(axis=0).toarray().ravel()
    lowest = adata.X.min(axis=0).toarray().ravel()
    constant = highest == lowest
    table.loc[constant, ["pvalue", "padj"]] = np.nan
    # Sign of scanpy's rank-sum z-score: positive means higher ranks in A.
    table["direction"] = _direction(ranked["scores"].to_numpy(), table["pvalue"].to_numpy())
    return _result(table)


def _direction(statistic: np.ndarray, pvalue: np.ndarray) -> np.ndarray:
    """"A" or "B": the group the test statistic favours (A minus B). Empty for a
    gene without a p-value or with a statistic of exactly zero."""
    direction = np.where(statistic > 0, "A", np.where(statistic < 0, "B", ""))
    direction[np.isnan(pvalue)] = ""
    return direction


def welch_logcpm(
    donor_counts: pd.DataFrame, library_sizes: pd.Series, donor_group: pd.Series
) -> DEResult:
    """Fallback for the pseudobulk arm: Welch's t-test on log2(CPM + 1) (PREREG 3.6).

    donor_counts: donors x universe genes, summed raw counts; library_sizes:
    each donor's total count over ALL genes in the file; donor_group: "A" or "B"
    per donor.
    """
    cpm = donor_counts.div(library_sizes.loc[donor_counts.index], axis=0) * 1e6
    values = np.log2(cpm.to_numpy() + 1)
    in_a = (donor_group.loc[donor_counts.index] == "A").to_numpy()
    pvalue = ttest_ind(values[in_a], values[~in_a], equal_var=False, axis=0).pvalue
    table = pd.DataFrame(
        {"pvalue": pvalue, "padj": _bh_over_universe(pvalue)}, index=donor_counts.columns
    )
    table.index.name = "gene"
    return _result(table)


def pseudobulk_de(
    donor_counts: pd.DataFrame, donor_group: pd.Series, replicate: pd.Series | None = None
) -> DEResult:
    """pydeseq2 Wald test, A vs B, each donor one observation (PREREG 3.6).

    donor_counts: samples x universe genes, summed raw counts (integers);
    donor_group: "A" or "B" per sample. replicate, only for the paired positive
    control of PREREG 3.8: the donor of each sample, which adds the donor to the
    design (~replicate + group, where "group" is the registered `label`).
    """
    metadata = pd.DataFrame({"group": donor_group.loc[donor_counts.index]})
    design = "~group"
    if replicate is not None:
        metadata.insert(0, "replicate", replicate.loc[donor_counts.index])
        design = "~replicate + group"
    dds = DeseqDataSet(
        counts=donor_counts,
        metadata=metadata,
        design=design,
        fit_type="parametric",
        size_factors_fit_type="ratio",
        quiet=True,
    )
    dds.deseq2()
    stats = DeseqStats(
        dds,
        contrast=["group", "A", "B"],
        alpha=ALPHA,
        independent_filter=False,
        cooks_filter=True,
        quiet=True,
    )
    stats.summary()
    results = stats.results_df.loc[donor_counts.columns]
    # Primary correction: BH over the whole universe, a missing p-value entering
    # as 1 (PREREG amendment 2026-11-14). pydeseq2's own adjusted p-values, which
    # leave genes without a p-value out of the correction, are kept alongside.
    pvalue = results["pvalue"].to_numpy()
    table = pd.DataFrame(
        {
            "pvalue": pvalue,
            "padj": _bh_over_universe(pvalue),
            "padj_native": results["padj"].to_numpy(),
            # Sign of the Wald statistic of the contrast A vs B.
            "direction": _direction(results["stat"].to_numpy(), pvalue),
        },
        index=donor_counts.columns,
    )
    table.index.name = "gene"
    return _result(table)
