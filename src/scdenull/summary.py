"""Summarise results/null_runs.csv (PREREG.md section 4)."""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

ANALYSIS_ORDER = ["null_split", "shuffle", "null_split_monocytes"]
ARM_ORDER = ["cell_level", "pseudobulk"]
LEVEL_ORDER = ["25", "50", "100", "180", "all"]


@dataclass
class FallbackCheck:
    """Triggers (b) and (c) of PREREG 3.6. Trigger (a), pydeseq2 not importable,
    cannot be true if pseudobulk results exist."""

    exception_in_primary_run: bool  # (b)
    too_many_without_pvalue: bool  # (c)
    worst_fraction_without_pvalue: float  # largest value entering (c)

    @property
    def fired(self) -> bool:
        return self.exception_in_primary_run or self.too_many_without_pvalue


def fallback_triggers(table: pd.DataFrame) -> FallbackCheck:
    """Check the pseudobulk arm's primary (null) runs against PREREG 3.6."""
    primary = table[(table["analysis"] == "null_split") & (table["arm"] == "pseudobulk")]
    completed = primary[primary["status"] == "ok"]
    at_levels = completed[completed["level"].astype(str).isin(["100", "180", "all"])]
    fraction = at_levels["n_no_pvalue"] / at_levels["n_genes_tested"]
    worst = float(fraction.max()) if len(fraction) else 0.0
    return FallbackCheck(
        exception_in_primary_run=bool((primary["status"] != "ok").any()),
        too_many_without_pvalue=worst > 0.10,
        worst_fraction_without_pvalue=worst,
    )


def summarise_positive(table: pd.DataFrame) -> pd.DataFrame:
    """Positive control (PREREG 3.8): one row per analysis x arm x level.

    Recovery is the number of gene-set genes with BH-adjusted p < 0.05 and
    higher expression in stimulated cells, as a fraction of three denominators:
    the genes in the set, those in the file, and those in the tested universe.
    Median and range are over that cell's runs (35 splits for the matched
    design, which share the same 8 donors and are not independent; one run for
    the paired design).
    """
    denominators = {"universe": "n_set_in_universe", "file": "n_set_in_file", "set": "n_set"}
    rows = []
    for (analysis, arm, level), runs in table.groupby(["analysis", "arm", "level"]):
        recovered = runs["n_recovered"]
        row = {
            "analysis": analysis,
            "arm": arm,
            "level": str(level),
            "n_runs": len(runs),
            **{column: runs[column].iloc[0] for column in denominators.values()},
            "recovered_median": recovered.median(),
            "recovered_min": recovered.min(),
            "recovered_max": recovered.max(),
        }
        for name, column in denominators.items():
            fraction = recovered / runs[column]
            row[f"recovery_of_{name}_median"] = fraction.median()
            row[f"recovery_of_{name}_min"] = fraction.min()
            row[f"recovery_of_{name}_max"] = fraction.max()
        row["significant_median"] = runs["n_significant"].median()
        row["no_pvalue_median"] = runs["n_no_pvalue"].median()
        row["no_pvalue_max"] = runs["n_no_pvalue"].max()
        rows.append(row)
    summary = pd.DataFrame(rows)
    order = pd.DataFrame(
        {
            "a": summary["analysis"].map(["positive_matched", "positive_paired"].index),
            "b": summary["arm"].map(ARM_ORDER.index),
            "c": summary["level"].map(LEVEL_ORDER.index),
        }
    )
    return summary.loc[order.sort_values(["a", "b", "c"]).index].reset_index(drop=True)


def summarise(table: pd.DataFrame) -> pd.DataFrame:
    """One row per analysis x arm x level, over that cell's runs (the 35 splits).

    The runs share the same 8 donors and are not independent, so only the
    median, the range and counts of runs are given: no standard error.
    """
    rows = []
    for (analysis, arm, level), runs in table.groupby(["analysis", "arm", "level"]):
        significant = runs["n_significant"]
        native = runs["n_significant_native"].dropna()
        rows.append(
            {
                "analysis": analysis,
                "arm": arm,
                "level": str(level),
                "n_runs": len(runs),
                "median": significant.median(),
                "min": significant.min(),
                "max": significant.max(),
                "runs_with_discovery": int((significant >= 1).sum()),
                "median_fraction_of_tested": (significant / runs["n_genes_tested"]).median(),
                "no_pvalue_median": runs["n_no_pvalue"].median(),
                "no_pvalue_max": runs["n_no_pvalue"].max(),
                "native_median": native.median() if len(native) else float("nan"),
                "native_runs_with_discovery": int((native >= 1).sum()) if len(native) else None,
            }
        )
    summary = pd.DataFrame(rows)
    order = pd.DataFrame(
        {
            "a": summary["analysis"].map(ANALYSIS_ORDER.index),
            "b": summary["arm"].map(ARM_ORDER.index),
            "c": summary["level"].map(LEVEL_ORDER.index),
        }
    )
    return summary.loc[order.sort_values(["a", "b", "c"]).index].reset_index(drop=True)
