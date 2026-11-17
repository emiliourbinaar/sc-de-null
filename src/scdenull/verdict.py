"""Apply the six ordered steps of PREREG.md section 7 to the results table.

Verdict level: 180 cells per donor. "Has a discovery" means at least one
significant gene in that run. The steps are applied in order and the verdict is
the first that matches.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd

# Step 4: more splits than this with a pseudobulk discovery at 180 gives "Partial".
PSEUDOBULK_LIMIT = 7


@dataclass
class Verdict:
    step: int  # the step that matched (1-6)
    label: str
    lines: list[str] = field(default_factory=list)  # every step evaluated, in order


def _significant(table: pd.DataFrame, analysis: str, arm: str, level: str) -> pd.Series:
    """Significant-gene counts of the 35 runs of one analysis x arm x level.

    Raises unless all 35 runs are present and completed: no verdict is given
    from a partial table.
    """
    runs = table[
        (table["analysis"] == analysis)
        & (table["arm"] == arm)
        & (table["level"].astype(str) == level)
        & (table["status"] == "ok")
    ]
    if len(runs) != 35:
        raise ValueError(
            f"{analysis} / {arm} / {level}: {len(runs)} completed runs, need 35 for a verdict"
        )
    return runs["n_significant"]


def matched_recovery_180(positive: pd.DataFrame) -> float:
    """Step 5's number: the pseudobulk arm's median recovery over the 35 splits
    of the matched positive control at 180, as a fraction of the gene-set genes
    in the tested universe. Raises unless all 35 runs are completed."""
    runs = positive[
        (positive["analysis"] == "positive_matched")
        & (positive["arm"] == "pseudobulk")
        & (positive["level"].astype(str) == "180")
        & (positive["status"] == "ok")
    ]
    if len(runs) != 35:
        raise ValueError(
            f"positive_matched / pseudobulk / 180: {len(runs)} completed runs, "
            "need 35 for a verdict"
        )
    return float((runs["n_recovered"] / runs["n_set_in_universe"]).median())


def verdict(table: pd.DataFrame, matched_recovery_180: float | None = None) -> Verdict:
    """matched_recovery_180: pseudobulk median recovery in the matched positive
    control at 180 (a fraction), or None while the positive control is not run."""
    shuffle = int((_significant(table, "shuffle", "cell_level", "180") >= 1).sum())
    cell_180 = _significant(table, "null_split", "cell_level", "180")
    cell = int((cell_180 >= 1).sum())
    median_180 = float(cell_180.median())
    median_25 = float(_significant(table, "null_split", "cell_level", "25").median())
    pseudobulk = int((_significant(table, "null_split", "pseudobulk", "180") >= 1).sum())

    lines: list[str] = []

    def decide(step: int, matched: bool, description: str, label: str) -> Verdict | None:
        lines.append(f"Step {step}: {description} -> {'MATCHED' if matched else 'not matched'}")
        return Verdict(step, label, lines) if matched else None

    return (
        decide(1, shuffle > 5,
               f"shuffle control at 180 has a discovery in {shuffle} of 35 runs (more than 5?)",
               "Inconclusive")
        or decide(2, cell < 18 or not median_180 > median_25,
                  f"cell-level has a discovery in {cell} of 35 splits (fewer than 18?), "
                  f"median at 180 is {median_180:g} and at 25 is {median_25:g} (not above?)",
                  "Failed")
        or decide(3, cell <= 27,
                  f"cell-level has a discovery in {cell} of 35 splits (18-27?)", "Inconclusive")
        or decide(4, pseudobulk > PSEUDOBULK_LIMIT,
                  f"pseudobulk has a discovery in {pseudobulk} of 35 splits "
                  f"(more than {PSEUDOBULK_LIMIT}?)",
                  "Partial")
        or _step_5_and_6(decide, matched_recovery_180, median_180)
    )


def _step_5_and_6(decide, recovery: float | None, median_180: float) -> Verdict:
    if recovery is None:
        # Nothing matched: step 5 cannot be evaluated, so there is no verdict yet.
        pending = decide(5, True,
                         "pseudobulk median recovery in the matched positive control at 180 is "
                         "not available yet (positive control not run); steps 1-4 did not match",
                         "Pending")
        pending.lines[-1] = pending.lines[-1].removesuffix("MATCHED") + "pending"
        return pending
    replicated = "Replicated" if median_180 >= 10 else "Replicated, small magnitude"
    return decide(
        5, recovery < 0.50,
        f"pseudobulk median recovery in the matched positive control at 180 is "
        f"{recovery:.1%} (below 50%?)", "Partial",
    ) or decide(
        6, True,
        f"otherwise; cell-level median at 180 is {median_180:g} genes (below 10 = small magnitude)",
        replicated,
    )
