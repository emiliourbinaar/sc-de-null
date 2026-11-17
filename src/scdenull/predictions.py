"""Check the numeric predictions of PREREG.md section 6 against the results.

Usage: uv run python -m scdenull.predictions (after scdenull.report)
Reads results/null_summary.csv and results/positive_control_summary.csv;
writes results/predictions_check.csv.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from scdenull.load import REPO_ROOT

LEVELS = ["25", "50", "100", "180", "all"]
BALANCED = LEVELS[:4]
CELL_RANGES = {"25": (1, 10), "50": (3, 20), "100": (5, 40), "180": (10, 80), "all": (30, 300)}
MONOCYTES = "null_split_monocytes"  # analysis label of the secondary analysis (PREREG 3.9)
MEDIAN_ONLY ="evaluated on the median only, the one number section 6 gives for this"


def predictions_check(
    null_summary: pd.DataFrame, positive_summary: pd.DataFrame | None
) -> pd.DataFrame:
    """One row per numeric prediction: what was predicted, what was observed,
    and "inside" or "outside". Inputs are the tables of scdenull.summary."""
    null = null_summary.assign(level=null_summary["level"].astype(str)).set_index(
        ["analysis", "arm", "level"]
    )
    rows: list[dict] = []

    def add(item: int, quantity: str, predicted: str, observed: str, inside: bool | None,
            note: str = "") -> None:
        result = "not run" if inside is None else "inside" if inside else "outside"
        rows.append({"prediction": item, "quantity": quantity, "predicted": predicted,
                     "observed": observed, "result": result, "note": note})

    def listed(values) -> str:
        return ", ".join(f"{value:g}" for value in values)

    cell = null.loc[("null_split", "cell_level")]
    pseudobulk = null.loc[("null_split", "pseudobulk")]
    shuffle = null.loc[("shuffle", "cell_level")]

    for level, (low, high) in CELL_RANGES.items():
        median = cell.loc[level, "median"]
        add(1, f"cell-level median false discoveries per split, level {level}",
            f"{low} to {high}", f"{median:g}", low <= median <= high)

    for level in LEVELS:
        row = pseudobulk.loc[level]
        add(2, f"pseudobulk median false discoveries per split, level {level}", "0",
            f"{row['median']:g}", row["median"] == 0)
        add(2, f"pseudobulk splits with at least one discovery, level {level}",
            "no more than 7 of 35", f"{row['runs_with_discovery']:g} of {row['n_runs']:g}",
            row["runs_with_discovery"] <= 7)
        add(2, f"pseudobulk largest count in one split, level {level}", "no split above 20",
            f"{row['max']:g}", row["max"] <= 20)

    def trend_note(arm: pd.DataFrame) -> str:
        return f"{MEDIAN_ONLY}; splits with a discovery: " + listed(
            arm.loc[level, "runs_with_discovery"] for level in BALANCED
        )

    def all_against_180_note(arm: pd.DataFrame) -> str:
        return (
            f"{MEDIAN_ONLY}; splits with a discovery: "
            f"{arm.loc['all', 'runs_with_discovery']:g} against "
            f"{arm.loc['180', 'runs_with_discovery']:g}; largest count in one split: "
            f"{arm.loc['all', 'max']:g} against {arm.loc['180', 'max']:g}"
        )

    cell_medians = [cell.loc[level, "median"] for level in BALANCED]
    add(3, "cell-level median from 25 to 180", "increases monotonically", listed(cell_medians),
        all(a < b for a, b in zip(cell_medians, cell_medians[1:])),
        "read as a strict increase at every step; " + trend_note(cell))
    flat = [pseudobulk.loc[level, "median"] for level in BALANCED]
    add(3, "pseudobulk median from 25 to 180", "flat, no trend", listed(flat),
        len(set(flat)) == 1, trend_note(pseudobulk))

    add(4, "cell-level median at all against 180", "higher at all",
        f"{cell.loc['all', 'median']:g} against {cell.loc['180', 'median']:g}",
        cell.loc["all", "median"] > cell.loc["180", "median"], all_against_180_note(cell))
    add(4, "pseudobulk median at all against 180", "unchanged",
        f"{pseudobulk.loc['all', 'median']:g} against {pseudobulk.loc['180', 'median']:g}",
        pseudobulk.loc["all", "median"] == pseudobulk.loc["180", "median"],
        all_against_180_note(pseudobulk))

    for level in ["180", "all"]:
        row = shuffle.loc[level]
        add(5, f"shuffle median, level {level}", "0", f"{row['median']:g}", row["median"] == 0)
        add(5, f"shuffle runs with at least one discovery, level {level}",
            "no more than 5 of 35", f"{row['runs_with_discovery']:g} of {row['n_runs']:g}",
            row["runs_with_discovery"] <= 5)

    recovery_ranges = [
        ("cell_level", "cell-level", "25", 0.90, 1.0, "at least 90%"),
        ("cell_level", "cell-level", "180", 0.90, 1.0, "at least 90%"),
        ("pseudobulk", "pseudobulk", "25", 0.50, 0.85, "50% to 85%"),
        ("pseudobulk", "pseudobulk", "180", 0.80, 1.0, "at least 80%"),
    ]
    for arm, name, level, low, high, predicted in recovery_ranges:
        quantity = f"matched positive control, {name} median recovery, level {level}"
        if positive_summary is None:
            add(6, quantity, predicted, "not run", None)
            continue
        positive = positive_summary.assign(level=positive_summary["level"].astype(str))
        row = positive[
            (positive["analysis"] == "positive_matched")
            & (positive["arm"] == arm)
            & (positive["level"] == level)
        ].iloc[0]
        recovery = row["recovery_of_universe_median"]
        add(6, quantity, predicted, f"{recovery:.1%}", low <= recovery <= high,
            f"median of {row['recovered_median']:g} of the {row['n_set_in_universe']:g} "
            "gene-set genes in the tested universe")

    if MONOCYTES not in null.index.get_level_values("analysis"):
        add(7, "CD14+ monocytes: cell-level above pseudobulk, increasing with cells",
            "same direction as CD4 T cells", "not run", None,
            "optional secondary analysis (PREREG 3.9), not run so far")
        return pd.DataFrame(rows)

    cell, pseudobulk = null.loc[(MONOCYTES, "cell_level")], null.loc[(MONOCYTES, "pseudobulk")]
    direction_only = "direction only, no magnitude predicted; evaluated on the median"
    for level in ["25", "50", "100", "all"]:
        add(7, f"CD14+ monocytes, cell-level median against pseudobulk median, level {level}",
            "cell-level above pseudobulk",
            f"{cell.loc[level, 'median']:g} against {pseudobulk.loc[level, 'median']:g}",
            cell.loc[level, "median"] > pseudobulk.loc[level, "median"],
            f"{direction_only}; splits with a discovery: cell-level "
            f"{cell.loc[level, 'runs_with_discovery']:g}, pseudobulk "
            f"{pseudobulk.loc[level, 'runs_with_discovery']:g}")
    medians = [cell.loc[level, "median"] for level in ["25", "50", "100"]]
    add(7, "CD14+ monocytes, cell-level median from 25 to 100", "increasing with cells",
        listed(medians), all(a < b for a, b in zip(medians, medians[1:])),
        f"{direction_only}, read as a strict increase at every step; "
        f"all (unbalanced): {cell.loc['all', 'median']:g}")
    return pd.DataFrame(rows)


def main(results: Path = REPO_ROOT / "results") -> None:
    """Read the summaries in `results` and write predictions_check.csv there."""
    positive_path = results / "positive_control_summary.csv"
    check = predictions_check(
        pd.read_csv(results / "null_summary.csv"),
        pd.read_csv(positive_path) if positive_path.exists() else None,
    )
    check.to_csv(results / "predictions_check.csv", index=False)
    print(check.to_string(index=False))


if __name__ == "__main__":
    main()
