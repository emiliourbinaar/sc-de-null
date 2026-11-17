"""Checking the numeric predictions of PREREG.md section 6 against summaries."""

import pandas as pd

from scdenull.predictions import predictions_check
from scdenull.summary import summarise, summarise_positive


def null_runs(analysis, arm, level, significant):
    return pd.DataFrame(
        {
            "analysis": analysis, "arm": arm, "level": str(level),
            "split_id": range(len(significant)), "n_genes_tested": 6000,
            "n_significant": significant, "n_no_pvalue": 0, "n_significant_native": None,
            "status": "ok",
        }
    )


def positive_runs(arm, level, recovered):
    return pd.DataFrame(
        {
            "analysis": "positive_matched", "arm": arm, "level": str(level),
            "n_genes_tested": 6000, "n_significant": 500, "n_no_pvalue": 0,
            "n_set": 100, "n_set_in_file": 100, "n_set_in_universe": 100,
            "n_recovered": recovered, "status": "ok",
        }
    )


def example_check(extra_runs=()):
    cell = {"25": [0, 0, 2], "50": [3, 4, 20], "100": [5, 6, 7], "180": [9, 30, 81],
            "all": [29, 301, 400]}
    pseudobulk = {"25": [0, 0, 0], "50": [0, 0, 1], "100": [0, 0, 21], "180": [0, 1, 1],
                  "all": [0, 0, 0]}
    null = pd.concat(
        [null_runs("null_split", "cell_level", level, counts) for level, counts in cell.items()]
        + [null_runs("null_split", "pseudobulk", level, c) for level, c in pseudobulk.items()]
        + [null_runs("shuffle", "cell_level", "180", [0, 0, 0]),
           null_runs("shuffle", "cell_level", "all", [0, 1, 1])]
        + list(extra_runs)
    )
    positive = pd.concat(
        [positive_runs("cell_level", 25, [89, 90, 95]), positive_runs("cell_level", 180, [80, 89, 99]),
         positive_runs("pseudobulk", 25, [40, 85, 90]), positive_runs("pseudobulk", 180, [70, 80, 90])]
    )
    return predictions_check(summarise(null), summarise_positive(positive))


def test_prediction_7_is_checked_by_direction_once_the_monocytes_are_run():
    """PREREG section 6, item 7: cell-level above pseudobulk, increasing with
    cells; no magnitude. Checked on the medians, with the splits beside them."""
    cell = {"25": [0, 1, 2], "50": [3, 4, 5], "100": [4, 4, 4], "all": [50, 60, 70]}
    pseudobulk = {"25": [0, 0, 0], "50": [0, 0, 1], "100": [0, 5, 5], "all": [0, 0, 0]}
    monocytes = [
        null_runs("null_split_monocytes", arm, level, counts)
        for arm, by_level in [("cell_level", cell), ("pseudobulk", pseudobulk)]
        for level, counts in by_level.items()
    ]
    check = example_check(extra_runs=monocytes)
    rows = check[check["prediction"] == 7].set_index("quantity")

    assert len(rows) == 5 and "not run" not in set(rows["result"])
    above = "CD14+ monocytes, cell-level median against pseudobulk median, level "
    assert rows.loc[above + "25", "observed"] == "1 against 0"
    assert list(rows.loc[[above + level for level in ["25", "50", "100", "all"]], "result"]) == [
        "inside", "inside", "outside", "inside",  # 4 against 5 at 100
    ]
    trend = rows.loc["CD14+ monocytes, cell-level median from 25 to 100"]
    assert (trend["observed"], trend["result"]) == ("1, 4, 4", "outside")  # not a strict increase
    assert "all (unbalanced): 60" in trend["note"]
    assert "splits with a discovery: cell-level 2, pseudobulk 0" in rows.loc[above + "25", "note"]
    assert rows["note"].str.contains("direction only").all()


def test_notes_of_predictions_3_and_4_show_the_splits_with_a_discovery():
    """These four rows are judged on the median; the number of splits with at
    least one discovery is written beside each so the reading is visible."""
    check = example_check()
    notes = check[check["prediction"].isin([3, 4])].set_index("quantity")["note"]

    assert len(notes) == 4
    assert "splits with a discovery: 1, 3, 3, 3" in notes["cell-level median from 25 to 180"]
    assert "splits with a discovery: 0, 1, 1, 2" in notes["pseudobulk median from 25 to 180"]
    assert "splits with a discovery: 3 against 3" in notes["cell-level median at all against 180"]
    assert "splits with a discovery: 0 against 2" in notes["pseudobulk median at all against 180"]
    assert notes.str.contains("median only").all()


def test_each_numeric_prediction_is_marked_inside_or_outside():
    check = example_check()
    assert list(check.columns) == ["prediction", "quantity", "predicted", "observed", "result", "note"]
    assert set(check["result"]) == {"inside", "outside", "not run"}

    def result(fragment):
        rows = check[check["quantity"].str.contains(fragment, regex=False)]
        assert len(rows) == 1, fragment
        return rows.iloc[0]["result"]

    # 1: cell-level medians against their ranges (0 | 4 | 6 | 30 | 301).
    assert result("cell-level median false discoveries per split, level 25") == "outside"
    assert result("cell-level median false discoveries per split, level 50") == "inside"
    assert result("cell-level median false discoveries per split, level all") == "outside"
    # 2: pseudobulk median 0; discoveries in at most 7 splits; no split above 20.
    assert result("pseudobulk median false discoveries per split, level 180") == "outside"
    assert result("pseudobulk median false discoveries per split, level 50") == "inside"
    assert result("pseudobulk largest count in one split, level 100") == "outside"
    assert result("pseudobulk splits with at least one discovery, level 180") == "inside"
    # 3 and 4: trend with cells per donor; "all" against 180.
    assert result("cell-level median from 25 to 180") == "inside"  # 0 < 4 < 6 < 30
    assert result("pseudobulk median from 25 to 180") == "outside"  # 0, 0, 0, 1
    assert result("cell-level median at all against 180") == "inside"
    assert result("pseudobulk median at all against 180") == "outside"
    # 5: shuffle control.
    assert result("shuffle median, level 180") == "inside"
    assert result("shuffle median, level all") == "outside"
    assert result("shuffle runs with at least one discovery, level all") == "inside"
    # 6: matched positive control, median recovery (tested-universe denominator).
    assert result("cell-level median recovery, level 25") == "inside"  # 90%
    assert result("cell-level median recovery, level 180") == "outside"  # 89%
    assert result("pseudobulk median recovery, level 25") == "inside"  # 85%
    assert result("pseudobulk median recovery, level 180") == "inside"  # 80%
    # 7: the optional monocyte analysis has not been run.
    assert result("CD14+ monocytes") == "not run"
    assert check.loc[check["quantity"].str.contains("level 25"), "observed"].iloc[0] == "0"
