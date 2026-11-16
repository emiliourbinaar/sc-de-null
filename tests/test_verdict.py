"""The six ordered steps of PREREG.md section 7, on hand-made result tables."""

import pandas as pd
import pytest

from scdenull.verdict import verdict


def counts(n_with_discovery, value=50):
    """35 runs, of which n_with_discovery have `value` significant genes."""
    return [value] * n_with_discovery + [0] * (35 - n_with_discovery)


def results(cell_180, pseudobulk_180, shuffle_180, cell_25=None):
    def block(analysis, arm, level, significant):
        return pd.DataFrame(
            {
                "analysis": analysis, "arm": arm, "level": str(level),
                "split_id": range(35), "n_significant": significant, "status": "ok",
            }
        )

    return pd.concat(
        [
            block("null_split", "cell_level", 25, cell_25 if cell_25 is not None else counts(0)),
            block("null_split", "cell_level", 180, cell_180),
            block("null_split", "pseudobulk", 180, pseudobulk_180),
            block("shuffle", "cell_level", 180, shuffle_180),
        ]
    )


def test_no_verdict_from_an_incomplete_or_failed_table():
    complete = results(counts(30), counts(0), counts(0)).reset_index(drop=True)
    is_shuffle = complete["analysis"] == "shuffle"

    missing_runs = complete[~(is_shuffle & (complete["split_id"] >= 30))]
    with pytest.raises(ValueError, match="shuffle / cell_level / 180: 30 completed runs"):
        verdict(missing_runs)

    failed_run = complete.copy()
    failed_run.loc[is_shuffle & (failed_run["split_id"] == 3), "status"] = "failed: x"
    with pytest.raises(ValueError, match="shuffle / cell_level / 180: 34 completed runs"):
        verdict(failed_run)


def test_missing_positive_control_is_printed_as_pending_not_as_matched():
    """Step 5 cannot be evaluated without the positive control: nothing matched."""
    result = verdict(results(counts(28), counts(7), counts(5)), matched_recovery_180=None)
    assert (result.step, result.label) == (5, "Pending")
    assert result.lines[-1].startswith("Step 5: ") and result.lines[-1].endswith("-> pending")
    assert not any("MATCHED" in line for line in result.lines)


@pytest.mark.parametrize(
    "case, table, recovery, step, label",
    [
        # Step 1 comes first: a miscalibrated shuffle control outranks everything.
        ("shuffle 6 of 35", results(counts(10), counts(0), counts(6)), None, 1, "Inconclusive"),
        ("cell-level 17 of 35", results(counts(17), counts(0), counts(5)), None, 2, "Failed"),
        ("median at 180 not above median at 25",
         results(counts(35, 4), counts(0), counts(0), cell_25=counts(35, 4)), None, 2, "Failed"),
        ("cell-level 18 of 35", results(counts(18), counts(0), counts(0)), None, 3, "Inconclusive"),
        ("cell-level 27 of 35", results(counts(27), counts(0), counts(0)), None, 3, "Inconclusive"),
        ("pseudobulk 8 of 35", results(counts(28), counts(8), counts(0)), 0.9, 4, "Partial"),
        ("recovery below 50%", results(counts(28), counts(7), counts(5)), 0.49, 5, "Partial"),
        ("positive control not run yet", results(counts(28), counts(7), counts(5)), None, 5,
         "Pending"),
        ("all thresholds exactly met", results(counts(28), counts(7), counts(5)), 0.50, 6,
         "Replicated"),
        ("median exactly 10", results(counts(35, 10), counts(0), counts(0)), 0.9, 6, "Replicated"),
        ("median 9", results(counts(35, 9), counts(0), counts(0)), 0.9, 6,
         "Replicated, small magnitude"),
    ],
)
def test_first_matching_step_gives_the_verdict(case, table, recovery, step, label):
    result = verdict(table, matched_recovery_180=recovery)
    assert (result.step, result.label) == (step, label), case
