"""Summary table and fallback-trigger check, on hand-made result tables."""

import pandas as pd
import pytest

from scdenull.summary import fallback_triggers, summarise


def runs(analysis, arm, level, significant, tested=100, no_pvalue=0, native=None):
    """Result rows for one analysis x arm x level, one per value in `significant`."""
    return pd.DataFrame(
        {
            "analysis": analysis,
            "arm": arm,
            "level": str(level),
            "split_id": range(len(significant)),
            "n_genes_tested": tested,
            "n_significant": significant,
            "n_no_pvalue": no_pvalue,
            "n_significant_native": native,
            "status": "ok",
        }
    )


@pytest.mark.parametrize(
    "case, extra_runs, expected",
    [
        ("nothing wrong", [], (False, False)),
        # (c): no p-value for more than 10% of the universe, at 100, 180 or "all".
        ("11% at 100", [runs("null_split", "pseudobulk", 100, [0], no_pvalue=11)], (False, True)),
        ("11% at all", [runs("null_split", "pseudobulk", "all", [0], no_pvalue=11)], (False, True)),
        ("exactly 10% is not more than 10%",
         [runs("null_split", "pseudobulk", 180, [0], no_pvalue=10)], (False, False)),
        ("levels 25 and 50 are not part of trigger (c)",
         [runs("null_split", "pseudobulk", 25, [0], no_pvalue=60),
          runs("null_split", "pseudobulk", 50, [0], no_pvalue=60)], (False, False)),
        ("the cell-level arm is not part of the trigger",
         [runs("null_split", "cell_level", 180, [0], no_pvalue=60)], (False, False)),
        # (b): pydeseq2 raised an exception in a primary run.
        ("a failed pseudobulk run",
         [runs("null_split", "pseudobulk", 25, [None]).assign(status="failed: ValueError: x")],
         (True, False)),
    ],
)
def test_fallback_triggers_of_prereg_3_6(case, extra_runs, expected):
    table = pd.concat([runs("null_split", "pseudobulk", 180, [0, 1], no_pvalue=[3, 9]), *extra_runs])
    check = fallback_triggers(table)
    assert (check.exception_in_primary_run, check.too_many_without_pvalue) == expected, case
    assert check.fired == any(expected)


def test_summary_gives_median_range_and_runs_with_a_discovery():
    table = pd.concat(
        [
            runs("null_split", "pseudobulk", "all", [0, 0, 1], no_pvalue=[4, 6, 5], native=[0, 2, 3]),
            runs("null_split", "cell_level", 25, [0, 3, 10]),
            runs("shuffle", "cell_level", 180, [0, 0, 0]),
        ]
    )
    summary = summarise(table).set_index(["analysis", "arm", "level"])

    # Rows are ordered: null before shuffle, cell-level before pseudobulk, 25 before "all".
    assert list(summary.index) == [
        ("null_split", "cell_level", "25"),
        ("null_split", "pseudobulk", "all"),
        ("shuffle", "cell_level", "180"),
    ]
    cell = summary.loc[("null_split", "cell_level", "25")]
    assert cell["n_runs"] == 3
    assert (cell["median"], cell["min"], cell["max"]) == (3, 0, 10)
    assert cell["runs_with_discovery"] == 2
    assert cell["median_fraction_of_tested"] == 0.03
    assert pd.isna(cell["native_median"])

    pseudobulk = summary.loc[("null_split", "pseudobulk", "all")]
    assert (pseudobulk["median"], pseudobulk["runs_with_discovery"]) == (0, 1)
    assert (pseudobulk["no_pvalue_median"], pseudobulk["no_pvalue_max"]) == (5, 6)
    assert (pseudobulk["native_median"], pseudobulk["native_runs_with_discovery"]) == (2, 2)
