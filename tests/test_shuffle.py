"""Shuffle control labels (PREREG.md 3.7 and the 2026-11-14 amendment)."""

import numpy as np

from scdenull.shuffle import shuffled_groups

BARCODES = np.array([f"cell{i:04d}" for i in range(400)])
GROUPS = np.array(["A"] * 150 + ["B"] * 250)


def test_180_and_all_give_different_permutations_for_the_same_split():
    at_180 = shuffled_groups(BARCODES, GROUPS, level=180, split_id=7)
    at_all = shuffled_groups(BARCODES, GROUPS, level="all", split_id=7)
    assert not np.array_equal(at_180, at_all)


def test_assignment_follows_the_cell_not_the_row_order():
    """Reordering the input rows must give every barcode the same label."""
    order = np.random.default_rng(3).permutation(len(BARCODES))
    original = dict(zip(BARCODES, shuffled_groups(BARCODES, GROUPS, 180, 7)))
    reordered = dict(
        zip(BARCODES[order], shuffled_groups(BARCODES[order], GROUPS[order], 180, 7))
    )
    assert reordered == original


def test_seed_terms_are_those_of_the_amendment_and_group_sizes_are_kept():
    """[SEED, 180, split_id] at the 180 level, [SEED, 0, split_id] at "all"."""
    for level, term in [(180, 180), ("all", 0)]:
        expected = np.random.default_rng([20261114, term, 7]).permutation(GROUPS)
        result = shuffled_groups(BARCODES, GROUPS, level, split_id=7)
        np.testing.assert_array_equal(result, expected)  # BARCODES are sorted
        assert (result == "A").sum() == 150 and (result == "B").sum() == 250
