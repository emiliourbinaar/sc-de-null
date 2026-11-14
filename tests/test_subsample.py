"""Subsampling as specified in PREREG.md section 3.4. Synthetic cells only."""

import numpy as np
import pytest

from scdenull.subsample import SEED, subsample

BALANCED = [25, 50, 100, 180]
SIZES = {"donor_b": 300, "donor_a": 180, "donor_c": 201}


def make_cells():
    """Barcodes and donor labels for synthetic cells, deliberately not sorted."""
    barcodes, donors = [], []
    for donor, n in SIZES.items():
        barcodes += [f"{donor}-cell{i:04d}" for i in range(n)]
        donors += [donor] * n
    order = np.random.default_rng(1).permutation(len(barcodes))
    return np.array(barcodes)[order], np.array(donors)[order]


def chosen(level, seed=SEED):
    barcodes, donors = make_cells()
    return set(barcodes[subsample(barcodes, donors, level, seed)])


def test_prereg_seed():
    assert SEED == 20261114


@pytest.mark.parametrize("level", BALANCED)
def test_balanced_level_takes_exactly_n_cells_from_every_donor(level):
    barcodes, donors = make_cells()
    mask = subsample(barcodes, donors, level)
    assert mask.dtype == bool and mask.shape == barcodes.shape
    for donor in SIZES:
        assert mask[donors == donor].sum() == level


def test_levels_are_nested():
    assert chosen(25) < chosen(50) < chosen(100) < chosen(180)


def test_all_returns_every_cell():
    barcodes, donors = make_cells()
    assert subsample(barcodes, donors, "all").all()


def test_same_seed_gives_same_cells():
    assert chosen(100) == chosen(100)


def test_selection_does_not_depend_on_row_order():
    barcodes, donors = make_cells()
    order = np.random.default_rng(2).permutation(len(barcodes))
    reordered = set(barcodes[order][subsample(barcodes[order], donors[order], 50)])
    assert reordered == chosen(50)


def test_different_seed_gives_different_cells():
    assert chosen(100, seed=1) != chosen(100, seed=2)


def test_matches_the_procedure_written_in_prereg_3_4():
    """Per donor: sort barcodes, permute with default_rng([SEED, donor_rank]),
    take the first n. donor_rank is the donor's position among sorted donor IDs."""
    barcodes, donors = make_cells()
    expected = set()
    for rank, donor in enumerate(sorted(SIZES)):
        ordered = np.sort(barcodes[donors == donor])
        rng = np.random.default_rng([SEED, rank])
        expected |= set(rng.permutation(ordered)[:25])
    assert chosen(25) == expected


def test_level_larger_than_a_donor_is_an_error():
    barcodes, donors = make_cells()
    with pytest.raises(ValueError, match="donor_a"):
        subsample(barcodes, donors, 181)
