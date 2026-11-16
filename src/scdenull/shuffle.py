"""Shuffle-control labels (PREREG.md 3.7 and the 2026-11-14 amendment)."""

import numpy as np

from scdenull.subsample import SEED

# Level term of the seed, fixed by the 2026-11-14 amendment.
LEVEL_SEED_TERM = {180: 180, "all": 0}


def shuffled_groups(barcodes, groups, level, split_id, seed=SEED):
    """Group labels reassigned to cells at random, ignoring donor.

    Cells are taken in barcode order and their labels permuted with
    default_rng([seed, level term, split_id]). The number of cells in each group
    is unchanged, and a cell's new label does not depend on the input row order.
    """
    groups = np.asarray(groups)
    by_barcode = np.argsort(np.asarray(barcodes))
    rng = np.random.default_rng([seed, LEVEL_SEED_TERM[level], split_id])
    shuffled = np.empty_like(groups)
    shuffled[by_barcode] = rng.permutation(groups[by_barcode])
    return shuffled
