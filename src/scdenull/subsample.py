"""Nested per-donor subsampling of cells (PREREG.md section 3.4)."""

from __future__ import annotations

import numpy as np

SEED = 20261114
BALANCED_LEVELS = (25, 50, 100, 180)
ALL = "all"


def subsample(
    barcodes: np.ndarray, donors: np.ndarray, level: int | str, seed: int = SEED
) -> np.ndarray:
    """Boolean mask over cells selecting `level` cells from every donor.

    Per donor, barcodes are sorted and then permuted with
    numpy.random.default_rng([seed, donor_rank]), where donor_rank is the
    donor's position among the sorted donor IDs. Level n keeps the first n cells
    of that order, so smaller levels are subsets of larger ones and the result
    does not depend on the row order of the input. Level "all" keeps every cell.
    """
    barcodes = np.asarray(barcodes)
    donors = np.asarray(donors)
    if level == ALL:
        return np.ones(len(barcodes), dtype=bool)

    keep: set[str] = set()
    for rank, donor in enumerate(np.unique(donors)):  # np.unique sorts
        ordered = np.sort(barcodes[donors == donor])
        if level > len(ordered):
            raise ValueError(
                f"level {level} exceeds the {len(ordered)} cells of donor {donor}"
            )
        rng = np.random.default_rng([seed, rank])
        keep.update(rng.permutation(ordered)[:level])
    return np.isin(barcodes, list(keep))
