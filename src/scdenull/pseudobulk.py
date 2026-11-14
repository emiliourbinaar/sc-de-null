"""Sum raw counts per donor (PREREG.md section 3.6, step 1)."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd
import scipy.sparse as sp


def pseudobulk(counts, donors: np.ndarray, gene_names: Sequence[str]) -> pd.DataFrame:
    """Donor x gene table of summed raw counts, as int64.

    counts: cells x genes matrix (dense or sparse) of raw counts. Values must be
    whole numbers (any dtype); anything else raises instead of being truncated.
    donors: donor id per cell. Rows of the result are the sorted donor ids.
    """
    counts = sp.csr_matrix(counts)
    if np.any(counts.data != np.round(counts.data)):
        raise ValueError("pseudobulk needs raw integer counts; found non-integer values")
    counts = counts.astype(np.int64)

    donor_ids, donor_index = np.unique(np.asarray(donors), return_inverse=True)
    n_cells = counts.shape[0]
    # Indicator matrix (donors x cells): entry is 1 where the cell is the donor's.
    membership = sp.csr_matrix(
        (np.ones(n_cells, dtype=np.int64), (donor_index, np.arange(n_cells))),
        shape=(len(donor_ids), n_cells),
    )
    sums = (membership @ counts).toarray()
    return pd.DataFrame(sums, index=donor_ids, columns=list(gene_names))
