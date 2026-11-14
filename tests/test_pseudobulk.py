"""Pseudobulk aggregation (PREREG.md section 3.6, step 1)."""

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from scdenull.load import CELLTYPE_COL, CONDITION_COL, CONTROL_LEVEL, DONOR_COL, load_kang
from scdenull.pseudobulk import pseudobulk

# 5 cells x 3 genes; donors deliberately interleaved and not sorted.
COUNTS = np.array(
    [
        [1, 0, 2],  # donor b
        [0, 3, 0],  # donor a
        [4, 0, 0],  # donor b
        [0, 1, 5],  # donor a
        [2, 2, 2],  # donor b
    ]
)
DONORS = np.array(["b", "a", "b", "a", "b"])
GENES = ["g1", "g2", "g3"]
# Hand computation: a = rows 1 + 3, b = rows 0 + 2 + 4.
BY_HAND = pd.DataFrame([[0, 4, 5], [7, 2, 4]], index=["a", "b"], columns=GENES)


@pytest.mark.parametrize("as_matrix", [np.asarray, sp.csr_matrix, sp.csc_matrix])
def test_sums_match_hand_computation(as_matrix):
    result = pseudobulk(as_matrix(COUNTS), DONORS, GENES)
    pd.testing.assert_frame_equal(result, BY_HAND, check_dtype=False, check_names=False)


def test_result_is_integer_typed_even_for_float_input():
    result = pseudobulk(sp.csr_matrix(COUNTS.astype(np.float32)), DONORS, GENES)
    assert all(np.issubdtype(t, np.integer) for t in result.dtypes)
    pd.testing.assert_frame_equal(result, BY_HAND, check_dtype=False, check_names=False)


def test_non_integer_counts_are_an_error_not_silently_truncated():
    normalised = COUNTS / 3
    with pytest.raises(ValueError, match="integer"):
        pseudobulk(normalised, DONORS, GENES)


@pytest.fixture(scope="module")
def control_cd4():
    adata = load_kang()
    keep = (adata.obs[CONDITION_COL] == CONTROL_LEVEL) & (
        adata.obs[CELLTYPE_COL] == "CD4 T cells"
    )
    return adata[keep.to_numpy()]


def test_real_control_cd4_donor_sums_add_up_to_raw_column_sums(control_cd4):
    """Aggregation only; no statistical test is run on the real data."""
    donors = control_cd4.obs[DONOR_COL].to_numpy()
    result = pseudobulk(control_cd4.X, donors, control_cd4.var_names)

    assert result.shape == (8, control_cd4.n_vars)
    assert list(result.index) == sorted(set(donors))
    assert all(np.issubdtype(t, np.integer) for t in result.dtypes)

    # float64 so the reference sums are exact (the file stores counts as float32).
    column_sums = np.asarray(control_cd4.X.astype(np.float64).sum(axis=0)).ravel()
    np.testing.assert_array_equal(result.sum(axis=0).to_numpy(), column_sums)

    # Independent check through the metadata: each donor's total equals the sum
    # of its cells' recorded library sizes.
    library = control_cd4.obs.groupby(DONOR_COL, observed=True)["nCount_RNA"].sum()
    np.testing.assert_array_equal(
        result.sum(axis=1).to_numpy(), library.loc[result.index].to_numpy()
    )
