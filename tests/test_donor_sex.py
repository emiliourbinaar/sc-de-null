"""Post-registration check: donor sex inferred from XIST and Y-linked counts."""

import pandas as pd
import pytest
import scipy.sparse as sp

from scdenull.donor_sex import infer_sex


@pytest.mark.parametrize(
    ("xist", "y_linked", "expected"),
    [
        (62, 0, "female"),
        (0, 40, "male"),
        (62, 1, "undetermined"),
        (0, 0, "undetermined"),
    ],
)
def test_sex_is_inferred_from_xist_and_y_linked_umis(xist, y_linked, expected):
    assert infer_sex(xist, y_linked) == expected


def test_table_has_one_row_per_donor_and_condition_with_umis_per_10k():
    """Genes x droplets counts; only singlets are used. A gene symbol that
    appears on two rows is summed."""
    from scdenull.donor_sex import donor_sex_table

    symbols = ["ACTB", "XIST", "RPS4Y1", "XIST"]
    counts = sp.csr_matrix([
        [9_997, 10_000, 5_000, 9_999, 500],
        [2, 0, 3, 0, 1],
        [0, 0, 0, 1, 7],
        [1, 0, 0, 0, 0],
    ])
    droplets = pd.DataFrame({
        "donor": ["101", "101", "101", "107", "101"],
        "condition": ["ctrl", "ctrl", "stim", "ctrl", "ctrl"],
        "multiplets": ["singlet", "singlet", "singlet", "singlet", "doublet"],
    })

    table = donor_sex_table(counts, symbols, droplets, genes=["XIST", "RPS4Y1"])

    expected = pd.DataFrame({
        "donor": ["101", "101", "107"],
        "condition": ["ctrl", "stim", "ctrl"],
        "n_singlets": [2, 1, 1],
        "total_umis": [20_000, 5_003, 10_000],
        "xist_umis": [3, 3, 0],
        "y_linked_umis": [0, 0, 1],
        "XIST_per_10k": [1.5, 3 / 5_003 * 1e4, 0.0],
        "RPS4Y1_per_10k": [0.0, 0.0, 1.0],
        "inferred_sex": ["female", "female", "male"],
    })
    pd.testing.assert_frame_equal(table, expected, check_dtype=False)


def test_a_gene_missing_from_the_gene_list_is_an_error_not_a_zero():
    from scdenull.donor_sex import donor_sex_table

    counts = sp.csr_matrix([[5, 5]])
    droplets = pd.DataFrame(
        {"donor": ["101", "107"], "condition": "ctrl", "multiplets": "singlet"}
    )
    with pytest.raises(KeyError, match="UTY"):
        donor_sex_table(counts, ["XIST"], droplets, genes=["XIST", "UTY"])


def test_umi_counts_stay_integers_when_the_matrix_holds_floats():
    from scdenull.donor_sex import donor_sex_table

    counts = sp.csr_matrix([[2.0, 1.0], [0.0, 0.0]])
    droplets = pd.DataFrame(
        {"donor": ["101", "107"], "condition": "ctrl", "multiplets": "singlet"}
    )
    table = donor_sex_table(counts, ["XIST", "UTY"], droplets, genes=["XIST", "UTY"])
    columns = ["total_umis", "xist_umis", "y_linked_umis"]
    assert [table[name].dtype.kind for name in columns] == ["i", "i", "i"]


def test_main_writes_all_donors_and_genes(tmp_path):
    """Downloads the GEO files once (cached under data/) and checks each against
    its recorded SHA-256. Singlet counts: GEO metadata, 12,315 ctrl, 12,364 stim."""
    from scdenull.donor_sex import main

    main(tmp_path)

    table = pd.read_csv(tmp_path / "donor_sex.csv")
    assert (
        len(table),
        table["donor"].nunique(),
        table.groupby("condition")["n_singlets"].sum().to_dict(),
        [name.removesuffix("_per_10k") for name in table if name.endswith("_per_10k")],
    ) == (
        16,
        8,
        {"ctrl": 12_315, "stim": 12_364},
        ["XIST", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "TMSB4Y", "NLGN4Y"],
    )


@pytest.mark.parametrize(
    "index",
    [
        ["CCCC-1", "AAAA-1"],  # same barcodes, other order
        ["AAAA-1"],  # one row missing
    ],
)
def test_metadata_rows_must_line_up_with_the_barcodes(index):
    from scdenull.donor_sex import check_aligned

    with pytest.raises(ValueError, match="do not line up"):
        check_aligned(["AAAA-1", "CCCC-1"], index)
