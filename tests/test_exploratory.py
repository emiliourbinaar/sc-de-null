"""Exploratory per-gene description (PREREG amendment 2026-11-16, post hoc)."""

import numpy as np
import pandas as pd

from scdenull.exploratory import called_genes


def per_gene_rows(arm, level, gene, padj, direction, analysis="null_split"):
    """One gene's stored results in splits 0, 1, 2, ... (NaN padj = no p-value)."""
    padj = np.array(padj, dtype=float)
    return pd.DataFrame(
        {
            "analysis": analysis, "arm": arm, "level": level,
            "split_id": pd.array(range(len(padj)), dtype="Int64"), "gene": gene,
            "pvalue": padj / 10, "padj": padj, "direction": direction,
        }
    )


def test_exploratory_files_are_written_and_labelled_as_exploratory(tmp_path):
    """End to end on synthetic data: stored per-gene results in, two files per
    arm and level out, every file name starting with "exploratory_"."""
    from test_de import make_counts

    from scdenull.exploratory import write_exploratory
    from scdenull.per_gene import per_gene_writer, read_per_gene
    from scdenull.pseudobulk import pseudobulk
    from scdenull.run_null import null_runs

    data = make_counts(seed=0, n_donors=4, cells_per_donor=40, n_genes=60, donor_sd=0.5)
    stored = tmp_path / "per_gene.csv.gz"
    with per_gene_writer(stored) as store:
        list(null_runs(data.counts, data.barcodes, data.donors, data.genes, data.genes[:50],
                       levels=[20, "all"], shuffle_levels=[], on_result=store))
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    printed = write_exploratory(
        read_per_gene(stored), data.counts, data.barcodes, data.donors, data.genes, out_dir,
        cases=[("pseudobulk", 20), ("cell_level", "all")], n_top=5,
    )

    assert sorted(path.name for path in out_dir.iterdir()) == [
        "exploratory_cell_level_all_called_genes.csv",
        "exploratory_cell_level_all_top_genes_by_donor.csv",
        "exploratory_pseudobulk_20_called_genes.csv",
        "exploratory_pseudobulk_20_top_genes_by_donor.csv",
    ]
    assert printed.startswith("EXPLORATORY")
    called = pd.read_csv(out_dir / "exploratory_cell_level_all_called_genes.csv")
    top = pd.read_csv(out_dir / "exploratory_cell_level_all_top_genes_by_donor.csv")
    assert len(called) > 5 and len(top) == 5  # donor effects fool the cell-level test
    assert list(top["gene"]) == list(called["gene"][:5])
    assert list(top["n_splits_called"]) == list(called["n_splits_called"][:5])
    sums = pseudobulk(data.counts, data.donors, data.genes)  # "all": every cell
    assert list(top["count_d0"]) == list(sums.loc["d0", list(top["gene"])])
    assert "cpm_d3" in top.columns


def test_per_donor_values_are_summed_counts_and_counts_per_million():
    """For the genes asked for, in the order asked: each donor's summed raw
    count and that count per million of the donor's total over ALL genes."""
    from scdenull.exploratory import donor_values

    counts = np.array(
        [
            [1, 0, 9],  # donor d1
            [2, 0, 8],
            [0, 5, 5],  # donor d2
            [4, 5, 1],
        ]
    )
    donors = np.array(["d1", "d1", "d2", "d2"])
    table = donor_values(counts, donors, ["G1", "G2", "G3"], top_genes=["G3", "G1"])

    assert list(table["gene"]) == ["G3", "G1"]
    assert list(table.columns) == ["gene", "count_d1", "count_d2", "cpm_d1", "cpm_d2"]
    assert list(table["count_d1"]) == [17, 3] and list(table["count_d2"]) == [6, 4]
    np.testing.assert_allclose(table["cpm_d1"], [17 / 20 * 1e6, 3 / 20 * 1e6])
    np.testing.assert_allclose(table["cpm_d2"], [6 / 20 * 1e6, 4 / 20 * 1e6])


def test_called_genes_lists_each_gene_with_its_number_of_splits():
    per_gene = pd.concat(
        [
            per_gene_rows("pseudobulk", "180", "G1", [0.01, 0.04, 0.2], ["A", "B", "A"]),
            per_gene_rows("pseudobulk", "180", "G2", [0.5, np.nan, 0.03], ["A", "", "B"]),
            per_gene_rows("pseudobulk", "180", "G3", [0.5, 0.06, 0.05], ["A", "B", "B"]),
            # Other levels, arms and analyses are not part of this table.
            per_gene_rows("pseudobulk", "all", "G3", [0.001, 0.001, 0.001], ["A", "A", "A"]),
            per_gene_rows("cell_level", "180", "G3", [0.001, 0.001, 0.001], ["A", "A", "A"]),
            per_gene_rows("cell_level", "180", "G3", [0.001] * 3, ["A"] * 3, analysis="shuffle"),
        ],
        ignore_index=True,
    )
    table = called_genes(per_gene, "pseudobulk", "180")

    assert list(table["gene"]) == ["G1", "G2"]  # most splits first; G3 is never below 0.05
    assert list(table["n_splits_called"]) == [2, 1]
    assert list(table["n_called_higher_in_a"]) == [1, 0]
    assert list(table["n_called_higher_in_b"]) == [1, 1]
    assert list(table["min_padj"]) == [0.01, 0.03]
    assert list(table["n_splits_without_pvalue"]) == [0, 1]
    assert list(table["split_ids_called"]) == ["0;1", "2"]
