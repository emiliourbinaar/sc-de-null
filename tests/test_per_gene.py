"""Per-gene result storage (PREREG amendment 2026-11-16)."""

import numpy as np
import pandas as pd
import pytest

from scdenull.per_gene import COLUMNS, per_gene_writer, read_per_gene


def test_per_gene_file_reads_back_exactly_and_is_never_overwritten(tmp_path):
    """Gene names that pandas would read as missing ("NA", "null") survive, and
    p-values come back bit for bit."""
    table = pd.DataFrame(
        {
            "pvalue": [0.1 + 0.2, np.nan, 1e-300],
            "padj": [1 / 3, np.nan, 3e-300],
            "padj_native": [0.5, np.nan, 0.1],  # not stored
            "direction": ["A", "", "B"],
        },
        index=pd.Index(["NA", "null", "XIST"], name="gene"),
    )
    first = {"analysis": "null_split", "arm": "pseudobulk", "level": "180", "split_id": 3}
    second = first | {"level": "all", "split_id": 4}

    path = tmp_path / "per_gene.csv.gz"
    with per_gene_writer(path) as write:
        write(first, table)
        write(second, table)

    stored = read_per_gene(path)
    assert list(stored.columns) == COLUMNS
    assert len(stored) == 6
    assert list(stored["gene"]) == ["NA", "null", "XIST"] * 2
    assert list(stored["level"]) == ["180"] * 3 + ["all"] * 3
    assert list(stored["split_id"]) == [3] * 3 + [4] * 3
    assert list(stored["direction"]) == ["A", "", "B"] * 2
    for column in ["pvalue", "padj"]:
        np.testing.assert_array_equal(stored[column][:3].to_numpy(), table[column].to_numpy())

    with pytest.raises(FileExistsError):
        with per_gene_writer(path):
            pass
    assert len(read_per_gene(path)) == 6  # untouched
