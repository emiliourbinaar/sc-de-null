"""Per-gene results of every run, as one gzip-compressed CSV per analysis
(PREREG amendment 2026-11-16)."""

from __future__ import annotations

import gzip
from collections.abc import Callable, Iterator
from contextlib import contextmanager
from pathlib import Path

import pandas as pd

RUN_KEYS = ["analysis", "arm", "level", "split_id"]
COLUMNS = [*RUN_KEYS, "gene", "pvalue", "padj", "direction"]


@contextmanager
def per_gene_writer(path: Path) -> Iterator[Callable[[dict, pd.DataFrame], None]]:
    """Open a new per-gene file and yield write(row, table).

    The file must not exist: each real run happens once. Floats are written
    with full precision, so they read back unchanged.
    """
    with gzip.open(path, "xt", newline="") as handle:  # "x": fail if the file exists
        handle.write(",".join(COLUMNS) + "\n")

        def write(row: dict, table: pd.DataFrame) -> None:
            out = table[["pvalue", "padj", "direction"]].reset_index()
            for position, key in enumerate(RUN_KEYS):
                out.insert(position, key, row[key])
            out.to_csv(handle, header=False, index=False)

        yield write


def read_per_gene(path: Path) -> pd.DataFrame:
    """Read a per-gene file. Only an empty p-value field is a missing value:
    pandas' default would also turn gene names such as "NA" into missing."""
    return pd.read_csv(
        path,
        keep_default_na=False,
        # split_id is empty for a run without a split (paired positive control).
        na_values={"pvalue": [""], "padj": [""], "split_id": [""]},
        dtype={"analysis": str, "arm": str, "level": str, "split_id": "Int64", "gene": str,
               "direction": str},
    )
