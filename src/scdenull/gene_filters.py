"""Count genes kept by candidate gene-universe filters. Runs no statistical test.

Every rule is evaluated once on all cells of one population (raw counts). The
rule chosen in PREREG.md fixes the gene list used at every subsampling level and
in both arms. The null analyses use control cells only; the positive control
uses the same rule re-evaluated on ctrl + stim cells.

Usage: uv run python -m scdenull.gene_filters
Writes results/gene_filter_candidates.csv.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from scdenull.load import (
    CELLTYPE_COL,
    CONDITION_COL,
    CONTROL_LEVEL,
    DONOR_COL,
    REPO_ROOT,
    load_kang,
)

# (cell type, conditions included)
POPULATIONS = [
    ("CD4 T cells", [CONTROL_LEVEL]),
    ("CD14+ Monocytes", [CONTROL_LEVEL]),
    ("CD4 T cells", [CONTROL_LEVEL, "stim"]),
]


def candidate_masks(counts, donors: np.ndarray) -> dict[str, np.ndarray]:
    """Boolean keep-mask over genes for each candidate rule.

    counts: cells x genes sparse matrix of raw counts; donors: donor id per cell.
    Pseudobulk rules sum over all the cells given for a donor (when two
    conditions are included, a donor's cells from both are pooled).
    """
    n_cells = counts.shape[0]
    n_detected = np.asarray((counts > 0).sum(axis=0)).ravel()
    pseudobulk = np.vstack(
        [np.asarray(counts[donors == d].sum(axis=0)).ravel() for d in np.unique(donors)]
    )
    return {
        "detected in >= 10 cells": n_detected >= 10,
        "detected in >= 1% of cells": n_detected >= 0.01 * n_cells,
        "detected in >= 5% of cells": n_detected >= 0.05 * n_cells,
        "detected in >= 10% of cells": n_detected >= 0.10 * n_cells,
        "pseudobulk total >= 10 summed over donors": pseudobulk.sum(axis=0) >= 10,
        "pseudobulk count >= 10 in every donor": (pseudobulk >= 10).all(axis=0),
    }


def main(results: Path = REPO_ROOT / "results") -> None:
    """Write gene_filter_candidates.csv to `results`."""
    adata = load_kang()
    rows = []
    for cell_type, conditions in POPULATIONS:
        keep = adata.obs[CONDITION_COL].isin(conditions) & (
            adata.obs[CELLTYPE_COL] == cell_type
        )
        sub = adata[keep.to_numpy()]
        masks = candidate_masks(sub.X.tocsr(), sub.obs[DONOR_COL].to_numpy())
        xist = sub.var_names.get_loc("XIST")
        for rule, mask in masks.items():
            rows.append(
                {
                    "cell_type": cell_type,
                    "conditions": "+".join(conditions),
                    "n_cells": sub.n_obs,
                    "n_genes_in_file": sub.n_vars,
                    "rule": rule,
                    "n_genes_kept": int(mask.sum()),
                    "xist_kept": bool(mask[xist]),
                }
            )
    table = pd.DataFrame(rows)
    table.to_csv(results / "gene_filter_candidates.csv", index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
