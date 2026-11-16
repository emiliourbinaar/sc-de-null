"""Figure for the null analysis (PREREG.md section 4).

Every run is one point; the bar is the median over the 35 splits. The balanced
levels share one panel; "all" is drawn in its own panel and labelled unbalanced.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

BALANCED = ["25", "50", "100", "180"]
# (analysis, arm) -> label, colour (colour-blind safe), marker, horizontal offset
SERIES = {
    ("null_split", "cell_level"): ("Cell-level Wilcoxon (each cell an observation)", "#D55E00", "o", -0.25),
    ("null_split", "pseudobulk"): ("Pseudobulk, pydeseq2 (each donor an observation)", "#0072B2", "s", 0.0),
    ("shuffle", "cell_level"): (
        "Shuffle control: cell-level test, labels permuted across cells", "#6E6E6E", "^", 0.25,
    ),
}


def _draw(axis, table: pd.DataFrame, levels: list[str], rng: np.random.Generator) -> None:
    for position, level in enumerate(levels):
        for (analysis, arm), (_, colour, marker, offset) in SERIES.items():
            runs = table[
                (table["analysis"] == analysis)
                & (table["arm"] == arm)
                & (table["level"].astype(str) == level)
            ]
            if runs.empty:
                continue
            values = runs["n_significant"].to_numpy(dtype=float)
            x = position + offset + rng.uniform(-0.08, 0.08, len(values))
            axis.scatter(x, values, s=14, color=colour, marker=marker, alpha=0.45, linewidths=0)
            median = np.median(values)
            axis.plot([position + offset - 0.11, position + offset + 0.11], [median, median],
                      color="black", linewidth=2.2, solid_capstyle="butt", zorder=3)
    axis.set_xticks(range(len(levels)), levels)
    axis.set_xlim(-0.6, len(levels) - 0.4)
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#DDDDDD", linewidth=0.6)
    axis.set_axisbelow(True)


def plot_null(table: pd.DataFrame, path: Path, unbalanced_range: tuple[int, int]) -> Figure:
    """Draw the figure, save it to path and return it.

    unbalanced_range: fewest and most cells per donor at the "all" level.
    """
    rng = np.random.default_rng(0)  # jitter only
    n_tested = int(table["n_genes_tested"].iloc[0])
    figure, (balanced, unbalanced) = plt.subplots(
        1, 2, figsize=(9.5, 5.2), sharey=True, gridspec_kw={"width_ratios": [4, 1.25]}
    )
    _draw(balanced, table, BALANCED, rng)
    _draw(unbalanced, table, ["all"], rng)

    # Linear from 0 to 1, logarithmic above, so runs with no discovery are visible.
    balanced.set_yscale("symlog", linthresh=1, linscale=0.4)
    top = max(10, table["n_significant"].max())
    ticks = [0, 1] + [10**k for k in range(1, int(np.ceil(np.log10(top))) + 1)]
    balanced.set_yticks(ticks, [f"{t:,}" for t in ticks])
    balanced.set_ylim(-0.35, ticks[-1] * 1.3)
    balanced.set_ylabel(f"Genes called significant per split\n(BH 5%, of {n_tested:,} tested)")
    balanced.set_xlabel("Cells per donor (balanced: every donor contributes the same number)")
    low, high = unbalanced_range
    unbalanced.set_xlabel(f"unbalanced:\n{low:,} to {high:,}\ncells per donor")
    unbalanced.tick_params(left=False)

    handles = [
        Line2D([], [], linestyle="", marker=marker, color=colour, markersize=6, label=label)
        for label, colour, marker, _ in SERIES.values()
    ]
    handles.append(Line2D([], [], color="black", linewidth=2.2, label="Median of the 35 splits"))
    figure.suptitle(
        "No real difference between the groups: 35 ways to split 8 control donors 4 vs 4",
        x=0.012, y=0.985, ha="left", fontsize=11, fontweight="bold",
    )
    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.005, 0.945),
                  frameon=False, fontsize=8.5, ncols=2, columnspacing=2.0)
    figure.text(
        0.01, 0.01,
        "Control CD4 T cells, Kang et al. 2018. Each point is one split; the 35 splits reuse "
        "the same 8 donors and are not independent.",
        fontsize=7.5, color="#444444",
    )
    figure.tight_layout(rect=(0, 0.03, 1, 0.84))
    figure.savefig(path, dpi=200)
    return figure
