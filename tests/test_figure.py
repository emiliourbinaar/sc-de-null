"""The null-analysis figure, drawn from a hand-made results table."""

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pandas as pd

from scdenull.figure import plot_null


def fake_table():
    rng = np.random.default_rng(0)
    blocks = []
    for level in ["25", "50", "100", "180", "all"]:
        for analysis, arm, mean in [
            ("null_split", "cell_level", 40), ("null_split", "pseudobulk", 0.2), ("shuffle", "cell_level", 0.1),
        ]:
            if analysis == "shuffle" and level not in ("180", "all"):
                continue
            blocks.append(pd.DataFrame({
                "analysis": analysis, "arm": arm, "level": level, "split_id": range(35),
                "n_genes_tested": 6196, "n_significant": rng.poisson(mean, 35), "status": "ok",
            }))
    return pd.concat(blocks, ignore_index=True)


def test_figure_separates_the_unbalanced_level_and_shows_every_run(tmp_path):
    path = tmp_path / "null.png"
    figure = plot_null(fake_table(), path, unbalanced_range=(180, 1216))

    assert path.stat().st_size > 10_000
    balanced, unbalanced = figure.axes
    assert [t.get_text() for t in balanced.get_xticklabels()] == ["25", "50", "100", "180"]
    assert "unbalanced" in unbalanced.get_xlabel() and "180" in unbalanced.get_xlabel()
    # Every run is drawn: 4 levels x 2 arms + shuffle at 180 on the left;
    # 2 arms + shuffle on the right; 35 points each.
    def n_points(axis):
        return sum(len(c.get_offsets()) for c in axis.collections)

    assert n_points(balanced) == 35 * 9
    assert n_points(unbalanced) == 35 * 3
    legend = [t.get_text() for t in figure.legends[0].get_texts()]
    assert any("Shuffle" in text for text in legend)
