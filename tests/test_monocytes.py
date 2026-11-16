"""Secondary analysis on CD14+ monocytes (PREREG.md 3.9)."""

import pandas as pd


def test_real_monocyte_inputs_and_settings_are_the_registered_ones():
    """Loads the real control CD14+ monocytes and counts cells and genes only;
    no statistical test is run. Numbers as written in PREREG 3.9."""
    from scdenull import monocytes
    from scdenull.run_null import load_null_inputs

    inputs = load_null_inputs(monocytes.CELL_TYPE)
    assert (inputs.counts.shape[0], len(inputs.universe)) == monocytes.REGISTERED_SIZES
    assert monocytes.REGISTERED_SIZES == (2932, 6484)
    per_donor = pd.Series(inputs.donors).value_counts()
    assert len(per_donor) == 8 and (per_donor.min(), per_donor.max()) == (126, 859)
    assert monocytes.LEVELS == (25, 50, 100, "all")
    assert monocytes.SHUFFLE_LEVELS == ()  # no shuffle control for this cell type
    assert monocytes.ANALYSIS == "null_split_monocytes"
