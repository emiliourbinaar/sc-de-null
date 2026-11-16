"""The two DE arms (PREREG.md 3.5 and 3.6) on synthetic counts only."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from scdenull.de import cell_level, pseudobulk_de, welch_logcpm
from scdenull.pseudobulk import pseudobulk

# --- Synthetic generator -----------------------------------------------------
# Not a model of real data. Cells belong to donors; donors d0..d3 are group A
# and d4..d7 are group B. A gene's mean count in a cell is
#
#   base[gene] * exp(donor_effect[donor, gene]) * 2**(lfc if planted and group B)
#              * cell_size[cell]
#
# and the count is Poisson around that mean.


@dataclass
class Synthetic:
    counts: sp.csr_matrix  # cells x genes, integer
    barcodes: np.ndarray
    donors: np.ndarray  # donor id per cell
    groups: np.ndarray  # "A" or "B" per cell
    genes: list[str]
    donor_group: pd.Series  # donor id -> "A" or "B"


def make_counts(
    seed: int,
    *,
    n_donors: int = 8,
    cells_per_donor: int = 100,
    n_genes: int = 300,
    donor_sd: float = 0.0,
    planted: tuple[int, ...] = (),
    lfc: float = 2.0,
) -> Synthetic:
    """donor_sd: SD of the per-donor, per-gene log effect (0 = identical donors).
    planted: indices of genes that are 2**lfc times higher in group B."""
    rng = np.random.default_rng(seed)
    donor_ids = [f"d{i}" for i in range(n_donors)]
    donor_group = pd.Series(
        ["A"] * (n_donors // 2) + ["B"] * (n_donors - n_donors // 2), index=donor_ids
    )
    base = np.exp(rng.uniform(np.log(0.2), np.log(20), n_genes))
    donor_effect = rng.normal(0, 1, (n_donors, n_genes)) * donor_sd
    group_effect = np.zeros(n_genes)
    group_effect[list(planted)] = lfc * np.log(2)

    blocks, donors = [], []
    for i, donor in enumerate(donor_ids):
        in_b = donor_group[donor] == "B"
        mean = base * np.exp(donor_effect[i] + group_effect * in_b)
        cell_size = rng.lognormal(0, 0.3, cells_per_donor)
        blocks.append(rng.poisson(mean[None, :] * cell_size[:, None]))
        donors += [donor] * cells_per_donor
    donors = np.array(donors)
    return Synthetic(
        counts=sp.csr_matrix(np.vstack(blocks)),
        barcodes=np.array([f"cell{i:05d}" for i in range(len(donors))]),
        donors=donors,
        groups=donor_group[donors].to_numpy(),
        genes=[f"gene{i:03d}" for i in range(n_genes)],
        donor_group=donor_group,
    )


# --- Tests -------------------------------------------------------------------

PLANTED = tuple(range(20))


def significant_genes(result):
    return set(result.table.index[result.table["padj"] < 0.05])


def test_cell_level_recovers_a_planted_group_effect():
    data = make_counts(seed=0, donor_sd=0.2, planted=PLANTED)
    universe = data.genes[:250]  # the arm normalises on all genes, tests these
    result = cell_level(data.counts, data.groups, data.genes, universe)

    found = significant_genes(result) & {data.genes[i] for i in PLANTED}
    assert len(found) >= 18
    assert list(result.table.index) == universe
    assert result.n_tested == 250
    assert result.n_significant == len(significant_genes(result))


def test_cell_level_equals_prereg_3_5_computed_by_hand():
    """Independent recomputation with numpy and scipy, no scanpy: scale every
    cell to 10,000 counts over ALL genes, log1p, tie-corrected two-sided
    Wilcoxon rank-sum (normal approximation, no continuity correction) per
    universe gene, then Benjamini-Hochberg across the universe."""
    from scipy.stats import false_discovery_control, mannwhitneyu

    data = make_counts(seed=1, cells_per_donor=30, n_genes=60, donor_sd=0.3)
    universe = data.genes[10:50]
    result = cell_level(data.counts, data.groups, data.genes, universe)

    raw = data.counts.toarray().astype(np.float64)
    # Same order of arithmetic as scanpy: count / (library size / 10,000). The
    # order matters: two cells whose values are equal on paper (2/1000 and
    # 4/2000) can round to different floats under a different order, and a
    # broken tie changes a rank-based p-value in the third digit.
    logged = np.log1p(raw / (raw.sum(axis=1, keepdims=True) / 1e4))[:, 10:50]
    in_a = data.groups == "A"
    pvalues = mannwhitneyu(
        logged[in_a], logged[~in_a], alternative="two-sided", method="asymptotic",
        use_continuity=False, axis=0,
    ).pvalue
    np.testing.assert_allclose(result.table["pvalue"], pvalues, rtol=1e-4)
    np.testing.assert_allclose(
        result.table["padj"], false_discovery_control(pvalues, method="bh"), rtol=1e-4
    )


def donor_sums(data, universe):
    """Pseudobulk table (donors x universe genes) for a synthetic data set."""
    return pseudobulk(data.counts, data.donors, data.genes)[universe]


def library_sizes(data):
    """Each donor's total count over ALL genes (the fallback's CPM denominator)."""
    return pseudobulk(data.counts, data.donors, data.genes).sum(axis=1)


def test_welch_fallback_recovers_a_planted_group_effect():
    data = make_counts(seed=0, donor_sd=0.2, planted=PLANTED)
    universe = data.genes[:250]
    result = welch_logcpm(donor_sums(data, universe), library_sizes(data), data.donor_group)

    found = significant_genes(result) & {data.genes[i] for i in PLANTED}
    assert len(found) >= 18
    assert list(result.table.index) == universe
    assert result.n_tested == 250


def run_arm(arm, data):
    """Run one arm on a synthetic data set, testing every gene."""
    if arm == "cell_level":
        return cell_level(data.counts, data.groups, data.genes, data.genes)
    if arm == "pseudobulk":
        return pseudobulk_de(donor_sums(data, data.genes), data.donor_group)
    return welch_logcpm(donor_sums(data, data.genes), library_sizes(data), data.donor_group)


ARMS = ["cell_level", "pseudobulk", "welch"]
N_GENES = 300  # make_counts default


@pytest.mark.parametrize("arm", ARMS)
def test_no_donor_effect_and_no_group_effect_gives_few_or_no_discoveries(arm):
    """Identical donors, no planted genes: nothing to find. With BH at 5% a
    calibrated test gives no discovery in about 19 of 20 data sets."""
    counts = [run_arm(arm, make_counts(seed)).n_significant for seed in range(5)]
    assert max(counts) <= 0.01 * N_GENES, counts
    assert sum(c > 0 for c in counts) <= 1, counts


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_donor_effect_without_group_effect_fools_cell_level_but_not_pseudobulk(seed):
    """Donors differ from each other, but the two groups do not differ by
    construction. This is the project's claim in miniature."""
    data = make_counts(seed, donor_sd=0.5)
    assert run_arm("cell_level", data).n_significant >= 0.10 * N_GENES
    assert run_arm("pseudobulk", data).n_significant <= 0.01 * N_GENES
    assert run_arm("welch", data).n_significant <= 0.01 * N_GENES


@pytest.mark.parametrize("arm", ARMS)
def test_gene_without_a_p_value_is_tested_and_not_significant(arm):
    """A gene with zero counts in every cell has no defined test statistic."""
    from scipy.stats import false_discovery_control

    data = make_counts(seed=0, donor_sd=0.2, planted=PLANTED)
    dense = data.counts.toarray()
    dense[:, 100] = 0
    data.counts = sp.csr_matrix(dense)
    result = run_arm(arm, data)
    pvalue, padj = result.table["pvalue"], result.table["padj"]

    assert np.isnan(pvalue["gene100"]) and np.isnan(padj["gene100"])
    assert result.n_tested == N_GENES  # still counted as tested
    assert result.n_no_pvalue == pvalue.isna().sum() >= 1
    assert "gene100" not in significant_genes(result)
    assert result.n_significant == (padj < 0.05).sum()

    # Every arm corrects over the whole universe; a missing p-value enters as 1.
    has_p = pvalue.notna()
    expected = false_discovery_control(pvalue.fillna(1.0), method="bh")[has_p]
    np.testing.assert_allclose(padj[has_p], expected, rtol=1e-6)


def test_pseudobulk_gives_no_p_value_to_a_gene_driven_by_one_donor():
    """pydeseq2's Cook's outlier filter (cooks_filter=True, PREREG 3.6)."""
    data = make_counts(seed=0, donor_sd=0.2)
    sums = donor_sums(data, data.genes)
    sums.loc["d2", "gene101"] = sums["gene101"].max() * 200
    result = pseudobulk_de(sums, data.donor_group)

    assert np.isnan(result.table.loc["gene101", "pvalue"])
    assert "gene101" not in significant_genes(result)
    assert result.n_no_pvalue >= 1 and result.n_tested == N_GENES


def test_pseudobulk_primary_bh_covers_the_universe_and_native_column_is_pydeseq2s():
    """PREREG amendment 2026-11-14, point 3. One gene is removed by the Cook's
    filter, so pydeseq2's own correction covers one gene fewer than ours."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    from scipy.stats import false_discovery_control

    data = make_counts(seed=0, donor_sd=0.2, planted=PLANTED)
    sums = donor_sums(data, data.genes)
    sums.loc["d2", "gene101"] = sums["gene101"].max() * 200
    result = pseudobulk_de(sums, data.donor_group)
    table = result.table

    assert np.isnan(table.loc["gene101", "pvalue"])  # Cook's-filtered
    # Primary: BH over all 300 universe genes, the missing p-value entering as 1.
    has_p = table["pvalue"].notna()
    over_universe = false_discovery_control(table["pvalue"].fillna(1.0), method="bh")
    np.testing.assert_allclose(table["padj"][has_p], over_universe[has_p], rtol=1e-9)
    assert np.isnan(table.loc["gene101", "padj"])
    assert result.n_significant == (table["padj"] < 0.05).sum()

    # Native: exactly what pydeseq2 returns with the registered settings.
    dds = DeseqDataSet(
        counts=sums, metadata=pd.DataFrame({"group": data.donor_group}),
        design="~group", quiet=True,
    )
    dds.deseq2()
    stats = DeseqStats(
        dds, contrast=["group", "A", "B"], alpha=0.05, independent_filter=False,
        cooks_filter=True, quiet=True,
    )
    stats.summary()
    native = stats.results_df["padj"]
    np.testing.assert_allclose(table["padj_native"], native, rtol=1e-12, equal_nan=True)
    assert result.n_significant_native == (native < 0.05).sum()
    # The two corrections differ here, and the universe one is the stricter.
    assert (table["padj"][has_p] >= table["padj_native"][has_p]).all()
    assert (table["padj"][has_p] > table["padj_native"][has_p]).any()


def test_pseudobulk_passes_the_registered_settings_to_pydeseq2(monkeypatch):
    import scdenull.de as de

    seen = {}

    class SpyDataSet(de.DeseqDataSet):
        def __init__(self, **kwargs):
            seen["dataset"] = kwargs
            super().__init__(**kwargs)

    class SpyStats(de.DeseqStats):
        def __init__(self, dds, **kwargs):
            seen["stats"] = kwargs
            super().__init__(dds, **kwargs)

    monkeypatch.setattr(de, "DeseqDataSet", SpyDataSet)
    monkeypatch.setattr(de, "DeseqStats", SpyStats)
    data = make_counts(seed=0, n_genes=60)
    pseudobulk_de(donor_sums(data, data.genes), data.donor_group)

    assert seen["dataset"]["design"] == "~group"
    assert seen["dataset"]["fit_type"] == "parametric"
    assert seen["dataset"]["size_factors_fit_type"] == "ratio"
    assert seen["stats"]["contrast"] == ["group", "A", "B"]
    assert seen["stats"]["alpha"] == 0.05
    assert seen["stats"]["independent_filter"] is False
    assert seen["stats"]["cooks_filter"] is True


def test_welch_fallback_equals_the_formula_by_hand():
    """Two genes, eight donors: log2(CPM + 1) with the library size over ALL
    genes, then Welch's t-test written out, then BH over the two genes."""
    from scipy.stats import t as student_t

    donors = [f"d{i}" for i in range(8)]
    group = pd.Series(["A"] * 4 + ["B"] * 4, index=donors)
    sums = pd.DataFrame(
        {"g1": [10, 12, 9, 14, 30, 41, 28, 35], "g2": [5, 7, 6, 4, 6, 5, 8, 4]},
        index=donors,
    )
    library = pd.Series([1000, 1200, 900, 1500, 1100, 1300, 950, 1250], index=donors)
    result = welch_logcpm(sums, library, group)

    pvalues = []
    for gene in ["g1", "g2"]:
        value = np.log2(sums[gene] / library * 1e6 + 1)
        a, b = value[:4], value[4:]
        se2_a, se2_b = a.var(ddof=1) / 4, b.var(ddof=1) / 4
        t_stat = (a.mean() - b.mean()) / np.sqrt(se2_a + se2_b)
        df = (se2_a + se2_b) ** 2 / (se2_a**2 / 3 + se2_b**2 / 3)
        pvalues.append(2 * student_t.sf(abs(t_stat), df))
    np.testing.assert_allclose(result.table["pvalue"], pvalues, rtol=1e-9)
    # BH with two genes: the smaller p is doubled, the larger is unchanged.
    expected = [min(2 * min(pvalues), max(pvalues)), max(pvalues)]
    np.testing.assert_allclose(sorted(result.table["padj"]), expected, rtol=1e-9)


@pytest.mark.parametrize("arm", ["cell_level", "pseudobulk"])
def test_direction_names_the_group_with_the_higher_expression(arm):
    """Per-gene output stores a direction: "A" or "B", the group the test
    statistic favours; empty for a gene without a p-value. Genes 0-9 are planted
    higher in B; flipping the labels must flip every direction."""
    data = make_counts(seed=0, donor_sd=0.2, planted=tuple(range(10)))
    dense = data.counts.toarray()
    dense[:, 100] = 0
    data.counts = sp.csr_matrix(dense)
    direction = run_arm(arm, data).table["direction"]

    assert (direction[data.genes[:10]] == "B").all()
    assert direction["gene100"] == ""
    assert set(direction) <= {"A", "B", ""}

    data.groups = np.where(data.groups == "A", "B", "A")
    data.donor_group = data.donor_group.map({"A": "B", "B": "A"})
    flipped = run_arm(arm, data).table["direction"]
    assert (flipped[data.genes[:10]] == "A").all()
    opposite = direction.map({"A": "B", "B": "A", "": ""})
    assert (flipped == opposite).all()


def test_paired_pseudobulk_design_uses_the_pairing(monkeypatch):
    """PREREG 3.8, secondary: every donor gives one sample per condition and the
    design is ~replicate + group ("group" is the registered `label`). Donors
    differ a lot and the planted condition effect is small, so the unpaired
    design misses genes that the paired one finds."""
    import scdenull.de as de

    rng = np.random.default_rng(0)
    n_donors, n_genes, planted = 8, 300, np.arange(20)
    donors = [f"d{i}" for i in range(n_donors)]
    base = np.exp(rng.uniform(np.log(50), np.log(2000), n_genes))
    donor_effect = np.exp(rng.normal(0, 0.7, (n_donors, n_genes)))
    condition_effect = np.ones(n_genes)
    condition_effect[planted] = 2**0.6  # higher in B
    means = np.vstack([base * donor_effect, base * donor_effect * condition_effect])
    # Sample-level noise (about 10%) on top of Poisson counting noise. Without
    # it the only noise is counting noise, and a size-factor error well under
    # 1% is then enough to make high-count genes look significant.
    means = means * rng.lognormal(0, 0.1, means.shape)
    genes = [f"gene{i:03d}" for i in range(n_genes)]
    samples = [f"{d}_A" for d in donors] + [f"{d}_B" for d in donors]
    sums = pd.DataFrame(rng.poisson(means), index=samples, columns=genes)
    group = pd.Series(["A"] * n_donors + ["B"] * n_donors, index=samples)
    replicate = pd.Series(donors * 2, index=samples)

    designs = []

    class SpyDataSet(de.DeseqDataSet):
        def __init__(self, **kwargs):
            designs.append(kwargs["design"])
            super().__init__(**kwargs)

    monkeypatch.setattr(de, "DeseqDataSet", SpyDataSet)
    unpaired = pseudobulk_de(sums, group)
    paired = pseudobulk_de(sums, group, replicate=replicate)

    assert designs == ["~group", "~replicate + group"]
    planted_genes = {genes[i] for i in planted}
    assert len(significant_genes(paired) & planted_genes) >= 18
    assert len(significant_genes(unpaired) & planted_genes) <= 5
    assert (paired.table.loc[sorted(planted_genes), "direction"] == "B").all()
    # The other 280 genes are null. In five such data sets pydeseq2 called 0 to 5
    # of them (about 6-7% have p < 0.05: the Wald test is mildly liberal with 7
    # residual degrees of freedom), so this is a loose bound, not a calibration test.
    assert len(significant_genes(paired) - planted_genes) <= 10


def test_pseudobulk_recovers_a_planted_group_effect():
    data = make_counts(seed=0, donor_sd=0.2, planted=PLANTED)
    universe = data.genes[:250]
    result = pseudobulk_de(donor_sums(data, universe), data.donor_group)

    found = significant_genes(result) & {data.genes[i] for i in PLANTED}
    assert len(found) >= 18
    assert list(result.table.index) == universe
    assert result.n_tested == 250
    assert result.n_significant == len(significant_genes(result))
