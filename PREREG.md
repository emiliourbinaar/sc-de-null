# Pre-registration: sc-de-null

This file is committed before any differential expression (DE) test is run on
the real data. The commit hash is then recorded in `LOG.md`. Any later change is
added under "Amendments" with a date and a reason; nothing above that section is
edited after the commit.

## 1. What this is

A replication and extension, on one dataset, of the null-comparison analysis in
Squair et al. 2021 (*Nat Commun*, "Confronting false discoveries in single-cell
differential expression").

Question: when donors are split into two groups with no biological difference
by construction, how many genes does a cell-level DE test call significant
compared with a donor-level (pseudobulk) test, and how does that number change
with cells per donor?

Meaning of "false discovery" here: in a 4-vs-4 split of control donors the two
sets of cells can differ, because donors differ. A significant gene is a false
discovery *with respect to the group label*: the difference is not caused by the
label and would not be expected to hold for a new set of donors.

## 2. Data

Kang et al. 2018 PBMC data (GEO GSE96583), as the h5ad served at
`https://ndownloader.figshare.com/files/34464122`, SHA-256
`e6a5adac64dcdeb36eaba27db49b63e0c64bb0ed4a64c6705971506b41c39830`.
What the file contains is recorded in `results/inspection.md`:

- donor: `obs["replicate"]` (8 donors); condition: `obs["label"]` (`ctrl`,
  `stim`); cell type: `obs["cell_type"]` (8 types, taken as distributed);
- raw integer counts in `adata.X` (no `.raw`, no layers); 15,706 genes, already
  filtered upstream of this project.

Software: Python 3.13, scanpy 1.12.5, pydeseq2 0.5.4, scipy 1.18.1; every
package version is pinned in `uv.lock` at the commit of this file. CPU only.

## 3. Fixed design

### 3.1 Cells

CD4 T cells, control (`ctrl`) cells only. Justification: it is the cell type
with the most control cells in its smallest donor (180; the next is CD14+
monocytes with 126), see the `ctrl` table in `results/inspection.md`.

### 3.2 Gene universe

One filter rule, evaluated once on raw counts of all 5,560 control CD4 T cells.
The resulting gene list is used unchanged at every subsampling level, in every
split, and in both arms of the null analysis and the shuffle control.

Rule: a gene is kept if it has count > 0 in at least 1% of the 5,560 control
CD4 T cells (6,196 genes).

Options that were considered and how many of the 15,706 genes each keeps
(`results/gene_filter_candidates.csv`, from `python -m scdenull.gene_filters`):

| Rule (on all control CD4 T cells) | Genes kept | XIST kept |
|---|---|---|
| detected (count > 0) in >= 10 cells | 10,044 | yes |
| detected in >= 1% of cells | 6,196 | yes |
| detected in >= 5% of cells | 2,260 | no |
| detected in >= 10% of cells | 1,123 | no |
| pseudobulk total >= 10 summed over the 8 donors | 10,156 | yes |
| pseudobulk count >= 10 in every donor | 2,104 | no |

### 3.3 Donor splits

All 35 unique 4-vs-4 splits of the 8 donors (C(8,4) / 2; a split and its mirror
image are the same split). Donors are sorted by ID string; group A is the group
containing the first donor; splits are numbered 0-34 in
`itertools.combinations` order of group A's other three members.

### 3.4 Subsampling (dose)

Levels: 25, 50, 100, 180 cells per donor, and "all".

- 25-180 are **balanced** levels: every donor contributes the same number of
  cells.
- "all" is the **unbalanced** level: every control CD4 T cell, 180 to 1,216 per
  donor. It is labelled as unbalanced in every table and figure and is not drawn
  as a point on the same equal-contribution axis.
- Nested: within each donor the cells are put in one random order; level *n* is
  the first *n* cells of that order, so 25 is inside 50, inside 100, inside 180.
- One seed: `SEED = 20261114`. Per donor, barcodes are
  sorted, then permuted with `numpy.random.default_rng([SEED, donor_rank])`.
- The same cells are used for all 35 splits and both arms.

### 3.5 Cell-level arm

Per level and split, on that level's cells:

1. `sc.pp.normalize_total(target_sum=1e4)` on all 15,706 genes, then
   `sc.pp.log1p`. The target is fixed because scanpy's default (the median
   library size of the cells present) would make a cell's normalised values
   depend on which other cells are in the run.
2. Subset to the gene universe.
3. `sc.tl.rank_genes_groups(groupby=<group>, groups=["A"], reference="B",
   method="wilcoxon", corr_method="benjamini-hochberg", tie_correct=True,
   use_raw=False)`. Two-sided Wilcoxon rank-sum test, each cell one observation.
   `tie_correct=True` is used instead of scanpy's default `False` because sparse
   counts have many tied values.
4. A gene is significant if its BH-adjusted p-value is < 0.05.

### 3.6 Pseudobulk arm

Per level and split, on the same cells:

1. Sum raw counts per donor over that level's cells: 8 samples x universe genes,
   cast to integer.
2. `DeseqDataSet(design="~group")` with pydeseq2 defaults
   (`fit_type="parametric"`, `size_factors_fit_type="ratio"`), then `.deseq2()`.
3. `DeseqStats(contrast=["group", "A", "B"], alpha=0.05,
   independent_filter=False, cooks_filter=True)`, Wald test, two-sided.
   `independent_filter=False` is used instead of the default `True` so that
   pydeseq2 does not drop low-count genes from the multiple-testing correction
   and both arms are corrected over the same gene list.
4. A gene is significant if its BH-adjusted p-value is < 0.05. A gene for which
   pydeseq2 returns no p-value (all-zero counts, or flagged by the Cook's
   outlier filter) counts as tested and not significant. The Cook's filter
   removes genes whose result is driven by a single donor, which is the method
   working as designed. The per-run count of genes without a p-value appears in
   the main results table, not only in the log.

**Fallback (Welch on log-CPM).** Per donor, CPM = count / (donor's total count
over all 15,706 genes) x 1e6; value = log2(CPM + 1); Welch's t-test
(`scipy.stats.ttest_ind(equal_var=False)`) between the 4 and 4 donors,
two-sided; BH over the gene universe; alpha 0.05.

Trigger: the fallback replaces pydeseq2 if, with the versions pinned in
`uv.lock`, pydeseq2 (a) cannot be installed or imported on the machine that
produces the reported results, or (b) raises an exception in any primary run, or
(c) returns no p-value for more than 10% of the gene universe in any primary run
at the 100, 180 or "all" level. If triggered, the fallback is used for **every**
run of the pseudobulk arm, the trigger and all pydeseq2 output obtained so far
stay in `LOG.md`, and the arm is labelled as the fallback everywhere.
Convergence warnings for individual genes are logged but are not a trigger.

### 3.7 Shuffle control

For each of the 35 splits, at the 180 level and at "all": take that level's
cells, keep that split's group sizes (number of cells in A and in B), and assign
the A/B labels to cells at random, ignoring donor. One permutation per split
(35 runs per level, 70 in total), seeded from `[SEED, level, split_id]`. The
cell-level arm (3.5) is run unchanged on the shuffled labels.

The pseudobulk arm is not run here: once labels are assigned within donors there
is no donor-level group to aggregate by.

### 3.8 Positive control

Purpose: show that the null configuration (4 vs 4 different donors, unpaired)
has power in the pseudobulk arm, so a low null count is not just insensitivity.

**Primary (matched to the null design).** For each of the 35 splits: group A's
ctrl cells vs group B's stim cells, CD4 T cells. This is 4 vs 4 different
donors, unpaired, `design="~group"`, with every setting identical to 3.5 and
3.6. Both arms. Levels 25 and 180, using the same nested scheme and seed as 3.4
applied to each donor's stim cells (the smallest donor has 199 stim CD4 T
cells). 35 splits x 2 levels x 2 arms = 140 runs.

**Secondary (descriptive).** All 8 donors, stim vs ctrl, at 180 cells per donor
per condition and at "all" (unbalanced). Pseudobulk: raw counts summed per donor
x condition (16 samples), pydeseq2 with `design="~replicate + label"` (paired by
donor), other settings as 3.6. Cell-level: Wilcoxon stim vs ctrl as 3.5; the
rank-sum test cannot use the pairing. 2 levels x 2 arms = 4 runs. This is a more
powerful design than the null test, so it describes the stimulation response and
does not by itself show the null configuration has power. It is the second item
to be cut, after 3.9.

**Gene universe (positive control only).** The 3.2 rule re-evaluated on ctrl +
stim CD4 T cells, for the positive control only: a gene is kept if it has
count > 0 in at least 1% of the 11,238 ctrl + stim CD4 T cells (6,151 genes;
`results/gene_filter_candidates.csv`).

**Gene set.** MSigDB Hallmark `HALLMARK_INTERFERON_ALPHA_RESPONSE` (human). The
file, its MSigDB version and its SHA-256 are recorded in `LOG.md` when it is
downloaded.

**Recovery.** Per run: of the gene-set genes in the tested universe, the
fraction with BH-adjusted p < 0.05 and higher expression in stim. Reported with
the three denominators (genes in the set, in the file, in the tested universe).
For the primary analysis, recovery is summarised per arm and level as the median
and range over the 35 splits, with all points shown. The 35 splits share the
same 8 donors and are not independent, exactly as in section 4.

IFN-beta stimulation is a very large effect, so high recovery shows power for
strong signals only; the 25 level is the informative one. Because control and
stimulated cells were processed in separate runs, matched recovery includes any
run effect and is an upper bound on power to detect the stimulation itself.

### 3.9 Secondary analysis (optional, pre-declared)

CD14+ monocytes, control only, levels 25, 50, 100 (balanced) and "all"
(unbalanced, 126 to 859 cells per donor). Same splits, seed, arms and settings.
Gene universe: the 3.2 rule evaluated on all 2,932 control CD14+ monocytes
(6,484 genes; `results/gene_filter_candidates.csv`). No shuffle control and no
positive control for this cell type.

This is the first item to be cut if time runs short; the paired positive control
(3.8, secondary) is the second. Anything cut is stated in the report and in
`LOG.md`.

## 4. Reporting

Run counts:

| Analysis | Runs |
|---|---|
| Null, CD4 T cells (3.5, 3.6): 35 splits x 5 levels x 2 arms | 350 |
| Shuffle control (3.7): 35 splits x 2 levels, cell-level arm | 70 |
| Positive control, matched (3.8): 35 splits x 2 levels x 2 arms | 140 |
| Positive control, paired (3.8, optional): 2 levels x 2 arms | 4 |
| Null, CD14+ monocytes (3.9, optional): 35 splits x 4 levels x 2 arms | 280 |

- Each run writes one row to a results table: analysis, arm, level, split id,
  donors in A and B, cells in A and B, genes tested, genes significant, genes
  without a p-value.
- False discoveries are reported as a count and as a fraction of tested genes
  (tested genes = size of the gene universe).
- Across the 35 splits, each arm x level is summarised by the median and the
  range, and every one of the 35 points is shown.
- **The 35 splits reuse the same 8 donors and are not independent.** No standard
  error, confidence interval or significance test treats the 35 splits as
  replicates.
- Failed or invalid runs stay in `LOG.md`. Every reported number is written to a
  results file by code.

## 5. Sex-linked genes

The original expectation was that sex-linked genes (XIST, RPS4Y1, ...) would
appear in sex-unbalanced splits. Factual basis from the file:

- there is no donor sex column;
- RPS4Y1, DDX3Y, UTY, KDM5D and EIF1AY are absent from the gene set;
- XIST is present and is detected in 3.8% to 6.5% of cells (per donor and
  condition), with no donor near zero (`results/xist_by_donor.csv`).

Nothing is pre-registered about sex-linked genes. XIST is detected in 3.8% to
6.5% of cells (per donor and condition), consistent with all eight donors being
female, and the Y-linked marker genes are absent from the file, so
sex-unbalanced splits cannot be identified. The original expectation is
withdrawn.

## 6. Predictions

Adopted by Emilio before the commit (see section 8 for how they were drafted).

1. Cell-level, false discoveries per split, median (expected range of the
   median):
   - 25: 1-10
   - 50: 3-20
   - 100: 5-40
   - 180: 10-80
   - all (unbalanced): 30-300

   I expect wide spread across splits at every level.
2. Pseudobulk: median 0 at every level; at least one discovery in no more than
   7 of 35 splits; no split above 20.
3. Cell-level: median increases monotonically from 25 to 180. Pseudobulk: flat,
   no trend.
4. "all" vs 180: cell-level higher at "all"; pseudobulk unchanged.
5. Shuffle control: median 0 at both levels; at least one discovery in no more
   than 5 of 35 runs.
6. Positive control (matched 4 vs 4), median recovery of Hallmark IFN-alpha
   genes in the tested universe:
   - cell-level: >= 90% at 25 and at 180
   - pseudobulk: 50-85% at 25; >= 80% at 180

   The paired 8-donor analysis is descriptive; no prediction is registered for
   it.
7. CD14+ monocytes, if run: same direction as CD4 T cells (cell-level above
   pseudobulk, increasing with cells). No magnitude predicted.

## 7. What counts as a failed replication

Verdict level: 180 cells per donor (largest balanced level). "Has a discovery"
means at least one significant gene in that run. The steps are applied in order
and the verdict is the first that matches.

1. Shuffle control at the 180 level has a discovery in more than 5 of 35 runs:
   **Inconclusive** (cell-level test miscalibrated for a reason other than
   donors).
2. Cell-level has a discovery in fewer than 18 of 35 splits, or its median at
   180 is not above its median at 25: **Failed**.
3. Cell-level has a discovery in 18-27 of 35 splits: **Inconclusive**.
4. (Cell-level is now >= 28 of 35.) Pseudobulk has a discovery in more than 7 of
   35 splits: **Partial** ("inflation reproduced; pseudobulk control not
   reproduced").
5. Pseudobulk median recovery in the matched positive control at 180 is below
   50%: **Partial** ("inflation reproduced; pseudobulk control untestable for
   lack of power").
6. Otherwise: **Replicated**. If the cell-level median at 180 is below 10 genes,
   the label is "Replicated, small magnitude".

- No count threshold is taken from Squair et al.; their datasets and designs
  differ.
- If the Welch fallback is triggered, the same criteria apply and the arm is
  labelled as the fallback.

## 8. Disclosures: what was seen before this file was committed

- The published results of Squair et al. 2021 (the direction of their finding
  is known).
- `results/inspection.md` and `results/cell_counts.csv`: obs columns, the
  integer check on `adata.X`, per-cell total-count summaries, and cells per
  donor x cell type x condition for all 8 cell types, including that
  megakaryocytes and CD8 T cells are concentrated in single donors.
- `results/xist_by_donor.csv`: per donor and condition, fraction of cells with
  XIST > 0, mean XIST count, XIST per 10k counts; and which sex-linked genes are
  present in the file.
- `results/gene_filter_candidates.csv`: genes kept under six candidate filters,
  for control CD4 T cells, control CD14+ monocytes and ctrl + stim CD4 T cells,
  and whether XIST is kept.
- The call signatures and default arguments of the scanpy and pydeseq2 functions
  named above (checked without data).
- Design review: after the XIST table and the gene-filter counts had been seen,
  and before any DE test, a review round fixed the analysis parameters in 3.5
  and 3.6 and replaced the positive control with the matched 4-vs-4 design in
  3.8. Design advice from an AI assistant was given at this stage.
- Predictions and failure criteria were drafted by an AI assistant from general
  reasoning about the methods, without any DE output, and adopted by Emilio.
- The Kang et al. pooling design was checked in the paper before the commit.
- Not seen: no DE test of any kind has been run and no p-value has been computed
  on this dataset; split enumeration, subsampling and pseudobulk code did not
  exist; the Hallmark gene set had not been downloaded or compared with the gene
  list.
- An AI assistant (Claude, in a Claude Code session) scaffolded the repository,
  drafted this file's structure and parameters, and tabulated the gene filter
  options and their gene counts. The choice of the 1% rule, the predictions and
  the failure criteria were drafted in a separate chat session with Claude.
  Emilio reviewed and adopted all of these before the commit and is responsible
  for them.

## 9. Limitations known in advance

- One dataset, 8 donors, one cell type for the primary analysis.
- All donors are lupus patients.
- The 35 splits are not independent (section 4).
- One subsampling seed: variability due to which cells are drawn is not
  measured.
- Cell-type labels and the upstream gene filter are taken as distributed.
- The positive control uses a very large effect, so it shows power for strong
  signals only.
- Pooling: the 8 donors were pooled and processed in one run per condition and
  separated by genotype. Donor differences here are biological with little
  technical batch variation, so the cell-level false-discovery counts are
  probably lower than in studies where each donor is a separate run.
- Condition/batch: control and stimulated aliquots were processed separately, so
  the positive control cannot separate the stimulation effect from run effects.
  It shows the arms have power to detect a large difference between conditions,
  not that the difference is purely IFN-beta.

## Amendments

### 2026-11-14: shuffle seed for the "all" level

Section 3.7 seeds each shuffle run from [SEED, level, split_id], but the
"all" level is not an integer, so the seed for those 35 runs was
undefined. The level term is now the integer 180 for the 180 level and
the integer 0 for the "all" level. Reason: specification gap found
during implementation. Made before any DE test or shuffle run on real
data; no result had been seen.

### 2026-11-14: implementation clarifications before any real-data run

Three points sections 3.5 and 3.6 did not spell out. All were settled
after synthetic-data tests and before any DE test on real data; no
result had been seen.
1. Cell-level arm: normalisation is computed in float64 (the file
   stores float32), to avoid rounding-induced ties.
2. Cell-level arm: a gene with the same value in every cell of a run is
   counted as "without a p-value". Significance calls are unchanged.
3. Pseudobulk arm: the BH correction is applied over the whole gene
   universe, with a missing p-value entering as 1, so both arms are
   corrected over the same gene list as 3.6 intends. pydeseq2's own
   adjusted p-values (BH over genes with a p-value only) are kept as an
   additional column and reported as a sensitivity check.
Also noted: the dev-only package tdd-guard-pytest 0.1.2 was added to
uv.lock after the pre-registration commit. No analysis package version
changed.

### 2026-11-16: exploratory per-gene analysis (post hoc)

Added after seeing the null results (results/null_summary.csv at the
commit recorded in LOG.md). The primary runs did not store per-gene
output. They are rerun once with identical settings and seeds, storing
per-gene results; the run counts must match the first run exactly, and
any mismatch is reported. Using the stored results, an exploratory
analysis describes which genes are called in the pseudobulk arm at 180
and "all", in how many splits, and which donors drive them. Hypothesis
recorded before looking: discoveries come from genes that differ in two
or more donors, which the Cook's filter does not remove. This analysis
is exploratory, was not pre-registered, and does not change the
section 7 verdict. Per-gene output is also stored for the positive
control from its first run.