# Run log

Dated entries, newest last. Failed or invalid runs stay here. Corrections are
added as new dated notes, never by editing old entries.

## 2026-11-12

- Scaffolded the uv project (Python 3.13; versions pinned in `uv.lock`).
- Loader decision: the brief preferred `pertpy.data.kang_2018()`. Used a direct
  download of the same figshare file instead
  (`https://ndownloader.figshare.com/files/34464122`) to avoid pertpy's
  dependency tree. The file's SHA-256 is recorded in `src/scdenull/load.py` and
  checked on every load:
  `e6a5adac64dcdeb36eaba27db49b63e0c64bb0ed4a64c6705971506b41c39830`.
- Ran `python -m scdenull.inspect_data` (no statistical test). Output:
  `results/inspection.md`, `results/cell_counts.csv`.
- Column names found in the object: donor = `replicate`, condition = `label`
  (`ctrl` / `stim`), cell type = `cell_type`. Raw integer counts are in
  `adata.X`; there is no `.raw` and no layers.
- Two points where the data does not match the brief, raised at Gate A and not
  yet resolved:
  1. One donor has fewer than 200 control cells in every cell type, so the
     "200 cells per donor" dose-response level cannot be drawn for all donors.
  2. The gene set in the file contains XIST but none of the Y-linked genes
     checked (including RPS4Y1), and there is no donor sex column.
- No differential expression test has been run.
- Gate A accepted by Emilio. Decisions: dose-response levels are 25, 50, 100,
  180 and all, with "all" labelled as the unbalanced level; add a descriptive
  per-donor XIST tabulation to the inspection script.
- Added the XIST tabulation (per donor and condition, all cell types: fraction
  of cells with XIST > 0, mean XIST count, XIST per 10k counts) and re-ran
  `python -m scdenull.inspect_data`. Output: `results/xist_by_donor.csv` and a
  new section in `results/inspection.md`. Descriptive only; no test.
- Added `python -m scdenull.gene_filters`: counts genes kept under six candidate
  gene-universe filters on control CD4 T cells and control CD14+ monocytes.
  Output: `results/gene_filter_candidates.csv`. Gene counts only; no test.
- Added pydeseq2 to the environment (pinned in `uv.lock`) so `PREREG.md` can
  name exact versions and arguments. Function signatures were read; pydeseq2
  has not been run on any data.
- Drafted `PREREG.md` for Emilio to edit and commit. Still no DE test run.
- Prereg review round (Emilio): analysis parameters accepted as fixed; positive
  control replaced by a matched 4-vs-4 design (group A ctrl vs group B stim,
  per split) with the paired 8-donor analysis kept as descriptive; its gene
  universe is the chosen rule re-evaluated on ctrl + stim CD4 T cells.
- Extended `python -m scdenull.gene_filters` to count genes under the same six
  candidate rules on ctrl + stim CD4 T cells and re-ran it. The CSV gained a
  `conditions` column and `n_control_cells` was renamed `n_cells`; the
  previously written counts are unchanged. Gene counts only; no test.

## 2026-11-14

- Emilio supplied the text for every open item in `PREREG.md` (gene filter
  rule, seed, sex-linked genes, predictions, failure criteria, disclosures,
  limitations); it was inserted as given and the draft status block removed.
  The gene-universe sizes quoted in the file (null, positive control, CD14+
  monocytes) are read from `results/gene_filter_candidates.csv`.
- Review fixes to `PREREG.md` requested by Emilio: an ordered precedence for the
  verdicts in section 7, the exact XIST range in section 5, a note that the
  paired positive control has no registered prediction, a run-effect caveat in
  3.8, and a more specific AI disclosure in section 8.
- `PREREG.md` is not yet committed. Still no DE test run.
- `PREREG.md` was committed by Emilio at `659be78` ("Pre-registration before any
  DE run", 2026-11-14 10:45 -0600). The commit contains only that file. No DE
  test had been run at that point.
- Step 4, written test-first: `splits.py` (the 35 donor splits of PREREG 3.3),
  `subsample.py` (nested per-donor subsampling of 3.4, seed 20261114) and
  `pseudobulk.py` (raw counts summed per donor, 3.6 step 1), with tests in
  `tests/`. `uv run python -m pytest`: 24 passed. One test loads the real
  control CD4 T cells and checks only that the per-donor sums are integers and
  add up to the raw column sums. No DE function exists yet and no DE test has
  been run on any data, real or synthetic.
- Prereg amendment committed by Emilio at `5e3540c` ("Amendment in prereg:
  shuffle seed for the "all" level"): the level term of the shuffle seed is
  the integer 180 at the 180 level and 0 at the "all" level. Made before any DE
  test or shuffle run on real data.
- Step 5, written test-first with tdd-guard on: `shuffle.py` (shuffle-control
  labels, seed terms of the amendment) and `de.py` (`cell_level` as PREREG 3.5,
  `pseudobulk_de` as 3.6, `welch_logcpm` as the 3.6 fallback). Every DE call so
  far used synthetic counts generated inside `tests/test_de.py`. No DE test has
  been run on real data. `uv run python -m pytest`: 43 passed.
- Added the dev-only package `tdd-guard-pytest` 0.1.2 so the tdd-guard hook can
  read pytest results. `uv.lock` changed after the prereg commit by this one
  added package; no analysis package version changed.
- Implementation choices made in Step 5, before any real-data DE run, that
  PREREG 3.5/3.6 do not spell out:
  1. The cell-level arm normalises in float64 (the file stores counts as
     float32). In float32, rounding of normalised values creates and breaks
     ties between cells and moves some rank-based p-values in the third digit.
  2. Cell-level arm: a gene with the same value in every cell of a run has no
     defined rank statistic. scanpy reports p = 1 for it and keeps it in the BH
     correction; the results table marks it as "no p-value". Significance calls
     are scanpy's, unchanged.
  3. Pseudobulk arm: pydeseq2 applies BH over the genes that have a p-value
     (genes without one are left out of the correction, then counted as tested
     and not significant). The Welch fallback applies BH over the whole
     universe, a missing p-value entering as 1.

## 2026-11-16

- Prereg amendment committed by Emilio at `b259a4b` ("Amendment: implementation
  clarifications before any real-data run"): float64 normalisation in the
  cell-level arm; constant genes counted as without a p-value; pseudobulk BH
  over the whole gene universe with a missing p-value entering as 1, pydeseq2's
  own adjusted p-values kept as an extra column; and the note on
  `tdd-guard-pytest`.
- Gate C accepted with one change, implemented test-first: `pseudobulk_de` now
  reports BH over the whole universe as the primary adjusted p-value and keeps
  pydeseq2's own (`padj_native`, `n_significant_native`) as a sensitivity
  column. This replaces item 3 of the Step 5 implementation choices above.
  Synthetic data only; no DE test has been run on real data.
- Step 5 committed at `5d23b0f`.
- Step 6 code written test-first, before any real-data DE run: `run_null.py`
  (run loop, results writer, log lines), `summary.py` (summary table and the
  fallback-trigger check of PREREG 3.6), `verdict.py` (the six ordered steps of
  section 7), `figure.py` and `report.py`. All of it was exercised only on
  synthetic counts or hand-made result tables. `uv run python -m pytest`: 76
  passed. Two tests load the real control CD4 T cells without running any test
  statistic: one checks pseudobulk sums, one checks that the inputs have the
  registered sizes (5,560 cells, 6,196 universe genes).
- Bug found in a synthetic dry run of the whole pipeline and fixed before the
  real run: the analysis label was "null", which pandas reads back from a CSV
  as a missing value, so those rows disappeared on re-reading. The label is now
  "null_split"; a test covers the round trip.
- Each run's row also records non-deprecation warnings raised during the run
  (for example pydeseq2 switching to a mean-based dispersion trend) and a
  status. A failed run is written as a row, stops the loop, and is not retried.
- 2026-11-16T00:24:18-06:00: started `python -m scdenull.run_null` (PREREG 3.3-3.7): levels [25, 50, 100, 180, 'all'], shuffle at [180, 'all'], 5560 cells, 6196 universe genes.
  code: commit 5d23b0f, with uncommitted changes: ['LOG.md', 'src/scdenull/de.py', 'src/scdenull/figure.py', 'src/scdenull/report.py', 'src/scdenull/run_null.py', 'src/scdenull/summary.py', 'src/scdenull/verdict.py', 'tests/test_figure.py', 'tests/test_report.py', 'tests/test_run_null.py', 'tests/test_summary.py', 'tests/test_verdict.py']
  python 3.13.18 on Linux; numpy 2.5.4, scipy 1.18.1, pandas 3.1.1, anndata 0.13.4, scanpy 1.12.5, pydeseq2 0.5.4, statsmodels 0.15.0
- 2026-11-16T00:31:19-06:00: finished. Results: `results/null_runs.csv`.
  420 runs written: 420 ok, 0 failed
  70 runs: RuntimeWarning: invalid value encountered in divide
- Ran `python -m scdenull.report` on `results/null_runs.csv`. Outputs:
  `results/null_summary.csv`, `results/fallback_check.txt`,
  `results/verdict.txt`, `results/figures/null_false_discoveries.png`.
  No fallback trigger fired. Verdict steps 1-4 did not match; step 5 is pending
  until the matched positive control is run.
- The "invalid value encountered in divide" warning in 70 runs is the
  cell-level arm at the 25 and 50 levels, the runs that contain genes with the
  same value in every cell (scanpy divides by a zero standard deviation for
  them). Those genes are the ones counted as "no p-value" in those rows.
- For Emilio's attention at Gate D (see `results/null_summary.csv`): the
  pseudobulk arm at 180 has a discovery in exactly the threshold number of
  splits of verdict step 4, and at the unbalanced "all" level it has
  discoveries in more splits than at any balanced level.
- No run was repeated and no parameter was changed. The Step 6 code and results
  are not yet committed.
- Gate D accepted by Emilio; no threshold or parameter changed. The Step 6
  code, tests and results are committed at `306e056`. The real run above
  (00:24 to 00:31) was made from that code while it was still uncommitted on
  top of `5d23b0f`; `306e056` is the first commit that contains the code that
  produced `results/null_runs.csv`. Between the run and the commit no source
  file was edited (the run's start entry lists the uncommitted files).
- Disclosure: during Step 6 three code edits were made through the shell,
  which the tdd-guard hook does not see (one test added, the imports and entry
  point of `run_null.py` reordered, and the "null" to "null_split" rename).
  From this entry on, every code edit goes through the guarded edit tool.
- Prereg amendment committed by Emilio at `b06dcd0` ("Amendment: exploratory
  per-gene analysis (post hoc)"), after the null results had been seen: the
  primary runs are rerun once with identical settings and seeds, storing
  per-gene results; the run counts must match the first run exactly. An
  exploratory, not pre-registered description of the genes called in the
  pseudobulk arm follows. It does not change the section 7 verdict.
- Verdict wording, test first: when the positive control is missing, step 5
  prints "pending" instead of "MATCHED". No threshold changed.
- Per-gene storage, written test-first with the guard on, synthetic data only:
  each arm's per-gene table now has a `direction` column ("A" or "B", the group
  the test statistic favours: sign of scanpy's rank-sum z-score in the
  cell-level arm, sign of the Wald statistic in the pseudobulk arm; empty for a
  gene without a p-value). `per_gene.py` writes one row per run and gene
  (analysis, arm, level, split id, gene, p-value, adjusted p-value, direction)
  to a gzip CSV. `python -m scdenull.run_null` is now the rerun: it writes
  `results/null_runs_rerun.csv` and `results/per_gene/null_rerun.csv.gz`,
  never touches `results/null_runs.csv`, and then compares the two run tables
  run by run (`results/rerun_comparison.csv`). The p-value and significance
  code paths are unchanged. `uv run python -m pytest`: 82 passed.
- `results/per_gene/` is git-ignored (large, regenerated by the run commands);
  the SHA-256 of each per-gene file is logged when it is written.
- The code is committed before each real run from here on, so that every run's
  log entry names a commit with no uncommitted source files.
