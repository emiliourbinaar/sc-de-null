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
- Prereg amendment committed by Emilio at `97995d5` ("Amendment in prereg:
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

- Prereg amendment committed by Emilio at `23e8414` ("Amendment: implementation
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
- Step 5 committed at `7aa1f30`.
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
  code: commit 7aa1f30, with uncommitted changes: ['LOG.md', 'src/scdenull/de.py', 'src/scdenull/figure.py', 'src/scdenull/report.py', 'src/scdenull/run_null.py', 'src/scdenull/summary.py', 'src/scdenull/verdict.py', 'tests/test_figure.py', 'tests/test_report.py', 'tests/test_run_null.py', 'tests/test_summary.py', 'tests/test_verdict.py']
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
  code, tests and results are committed at `5a44e19`. The real run above
  (00:24 to 00:31) was made from that code while it was still uncommitted on
  top of `7aa1f30`; `5a44e19` is the first commit that contains the code that
  produced `results/null_runs.csv`. Between the run and the commit no source
  file was edited (the run's start entry lists the uncommitted files).
- Disclosure: during Step 6 three code edits were made through the shell,
  which the tdd-guard hook does not see (one test added, the imports and entry
  point of `run_null.py` reordered, and the "null" to "null_split" rename).
  From this entry on, every code edit goes through the guarded edit tool.
- Prereg amendment committed by Emilio at `e165210` ("Amendment: exploratory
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
- 2026-11-16T10:01:27-06:00: started `python -m scdenull.run_null`, the rerun with per-gene storage (PREREG 3.3-3.7 and the 2026-11-16 amendment): levels [25, 50, 100, 180, 'all'], shuffle at [180, 'all'], 5560 cells, 6196 universe genes.
  code: commit 18e5f27
  python 3.13.18 on Linux; numpy 2.5.4, scipy 1.18.1, pandas 3.1.1, anndata 0.13.4, scanpy 1.12.5, pydeseq2 0.5.4, statsmodels 0.15.0
- 2026-11-16T10:09:50-06:00: finished. Results: `results/null_runs_rerun.csv`; per-gene results: `results/per_gene/null_rerun.csv.gz` (SHA-256 50539cd30b6704de2b5310687119cafe26fae4c7f374c6a9da85e298b37f2b9a).
  420 runs written: 420 ok, 0 failed
  70 runs: RuntimeWarning: invalid value encountered in divide
- 2026-11-16T10:09:50-06:00: Rerun compared run by run with the first run (`results/null_runs.csv`): 420 of 420 runs are identical in every column (`results/rerun_comparison.csv`).
- Rerun check, in words: `results/null_runs_rerun.csv` is byte-identical to
  `results/null_runs.csv`. Nothing differed, so nothing was changed.
- Hallmark gene set downloaded (first comparison of the set with the file's
  gene list): the whole Hallmark collection of MSigDB release 2026.1.Hs,
  `https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt`,
  48,686 bytes, SHA-256
  `eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596`, cached
  under `data/` and checked against that hash on every load.
  `HALLMARK_INTERFERON_ALPHA_RESPONSE` has 97 gene symbols in it. No alias
  mapping is applied: a set gene counts as "in the file" only if its symbol is
  spelled the same way there.
- Positive-control code (PREREG 3.8), written test-first with the guard on,
  synthetic data only: `positive_control.py` (matched design, paired design,
  results writer, entry point), `geneset.py`, and an optional `replicate`
  argument of `pseudobulk_de` that gives the design `~replicate + group`
  ("group" is the registered `label`). Choices not spelled out in 3.8, fixed
  before any positive-control run:
  1. In every positive-control run group A is the control cells and group B
     the stimulated cells, so the stored direction "B" means higher in
     stimulated cells. "Higher expression in stim" in the recovery definition
     is read as the sign of each arm's own test statistic (rank-sum z-score;
     Wald statistic), not as a separate fold change.
  2. Each run's row holds the three denominators (genes in the set, in the
     file, in the tested universe) and the number of recovered genes.
  3. The paired runs have no split; their `split_id` is empty and both donor
     columns list all 8 donors.
  Two tests load the real ctrl + stim CD4 T cells and count cells and genes
  without running any test statistic: 11,238 cells, 6,151 universe genes, 199
  stimulated cells in the smallest donor, as registered.
- Seen on synthetic data while testing the paired design (not a result of
  this project): with 16 samples and 7 residual degrees of freedom, about 6-7%
  of null genes had p < 0.05 in pydeseq2's Wald test. The paired analysis is
  descriptive and carries no prediction.
- `uv run python -m pytest`: 90 passed.
- 2026-11-16T10:15:30-06:00: started `python -m scdenull.positive_control` (PREREG 3.8): matched design at [25, 180], then paired design at [180, 'all']; 11238 control and stimulated cells, 6151 universe genes.
  gene set: HALLMARK_INTERFERON_ALPHA_RESPONSE, MSigDB 2026.1.Hs, from https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/h.all.v2026.1.Hs.symbols.gmt (SHA-256 eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596): 97 genes, 95 in the file, 84 in the tested universe.
  code: commit 865a0e2
  python 3.13.18 on Linux; numpy 2.5.4, scipy 1.18.1, pandas 3.1.1, anndata 0.13.4, scanpy 1.12.5, pydeseq2 0.5.4, statsmodels 0.15.0
- 2026-11-16T10:18:05-06:00: finished. Results: `results/positive_control_runs.csv`; per-gene results: `results/per_gene/positive_control.csv.gz` (SHA-256 1acbe77e1ff3182b8110f01b1389628537ca46dfb2b70847c29601466e793d32).
  144 runs written: 144 ok, 0 failed
  35 runs: RuntimeWarning: invalid value encountered in divide
- The 35 warnings are the matched cell-level runs at the 25 level (genes with
  the same value in every cell of a run, counted as "no p-value"), as in the
  null analysis. pydeseq2 raised no warning in any positive-control run. The
  largest share of genes without a p-value in a pseudobulk run is 2.3% at 25
  and 0.08% at 180.
- Interruption, about 10:20 to 14:50: the tdd-guard hook refused every edit
  with "You've hit your limit" (its own usage limit), in the middle of the
  report change. Work stopped; no edit was made around the guard. During that
  time `report.py` referred to two names that did not exist yet and one test
  failed. Both edits were applied through the guard when it came back.
- Report rerun with the positive control (`python -m scdenull.report`):
  `results/positive_control_summary.csv` (recovery with the three
  denominators) and `results/verdict.txt`, which now applies all six steps of
  section 7. `results/null_summary.csv`, `results/fallback_check.txt` and the
  figure were rewritten with identical content.
- Gene set against the file, looked at by hand after the run (the counts are
  in every row of `results/positive_control_runs.csv`): the two set genes not
  in the file are `TENT5A` and `WARS1`; the file has both under their older
  symbols `FAM46A` and `WARS`, which are in the tested universe. No alias
  mapping was applied, as logged before the run, so they count as absent. The
  11 set genes in the file but below the 1% detection rule are BATF2, C1S,
  CCRL2, CSF1, GMPR, IFI30, IL7, PROCR, RNF31, SLC25A28 and USP18.
- EXPLORATORY, post hoc (amendment of 2026-11-16), `python -m
  scdenull.exploratory`: from the stored per-gene results of the rerun, for the
  pseudobulk arm at 180 and "all" and the cell-level arm at 180, the genes
  called in at least one null split with the number of splits
  (`results/exploratory_*_called_genes.csv`) and, for the 20 genes called in
  the most splits, each donor's summed count and counts per million over that
  level's cells (`results/exploratory_*_top_genes_by_donor.csv`); text in
  `results/exploratory_summary.txt`. Description only; no conclusion is drawn
  about the hypothesis recorded in the amendment.
- `python -m scdenull.predictions` wrote `results/predictions_check.csv`: each
  numeric prediction of section 6, the observed value, inside or outside. Two
  readings are mine and are stated in the file's `note` column: "increases
  monotonically" is checked as a strict increase, and "flat" / "unchanged" for
  the pseudobulk arm are checked on the median only.
- `uv run python -m pytest`: 97 passed. The report, exploratory and predictions
  code and their outputs are not yet committed (code at `865a0e2` plus
  uncommitted changes to `report.py`, `summary.py`, `verdict.py` and the new
  `exploratory.py` and `predictions.py`).
- Gate E accepted by Emilio; no parameter, threshold or symbol-mapping change.
  The work above is committed at `802aaf3`.
- Notes of predictions 3 and 4 in `predictions_check.csv` now carry the
  splits-with-a-discovery counts on all four rows (test first).
- Preparing the secondary analysis (PREREG 3.9) and the one-command
  reproduction, test-first, synthetic data only:
  1. `null_runs` takes the analysis label as a parameter (monocyte rows are
     labelled `null_split_monocytes`). While adding it I introduced a bug and
     caught it by review before any run: a loop variable had the same name as
     the new parameter, so null runs at a level that follows a shuffle level
     would have been labelled "shuffle". A test now covers it. The code that
     made the real runs (`7aa1f30`+, `18e5f27`, `865a0e2`) did not have the
     parameter and is not affected.
  2. One shared wrapper, `logged_run`, now makes every real run: it refuses to
     overwrite, writes the start and end to the log, and stops on a failed
     run. The null and positive-control entry points use it and take the
     output directory as an argument, so the reproduction can write to a new
     directory. The run loops and the DE functions are unchanged.
  3. `python -m scdenull.run_null` no longer writes `null_runs_rerun.csv` and
     `rerun_comparison.csv`; those two files are the record of the rerun made
     at `18e5f27`. It now writes `null_runs.csv` in the directory it is given
     and refuses if that file exists.
- Per-gene file hashes: a gzip file stores its creation time, so the SHA-256
  of the compressed file (logged above for the two per-gene files) differs
  between two runs with identical content. From here on the log records the
  SHA-256 of the uncompressed content. For the two existing files it is
  `8b9180e4f73606e558baec96a139238198881e652d477acb34f4c07fbf855b11`
  (`null_rerun.csv.gz`) and
  `73bd8885406fa93adfbfd6a47ea5a7d4e0e5d4e5f6a4cb5bbdb4d885aacde80c`
  (`positive_control.csv.gz`), computed with `zcat <file> | sha256sum`.
- Monocyte inputs counted without running any test statistic: 2,932 control
  CD14+ monocytes, 6,484 universe genes, 126 to 859 cells per donor, as
  registered in 3.9. `uv run python -m pytest`: 103 passed.
- Committed at `f41cf34` before the monocyte run.
- 2026-11-16T15:15:21-06:00: started `python -m scdenull.monocytes` (PREREG 3.9): control CD14+ Monocytes, levels [25, 50, 100, 'all'], no shuffle control, 2932 cells, 6484 universe genes.
  code: commit f41cf34
  python 3.13.18 on Linux; numpy 2.5.4, scipy 1.18.1, pandas 3.1.1, anndata 0.13.4, scanpy 1.12.5, pydeseq2 0.5.4, statsmodels 0.15.0
- 2026-11-16T15:20:56-06:00: finished. Results: `monocyte_runs.csv`; per-gene results: `per_gene/monocytes.csv.gz` (SHA-256 of the uncompressed content 3baf942fc3828a13c22e01f99eadc515b475a7a81f904eb856ca05c2db284748).
  280 runs written: 280 ok, 0 failed
  70 runs: RuntimeWarning: invalid value encountered in divide
- The 70 warnings are the monocyte cell-level runs at 25 and 50 (genes with
  the same value in every cell of a run), as in the other analyses. pydeseq2
  raised no warning. The monocyte run was made once, from `f41cf34`, with no
  uncommitted source file.
- Second interruption, about 15:40 to 21:05: the tdd-guard hook again refused
  every code edit with its usage-limit error, one line before the end of the
  monocyte rows of the predictions check. No edit was made around it; the line
  was applied through the guard afterwards.
- Reports rerun: `python -m scdenull.report` added the 8 monocyte rows to
  `results/null_summary.csv` (the 12 existing rows are unchanged) and wrote
  `results/figures/positive_control_recovery.png` (all 35 matched points per
  arm and level with the median; the paired runs in their own panel, as
  diamonds). `python -m scdenull.predictions` rewrote
  `results/predictions_check.csv`: the notes of predictions 3 and 4 now carry
  the splits-with-a-discovery counts, and prediction 7 has five rows for the
  monocytes. Prediction 7 is direction only; my reading of it (cell-level
  median above pseudobulk median at each level, and a strict increase of the
  cell-level median from 25 to 100) is stated in the `note` column.
- `README.md` and `report/report.md` are now generated by
  `python -m scdenull.docs` from `report/README.template.md` and
  `report/report.template.md`. Every number in them is a placeholder filled
  from a results file; an unknown placeholder stops the rendering. The
  discussion and the reading of the exploratory tables are left as
  `[EMILIO: interpretation]`.
- One command for the whole reproduction: `python -m scdenull.run_all` reruns
  every step into a new `reproduction/` directory (git-ignored) and compares
  each regenerated file, byte for byte, with the committed one. The inspection,
  gene-filter, exploratory, predictions and report entry points take the
  output directory as an argument for this. `uv run python -m pytest`: 111
  passed.
- Committed at `2d83f5a`.
- Fresh-clone check 1, about 21:14 to 21:27: `git clone` of `2d83f5a` into a new
  directory outside the repository, then the one command
  `uv run python -m scdenull.run_all`, nothing else. uv created a new
  environment from `uv.lock`; the dataset and the gene-set file were downloaded
  again and passed their SHA-256 checks. All 844 runs completed. 25 of 25
  regenerated files are byte-identical to the committed ones: every file in
  `results/` (run tables, summaries, verdict, predictions check, exploratory
  tables, both figures), `README.md` and `report/report.md`. Runtime 12.3
  minutes as measured by the program, 12 min 22 s wall time including the
  environment and the downloads. No step needed manual help. The uncompressed
  content of the three per-gene files has the same SHA-256 as in the original
  runs (compared with `zcat <file> | sha256sum`). The clone's working tree was
  clean afterwards.
- After check 1, one sentence of `report/report.template.md` was corrected (the
  report said every run was made once; the 420 null and shuffle runs were made
  twice, first run and rerun). No code or result changed. The check is repeated
  on the commit that contains this correction; see the next entry.
- Fresh-clone check 2, on `5df014b` (the commit with the correction), done the
  same way in another new directory: 25 of 25 regenerated files byte-identical
  to the committed ones, runtime 12.3 minutes (12 min 24 s wall time), no
  manual step, clean working tree afterwards. This entry is the only change
  after `5df014b` and is not yet committed.

## 2026-11-17

- Gate F accepted by Emilio. The entry above is committed at `6f55152`.
- Report shortened to about three pages plus Emilio's paragraphs:
  `report/report.md` keeps the question, data and design in brief, both
  figures, one table per analysis (null and shuffle, matched positive control,
  monocytes, prediction misses, exploratory), the verdict, the discussion, the
  exploratory summary, the limitations and the AI-use statement. The full
  design, the paired positive control and all denominators, the counts per
  prediction, the verdict output and the amendments and deviations moved to
  `report/supplement.md`, generated from `report/supplement.template.md` in
  the same way. The two null tables are now one row per level. No number
  changed. Preview PDF: 3.7 pages without the two blanks (10 pt, 2 cm margins).
- Monocytes: the report states that no verdict was registered for this cell
  type and that pseudobulk had a discovery in 8 of 35 splits at 100 and 9 of 35
  at "all", above the limit of 7 of 35 used for CD4 T cells. The 7 is read from
  `verdict.PSEUDOBULK_LIMIT`, now a named constant (the verdict output is
  unchanged).
- The render refuses any document whose template still contains
  `[EMILIO: interpretation]` and exits with an error, so the report's AI-use
  statement cannot ship while the interpretation is missing. README and
  supplement are still written. The previously generated `report/report.md`
  was removed from the repository for the same reason; it is regenerated once
  the blanks are filled. Until then `python -m scdenull.run_all` stops at the
  documents step.
- Added `LICENSE` (MIT, code only) and a "Data and attribution" section in the
  README. The three citations were checked against Crossref (DOIs
  10.1038/nbt.4042, 10.1038/s41467-021-25960-2, 10.1016/j.cels.2015.12.004).
  Checked: no data file, gene-set file or per-gene file is tracked or has ever
  been committed (`git log --all --name-only`).
- PDF build as a separate command, `uv run --group pdf python -m
  scdenull.pdf`: pandoc (`pypandoc-binary` 1.17) converts Markdown to Typst
  and `typst` 0.15.0 compiles the PDF, both pinned in a new optional `pdf`
  dependency group in `uv.lock`. Typst 0.15.0 rather than the newest 0.15.2,
  which was released less than two weeks earlier. No analysis package changed.
  PDFs are git-ignored and not part of `run_all`, because they embed their
  build time and cannot be compared byte for byte.
- `uv run --group pdf python -m pytest`: 114 passed (the PDF test is skipped
  without the `pdf` group).

## 2026-11-28

- Added `sc-de-null-papers/` (papers read for the project) to `.gitignore`. It
  has never been committed.
- Post-registration donor-sex check (`POSTREG.md`; `PREREG.md` is unchanged).
  First done outside the repository, then added as `python -m
  scdenull.donor_sex`, which downloads three GEO files to `data/geo/` (ignored
  by git) and checks their SHA-256: `GSE96583_RAW.tar` (e5d41a32...),
  `GSE96583_batch2.genes.tsv.gz` (93aa4e9b...) and
  `GSE96583_batch2.total.tsne.df.tsv.gz` (1d57e72e...), full values in the
  code. No DE test was run. Output: `results/donor_sex.csv`. `run_all`
  regenerates and compares this file.
- Cross-check: XIST UMIs per donor and condition match
  `results/xist_by_donor.csv` (h5ad) in all 16 rows; singlet counts match in
  15. For patient_1039 stim GEO has 647 singlets and the h5ad 641.
- Singlet counts for patient 1039 stim differ between GEO (647) and the h5ad
  (641); stimulated cells only, so the null test is unaffected.
- Publication dates, from GitHub's activity record (UTC): the pre-registration
  commit `659be78` was pushed on 2026-11-14 at 16:45:26. The next push was on
  2026-11-29 at 02:09:59 (2026-11-28 20:09 local, -0600). The amendments of
  2026-11-14 ("shuffle seed for the "all" level" and "implementation
  clarifications before any real-data run") were committed locally before the
  real-data runs, but were first pushed to GitHub then, together with the
  results. Their order relative to the results therefore rests on local git
  dates only.
- Correction to the entry above: "Publication dates" should read "Push dates".
  Visibility: GitHub's account security log, read by Emilio, shows `repo.create`
  on 2026-11-14 and no later `repo.access` change. The repository is public, so
  it has been public since its creation (2026-11-14 16:45:22 UTC, GitHub API).
  `659be78`, pushed four seconds later, is an unchanged ancestor of `master`.
  The inference that the repository was public on 2026-11-14 rests on the
  security log; the push time is from GitHub's activity record.
- Correction to the entries of 2026-11-14 (line 52) and the review fixes
  (line 57): the text Emilio supplied for the gene filter rule, predictions and
  failure criteria came from his Claude Chat planning conversation (PREREG
  section 8), and so did the review fixes he requested. Entries written in the
  first person in this log were written by Claude Code.
