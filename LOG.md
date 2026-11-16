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
