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
