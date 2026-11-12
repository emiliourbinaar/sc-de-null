# sc-de-null

A replication and extension, on one dataset, of the null-comparison analysis in
Squair et al. 2021 (*Nat Commun*, "Confronting false discoveries in single-cell
differential expression"), using the Kang et al. 2018 PBMC data (GEO GSE96583).

Status: week 1. Data inspection only; no differential expression has been run.
Findings, the main figure and limitations will be added here from generated
results files.

## How to run

```
uv sync
uv run python -m scdenull.inspect_data   # writes results/inspection.md
```

The dataset is downloaded on first use to `data/` (not committed) and verified
against a recorded SHA-256.

See `LOG.md` for the dated run log.
