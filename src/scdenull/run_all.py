"""Reproduce every result and figure with one command, from a fresh clone.

Usage: uv run python -m scdenull.run_all

Every analysis is rerun into a new directory, reproduction/, and each
regenerated file is compared with the committed one in results/. Nothing in
results/ is overwritten: those files are the record of the registered runs.
"""

from __future__ import annotations

import time
from pathlib import Path

import pandas as pd

from scdenull import (
    docs,
    donor_sex,
    exploratory,
    gene_filters,
    inspect_data,
    monocytes,
    positive_control,
    predictions,
    report,
    run_null,
)
from scdenull.load import REPO_ROOT
from scdenull.run_null import RESULTS, compare_runs

# Top-level names that are not compared: the per-gene files (not committed),
# the reproduction's own log and comparison table, and the documents, which
# are compared with README.md and report/report.md separately.
IGNORED = ("per_gene", "LOG.md", "documents", "comparison_with_committed.csv")


def compare_with_committed(
    reproduced: Path, committed: Path, ignored: tuple[str, ...] = IGNORED
) -> pd.DataFrame:
    """One row per file found in either directory: "identical" (byte for byte),
    "DIFFERENT", "not regenerated" or "not in the committed results"."""
    def files(root: Path) -> set[str]:
        return {
            path.relative_to(root).as_posix()
            for path in root.rglob("*")
            if path.is_file() and path.relative_to(root).parts[0] not in ignored
        }

    rows = []
    for name in sorted(files(reproduced) | files(committed)):
        if not (committed / name).exists():
            status = "not in the committed results"
        elif not (reproduced / name).exists():
            status = "not regenerated"
        else:
            same = (reproduced / name).read_bytes() == (committed / name).read_bytes()
            status = "identical" if same else "DIFFERENT"
        rows.append({"file": name, "status": status})
    return pd.DataFrame(rows)


def main(out: Path = REPO_ROOT / "reproduction") -> None:
    if out.exists():
        raise SystemExit(f"{out} already exists; remove it to run the reproduction again.")
    started = time.monotonic()
    out.mkdir()
    log = out / "LOG.md"

    inspect_data.main(out)
    gene_filters.main(out)
    donor_sex.main(out)  # post-registration (POSTREG.md)
    run_null.main(out, log)
    positive_control.main(out, log)
    monocytes.main(out, log)
    # Run by run against the first run of 2026-11-16, as in the rerun of that day.
    first_run = pd.read_csv(RESULTS / "null_runs.csv")
    compare_runs(first_run, pd.read_csv(out / "null_runs.csv")).to_csv(
        out / "rerun_comparison.csv", index=False
    )
    report.main(out)
    exploratory.main(out)
    predictions.main(out)
    docs.write_documents(out, out / "documents")

    table = compare_with_committed(out, RESULTS)
    # results/null_runs_rerun.csv is the rerun of 2026-11-16; here the one
    # regenerated null run plays both parts.
    table.loc[table["file"] == "null_runs_rerun.csv", "status"] = (
        "identical"
        if (out / "null_runs.csv").read_bytes() == (RESULTS / "null_runs_rerun.csv").read_bytes()
        else "DIFFERENT"
    )
    for name in ("README.md", "report/report.md", "report/supplement.md"):
        same = (out / "documents" / name).read_bytes() == (REPO_ROOT / name).read_bytes()
        table.loc[len(table)] = [name, "identical" if same else "DIFFERENT"]
    table.to_csv(out / "comparison_with_committed.csv", index=False)

    minutes = (time.monotonic() - started) / 60
    not_identical = table[table["status"] != "identical"]
    print("\n" + table.to_string(index=False))
    print(f"\n{len(table) - len(not_identical)} of {len(table)} regenerated files are "
          f"identical to the committed ones. Runtime: {minutes:.1f} minutes.")
    if len(not_identical):
        raise SystemExit("Some files are not identical; see the table above.")


if __name__ == "__main__":
    main()
