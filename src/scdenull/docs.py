"""Fill README.md and report/report.md from results files.

Usage: uv run python -m scdenull.docs
The prose lives in report/README.template.md and report/report.template.md.
Every number in it is a {{name}} that this module reads from a results file.
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from pathlib import Path

import pandas as pd

from scdenull.geneset import GENE_SET, GMT_SHA256, MSIGDB_VERSION
from scdenull.load import (
    CELLTYPE_COL,
    CONDITION_COL,
    CONTROL_LEVEL,
    DONOR_COL,
    EXPECTED_SHA256,
    REPO_ROOT,
    URL,
)
from scdenull.subsample import SEED
from scdenull.verdict import PSEUDOBULK_LIMIT

TEMPLATES = REPO_ROOT / "report"
BLANK = "[EMILIO: interpretation]"
# Every text that only Emilio can fill or confirm starts with this, BLANK included.
MARKER = "[EMILIO:"
# (template in TEMPLATES, document path relative to the repository root)
DOCUMENTS = [
    ("README.template.md", "README.md"),
    ("report.template.md", "report/report.md"),
    ("supplement.template.md", "report/supplement.md"),
]


ANALYSES = {
    "null_split": "Null split",
    "shuffle": "Shuffle control",
    "null_split_monocytes": "Null split",
    "positive_matched": "Matched, 4 vs 4",
    "positive_paired": "Paired, 8 donors",
}
ARMS = {"cell_level": "Cell-level", "pseudobulk": "Pseudobulk"}
PREDICTIONS = {
    1: "Cell-level median per level",
    2: "Pseudobulk: median 0, at most 7 of 35 splits, no split above 20",
    3: "Trend from 25 to 180",
    4: '"All" against 180',
    5: "Shuffle control",
    6: "Matched positive-control recovery",
    7: "CD14+ monocytes (direction only)",
}
ONE_PERCENT_RULE = "detected in >= 1% of cells"


def _number(value) -> str:
    """6196 -> "6,196", 27.0 -> "27", 4.5 -> "4.5"."""
    return f"{value:,.10g}"


def _cell(column: str, value) -> str:
    if isinstance(value, str):
        return value
    if pd.isna(value):
        return "n/a"
    if column.startswith("recovery_of"):
        return f"{value:.1%}"
    if column == "median_fraction_of_tested":
        return f"{value:.2%}"
    return _number(value)


def _level(level: str) -> str:
    return "all (unbalanced)" if level == "all" else level


def _markdown(rows: list[dict]) -> str:
    header = list(rows[0])
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join("---" for _ in header) + " |"]
    lines += ["| " + " | ".join(str(row[name]) for name in header) + " |" for row in rows]
    return "\n".join(lines)


def document_values(results: Path) -> dict[str, str]:
    """Every value the templates may use, each read from a file in `results`
    (or, where noted, from the code that fixes it).

    Each cell of null_summary.csv and positive_control_summary.csv is available
    as {{analysis.arm.level.column}}, for example
    {{null_split.cell_level.180.median}}.
    """
    values: dict[str, str] = {}

    def read(name: str) -> pd.DataFrame:
        table = pd.read_csv(results / name)
        return table.astype({"level": str}) if "level" in table else table

    null, positive = read("null_summary.csv"), read("positive_control_summary.csv")
    for summary in (null, positive):
        for row in summary.to_dict("records"):
            for column, value in row.items():
                key = f"{row['analysis']}.{row['arm']}.{row['level']}.{column}"
                values[key] = _cell(column, value)

    # --- Data and design sizes: cell_counts.csv, gene_filter_candidates.csv ---
    cells = pd.read_csv(results / "cell_counts.csv")
    values["n_cells_file"] = _number(cells["n_cells"].sum())
    values["n_donors"] = str(cells[DONOR_COL].nunique())
    populations = {
        "cd4_ctrl": ("CD4 T cells", [CONTROL_LEVEL]),
        "cd4_stim": ("CD4 T cells", ["stim"]),
        "cd4_both": ("CD4 T cells", [CONTROL_LEVEL, "stim"]),
        "mono_ctrl": ("CD14+ Monocytes", [CONTROL_LEVEL]),
    }
    for name, (cell_type, conditions) in populations.items():
        per_donor = cells[
            (cells[CELLTYPE_COL] == cell_type) & cells[CONDITION_COL].isin(conditions)
        ].groupby(DONOR_COL)["n_cells"].sum()
        values[f"{name}_cells"] = _number(per_donor.sum())
        values[f"{name}_min_per_donor"] = _number(per_donor.min())
        values[f"{name}_max_per_donor"] = _number(per_donor.max())
    filters = pd.read_csv(results / "gene_filter_candidates.csv")
    kept = filters[filters["rule"] == ONE_PERCENT_RULE].set_index(["cell_type", "conditions"])
    values["n_genes_file"] = _number(filters["n_genes_in_file"].iloc[0])
    values["universe_cd4"] = _number(kept.loc[("CD4 T cells", "ctrl"), "n_genes_kept"])
    values["universe_positive"] = _number(kept.loc[("CD4 T cells", "ctrl+stim"), "n_genes_kept"])
    values["universe_monocytes"] = _number(kept.loc[("CD14+ Monocytes", "ctrl"), "n_genes_kept"])

    # --- Run tables ---
    runs = read("null_runs.csv")
    positive_runs, monocyte_runs = read("positive_control_runs.csv"), read("monocyte_runs.csv")
    values["n_genes_tested"] = _number(runs["n_genes_tested"].iloc[0])
    values["n_splits"] = str(runs["split_id"].nunique())
    values["n_null_runs"] = str((runs["analysis"] == "null_split").sum())
    values["n_shuffle_runs"] = str((runs["analysis"] == "shuffle").sum())
    values["n_matched_runs"] = str((positive_runs["analysis"] == "positive_matched").sum())
    values["n_paired_runs"] = str((positive_runs["analysis"] == "positive_paired").sum())
    values["n_monocyte_runs"] = str(len(monocyte_runs))
    all_runs = pd.concat([runs, positive_runs, monocyte_runs])
    values["n_runs_total"] = _number(len(all_runs))
    values["n_runs_failed"] = str((all_runs["status"] != "ok").sum())
    comparison = pd.read_csv(results / "rerun_comparison.csv")
    values["rerun_identical"] = str(comparison["all_counts_match"].sum())
    values["rerun_total"] = str(len(comparison))
    values["fallback_text"] = (results / "fallback_check.txt").read_text().strip()

    # --- Verdict: verdict.txt ---
    verdict_text = (results / "verdict.txt").read_text().strip()
    values["verdict_text"] = verdict_text
    values["verdict_label"] = re.search(r"Verdict: (.+)\.$", verdict_text).group(1)

    # --- Tables ---
    def null_rows(columns: dict[str, tuple[str, str]]) -> list[dict]:
        """One row per level; for each (analysis, arm) in columns, the median
        with its range and the splits with a discovery."""
        rows = []
        for level in ["25", "50", "100", "180", "all"]:
            row = {"Cells per donor": _level(level)}
            for heading, (analysis, arm) in columns.items():
                found = null[(null["analysis"] == analysis) & (null["arm"] == arm)
                             & (null["level"] == level)]
                cell = found.iloc[0] if len(found) else None
                row[f"{heading}: median (range)"] = "not run" if cell is None else (
                    f"{_number(cell['median'])} ({_number(cell['min'])} to {_number(cell['max'])})"
                )
                row[f"{heading}: splits with a discovery"] = (
                    "" if cell is None else _number(cell["runs_with_discovery"])
                )
            if any(value not in ("not run", "") for key, value in row.items()
                   if key != "Cells per donor"):
                rows.append(row)
        return rows

    values["null_table"] = _markdown(null_rows({
        "Cell-level": ("null_split", "cell_level"),
        "Pseudobulk": ("null_split", "pseudobulk"),
        "Shuffle": ("shuffle", "cell_level"),
    }))
    values["monocyte_table"] = _markdown(null_rows({
        "Cell-level": ("null_split_monocytes", "cell_level"),
        "Pseudobulk": ("null_split_monocytes", "pseudobulk"),
    }))
    def recovered(row: dict) -> str:
        spread = f" ({_number(row['recovered_min'])} to {_number(row['recovered_max'])})"
        return _number(row["recovered_median"]) + (spread if row["n_runs"] > 1 else "")

    values["positive_table"] = _markdown([
        {
            "Design": ANALYSES[row["analysis"]],
            "Arm": ARMS[row["arm"]],
            "Cells per donor": _level(row["level"]),
            "Genes recovered": recovered(row),
            f"Of {row['n_set_in_universe']} tested": _cell("recovery_of", row["recovery_of_universe_median"]),
            f"Of {row['n_set_in_file']} in the file": _cell("recovery_of", row["recovery_of_file_median"]),
            f"Of {row['n_set']} in the set": _cell("recovery_of", row["recovery_of_set_median"]),
        }
        for row in positive.to_dict("records")
    ])
    values["positive_matched_table"] = _markdown([
        {
            "Arm": ARMS[row["arm"]],
            "Cells per donor": _level(row["level"]),
            "Genes recovered": recovered(row),
            "Median recovery": _cell("recovery_of", row["recovery_of_universe_median"]),
            "Range": f"{_cell('recovery_of', row['recovery_of_universe_min'])} to "
                     f"{_cell('recovery_of', row['recovery_of_universe_max'])}",
        }
        for row in positive[positive["analysis"] == "positive_matched"].to_dict("records")
    ])
    values["pseudobulk_limit"] = str(PSEUDOBULK_LIMIT)
    first = positive.iloc[0]
    values["n_set"] = str(first["n_set"])
    values["n_set_in_file"] = str(first["n_set_in_file"])
    values["n_set_in_universe"] = str(first["n_set_in_universe"])

    # --- Predictions: predictions_check.csv ---
    check = pd.read_csv(results / "predictions_check.csv").fillna("")
    for result in ("inside", "outside"):
        values[f"predictions_{result}"] = str((check["result"] == result).sum())
    values["predictions_total"] = str(check["result"].isin(["inside", "outside"]).sum())
    values["predictions_table"] = _markdown([
        {
            "Prediction": f"{number}. {PREDICTIONS[number]}",
            "Checks": len(rows),
            "Inside": (rows["result"] == "inside").sum(),
            "Outside": (rows["result"] == "outside").sum(),
        }
        for number, rows in check.groupby("prediction")
    ])
    values["predictions_misses_table"] = _markdown([
        {"Prediction": row["prediction"], "Quantity": row["quantity"],
         "Predicted": row["predicted"], "Observed": row["observed"]}
        for row in check[check["result"] == "outside"].to_dict("records")
    ])

    # --- Exploratory (post hoc): exploratory_*.csv ---
    exploratory = []
    for arm, level in [("pseudobulk", "180"), ("pseudobulk", "all"), ("cell_level", "180")]:
        called = pd.read_csv(results / f"exploratory_{arm}_{level}_called_genes.csv")
        splits = called["n_splits_called"]
        exploratory.append({
            "Arm": ARMS[arm],
            "Cells per donor": _level(level),
            "Genes called in at least one split": len(called),
            "In exactly one split": (splits == 1).sum(),
            "In 5 or more splits": (splits >= 5).sum(),
            "Most splits for one gene": f"{splits.max()} ({called['gene'].iloc[0]})",
        })
    values["exploratory_table"] = _markdown(exploratory)

    # --- Fixed by code or by the pre-registration, not by a result ---
    values["seed"] = str(SEED)
    values["data_url"] = URL
    values["data_sha256"] = EXPECTED_SHA256
    values["gene_set"] = GENE_SET
    values["msigdb_version"] = MSIGDB_VERSION
    values["gmt_sha256"] = GMT_SHA256
    prereg = (REPO_ROOT / "PREREG.md").read_text()
    amendments = prereg.split("## Amendments", 1)[1]
    headings = re.findall(r"^### (.+)$", amendments, flags=re.MULTILINE)
    values["amendments_list"] = "\n".join(f"- {heading}" for heading in headings)
    values["n_amendments"] = str(len(headings))
    return values


class UnfilledBlank(Exception):
    """A document still holds a marker that only Emilio can fill or confirm."""


def write_documents(results: Path, root: Path, templates: Path = TEMPLATES) -> None:
    """Fill every template from the files in `results` and write the documents
    under root.

    A document whose rendered text still contains MARKER is not written: the
    interpretation paragraphs, and the placeholder in the report's AI-use
    statement for the sentence saying Emilio wrote them, are Emilio's to fill or
    confirm. The other documents are written, then UnfilledBlank is raised.
    """
    values = document_values(results)
    refused = []
    for template, target in DOCUMENTS:
        text = render((templates / template).read_text(), values)
        if MARKER in text:
            refused.append(target)
            continue
        path = root / target
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
    if refused:
        raise UnfilledBlank(
            f'not written, because a "{MARKER}" marker is still in the text: {", ".join(refused)}'
        )


def main(results: Path = REPO_ROOT / "results", root: Path = REPO_ROOT) -> None:
    try:
        write_documents(results, root)
    except UnfilledBlank as error:
        raise SystemExit(str(error)) from None


def render(template: str, values: Mapping[str, str]) -> str:
    """Replace every {{name}} in template by values[name]. A name without a
    value raises KeyError: a document is never written with a gap."""
    def fill(match: re.Match) -> str:
        name = match.group(1)
        if name not in values:
            raise KeyError(f"no value for {{{{{name}}}}}")
        return values[name]

    return re.sub(r"\{\{([^{}]+)\}\}", fill, template)


if __name__ == "__main__":
    main()
