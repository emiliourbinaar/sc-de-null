"""The one-command reproduction compares what it regenerates with what is committed."""

import pytest

from scdenull import run_all
from scdenull.run_all import compare_with_committed


def test_donor_sex_is_regenerated_into_the_reproduction_directory(tmp_path, monkeypatch):
    """results/donor_sex.csv is committed, so a reproduction without it would
    end with "not regenerated"."""
    class Reached(Exception):
        pass

    def donor_sex_main(out):
        raise Reached(out)

    def too_far(*args):
        raise AssertionError("donor_sex was not run")

    monkeypatch.setattr(run_all.inspect_data, "main", lambda out: None)
    monkeypatch.setattr(run_all.gene_filters, "main", lambda out: None)
    monkeypatch.setattr(run_all.run_null, "main", too_far)
    monkeypatch.setattr("scdenull.donor_sex.main", donor_sex_main)

    with pytest.raises(Reached, match="reproduction"):
        run_all.main(tmp_path / "reproduction")


def test_regenerated_files_are_compared_with_the_committed_ones(tmp_path):
    committed, reproduced = tmp_path / "results", tmp_path / "reproduction"
    for directory in (committed, reproduced):
        (directory / "figures").mkdir(parents=True)
    (reproduced / "per_gene").mkdir()

    for name, old, new in [
        ("null_summary.csv", "a,b\n1,2\n", "a,b\n1,2\n"),
        ("verdict.txt", "Verdict: Replicated.\n", "Verdict: Partial.\n"),
        ("figures/null.png", "png-bytes", "png-bytes"),
    ]:
        (committed / name).write_text(old)
        (reproduced / name).write_text(new)
    (reproduced / "new_table.csv").write_text("x\n")
    (committed / "old_table.csv").write_text("x\n")
    # Not compared: per-gene files are not committed, and the run's own log.
    (reproduced / "per_gene" / "null_rerun.csv.gz").write_text("large")
    (reproduced / "LOG.md").write_text("log")

    table = compare_with_committed(reproduced, committed).set_index("file")

    assert table["status"].to_dict() == {
        "figures/null.png": "identical",
        "new_table.csv": "not in the committed results",
        "null_summary.csv": "identical",
        "old_table.csv": "not regenerated",
        "verdict.txt": "DIFFERENT",
    }
