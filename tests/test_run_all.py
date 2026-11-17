"""The one-command reproduction compares what it regenerates with what is committed."""

from scdenull.run_all import compare_with_committed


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
