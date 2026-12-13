"""Reusing a results directory must not mislabel older optional exports."""

from pathlib import Path

import pytest

from degora.cli import main
from degora.excel_export import DEFAULT_WORKBOOK_NAME, verify_run_workbook_export


def test_rerun_separates_old_workbook_and_ablation(tmp_path, capsys) -> None:
    demo = tmp_path / "demo"
    assert main(["demo", str(demo)]) == 0
    cmd = ["run", str(demo / "degora_demo_config.xlsx")]
    assert main(cmd) == 0
    out = demo / "results"
    assert main(["ablate", str(out)]) == 0
    note = out / "ablation" / "notes.txt"
    note.write_text("keep me")
    previous = [*out.glob("DEGORA_output.*"), *out.glob("ablation/*.csv")]
    assert len(previous) == 11
    capsys.readouterr()
    assert main([*cmd, "--no-excel"]) == 0
    (archive,) = out.glob("previous-run-*")
    assert archive.name in capsys.readouterr().err
    for path in previous:
        assert not path.exists()
        assert (archive / path.relative_to(out)).is_file()
    verify_run_workbook_export(archive / DEFAULT_WORKBOOK_NAME)
    assert note.read_text() == "keep me"
    assert (out / "degora_scores.db").is_file()


def test_rerun_does_not_archive_unverified_files(tmp_path, capsys) -> None:
    from degora.cli import _archive_previous_exports

    (tmp_path / DEFAULT_WORKBOOK_NAME).write_text("edited")
    folder = tmp_path / "ablation"
    folder.mkdir()
    (folder / "degora_ablation_summary.csv").write_text("personal,work")
    _archive_previous_exports(tmp_path, no_excel=True)
    assert (tmp_path / DEFAULT_WORKBOOK_NAME).read_text() == "edited"
    assert (folder / "degora_ablation_summary.csv").read_text() == "personal,work"
    assert not list(tmp_path.glob("previous-run-*"))
    warning = capsys.readouterr().err
    assert "unverified" in warning and "ablation" in warning and "workbook" in warning


def test_failed_archive_restores_the_first_file(tmp_path, monkeypatch) -> None:
    from degora.cli import CliUsageError, _archive_previous_exports

    folder = tmp_path / "ablation"
    folder.mkdir()
    first = folder / "degora_ablation_summary.csv"
    second = folder / "degora_ablation_ranks.csv"
    first.write_text("ablation,spearman_vs_full\nfull,1\n")
    second.write_text("gene_symbol,full\nA,1\n")
    rename = Path.rename

    def fail_second(self, target):
        if self == second:
            raise PermissionError("locked")
        return rename(self, target)

    monkeypatch.setattr(Path, "rename", fail_second)
    with pytest.raises(CliUsageError, match="locked"):
        _archive_previous_exports(tmp_path, no_excel=False)
    assert first.is_file() and second.is_file()
