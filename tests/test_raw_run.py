"""Tests for the paired FASTQ workflow wrapper around the existing caller."""

from pathlib import Path
from types import SimpleNamespace

from hgt_site.cli import main
from hgt_site.simulate import SimConfig, simulate


def test_raw_run_aligns_then_uses_existing_classification_and_calling(
    tmp_path, monkeypatch, capsys
):
    import hgt_site.cli as cli
    import hgt_site.prepare as preparation

    prefix = tmp_path / "fixture"
    simulate(prefix, SimConfig(seed=1))
    reads1 = tmp_path / "sample_R1.fq.gz"
    reads2 = tmp_path / "sample_R2.fq.gz"
    reads1.write_text("synthetic placeholder; fake minimap2 is used in this test\n")
    reads2.write_text("synthetic placeholder; fake minimap2 is used in this test\n")
    database = tmp_path / "kraken-db"
    database.mkdir()

    commands = []
    workdirs = []

    def fake_which(name):
        return f"/test-bin/{name}"

    def fake_run(command, check):
        commands.append(command)
        output = Path(command[command.index("-o") + 1])
        output.write_text(Path(f"{prefix}.sam").read_text())
        return SimpleNamespace(returncode=0)

    def fake_prepare(alignments, db, workdir, reference, threads, kraken_args):
        assert Path(alignments).is_file()
        assert str(alignments).endswith(".bam")
        assert Path(f"{alignments}.bai").is_file()
        assert Path(reference) == Path(f"{prefix}.host.fa")
        workdirs.append(Path(workdir))
        return Path(f"{prefix}.kraken2.txt")

    monkeypatch.setattr(cli.shutil, "which", fake_which)
    monkeypatch.setattr(cli.subprocess, "run", fake_run)
    monkeypatch.setattr(preparation, "prepare", fake_prepare)

    output = tmp_path / "sample.tsv"
    code = main([
        "raw-run",
        "--reads1", str(reads1),
        "--reads2", str(reads2),
        "--reference", str(Path(f"{prefix}.host.fa")),
        "--host-taxid", "9606",
        "--kraken-db", str(database),
        "--threads", "1",
        "-o", str(output),
    ])

    captured = capsys.readouterr()
    assert code == 0, captured.err
    assert output.is_file()
    assert "-ax" in commands[0] and commands[0][commands[0].index("-ax") + 1] == "sr"
    assert str(reads1) in commands[0] and str(reads2) in commands[0]
    assert "candidate sites" in captured.err
    assert workdirs and not workdirs[0].exists()


def test_raw_run_fails_early_when_minimap2_is_missing(tmp_path, monkeypatch, capsys):
    import hgt_site.cli as cli

    monkeypatch.setattr(cli.shutil, "which", lambda name: None if name == "minimap2" else "/test-bin/kraken2")
    code = main([
        "raw-run", "--reads1", str(tmp_path / "r1.fq"), "--reads2", str(tmp_path / "r2.fq"),
        "--reference", str(tmp_path / "host.fa"), "--host-taxid", "562",
        "--kraken-db", str(tmp_path / "db"), "-o", str(tmp_path / "out.tsv"),
    ])
    assert code == 1
    assert "minimap2 was not found" in capsys.readouterr().err
