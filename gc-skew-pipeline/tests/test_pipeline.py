"""
Unit and integration tests. Run from the project folder with:  pytest -q
They use a synthetic genome, so no network connection is needed.
"""

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "tests"))

import genome_analysis as ga  # noqa: E402
from make_test_genome import build  # noqa: E402
from Bio import SeqIO  # noqa: E402


# ---- pure functions ------------------------------------------------------
def test_gc_fraction_basic():
    assert ga.gc_fraction("GGCC") == 1.0
    assert ga.gc_fraction("ATGC") == 0.5


def test_gc_fraction_ignores_ambiguous_bases():
    assert ga.gc_fraction("GCNNNNAT") == 0.5


def test_gc_fraction_rejects_all_ambiguous():
    with pytest.raises(ga.ValidationError):
        ga.gc_fraction("NNNN")


def test_codon_position_gc_drops_stop_codon():
    # codons ATG, GCC; stop TAA removed -> pos1 A,G pos2 T,C pos3 G,C
    assert ga.codon_position_gc("ATGGCCTAA") == (0.5, 0.5, 1.0)


def test_codon_position_gc_rejects_bad_length():
    with pytest.raises(ga.ValidationError):
        ga.codon_position_gc("ATGG")


def test_skew_signs():
    df = ga.windowed_gc_skew("G" * 10 + "C" * 10, window=10)
    assert list(df["gc_skew"]) == [1.0, -1.0]
    assert list(df["cumulative_skew"]) == [1.0, 0.0]


def test_skew_rejects_short_sequence():
    with pytest.raises(ga.ValidationError):
        ga.windowed_gc_skew("GC" * 5, window=100)


@pytest.mark.parametrize("a,b,expected", [(10, 90, 20), (0, 50, 50), (5, 5, 0)])
def test_circular_distance(a, b, expected):
    assert ga.circular_distance(a, b, 100) == expected


# ---- whole-genome analysis on a synthetic chromosome ---------------------
def test_analyser_recovers_known_answers():
    rec = build(length=400_000, gc3=0.7, seed=1)
    summary, genes, skew = ga.GenomeAnalyser(rec, window=10_000).run()
    L = summary.length_bp
    assert summary.n_cds_used == 10
    assert abs(summary.mean_gc3 - 0.7) < 0.05
    # origin predicted within 5% of the true origin (position 0) ...
    assert ga.circular_distance(summary.predicted_ori, 0, L) / L < 0.05
    # ... terminus within 5% of the midpoint, and dnaA close to the origin
    assert abs(summary.predicted_ter - L / 2) / L < 0.05
    assert summary.ori_to_dnaA_frac < 0.05


def test_missing_file_gives_exit_code_3(tmp_path):
    rc = ga.main([str(tmp_path / "nope.gb"), "-o", str(tmp_path)])
    assert rc == ga.EXIT_INPUT_ERROR


def test_non_genbank_file_gives_exit_code_3(tmp_path):
    bad = tmp_path / "bad.gb"
    bad.write_text("this is not a GenBank file\n")
    assert ga.main([str(bad), "-o", str(tmp_path)]) == ga.EXIT_INPUT_ERROR


def test_genome_without_genes_gives_exit_code_4(tmp_path):
    rec = build(length=100_000, gc3=0.5, seed=2)
    rec.features = []
    path = tmp_path / "nogenes.gb"
    SeqIO.write(rec, path, "genbank")
    assert ga.main([str(path), "-o", str(tmp_path)]) == ga.EXIT_VALIDATION_ERROR


def test_bad_window_argument_exits_2(tmp_path):
    with pytest.raises(SystemExit) as exc:
        ga.main(["x.gb", "-o", str(tmp_path), "-w", "-5"])
    assert exc.value.code == 2


def test_cli_writes_outputs(tmp_path):
    path = tmp_path / "t.gb"
    SeqIO.write(build(length=200_000, gc3=0.6, seed=3), path, "genbank")
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(ROOT / "src" / "genome_analysis.py"),
                           str(path), "-o", str(out), "-w", "5000"])
    assert proc.returncode == 0
    summary = json.loads((out / "TEST_000001.1.summary.json").read_text())
    assert summary["window_bp"] == 5000
    assert (out / "TEST_000001.1.genes.tsv").exists()
    assert (out / "TEST_000001.1.skew.tsv").exists()
