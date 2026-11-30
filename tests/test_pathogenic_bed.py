"""resources/pathogenic/build_bed.py: one BED feature per variant of the list, named as the report writes it, over every
position where it can be placed; the shipped BED file is the one the script builds from the shipped list."""
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

import write_report as wr

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("build_bed", ROOT / "resources" / "pathogenic" / "build_bed.py")
bb = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(bb)

PATHOGENIC = ROOT / "resources" / "pathogenic" / "mitomap_confirmed_2026-11-18.tsv"


def features(reference_fasta):
    """{name: (chrom, first, last)} with 1-based positions."""
    lines = bb.bed_lines(PATHOGENIC, reference_fasta)
    assert lines[0].startswith("track ")
    out = {}
    for line in lines[1:]:
        f = line.split("\t")
        out[f[3]] = (f[0], int(f[1]) + 1, int(f[2]))
    return out


def test_the_shipped_bed_is_built_from_the_shipped_list(reference_fasta):
    shipped = PATHOGENIC.with_suffix(".bed").read_text().splitlines()
    assert shipped == bb.bed_lines(PATHOGENIC, reference_fasta)


def test_every_variant_of_the_list_on_the_mapping_chromosome(reference_fasta):
    bed = features(reference_fasta)
    assert len(bed) == 130 and {chrom for chrom, _f, _l in bed.values()} == {"chrM"}


def test_names_are_the_reports_spelling_of_the_list(reference_fasta):
    entries = wr.load_pathogenic(str(PATHOGENIC), wr.read_reference(reference_fasta))
    spelled = [frozenset(wr.as_changes(name.split("+"))) for name in features(reference_fasta)]
    assert sorted(map(sorted, spelled), key=str) == sorted((sorted(c) for _n, c in entries), key=str)


def test_substitutions_cover_their_bases(reference_fasta):
    bed = features(reference_fasta)
    assert bed["A3243G"][1:] == (3243, 3243)
    assert bed["G11778A"][1:] == (11778, 11778)          # m.11778G>A in the list
    assert bed["T8993C+G8994A"][1:] == (8993, 8994)      # m.8993TG>CA
    assert bed["A3902G+C3904A+T3905A+T3906G+C3908T"][1:] == (3902, 3908)   # m.3902_3908inv


def test_deletions_cover_their_whole_run(reference_fasta):
    bed = features(reference_fasta)
    assert bed["C3571-"][1:] == (3566, 3571)             # m.3571del; 3566-3571 is CCCCCC
    assert bed["A12425-"][1:] == (12418, 12425)          # m.12425del; 12418-12425 is AAAAAAAA
    assert bed["T3273-"][1:] == (3271, 3273)


def test_deletions_cover_the_positions_the_report_names(reference_fasta):
    bed = features(reference_fasta)
    assert bed["T9205-+A9207-"][1:] == (9204, 9207)      # m.9205_9206del: TA out of ACATAATG at 9202


def test_insertions_cover_the_bases_around_their_run(reference_fasta):
    bed = features(reference_fasta)
    assert bed["-7471.1C"][1:] == (7465, 7472)           # C7471CC; 7466-7471 is CCCCCC
    assert bed["-8618.1T"][1:] == (8617, 8619)           # m.8618_8619insT: a T after 8617 or after 8618
    assert bed["-5537.1T"][1:] == (5537, 5538)           # A5537insT; no run: between 5537 and 5538


def test_a_list_that_does_not_fit_the_reference_stops(tmp_path, reference_fasta):
    bad = tmp_path / "bad.tsv"
    bad.write_text("position\tref\talt\tallele\tlocus\n3243\tC\tG\tC3243G\tMT-TL1\n")
    with pytest.raises(ValueError, match="C3243G"):
        bb.bed_lines(str(bad), reference_fasta)


def test_script_writes_the_bed(reference_fasta):
    out = subprocess.run([sys.executable, str(ROOT / "resources" / "pathogenic" / "build_bed.py"), str(PATHOGENIC),
                          str(reference_fasta)], capture_output=True, text=True, check=True).stdout.splitlines()
    assert out == bb.bed_lines(PATHOGENIC, reference_fasta)
