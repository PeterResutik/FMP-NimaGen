"""frames.py: placing a molecule (an amplicon's sequence from FDSTOOLS) into a region."""
import json
from pathlib import Path

import pytest

import frames
import write_report as wr

HERE = Path(__file__).parent
AMPLICONS = json.loads((HERE / "fixtures" / "placement_mitoleaf_amplicons.json").read_text())
LIBRARY = HERE.parent / "resources" / "fdstools" / "mtNG_library_file.txt"
R16189, R310, R57 = frames.REGIONS["16180-16193"], frames.REGIONS["300-315"], frames.REGIONS["57-60"]


@pytest.fixture
def rcrs(reference):
    return "".join(reference)


def amplicon(rcrs, start, end, edits={}):
    """rCRS start..end with edits {position: replacement}; '' deletes, 2+ bases insert after the first."""
    return "".join(edits.get(p, rcrs[p - 1]) for p in range(start, end + 1))


def test_each_region_lies_in_one_amplicon():
    ranges = wr.load_amplicon_ranges(LIBRARY)
    assert frames.covering(R57, ranges) == ["mtNG_001"]
    assert frames.covering(R310, ranges) == ["mtNG_003"]
    assert frames.covering(R16189, ranges) == ["mtNG_097"]


@pytest.mark.parametrize("edits, expected", [
    ({}, "AAAACCCCCTCCCC"),
    ({16177: "G"}, "AAAACCCCCTCCCC"),           # variant in the flank CACATC the old cut relied on
    ({16197: "A"}, "AAAACCCCCTCCCC"),           # ... and in ATGCTT on the other side
    ({16179: "CA"}, "AAAAACCCCCTCCCC"),         # an A inserted before the region joins its A-run
    ({16179: "CC"}, "AAAACCCCCTCCCC"),          # a C there lengthens the run in front, not the region
    ({16179: ""}, "AAAACCCCCTCCCC"),            # deletion right before the region
    ({16193: "CC"}, "AAAACCCCCTCCCCC"),         # insertion right after the region belongs to it
    ({16120: "", 16121: ""}, "AAAACCCCCTCCCC"),  # a deletion upstream moves every later base
    ({16110: "TAAA"}, "AAAACCCCCTCCCC"),        # ... and so does an insertion
    ({16183: "C", 16189: "C", 16193: "CC", 16217: "C"}, "AAACCCCCCCCCCCC"),
])
def test_16180_16193(rcrs, edits, expected):
    assert frames.region_bases(amplicon(rcrs, 16094, 16276, edits), 16094, 16276, R16189, rcrs) == expected


def test_300_315_and_57_60(rcrs):
    assert frames.region_bases(amplicon(rcrs, 259, 367, {315: "CC"}), 259, 367, R310, rcrs) == "AAACCCCCCCTCCCCCC"
    assert frames.region_bases(amplicon(rcrs, 19, 155, {57: "CT"}), 19, 155, R57, rcrs) == "CTTTT"


def test_molecules_are_summed_per_region_sequence(rcrs):
    sequences = [
        (amplicon(rcrs, 16094, 16276, {16189: "C"}), 60),
        (amplicon(rcrs, 16094, 16276, {16189: "C", 16217: "C"}), 30),   # differs outside the region only
        (amplicon(rcrs, 16094, 16276), 10),
        ("Other sequences", 7),
    ]
    assert frames.region_molecules(sequences, 16094, 16276, R16189, rcrs) == [
        ("AAAACCCCCCCCCC", 90), ("AAAACCCCCTCCCC", 10)]


@pytest.mark.parametrize("case", AMPLICONS, ids=lambda c: f"{c['region']}:{c['example']}")
def test_mitoleaf_amplicons(rcrs, case):
    """The whole amplicon of one example haplogroup for every distinct mitoLEAF
    molecule in the three regions; placement must give that molecule."""
    region = frames.REGIONS[case["region"]]
    assert frames.region_bases(case["sequence"], case["start"], case["end"], region, rcrs) == case["molecule"]


@pytest.mark.parametrize("region, start, end, edits, expected", [
    # one C more in the C-stretch and G316A next to it: the change split differently by
    # another aligner (G316C -316.1A) could otherwise be counted on both sides of the edge
    (R310, 259, 367, {297: "G", 315: "CC", 316: "A"}, ("AAACCCCCCCTCCCCCC", ["A297G", "G316A"])),
    (R16189, 16094, 16276, {16179: "CC"}, ("AAAACCCCCTCCCC", ["-16179.1C"])),     # lengthens the run in front
    (R16189, 16094, 16276, {16176: "T", 16217: "C"}, ("AAAACCCCCTCCCC", ["C16176T"])),  # 16217 is past the flank
])
def test_region_and_flank_from_one_alignment(rcrs, region, start, end, edits, expected):
    assert frames.region_and_flank(amplicon(rcrs, start, end, edits), start, end, region, rcrs) == expected


def test_flank_rows(rcrs):
    sequences = [(amplicon(rcrs, 16094, 16276, {16176: "T", 16179: "CC"}), 60),
                 (amplicon(rcrs, 16094, 16276, {16176: "T"}), 37),
                 (amplicon(rcrs, 16094, 16276, {16176: "G"}), 3)]
    rows = frames.flank_rows(sequences, 16094, 16276, R16189, rcrs, coverage=100)
    # 97% T is major; 3% G stays under min_vf; the insertion in 60% is minor
    assert [(label, round(share), present) for label, share, present in rows] == [("C16176T", 97, None),
                                                                                ("-16179.1c", 60, None)]


def test_flank_rows_one_row_per_position(rcrs):
    # T 60%, G 30% and rCRS C 10% at 16176: one row with the code of all three
    sequences = [(amplicon(rcrs, 16094, 16276, {16176: "T"}), 60),
                 (amplicon(rcrs, 16094, 16276, {16176: "G"}), 30),
                 (amplicon(rcrs, 16094, 16276, {}), 10)]
    rows = frames.flank_rows(sequences, 16094, 16276, R16189, rcrs, coverage=100)
    assert rows == [("C16176B", {"T": 60.0, "G": 30.0}, {"T": 60.0, "G": 30.0, "C": 10.0})]


def test_flank_rows_rcrs_share_leaves_out_deleted_molecules(rcrs):
    # T 92% and 8% without a base at 16176: no C is left, so T is major
    sequences = [(amplicon(rcrs, 16094, 16276, {16176: "T"}), 92),
                 (amplicon(rcrs, 16094, 16276, {16176: ""}), 8)]
    rows = frames.flank_rows(sequences, 16094, 16276, R16189, rcrs, coverage=100)
    assert rows == [("C16176T", 92.0, None)]
