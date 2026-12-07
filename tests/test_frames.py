"""frames.py: the shared and the separate frame in 16180-16193, 300-315 and 57-60."""
import itertools
import json
from pathlib import Path

import pytest

import frames
import notation

MOLECULES = json.loads((Path(__file__).parent / "fixtures" / "frame_mitoleaf_molecules.json").read_text())
R16189, R310, R57 = frames.REGIONS["16180-16193"], frames.REGIONS["300-315"], frames.REGIONS["57-60"]


@pytest.fixture
def rcrs(reference):
    return "".join(reference)


def mol(a, c, x=None, c2=None):
    """A leading A-run, a C-run and optionally an interrupt base with a second C-run."""
    return "A" * a + "C" * c + ("" if x is None else x + "C" * c2)


def report(region, molecules, frame, rcrs):
    """Rows as the spec writes them: majors plain, minors with their rounded share,
    per base where a code holds several bases other than rCRS."""
    coverage = sum(reads for _, reads in molecules)

    def shown(label, share):
        if isinstance(share, dict):
            return f"{label} " + ", ".join(f"{b} {s:.0f}%" for b, s in share.items())
        return label if label[-1] in "ACGT-" and share >= 90 else f"{label} {share:.0f}%"
    return [shown(label, share) for label, share, _present in frames.rows(region, molecules, coverage, frame, rcrs)]


def test_rows_give_the_shares_of_a_point_heteroplasmy(rcrs):
    # 96 molecules as rCRS, 4 with C at 16189: T16189Y, both bases' shares for the depth rule
    rows = frames.rows(R16189, [(mol(4, 5, "T", 4), 96), (mol(4, 10), 4)], 100, "separate", rcrs, min_vf=2.0)
    assert rows == [("T16189Y", 4.0, {"T": 96.0, "C": 4.0})]


# The worked examples of the spec (16180-16193); reads out of 100
SPEC = [
    (1, [(mol(4, 5, "T", 4), 100)], [], []),
    (2, [(mol(4, 10), 100)], ["T16189C"], ["T16189C"]),
    (3, [(mol(4, 11), 100)], ["T16189C", "-16193.1C"], ["T16189C", "-16193.1C"]),
    (4, [(mol(3, 11), 100)], ["A16183C", "T16189C"], ["A16183-", "T16189C", "-16193.1C"]),
    (5, [(mol(4, 10), 70), (mol(4, 11), 30)], ["T16189C", "-16193.1c 30%"], ["T16189C", "-16193.1c 30%"]),
    (6, [(mol(3, 11), 70), (mol(4, 10), 30)], ["A16183M 70%", "T16189C"], ["A16183a 70%", "T16189C", "-16193.1c 70%"]),
    (7, [(mol(4, 5, "T", 4), 60), (mol(4, 10), 40)], ["T16189Y 40%"], ["T16189Y 40%"]),
    (8, [(mol(2, 10), 10), (mol(3, 10), 20), (mol(3, 11), 30), (mol(2, 12), 20), (mol(3, 12), 10), (mol(3, 13), 10)],
     ["A16182M 30%", "A16183C", "T16189C", "C16192c 10%", "C16193c 30%", "-16193.1c 20%", "-16193.2c 10%"],
     ["A16182a 30%", "A16183-", "T16189C", "-16193.1c 70%", "-16193.2c 40%", "-16193.3c 10%"]),
    (9, [("AAACA" + "CCCCCTCCCC", 100)], ["-16182.1C"], ["-16182.1C"]),
    (10, [(mol(3, 6, "T", 4), 100)], ["A16183C"], ["A16183-", "-16188.1C"]),
    (11, [(mol(3, 5, "T", 4), 100)], ["A16183C", "C16188-"], ["A16183-"]),
    (12, [(mol(4, 5, "T", 5), 100)], ["-16193.1C"], ["-16193.1C"]),
    (13, [(mol(4, 5, "T", 4), 60), (mol(4, 10), 25), (mol(4, 11), 10), (mol(4, 12), 5)],
     ["T16189Y 40%", "-16193.1c 15%"], ["T16189Y 40%", "-16193.1c 15%"]),
    # three bases at 16189: one row with their code (spec point 9)
    (14, [(mol(4, 5, "T", 4), 40), (mol(4, 10), 30), (mol(3, 6, "A", 4), 10), (mol(4, 11), 10), (mol(4, 5, "T", 5), 10)],
     ["A16183M 10%", "T16189H C 40%, A 10%", "-16193.1c 20%"],
     ["A16183a 10%", "-16188.1c 10%", "T16189H C 40%, A 10%", "-16193.1c 20%"]),
    (15, [("AAACACCCCCCCCC", 63), ("AAACACCCCCCCCCC", 30), ("AAACACCCCCCCCCCC", 4), ("AAACACCCCCCCC", 4)],
     ["-16182.1C", "T16189C", "C16193c 66%"], ["-16182.1C", "T16189C", "C16193c 66%"]),
    (16, [("AAAACCCTCCCCCC", 100)], ["C16187T", "T16189C"], ["C16187T", "T16189C"]),
]


@pytest.mark.parametrize("example, molecules, shared, separate", SPEC, ids=[f"example{s[0]}" for s in SPEC])
def test_spec_examples(rcrs, example, molecules, shared, separate):
    assert report(R16189, molecules, "shared", rcrs) == shared
    assert report(R16189, molecules, "separate", rcrs) == separate


@pytest.mark.parametrize("region, molecule, expected", [
    # one base inside a leading run that keeps all its bases: an insertion
    (R16189, "AAACACCCCCCCCC", ["-16182.1C", "T16189C", "C16193-"]),   # D1f3a
    (R16189, "AACAACCCCTCCCC", ["-16181.1C", "C16188-"]),              # M73a
    (R16189, "ACAAACCCCTCCCC", ["-16180.1C", "C16188-"]),              # M73a1
    (R16189, "AAAGACCCCCTCCCC", ["-16182.1G"]),
    (R310, "AACACCCCCCCTCCCCC", ["-301.1C"]),
    # a leading run that has lost a base of its own: a substitution
    (R16189, "AACACCCCCTCCCC", ["A16182C"]),                           # L2a1
    (R16189, "ACACACCCCCCCCC", ["A16181C", "A16183C", "C16184A", "T16189C"]),  # B4c2
])
def test_base_inside_the_leading_run(rcrs, region, molecule, expected):
    assert frames.labels(region, molecule, "shared", rcrs) == expected
    assert frames.labels(region, molecule, "separate", rcrs) == expected


@pytest.mark.parametrize("molecule, shared, separate", [
    (mol(3, 7, "T", 6), ["-315.1C"], ["-315.1C"]),
    (mol(3, 8, "T", 6), ["-309.1C", "-315.1C"], ["-309.1C", "-315.1C"]),
    (mol(3, 6, "T", 5), ["C309-"], ["C309-"]),
    (mol(3, 13), ["T310C"], ["T310C"]),
    (mol(2, 8, "T", 5), ["A302C"], ["A302-", "-309.1C"]),       # boundary shift
])
def test_300_315(rcrs, molecule, shared, separate):
    assert report(R310, [(molecule, 100)], "shared", rcrs) == shared
    assert report(R310, [(molecule, 100)], "separate", rcrs) == separate


@pytest.mark.parametrize("shift, shared, separate", [
    (7, ["A302M 7%", "-315.1C"], ["-315.1C"]),
    (12, ["A302M 12%", "-315.1C"], ["A302a 12%", "-309.1c 12%", "-315.1C"]),
])
def test_boundary_shift_uses_each_spellings_threshold(rcrs, shift, shared, separate):
    # a substitution in the shared frame (from --min_vf, 5%), a length change in the
    # separate frame (from --lh_thresh, 10%); spec point 15 as revised
    molecules = [(mol(3, 7, "T", 6), 100 - shift), (mol(2, 8, "T", 6), shift)]
    assert report(R310, molecules, "shared", rcrs) == shared
    assert report(R310, molecules, "separate", rcrs) == separate


@pytest.mark.parametrize("molecule, expected", [("CTTTT", ["T57C", "-60.1T"]), ("TTT", ["T60-"])])
def test_57_60_laid_from_the_left_in_both_frames(rcrs, molecule, expected):
    assert report(R57, [(molecule, 100)], "shared", rcrs) == expected
    assert report(R57, [(molecule, 100)], "separate", rcrs) == expected


@pytest.mark.parametrize("molecule, expected", [
    ("AAAACCCCCTCCTC", ["C16192T"]),              # T kept, a second non-C base
    ("AAAACCCCCCCCTC", ["T16189C", "C16192T"]),   # L2a1: laid from the left, not anchored at the T
])
def test_anchor_only_where_it_saves_changes(rcrs, molecule, expected):
    for frame in ("shared", "separate"):
        assert report(R16189, [(molecule, 100)], frame, rcrs) == expected


def test_on_a_tie_only_the_separate_frame_anchors(rcrs):
    # M13a: one C fewer before the T, one more after it; both readings need two changes
    molecule = "AAAACCCCTCCCCC"
    assert report(R16189, [(molecule, 100)], "shared", rcrs) == ["C16188T", "T16189C"]    # as mitoLEAF
    assert report(R16189, [(molecule, 100)], "separate", rcrs) == ["C16188-", "-16193.1C"]  # the T stays


def test_of_two_equally_close_candidates_the_cheaper_anchors(rcrs):
    # Z1a1a: in the separate reading both T's are two places from 16189
    assert report(R16189, [("AACCCTCCCTCCCC", 100)], "separate", rcrs) == [
        "A16182-", "A16183-", "C16187T", "-16188.1C", "-16188.2C"]


def test_s26_02989(rcrs):
    """Eight molecules without the T, the largest at 31% (a real sample)."""
    molecules = [(mol(2, 12), 33), (mol(2, 11), 22), (mol(3, 11), 15), (mol(2, 13), 9),
                 (mol(3, 12), 9), (mol(2, 10), 8), (mol(3, 10), 7), (mol(3, 13), 3)]
    assert report(R16189, molecules, "shared", rcrs) == [
        "A16182M 68%", "A16183C", "T16189C", "C16193c 35%", "-16193.1c 20%"]
    assert report(R16189, molecules, "separate", rcrs) == [
        "A16182a 68%", "A16183-", "T16189C", "-16193.1c 86%", "-16193.2c 51%", "-16193.3c 11%"]


@pytest.mark.parametrize("case", MOLECULES, ids=lambda c: f"{c['region']}:{c['example']}")
def test_mitoleaf_molecules(rcrs, case):
    """Every distinct molecule the mitoLEAF haplogroups have in these regions. The
    shared frame equals mitoLEAF's labels except for L5a (mitoLEAF writes A16183-),
    U2e3a (a tie read the other way), M39 in 57-60, and D1f3a, M73a, M73a1 and A2g2,
    where a C inside the full A-run is an insertion (mitoLEAF writes C16184A)."""
    region = frames.REGIONS[case["region"]]
    assert frames.labels(region, case["molecule"], "shared", rcrs) == case["shared"]
    assert frames.labels(region, case["molecule"], "separate", rcrs) == case["separate"]


def structures(region):
    """Every run structure of a region: for the C-stretches a leading A-run of 1-6, a
    C-run of 1-12, the interrupt T, missing, A or G, and a second C-run of 1-10, also
    with a C, G or T inside the leading run; for 57-60 T-runs of 1-8."""
    if region.lead:
        runs = {"A" * a + "C" * c + x + "C" * c2 for a, c, x, c2 in
                itertools.product(range(1, 7), range(1, 13), ("T", "", "A", "G"), range(1, 11))}
        # a base inside the leading run (AAACA..., AACAA...)
        broken = {"A" * i + y + "A" * j + "C" * c + x + "C" * c2 for i, j, y, c, x, c2 in
                  itertools.product(range(1, 5), range(1, 5), "CGT", range(1, 13), ("T", ""), range(1, 10))}
        return sorted(runs | broken)
    return ["T" * n for n in range(1, 9)]


@pytest.mark.parametrize("frame", ["shared", "separate"])
@pytest.mark.parametrize("name", list(frames.REGIONS))
def test_labels_give_every_structure_back(reference, name, frame):
    """Labels describe their molecule exactly: applied to rCRS they give it back."""
    region = frames.REGIONS[name]
    before = reference[region.first - 2]  # an insertion may sit on the base before the region
    wrong = []
    for bases in structures(region):
        labels = frames.labels(region, bases, frame, reference)
        if notation.apply_labels(labels, reference, region.first - 1, region.last) != before + bases:
            wrong.append((bases, labels))
    assert wrong == []


@pytest.mark.parametrize("frame", ["shared", "separate"])
@pytest.mark.parametrize("molecules, expected", [
    # C and A at 16189, no T: the code of C and A only
    ([(mol(4, 10), 60), (mol(4, 5, "A", 4), 40)], ["T16189M C 60%, A 40%"]),
    # C on 94%, T and A under min_vf: major
    ([(mol(4, 10), 94), (mol(4, 5, "T", 4), 3), (mol(4, 5, "A", 4), 3)], ["T16189C"]),
])
def test_rows_one_per_position(rcrs, frame, molecules, expected):
    assert report(R16189, molecules, frame, rcrs) == expected


@pytest.mark.parametrize("molecules, expected", [
    # most reads wins
    ([(mol(4, 11), 60), (mol(4, 10), 40)], [(["T16189C", "-16193.1C"], 60)]),
    # equal reads: fewer changes from rCRS
    ([(mol(4, 11), 50), (mol(4, 10), 50)], [(["T16189C"], 50)]),
    # equal reads and equal changes: both, shown together
    ([(mol(4, 11), 50), (mol(4, 9), 50)], [(["T16189C", "-16193.1C"], 50), (["T16189C", "C16193-"], 50)]),
])
def test_dominant_molecule(rcrs, molecules, expected):
    assert sorted(frames.dominant(R16189, molecules, "separate", rcrs)) == sorted(expected)


S26_DOMINANT = [(["A16182-", "A16183-", "T16189C", "-16193.1C", "-16193.2C"], 33)]
TIED = [(["A16183-", "T16189C", "-16193.1C"], 25), (["A16183C", "T16189C", "-16193.1C"], 25)]


@pytest.mark.parametrize("dominant, coverage, row, cell", [
    # s26-02989's rows in 16180-16193: the change of the same kind at the row's position
    (S26_DOMINANT, 107, "A16181a", ""),
    (S26_DOMINANT, 107, "A16182M", ""),          # a substitution; the molecule has a deletion there
    (S26_DOMINANT, 107, "A16182a", "A16182- (30.8%)"),
    (S26_DOMINANT, 107, "-16193.2c", "-16193.2C (30.8%)"),
    (S26_DOMINANT, 107, "-16193.3c", ""),
    # two molecules tied on reads and on changes
    (TIED, 100, "T16189C", "T16189C (25.0% + 25.0%)"),
    (TIED, 100, "A16183-", "A16183- (25.0%)"),
    (TIED, 100, "A16183M", "A16183C (25.0%)"),
])
def test_dominant_cell(dominant, coverage, row, cell):
    assert frames.dominant_cell(row, dominant, coverage) == cell
