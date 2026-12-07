"""process_fdstools_output_improved_better.py: FDSTOOLS sast rows -> report labels."""
import pandas as pd
import pytest

import process_fdstools_output_improved_better as fds

LIBRARY = """[genome_position]
mtNG_001 = chrM, 19, 155
mtNG_002 = chrM, 133, 267
mtNG_003 = chrM, 259, 367
mtNG_004 = chrM, 360, 480
mtNG_005 = chrM, 470, 610
mtNG_006 = chrM, 600, 800
mtNG_096 = chrM, 15900, 16101
mtNG_097 = chrM, 16094, 16276
[flanks]
"""


def run(tmp_path, rows, depth=10, tssv=None, reference_fasta=None, frame="separate", library_text=LIBRARY):
    """rows: (marker, sequence, reads) as in a sast.csv; tssv: (marker, sequence, reads)
    as in a tssv.csv, which switches the frames on. Returns the report table."""
    library = tmp_path / "library.txt"
    library.write_text(library_text)
    sast = tmp_path / "sample.sast.csv"
    pd.DataFrame([{"marker": m, "sequence": s, "flags": "", "total": n, "total_mp_sum": 0}
                  for m, s, n in rows]).to_csv(sast, sep="\t", index=False)
    tssv_path = None
    if tssv is not None:
        tssv_path = tmp_path / "sample.tssv.csv"
        pd.DataFrame([{"marker": m, "sequence": s, "total": n, "forward": n, "reverse": 0}
                      for m, s, n in tssv]).to_csv(tssv_path, sep="\t", index=False)
    out = tmp_path / "sample.txt"
    fds.process_fdstools_sast(str(sast), str(library), str(out),
                              min_variant_frequency_pct=5.0, depth_threshold=depth,
                              length_heteroplasmy_threshold=10.0,
                              tssv_path=tssv_path and str(tssv_path),
                              reference_path=reference_fasta and str(reference_fasta), frame=frame)
    return pd.read_csv(out, sep="\t")


def calls(report):
    return dict(zip(report["FDSTOOLS"], report["vf_FDS"]))


def low_amplicons(report):
    low = report[report["FDSTOOLS"] == "LOW"]
    return dict(zip(low["marker"], low["rd_FDS"]))



def row_of(report, label):
    return report[report["FDSTOOLS"] == label].iloc[0]


def test_a_label_one_of_two_amplicons_lists_counts_the_reads_of_both(tmp_path):
    # 262 lies in 002 (133-267) and 003 (259-367); only 003 lists the T: 60 of 2,000 reads
    report = run(tmp_path, [("mtNG_002", "REF", 1000), ("mtNG_003", "REF", 940), ("mtNG_003", "C262T", 60)])
    assert "C262Y" not in calls(report)


def test_a_label_both_amplicons_list_names_both(tmp_path):
    report = run(tmp_path, [("mtNG_002", "REF", 940), ("mtNG_002", "C262T", 60),
                            ("mtNG_003", "REF", 940), ("mtNG_003", "C262T", 60)])
    row = row_of(report, "C262Y")
    assert row["vf_FDS"] == 6.0 and row["rd_FDS"] == 120 and row["rd_total_FDS"] == 2000
    assert row["marker"] == "mtNG_002, mtNG_003"
    assert row["marker_range"] == "133-267, 259-367"
    assert row["num_markers"] == 2


def test_an_amplicon_without_reads_does_not_count(tmp_path):
    # 002 has no reads (it is LOW): 262 rests on 003 alone
    report = run(tmp_path, [("mtNG_003", "REF", 940), ("mtNG_003", "C262T", 60)])
    row = row_of(report, "C262Y")
    assert row["vf_FDS"] == 6.0 and row["marker"] == "mtNG_003" and row["num_markers"] == 1


def test_amplicon_100_covers_both_sides_of_the_origin(tmp_path):
    library = "[genome_position]\nmtNG_001 = chrM, 19, 155\nmtNG_100 = chrM, 16471, 16569, 1, 33\n[flanks]\n"
    report = run(tmp_path, [("mtNG_001", "REF", 900), ("mtNG_100", "REF", 800), ("mtNG_100", "T25C", 100)],
                 library_text=library)
    row = row_of(report, "T25Y")
    assert row["rd_total_FDS"] == 1800 and row["marker"] == "mtNG_001, mtNG_100" and row["num_markers"] == 2

@pytest.mark.parametrize("threshold", [10, 90])
def test_lh_bounds_same_for_either_side(threshold):
    assert fds.lh_bounds_pct(threshold) == (10, 90)


def test_frequency_counts_reads_without_other_sequences(tmp_path):
    report = run(tmp_path, [("mtNG_001", "T152C", 498), ("mtNG_001", "Other sequences", 27)])
    assert calls(report)["T152C"] == 100.0


def test_low_counts_all_rows_of_an_amplicon_and_keeps_its_calls(tmp_path):
    # 6 reads plus an "Other sequences" row: flagged, and the call is still reported
    report = run(tmp_path, [("mtNG_002", "T204C", 6), ("mtNG_002", "Other sequences", 20)])
    assert low_amplicons(report)["mtNG_002"] == 6
    assert calls(report)["T204C"] == 100.0


def test_amplicon_missing_from_the_file_is_low(tmp_path):
    report = run(tmp_path, [("mtNG_001", "T152C", 498)])
    assert low_amplicons(report)["mtNG_004"] == 0
    assert "mtNG_001" not in low_amplicons(report)


@pytest.mark.parametrize("with_insertion, expected", [
    (5, {}),
    (50, {"-315.1c": 50.0}),
    (95, {"-315.1C": 95.0}),
])
def test_insertion_floor_minor_major(tmp_path, with_insertion, expected):
    report = run(tmp_path, [("mtNG_003", "A263G 315.1C", with_insertion),
                            ("mtNG_003", "A263G", 100 - with_insertion)])
    length_calls = {k: v for k, v in calls(report).items() if "." in k}
    assert length_calls == expected


@pytest.mark.parametrize("with_deletion, expected", [
    (5, {}),
    (40, {"A523a": 40.0, "C524c": 40.0}),
    (100, {"A523-": 100.0, "C524-": 100.0}),
])
def test_deletion_floor_minor_major(tmp_path, with_deletion, expected):
    rows = [("mtNG_005", "A523DEL C524DEL", with_deletion)]
    if with_deletion < 100:
        rows.append(("mtNG_005", "REF", 100 - with_deletion))
    report = run(tmp_path, rows)
    assert {k: v for k, v in calls(report).items() if k != "LOW"} == expected


@pytest.mark.parametrize("with_alt, expected", [(29, "C756M"), (97, "C756A")])
def test_substitution_minor_iupac_major_base(tmp_path, with_alt, expected):
    report = run(tmp_path, [("mtNG_006", "C756A", with_alt), ("mtNG_006", "REF", 100 - with_alt)])
    assert calls(report)[expected] == with_alt


@pytest.mark.parametrize("rows, expected, reads", [
    # A, T and rCRS C: one row with the code of all three
    ([("C756A", 30), ("C756T", 10), ("REF", 60)], {"C756H": "A 30, T 10"}, "A 30, T 10"),
    # A and G, no C left: the code of A and G only
    ([("C756A", 70), ("C756G", 30)], {"C756R": "A 70, G 30"}, "A 70, G 30"),
    # A on 94%, T and G under min_vf: major
    ([("C756A", 94), ("C756T", 3), ("C756G", 3)], {"C756A": 94.0}, 94),
])
def test_one_row_per_position(tmp_path, rows, expected, reads):
    report = run(tmp_path, [("mtNG_006", s, n) for s, n in rows])
    assert {k: v for k, v in calls(report).items() if k != "LOW"} == expected
    assert report.set_index("FDSTOOLS").loc[next(iter(expected)), "rd_FDS"] == reads


@pytest.mark.parametrize("rows, label, least", [
    ([("C756A", 29), ("REF", 71)], "C756M", 29.0),                   # A the least common
    ([("C756A", 94), ("REF", 6)], "C756M", 6.0),                     # rCRS C the least common
    ([("C756A", 30), ("C756T", 10), ("REF", 60)], "C756H", 10.0),    # three bases: T
    ([("C756A", 70), ("C756G", 30)], "C756R", 30.0),                 # no rCRS
])
def test_a_point_heteroplasmy_carries_its_least_common_share(tmp_path, rows, label, least):
    report = run(tmp_path, [("mtNG_006", s, n) for s, n in rows])
    assert row_of(report, label)["minor_vf"] == least


@pytest.mark.parametrize("rows, label, rcrs", [
    ([("C756A", 29), ("REF", 71)], "C756M", 71.0),
    ([("C756A", 30), ("C756T", 10), ("REF", 60)], "C756H", 60.0),
    ([("C756A", 70), ("C756G", 30)], "C756R", None),                  # no rCRS
])
def test_a_point_heteroplasmy_carries_the_share_of_rcrs(tmp_path, rows, label, rcrs):
    value = row_of(run(tmp_path, [("mtNG_006", s, n) for s, n in rows]), label)["ref_vf"]
    assert pd.isna(value) if rcrs is None else value == rcrs


def test_a_single_base_has_no_least_common_share(tmp_path):
    report = run(tmp_path, [("mtNG_006", "C756A", 97), ("mtNG_006", "REF", 3)])
    assert pd.isna(row_of(report, "C756A")["minor_vf"])


@pytest.mark.parametrize("rows, expected", [
    # A 40%, rCRS C 30%, deleted 30%: the bases present and the minor deletion
    ([("C756A", 40), ("C756DEL", 30), ("REF", 30)], {"C756M": 40.0, "C756c": 30.0}),
    # A 70%, deleted 30%: no C left, so A is major
    ([("C756A", 70), ("C756DEL", 30)], {"C756A": 70.0, "C756c": 30.0}),
])
def test_substitution_and_deletion_at_one_position_are_two_rows(tmp_path, rows, expected):
    report = run(tmp_path, [("mtNG_006", s, n) for s, n in rows])
    assert {k: v for k, v in calls(report).items() if k != "LOW"} == expected


# --- The frame regions (57-60, 300-315, 16180-16193) come from tssv.csv -------------

def amplicon(reference, start, end, edits):
    """rCRS start..end with edits {position: replacement}; '' deletes, 2+ bases insert."""
    return "".join(edits.get(p, reference[p - 1]) for p in range(start, end + 1))


def mtng_097(reference, edits):
    return amplicon(reference, 16094, 16276, edits)


@pytest.mark.parametrize("frame, expected", [
    ("separate", {"A16183-": 100.0, "T16189C": 100.0, "-16193.1C": 100.0, "T16217C": 100.0}),
    ("shared", {"A16183C": 100.0, "T16189C": 100.0, "T16217C": 100.0}),
])
def test_frame_rows_replace_fdstools_labels_in_the_region(tmp_path, reference, reference_fasta, frame, expected):
    # A3 C11 (spec example 4): the boundary shifted by one; T16217C lies outside the
    # region and keeps FDSTOOLS' label
    edits = {16183: "C", 16189: "C", 16217: "C"}
    report = run(tmp_path, [("mtNG_097", "A16183C T16189C T16217C", 500)],
                 tssv=[("mtNG_097", mtng_097(reference, edits), 500)], reference_fasta=reference_fasta, frame=frame)
    assert {k: v for k, v in calls(report).items() if k != "LOW"} == expected
    notes = report.set_index("FDSTOOLS")["variant_note"]
    assert pd.isna(notes["T16189C"]) and pd.isna(notes["T16217C"])


def test_frame_rows_carry_the_dominant_molecule(tmp_path, reference, reference_fasta):
    # 60% one C more, 40% as rCRS-like T16189C; the flank row T16217C gets no cell
    sast = [("mtNG_097", "T16189C 16193.1C T16217C", 60), ("mtNG_097", "T16189C T16217C", 40)]
    tssv = [("mtNG_097", mtng_097(reference, {16189: "C", 16193: "CC", 16217: "C"}), 60),
            ("mtNG_097", mtng_097(reference, {16189: "C", 16217: "C"}), 40)]
    report = run(tmp_path, sast, tssv=tssv, reference_fasta=reference_fasta).set_index("FDSTOOLS")
    assert report.loc["T16189C", "dominant_molecule"] == "T16189C (60.0%)"
    assert report.loc["-16193.1c", "dominant_molecule"] == "-16193.1C (60.0%)"
    assert pd.isna(report.loc["T16217C", "dominant_molecule"])


@pytest.mark.parametrize("frame", ["separate", "shared"])
def test_a_point_heteroplasmy_in_or_next_to_a_region_carries_its_least_common_share(tmp_path, reference, reference_fasta,
                                                                                    frame):
    # 16189 lies in 16180-16193, 16176 within frames.FLANK of it: C and T 90%, rCRS 10% at each
    sast = [("mtNG_097", "C16176T T16189C", 90), ("mtNG_097", "REF", 10)]
    tssv = [("mtNG_097", mtng_097(reference, {16176: "T", 16189: "C"}), 90), ("mtNG_097", mtng_097(reference, {}), 10)]
    report = run(tmp_path, sast, tssv=tssv, reference_fasta=reference_fasta, frame=frame)
    for label in ("C16176Y", "T16189Y"):
        assert row_of(report, label)["minor_vf"] == 10.0 and row_of(report, label)["ref_vf"] == 10.0


def test_a_length_heteroplasmy_in_a_region_has_no_least_common_share(tmp_path, reference, reference_fasta):
    sast = [("mtNG_097", "16193.1C", 70), ("mtNG_097", "REF", 30)]
    tssv = [("mtNG_097", mtng_097(reference, {16193: "CC"}), 70), ("mtNG_097", mtng_097(reference, {}), 30)]
    report = run(tmp_path, sast, tssv=tssv, reference_fasta=reference_fasta)
    assert pd.isna(row_of(report, "-16193.1c")["minor_vf"])


def test_frame_rows_use_the_amplicon_reads_without_other_sequences(tmp_path, reference, reference_fasta):
    sast = [("mtNG_097", "T16189C", 70), ("mtNG_097", "T16189C 16193.1C", 30), ("mtNG_097", "Other sequences", 12)]
    tssv = [("mtNG_097", mtng_097(reference, {16189: "C"}), 70),
            ("mtNG_097", mtng_097(reference, {16189: "C", 16193: "CC"}), 30),
            ("mtNG_097", "Other sequences", 12)]
    report = run(tmp_path, sast, tssv=tssv, reference_fasta=reference_fasta)
    assert calls(report)["-16193.1c"] == 30.0
    assert report.set_index("FDSTOOLS").loc["-16193.1c", "rd_FDS"] == 30


def test_a_sample_with_changes_only_in_a_region_keeps_them(tmp_path, reference, reference_fasta):
    report = run(tmp_path, [("mtNG_003", "315.1C", 400)],
                 tssv=[("mtNG_003", amplicon(reference, 259, 367, {315: "CC"}), 400)], reference_fasta=reference_fasta)
    assert calls(report)["-315.1C"] == 100.0


def test_57_60_laid_from_the_left(tmp_path, reference, reference_fasta):
    # T57C plus one T more; the fewest-changes spelling would be -56.1C
    report = run(tmp_path, [("mtNG_001", "56.1C", 300)],
                 tssv=[("mtNG_001", amplicon(reference, 19, 155, {57: "CT"}), 300)], reference_fasta=reference_fasta)
    assert {k: v for k, v in calls(report).items() if k != "LOW"} == {"T57C": 100.0, "-60.1T": 100.0}


def test_a_change_next_to_a_region_is_counted_once(tmp_path, reference, reference_fasta):
    # FDSTOOLS names the molecule A297G G316C 316.1A; the frame puts the extra C in the
    # C-stretch, so the labels next to it must come from the same alignment: G316A
    report = run(tmp_path, [("mtNG_003", "A297G G316C 316.1A", 200)],
                 tssv=[("mtNG_003", amplicon(reference, 259, 367, {297: "G", 315: "CC", 316: "A"}), 200)],
                 reference_fasta=reference_fasta, frame="shared")
    assert {k: v for k, v in calls(report).items() if k != "LOW"} == {"A297G": 100.0, "-315.1C": 100.0, "G316A": 100.0}
    notes = report.set_index("FDSTOOLS")["variant_note"]
    assert pd.isna(notes["-315.1C"]) and pd.isna(notes["G316A"])

def test_major_calls_written_by_the_general_rule(tmp_path, reference_fasta):
    # L3f3 as FDSTOOLS names it; the general rule writes the same molecule T15940C T15944-
    report = run(tmp_path, [("mtNG_096", "T15940DEL T15941C", 400)], reference_fasta=reference_fasta)
    assert {k: v for k, v in calls(report).items() if k != "LOW"} == {"T15940C": 100.0, "T15944-": 100.0}
    assert report.set_index("FDSTOOLS").loc["T15944-", "variant_note"] == "written from T15940- T15941C"


def test_a_label_the_rewrite_keeps_keeps_its_frequency(tmp_path, reference_fasta):
    # G15933A is on every molecule and stays; T15940DEL T15941C (96%) become T15940C T15944-
    report = run(tmp_path, [("mtNG_096", "G15933A T15940DEL T15941C", 96), ("mtNG_096", "G15933A", 4)],
                 reference_fasta=reference_fasta)
    assert {k: v for k, v in calls(report).items() if k != "LOW"} == {"G15933A": 100.0, "T15940C": 96.0, "T15944-": 96.0}
