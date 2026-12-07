"""write_report.py: FDSTOOLS' table -> the report."""
import subprocess
import sys

import pandas as pd
import pytest
from openpyxl import load_workbook

import write_report as wr

AMPLICONS = {"mtNG_001": (19, 155), "mtNG_002": (133, 267), "mtNG_003": (259, 367),
             "mtNG_005": (470, 610), "mtNG_097": (16094, 16276)}


def fds(label, vf, depth, marker):
    """A row of the FDSTOOLS table (vf in percent)."""
    start, end = AMPLICONS[marker]
    return {"FDSTOOLS": label, "vf_FDS": vf, "rd_FDS": round(vf * depth / 100),
            "rd_total_FDS": depth, "marker": marker,
            "marker_range": f"{start}-{end}", "num_markers": 1}


def fds_bases(label, vf, reads, depth, marker):
    """An FDSTOOLS row whose vf and reads are given per base ("C 40, A 10")."""
    return {**fds(label, 0.0, depth, marker), "vf_FDS": vf, "rd_FDS": reads}


def fds_low(marker, reads):
    start, end = AMPLICONS[marker]
    return {"FDSTOOLS": "LOW", "rd_FDS": reads, "marker": marker, "marker_range": f"{start}-{end}"}


def write_inputs(tmp_path, fds_rows):
    library = tmp_path / "library.txt"
    library.write_text("[genome_position]\n" + "".join(
        f"{m} = chrM, {s}, {e}\n" for m, (s, e) in AMPLICONS.items()) + "[flanks]\n")
    fds_file = tmp_path / "fds.txt"
    pd.DataFrame(fds_rows).to_csv(fds_file, sep="\t", index=False)
    return fds_file, library


def run(tmp_path, fds_rows, min_vf=5.0):
    fds_file, library = write_inputs(tmp_path, fds_rows)
    return wr.fdstools_report(str(fds_file), min_vf=min_vf, marker_map=str(library))


def calls(report):
    return report[report["FMP"] != "LOW"].set_index("FMP")


def run_script(tmp_path, fds_rows, *options):
    fds_file, library = write_inputs(tmp_path, fds_rows)
    xlsx = tmp_path / "report.xlsx"
    subprocess.run([sys.executable, wr.__file__, str(fds_file), str(xlsx), "--marker_map", str(library),
                    *options], check=True)
    ws = load_workbook(xlsx).active
    return [c.value for c in ws[1]], list(ws.iter_rows(min_row=2))


@pytest.mark.parametrize("a, b", [("T16189C", "T16189Y"), ("T16189Y", "T16189H"), ("C756M", "C756Y"),
                                  ("A523-", "A523a")])
def test_order_key_same_locus_any_spelling(a, b):
    assert wr.order_key(a) == wr.order_key(b)


def test_rows_by_position_deletion_before_substitution(tmp_path):
    report = calls(run(tmp_path, [fds("A16183C", 100.0, 500, "mtNG_097"), fds("A263G", 100.0, 900, "mtNG_003"),
                                  fds("-309.1C", 92.0, 900, "mtNG_003"), fds("A16183-", 40.0, 500, "mtNG_097")]))
    assert list(report.index) == ["A263G", "-309.1C", "A16183-", "A16183C"]


def test_report_holds_fdstools_columns_only(tmp_path):
    # the columns of the FDSTOOLS step's table, in its order
    columns = ["FDSTOOLS", "vf_FDS", "rd_FDS", "rd_total_FDS", "variant_note", "dominant_molecule",
               "marker", "marker_range", "num_markers", "is_noise_or_low_frq"]
    row = {**fds("T152C", 100.0, 498, "mtNG_001"), "variant_note": None, "dominant_molecule": None,
           "is_noise_or_low_frq": False}
    report = run(tmp_path, [{c: row[c] for c in columns}])
    assert list(report.columns) == ["FMP", "vf_FDS", "rd_FDS", "rd_total_FDS", "variant_note", "dominant_molecule",
                                    "marker", "marker_range", "num_markers", "is_noise_or_low_frq"]


def test_rows_per_base_become_one_row(tmp_path):
    # T 50%, C 40%, A 10% written as one row per base other than rCRS
    report = calls(run(tmp_path, [fds("T16189Y", 40.0, 500, "mtNG_097"), fds("T16189W", 10.0, 500, "mtNG_097")]))
    assert list(report.index) == ["T16189H"]
    assert (report.loc["T16189H", "vf_FDS"], report.loc["T16189H", "rd_FDS"]) == ("C 40, A 10", "C 200, A 50")


def test_rows_per_base_without_rcrs(tmp_path):
    # C 70% and A 30%, no T: the old rows' codes both claim a T
    report = calls(run(tmp_path, [fds("T16189Y", 70.0, 500, "mtNG_097"), fds("T16189W", 30.0, 500, "mtNG_097")]))
    assert list(report.index) == ["T16189M"]
    assert report.loc["T16189M", "vf_FDS"] == "C 70, A 30"


@pytest.mark.parametrize("deleted, reported", [(None, "T16189H"), (10.0, "T16189M")])
def test_rcrs_share_leaves_out_deleted_molecules(tmp_path, deleted, reported):
    # C 50%, A 40%: the remaining 10% is rCRS T, or molecules without a base at 16189
    rows = [fds("T16189Y", 50.0, 500, "mtNG_097"), fds("T16189W", 40.0, 500, "mtNG_097")]
    if deleted:
        rows.append(fds("T16189t", deleted, 500, "mtNG_097"))
    assert reported in calls(run(tmp_path, rows)).index


def test_rows_given_per_base_are_left_as_they_are(tmp_path):
    report = calls(run(tmp_path, [fds_bases("A16265V", "C 6, G 4", "C 30, G 20", 500, "mtNG_097"),
                                  fds("A16265G", 3.0, 500, "mtNG_097"), fds("-309.1C", 92.0, 900, "mtNG_003")]))
    assert {"A16265V", "A16265G", "-309.1C"} <= set(report.index)
    assert report.loc["A16265V", "vf_FDS"] == "C 6, G 4"


def test_dominant_molecule_passes_through(tmp_path):
    report = calls(run(tmp_path, [{**fds("T16189C", 100.0, 900, "mtNG_097"), "dominant_molecule": "T16189C (62.0%)"}]))
    assert report.loc["T16189C", "dominant_molecule"] == "T16189C (62.0%)"


def test_low_rows_per_amplicon_at_the_end(tmp_path):
    report = run(tmp_path, [fds_low("mtNG_097", 4), fds("T152C", 100.0, 498, "mtNG_001"), fds_low("mtNG_002", 6)])
    low = report[report["FMP"] == "LOW"]
    assert list(report["FMP"]) == ["T152C", "LOW", "LOW"]
    assert list(low["marker"]) == ["mtNG_002", "mtNG_097"]      # in the library's order
    assert list(low["rd_FDS"]) == [6, 4]
    assert list(low["marker_range"]) == ["133-267", "16094-16276"]


def test_empty_table_gives_an_empty_report(tmp_path):
    fds_file, library = write_inputs(tmp_path, [])
    fds_file.write_text("FDSTOOLS\tvf_FDS\trd_FDS\trd_total_FDS\tmarker\tmarker_range\tnum_markers\n")
    assert wr.fdstools_report(str(fds_file), marker_map=str(library)).empty


def test_script_writes_excel_coloured_by_kind(tmp_path):
    header, rows = run_script(tmp_path, [fds("A263G", 100.0, 900, "mtNG_003"), fds("-309.1c", 30.0, 900, "mtNG_003"),
                                         fds_bases("T16189H", "C 40, A 10", "C 200, A 50", 500, "mtNG_097"),
                                         fds_low("mtNG_002", 6)])
    fill = lambda cell: cell.fill.start_color.rgb[-6:]
    by_call = {r[0].value: r for r in rows}
    assert "MUTECT2" not in header and "called_by_FDSTOOLS" not in header and "FDSTOOLS" not in header
    assert rows[-1][0].value == "LOW" and fill(rows[-1][0]) == "FEFE01"      # LOW: yellow, last
    assert fill(by_call["T16189H"][0]) == "FAC000"                             # an IUPAC code
    assert fill(by_call["-309.1c"][0]) == "3CB0F1"                             # lowercase: a length variant
    assert fill(by_call["A263G"][header.index("vf_FDS")]) == "C6EFCE"          # FDSTOOLS' columns: green
    assert by_call["T16189H"][header.index("vf_FDS")].value == "C 40, A 10"


@pytest.mark.parametrize("variant_note, written", [("true", True), ("false", False)])
def test_script_leaves_out_the_variant_note(tmp_path, variant_note, written):
    header, _rows = run_script(tmp_path, [{**fds("T16189C", 100.0, 900, "mtNG_097"), "variant_note": "a note"}],
                               "--variant_note", variant_note)
    assert ("variant_note" in header) == written


PATHOGENIC = wr.__file__.rsplit("/resources/", 1)[0] + "/resources/pathogenic/mitomap_confirmed_2026-11-18.tsv"


def flagged(tmp_path, reference_fasta, fds_rows):
    """{call: pathogenic} of a report written with the shipped list."""
    fds_file, library = write_inputs(tmp_path, fds_rows)
    report = wr.fdstools_report(str(fds_file), min_vf=5.0, marker_map=str(library),
                                pathogenic_list=PATHOGENIC, reference_path=str(reference_fasta))
    return calls(report)["pathogenic"].fillna("").to_dict()


def test_pathogenic_list_loads_in_the_reports_spelling(reference_fasta):
    entries = dict(wr.load_pathogenic(PATHOGENIC, wr.read_reference(reference_fasta)))
    assert len(entries) == 130 and all(entries.values())
    assert entries["m.8993TG>CA"] == {(8993, "C"), (8994, "A")}       # two bases: both needed
    assert entries["m.3571del"] == {"C3571-"}                          # a gap at the 3' end of its run
    assert entries["m.8618_8619insT"] == {"-8618.1T"}


def test_pathogenic_substitutions_also_as_one_base_of_a_heteroplasmy(tmp_path, reference_fasta):
    rows = [fds("A263G", 100.0, 900, "mtNG_002"), fds("G11778A", 100.0, 900, "mtNG_005"),
            fds_bases("A3243R", "G 20", "G 180", 900, "mtNG_005"),
            fds_bases("C3245M", "A 20", "A 180", 900, "mtNG_005")]
    assert flagged(tmp_path, reference_fasta, rows) == {"A263G": "", "G11778A": "yes", "A3243R": "yes", "C3245M": ""}


def test_pathogenic_gaps_match_wherever_the_run_places_them(tmp_path, reference_fasta):
    rows = [fds("C3567c", 30.0, 900, "mtNG_005"),     # 3567-3571 is CCCCC: the same molecule as m.3571del
            fds("C3573-", 100.0, 900, "mtNG_005"),    # the next C-run: another deletion
            fds("-8617.1t", 30.0, 900, "mtNG_005"),   # A T after 8617 = TT at 8618: m.8618_8619insT
            fds("A12421-", 100.0, 900, "mtNG_005")]   # 12421-12425 is AAAAA: m.12425del
    assert flagged(tmp_path, reference_fasta, rows) == {"C3567c": "yes", "C3573-": "", "-8617.1t": "yes",
                                                        "A12421-": "yes"}


def test_pathogenic_variant_of_several_changes_needs_all(tmp_path, reference_fasta):
    some = [fds("A3902G", 100.0, 900, "mtNG_005"), fds("C3904A", 100.0, 900, "mtNG_005")]
    rest = [fds("T3905A", 100.0, 900, "mtNG_005"), fds("T3906G", 100.0, 900, "mtNG_005"),
            fds("C3908T", 100.0, 900, "mtNG_005")]                 # m.3902_3908inv
    assert set(flagged(tmp_path, reference_fasta, some).values()) == {""}
    assert set(flagged(tmp_path, reference_fasta, some + rest).values()) == {"yes"}


def test_script_marks_pathogenic_rows_red_and_centres_the_column(tmp_path, reference_fasta):
    header, rows = run_script(tmp_path, [fds("A263G", 100.0, 900, "mtNG_002"), fds("G11778A", 100.0, 900, "mtNG_005"),
                                         fds_low("mtNG_001", 6)],
                              "--pathogenic_list", PATHOGENIC, "--reference", str(reference_fasta))
    by_call = {r[0].value: r for r in rows}
    cell = by_call["G11778A"][header.index("pathogenic")]
    assert cell.value == "yes" and cell.fill.start_color.rgb[-6:] == "FFC7CE"
    for call in ("A263G", "LOW"):                                   # the others: green, like the other columns
        other = by_call[call][header.index("pathogenic")]
        assert other.value is None and other.fill.start_color.rgb[-6:] == "C6EFCE"
    assert {r[header.index("pathogenic")].alignment.horizontal for r in rows} == {"center"}


def test_script_without_a_list_has_no_pathogenic_column(tmp_path):
    header, _rows = run_script(tmp_path, [fds("G11778A", 100.0, 900, "mtNG_005")])
    assert "pathogenic" not in header


@pytest.mark.parametrize("pathogenic, written", [("flag", True), ("remove", False), ("false", False)])
def test_script_leaves_out_the_pathogenic_column(tmp_path, reference_fasta, pathogenic, written):
    header, _rows = run_script(tmp_path, [fds("G11778A", 100.0, 900, "mtNG_005")], "--pathogenic", pathogenic,
                               "--pathogenic_list", PATHOGENIC, "--reference", str(reference_fasta))
    assert ("pathogenic" in header) == written


NOTE = ("Variants of mitomap_confirmed_2026-11-18.tsv are not reported (--pathogenic remove); "
        "mitomap_confirmed_2026-11-18.bed, next to the list, shows where they lie.")


def test_remove_leaves_out_the_pathogenic_rows_and_says_so(tmp_path, reference_fasta):
    rows = [fds("A263G", 100.0, 900, "mtNG_002"), fds("G11778A", 100.0, 900, "mtNG_005"),
            fds_bases("A3243R", "G 20", "G 180", 900, "mtNG_005"), fds_low("mtNG_001", 6)]
    _header, out = run_script(tmp_path, rows, "--pathogenic", "remove", "--pathogenic_list", PATHOGENIC,
                              "--reference", str(reference_fasta))
    first = [r[0].value for r in out]
    assert first == ["A263G", "LOW", None, NOTE]                    # the table, an empty row, the note


def test_remove_writes_the_note_whatever_the_sample_holds(tmp_path, reference_fasta):
    _header, out = run_script(tmp_path, [fds("A263G", 100.0, 900, "mtNG_002")], "--pathogenic", "remove",
                              "--pathogenic_list", PATHOGENIC, "--reference", str(reference_fasta))
    assert [r[0].value for r in out] == ["A263G", None, NOTE]


def test_remove_writes_the_note_also_without_variants(tmp_path, reference_fasta):
    _fds_file, library = write_inputs(tmp_path, [fds("A263G", 100.0, 900, "mtNG_002")])
    empty = tmp_path / "empty.txt"
    empty.write_text("FDSTOOLS\tvf_FDS\trd_FDS\trd_total_FDS\tmarker\tmarker_range\tnum_markers\n")
    xlsx = tmp_path / "report.xlsx"
    subprocess.run([sys.executable, wr.__file__, str(empty), str(xlsx), "--marker_map", str(library),
                    "--pathogenic", "remove", "--pathogenic_list", PATHOGENIC, "--reference", str(reference_fasta)],
                   check=True)
    values = [r[0].value for r in load_workbook(xlsx).active.iter_rows()]
    assert values == ["No variants detected (negative control / H2O)", None, NOTE]


def test_pathogenic_takes_flag_remove_or_false(tmp_path, reference_fasta):
    fds_file, library = write_inputs(tmp_path, [fds("A263G", 100.0, 900, "mtNG_002")])
    done = subprocess.run([sys.executable, wr.__file__, str(fds_file), str(tmp_path / "r.xlsx"), "--marker_map",
                           str(library), "--pathogenic", "true", "--pathogenic_list", PATHOGENIC,
                           "--reference", str(reference_fasta)], capture_output=True, text=True)
    assert done.returncode != 0 and "invalid choice" in done.stderr


class FixedRule:
    """A depth rule whose threshold is 4.87% at 100 reads per amplicon and 2.5% above."""
    def threshold(self, n):
        return 4.87 if n <= 100 else 2.5


def php(label, least, depth, amplicons=1):
    return {**fds(label, least, depth, "mtNG_005"), "minor_vf": least, "num_markers": amplicons}


def test_depth_flag_for_point_heteroplasmies_not_above_the_threshold(tmp_path):
    rows = [php("A3243R", 4.87, 100), php("C3245Y", 4.88, 100),   # on the threshold: flagged; above: not
            php("G3460R", 3.0, 400, amplicons=2),                  # 200 reads per amplicon: 2.5%
            php("A3480R", 2.4, 400, amplicons=2),
            fds("A3505G", 100.0, 100, "mtNG_005")]                  # not a heteroplasmy
    fds_file, library = write_inputs(tmp_path, rows)
    report = wr.fdstools_report(str(fds_file), min_vf=2.0, marker_map=str(library), rule=FixedRule())
    assert "minor_vf" not in report.columns
    assert list(report.columns[:3]) == ["FMP", "vf_FDS", "depth_flag"]
    assert calls(report)["depth_flag"].fillna(0).to_dict() == {
        "A3243R": 4.87, "C3245Y": 0, "G3460R": 0, "A3480R": 2.5, "A3505G": 0}


def test_no_rule_means_no_depth_flag_and_no_minor_vf(tmp_path):
    report = run(tmp_path, [php("A3243R", 4.87, 100)])
    assert "depth_flag" not in report.columns and "minor_vf" not in report.columns


@pytest.mark.parametrize("depth_flag, written", [("true", True), ("false", False)])
def test_script_writes_the_depth_flag_yellow(tmp_path, reference_fasta, depth_flag, written):
    model = wr.__file__.rsplit("/resources/", 1)[0] + "/resources/noise_model/2800M_8controls.tsv"
    header, rows = run_script(tmp_path, [php("A3243R", 3.0, 50), php("C3245Y", 40.0, 2000), fds_low("mtNG_001", 6)],
                              "--min_vf", "2", "--depth_flag", depth_flag, "--noise_model", model,
                              "--reference", str(reference_fasta))
    assert "minor_vf" not in header and ("depth_flag" in header) == written
    if written:
        by_call = {r[0].value: r for r in rows}
        flagged = by_call["A3243R"][header.index("depth_flag")]
        assert isinstance(flagged.value, (int, float)) and flagged.value > 3 and flagged.fill.start_color.rgb[-6:] == "FFEB9C"
        for call in ("C3245Y", "LOW"):
            cell = by_call[call][header.index("depth_flag")]
            assert cell.value is None and cell.fill.start_color.rgb[-6:] == "C6EFCE"


def php_bases(label, vf, reads, least, ref_vf, depth=200, amplicons=2):
    """A point heteroplasmy as the FDSTOOLS step writes it, with the share of rCRS (None: rCRS not present)."""
    return {**fds_bases(label, vf, reads, depth, "mtNG_005"), "minor_vf": least, "ref_vf": ref_vf, "num_markers": amplicons}


def test_remove_leaves_out_the_bases_not_above_the_depth_rule(tmp_path):
    # 100 reads per amplicon: the threshold is 4.87%
    rows = [php_bases("A3243R", 4.0, 8, 4.0, 96.0),                               # G goes, only rCRS A is left: no row
            php_bases("T195Y", 96.0, 192, 4.0, 4.0),                              # rCRS T goes: C alone
            php_bases("C3245Y", 5.0, 10, 5.0, 95.0),                              # above the threshold: kept as it is
            php_bases("C756H", "A 90, T 4.5", "A 180, T 9", 4.5, 5.5),           # T goes, A and rCRS C stay
            php_bases("C757H", "A 91, T 4.5", "A 182, T 9", 4.5, 4.5),           # T and rCRS C go: A alone
            php_bases("A3480K", "G 96, T 4", "G 192, T 8", 4.0, None),           # no rCRS: T goes, G alone
            fds("A263G", 100.0, 900, "mtNG_003")]
    fds_file, library = write_inputs(tmp_path, rows)
    report = wr.fdstools_report(str(fds_file), min_vf=2.0, marker_map=str(library), rule=FixedRule(),
                                remove_below_rule=True)
    assert "depth_flag" in report.columns and not {"minor_vf", "ref_vf"} & set(report.columns)
    out = calls(report)
    assert out["vf_FDS"].to_dict() == {"T195C": 96.0, "C3245Y": 5.0, "C756M": 90.0, "C757A": 91.0, "A3480G": 96.0,
                                       "A263G": 100.0}
    assert out.loc[["T195C", "C756M", "C757A", "A3480G"], "rd_FDS"].tolist() == [192, 180, 182, 192]
    # the rows changed keep the threshold, the others have none
    assert out["depth_flag"].fillna(0).to_dict() == {"T195C": 4.87, "C3245Y": 0, "C756M": 4.87, "C757A": 4.87,
                                                     "A3480G": 4.87, "A263G": 0}


def test_script_remove_keeps_the_depth_flag_of_the_rows_changed(tmp_path, reference_fasta):
    model = wr.__file__.rsplit("/resources/", 1)[0] + "/resources/noise_model/2800M_8controls.tsv"
    header, rows = run_script(tmp_path, [{**php("A3243R", 3.0, 50), "ref_vf": 97.0},     # G goes, only rCRS is left
                                         {**php("T3197Y", 3.0, 50), "vf_FDS": 97.0, "rd_FDS": 48, "ref_vf": 3.0},  # T goes
                                         {**php("C3245Y", 40.0, 2000), "ref_vf": 60.0}, fds_low("mtNG_001", 6)],
                              "--min_vf", "2", "--depth_flag", "remove", "--noise_model", model,
                              "--reference", str(reference_fasta))
    assert "depth_flag" in header and not {"minor_vf", "ref_vf"} & set(header)
    assert [r[0].value for r in rows] == ["T3197C", "C3245Y", "LOW"]                  # and no note under the table
    flag = [r[header.index("depth_flag")] for r in rows]
    assert flag[0].value > 3 and flag[0].fill.start_color.rgb[-6:] == "FFEB9C" and flag[1].value is None


def test_remove_needs_the_noise_model(tmp_path, reference_fasta):
    fds_file, library = write_inputs(tmp_path, [fds("A263G", 100.0, 900, "mtNG_003")])
    done = subprocess.run([sys.executable, wr.__file__, str(fds_file), str(tmp_path / "r.xlsx"), "--marker_map",
                           str(library), "--depth_flag", "remove", "--reference", str(reference_fasta)],
                          capture_output=True, text=True)
    assert done.returncode != 0 and "--depth_flag remove needs --noise_model" in done.stderr
