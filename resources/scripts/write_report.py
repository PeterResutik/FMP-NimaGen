"""The report: FDSTOOLS' calls (the table written by process_fdstools_output_improved_better.py)
with one row per variant and one LOW row per amplicon below --depth, written as a coloured Excel file."""
import argparse
import pandas as pd
import re
import sys
import traceback
from pathlib import Path
from openpyxl import load_workbook
from openpyxl.styles import Alignment, PatternFill, Border, Side

import depth_rule
import frames
import iupac
import notation


white_border = Border(
    left=Side(border_style="thin", color="FFFFFF"),
    right=Side(border_style="thin", color="FFFFFF"),
    top=Side(border_style="thin", color="FFFFFF"),
    bottom=Side(border_style="thin", color="FFFFFF")
)


_SUBSTITUTION = re.compile(r'^([ACGT])(\d+)([ACGTRYMKSWVHDBN])$')
_DELETION = re.compile(r'^([ACGT])(\d+)(-|[acgt])$')


def substitution_parts(variant_str):
    """(ref, position, code) of a point substitution label: the base when it is the
    only one present (T16189C), else the IUPAC code of all bases present (T16189Y,
    T16189H). None for anything else."""
    if not isinstance(variant_str, str):
        return None
    match = _SUBSTITUTION.match(variant_str.strip())
    if not match or match.group(3) == match.group(1):
        return None
    return match.groups()


def order_key(variant_str):
    """Key that orders the rows before they are sorted by position: a deletion at a
    position (A523- or A523a, keyed "A523-") comes before the substitution there
    (T16189C, T16189Y, ... keyed "T16189~", as "~" sorts after "-"); other labels
    are keyed upper-cased."""
    parts = substitution_parts(variant_str)
    if parts:
        ref, pos, _code = parts
        return f"{ref}{pos}~"
    deletion = _DELETION.match(str(variant_str).strip())
    if deletion and deletion.group(3) in ("-", deletion.group(1).lower()):
        return f"{deletion.group(1)}{deletion.group(2)}-"
    return str(variant_str).upper()


def as_number(value):
    """A value from the table as a number where it is one; values per base
    ("C 40, A 10") stay text."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return value


def one_row_per_position(df, min_vf, deleted):
    """FDSTOOLS' substitution rows at one position as one row: T16189Y (C 40%) and
    T16189W (A 10%) become T16189H with vf "C 40, A 10" and reads "C 200, A 50".
    rCRS counts as present when what is left of the reads (100% minus the other
    bases and the molecules with a deletion there, `deleted`) reaches min_vf, so
    C 70% and A 30% become T16189M. The FDSTOOLS step already writes one row per
    position, so this only joins rows it left apart."""
    parts = df["FDSTOOLS"].apply(substitution_parts)
    groups = {}
    for i, p in parts.items():
        if p:
            groups.setdefault(p[:2], []).append(i)
    rows, combined = [], []
    for (ref, pos), idx in groups.items():
        if len(idx) < 2:
            continue
        vfs, reads = {}, {}
        for i in idx:
            bases = iupac.alts(parts[i][2], ref)
            values = iupac.parse_values(df.at[i, "vf_FDS"], bases)
            n = as_number(df.at[i, "rd_FDS"])
            if values is None or not isinstance(n, float):  # already given per base: left as it is
                break
            vfs.update(values)
            reads[next(iter(bases))] = n
        else:
            ref_share = 100 - sum(vfs.values()) - deleted.get((ref, pos), 0)
            present = set(vfs) | ({ref} if ref_share >= min_vf else set())
            row = {c: " | ".join(dict.fromkeys(str(v) for v in df.loc[idx, c].dropna())) or None
                   for c in df.columns}
            order = sorted(vfs, key=lambda b: (-vfs[b], b))
            row["FDSTOOLS"] = f"{ref}{pos}{iupac.code(present)}"
            row["vf_FDS"] = iupac.format_values(vfs, 2)
            row["rd_FDS"] = ", ".join(f"{b} {reads[b]:g}" for b in order)
            rows.append(row)
            combined += idx
    if not rows:
        return df
    return pd.concat([df.drop(index=combined), pd.DataFrame(rows)], ignore_index=True)


def deletion_shares(labels, vfs):
    """{(ref, position): percent} of FDSTOOLS' deletion rows (A523-, A523a)."""
    out = {}
    for label, vf in zip(labels, vfs):
        m = _DELETION.match(str(label))
        if m and m.group(3) in ("-", m.group(1).lower()):
            value = as_number(vf)
            if isinstance(value, float):
                out[(m.group(1), m.group(2))] = value
    return out


def load_amplicon_ranges(library_path):
    """{amplicon: (start, end)} from the FDSTOOLS library's [genome_position] block."""
    ranges, in_block = {}, False
    for line in open(library_path):
        line = line.strip()
        if line.startswith("[genome_position]"):
            in_block = True
            continue
        if in_block and line.startswith("["):
            break
        if in_block and "=" in line:
            name, values = line.split("=", 1)
            parts = [v.strip() for v in values.split(",")]
            if len(parts) >= 3:
                ranges[name.strip()] = (int(parts[1]), int(parts[2]))
    return ranges


def build_low_rows(fds_low, ranges):
    """One LOW row per amplicon below the depth threshold, in the library's order,
    with FDSTOOLS' reads of the amplicon."""
    depths = dict(zip(fds_low["marker"], fds_low["rd_FDS"]))
    return pd.DataFrame([{"FMP": "LOW", "rd_FDS": depths[amplicon], "marker": amplicon,
                          "marker_range": f"{start}-{end}"}
                         for amplicon, (start, end) in ranges.items() if amplicon in depths])


_GAP = re.compile(r'^(?:([ACGT])(\d+)(-|[acgt])|-(\d+)\.(\d+)([ACGTacgt]))$')
_MAJOR_SUB = re.compile(r'^[ACGT](\d+)([ACGT])$')


def read_reference(path):
    """rCRS as one string (index = position - 1)."""
    return "".join(line.strip() for line in open(path) if not line.startswith(">"))


def as_changes(labels):
    """Major labels as changes: (position, base) for a substitution, the label itself for a gap."""
    out = set()
    for label in labels:
        m = _MAJOR_SUB.match(label)
        out.add((int(m.group(1)), m.group(2)) if m else label)
    return out


def load_pathogenic(path, reference):
    """[(name, changes)] of the variants in the list (--pathogenic_list): each applied to rCRS and
    spelled by the report's rules (notation.describe), so that a gap in a run of equal bases is
    placed where the report places it."""
    table = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    out = []
    for r in table.itertuples():
        pos, ref, alt = int(r.position), r.ref, "" if r.alt == "-" else r.alt
        if reference[pos - 1:pos - 1 + len(ref)] != ref:
            raise ValueError(f"{r.allele}: rCRS has {reference[pos - 1:pos - 1 + len(ref)]} at {pos}, not {ref}")
        start, end = max(1, pos - 12), min(16569, pos + len(ref) + 11)
        bases = lambda a, b: "".join(base for _p, base in notation.reference_window(reference, a, b))
        molecule = bases(start, pos - 1) + alt + bases(pos + len(ref), end)
        out.append((r.allele, frozenset(as_changes(notation.describe(molecule, reference, start, end)))))
    return out


def row_changes(labels, reference):
    """{row: changes} for the substitutions and gaps among the report's labels. A substitution
    stands for each base other than rCRS its code holds (A3243R: G). Gaps are written again by the
    report's rules, majors and minors (lowercase, taken as majors) apart, in groups of labels within
    10 bases, so that their placement matches the list's; gaps in the frame regions are left out."""
    out, gaps = {}, {}
    for i, label in labels.items():
        parts = substitution_parts(label)
        if parts:
            ref, pos, code = parts
            out[i] = {(int(pos), base) for base in iupac.alts(code, ref)}
            continue
        m = _GAP.match(str(label))
        if not m:
            continue
        if m.group(1):
            if m.group(3) not in ("-", m.group(1).lower()):
                continue
            pos, major, minor = int(m.group(2)), f"{m.group(1)}{m.group(2)}-", m.group(3) != "-"
        else:
            pos, major, minor = int(m.group(4)), f"-{m.group(4)}.{m.group(5)}{m.group(6).upper()}", m.group(6).islower()
        if any(r.first - 1 <= pos <= r.last for r in frames.REGIONS.values()):
            continue
        gaps.setdefault(minor, []).append((pos, major, i))
    for group_rows in gaps.values():
        groups = []
        for pos, major, i in sorted(group_rows):
            if groups and pos - groups[-1][-1][0] <= 10:
                groups[-1].append((pos, major, i))
            else:
                groups.append([(pos, major, i)])
        for group in groups:
            start, end = max(1, group[0][0] - 12), min(16569, group[-1][0] + 12)
            molecule = notation.apply_labels([major for _p, major, _i in group], reference, start, end)
            changes = as_changes(notation.describe(molecule, reference, start, end))
            for _p, _major, i in group:
                out[i] = changes
    return out


def pathogenic_rows(labels, entries, reference):
    """The rows that carry a variant of the list: rows holding a change of an entry whose changes
    are all in the report."""
    per_row = row_changes(labels, reference)
    present = set().union(*per_row.values())
    found = set().union(*(changes for _name, changes in entries if changes <= present))
    return {i for i, changes in per_row.items() if changes & found}


def depth_flags(df, rule):
    """The depth rule per row: a point heteroplasmy whose least common base (minor_vf) is not above the threshold at
    the row's reads per amplicon gets that threshold, the share (%) it would need to be above, e.g. 4.87. The rule is
    calculated per amplicon, so a position read by two amplicons takes half its reads."""
    def numbers(column):
        if column not in df.columns:
            return pd.Series(float("nan"), index=df.index)
        return pd.to_numeric(df[column], errors="coerce")
    least, total, amplicons = numbers("minor_vf"), numbers("rd_total_FDS"), numbers("num_markers")
    flags = {}
    for i in df.index:
        flags[i] = float("nan")
        if pd.isna(least[i]) or pd.isna(total[i]) or not amplicons[i] >= 1:
            continue
        t = rule.threshold(int(round(total[i] / amplicons[i])))
        if least[i] <= t + 1e-9:
            flags[i] = t
    return pd.Series(flags, dtype=float)


def leave_out_below_rule(df, flags):
    """--depth_flag remove: at a point heteroplasmy with a depth flag, the bases not above its threshold are left
    out, as a run with --min_vf_FDS at that threshold would leave them out. With a threshold of 5.3%, T195Y with
    C 96% and T 4% becomes T195C, and A3243R with G 4% goes, as only rCRS is left. A row that stays keeps its flag.
    The share of rCRS is ref_vf."""
    df, gone = df.copy(), []
    for i, t in flags.dropna().items():
        ref, pos, code = substitution_parts(df.at[i, "FMP"])
        others = iupac.alts(code, ref)
        vfs, reads = iupac.parse_values(df.at[i, "vf_FDS"], others), iupac.parse_values(df.at[i, "rd_FDS"], others)
        rcrs = {ref: df.at[i, "ref_vf"]} if ref in iupac.BASES[code] else {}
        if vfs is None or reads is None or any(pd.isna(v) for v in rcrs.values()):
            raise ValueError(f"{df.at[i, 'FMP']}: the shares of its bases are not known, so its bases below the depth "
                             "rule cannot be left out")
        kept = {b for b, share in {**vfs, **rcrs}.items() if share > t + 1e-9}
        if kept <= {ref}:
            gone.append(i)
            continue
        df.at[i, "FMP"] = f"{ref}{pos}{iupac.code(kept)}"
        df.at[i, "vf_FDS"] = iupac.format_values({b: vfs[b] for b in kept - {ref}})
        df.at[i, "rd_FDS"] = iupac.format_values({b: reads[b] for b in kept - {ref}}, 0)
    return df.drop(index=gone)


def fdstools_report(file_fdstools: str, min_vf: float = 5.0, marker_map: str = None,
                    pathogenic_list: str = None, reference_path: str = None, rule=None,
                    remove_below_rule: bool = False) -> pd.DataFrame:
    """The report's rows; rule (a depth_rule.DepthRule) adds the column depth_flag, and with remove_below_rule
    the bases below it are left out as well (leave_out_below_rule)."""
    df = pd.read_csv(file_fdstools, sep="\t")
    if df.empty:
        print("The FDSTOOLS table is empty (negative control / H2O). Writing empty output.", file=sys.stderr)
        return pd.DataFrame()

    for c in ("vf_FDS", "rd_FDS"):
        if c in df.columns and df[c].dtype == object:
            df[c] = df[c].map(as_number)

    # LOW rows are rebuilt per amplicon at the end
    fds_low = df[df["FDSTOOLS"] == "LOW"]
    df = df[df["FDSTOOLS"] != "LOW"].copy()
    if marker_map:
        ranges = load_amplicon_ranges(marker_map)
    else:
        ranges = {m: tuple(map(int, str(r).split("-"))) for m, r in zip(fds_low["marker"], fds_low["marker_range"])}

    df = one_row_per_position(df, min_vf, deletion_shares(df["FDSTOOLS"], df["vf_FDS"]))
    df = df.rename(columns={"FDSTOOLS": "FMP"})

    # by position; at one position a deletion before a substitution
    df["_order_key"] = df["FMP"].apply(order_key)
    df = df.sort_values(by="_order_key", kind="mergesort").drop(columns=["_order_key"]).reset_index(drop=True)
    df["variant_position"] = df["FMP"].apply(
        lambda seq: float(m.group(1)) if (m := re.search(r"(\d+\.?\d*)", str(seq))) else float("inf"))
    df = df.sort_values(by="variant_position").drop(columns=["variant_position"])

    front = [c for c in ("FMP", "vf_FDS", "rd_FDS") if c in df.columns]
    df = df[front + [c for c in df.columns if c not in front]]

    if rule is not None:
        df.insert(df.columns.get_loc("vf_FDS") + 1, "depth_flag", depth_flags(df, rule))
        if remove_below_rule:
            df = leave_out_below_rule(df, df["depth_flag"])
    if pathogenic_list:
        reference = read_reference(reference_path)
        flagged = pathogenic_rows(df["FMP"], load_pathogenic(pathogenic_list, reference), reference)
        df["pathogenic"] = ["yes" if i in flagged else None for i in df.index]
    df = df.drop(columns=["minor_vf", "ref_vf"], errors="ignore")

    low_rows = build_low_rows(fds_low, ranges)
    if not low_rows.empty:
        df = pd.concat([df, low_rows], ignore_index=True)
    return df


def pathogenic_note(list_path):
    """The note under the table of every report written with --pathogenic remove: the same whatever the sample holds."""
    return (f"Variants of {Path(list_path).name} are not reported (--pathogenic remove); "
            f"{Path(list_path).stem}.bed, next to the list, shows where they lie.")


def add_note(excel_path, note):
    """A line of text under the table, after an empty row."""
    wb = load_workbook(excel_path)
    ws = wb.active
    ws.cell(row=ws.max_row + 2, column=1, value=note)
    wb.save(excel_path)


def apply_excel_styles(excel_path: str):
    try:
        wb = load_workbook(excel_path)
        ws = wb.active

        fill_green = PatternFill(start_color="C6EFCE", end_color="C6EFCE", fill_type="solid")  # FDSTOOLS' columns

        # The first column (the call) by kind
        fill_low = PatternFill(start_color="FEFE01", end_color="FEFE01", fill_type="solid")
        fill_iupac = PatternFill(start_color="FAC000", end_color="FAC000", fill_type="solid")
        fill_lowercase = PatternFill(start_color="3CB0F1", end_color="3CB0F1", fill_type="solid")
        fill_dash = PatternFill(start_color="92D14F", end_color="92D14F", fill_type="solid")
        fill_default = PatternFill(start_color="36B150", end_color="36B150", fill_type="solid")
        fill_pathogenic = PatternFill(start_color="FFC7CE", end_color="FFC7CE", fill_type="solid")
        fill_depth = PatternFill(start_color="FFEB9C", end_color="FFEB9C", fill_type="solid")

        header = [cell.value for cell in ws[1]]
        for row in ws.iter_rows(min_row=2, max_row=ws.max_row):
            for idx, cell in enumerate(row):
                col_name = header[idx]
                cell.border = white_border

                if idx == 0:
                    val = str(cell.value)
                    if val == "LOW":
                        cell.fill = fill_low
                    elif re.search(r"[a-z]", val):
                        cell.fill = fill_lowercase
                    elif "-" in val:
                        cell.fill = fill_dash
                    elif re.match(r"^[ACGT]\d+[RYMKSWVHDBN]$", val):
                        cell.fill = fill_iupac
                    else:
                        cell.fill = fill_default
                elif col_name.endswith("_FDS") or col_name in ["marker", "marker_range", "num_markers", "variant_note", "dominant_molecule"]:
                    cell.fill = fill_green
                elif col_name == "pathogenic":
                    cell.fill = fill_pathogenic if cell.value == "yes" else fill_green
                    cell.alignment = Alignment(horizontal="center")
                elif col_name == "depth_flag":
                    cell.fill = fill_depth if cell.value else fill_green

        for col in ws.columns:
            max_length = 0
            column = col[0].column_letter  # Get column name (e.g., 'A', 'B', etc.)
            for cell in col:
                if cell.value:
                    max_length = max(max_length, len(str(cell.value)))
            ws.column_dimensions[column].width = max_length + 1

        wb.save(excel_path)
    except Exception as e:
        print(f"Error styling Excel file: {e}", file=sys.stderr)
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Write the report from FDSTOOLS' calls.")
    parser.add_argument("fdstools_table", help="FDSTOOLS' calls (TSV, with an 'FDSTOOLS' column), from process_fdstools_output_improved_better.py")
    parser.add_argument("output_file", help="Path to save the report (XLSX format).")
    parser.add_argument("--min_vf", type=float, default=5.0, help="Minor allele frequency threshold: where FDSTOOLS writes a position's bases on separate rows, rCRS counts as present when its share reaches min_vf")
    parser.add_argument("--marker_map", help="FDSTOOLS library file, for amplicon names and ranges")
    parser.add_argument("--variant_note", choices=["true", "false"], default="true", help="false: the report has no variant_note column")
    parser.add_argument("--pathogenic", choices=["flag", "remove", "false"], default="flag",
                        help="flag: a row carrying a variant of --pathogenic_list gets pathogenic = yes; remove: such rows are "
                             "left out, and a note under the table says so; false: neither")
    parser.add_argument("--pathogenic_list", help="pathogenic variants (resources/pathogenic/): a row carrying one gets pathogenic = yes")
    parser.add_argument("--reference", help="rCRS FASTA, needed with --pathogenic_list and --noise_model")
    parser.add_argument("--depth_flag", choices=["true", "remove", "false"], default="true",
                        help="remove: the bases of a point heteroplasmy not above the depth rule are left out as well, "
                             "and depth_flag stays on the rows changed; false: the report has no depth_flag column")
    parser.add_argument("--noise_model", nargs="+", help="noise model files of control samples (resources/noise_model/), pooled: "
                        "a point heteroplasmy not above the depth rule's threshold gets in depth_flag the share it would need")
    parser.add_argument("--depth_risk", type=float, default=100, help="the depth rule allows a false point heteroplasmy in at most 1 in this many samples")

    args = parser.parse_args()
    if args.pathogenic == "false":
        args.pathogenic_list = None
    if args.pathogenic_list and not args.reference:
        parser.error("--pathogenic_list needs --reference")
    if args.pathogenic == "remove" and not args.pathogenic_list:
        parser.error("--pathogenic remove needs --pathogenic_list")
    if args.depth_flag == "false":
        args.noise_model = None
    if args.depth_flag == "remove" and not args.noise_model:
        parser.error("--depth_flag remove needs --noise_model")
    if args.noise_model and not (args.reference and args.marker_map):
        parser.error("--noise_model needs --reference and --marker_map")
    if args.depth_risk <= 1:
        parser.error("--depth_risk is the 1 in how many samples: above 1")

    try:
        rule = None
        if args.noise_model:
            rule = depth_rule.DepthRule(args.noise_model, args.marker_map, read_reference(args.reference), 1 / args.depth_risk)
        report = fdstools_report(args.fdstools_table, args.min_vf, args.marker_map, args.pathogenic_list, args.reference,
                                 rule, args.depth_flag == "remove")
        if report.empty:
            pd.DataFrame([["No variants detected (negative control / H2O)"]]).to_excel(args.output_file, index=False, header=False, engine="openpyxl")
            if args.pathogenic == "remove":
                add_note(args.output_file, pathogenic_note(args.pathogenic_list))
            print(f"Empty output written to: {args.output_file}")
            sys.exit(0)
        report.drop(columns=["ID", "is_noise_or_low_frq"], errors="ignore", inplace=True)
        if args.variant_note == "false":
            report = report.drop(columns=["variant_note"], errors="ignore")
        if args.pathogenic == "remove":
            report = report[report["pathogenic"] != "yes"].drop(columns=["pathogenic"])
        report.to_excel(args.output_file, index=False, engine="openpyxl")
        print(f"Report saved to: {args.output_file}")
    except Exception:
        traceback.print_exc()
        print("Writing the report failed. Please check the input file and its format.", file=sys.stderr)
        sys.exit(1)

    try:
        apply_excel_styles(args.output_file)
        if args.pathogenic == "remove":
            add_note(args.output_file, pathogenic_note(args.pathogenic_list))
        print("Excel styling completed successfully.")
    except Exception:
        traceback.print_exc()
        print("Styling failed. The Excel file was created, but formatting could not be applied.", file=sys.stderr)
        sys.exit(1)
