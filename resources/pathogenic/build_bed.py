#!/usr/bin/env python3
"""A BED file of a list of pathogenic variants (build_list.py), to load in IGV next to the BAMs: one feature per variant,
named as the report writes it (the changes of a variant of several joined by +). A deletion or insertion covers every
position where it can be placed in its run of equal bases, as the mapping may place it at another end of the run than
the list or the report, and the positions the report's spelling names.

usage: build_bed.py LIST REFERENCE > LIST.bed     (REFERENCE: resources/rCRS/rCRS_NimaGen.fasta)
"""
import argparse
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import notation  # noqa: E402

COLOUR = "200,0,0"


def read_reference(path):
    """(name, sequence) of the first record of a FASTA file."""
    name, parts = None, []
    for line in open(path):
        if line.startswith(">"):
            if name is not None:
                break
            name = line[1:].split()[0]
        else:
            parts.append(line.strip().upper())
    return name, "".join(parts)


def report_labels(seq, pos, ref, alt):
    """The variant as the report writes it (notation.describe), as write_report.py spells the list's variants."""
    alt = "" if alt == "-" else alt
    start, end = max(1, pos - 12), min(16569, pos + len(ref) + 11)
    bases = lambda a, b: "".join(base for _p, base in notation.reference_window(seq, a, b))
    molecule = bases(start, pos - 1) + alt + bases(pos + len(ref), end)
    return notation.describe(molecule, seq, start, end)


def label_positions(label):
    """The positions a label names: an insertion (-8618.1T) lies between its position and the next."""
    pos = int(re.search(r"\d+", label).group())
    return (pos, pos + 1) if label.startswith("-") else (pos, pos)


def deletion_span(seq, pos, length):
    """(first, last) 1-based positions over which a deletion of length bases at pos can be placed."""
    left = pos
    while left > 1 and seq[left - 2] == seq[left - 2 + length]:
        left -= 1
    right = pos
    while right + length <= len(seq) and seq[right - 1] == seq[right - 1 + length]:
        right += 1
    return left, right + length - 1


def insertion_span(seq, anchor, inserted):
    """(first, last) 1-based positions of the bases between which an insertion after anchor can be placed."""
    left, bases = anchor, inserted
    while left >= 1 and seq[left - 1] == bases[-1]:
        bases = bases[-1] + bases[:-1]
        left -= 1
    right, bases = anchor, inserted
    while right < len(seq) and seq[right] == bases[0]:
        bases = bases[1:] + bases[0]
        right += 1
    return left, right + 1


def span(seq, pos, ref, alt):
    """(first, last) 1-based positions a variant of the list covers."""
    if alt == "-":
        return deletion_span(seq, pos, len(ref))
    if len(alt) > len(ref) and alt.startswith(ref):
        return insertion_span(seq, pos + len(ref) - 1, alt[len(ref):])
    return pos, pos + len(ref) - 1


def bed_lines(list_path, reference_path):
    chrom, seq = read_reference(reference_path)
    table = pd.read_csv(list_path, sep="\t", comment="#", dtype=str)
    lines = [f'track name="pathogenic" description="{Path(list_path).name}" itemRgb="On"']
    for r in table.itertuples():
        pos = int(r.position)
        if seq[pos - 1:pos - 1 + len(r.ref)] != r.ref:
            raise ValueError(f"{r.allele}: the reference has {seq[pos - 1:pos - 1 + len(r.ref)]} at {pos}, not {r.ref}")
        labels = report_labels(seq, pos, r.ref, r.alt)
        first, last = span(seq, pos, r.ref, r.alt)
        named = [p for label in labels for p in label_positions(label)]
        first, last = min([first] + named), max([last] + named)
        lines.append("\t".join([chrom, str(first - 1), str(last), "+".join(labels), "0", ".", str(first - 1), str(last),
                                COLOUR]))
    return lines


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("pathogenic_list", help="pathogenic variants, as build_list.py writes them")
    parser.add_argument("reference", help="the reference FASTA the reads are mapped to; its name is the BED's chromosome")
    args = parser.parse_args()
    print("\n".join(bed_lines(args.pathogenic_list, args.reference)))


if __name__ == "__main__":
    main()
