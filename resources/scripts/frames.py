"""The shared and the separate frame for the C-stretches (the frame spec).

Only 16180-16193 and 300-315 have two frames that differ; 57-60 is laid from
the left like them but has no separate variant. Everywhere else, including
the other complex regions, the general rule in notation.py applies.

Shared frame: a molecule's bases are laid on the region from its first
position onwards, one base per position. A non-C base after the leading run,
where the interrupt would be, anchors the frame: the two sides are laid
separately, with differences left of it at the base before the interrupt and
right of it at the region's last position. Missing bases are deletions at the
3' end of their side, extra bases insertions there. The base closest to the
interrupt position anchors only when that reading needs fewer changes than
without it; each frame decides this on its own reading, and on a tie the
separate frame anchors while the shared frame does not.

Separate frame: a molecule that starts with an unbroken leading run is read
as run lengths instead. A's missing from the leading run are deletions at its
end (A16183-), extra A's an insertion after it, and the C's are laid from the
first C position. A shift at the boundary (A16183C) thus becomes a shorter
leading run plus a longer C-run (A16183- -16193.1C). A leading run broken by
another base (AACAC: A16182C) keeps its shared-frame reading.

In both frames, one other base inside a leading run that keeps all its bases
(AAACA at 16180) is an insertion after the bases before it (-16182.1C), as
FDSTOOLS aligns it; the rest of the molecule is then read as a
full run.
"""
import re
from collections import Counter, defaultdict
from dataclasses import dataclass

import iupac
import notation


@dataclass(frozen=True)
class Region:
    first: int
    last: int
    lead: str = None        # base of the leading run, if any
    lead_end: int = None    # last position of the leading run
    interrupt: int = None   # position of the non-C base inside the C-stretch, if any


REGIONS = {
    "16180-16193": Region(16180, 16193, "A", 16183, 16189),  # A4 C5 T C4
    "300-315": Region(300, 315, "A", 302, 310),              # A3 C7 T C5
    "57-60": Region(57, 60),                                 # T4, laid from the left
}


def _lead_insertion(region, bases):
    """(anchor, base, bases without it) when one base sits inside the region's leading run
    and the run keeps all its bases around it, else None."""
    if not region.lead:
        return None
    m = re.match(rf"({region.lead}+)([^{region.lead}])({region.lead}+)", bases)
    if not m or len(m.group(1)) + len(m.group(3)) != region.lead_end - region.first + 1:
        return None
    i = len(m.group(1))
    return region.first + i - 1, m.group(2), bases[:i] + bases[i + 1:]


def _lay(bases, first, n):
    """bases on n positions from first: {pos: base}, deleted positions, bases left over."""
    return {first + i: b for i, b in enumerate(bases[:n])}, [first + i for i in range(len(bases), n)], bases[n:]


def _layout_from_left(region, bases, anchor):
    """Shared frame: laid from the left; with an anchor (index of the interrupt base)
    the two sides are laid separately."""
    if anchor is None:
        placed, deleted, extra = _lay(bases, region.first, region.last - region.first + 1)
        return placed, deleted, {region.last: extra}
    pl, dl, il = _lay(bases[:anchor], region.first, region.interrupt - region.first)
    pr, dr, ir = _lay(bases[anchor + 1:], region.interrupt + 1, region.last - region.interrupt)
    return {**pl, region.interrupt: bases[anchor], **pr}, dl + dr, {region.interrupt - 1: il, region.last: ir}


def _count_changes(layout_, reference):
    placed, deleted, inserted = layout_
    return (sum(b != reference[p - 1] for p, b in placed.items()) + len(deleted)
            + sum(len(seq) for seq in inserted.values()))


def _anchor(region, bases, reference, read):
    """Index of the base that anchors the frame at the interrupt, or None. The candidate
    is the non-C base after the leading run closest to the interrupt in the frame's
    reading (`read`); of two equally close, the one needing fewer changes. It anchors
    when that reading needs fewer changes than the reading without it. On a tie the
    shared frame keeps the reading without, as mitoLEAF writes it (AAAACCCCTCCCCC is
    C16188T T16189C); the separate frame anchors, so the T stays and the run lengths
    change (C16188- -16193.1C)."""
    if not region.interrupt:
        return None
    candidates = [i for i in range(len(_head(region, bases)), len(bases)) if bases[i] != "C"]
    if not candidates:
        return None
    a = _leading_run(region, bases) if read is _separate else None
    if a is None:
        position = lambda i: region.first + i          # laid from the region's first position
    else:
        position = lambda i: region.lead_end + 1 + i - a  # the C's laid from the first C position
    changes = lambda i: _count_changes(read(region, bases, i), reference)
    idx = min(candidates, key=lambda i: (abs(position(i) - region.interrupt), changes(i)))
    anchored, laid = changes(idx), changes(None)
    return idx if anchored < laid or (anchored == laid and a is not None) else None


def _head(region, bases):
    """The leading run, with at most one other base between leading bases (AAACA)."""
    if not region.lead:
        return ""
    m = re.match(rf"{region.lead}+(?:[^{region.lead}]{region.lead}+)?", bases)
    return m.group(0) if m else ""


def _leading_run(region, bases):
    """Length of the unbroken leading run, or None when it is broken (AAACA...)."""
    head = _head(region, bases)
    return None if re.search(rf"[^{region.lead}]", head) else len(head)


def _separate(region, bases, anchor):
    a = _leading_run(region, bases) if region.lead else None
    if a is None or (anchor is not None and anchor < a):
        return _layout_from_left(region, bases, anchor)
    lead_len = region.lead_end - region.first + 1
    placed = {region.first + i: region.lead for i in range(min(a, lead_len))}
    deleted = [region.first + i for i in range(a, lead_len)]
    inserted = {region.lead_end: region.lead * max(0, a - lead_len)}
    if anchor is None:
        pc, dc, extra = _lay(bases[a:], region.lead_end + 1, region.last - region.lead_end)
        placed.update(pc)
        deleted += dc
        inserted[region.last] = extra
    else:
        pl, dl, il = _lay(bases[a:anchor], region.lead_end + 1, region.interrupt - region.lead_end - 1)
        pr, dr, ir = _lay(bases[anchor + 1:], region.interrupt + 1, region.last - region.interrupt)
        placed.update({**pl, region.interrupt: bases[anchor], **pr})
        deleted += dl + dr
        inserted[region.interrupt - 1], inserted[region.last] = il, ir
    return placed, deleted, inserted


def layout(region, bases, frame, reference):
    """(placed {pos: base}, deleted [pos], inserted {anchor: bases}) of one molecule's
    region bases in the 'shared' or 'separate' frame."""
    read = _separate if frame == "separate" else _layout_from_left
    inside = _lead_insertion(region, bases)
    if inside:
        anchor, base, rest = inside
        placed, deleted, inserted = read(region, rest, _anchor(region, rest, reference, read))
        return placed, deleted, {**inserted, anchor: base + inserted.get(anchor, "")}
    return read(region, bases, _anchor(region, bases, reference, read))


def labels(region, bases, frame, reference):
    """Major labels of one molecule, e.g. ['A16183-', 'T16189C', '-16193.1C']."""
    placed, deleted, inserted = layout(region, bases, frame, reference)
    out = [f"{reference[p - 1]}{p}{b}" for p, b in placed.items() if b != reference[p - 1]]
    out += [f"{reference[p - 1]}{p}-" for p in deleted]
    out += [f"-{a}.{k}{b}" for a, seq in inserted.items() for k, b in enumerate(seq, 1)]
    return sorted(out, key=notation.label_position)


def covering(region, amplicons):
    """Names of the amplicons {name: (start, end)} whose range holds the whole region."""
    return [name for name, (start, end) in amplicons.items() if start <= region.first and region.last <= end]


FLANK = 12  # bases on each side of a region whose labels come from the same alignment


def region_and_flank(sequence, start, end, region, reference):
    """A molecule's bases in the region and its changes within FLANK bases on either
    side, both from one alignment. `sequence` is an amplicon's sequence between its
    flanks (as FDSTOOLS reports it), covering rCRS start..end. The whole sequence is
    aligned to rCRS by the general rule, so a variant next to the region cannot shift
    the cut. The region takes the bases on its positions and insertions inside or right
    after it; an insertion right before it belongs to it unless it lengthens the run in
    front. The flank changes are labels by the general rule (G316A, -16194.1C)."""
    columns = notation.align(sequence, notation.reference_window(reference, start, end))
    in_flank = lambda p: region.first - FLANK <= p < region.first or region.last < p <= region.last + FLANK
    bases, labels, prev, k = [], [], None, 0
    for pos, ref, base in columns:
        if pos is not None:
            prev, k = pos, 0
            if region.first <= pos <= region.last:
                if base != "-":
                    bases.append(base)
            elif in_flank(pos) and base != ref:
                labels.append(f"{ref}{pos}{base}")
        elif prev is not None and region.first <= prev <= region.last:
            bases.append(base)
        elif prev == region.first - 1 and base != reference[region.first - 2]:
            bases.append(base)
        elif prev is not None and in_flank(prev):
            k += 1
            labels.append(f"-{prev}.{k}{base}")
    return "".join(bases), labels


def region_bases(sequence, start, end, region, reference):
    """The bases a molecule has in the region (see region_and_flank)."""
    return region_and_flank(sequence, start, end, region, reference)[0]


def region_molecules(sequences, start, end, region, reference):
    """[(region bases, reads)] of an amplicon's sequences [(sequence, reads)], summed
    per distinct region sequence. Rows that are not a sequence ("Other sequences")
    are left out."""
    reads = Counter()
    for sequence, n in sequences:
        if sequence and set(sequence) <= set("ACGT"):
            reads[region_bases(sequence, start, end, region, reference)] += n
    return sorted(reads.items(), key=lambda x: -x[1])


def flank_rows(sequences, start, end, region, reference, coverage, min_vf=5.0, lh_thresh=10.0):
    """Report rows [(label, percent, present)] for the changes within FLANK bases of the
    region, summed by reads over an amplicon's sequences [(sequence, reads)]: substitutions
    one row per position (iupac.call: bases from min_vf, rCRS what the other bases and the
    deletions there leave; with several bases other than rCRS the percent is
    {base: percent}), insertions and deletions from lh_thresh (minor in lowercase).
    present is {base: percent} of every base present, rCRS included, for a point
    heteroplasmy (the report's depth rule judges its least common base), else None."""
    lh_floor, lh_ceiling = min(lh_thresh, 100 - lh_thresh), max(lh_thresh, 100 - lh_thresh)
    reads = Counter()
    for sequence, n in sequences:
        if sequence and set(sequence) <= set("ACGT"):
            for label in region_and_flank(sequence, start, end, region, reference)[1]:
                reads[label] += n
    out, bases_at, deleted_at = [], defaultdict(dict), Counter()
    for label, n in reads.items():
        share = 100 * n / coverage
        if label.endswith("-"):
            deleted_at[label[:-1]] += share
        elif not label.startswith("-"):
            bases_at[label[:-1]][label[-1]] = share
            continue
        if label.startswith("-"):
            if share >= lh_ceiling:
                out.append((label, share, None))
            elif share >= lh_floor:
                out.append((label[:-1] + label[-1].lower(), share, None))
        elif label.endswith("-"):
            if share >= lh_ceiling:
                out.append((label, share, None))
            elif share >= lh_floor:
                out.append((label[:-1] + label[0].lower(), share, None))
    for site, shares in bases_at.items():
        ref = site[0]
        shares = {**shares, ref: 100 - sum(shares.values()) - deleted_at[site]}
        found = iupac.call(ref, shares, min_vf)
        if found:
            code, others = found
            present = {b: s for b, s in shares.items() if s >= min_vf}
            out.append((site + code, next(iter(others.values())) if len(others) == 1 else others,
                        present if len(present) > 1 else None))
    return sorted(out, key=lambda r: notation.label_position(r[0]))


def rows(region, molecules, coverage, frame, reference, min_vf=5.0, lh_thresh=10.0):
    """Report rows [(label, percent, present)] for the molecules [(region bases, reads)]
    of one sample, out of `coverage` reads. Substitutions use min_vf, the caller's floor
    (--min_vf_FDS for FDSTOOLS molecules), one row per position (iupac.call; with
    several bases other than rCRS the percent is {base: percent}), length changes lh_thresh
    (--lh_thresh; minor in lowercase). A boundary shift is a substitution in the
    shared frame and a length change in the separate frame, each with its own
    threshold; setting --min_vf equal to --lh_thresh makes both frames report the
    same molecules. present is {base: percent} of every base present, rCRS included,
    for a point heteroplasmy (the report's depth rule judges its least common base),
    else None."""
    lh_floor, lh_ceiling = min(lh_thresh, 100 - lh_thresh), max(lh_thresh, 100 - lh_thresh)
    bases_at, deleted_at, inserted_at = defaultdict(Counter), Counter(), defaultdict(Counter)
    for bases, reads in molecules:
        placed, deleted, inserted = layout(region, bases, frame, reference)
        for p, b in placed.items():
            bases_at[p][b] += reads
        for p in deleted:
            deleted_at[p] += reads
        for anchor, seq in inserted.items():
            for k, b in enumerate(seq, 1):
                inserted_at[(anchor, k)][b] += reads
    out = []
    for p in range(region.first, region.last + 1):
        ref = reference[p - 1]
        shares = {b: 100 * n / coverage for b, n in bases_at[p].items()}
        found = iupac.call(ref, shares, min_vf)
        if found:
            code, others = found
            present = {b: s for b, s in shares.items() if s >= min_vf}
            out.append((f"{ref}{p}{code}", next(iter(others.values())) if len(others) == 1 else others,
                        present if len(present) > 1 else None))
        share = 100 * deleted_at[p] / coverage
        if share >= lh_ceiling:
            out.append((f"{ref}{p}-", share, None))
        elif share >= lh_floor:
            out.append((f"{ref}{p}{ref.lower()}", share, None))
    for (anchor, k), counts in sorted(inserted_at.items()):
        share = 100 * sum(counts.values()) / coverage
        b = counts.most_common(1)[0][0]
        if share >= lh_ceiling:
            out.append((f"-{anchor}.{k}{b}", share, None))
        elif share >= lh_floor:
            out.append((f"-{anchor}.{k}{b.lower()}", share, None))
    return sorted(out, key=lambda r: notation.label_position(r[0]))


def dominant(region, molecules, frame, reference):
    """The dominant molecule of a region as [(labels, reads)]: the molecule
    [(region bases, reads)] with the most reads; on equal reads the one with fewer
    changes from rCRS (its labels in the frame); molecules equal on both are all
    returned, to be shown together."""
    if not molecules:
        return []
    most = max(reads for _, reads in molecules)
    tied = [(labels(region, bases, frame, reference), reads) for bases, reads in molecules if reads == most]
    fewest = min(len(found) for found, _ in tied)
    return [(found, reads) for found, reads in tied if len(found) == fewest]


def change_key(label):
    """What a label changes, whatever its spelling: a substitution at a position
    (A16183C, A16183M), a deletion there (A16183-, A16183a), or an insertion after a
    position at an index (-16193.1C, -16193.1c)."""
    m = re.match(r"^-(\d+)\.(\d+)[A-Za-z]$", label)
    if m:
        return "insertion", int(m.group(1)), int(m.group(2))
    m = re.match(r"^[ACGTN](\d+)(-|[a-z]|[A-Z])$", label)
    if m:
        return ("substitution" if m.group(2).isupper() else "deletion"), int(m.group(1))
    return None


def dominant_cell(label, dominant_molecules, coverage):
    """The dominant_molecule cell of a report row: the change of the dominant
    molecule(s) at the row's position and of its kind, as a major label with the
    molecule's share of the reads ("-16193.2C (40.9%)"); a change two tied molecules
    share shows both shares ("T16189C (25.0% + 25.0%)"). Empty if the dominant
    molecule does not carry that change."""
    key = change_key(label)
    found = {}
    for changes, reads in dominant_molecules:
        for change in changes:
            if key is not None and change_key(change) == key:
                found.setdefault(change, []).append(100 * reads / coverage)
    return " / ".join(f"{change} ({' + '.join(f'{s:.1f}%' for s in shares)})" for change, shares in found.items())
