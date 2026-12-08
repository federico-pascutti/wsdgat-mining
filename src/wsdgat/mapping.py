"""Mapping residue positions between proteins through an alignment.

Papers number mutations against whichever protein they studied: A360 of Ma1 is
the same position as G355 of AtfA (barney2013), and the catalytic histidine is
H132 in AtfA, H136 in Ma1 and H140 in Ma2. Without a common alignment those
numbers cannot be compared, and every claim about "the same residue in another
enzyme" is guesswork.

Alignment itself is MAFFT's job and column trimming is trimAl's; this module
only does the part no standard tool does.
"""
from __future__ import annotations

from dataclasses import dataclass

GAPS = "-."


def read_alignment(path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name is not None:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    lengths = {len(v) for v in seqs.values()}
    if len(lengths) > 1:
        raise ValueError(f"not an alignment: {len(lengths)} different sequence lengths")
    return seqs


def column_occupancy(alignment: dict[str, str]) -> list[float]:
    """Fraction of sequences with a residue (not a gap) in each column."""
    seqs = list(alignment.values())
    if not seqs:
        return []
    n = len(seqs)
    return [sum(s[i] not in GAPS for s in seqs) / n for i in range(len(seqs[0]))]

# ------------------------------------------------------- position mapping ---
def ungapped_index(aligned: str) -> list[int]:
    """For each alignment column, the 1-based residue number, or 0 for a gap."""
    out, n = [], 0
    for c in aligned:
        if c in GAPS:
            out.append(0)
        else:
            n += 1
            out.append(n)
    return out


def residue_to_column(aligned: str, position: int) -> int:
    """Alignment column (0-based) holding residue `position` (1-based)."""
    n = 0
    for col, c in enumerate(aligned):
        if c not in GAPS:
            n += 1
            if n == position:
                return col
    raise ValueError(f"sequence has fewer than {position} residues")


@dataclass
class MappedPosition:
    reference: str
    reference_position: int
    reference_residue: str
    column: int
    residues: dict[str, tuple[int, str]]   # seq_id -> (position, residue); 0 means a gap

    @property
    def conservation(self) -> dict[str, int]:
        counts: dict[str, int] = {}
        for _, aa in self.residues.values():
            counts[aa] = counts.get(aa, 0) + 1
        return dict(sorted(counts.items(), key=lambda kv: -kv[1]))

    @property
    def without_data(self) -> int:
        """Sequences the alignment is silent about at this column.

        A gap is not an absence: it says only that no residue of that
        sequence is aligned colinearly here, not that the site is empty in
        the fold. Another amino acid may well occupy the same physical
        place, which is a question for a structure and not for a column.
        """
        return sum(1 for p, _ in self.residues.values() if p == 0)

    @property
    def fraction_without_data(self) -> float:
        if not self.residues:
            return 1.0
        return self.without_data / len(self.residues)

    @property
    def read_in(self) -> int:
        return len(self.residues) - self.without_data


def map_position(alignment: dict[str, str], reference: str,
                 position: int) -> MappedPosition:
    """What every sequence has at the position numbered `position` in `reference`.

    This is the operation that makes mutation data from different papers
    comparable. It reports gaps as such instead of guessing an equivalent
    residue: a gap means the alignment does not support a correspondence there.
    """
    if reference not in alignment:
        raise ValueError(f"{reference} is not in the alignment")
    col = residue_to_column(alignment[reference], position)
    residues: dict[str, tuple[int, str]] = {}
    for sid, seq in alignment.items():
        aa = seq[col]
        if aa in GAPS:
            residues[sid] = (0, "-")
            continue
        head = seq[:col + 1]
        # Residue number = non-gap characters up to and including this column.
        # Counted this way rather than with ungapped_index() because that
        # builds a list as long as the alignment for every sequence, which on
        # a 15,000-column alignment of 13,000 sequences is the whole cost of
        # the step.
        residues[sid] = (len(head) - sum(head.count(g) for g in GAPS), aa.upper())
    return MappedPosition(reference, position, alignment[reference][col].upper(),
                          col, residues)


# ------------------------------------------------------ mapping stability ---
def read_column_map(path) -> list[int]:
    """The original columns a trimming kept, as `trimal -colnumbering` prints.

    trimAl is asked which columns it kept rather than being reverse-engineered
    from its output, because re-deriving the map by counting residues in the
    trimmed sequence is exactly the mistake this whole test exists to catch.
    """
    for line in open(path):
        if line.startswith("#ColumnsMap"):
            _, _, rest = line.partition("\t")
            return [int(v) for v in rest.replace(",", " ").split()]
    raise ValueError(f"{path} holds no #ColumnsMap line")


@dataclass
class Condition:
    """One trimmed alignment, with the columns trimAl kept, when known."""

    alignment: dict[str, str]
    kept: list[int] | None = None


REMOVED = "the column is removed by this trimming"
RECOUNTED = "no column map, so the position was re-derived by counting residues"


@dataclass
class PositionStability:
    """Whether one reference position survives several trimming conditions.

    This replaces a topology test. The residue table is read at specific
    columns of the untrimmed alignment, so what has to be shown is not that a
    tree is robust but that the column a literature position lands in does not
    depend on how the alignment was trimmed.

    **A gap is not an absence.** Where the alignment has a gap it says
    nothing: not that a residue is there, not that none is. It says only
    that no residue of that sequence is aligned colinearly to this column.
    A binding pocket is defined by spatial proximity, and the residues
    lining it come from parts of the sequence far apart, so another amino
    acid can perfectly well occupy the same physical place. Treating a gap
    as an empty site is treating missing data as a measured zero, which is
    the error `nd` in the curated tables exists to prevent.

    So this class counts and never judges: `read_in` is the number of
    sequences the alignment does give a residue for, `without_data` the
    number it is silent about. Silence is a question for level 2 (a
    structure superposed on the Ma1 crystal, see docs/roadmap.md), not a
    reason to drop a position. A position is ranked by how much of the
    family it answers for, and nothing is rejected on that number.

    Two outcomes are different and are reported differently. A column that
    every condition keeps, with the same residues in it, is a position that
    can be used. A column that a condition deletes is a column that trimAl
    judged too gappy to keep: the position can still be read on the untrimmed
    alignment, which is where the table reads it, but a conclusion drawn from
    it rests on a column the trimming would have thrown away, and that has to
    be on the record.

    Which condition looks better is not a criterion.
    """

    enzyme_id: str
    label: str                        # "G25", as the paper numbers it
    reference: str                    # accession the position is numbered against
    position: int
    columns: dict[str, int | None]    # condition -> column, None when removed
    reference_residue: dict[str, str]
    changed: dict[str, int]           # condition -> sequences whose residue differs
    compared: dict[str, int]
    notes: dict[str, str]
    read_in: int = 0                  # sequences the alignment gives a residue for
    n_sequences: int = 0

    @property
    def without_data(self) -> int:
        """Sequences the alignment is silent about. Not sequences without a
        residue there: see the class docstring."""
        return self.n_sequences - self.read_in

    @property
    def fraction_read(self) -> float:
        """How much of the family this position answers for at level 1."""
        if not self.n_sequences:
            return 0.0
        return self.read_in / self.n_sequences

    @property
    def removed_by(self) -> list[str]:
        return sorted(k for k, v in self.columns.items() if v is None)

    @property
    def changed_by(self) -> list[str]:
        return sorted(k for k, v in self.changed.items() if v)

    @property
    def usable(self) -> bool:
        """Whether the position is read at the same column under every
        trimming. How much of the family it answers for is reported beside
        it and is deliberately not part of this: a position the alignment is
        mostly silent about is a position that needs level 2, not a
        position that fails."""
        return not self.removed_by and not self.changed_by

    @property
    def verdict(self) -> str:
        if self.removed_by:
            return ("not usable: the column holding it is removed by "
                    + ", ".join(self.removed_by))
        if self.changed_by:
            return ("not usable: the residues read at it change under "
                    + ", ".join(self.changed_by))
        return "stable"


def compare_conditions(baseline: dict[str, str],
                       conditions: dict[str, Condition | dict[str, str]],
                       reference: str, position: int, *, enzyme_id: str = "",
                       label: str = "") -> PositionStability:
    """Read one reference position in the baseline and in each condition.

    `baseline` is the untrimmed alignment. Each condition is a `Condition`
    carrying the trimmed alignment and, when trimAl was run with
    `-colnumbering`, the columns it kept. With the map the comparison is
    exact: the baseline column either is in the map or was deleted. Without
    it the position is re-derived by counting residues in the trimmed
    reference, which drifts whenever any earlier residue of the reference sat
    in a deleted column, so the result is marked as re-counted.
    """
    base = map_position(baseline, reference, position)
    cols: dict[str, int | None] = {}
    ref_aa: dict[str, str] = {}
    changed: dict[str, int] = {}
    compared: dict[str, int] = {}
    notes: dict[str, str] = {}

    def nothing(name: str, note: str) -> None:
        cols[name], ref_aa[name] = None, ""
        changed[name], compared[name], notes[name] = 0, 0, note

    for name, cond in conditions.items():
        if not isinstance(cond, Condition):
            cond = Condition(cond)
        aln = cond.alignment
        if reference not in aln:
            nothing(name, "the reference is not in this alignment")
            continue
        if cond.kept is not None:
            index = {c: i for i, c in enumerate(cond.kept)}
            if base.column not in index:
                nothing(name, REMOVED)
                continue
            col = index[base.column]
            notes[name] = ""
        else:
            try:
                col = residue_to_column(aln[reference], position)
            except ValueError:
                nothing(name, "the trimmed reference is shorter than this position")
                continue
            notes[name] = RECOUNTED
        shared = [s for s in aln if s in base.residues]
        cols[name] = col
        ref_aa[name] = aln[reference][col].upper()
        changed[name] = sum(
            (aln[s][col].upper() if aln[s][col] not in GAPS else "-")
            != base.residues[s][1] for s in shared)
        compared[name] = len(shared)
    read_in = sum(1 for p, _ in base.residues.values() if p)
    return PositionStability(enzyme_id, label or str(position), reference, position,
                             {"untrimmed": base.column, **cols},
                             {"untrimmed": base.reference_residue, **ref_aa},
                             changed, compared, notes,
                             read_in=read_in, n_sequences=len(base.residues))
