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
    def gap_fraction(self) -> float:
        if not self.residues:
            return 1.0
        return sum(p == 0 for p, _ in self.residues.values()) / len(self.residues)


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

    **Occupancy is the primary filter, and it comes first.** A position whose
    column is mostly gaps is not transferable to the family whatever trimAl
    does with it: there is no residue to read in most sequences, so the
    comparison the whole table exists for cannot be made. The trimming
    verdict is downstream of that, and in the run of 2026-12-08 it was
    literally the same two positions: trimAl deletes a column *because* it is
    empty, so the deletion is the symptom and the occupancy is the cause.
    Reporting the trimming first would read as if the choice of trimming
    mattered, which it does not.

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
    occupied: int = 0                 # sequences with a residue in the column
    n_sequences: int = 0
    #: The occupancy a position has to reach to be called transferable. None
    #: means no cut has been agreed: the occupancies are reported and ranked,
    #: and nothing is rejected on them. A number here is a scientific
    #: decision and belongs in data/parameters.csv before it is used.
    min_occupancy: float | None = None

    @property
    def occupancy(self) -> float:
        if not self.n_sequences:
            return 0.0
        return self.occupied / self.n_sequences

    @property
    def occupancy_ok(self) -> bool | None:
        """True, False, or None when no cut has been set."""
        if self.min_occupancy is None:
            return None
        return self.occupancy >= self.min_occupancy

    @property
    def removed_by(self) -> list[str]:
        return sorted(k for k, v in self.columns.items() if v is None)

    @property
    def changed_by(self) -> list[str]:
        return sorted(k for k, v in self.changed.items() if v)

    @property
    def usable(self) -> bool:
        return (self.occupancy_ok is not False
                and not self.removed_by and not self.changed_by)

    @property
    def verdict(self) -> str:
        # Occupancy first: it is the reason, the trimming is the symptom.
        if self.occupancy_ok is False:
            return (f"not transferable: a residue in only {self.occupied} of "
                    f"{self.n_sequences} sequences ({self.occupancy:.1%}), under "
                    f"the occupancy cut of {self.min_occupancy:.1%}")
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
                       label: str = "",
                       min_occupancy: float | None = None) -> PositionStability:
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
    occupied = sum(1 for p, _ in base.residues.values() if p)
    return PositionStability(enzyme_id, label or str(position), reference, position,
                             {"untrimmed": base.column, **cols},
                             {"untrimmed": base.reference_residue, **ref_aa},
                             changed, compared, notes,
                             occupied=occupied, n_sequences=len(base.residues),
                             min_occupancy=min_occupancy)
