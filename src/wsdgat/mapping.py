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
        residues[sid] = (0, "-") if aa in GAPS else (ungapped_index(seq)[col], aa.upper())
    return MappedPosition(reference, position, alignment[reference][col].upper(),
                          col, residues)
