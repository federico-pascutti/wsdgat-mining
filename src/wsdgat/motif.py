"""The HHxxxDG catalytic motif.

Every functional member of the family carries this motif, and mutating either
histidine or the aspartate abolishes activity (villa2014, petronikolou2018).
A PF03007 hit without it is a fragment, a pseudogene, a misannotation, or a
genuinely divergent protein worth looking at on its own — in every case it
should not sit in the main set unexamined.

The motif is reported, never silently used to discard: `find_motif` returns
what it found and where, and filtering is a separate, explicit step.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

#: Canonical motif: two histidines, three arbitrary residues, aspartate, glycine.
CANONICAL = re.compile(r"HH[A-Z]{3}DG")

#: Relaxed: the second position of the HH pair and the G are the ones that vary
#: in annotated members; the first H and the D are the catalytically essential
#: pair. Use this to find candidates the canonical pattern misses.
RELAXED = re.compile(r"H[HNQY][A-Z]{3}D[GASC]")

AMBIGUOUS = set("XBZJUO*")


@dataclass
class MotifHit:
    start: int          # 0-based position of the first H
    matched: str        # the seven residues actually found
    pattern: str        # "canonical" or "relaxed"

    @property
    def catalytic_his(self) -> int:
        """1-based position of the first histidine, the numbering papers use."""
        return self.start + 1

    @property
    def catalytic_asp(self) -> int:
        """1-based position of the aspartate."""
        return self.start + 6


def find_motif(sequence: str, relaxed: bool = True) -> list[MotifHit]:
    """All motif occurrences, canonical first.

    Returns an empty list when there is none. More than one hit is possible and
    is itself informative: it usually means a fused or duplicated domain.
    """
    seq = sequence.upper()
    hits = [MotifHit(m.start(), m.group(), "canonical") for m in CANONICAL.finditer(seq)]
    if relaxed:
        taken = {h.start for h in hits}
        hits += [MotifHit(m.start(), m.group(), "relaxed")
                 for m in RELAXED.finditer(seq) if m.start() not in taken]
    return sorted(hits, key=lambda h: (h.pattern != "canonical", h.start))


def ambiguity_fraction(sequence: str) -> float:
    """Fraction of residues that are X or another ambiguity code.

    Metagenome-derived sequences carry these; a high fraction means the
    sequence cannot be trusted for alignment or for residue-level analysis.
    """
    if not sequence:
        return 1.0
    return sum(c in AMBIGUOUS for c in sequence.upper()) / len(sequence)


@dataclass
class ScreenResult:
    accession: str
    length: int
    motif: MotifHit | None
    ambiguity: float
    passed: bool
    reason: str


def screen(accession: str, sequence: str, *, min_length: int = 250, max_length: int = 700,
           max_ambiguity: float = 0.02, require_motif: bool = True,
           relaxed_motif: bool = True) -> ScreenResult:
    """Decide whether one sequence belongs in the main set, and say why not.

    The default length window spans the characterized family: the shortest
    characterized member is Tgs3 at 271 aa and the longest is PhWS1 at 521 aa
    (see data/characterized/enzymes.csv). Widen it when searching for divergent
    members; a hit outside the window is not wrong, only unusual.
    """
    seq = sequence.strip().replace("*", "")
    n = len(seq)
    hits = find_motif(seq, relaxed=relaxed_motif)
    amb = ambiguity_fraction(seq)
    motif = hits[0] if hits else None

    if n < min_length:
        return ScreenResult(accession, n, motif, amb, False, f"shorter than {min_length} aa")
    if n > max_length:
        return ScreenResult(accession, n, motif, amb, False, f"longer than {max_length} aa")
    if amb > max_ambiguity:
        return ScreenResult(accession, n, motif, amb, False,
                            f"ambiguous residues {amb:.1%} above {max_ambiguity:.1%}")
    if require_motif and motif is None:
        return ScreenResult(accession, n, motif, amb, False, "no HHxxxDG motif")
    return ScreenResult(accession, n, motif, amb, True, "")
