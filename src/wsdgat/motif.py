"""The HHxxxDG catalytic motif.

Most characterized members carry this motif, and mutating either histidine or
the aspartate abolishes activity (villa2014, petronikolou2018). It is not
universal. Two enzymes with demonstrated DGAT activity lack it; aligned
(MAFFT L-INS-i) against AtfA and Ma1, the equivalent positions hold:

    AtfA     132  HHAMVDG
    Ma1      135  HHSLVDG
    Tgs3     137  HQALING   second H -> Q, D -> N   (dgat_activity: yes)
    Sco1280  138  DHTFQDG   first H -> D            (dgat_activity: weak)

Tgs3 escapes even the relaxed pattern below, because of the D -> N. A PF03007
hit without the motif is therefore a fragment, a pseudogene, a misannotation,
or a divergent protein that may still be active. It does not belong in the
main set unexamined, and a characterized enzyme is kept whatever it fails
(`screen(..., characterized=True)`).

The motif is reported, never silently used to discard: `find_motif` returns
what it found and where, and filtering is a separate, explicit step.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

#: Canonical motif: two histidines, three arbitrary residues, aspartate, glycine.
CANONICAL = re.compile(r"HH[A-Z]{3}DG")

#: Relaxed: lets the second position of the HH pair and the G vary, keeping
#: the first H and the D. Use this to find candidates the canonical pattern
#: misses. It does not catch every active enzyme: Sco1280 has lost the first H
#: and Tgs3 the D (see the module docstring).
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


#: Prefix of the reason recorded for a characterized enzyme that failed a
#: criterion and was kept anyway.
KEPT_CHARACTERIZED = "characterized enzyme, kept despite: "


def screen(accession: str, sequence: str, *, min_length: int = 250, max_length: int = 700,
           max_ambiguity: float = 0.02, require_motif: bool = True,
           relaxed_motif: bool = True, characterized: bool = False) -> ScreenResult:
    """Decide whether one sequence belongs in the main set, and say why not.

    The default length window spans the characterized family: the shortest
    characterized member is Tgs3 at 271 aa and the longest is PhWS1 at 521 aa
    (see data/characterized/enzymes.csv). Widen it when searching for divergent
    members; a hit outside the window is not wrong, only unusual.

    `characterized=True` marks a sequence from the curated set. It is never
    dropped: the criteria are built from what is typical of the family, and a
    characterized enzyme that fails one is evidence against the criterion, not
    against the enzyme. It passes, and the reason records what it failed.
    """
    r = _screen(accession, sequence, min_length=min_length, max_length=max_length,
                max_ambiguity=max_ambiguity, require_motif=require_motif,
                relaxed_motif=relaxed_motif)
    if characterized and not r.passed:
        r.passed, r.reason = True, KEPT_CHARACTERIZED + r.reason
    return r


def _screen(accession: str, sequence: str, *, min_length: int, max_length: int,
            max_ambiguity: float, require_motif: bool, relaxed_motif: bool) -> ScreenResult:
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
