"""The HHxxxDG catalytic motif: observed and recorded, never used to filter.

Most characterized members carry this motif, and mutating either histidine or
the aspartate costs most or all activity in the scaffolds where it was tested
(villa2014, petronikolou2018, stoveken2009). That is a statement about those
scaffolds: the histidine that is essential in AtfA is a glutamine in Tgs3,
which has DGAT activity anyway. It is not universal, and it does
not decide membership of the family: PF03007 does, and the download is already
filtered on it.

Röttig & Steinbüchel 2013 (MMBR 77:277-321, Table 1) is the reason the motif
cannot be a filter. They report that Tgs3 (Rv3234c, NP_217751, 271 aa) has the
second histidine replaced by glutamine, and that Tgs3 is one of 4 of 15
homologues with significant DGAT *and* WS activity; the motif is modified in
3 of those 15. A criterion that rejects one in five characterized enzymes is
describing the sample it was drawn from, not the family.

So `find_motif` reports what it found and where, `screen` records it without
acting on it, and the motif travels as a column of the provenance table.
Aligned (MAFFT L-INS-i) against AtfA and Ma1, the equivalent positions hold:

    AtfA     132  HHAMVDG
    Ma1      135  HHSLVDG
    Tgs3     137  HQALING   second H -> Q, D -> N   (dgat_activity: yes)
    Sco1280  138  DHTFQDG   first H -> D
"""
from __future__ import annotations

import re
from dataclasses import dataclass

#: Canonical motif: two histidines, three arbitrary residues, aspartate, glycine.
CANONICAL = re.compile(r"HH[A-Z]{3}DG")

#: Relaxed: lets the second histidine be a glutamine, which is what Tgs3 has
#: (rottig2013, Table 1). Nothing else is relaxed. Earlier versions of this
#: pattern also allowed N or Y there and [GASC] for the glycine; those were
#: guesses with no enzyme behind them and have been removed.
RELAXED = re.compile(r"H[HQ][A-Z]{3}DG")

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
           max_ambiguity: float = 0.02, relaxed_motif: bool = True,
           characterized: bool = False) -> ScreenResult:
    """Decide whether one sequence belongs in the main set, and say why not.

    The default length window spans the characterized family: the shortest
    characterized member is Tgs3 at 271 aa and the longest is PhWS1 at 521 aa
    (see data/characterized/enzymes.csv). Widen it when searching for divergent
    members; a hit outside the window is not wrong, only unusual.

    The motif is reported in the result and never screened on; see the module
    docstring. Length and ambiguity are the only criteria.

    `characterized=True` marks a sequence from the curated set. It is never
    dropped: the criteria are built from what is typical of the family, and a
    characterized enzyme that fails one is evidence against the criterion, not
    against the enzyme. It passes, and the reason records what it failed.
    """
    r = _screen(accession, sequence, min_length=min_length, max_length=max_length,
                max_ambiguity=max_ambiguity, relaxed_motif=relaxed_motif)
    if characterized and not r.passed:
        r.passed, r.reason = True, KEPT_CHARACTERIZED + r.reason
    return r


def _screen(accession: str, sequence: str, *, min_length: int, max_length: int,
            max_ambiguity: float, relaxed_motif: bool) -> ScreenResult:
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
    return ScreenResult(accession, n, motif, amb, True, "")


def motif_text(sequence: str, relaxed: bool = True) -> str:
    """The seven observed positions, or "" when neither pattern matches.

    This is what goes in the `motif` column of the provenance table: the
    residues themselves, so that a later analysis can group on them instead of
    trusting a pattern written before the family was understood.
    """
    hits = find_motif(sequence, relaxed=relaxed)
    return hits[0].matched if hits else ""


def motif_class(motif: str) -> str:
    """Coarse grouping of a motif string, for counting: "HH", "HQ", "other"
    or "none"."""
    if not motif:
        return "none"
    return motif[:2] if motif[:2] in {"HH", "HQ"} else "other"
