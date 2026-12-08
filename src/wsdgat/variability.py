"""How much each alignment column varies in the family, crudely and by clade.

The literature positions are a sample two laboratories chose. This module
asks the complementary question of the whole alignment: which columns vary
at all, and *how* they vary. It is one half of the pocket map; the other
half is which columns line the cavity, which only a structure can say.

Two things this module refuses to do, both of them the project's standing
rules in another place:

**A gap is not a state.** It is not a twenty-first residue and it never
enters the majority, the count of distinct residues or the entropy. A gap
says only that no residue of that sequence is aligned colinearly here. It
is counted apart, as `without_data`.

**An X is not a residue either.** An ambiguity code says a residue is
present but not which one, so it is read but unidentified: counted apart as
`ambiguous`, and excluded from the composition for the same reason a gap is
excluded from the occupancy.

**And related sequences are not independent observations.** A column that
changes between distant clades while sitting fixed inside each one is not
the same thing as a column that changes everywhere, and the crude count
cannot tell them apart: it is dominated by whichever clades happen to have
been sequenced most. So every column is also summarised over a partition of
the family into clades, and both numbers are reported side by side. Neither
replaces the other.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

GAP = "-"
#: The twenty amino acids. Anything else that is not a gap is an ambiguity
#: code (X, B, Z, J, U, O) and is counted as read but unidentified.
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")

#: Entropy is reported in bits. Base 2 is the convention of the sequence
#: logo literature (Schneider & Stephens 1990), so a column of two equally
#: frequent residues is 1.0 and the scale is comparable with anything else
#: published that way. It is a unit, not a threshold: changing it rescales
#: every value by a constant and reorders nothing.
ENTROPY_BASE = 2


#: Residue volumes in cubic angstrom, from Zamyatnin 1972 (Prog Biophys Mol
#: Biol 24:107-123), the values most often quoted for amino-acid volume.
VOLUME = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7,
    "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2,
    "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9,
    "Y": 193.6, "W": 227.8,
}

#: Volume classes, with the boundaries at the five widest gaps in the sorted
#: list of the twenty volumes above: 60.1|88.6, 116.1|138.4, 173.4|189.9 and
#: 193.6|227.8. Derived from the values, not chosen: the gaps are where the
#: twenty numbers actually separate. The spread reported as `volume_sd`
#: needs no boundary at all and is the measure to prefer; these classes
#: exist because an entropy needs discrete states.
VOLUME_CLASS = {
    "G": "diminuto",
    **{a: "chico" for a in "ASCDPNT"},
    **{a: "medio" for a in "EVQHMILKR"},
    **{a: "grande" for a in "FY"},
    "W": "enorme",
}

#: Side-chain character. A convention, in the spirit of Taylor 1986 (J Theor
#: Biol 119:205-218), and a partition because an entropy needs one: every
#: residue is in exactly one class. Four assignments are genuinely arguable
#: and are named here so that nobody has to guess what was done: **Y** is
#: aromatic and also polar, and is filed as aromatic; **H** is aromatic and
#: ionisable, and is filed as charged; **G** has no side chain to speak of
#: and is filed as hydrophobic along with the other non-polar residues;
#: **C** is filed as polar. Any of those four could defensibly go elsewhere,
#: which is a reason to read this entropy beside the identity one and not
#: instead of it.
CHARACTER_CLASS = {
    **{a: "hidrofobico" for a in "AVLIMPG"},
    **{a: "polar" for a in "STNQC"},
    **{a: "cargado" for a in "DEKRH"},
    **{a: "aromatico" for a in "FWY"},
}


@dataclass
class ColumnVariability:
    """One alignment column, counted two ways."""

    column: int                      # 1-based, as the alignment has it
    read: int = 0                    # sequences with an identified residue
    ambiguous: int = 0               # sequences with X or another code
    without_data: int = 0            # sequences with a gap: says nothing
    composition: Counter = field(default_factory=Counter)

    #: Per clade. `groups_informative` are the clades holding at least two
    #: read sequences, which is the arithmetic minimum for "they differ from
    #: each other"; a clade of one cannot show internal variation and
    #: counting it as fixed would inflate the result, so it is held apart.
    groups_evaluated: int = 0
    groups_informative: int = 0
    groups_singleton: int = 0
    groups_fixed: int = 0
    group_majorities: Counter = field(default_factory=Counter)

    @property
    def n_sequences(self) -> int:
        return self.read + self.ambiguous + self.without_data

    @property
    def occupancy(self) -> float:
        """Fraction of sequences the alignment has any residue for.

        Not a filter and never a reason to discard a column: the rest is
        `without_data`, which is missing data and not an absence.
        """
        n = self.n_sequences
        return (self.read + self.ambiguous) / n if n else 0.0

    @property
    def majority(self) -> str:
        return self.composition.most_common(1)[0][0] if self.composition else ""

    @property
    def majority_fraction(self) -> float:
        return self.composition.most_common(1)[0][1] / self.read if self.read else 0.0

    @property
    def n_distinct(self) -> int:
        return len(self.composition)

    @property
    def entropy(self) -> float:
        """Shannon entropy in bits over the identified residues only."""
        if not self.read:
            return 0.0
        h = 0.0
        for n in self.composition.values():
            p = n / self.read
            h -= p * math.log(p, ENTROPY_BASE)
        return h

    def _grouped_entropy(self, mapping: dict[str, str]) -> float:
        """Entropy in bits after collapsing the residues into classes.

        A pocket cares about the volume and the character of what lines it,
        not about which of the twenty it is. Our own evidence: AtfA and Ps1
        differ at four alcohol positions (M/F, I/L, V/I, L/F) and the
        C12/C16 ratio does not move -- high identity entropy, almost no
        change of volume.
        """
        if not self.read:
            return 0.0
        grouped: Counter = Counter()
        for aa, n in self.composition.items():
            grouped[mapping[aa]] += n
        h = 0.0
        for n in grouped.values():
            p = n / self.read
            h -= p * math.log(p, ENTROPY_BASE)
        return h

    @property
    def volume_entropy(self) -> float:
        """Entropy over the five volume classes."""
        return self._grouped_entropy(VOLUME_CLASS)

    @property
    def character_entropy(self) -> float:
        """Entropy over hydrophobic, polar, charged and aromatic."""
        return self._grouped_entropy(CHARACTER_CLASS)

    @property
    def volume_mean(self) -> float:
        """Mean residue volume among the identified residues, in A^3."""
        if not self.read:
            return 0.0
        return sum(VOLUME[a] * n for a, n in self.composition.items()) / self.read

    @property
    def volume_sd(self) -> float:
        """Spread of residue volume, in A^3.

        The measure to prefer over `volume_entropy`: it needs no class
        boundary, so there is no cut to justify. A column where every
        substitution is of similar size has a small spread however many
        different residues it shows.
        """
        if self.read < 2:
            return 0.0
        mu = self.volume_mean
        var = sum(n * (VOLUME[a] - mu) ** 2
                  for a, n in self.composition.items()) / self.read
        return math.sqrt(var)

    @property
    def volume_range(self) -> float:
        """Largest minus smallest volume observed, in A^3."""
        if not self.composition:
            return 0.0
        vols = [VOLUME[a] for a in self.composition]
        return max(vols) - min(vols)

    @property
    def n_clade_majorities(self) -> int:
        """How many clades differ from one another at this column.

        The number of distinct majority residues across clades. One means
        every clade agrees; more means the column changes between clades.
        """
        return len(self.group_majorities)

    @property
    def clade_entropy(self) -> float:
        """Entropy over the clade majorities, one vote per clade.

        Each clade counts once however many sequences it holds, so a column
        is not called variable merely because the most-sequenced clade is
        large.
        """
        total = sum(self.group_majorities.values())
        if not total:
            return 0.0
        h = 0.0
        for n in self.group_majorities.values():
            p = n / total
            h -= p * math.log(p, ENTROPY_BASE)
        return h

    @property
    def fraction_clades_fixed(self) -> float:
        """Of the clades that could show variation, how many do not.

        High with a high `n_clade_majorities` is the interesting case: the
        column is fixed inside each clade and different between them, which
        the crude composition cannot distinguish from a column that varies
        everywhere.
        """
        return (self.groups_fixed / self.groups_informative
                if self.groups_informative else 0.0)

    @property
    def varies_between_clades_only(self) -> bool:
        """Fixed within every clade that could show variation, yet not the
        same residue in all of them. Flagged, never used to discard."""
        return (self.n_clade_majorities > 1
                and self.groups_informative > 0
                and self.groups_fixed == self.groups_informative)


def index_fasta(path: str | Path) -> dict[str, int]:
    """Byte offset of every sequence's first line, so that a clade's
    sequences can be read without holding the whole alignment in memory."""
    index: dict[str, int] = {}
    with open(path, "rb") as fh:
        offset = 0
        for line in fh:
            if line.startswith(b">"):
                name = line[1:].split()[0].decode()
                if name in index:
                    raise ValueError(f"{path}: {name} appears twice")
                index[name] = offset + len(line)
            offset += len(line)
    return index


def read_at(fh, offset: int) -> str:
    """The sequence whose body starts at `offset`."""
    fh.seek(offset)
    out = []
    for line in fh:
        if line.startswith(">"):
            break
        out.append(line.strip())
    return "".join(out)


def variability(alignment: str | Path,
                groups: dict[str, list[str]] | None = None,
                width: int | None = None) -> list[ColumnVariability]:
    """Per-column variability, crude and by clade.

    `groups` maps a clade name to its sequence names and must be a
    partition: every sequence in exactly one clade. Overlapping clades
    would count the same sequence several times and make the clade
    numbers meaningless, so the partition is checked, not assumed.
    """
    index = index_fasta(alignment)
    if groups is None:
        groups = {"all": list(index)}
    seen: dict[str, str] = {}
    for name, members in groups.items():
        for m in members:
            if m in seen:
                raise ValueError(
                    f"{m} is in both {seen[m]} and {name}: the clades must be "
                    f"a partition, or a sequence votes more than once")
            seen[m] = name
    missing = set(seen) - set(index)
    if missing:
        raise ValueError(f"{len(missing)} sequences are in a clade but not in "
                         f"the alignment, first few {sorted(missing)[:5]}")

    if width is None:
        with open(alignment) as fh:
            width = len(read_at(fh, next(iter(index.values()))))
    cols = [ColumnVariability(column=i + 1) for i in range(width)]

    with open(alignment) as fh:
        for members in groups.values():
            local: list[Counter] = [Counter() for _ in range(width)]
            for name in members:
                seq = read_at(fh, index[name])
                if len(seq) != width:
                    raise ValueError(
                        f"{name} is {len(seq)} columns, not {width}: the "
                        f"alignment is not rectangular")
                for i, aa in enumerate(seq):
                    c = cols[i]
                    if aa == GAP:
                        c.without_data += 1
                    elif aa in AMINO_ACIDS:
                        c.read += 1
                        c.composition[aa] += 1
                        local[i][aa] += 1
                    else:
                        c.ambiguous += 1
            for i, counts in enumerate(local):
                n = sum(counts.values())
                if not n:
                    continue
                c = cols[i]
                c.groups_evaluated += 1
                c.group_majorities[counts.most_common(1)[0][0]] += 1
                if n == 1:
                    c.groups_singleton += 1
                else:
                    c.groups_informative += 1
                    if len(counts) == 1:
                        c.groups_fixed += 1
    return cols


def read_partition(path: str | Path,
                   sequence_column: str = "sequence",
                   group_column: str = "nearest_subclade") -> dict[str, list[str]]:
    """Clades from the extrapolation table, which already says, for every
    sequence, the smallest sub-clade holding it together with a
    characterized enzyme. Keyed on the smallest one, the clades are
    disjoint by construction: a sequence has exactly one smallest."""
    import csv

    groups: dict[str, list[str]] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            name = row[group_column].strip()
            if not name:
                continue
            groups.setdefault(name, []).append(row[sequence_column])
    return groups
