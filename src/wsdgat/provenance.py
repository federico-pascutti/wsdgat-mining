"""Where each sequence came from.

Every sequence that enters the pipeline carries a provenance record, and it
survives every later step. This matters most at the clustering step: when
near-identical sequences are collapsed, the representative inherits the union
of its members' origins, so a cluster that contains both a marine isolate and
a desert-soil MAG is still recognisable as such afterwards. Collapsing
redundancy must not collapse the environmental signal, which is the point of
the search.
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field, fields
from datetime import date
from pathlib import Path

#: How the genome the sequence came from was obtained.
GENOME_TYPES = {
    "isolate",   # cultured organism
    "MAG",       # metagenome-assembled genome
    "SAG",       # single-amplified genome
    "unknown",
}

SOURCE_DBS = {"interpro", "uniprot", "refseq", "genbank", "gtdb", "mgnify", "img", "local"}

_ACCESSION_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.\-]{2,}$")


@dataclass
class Provenance:
    """Origin of one sequence."""

    accession: str
    source_db: str                      # one of SOURCE_DBS
    organism: str = ""
    taxid: str = ""
    lineage: str = ""                   # semicolon-separated, GTDB or NCBI
    strain: str = ""
    genome_type: str = "unknown"        # one of GENOME_TYPES
    assembly: str = ""                  # genome / assembly accession
    biome: str = ""                     # free text or ENVO term, when the source gives one
    source_url: str = ""
    motif: str = ""                     # the seven observed HHxxxDG positions, or ""
    retrieved: str = field(default_factory=lambda: date.today().isoformat())

    def __post_init__(self):
        if not _ACCESSION_RE.match(self.accession):
            raise ValueError(f"accession does not look like an accession: {self.accession!r}")
        if self.source_db not in SOURCE_DBS:
            raise ValueError(f"source_db must be one of {sorted(SOURCE_DBS)}, got {self.source_db!r}")
        if self.genome_type not in GENOME_TYPES:
            raise ValueError(f"genome_type must be one of {sorted(GENOME_TYPES)}, got {self.genome_type!r}")

    # ---------------------------------------------------------------- labels
    @property
    def environmental(self) -> bool:
        """True when the genome was assembled from an environmental sample."""
        return self.genome_type in {"MAG", "SAG"}

    def tag(self) -> str:
        """Compact origin tag, for a FASTA header or a tree leaf."""
        parts = [self.source_db, self.genome_type]
        if self.biome:
            parts.append(self.biome.replace(" ", "_"))
        return "[" + "|".join(parts) + "]"

    def header(self) -> str:
        """FASTA header line, without the leading '>'."""
        bits = [self.accession]
        if self.organism:
            bits.append(self.organism + (f" {self.strain}" if self.strain else ""))
        bits.append(self.tag())
        return " ".join(bits)

    def leaf_label(self, max_organism: int = 28) -> str:
        """Short label for a phylogenetic tree leaf."""
        org = (self.organism or "unknown").replace(" ", "_")
        if len(org) > max_organism:
            org = org[:max_organism]
        suffix = "*" if self.environmental else ""
        return f"{self.accession}_{org}{suffix}"


FIELDNAMES = [f.name for f in fields(Provenance)]


def write_table(records: list[Provenance], path: str | Path) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDNAMES, delimiter="\t")
        w.writeheader()
        for r in records:
            w.writerow({k: getattr(r, k) for k in FIELDNAMES})


def read_table(path: str | Path) -> list[Provenance]:
    with open(path, newline="") as fh:
        return [Provenance(**{k: row.get(k, "") or "" for k in FIELDNAMES})
                for row in csv.DictReader(fh, delimiter="\t")]
