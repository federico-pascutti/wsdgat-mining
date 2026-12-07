"""Collapse redundancy without losing where the sequences came from.

Public databases are dominated by repeatedly sequenced organisms, so a search
that spans everything returns the same protein thousands of times. Clustering
at a high identity threshold removes those copies and leaves one representative
per group.

Two rules make this safe:

1. **Identity and coverage, not identity alone.** A 300-aa fragment contained
   inside a 460-aa protein is 100% identical over its own length. Requiring
   coverage of the representative keeps genuine short paralogs, such as Tgs3
   (271 aa), from being absorbed into a longer neighbour.

2. **The representative inherits the union of its members' provenance.** If a
   cluster holds an isolate genome and three MAGs from different biomes, the
   representative records all of it. Otherwise deduplication would quietly
   delete the environmental diversity the search exists to find.

`mmseqs2` is used when it is on PATH. The pure-Python fallback has no
dependencies and is exact enough at high thresholds, but it is O(n x clusters)
and is meant for test-sized inputs, not for a database-wide run.
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from difflib import SequenceMatcher
from pathlib import Path

from .provenance import Provenance


@dataclass
class Cluster:
    representative: str                       # accession
    members: list[str] = field(default_factory=list)
    identity_threshold: float = 0.99

    @property
    def size(self) -> int:
        return len(self.members)


@dataclass
class ClusterSummary:
    """A cluster plus the provenance pooled across its members."""

    representative: str
    size: int
    members: list[str]
    source_dbs: list[str]
    genome_types: list[str]
    biomes: list[str]
    organisms: list[str]
    n_environmental: int

    @property
    def spans_environments(self) -> bool:
        """True when the cluster pools sequences from more than one biome."""
        return len([b for b in self.biomes if b]) > 1


# --------------------------------------------------------------- identity ---
def identity(a: str, b: str) -> float:
    """Matching residues divided by the length of the shorter sequence.

    Computed from the matching blocks of `difflib.SequenceMatcher`, which is an
    approximation of a proper alignment. It is accurate for near-identical
    sequences, which is the only regime this function is used in; below about
    90% identity the value drifts and mmseqs2 should be used instead.
    """
    if not a or not b:
        return 0.0
    matched = sum(block.size for block in SequenceMatcher(None, a, b, autojunk=False)
                  .get_matching_blocks())
    return matched / min(len(a), len(b))


def _kmers(seq: str, k: int = 8) -> set[str]:
    return {seq[i:i + k] for i in range(len(seq) - k + 1)}


def _containment(ka: set[str], kb: set[str]) -> float:
    if not ka or not kb:
        return 0.0
    return len(ka & kb) / min(len(ka), len(kb))


# -------------------------------------------------------------- clustering ---
def cluster_python(sequences: dict[str, str], *, min_identity: float = 0.99,
                   min_coverage: float = 0.80) -> list[Cluster]:
    """Greedy clustering, longest sequence first (the CD-HIT strategy)."""
    order = sorted(sequences, key=lambda a: (-len(sequences[a]), a))
    reps: list[tuple[str, set[str]]] = []
    clusters: dict[str, Cluster] = {}

    for acc in order:
        seq = sequences[acc]
        km = _kmers(seq)
        placed = False
        for rep_acc, rep_km in reps:
            rep_seq = sequences[rep_acc]
            # coverage guard: the shorter sequence must cover enough of the longer
            if min(len(seq), len(rep_seq)) / max(len(seq), len(rep_seq)) < min_coverage:
                continue
            # cheap prefilter before the expensive comparison
            if _containment(km, rep_km) < min_identity * 0.5:
                continue
            if identity(seq, rep_seq) >= min_identity:
                clusters[rep_acc].members.append(acc)
                placed = True
                break
        if not placed:
            reps.append((acc, km))
            clusters[acc] = Cluster(acc, [acc], min_identity)

    return [clusters[a] for a, _ in reps]


def cluster_mmseqs(sequences: dict[str, str], *, min_identity: float = 0.99,
                   min_coverage: float = 0.80, threads: int = 0) -> list[Cluster]:
    """Cluster with `mmseqs easy-cluster`. Requires mmseqs2 on PATH."""
    exe = shutil.which("mmseqs")
    if exe is None:
        raise RuntimeError("mmseqs not found on PATH")
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        fa = tmp / "in.fasta"
        fa.write_text("".join(f">{a}\n{s}\n" for a, s in sequences.items()))
        cmd = [exe, "easy-cluster", str(fa), str(tmp / "out"), str(tmp / "scratch"),
               "--min-seq-id", str(min_identity), "-c", str(min_coverage),
               "--cov-mode", "0"]
        if threads:
            cmd += ["--threads", str(threads)]
        subprocess.run(cmd, check=True, capture_output=True)
        groups: dict[str, list[str]] = {}
        for line in (tmp / "out_cluster.tsv").read_text().splitlines():
            rep, member = line.split("\t")[:2]
            groups.setdefault(rep, []).append(member)
    return [Cluster(rep, members, min_identity) for rep, members in groups.items()]


def cluster_sequences(sequences: dict[str, str], *, min_identity: float = 0.99,
                      min_coverage: float = 0.80, backend: str = "auto",
                      threads: int = 0) -> list[Cluster]:
    """Cluster, choosing a backend. `backend` is "auto", "mmseqs" or "python"."""
    if backend == "python":
        return cluster_python(sequences, min_identity=min_identity, min_coverage=min_coverage)
    if backend == "mmseqs":
        return cluster_mmseqs(sequences, min_identity=min_identity,
                              min_coverage=min_coverage, threads=threads)
    if backend != "auto":
        raise ValueError(f"backend must be auto, mmseqs or python; got {backend!r}")
    if shutil.which("mmseqs"):
        return cluster_mmseqs(sequences, min_identity=min_identity,
                              min_coverage=min_coverage, threads=threads)
    return cluster_python(sequences, min_identity=min_identity, min_coverage=min_coverage)


def prefer_representatives(clusters: list[Cluster], preferred: set[str] | dict[str, str]
                           ) -> list[Cluster]:
    """Make every characterized enzyme in a cluster a representative.

    Characterized enzymes must never be collapsed away. A reference protein
    that ends up as an ordinary member of a cluster disappears from the
    representative set, and with it the anchor for mapping residue positions
    and for locating known enzymes in the tree. Clustering decides what is
    redundant; it does not get to decide which copy survives.

    `preferred` is either a set of accessions or a mapping accession ->
    enzyme_id (`CuratedData.enzyme_by_accession()`). With the mapping, two
    accessions of the same enzyme count once; with a set, each accession is
    its own enzyme.

    A cluster holding one characterized enzyme keeps its membership and gets
    that enzyme as representative. A cluster holding several distinct ones is
    split: the first, in sorted order, represents the cluster and keeps every
    other member; each further enzyme becomes a single-member cluster of its
    own. This is not hypothetical: Ma1 (A1TX06) and MhWS1 (A3RE50) differ at
    2 of 455 residues and share a cluster at 99 % identity, and keeping only
    one dropped the enzyme with the crystal structure and 24 of the 25
    curated mutants.
    """
    enzyme_of = preferred if isinstance(preferred, dict) else {a: a for a in preferred}
    out = []
    for c in clusters:
        by_enzyme: dict[str, list[str]] = {}
        for acc in sorted(set(c.members) & enzyme_of.keys()):
            by_enzyme.setdefault(enzyme_of[acc], []).append(acc)
        if not by_enzyme:
            out.append(Cluster(c.representative, list(c.members), c.identity_threshold))
            continue
        # one accession per enzyme; an enzyme that already represents keeps it
        chosen = sorted(c.representative if c.representative in accs else accs[0]
                        for accs in by_enzyme.values())
        primary = c.representative if c.representative in chosen else chosen[0]
        extras = [a for a in chosen if a != primary]
        out.append(Cluster(primary, [m for m in c.members if m not in extras],
                           c.identity_threshold))
        out.extend(Cluster(a, [a], c.identity_threshold) for a in extras)
    return out


# -------------------------------------------------------------- provenance ---
def summarize(clusters: list[Cluster],
              provenance: dict[str, Provenance]) -> list[ClusterSummary]:
    """Pool each cluster's provenance onto its representative."""
    out = []
    for c in clusters:
        recs = [provenance[m] for m in c.members if m in provenance]
        uniq = lambda vals: sorted({v for v in vals if v})  # noqa: E731
        out.append(ClusterSummary(
            representative=c.representative,
            size=c.size,
            members=sorted(c.members),
            source_dbs=uniq(r.source_db for r in recs),
            genome_types=uniq(r.genome_type for r in recs),
            biomes=uniq(r.biome for r in recs),
            organisms=uniq(r.organism for r in recs),
            n_environmental=sum(r.environmental for r in recs),
        ))
    return sorted(out, key=lambda s: (-s.size, s.representative))
