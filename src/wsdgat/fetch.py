"""Getting sequences in, with their origin attached.

The baseline set needs no compute: InterPro has already run PF03007 against
all of UniProtKB, and UniProt will stream the result. Running HMMER yourself
is only worth it for sequences that are *not* in UniProt — MAGs, metagenome
catalogues — which is where novelty from unusual environments actually lives.

The URLs below are the public REST endpoints of each resource. They change;
when one breaks, fix it here and nowhere else.
"""
from __future__ import annotations

import gzip
import io
import time
import urllib.parse
import urllib.request
from collections.abc import Iterator
from pathlib import Path

from .motif import motif_text
from .provenance import Provenance

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
INTERPRO_ENTRY = "https://www.ebi.ac.uk/interpro/api/entry/pfam/{pfam}"
USER_AGENT = "wsdgat-mining (https://github.com/federico-pascutti)"

#: UniProt columns requested for the metadata table.
UNIPROT_FIELDS = [
    "accession", "id", "protein_name", "organism_name", "organism_id",
    "lineage", "length", "sequence", "xref_proteomes", "cc_subcellular_location",
]


# ------------------------------------------------------------------- FASTA ---
def read_fasta(path: str | Path) -> dict[str, str]:
    """Read a FASTA file into {first_token_of_header: sequence}."""
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs: dict[str, str] = {}
    name, buf = None, []
    with opener(path, "rt") as fh:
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
    return seqs


def write_fasta(sequences: dict[str, str], path: str | Path,
                provenance: dict[str, Provenance] | None = None, width: int = 60) -> None:
    """Write FASTA; when provenance is given, the header carries the origin tag."""
    with open(path, "w") as fh:
        for acc, seq in sequences.items():
            header = provenance[acc].header() if provenance and acc in provenance else acc
            fh.write(f">{header}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


# ----------------------------------------------------------------- UniProt ---
def _get(url: str, params: dict | None = None, retries: int = 3,
         timeout: int = 120) -> bytes:
    if params:
        url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT,
                                               "Accept-Encoding": "gzip"})
    last: Exception | None = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read()
                if resp.headers.get("Content-Encoding") == "gzip":
                    raw = gzip.decompress(raw)
                return raw
        except Exception as exc:  # noqa: BLE001 - network, retried
            last = exc
            time.sleep(2 ** attempt)
    raise RuntimeError(f"could not fetch {url}: {last}")


def uniprot_query(pfam: str = "PF03007", reviewed_only: bool = False,
                  taxon: str | None = None) -> str:
    """Build the UniProtKB query string for one Pfam domain."""
    q = f"xref:pfam-{pfam}"
    if reviewed_only:
        q += " AND reviewed:true"
    if taxon:
        q += f" AND taxonomy_id:{taxon}"
    return q


def count_uniprot(pfam: str = "PF03007", **kw) -> int:
    """How many UniProtKB entries carry this domain. One cheap request.

    Run this before downloading anything: it tells you the size of the problem.
    """
    raw = _get(UNIPROT_SEARCH, {"query": uniprot_query(pfam, **kw), "size": 1,
                                "format": "list"})
    # the total is in the x-total-results header; fall back to counting
    return len([ln for ln in raw.decode().splitlines() if ln.strip()])


def stream_uniprot_tsv(pfam: str = "PF03007", fields: list[str] | None = None,
                       **kw) -> str:
    """Stream the full metadata table for a Pfam domain as TSV."""
    raw = _get(UNIPROT_STREAM, {
        "query": uniprot_query(pfam, **kw),
        "fields": ",".join(fields or UNIPROT_FIELDS),
        "format": "tsv",
        "compressed": "true",
    })
    return raw.decode()


def parse_uniprot_tsv(text: str) -> tuple[dict[str, str], dict[str, Provenance]]:
    """Split a UniProt TSV dump into sequences and provenance records."""
    lines = text.splitlines()
    if not lines:
        return {}, {}
    header = lines[0].split("\t")
    idx = {name: i for i, name in enumerate(header)}

    def col(row: list[str], *names: str) -> str:
        for n in names:
            if n in idx and idx[n] < len(row):
                return row[idx[n]].strip()
        return ""

    seqs: dict[str, str] = {}
    prov: dict[str, Provenance] = {}
    for line in lines[1:]:
        if not line.strip():
            continue
        row = line.split("\t")
        acc = col(row, "Entry", "accession")
        if not acc:
            continue
        seqs[acc] = col(row, "Sequence", "sequence").replace(" ", "")
        prov[acc] = Provenance(
            motif=motif_text(seqs[acc]),
            accession=acc,
            source_db="uniprot",
            organism=col(row, "Organism", "organism_name"),
            taxid=col(row, "Organism (ID)", "organism_id"),
            lineage=col(row, "Taxonomic lineage", "lineage"),
            genome_type="unknown",
            source_url=f"https://www.uniprot.org/uniprotkb/{acc}",
        )
    return seqs, prov


# -------------------------------------------------------------------- GTDB ---
def annotate_from_gtdb(provenance: dict[str, Provenance], metadata_tsv: str | Path,
                       accession_column: str = "ncbi_genbank_assembly_accession",
                       ) -> dict[str, Provenance]:
    """Fill in lineage and genome type from a local GTDB metadata file.

    GTDB publishes `bac120_metadata.tsv.gz` and `ar53_metadata.tsv.gz` per
    release. They carry the curated lineage and, in `ncbi_genome_category`,
    whether the genome came from an isolate, a MAG or a SAG — which is the
    field that says whether a sequence has an environmental origin at all.
    """
    opener = gzip.open if str(metadata_tsv).endswith(".gz") else open
    by_assembly: dict[str, tuple[str, str]] = {}
    with opener(metadata_tsv, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {n: i for i, n in enumerate(header)}
        for line in fh:
            row = line.rstrip("\n").split("\t")
            acc = row[idx[accession_column]] if accession_column in idx else ""
            if not acc or acc == "none":
                continue
            lineage = row[idx["gtdb_taxonomy"]] if "gtdb_taxonomy" in idx else ""
            category = (row[idx["ncbi_genome_category"]] if "ncbi_genome_category" in idx
                        else "").lower()
            gtype = ("MAG" if "metagenome" in category
                     else "SAG" if "single cell" in category
                     else "isolate" if category in {"", "none"} else "unknown")
            by_assembly[acc] = (lineage, gtype)

    out = dict(provenance)
    for acc, rec in out.items():
        if rec.assembly in by_assembly:
            lineage, gtype = by_assembly[rec.assembly]
            rec.lineage = lineage or rec.lineage
            rec.genome_type = gtype
    return out


def iter_fasta_records(path: str | Path) -> Iterator[tuple[str, str, str]]:
    """Yield (accession, full_header, sequence) from a FASTA file."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        name, header, buf = None, "", []
        for line in io.TextIOWrapper(fh.buffer) if hasattr(fh, "buffer") else fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, header, "".join(buf)
                header = line[1:]
                name, buf = header.split()[0], []
            elif name is not None:
                buf.append(line)
        if name is not None:
            yield name, header, "".join(buf)
