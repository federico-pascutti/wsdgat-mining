"""Load and validate the curated set of characterized enzymes.

The tables in data/characterized are edited by hand, so they are checked by
code. A typo in an accession or an activity label would propagate silently
into every downstream analysis.
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path

ACTIVITY_VALUES = {"yes", "weak", "no", "uncertain", "unknown", "nd", ""}
#: UniProtKB accession, both the 6- and the 10-character forms.
#: What the `doi` column says for a manuscript that is not published yet.
#: It is not an empty cell: an empty cell would mean nobody looked.
UNPUBLISHED = "manuscrito_inedito"

UNIPROT_RE = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$")
#: GenBank / RefSeq protein accession.
NCBI_RE = re.compile(r"^[A-Z]{2,3}_?[0-9]{5,9}(\.[0-9]+)?$")
LOCUS_RE = re.compile(r"^[A-Za-z][A-Za-z0-9]*_[0-9]+$")
PFAM_RE = re.compile(r"^PF[0-9]{5}$")

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "characterized"


def _split(value: str) -> list[str]:
    return [v.strip() for v in (value or "").split(";") if v.strip()]


def cited_sources(row: dict) -> list[str]:
    """The sources a curated row cites, as a LIST and never as one value.

    A construct can be reported by more than one paper, and a column that
    holds one source forces a choice between them that deletes a fact.
    Measured, paper by paper, on 2026-12-09: Mancipe's plasmid table credits
    Barney for pWEMBa1-A360F/-A360I/-A360V with "see reference 27, 28", while
    Petronikolou reported G25V and A144F before Mancipe, whose plasmid table
    carries them without crediting him. Both ends of that are the datum.

    So the rule here is the one `accessions()` already applies to an enzyme's
    names: read every value, never one column, and never infer provenance from
    the absence of a marker -- "no suffix means it is Mancipe's" is false in
    both directions in that same table.
    """
    return _split(row.get("source_id", ""))


@dataclass
class CuratedData:
    sources: list[dict]
    enzymes: list[dict]
    activities: list[dict]
    mutations: list[dict]
    #: Substrate profiles: several values per variant, one row per substrate.
    #: A magnitude in `mutations` is one number; a profile is a distribution,
    #: and a mutant whose whole effect is a shift in shape has no single
    #: number to put there. Rows carry their own `provenance`, which is
    #: `leido_de_figura` when a person read the value off a published plot,
    #: and `verified_against_text`, which says whether anyone checked it
    #: against the paper's prose.
    profiles: list[dict] = field(default_factory=list)
    #: Positions a PAPER singled out from a computational conservation
    #: analysis and that nobody mutated or assayed -- Galvan et al.'s ten
    #: rvET positions. They are NOT in cavities.csv, because that table
    #: records cavity membership and these rows claim none: the four in
    #: enzyme 144528's numbering have no solved structure at all, and
    #: whether the six AbWSD1 ones line a cavity is something this project
    #: MEASURED afterwards and is not what the paper asserts.
    conservation: list[dict] = field(default_factory=list)

    @property
    def n_proteins(self) -> int:
        return len({r["enzyme_id"] for r in self.enzymes})

    def accessions(self, enzyme_id: str | None = None) -> set[str]:
        """Every accession a characterized enzyme is known by.

        A UniProt download names sequences by UniProt accession, an NCBI one
        by RefSeq or GenBank accession, and the literature uses whichever was
        current when the paper was written. Anything that has to recognise a
        characterized enzyme in a FASTA file must match against all of them.
        """
        out: set[str] = set()
        for r in self.enzymes:
            if enzyme_id and r["enzyme_id"] != enzyme_id:
                continue
            out |= {a for a in ([r["uniprot"], r["ncbi_accession"]]
                                + _split(r["other_accessions"])) if a}
            out |= {a.split(".")[0] for a in [r["ncbi_accession"]] if a}
        return out

    def enzyme_by_accession(self) -> dict[str, str]:
        """accession -> enzyme_id, for every accession form."""
        out: dict[str, str] = {}
        for r in self.enzymes:
            for a in self.accessions(r["enzyme_id"]):
                out[a] = r["enzyme_id"]
        return out


#: Provenance of every parameter of the pipeline; see data/parameters.csv.
PARAMETERS = DATA_DIR.parent / "parameters.csv"

PROVENANCE_VALUES = {"usuario", "literatura", "default_de_la_herramienta",
                     "derivado_de_los_datos", "SIN_JUSTIFICAR"}


def load_parameters(path: str | Path | None = None) -> list[dict]:
    """The parameter table: one row per number the pipeline depends on.

    A parameter with no recorded provenance is a result that cannot be
    defended, so the table is allowed to say SIN_JUSTIFICAR and not allowed to
    be silent. A test checks that every default in the code appears here.
    """
    return _read(Path(path) if path else PARAMETERS)


def _read(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def load(data_dir: str | Path | None = None) -> CuratedData:
    d = Path(data_dir) if data_dir else DATA_DIR
    return CuratedData(
        sources=_read(d / "sources.csv"),
        enzymes=_read(d / "enzymes.csv"),
        activities=_read(d / "activities.csv"),
        mutations=_read(d / "mutations.csv"),
        profiles=_read(p) if (p := d / "substrate_profiles.csv").exists() else [],
        conservation=(_read(c) if (c := d / "conservation_positions.csv").exists()
                      else []),
    )


def validate(data: CuratedData) -> list[str]:
    """Return a list of problems; empty means the tables are consistent."""
    problems: list[str] = []
    source_ids = {r["source_id"] for r in data.sources}
    enzyme_ids = {r["enzyme_id"] for r in data.enzymes}

    for r in data.sources:
        doi = (r.get("doi") or "").strip()
        if not doi:
            problems.append(f"sources: {r['source_id']} has no DOI")
        elif doi == UNPUBLISHED:
            # An unpublished manuscript HAS no DOI, and that is a fact about
            # it rather than a hole in the table. A requirement that forces
            # an identifier to be invented is worse than one that admits
            # "there is none, and here is how to identify it anyway" -- so
            # the exemption is paid for with a sha256 of the exact file the
            # rows were read from, which answers "which version" without a
            # DOI. The day it is published, the hash is replaced by the real
            # DOI and this branch stops applying to it.
            missing = [k for k in ("file_sha256", "file_name", "file_date")
                       if not (r.get(k) or "").strip()]
            if missing:
                problems.append(
                    f"sources: {r['source_id']} is {UNPUBLISHED} and so is "
                    f"exempt from the DOI, but then it MUST be identifiable "
                    f"some other way and it is missing {', '.join(missing)}")
            elif len((r.get("file_sha256") or "").strip()) != 64:
                problems.append(
                    f"sources: {r['source_id']} has a file_sha256 that is "
                    f"not a sha256")

    from . import pocket
    for r in data.conservation:
        pid = r["position_id"]
        if r["source_id"] not in source_ids:
            problems.append(f"conservation_positions: {pid} cites unknown "
                            f"source {r['source_id']!r}")
        if r["protein"] and r["protein"] not in enzyme_ids:
            problems.append(f"conservation_positions: {pid} names unknown "
                            f"protein {r['protein']!r}")
        if not r["reference_numbering"].strip():
            # Which protein the number belongs to IS the datum: the same
            # position is Arg234 in AbWSD1 and Arg252 in enzyme 150478, and
            # a bare number would be unusable.
            problems.append(f"conservation_positions: {pid} does not say "
                            f"whose numbering its position is in")
        if len(r["residue"]) != 1:
            problems.append(f"conservation_positions: {pid} has residue "
                            f"{r['residue']!r}, which is not one letter")
    problems += [f"conservation_positions: {m}"
                 for m in pocket.validate_candidates(data.conservation)]

    seen: dict[str, str] = {}
    for r in data.enzymes:
        eid = r["enzyme_id"]
        if list(data.enzymes).count(r) > 1:
            problems.append(f"enzymes: duplicate row for {eid}")
        if r["uniprot"] and not UNIPROT_RE.match(r["uniprot"]):
            problems.append(f"enzymes: {eid} has a malformed UniProt accession "
                            f"{r['uniprot']!r}")
        if r["ncbi_accession"] and not NCBI_RE.match(r["ncbi_accession"]):
            problems.append(f"enzymes: {eid} has a malformed NCBI accession "
                            f"{r['ncbi_accession']!r}")
        for a in _split(r["other_accessions"]):
            if not (NCBI_RE.match(a) or UNIPROT_RE.match(a) or LOCUS_RE.match(a)):
                problems.append(f"enzymes: {eid} has a malformed accession {a!r}")
        for a in (r["uniprot"], r["ncbi_accession"]):
            if a and a in seen and seen[a] != eid:
                problems.append(f"enzymes: accession {a} is shared by {seen[a]} and {eid}")
            if a:
                seen[a] = eid
        for col in ("ws_activity", "dgat_activity"):
            if r[col] not in ACTIVITY_VALUES:
                problems.append(f"enzymes: {eid} has {col}={r[col]!r}, not in "
                                f"{sorted(ACTIVITY_VALUES - {''})}")
        for d in _split(r["pfam_domains"]):
            if not PFAM_RE.match(d):
                problems.append(f"enzymes: {eid} has a malformed Pfam id {d!r}")
        if r["pfam_domains"] and "PF03007" not in _split(r["pfam_domains"]):
            problems.append(f"enzymes: {eid} does not carry PF03007")
        if r["length_aa"] and not r["length_aa"].isdigit():
            problems.append(f"enzymes: {eid} has a non-numeric length {r['length_aa']!r}")
        for sid in _split(r["source_ids"]):
            if sid not in source_ids:
                problems.append(f"enzymes: {eid} cites unknown source {sid}")
        if not _split(r["source_ids"]):
            problems.append(f"enzymes: {eid} cites no source")

    for table, rows in (("activities", data.activities), ("mutations", data.mutations),
                        ("substrate_profiles", data.profiles)):
        for r in rows:
            if r["enzyme_id"] not in enzyme_ids:
                problems.append(f"{table}: unknown enzyme_id {r['enzyme_id']}")
            cited = cited_sources(r)
            if not cited:
                problems.append(f"{table}: a row cites no source_id")
            for sid in cited:
                if sid not in source_ids:
                    problems.append(f"{table}: unknown source_id {sid}")

    one = r"([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])"
    for r in data.mutations:
        # A double mutant is written V139W-I303W. It is one experiment on one
        # protein, so it is one row, and the position columns describe the
        # first substitution only: the schema holds one position per row and
        # splitting the row would turn one measurement into two.
        parts = r["mutation"].split("-")
        ms = [re.match(f"^{one}$", p) for p in parts]
        if not all(ms):
            problems.append(f"mutations: {r['mutation']!r} is not in the form "
                            f"A360I, nor a combination like V139W-I303W")
            continue
        m = ms[0]
        if m.groups() != (r["wt_aa"], r["position"], r["mut_aa"]):
            problems.append(f"mutations: {r['mutation']} disagrees with its "
                            f"wt_aa/position/mut_aa columns")
        mag, unit = r.get("magnitude", ""), r.get("unit", "")
        if mag:
            try:
                float(mag)
            except ValueError:
                problems.append(f"mutations: {r['mutation']} has a non-numeric "
                                f"magnitude {mag!r}")
            if not unit:
                problems.append(f"mutations: {r['mutation']} gives a magnitude "
                                f"with no unit, so the number means nothing")

    # Substrate profiles. The arithmetic check is the only one available for a
    # value somebody read off a plot: a profile is a share of the total, so it
    # has to add up to about 100. It cannot catch a value read 3 points off,
    # and it is not a substitute for checking the paper.
    PROVENANCE = {"leido_de_figura", "tabla_del_paper", "texto_del_paper",
                  "fuente_secundaria"}
    by_profile: dict[tuple, float] = {}
    for r in data.profiles:
        key = (r["source_id"], r["figure"], r["panel"], r["variant"])
        if r["provenance"] not in PROVENANCE:
            problems.append(f"substrate_profiles: {key} has provenance "
                            f"{r['provenance']!r}, not one of {sorted(PROVENANCE)}")
        if r["verified_against_text"] not in {"si", "no"}:
            problems.append(f"substrate_profiles: {key} does not say whether it "
                            f"was verified against the text")
        if not r["unit"]:
            problems.append(f"substrate_profiles: {key} gives a value with no unit")
        try:
            v = float(r["value"])
        except ValueError:
            problems.append(f"substrate_profiles: {key} has a non-numeric value "
                            f"{r['value']!r}")
            continue
        if r["profile_complete"] not in {"si", "no"}:
            problems.append(f"substrate_profiles: {key} does not say whether the "
                            f"profile is complete")
        if r["substrate_varied"] not in {"alcohol", "acil-CoA"}:
            problems.append(f"substrate_profiles: {key} varies "
                            f"{r['substrate_varied']!r}, which is neither alcohol "
                            f"nor acil-CoA")
        if r["unit"] == "percent of total esters":
            if not 0 <= v <= 100:
                problems.append(f"substrate_profiles: {key} {r['substrate']} is "
                                f"{v}, outside 0-100 for a percentage")
            # Only a profile that declares itself complete has to add up. One
            # marked incomplete says the figure shows part of the esters, and
            # the values are left as read rather than renormalised, because
            # renormalising would invent the part that is missing.
            if r["profile_complete"] == "si":
                by_profile[key] = by_profile.get(key, 0.0) + v
            if r["profile_complete"] == "no" and not r["notes"].strip():
                problems.append(f"substrate_profiles: {key} is marked incomplete "
                                f"and says nothing about why")
    for key, total in sorted(by_profile.items()):
        if not 95 <= total <= 105:
            problems.append(f"substrate_profiles: {key} sums to {total:.1f}%, "
                            f"which a share of the total cannot")

    return problems


def summary(data: CuratedData) -> str:
    """The size and shape of the reference set, in a few lines."""
    with_uniprot = sum(1 for r in data.enzymes if r["uniprot"])
    both = sum(1 for r in data.enzymes
               if r["ws_activity"] == "yes" and r["dgat_activity"] == "yes")
    single_domain = [r["enzyme_id"] for r in data.enzymes
                     if r["pfam_domains"] and "PF06974" not in _split(r["pfam_domains"])]
    return "\n".join([
        f"{data.n_proteins} characterized proteins from {len(data.sources)} publications",
        f"{with_uniprot} have a UniProt accession ({data.n_proteins - with_uniprot} still to resolve)",
        f"{len(data.activities)} quantitative measurements, {len(data.mutations)} point mutants",
        (f"{len({(r['figure'], r['panel'], r['variant']) for r in data.profiles})} substrate "
         f"profiles over {len(data.profiles)} values"
         + (f", {len([r for r in data.profiles if r['verified_against_text'] == 'no'])} "
            f"not yet verified against the paper's text" if data.profiles else "")),
        f"{both} report both WS and DGAT activity",
        f"{len(single_domain)} lack the C-terminal PF06974 domain: {', '.join(single_domain)}",
    ])
