"""Load and validate the curated set of characterized enzymes.

The tables in data/characterized are edited by hand, so they are checked by
code. A silent typo in an accession or an activity label would propagate into
every downstream analysis.
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path

ACTIVITY_VALUES = {"yes", "weak", "uncertain", "unknown", "nd", ""}
ACCESSION_RE = re.compile(r"^[A-Z]{2,3}_?\d{5,9}(\.\d+)?$|^[A-Z]\d[A-Z0-9]{3}\d(-\d+)?$")

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "characterized"


@dataclass
class CuratedData:
    sources: list[dict]
    enzymes: list[dict]
    activities: list[dict]
    mutations: list[dict]

    @property
    def n_proteins(self) -> int:
        """Distinct proteins, not rows: one protein can have several accessions."""
        return len({r["enzyme_id"] for r in self.enzymes})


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
    )


def validate(data: CuratedData) -> list[str]:
    """Return a list of problems; empty means the tables are consistent."""
    problems: list[str] = []
    source_ids = {r["source_id"] for r in data.sources}
    enzyme_ids = {r["enzyme_id"] for r in data.enzymes}

    for r in data.sources:
        if not r.get("doi"):
            problems.append(f"sources: {r['source_id']} has no DOI")

    seen_accessions: dict[str, str] = {}
    for r in data.enzymes:
        eid, acc = r["enzyme_id"], r["accession"]
        if r["source_id"] not in source_ids:
            problems.append(f"enzymes: {eid} cites unknown source {r['source_id']}")
        if not ACCESSION_RE.match(acc):
            problems.append(f"enzymes: {eid} has a malformed accession {acc!r}")
        if acc in seen_accessions and seen_accessions[acc] != eid:
            problems.append(f"enzymes: accession {acc} is used by both "
                            f"{seen_accessions[acc]} and {eid}")
        seen_accessions[acc] = eid
        for col in ("ws_activity", "dgat_activity"):
            if r[col] not in ACTIVITY_VALUES:
                problems.append(f"enzymes: {eid} has {col}={r[col]!r}, "
                                f"not in {sorted(ACTIVITY_VALUES - {''})}")
        if r["length_aa"] and not r["length_aa"].isdigit():
            problems.append(f"enzymes: {eid} has a non-numeric length {r['length_aa']!r}")

    for table, rows in (("activities", data.activities), ("mutations", data.mutations)):
        for r in rows:
            if r["enzyme_id"] not in enzyme_ids:
                problems.append(f"{table}: unknown enzyme_id {r['enzyme_id']}")
            if r["source_id"] not in source_ids:
                problems.append(f"{table}: unknown source_id {r['source_id']}")

    for r in data.mutations:
        m = re.match(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$", r["mutation"])
        if not m:
            problems.append(f"mutations: {r['mutation']!r} is not in the form A360I")
            continue
        wt, pos, mut = m.groups()
        if (wt, pos, mut) != (r["wt_aa"], r["position"], r["mut_aa"]):
            problems.append(f"mutations: {r['mutation']} does not match its "
                            f"wt_aa/position/mut_aa columns")

    return problems


def summary(data: CuratedData) -> str:
    """One short paragraph on the size and shape of the reference set."""
    counts: dict[tuple[str, str], int] = {}
    for r in data.enzymes:
        counts[(r["ws_activity"], r["dgat_activity"])] = \
            counts.get((r["ws_activity"], r["dgat_activity"]), 0) + 1
    both = sum(n for (ws, dg), n in counts.items() if ws == "yes" and dg == "yes")
    lines = [
        f"{data.n_proteins} distinct proteins in {len(data.enzymes)} rows, "
        f"from {len(data.sources)} publications",
        f"{len(data.activities)} quantitative measurements, "
        f"{len(data.mutations)} point mutants",
        f"{both} proteins report both WS and DGAT activity",
    ]
    return "\n".join(lines)
