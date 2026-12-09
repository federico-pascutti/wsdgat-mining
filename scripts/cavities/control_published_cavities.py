#!/usr/bin/env python3
"""THE GATE. Do the positions somebody measured in the laboratory come out
as interface residues of a detected cavity?

Two controls, both pre-registered, both run against pyKVFinder's untouched
defaults:

  mancipe2022 x 6CHJ -- the alcohol-pocket positions of Ma1 (L356, L363,
  A360, V377, I403, L408 and the rest of the alcohol set) must line the
  alcohol cavity of the OPEN structure.

  vollheyde2022 x 7NXG -- the twenty residues the paper lists for cavity
  C4, the DAG pocket, must line a cavity of the CLOSED structure.

If they do not, the pipeline is wrong and the mapping table it would
produce is worth nothing. NO pyKVFinder parameter is adjusted until they
pass: that would be fitting the method to the answer, the same thing that
was refused for CAVER's shell_radius.

WHAT THIS SCRIPT DOES NOT DO, deliberately: it does not decide which
pyKVFinder cavity IS C2, or C4, or C1. That is an equivalence judgement
between two tools' output and it belongs to a person, not to a script.
What it reports instead is the full crossing -- for every measured
position, every cavity that lines it, with the volume of each -- and the
counts under each reading it can state without choosing.

Nothing is pooled between objects: 6CHJ chain A, 6CHJ chain B and 7NXG
chain A are three columns, never an average. Where a position lines a
cavity in one and not in another, that difference IS the result.

Usage:
    control_published_cavities.py --cavities results/cavities \
        --out data/derived/cavity_control.tsv
"""

import argparse
import collections
import csv
import sys
from pathlib import Path

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

#: Which object each reference enzyme's positions are read in, and the
#: conformational state of that object. 6CHJ is the open form without
#: acyl-CoA and 7NXG the closed form with myristic acid bound; the state
#: travels with every number because the two are not interchangeable.
OBJECTS = {
    "ma1_maquaeolei": [("6chj_A", "abierta, sin acil-CoA"),
                       ("6chj_B", "abierta, sin acil-CoA")],
    "atfa_abaylyi": [("7nxg_A", "cerrada, con acido miristico")],
}


def read_sequence(structures, obj):
    """{position: one-letter residue} straight from the PDB the tool read.

    This is read from the STRUCTURE and not from the cavity lists, and the
    difference matters: a position that lines no cavity is still resolved,
    and conflating "lines no cavity" with "not resolved" would turn a
    measurement into missing data -- the same error as reading an alignment
    gap as an absence.
    """
    path = Path(structures) / f"{obj}.pdb"
    if not path.exists():
        sys.exit(f"error: {path} is missing; it is the file pyKVFinder read")
    seq = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                seq[int(line[22:26])] = THREE_TO_ONE.get(
                    line[17:20].strip(), line[17:20].strip())
    return seq


def load_object(cavity_dir, obj):
    """Return ({position: [(cavity, residue_name)]}, {cavity: volume})."""
    lining = collections.defaultdict(list)
    volume, area = {}, {}
    res_file = Path(cavity_dir) / f"{obj}_residues.tsv"
    cav_file = Path(cavity_dir) / f"{obj}_cavities.tsv"
    for path in (res_file, cav_file):
        if not path.exists():
            sys.exit(f"error: {path} is missing. Run run_pykvfinder.py first; "
                     f"this script measures nothing itself")
    with open(res_file) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lining[int(r["position"])].append(
                (r["cavity"], THREE_TO_ONE.get(r["residue"], r["residue"])))
    with open(cav_file) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            volume[r["cavity"]] = float(r["volume_a3"])
            area[r["cavity"]] = float(r["area_a2"])
    return lining, volume, area


def measured_positions(repo):
    """The positions that carry published biochemical evidence, read from
    the curated tables. NO position is invented here: if a paper's residue
    has no row, it is reported as absent from the tables and not added.
    """
    rows = []
    with open(repo / "data/derived/key_positions.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["reference_enzyme"] not in OBJECTS:
                continue
            rows.append({
                "enzyme": r["reference_enzyme"],
                "position": int(r["position"][1:]),
                "wt": r["position"][0],
                "governs": r["governs"],
                "evidence": r["evidence"],
                "effect": r["effect"],
                "source_id": r["source_id"],
                "published_cavity": "",
            })
    seen = {(r["enzyme"], r["position"]) for r in rows}
    with open(repo / "data/characterized/cavities.csv") as fh:
        for r in csv.DictReader(fh):
            key = (r["protein"], int(r["position"]))
            if key in seen:
                for row in rows:
                    if (row["enzyme"], row["position"]) == key:
                        row["published_cavity"] = r["cavity_id"]
                continue
            seen.add(key)
            rows.append({
                "enzyme": r["protein"],
                "position": int(r["position"]),
                "wt": r["residue"],
                # sin_asignar, NOT "alcohol". C4 is the acyl-ACCEPTOR site
                # of a DGAT reaction, and diacylglycerol is an alcohol, so
                # the temptation is to file it with Ma1's alcohol pocket.
                # That would assert the two are the same site, which nobody
                # measured and which this project already refused once for
                # Ma1 A360 against AtfA G355. The published cavity id travels
                # in its own column instead.
                "governs": "sin_asignar",
                "evidence": r["evidence"],
                "effect": r["effect"],
                "source_id": r["source_id"],
                "published_cavity": r["cavity_id"],
            })
    return sorted(rows, key=lambda r: (r["enzyme"], r["position"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cavities", default="results/cavities")
    ap.add_argument("--structures", default="results/structures")
    ap.add_argument("--repo", default=".")
    ap.add_argument("--out", default="data/derived/cavity_control.tsv")
    ap.add_argument("--cavity-table",
                    default="data/derived/cavities_pykvfinder.tsv",
                    help="every cavity of every object, with its full "
                         "interface residue list: the place a position with "
                         "no published evidence can still be found")
    args = ap.parse_args()
    repo = Path(args.repo)

    rows = measured_positions(repo)
    loaded = {}
    for enzyme, objects in OBJECTS.items():
        for obj, state in objects:
            loaded[obj] = load_object(args.cavities, obj) + (
                state, read_sequence(args.structures, obj))

    out = []
    for row in rows:
        for obj, state in OBJECTS[row["enzyme"]]:
            lining, volume, area, _state, seq = loaded[obj]
            hits = lining.get(row["position"], [])
            found = seq.get(row["position"], "")
            cavities = sorted({c for c, _ in hits}, key=lambda c: -volume[c])
            out.append({
                "enzyme": row["enzyme"],
                "position": f"{row['wt']}{row['position']}",
                "governs": row["governs"],
                "evidence": row["evidence"],
                "effect": row["effect"],
                "source_id": row["source_id"],
                "published_cavity": row["published_cavity"],
                "object": obj,
                "conformational_state": state,
                # The residue found in the file is reported rather than
                # trusted from the table: a numbering slip would otherwise
                # pass silently, and the whole mapping rests on numbering.
                "resolved_in_structure": "si" if found else "no",
                "residue_in_structure": found or "no_resuelto",
                "residue_matches_table": ("si" if found == row["wt"]
                                          else "no" if found else "sin_dato"),
                "lines_n_cavities": len(cavities),
                "cavities_lined": ";".join(cavities) or "",
                "volumes_a3": ";".join(f"{volume[c]:.1f}" for c in cavities),
                "largest_cavity_lined": cavities[0] if cavities else "",
                "largest_volume_a3": (f"{volume[cavities[0]]:.1f}"
                                      if cavities else ""),
            })

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"wrote {args.out}: {len(out)} rows")

    # Every cavity of every object, with the COMPLETE interface residue
    # list and not only the positions that carry evidence. A cavity-lining
    # residue nobody has mutated is where a new position would come from,
    # so dropping it here would close that door before it is opened.
    with open(args.cavity_table, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["object", "conformational_state", "cavity", "volume_a3",
                    "area_a2", "n_interface_residues", "interface_residues"])
        for obj in loaded:
            lining, volume, area, state, _seq = loaded[obj]
            per_cav = collections.defaultdict(list)
            for num, hits in lining.items():
                for cav, aa in hits:
                    per_cav[cav].append((num, aa))
            for cav in sorted(volume, key=lambda c: -volume[c]):
                res = sorted(per_cav[cav])
                w.writerow([obj, state, cav, f"{volume[cav]:.1f}",
                            f"{area[cav]:.1f}", len(res),
                            ";".join(f"{aa}{num}" for num, aa in res)])
    print(f"wrote {args.cavity_table}")

    # ---- the counts, per object and per reading, with no reading chosen
    for obj in loaded:
        lining, volume, area, state, _seq = loaded[obj]
        here = [r for r in out if r["object"] == obj]
        biggest = max(volume, key=lambda c: volume[c])
        print(f"\n{obj} ({state}); {len(volume)} cavities, largest "
              f"{biggest} at {volume[biggest]:.1f} A3")
        for governs in ("alcohol", "acil-CoA", "catalisis", "sin_asignar"):
            sel = [r for r in here if r["governs"] == governs]
            if not sel:
                continue
            in_big = [r for r in sel if biggest in r["cavities_lined"].split(";")]
            other = [r for r in sel
                     if r["cavities_lined"] and r not in in_big]
            none = [r for r in sel if not r["cavities_lined"]]
            print(f"  {governs:<12} {len(sel):>2} positions: "
                  f"{len(in_big)} line the largest cavity, "
                  f"{len(other)} line only another, "
                  f"{len(none)} line none "
                  f"({', '.join(r['position'] for r in none) or '-'})")


if __name__ == "__main__":
    main()
