#!/usr/bin/env python3
"""The noise floor of the predicted models, measured before anything is
compared against a crystal.

WHY. ColabFold ranks its five models by GLOBAL mean pLDDT and calls the top
one rank_001. For these two proteins the five sit inside four points of
pLDDT (Ma1 88.6 to 84.8, AtfA 88.0 to 85.6) and A DIFFERENT MODEL WON IN
EACH PROTEIN, so which one is rank_001 is close to a coin toss. Running
cavity detection on rank_001 alone would measure the winner of that toss.

So all five are measured, with the same pyKVFinder defaults, and the spread
between them is the scale against which any model-versus-crystal difference
has to be read. Without it, "the model reproduces the crystal" has no
units: if the five models differ from each other as much as a model differs
from the crystal, the comparison measures nothing.

THE FIVE UNRELAXED ONES ARE USED, and that is why: num_relax was 1, so
ColabFold relaxed rank_001 and nothing else. The unrelaxed five are the
five that exist, and using them leaves all five measured the same way --
the same rule that forced hydrogens off every structure. Comparing a
relaxed model against four unrelaxed ones would put the relaxation inside
the spread it is supposed to be measured against.

One seed and no dropout, so the spread here is MODEL-TO-MODEL variation
between five networks. It is not the sampling noise of one network, and
nothing in this run measures that.

Usage:
    python noise_floor.py --cavities results/cavities --models results/models \
        --out data/derived/model_cavity_noise.tsv
"""

import argparse
import collections
import csv
import glob
import os
import re
import sys
from pathlib import Path

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

#: Which curated enzyme each prediction is of. Established by comparing the
#: query sequence character by character against UniProt, not by the folder
#: name: A1TX06 is 455 aa and matched Ma1's query exactly, Q8GGG1 is 458 aa
#: and matched AtfA's.
PROTEIN = {"ma1_maquaeolei": "Ma1", "atfa_abaylyi": "AtfA"}


def plddt_per_residue(pdb):
    """{resnum: (residue, mean pLDDT)} from a ColabFold model.

    ColabFold writes the per-residue pLDDT in the B-factor column, which is
    why superpose.py carries that column through and why its --crystal flag
    exists: the same column means confidence in a model and disorder in a
    crystal, and labelling them the same would be the error.
    """
    acc = collections.defaultdict(list)
    name = {}
    with open(pdb) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                num = int(line[22:26])
                acc[num].append(float(line[60:66]))
                name[num] = THREE_TO_ONE.get(line[17:20].strip(),
                                             line[17:20].strip())
    return {n: (name[n], sum(v) / len(v)) for n, v in acc.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cavities", default="results/cavities")
    ap.add_argument("--models", default="results/models")
    ap.add_argument("--repo", default=".")
    ap.add_argument("--out", default="data/derived/model_cavity_noise.tsv")
    args = ap.parse_args()
    repo = Path(args.repo)

    positions = collections.defaultdict(dict)
    with open(repo / "data/derived/key_positions.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            positions[r["reference_enzyme"]][int(r["position"][1:])] = r

    runs = collections.defaultdict(list)
    for path in sorted(glob.glob(f"{args.cavities}/*_unrelaxed_rank_00*"
                                 f"_cavities.tsv")):
        stem = os.path.basename(path).replace("_cavities.tsv", "")
        protein = next((k for k, v in PROTEIN.items()
                        if stem.startswith(v)), None)
        if protein is None:
            sys.exit(f"error: {stem} belongs to no known protein")
        volume, lining = {}, collections.defaultdict(set)
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                volume[r["cavity"]] = float(r["volume_a3"])
        with open(path.replace("_cavities.tsv", "_residues.tsv")) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                lining[int(r["position"])].add(r["cavity"])
        model_pdb = next(iter(glob.glob(
            f"{args.models}/{protein}/*/{stem}.pdb")), None)
        if model_pdb is None:
            sys.exit(f"error: no PDB on disk for {stem}")
        runs[protein].append({
            "rank": re.search(r"rank_(\d+)", stem).group(1),
            "model": re.search(r"model_(\d+)", stem).group(1),
            "stem": stem,
            "volume": volume,
            "lining": lining,
            "plddt": plddt_per_residue(model_pdb),
        })

    rows = []
    for protein, five in sorted(runs.items()):
        for pos, meta in sorted(positions[protein].items()):
            seen, where, confidence = 0, [], []
            for run in five:
                cav = run["lining"].get(pos, set())
                if cav:
                    seen += 1
                    where.append(f"{run['rank']}:"
                                 f"{max(run['volume'][c] for c in cav):.0f}")
                else:
                    where.append(f"{run['rank']}:-")
                res, pl = run["plddt"].get(pos, ("", float("nan")))
                confidence.append(pl)
            residues = {run["plddt"].get(pos, ("", 0))[0] for run in five}
            rows.append({
                "protein": protein,
                "position": meta["position"],
                "governs": meta["governs"],
                "effect": meta["effect"],
                # Read from the model, and checked: a position whose residue
                # does not match the curated table would mean the numbering
                # of the prediction is not the numbering of the papers.
                "residue_in_models": ";".join(sorted(residues)),
                "residue_matches_table": ("si" if residues == {meta["position"][0]}
                                          else "no"),
                "lines_a_cavity_in_n_of_5": seen,
                "largest_cavity_per_rank_a3": ";".join(where),
                "plddt_min": f"{min(confidence):.1f}",
                "plddt_max": f"{max(confidence):.1f}",
                # NO pLDDT THRESHOLD EXISTS, here or anywhere. The number is
                # reported and nothing is discarded by it.
                "plddt_mean_over_5": f"{sum(confidence) / len(confidence):.1f}",
            })

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out}: {len(rows)} rows")

    for protein, five in sorted(runs.items()):
        counts = [len(r["volume"]) for r in five]
        largest = [max(r["volume"].values()) for r in five]
        print(f"\n{protein} ({PROTEIN[protein]}), five unrelaxed models, "
              f"same pyKVFinder defaults:")
        for r, c, b in zip(five, counts, largest):
            print(f"  rank_{r['rank']} model_{r['model']}: {c:>2} cavities, "
                  f"largest {b:8.1f} A3")
        print(f"  SPREAD: {min(counts)}-{max(counts)} cavities; largest "
              f"{min(largest):.1f}-{max(largest):.1f} A3, "
              f"a factor of {max(largest) / min(largest):.2f}")
        here = [r for r in rows if r["protein"] == protein]
        hist = collections.Counter(r["lines_a_cavity_in_n_of_5"] for r in here)
        print("  positions lining a cavity in n of the five models: "
              + ", ".join(f"{n}/5 -> {hist[n]}" for n in sorted(hist,
                                                                reverse=True)))
        unstable = [r["position"] for r in here
                    if 0 < r["lines_a_cavity_in_n_of_5"] < 5]
        never = [r["position"] for r in here
                 if r["lines_a_cavity_in_n_of_5"] == 0]
        print(f"  not in all five: {', '.join(unstable) or '-'}")
        print(f"  in none of the five: {', '.join(never) or '-'}")


if __name__ == "__main__":
    main()
