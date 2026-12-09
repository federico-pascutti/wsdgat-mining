#!/usr/bin/env python3
"""Which conformation did AlphaFold predict?

THE QUESTION. Truncating the AtfA models to 7NXG's resolved residues did
not drain the cavity, against the pre-registered direction, and pLDDT was
ruled out as the explanation. One candidate was missing from the list:
**7NXG is the CLOSED conformation, with myristic acid bound, and AlphaFold
predicted the protein with no ligand.** Removing wall cannot close a
structure that is open, so if the model is open, no amount of truncation
will reproduce a closed cavity. Ma1 fits that: its crystal is the OPEN one
and its truncation worked.

WHAT IS MEASURED. A model against a crystal OF ITS OWN PROTEIN, so the
residue correspondence is the residue number and no alignment is involved
-- superposition by Kabsch on the CA of the residues both resolve, then the
deviation of every residue, reported as a profile and by window. A global
RMSD is not the answer: a local hinge shows up as a few large deviations
inside an otherwise good fit, which is exactly what a global number hides.
US-align handles the cross-protein comparison separately, where an
alignment IS needed.

NO THRESHOLD in angstrom separates open from closed here, and none is
invented: what is reported is where the deviation is, and whether it sits
in the helix vollheyde2022 reports moving between the two states (AtfA
alpha-10 / Ma1 alpha-9).
"""

import argparse
import collections
import csv
import glob
import os
import re
import statistics
from pathlib import Path

import numpy as np


def ca(path):
    """{resnum: CA coordinate}; the one atom every residue has."""
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                out[int(line[22:26])] = np.array(
                    [float(line[30:38]), float(line[38:46]),
                     float(line[46:54])])
    return out


def kabsch(mob, ref):
    cm, cr = mob.mean(0), ref.mean(0)
    u, _, vt = np.linalg.svd((mob - cm).T @ (ref - cr))
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1, 1, d]) @ vt
    return rot, cm, cr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/derived/model_conformation.tsv")
    ap.add_argument("--window", type=int, default=10,
                    help="residues per window in the printed profile; it "
                         "changes the printout only, never a number in the "
                         "table, which is per residue")
    args = ap.parse_args()

    jobs = []
    for pdb in sorted(glob.glob("results/models/atfa_abaylyi/*/AtfA_*"
                                "_unrelaxed_rank_00*.pdb")):
        jobs.append(("atfa_abaylyi", pdb, "results/structures/7nxg_A.pdb",
                     "7NXG_A", "cerrado, con acido miristico"))
    for pdb in sorted(glob.glob("results/models/ma1_maquaeolei/*/Ma1_*"
                                "_unrelaxed_rank_00*.pdb")):
        for chain in ("A", "B"):
            jobs.append(("ma1_maquaeolei", pdb,
                         f"results/structures/6chj_{chain}.pdb",
                         f"6CHJ_{chain}", "abierto, sin acil-CoA"))

    rows = []
    for enz, model, crystal, label, state in jobs:
        m, c = ca(model), ca(crystal)
        common = sorted(set(m) & set(c))
        mob = np.array([m[n] for n in common])
        ref = np.array([c[n] for n in common])
        rot, cm, cr = kabsch(mob, ref)
        placed = (mob - cm) @ rot + cr
        dev = {n: float(np.linalg.norm(placed[i] - ref[i]))
               for i, n in enumerate(common)}
        rmsd = float(np.sqrt(np.mean([v ** 2 for v in dev.values()])))
        stem = os.path.basename(model)[:-4]
        for n in common:
            rows.append({
                "reference_enzyme": enz,
                "model": stem,
                "rank": re.search(r"rank_(\d+)", stem).group(1),
                "crystal": label,
                "crystal_state": state,
                "position": n,
                "ca_deviation_a": f"{dev[n]:.2f}",
                "global_ca_rmsd_a": f"{rmsd:.2f}",
                "n_residues_compared": len(common),
            })

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out}: {len(rows)} rows\n")

    for key in sorted({(r["reference_enzyme"], r["crystal"]) for r in rows}):
        here = [r for r in rows if (r["reference_enzyme"], r["crystal"]) == key]
        rmsds = sorted({float(r["global_ca_rmsd_a"]) for r in here})
        print(f"=== {key[0]} vs {key[1]}: CA RMSD global "
              f"{min(rmsds):.2f}-{max(rmsds):.2f} A over "
              f"{here[0]['n_residues_compared']} residuos")
        win = collections.defaultdict(list)
        for r in here:
            win[int(r["position"]) // args.window * args.window].append(
                float(r["ca_deviation_a"]))
        worst = sorted(win, key=lambda k: -statistics.median(win[k]))[:6]
        print("   las seis ventanas de mayor desviacion mediana "
              f"(de {args.window} residuos):")
        for start in worst:
            v = win[start]
            print(f"     {start:>4}-{start + args.window - 1:<4} "
                  f"mediana {statistics.median(v):5.2f} A  "
                  f"max {max(v):5.2f} A  n={len(v)}")
        allv = [float(r["ca_deviation_a"]) for r in here]
        print(f"   todas: mediana {statistics.median(allv):.2f} A, "
              f"p90 {sorted(allv)[int(.9 * len(allv))]:.2f} A, "
              f"max {max(allv):.2f} A\n")


if __name__ == "__main__":
    main()
