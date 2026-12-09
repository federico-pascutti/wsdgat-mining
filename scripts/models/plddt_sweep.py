#!/usr/bin/env python3
"""Trim the models by pLDDT across the whole range, and report the curve.

SWEEPING IS NOT CHOOSING. Trimming a model to the crystal's resolved
residues restored both the cavity volume and the alcohol/acyl-CoA depth
ordering in Ma1, but a new sequence has no crystal to be trimmed to. The
only trim it could have is by pLDDT, and the error-minimising pLDDT cut
moves 27 points between models of the same protein -- which looks like a
reason to need a chosen number.

It is not, if the answer is FLAT. So every cut from 40 to 90 in steps of 5
is run on all five models of each protein, and the whole curve is reported:

  - the volume of the largest cavity
  - how many residues are left
  - how many positions with published evidence line that largest cavity
  - and for Ma1, whether the alcohol positions still come out shallower
    than the acyl-CoA ones, which is the ordering the crystal shows

with the crystal-trimmed numbers beside them as the reference. If the curve
is flat over a range, the 27-point swing does not matter and the trim stops
needing a crystal. If there is a cliff, the cut is a real decision and the
curve is what it gets decided on. NO VALUE IS ADOPTED HERE.
"""

import argparse
import collections
import csv
import glob
import importlib.util
import os
import re
import statistics
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# The depth reading rules live in one place and are reused, never retyped:
# depth at the nearest cavity point, hydropathy only at surface points.
dp = _load("depth_profile", HERE.parent / "cavities" / "depth_profile.py")


def measure(stem, struct, cav_dir, positions):
    """Everything one object says, in one pass."""
    import numpy as np

    volume, lining = {}, collections.defaultdict(list)
    with open(f"{cav_dir}/{stem}_cavities.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            volume[r["cavity"]] = float(r["volume_a3"])
    with open(f"{cav_dir}/{stem}_residues.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lining[r["cavity"]].append(int(r["position"]))
    atoms = dp.read_atoms(struct)
    points = dp.read_points(f"{cav_dir}/{stem}_cavity_points.pdb")
    big = max(volume, key=lambda c: volume[c])

    def depth(cav, num):
        xyz, d, _ = points[cav]
        d2 = ((atoms[num][:, None, :] - xyz[None, :, :]) ** 2).sum(2)
        return float(d[np.unravel_index(d2.argmin(), d2.shape)[1]])

    background = sorted(depth(big, n) for n in lining[big])
    out = {"n_residues": len(atoms), "n_cavities": len(volume),
           "largest_cavity_a3": volume[big],
           "n_interface_residues": len(background),
           "in_largest": [], "by_governs": collections.defaultdict(list)}
    for num, meta in positions.items():
        if num not in atoms:
            continue            # trimmed away: that is not "lines nothing"
        if num in lining[big]:
            out["in_largest"].append(meta["position"])
            value = depth(big, num)
            pct = 100.0 * sum(1 for b in background if b < value) / len(background)
            out["by_governs"][meta["governs"]].append(pct)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep", default="results/cavities_sweep")
    ap.add_argument("--reference", default="results/cavities_depth")
    ap.add_argument("--out", default="data/derived/plddt_sweep.tsv")
    args = ap.parse_args()

    positions = collections.defaultdict(dict)
    with open("data/derived/key_positions.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            positions[r["reference_enzyme"]][int(r["position"][1:])] = r

    jobs = []
    for path in sorted(glob.glob(f"{args.sweep}/*_cavities.tsv")):
        stem = os.path.basename(path)[:-len("_cavities.tsv")]
        cut = float(re.search(r"_p(\d+)$", stem).group(1))
        jobs.append((stem, f"results/structures/sweep/{stem}.pdb",
                     args.sweep, f"plddt_{cut:.0f}", cut))
    for path in sorted(glob.glob(f"{args.reference}/*_trim?_cavities.tsv")):
        stem = os.path.basename(path)[:-len("_cavities.tsv")]
        ref = {"A": "cristal_6CHJ_A", "B": "cristal_6CHJ_B",
               "N": "cristal_7NXG_A"}[stem[-1]]
        jobs.append((stem, f"results/structures/trunc/{stem}.pdb",
                     args.reference, ref, ""))

    rows = []
    for stem, struct, cav_dir, trim, cut in jobs:
        enz = ("ma1_maquaeolei" if stem.startswith("Ma1")
               else "atfa_abaylyi")
        m = measure(stem, struct, cav_dir, positions[enz])
        al = m["by_governs"].get("alcohol", [])
        ac = m["by_governs"].get("acil-CoA", [])
        rows.append({
            "reference_enzyme": enz,
            "trim": trim,
            "plddt_cut": f"{cut:.0f}" if cut != "" else "",
            "rank": re.search(r"rank_(\d+)", stem).group(1),
            "n_residues_kept": m["n_residues"],
            "n_cavities": m["n_cavities"],
            "largest_cavity_a3": f"{m['largest_cavity_a3']:.1f}",
            "n_interface_residues": m["n_interface_residues"],
            "n_evidence_positions_in_largest": len(m["in_largest"]),
            "evidence_positions_in_largest": ";".join(sorted(m["in_largest"])),
            "alcohol_depth_percentile_median":
                f"{statistics.median(al):.1f}" if al else "",
            "n_alcohol": len(al),
            "acylcoa_depth_percentile_median":
                f"{statistics.median(ac):.1f}" if ac else "",
            "n_acylcoa": len(ac),
            # The ordering the open crystal shows: every alcohol position
            # shallower than every acyl-CoA one. Empty when one of the two
            # groups has nothing left to compare.
            "alcohol_shallower_than_acylcoa":
                ("" if not al or not ac
                 else "si" if max(al) < min(ac) else "no"),
        })

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out}: {len(rows)} rows\n")

    for enz in sorted({r["reference_enzyme"] for r in rows}):
        print(f"=== {enz}")
        print(f"{'recorte':16} {'residuos':>9} {'cav':>4} "
              f"{'mas grande A3':>14} {'interfaz':>9} {'evid/grande':>12} "
              f"{'alcohol p':>10} {'acil-CoA p':>11}  orden")
        here = [r for r in rows if r["reference_enzyme"] == enz]
        order = sorted({(r["plddt_cut"], r["trim"]) for r in here},
                       key=lambda t: (t[0] == "", t[0]))
        for cut, trim in order:
            five = [r for r in here if r["trim"] == trim]
            vol = [float(r["largest_cavity_a3"]) for r in five]
            res = [int(r["n_residues_kept"]) for r in five]
            inlar = [int(r["n_evidence_positions_in_largest"]) for r in five]
            cav = [int(r["n_cavities"]) for r in five]
            iface = [int(r["n_interface_residues"]) for r in five]
            al = [float(r["alcohol_depth_percentile_median"]) for r in five
                  if r["alcohol_depth_percentile_median"]]
            ac = [float(r["acylcoa_depth_percentile_median"]) for r in five
                  if r["acylcoa_depth_percentile_median"]]
            keeps = [r["alcohol_shallower_than_acylcoa"] for r in five]
            print(f"{trim:16} {min(res):4}-{max(res):<4} "
                  f"{min(cav):2}-{max(cav):<2} "
                  f"{min(vol):6.0f}-{max(vol):<7.0f} "
                  f"{min(iface):4}-{max(iface):<4} "
                  f"{min(inlar):5}-{max(inlar):<6} "
                  f"{(f'{min(al):.0f}-{max(al):.0f}' if al else '-'):>10} "
                  f"{(f'{min(ac):.0f}-{max(ac):.0f}' if ac else '-'):>11}  "
                  f"{keeps.count('si')}/{sum(1 for k in keeps if k)} separan")
        print()


if __name__ == "__main__":
    main()
