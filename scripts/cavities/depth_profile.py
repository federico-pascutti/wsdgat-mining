#!/usr/bin/env python3
"""Depth and hydropathy per residue, and the question the deliverable needs.

WHY THIS EXISTS. Membership saturates. On the predicted models every pocket
position lines one cavity of 1,348 to 2,898 A3, so a per-sequence table
built on "does this position line a cavity" would answer yes for everything
and discriminate nothing. pyKVFinder computes two more things per cavity
POINT that were not being used -- depth and hydropathy -- and depth can
separate residues INSIDE one cavity, which is exactly what membership and
volume cannot do.

THE QUESTION, asked and not assumed: are the positions with published
biochemical evidence DEEPER than the rest of the residues lining the same
cavity? If they are, the deliverable gains a column that works without a
crystal to compare against. If they are not, that has to be said.

NO DEPTH CUTOFF IS CHOSEN HERE, and none is proposed. What is reported is
the distribution of the evidence positions against the distribution of
every interface residue of the same cavity, plus each position's percentile
inside it. A threshold is a criterion, and criteria are not set by this
script.

HOW THE NUMBERS ARE READ. pyKVFinder exports its cavity POINTS as a PDB,
one atom per grid point, and the two columns were identified by isolation
rather than from the docstring: running with depth alone leaves occupancy
at 1.00 and writes depth in the B-factor column; running with hydropathy
alone leaves the B-factor at 0.00 and writes hydropathy in occupancy. So
B-factor is depth and occupancy is hydropathy. Hydropathy exists only at
SURFACE points (atom name HA); the interior points (H) carry no value, and
a missing hydropathy is left empty rather than written as a zero.

A residue's depth is the depth of the nearest cavity point OF THE CAVITY IT
LINES, and which residues line which cavity is pyKVFinder's own answer from
`residues.tsv` -- never a distance cutoff of ours, which is the choice that
disqualified CAVER for this job.
"""

import argparse
import collections
import csv
import glob
import json
import os
import statistics
import sys
from pathlib import Path

import numpy as np

#: Which curated enzyme each object is of, and which structure it came from.
#: An object never loses that label: nothing is pooled across conformational
#: states, across the two chains of 6CHJ, or between a crystal and a model.
def classify(stem):
    if stem.startswith("6chj"):
        return "ma1_maquaeolei", "6CHJ", f"cristal_cadena_{stem[-1]}", "abierto"
    if stem.startswith("7nxg"):
        return "atfa_abaylyi", "7NXG", "cristal_cadena_A", "cerrado"
    if stem.startswith("Ma1"):
        enz, kind = "ma1_maquaeolei", "modelo_colabfold"
    elif stem.startswith("AtfA"):
        enz, kind = "atfa_abaylyi", "modelo_colabfold"
    else:
        sys.exit(f"error: {stem} belongs to no known object")
    for suffix, what in (("_trimA", "truncado_a_6CHJ_A"),
                         ("_trimB", "truncado_a_6CHJ_B"),
                         ("_trimN", "truncado_a_7NXG_A")):
        if stem.endswith(suffix):
            kind += f"_{what}"
    # The relaxed model of the positive control. The hydrogens the
    # relaxation adds are stripped AFTERWARDS -- two independent steps in
    # that order, never merged -- and the suffix records it.
    if "_relaxed_rank_" in stem and "_unrelaxed_" not in stem:
        kind += "_relaxed"
    if "_nohyd" in stem:
        kind += "_sin_hidrogenos"
    import re as _re
    if (cut := _re.search(r"_p(\d+)$", stem)):
        kind += f"_recortado_plddt_{cut.group(1)}"
    # A predicted model carries no conformational state of its own -- except
    # that this project MEASURED which one it is: both proteins' models put
    # the mobile helix where the OPEN crystal has it, which is agreement for
    # Ma1 and a 6-11 A disagreement for AtfA, whose crystal is closed.
    return enz, "prediccion", kind, "abierto_medido_en_model_conformation"


def read_atoms(path):
    """{resnum: [(x, y, z), ...]} of a structure, heavy atoms only."""
    out = collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                out[int(line[22:26])].append(
                    (float(line[30:38]), float(line[38:46]),
                     float(line[46:54])))
    return {k: np.array(v) for k, v in out.items()}


def read_points(path):
    """{cavity: (coords, depth, hydropathy)} from an exported cavity PDB.

    hydropathy is NaN at the interior points, where the tool computes none.
    """
    acc = collections.defaultdict(lambda: ([], [], []))
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            cav = line[17:20].strip()
            surface = line[12:16].strip() == "HA"
            xyz, depth, hyd = acc[cav]
            xyz.append((float(line[30:38]), float(line[38:46]),
                        float(line[46:54])))
            depth.append(float(line[60:66]))
            hyd.append(float(line[54:60]) if surface else float("nan"))
    return {c: (np.array(x), np.array(d), np.array(h))
            for c, (x, d, h) in acc.items()}


def structure_for(stem, roots):
    for root in roots:
        hit = glob.glob(f"{root}/{stem}.pdb")
        if hit:
            return hit[0]
    sys.exit(f"error: no input structure found for {stem}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cavities", default="results/cavities_depth")
    ap.add_argument("--out", default="data/derived/pocket_depth.tsv")
    ap.add_argument("--summary", default="data/derived/pocket_depth_summary.tsv")
    ap.add_argument("--conservation", action="store_true",
                    help="measure Galvan et al.'s rvET positions instead of "
                         "the literature's mutated ones, into their own "
                         "file. They are kept apart because the paper "
                         "asserts conservation and not cavity membership: "
                         "whether they line a cavity is OUR measurement")
    args = ap.parse_args()
    roots = ["results/structures", "results/structures/trunc",
             "results/structures/control", "results/structures/sweep",
             "results/models/*/*"]

    wanted = collections.defaultdict(dict)
    if args.conservation:
        with open("data/characterized/conservation_positions.csv") as fh:
            for r in csv.DictReader(fh):
                if not r["protein"]:
                    # Enzyme 144528 has no solved structure, so its four
                    # positions cannot be measured here at all. That is
                    # missing data about the object, not about the position.
                    continue
                wanted[r["protein"]][int(r["position"])] = {
                    "position": f"{r['residue']}{r['position']}",
                    "governs": "sin_asignar",
                    "effect": r["effect"],
                    "evidence": r["evidence"],
                }
    else:
        with open("data/derived/key_positions.tsv") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                wanted[r["reference_enzyme"]][int(r["position"][1:])] = r

    rows, summary = [], []
    for cav_tsv in sorted(glob.glob(f"{args.cavities}/*_cavities.tsv")):
        stem = os.path.basename(cav_tsv)[:-len("_cavities.tsv")]
        enz, source, state, conf = classify(stem)
        points = read_points(f"{args.cavities}/{stem}_cavity_points.pdb")
        atoms = read_atoms(structure_for(stem, roots))
        volume, lining = {}, collections.defaultdict(list)
        with open(cav_tsv) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                volume[r["cavity"]] = float(r["volume_a3"])
        with open(f"{args.cavities}/{stem}_residues.tsv") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                lining[r["cavity"]].append(int(r["position"]))
        assert set(lining) <= set(volume), (stem, set(lining) - set(volume))

        for cav, residues in lining.items():
            xyz, depth, hyd = points[cav]
            surf = ~np.isnan(hyd)
            per_residue = {}
            for num in residues:
                d2 = ((atoms[num][:, None, :] - xyz[None, :, :]) ** 2).sum(2)
                near = np.unravel_index(d2.argmin(), d2.shape)[1]
                this_depth = float(depth[near])
                this_hyd = ""
                if surf.any():
                    d2s = d2[:, surf]
                    this_hyd = float(hyd[surf][
                        np.unravel_index(d2s.argmin(), d2s.shape)[1]])
                per_residue[num] = (this_depth, this_hyd,
                                    float(np.sqrt(d2.min())))
            # The background: EVERY interface residue of this same cavity.
            # Comparing the evidence positions against the whole protein
            # would compare pocket with not-pocket, which is a different and
            # easier question than the one the deliverable needs.
            background = sorted(v[0] for v in per_residue.values())
            for num, (this_depth, this_hyd, dist) in per_residue.items():
                meta = wanted[enz].get(num)
                if meta is None:
                    continue
                below = sum(1 for b in background if b < this_depth)
                rows.append({
                    "object": stem, "reference_enzyme": enz,
                    "source": source, "state": state, "conformation": conf,
                    "position": meta["position"], "governs": meta["governs"],
                    "effect": meta["effect"], "evidence": meta["evidence"],
                    "cavity": cav,
                    "cavity_volume_a3": f"{volume[cav]:.1f}",
                    "is_largest_cavity":
                        "si" if volume[cav] == max(volume.values()) else "no",
                    "depth_a": f"{this_depth:.2f}",
                    "hydropathy": (f"{this_hyd:.2f}" if this_hyd != "" else ""),
                    "distance_to_nearest_point_a": f"{dist:.2f}",
                    "cavity_n_interface_residues": len(background),
                    "cavity_depth_median_a": f"{statistics.median(background):.2f}",
                    "cavity_depth_max_a": f"{max(background):.2f}",
                    "depth_percentile_in_cavity":
                        f"{100.0 * below / len(background):.1f}",
                })
            if volume[cav] == max(volume.values()):
                here = [r for r in rows
                        if r["object"] == stem and r["cavity"] == cav]
                quant = [float(r["depth_a"]) for r in here
                         if r["effect"] == "cuantificado"]
                summary.append({
                    "object": stem, "reference_enzyme": enz,
                    "source": source, "state": state,
                    "cavity": cav, "volume_a3": f"{volume[cav]:.1f}",
                    "n_interface_residues": len(background),
                    "background_depth_median_a":
                        f"{statistics.median(background):.2f}",
                    "background_depth_max_a": f"{max(background):.2f}",
                    "n_literature_positions": len(here),
                    "literature_depth_median_a":
                        (f"{statistics.median(float(r['depth_a']) for r in here):.2f}"
                         if here else ""),
                    "literature_percentile_median":
                        (f"{statistics.median(float(r['depth_percentile_in_cavity']) for r in here):.1f}"
                         if here else ""),
                    "n_quantified": len(quant),
                    "quantified_depth_median_a":
                        (f"{statistics.median(quant):.2f}" if quant else ""),
                })

    for path, data in ((args.out, rows), (args.summary, summary)):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
        print(f"wrote {path}: {len(data)} rows")


if __name__ == "__main__":
    main()
