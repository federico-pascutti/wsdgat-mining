#!/usr/bin/env python3
"""Cavity detection with pyKVFinder, on crystals and on models alike.

WHY pyKVFinder IS THE PRIMARY TOOL, and what CAVER still answers. CAVER
reports tunnels: a route from a starting point to the bulk, with a
bottleneck radius and a length. It never reports a volume, and it never
reports which residues line a cavity -- to get those from CAVER something
has to pick a distance cutoff (4, 5 or 6 A), and that cutoff would be a
number chosen by intuition, which is exactly what this project refuses.
pyKVFinder reports the volume, the area and the interface residues
directly, so the cutoff disappears. CAVER is NOT deleted: enclosure of a
route is a different question from the size of a cavity, and the
open-against-closed finding is a statement about ENCLOSURE.

EVERY PARAMETER IS THE TOOL'S DEFAULT, and that is recorded in
data/parameters.csv as default_de_la_herramienta, not as literatura. No
number here comes from a paper, because no paper published pyKVFinder
settings for these structures, and none was tuned: the Mancipe and
Vollheyde controls are run against the defaults, and if they fail the
defaults are NOT moved until they pass. Fitting the method to the answer
is the error this whole file exists to avoid.

The input must already be hydrogen-free; see make_structures.py for why.
This script checks and refuses otherwise, rather than silently measuring
a cavity narrowed by hydrogens that were never observed.

Usage:
    run_pykvfinder.py --out results/cavities results/structures/*.pdb
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import pyKVFinder

#: pyKVFinder 0.9.7's own defaults, written out so a run records what it
#: used instead of inheriting silently from a future version. Checked
#: against the installed signature at import time, below.
DEFAULTS = {
    "step": 0.6,
    "probe_in": 1.4,
    "probe_out": 4.0,
    "removal_distance": 2.4,
    "volume_cutoff": 5.0,
    "surface": "SES",
    "ignore_backbone": False,
    # Only reached with --depth, and recorded all the same: the scale decides
    # what "hydrophobic" means per residue, so it decides the number.
    "hydrophobicity_scale": "EisenbergWeiss",
}


def check_defaults():
    """Fail if the installed pyKVFinder's defaults are not the ones recorded.

    A parameter that changed under us would silently become an undocumented
    choice, and every row of data/parameters.csv that says
    default_de_la_herramienta would be a false statement about the run.
    """
    import inspect
    sig = inspect.signature(pyKVFinder.run_workflow).parameters
    wrong = {k: (v, sig[k].default) for k, v in DEFAULTS.items()
             if k in sig and sig[k].default != v}
    if wrong:
        sys.exit(f"error: pyKVFinder {pyKVFinder.__version__} does not have "
                 f"the defaults this pipeline records as its own. "
                 f"{{parameter: (recorded, installed)}} = {wrong}. Update "
                 f"data/parameters.csv in the same commit as this dict.")


def count_hydrogens(path):
    n = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                el = line[76:78].strip().upper()
                name = line[12:16].strip().upper()
                if el in ("H", "D") or (not el and name.startswith(("H", "D"))):
                    n += 1
    return n


def run(path, out_dir, depth=False):
    hydrogens = count_hydrogens(path)
    if hydrogens:
        sys.exit(f"error: {path} still holds {hydrogens} hydrogens. The "
                 f"policy is that hydrogens come off EVERY structure before "
                 f"cavity detection, crystals and models alike, because "
                 f"6CHJ has none and so removing is the only treatment that "
                 f"does not force them to be modelled somewhere. Strip them "
                 f"first (make_structures.py) rather than measuring a "
                 f"cavity narrowed by atoms nobody observed.")

    res = pyKVFinder.run_workflow(str(path), include_depth=depth,
                                  include_hydropathy=depth)
    name = Path(path).stem
    if res is None or res.ncav == 0:
        print(f"{name}: pyKVFinder found NO cavity")
        return name, 0

    summary = out_dir / f"{name}_cavities.tsv"
    extra = ["max_depth_a", "avg_depth_a", "avg_hydropathy"] if depth else []
    with open(summary, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["object", "cavity", "volume_a3", "area_a2",
                    "n_interface_residues", "interface_residues"] + extra)
        for cav in sorted(res.residues, key=lambda c: -res.volume[c]):
            residues = res.residues[cav]
            label = ";".join(f"{r[2]}{r[0]}" for r in residues)
            row = [name, cav, res.volume[cav], res.area[cav],
                   len(residues), label]
            if depth:
                row += [res.max_depth[cav], res.avg_depth[cav],
                        res.avg_hydropathy.get(cav, "")]
            w.writerow(row)

    if depth:
        # The cavity POINTS, one PDB atom each, carrying depth in the
        # B-factor column and hydropathy in the occupancy column. This is
        # what lets a per-RESIDUE depth be read without re-deriving
        # pyKVFinder's grid transform by hand, which would be
        # reimplementing the tool.
        res.export(str(out_dir / f"{name}_cavity_points.pdb"))

    long = out_dir / f"{name}_residues.tsv"
    with open(long, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["object", "cavity", "chain", "position", "residue"])
        for cav in sorted(res.residues):
            for r in res.residues[cav]:
                w.writerow([name, cav, r[1], r[0], r[2]])

    (out_dir / f"{name}_volumes.json").write_text(
        json.dumps({"volume": {k: float(v) for k, v in res.volume.items()},
                    "area": {k: float(v) for k, v in res.area.items()},
                    "ncav": int(res.ncav), "pykvfinder": pyKVFinder.__version__,
                    "parameters": DEFAULTS}, indent=1))

    print(f"{name}: {res.ncav} cavities. By volume: " + ", ".join(
        f"{c} {res.volume[c]:.1f} A3" for c in
        sorted(res.volume, key=lambda c: -res.volume[c])[:6]))
    return name, res.ncav


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdb", nargs="+")
    ap.add_argument("--out", default="results/cavities")
    ap.add_argument("--depth", action="store_true",
                    help="also compute depth and hydropathy per cavity point "
                         "and export the points. Depth is the variable that "
                         "may separate positions INSIDE one cavity, which is "
                         "what membership and volume cannot do")
    args = ap.parse_args()
    check_defaults()
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"pyKVFinder {pyKVFinder.__version__}, all parameters at the "
          f"tool's defaults: {DEFAULTS}")
    for path in args.pdb:
        run(path, out_dir, depth=args.depth)


if __name__ == "__main__":
    main()
