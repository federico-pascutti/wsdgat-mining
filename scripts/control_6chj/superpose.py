#!/usr/bin/env python3
"""Positive control: does a predicted structure put the pocket where the
crystal has it?

Measures the deviation, in angstrom, of each pocket position of Ma1 between
a predicted model and the 6CHJ crystal (petronikolou2018). It reports the
global RMSD too, but the global RMSD is not the answer: a model can have a
good global fit and a wrong pocket, which is exactly the failure this
control exists to catch.

No threshold is hardcoded, because a threshold in angstrom would be a
number with no derivation. Instead the script offers a floor measured from
the data itself: 6CHJ holds two copies of the protein, chains A and B, so
--baseline measures the A-against-B deviation at the same positions.

READ THE WARNING THAT FLOOR PRINTS. The two chains are NOT independent
replicates: same crystal, same unit cell, same diffraction data, and
possibly restrained towards each other during refinement. Their agreement
(0.20 A median at the pocket) is a floor of the floor, not the
reproducibility of the experiment, and a prediction must NOT be judged
against it. A good AlphaFold model of a protein like this lands around
1 A on the CA and worse on the side chains, several-fold above 0.20, and
THAT IS NOT A FAILURE. Used as a pass mark, 0.20 A would throw away a
correct prediction, which would be a worse error than having no control.

Stdlib only, so it runs in Colab, here, or anywhere.

Usage, in Colab after ColabFold has written its PDB:

    python superpose.py ma1_relaxed_rank_001_*.pdb
    python superpose.py --baseline        # the crystal against itself
"""

import argparse
import csv
import math
import subprocess
import sys
import urllib.request
from pathlib import Path

#: Printed with --baseline, and with every prediction, because the number it
#: qualifies is easy to misuse as a pass mark.
FLOOR_WARNING = """FLOOR OF THE FLOOR: 6CHJ chain {a} against chain {b}.

  These two chains are NOT independent replicates. They come from the same
  crystal, the same unit cell and the same diffraction data, and two copies
  in one asymmetric unit are often restrained towards each other while the
  structure is refined, which makes them resemble each other by
  construction. (6CHJ's entry declares no NCS restraints, but it does not
  declare their absence either.) So what follows is the smallest deviation
  the data can show, not the reproducibility of the experiment.

  DO NOT USE IT AS A PASS MARK. A good AlphaFold model of a protein of this
  size lands around 1 A on the CA and worse on the side chains, several
  times this floor, and that is a correct prediction and not a failure.
  There is no second crystal of Ma1 to give an independent floor: a search
  of the PDB on 2026-12-08 for UniProt A1TX06 returns exactly one entry,
  6CHJ, so the independent second floor this control would want does not
  exist.

  What the floor is good for: a prediction deviating by tens of angstrom at
  a position, or one whose pocket deviates far more than its global RMSD,
  has a problem the global number hid. That is what this control catches."""

CIF_URL = "https://files.rcsb.org/download/6CHJ.cif"

# The thirteen pocket positions that carry a quantified effect, by Ma1
# numbering, with the substrate each one governs and the wild-type residue
# the sequence of A1TX06 has there. The script verifies the residue rather
# than trusting this table.
POCKET = {
    11: ("F", "alcohol"), 14: ("L", "alcohol"), 21: ("M", "alcohol"),
    25: ("G", "acil-CoA"), 144: ("A", "acil-CoA"), 292: ("F", "alcohol"),
    356: ("L", "alcohol"), 360: ("A", "alcohol"), 363: ("L", "alcohol"),
    377: ("V", "alcohol"), 403: ("I", "alcohol"), 405: ("M", "alcohol"),
    408: ("L", "alcohol"),
}
# The catalytic motif, reported alongside but counted apart: PF03007 is
# defined around it, so it is nearly invariant and tells us little about
# whether the pocket was predicted well.
MOTIF = {135: "H", 136: "H", 140: "D", 141: "G"}

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}
BACKBONE = {"N", "CA", "C", "O", "OXT"}


# ---------------------------------------------------------------- parsing

def read_cif_chains(path):
    """Return {chain: {resnum: (aa, {atom: (x, y, z)}, b_mean)}} from the
    _atom_site loop of an mmCIF file. A minimal reader: this file has one
    such loop and the columns are named, so nothing is positional."""
    cols, rows, inloop = [], [], False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1])
                inloop = True
                continue
            if inloop:
                if not s or s.startswith("#") or s.startswith("_"):
                    break
                rows.append(s.split())
    i = {c: n for n, c in enumerate(cols)}
    need = ("group_PDB", "label_atom_id", "label_comp_id", "auth_asym_id",
            "auth_seq_id", "Cartn_x", "Cartn_y", "Cartn_z", "B_iso_or_equiv")
    missing = [c for c in need if c not in i]
    if missing:
        sys.exit(f"error: 6CHJ.cif is missing the columns {missing}")
    out = {}
    for r in rows:
        if r[i["group_PDB"]] != "ATOM":
            continue
        try:
            num = int(r[i["auth_seq_id"]])
        except ValueError:
            continue
        ch = out.setdefault(r[i["auth_asym_id"]], {})
        res = ch.setdefault(num, [r[i["label_comp_id"]], {}, []])
        atom = r[i["label_atom_id"]].strip('"')
        res[1][atom] = (float(r[i["Cartn_x"]]), float(r[i["Cartn_y"]]),
                        float(r[i["Cartn_z"]]))
        res[2].append(float(r[i["B_iso_or_equiv"]]))
    return {c: {n: (v[0], v[1], sum(v[2]) / len(v[2])) for n, v in ch.items()}
            for c, ch in out.items()}


def read_pdb(path):
    """Return {resnum: (aa, {atom: (x, y, z)}, b_mean)} for the first chain
    of a PDB file. In an AlphaFold or ColabFold model the B-factor column
    holds the pLDDT, which is why it is carried through."""
    res, chain = {}, None
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            ch = line[21]
            if chain is None:
                chain = ch
            if ch != chain:
                continue
            num = int(line[22:26])
            r = res.setdefault(num, [line[17:20].strip(), {}, []])
            r[1][line[12:16].strip()] = (float(line[30:38]),
                                         float(line[38:46]),
                                         float(line[46:54]))
            b = line[60:66].strip()
            r[2].append(float(b) if b else 0.0)
    return {n: (v[0], v[1], sum(v[2]) / len(v[2])) for n, v in res.items()}


# ------------------------------------------------------- superposition

def _jacobi(a, sweeps=100):
    """Eigenvalues and eigenvectors of a small symmetric matrix, by Jacobi
    rotations. Stdlib only: no numpy, so this runs wherever Python does."""
    n = len(a)
    a = [row[:] for row in a]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(sweeps):
        off = sum(a[i][j] ** 2 for i in range(n) for j in range(i + 1, n))
        if off < 1e-20:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-18:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = (1 if theta >= 0 else -1) / (abs(theta) + math.sqrt(theta * theta + 1))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p], v[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    return [a[i][i] for i in range(n)], v


def kabsch(mob, ref):
    """Rotation and translation that best fit `mob` onto `ref`, by the
    quaternion method: the best rotation is the eigenvector of the largest
    eigenvalue of a symmetric 4x4 built from the correlation matrix."""
    n = len(mob)
    cm = [sum(p[k] for p in mob) / n for k in range(3)]
    cr = [sum(p[k] for p in ref) / n for k in range(3)]
    m = [[p[k] - cm[k] for k in range(3)] for p in mob]
    r = [[p[k] - cr[k] for k in range(3)] for p in ref]
    s = [[sum(m[i][a] * r[i][b] for i in range(n)) for b in range(3)] for a in range(3)]
    sxx, sxy, sxz = s[0]
    syx, syy, syz = s[1]
    szx, szy, szz = s[2]
    k = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    vals, vecs = _jacobi(k)
    best = max(range(4), key=lambda i: vals[i])
    q = [vecs[i][best] for i in range(4)]
    norm = math.sqrt(sum(x * x for x in q))
    w, x, y, z = (c / norm for c in q)
    rot = [
        [w * w + x * x - y * y - z * z, 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), w * w - x * x + y * y - z * z, 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), w * w - x * x - y * y + z * z],
    ]
    return rot, cm, cr


def apply(rot, cm, cr, p):
    d = [p[k] - cm[k] for k in range(3)]
    return tuple(sum(rot[a][b] * d[b] for b in range(3)) + cr[a] for a in range(3))


def dist(a, b):
    return math.sqrt(sum((a[k] - b[k]) ** 2 for k in range(3)))


def centroid(atoms, exclude=BACKBONE):
    pts = [v for k, v in atoms.items() if k not in exclude]
    if not pts:
        return None
    return tuple(sum(p[k] for p in pts) / len(pts) for k in range(3))


# ------------------------------------------------------------- the control

def compare(model, crystal, label, out_path=None, confidence_is="pLDDT"):
    common = sorted(set(model) & set(crystal))
    checked, mismatched = [], []
    for n in common:
        a = THREE_TO_ONE.get(model[n][0])
        b = THREE_TO_ONE.get(crystal[n][0])
        if a is None or b is None:
            continue
        (checked if a == b else mismatched).append(n)
    if mismatched:
        print(f"error: the two structures disagree on the residue at "
              f"{len(mismatched)} positions, first few {mismatched[:8]}.\n"
              f"       The numbering does not line up, so no deviation "
              f"measured here would mean anything. Stopping.", file=sys.stderr)
        return 1
    print(f"{label}")
    print(f"  {len(checked)} positions resolved in both and carrying the same "
          f"residue; 6CHJ leaves 169-189, 217-224 and 296-307 unresolved")

    pocket_nums = set(POCKET)
    fits = {}
    for name, keep in (("todas las CA", checked),
                       ("nucleo, sin las 13", [n for n in checked if n not in pocket_nums])):
        pairs = [(model[n][1]["CA"], crystal[n][1]["CA"]) for n in keep
                 if "CA" in model[n][1] and "CA" in crystal[n][1]]
        rot, cm, cr = kabsch([p for p, _ in pairs], [q for _, q in pairs])
        rmsd = math.sqrt(sum(dist(apply(rot, cm, cr, p), q) ** 2
                             for p, q in pairs) / len(pairs))
        fits[name] = (rot, cm, cr, rmsd, len(pairs))
        print(f"  RMSD global sobre {name}: {rmsd:.2f} A over {len(pairs)} CA")
    print("  El RMSD global no es la respuesta. El ajuste 'nucleo, sin las 13'")
    print("  es el honesto para el bolsillo: si se ajusta incluyendo las 13,")
    print("  parte del error del bolsillo se absorbe en la rotacion.")
    if confidence_is == "pLDDT":
        print("\n  Para leer los desvios: un modelo bueno de AlphaFold de una "
              "proteina de\n  este tamano anda por el orden de 1 A en CA y peor "
              "en cadena lateral.\n  El piso de 0,20 A que da --baseline son dos "
              "cadenas del MISMO cristal,\n  no replicas independientes: es un "
              "piso del piso y NO es una nota de\n  aprobacion. Un desvio de ~1 A "
              "aca es una prediccion correcta.")

    rot, cm, cr, _, _ = fits["nucleo, sin las 13"]
    rows = []
    for num, (wt, governs) in sorted(POCKET.items()):
        extra = [(num, wt, governs, "bolsillo")]
        for n, wt_, gov, role in extra:
            if n not in model or n not in crystal:
                rows.append(dict(position=f"{wt_}{n}", role=role, governs=gov,
                                 ca_deviation="", side_chain_deviation="",
                                 confidence="", usable="no",
                                 note="not resolved in both structures"))
                continue
            mm, cc = model[n], crystal[n]
            ca = dist(apply(rot, cm, cr, mm[1]["CA"]), cc[1]["CA"]) \
                if "CA" in mm[1] and "CA" in cc[1] else None
            sm, sc = centroid(mm[1]), centroid(cc[1])
            side = dist(apply(rot, cm, cr, sm), sc) if sm and sc else None
            plddt = mm[2]
            # A residue without its confidence beside it is not reported.
            # A residue without its confidence beside it is not reported.
            # In --baseline the column is the crystal's B-factor, which is a
            # different quantity from a pLDDT and must not be read as one.
            usable = "si" if plddt > 0 or confidence_is != "pLDDT" else "no"
            rows.append(dict(
                position=f"{wt_}{n}", role=role, governs=gov,
                ca_deviation="" if ca is None else f"{ca:.2f}",
                side_chain_deviation="" if side is None else f"{side:.2f}",
                confidence="" if plddt <= 0 else f"{plddt:.1f}",
                usable=usable,
                note="" if plddt > 0 else "no confidence in the B-factor "
                     "column: a residue without its confidence is not reported"))
    for num, wt in sorted(MOTIF.items()):
        if num not in model or num not in crystal:
            continue
        mm, cc = model[num], crystal[num]
        ca = dist(apply(rot, cm, cr, mm[1]["CA"]), cc[1]["CA"])
        sm, sc = centroid(mm[1]), centroid(cc[1])
        rows.append(dict(position=f"{wt}{num}", role="motivo", governs="catalisis",
                         ca_deviation=f"{ca:.2f}",
                         side_chain_deviation="" if not (sm and sc)
                         else f"{dist(apply(rot, cm, cr, sm), sc):.2f}",
                         confidence="" if mm[2] <= 0 else f"{mm[2]:.1f}",
                         usable="si" if mm[2] > 0 else "no", note=""))

    width = max(len(r["position"]) for r in rows)
    print(f"\n  {'pos':<{width}}  {'gobierna':<9} {'CA (A)':>7} {'cadena lat. (A)':>16} "
          f"{confidence_is:>10}")
    for r in rows:
        print(f"  {r['position']:<{width}}  {r['governs']:<9} "
              f"{r['ca_deviation']:>7} {r['side_chain_deviation']:>16} "
              f"{r['confidence']:>10}"
              + ("   " + r["note"] if r["note"] else ""))
    done = [r for r in rows if r["ca_deviation"] and r["role"] == "bolsillo"]
    if done:
        ca = sorted(float(r["ca_deviation"]) for r in done)
        print(f"\n  las {len(done)} del bolsillo: CA mediana {ca[len(ca)//2]:.2f} A, "
              f"peor {ca[-1]:.2f} A")
    if out_path:
        with open(out_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"\n  -> {out_path}")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("model", nargs="?", help="PDB predicted by ColabFold or ESMFold")
    ap.add_argument("--cif", default="6chj.cif", help="6CHJ mmCIF; downloaded if absent")
    ap.add_argument("--chain", default="B", help="chain of 6CHJ to compare against (default B)")
    ap.add_argument("--baseline", action="store_true",
                    help="compare the crystal's two chains against each other: "
                         "the floor the experiment reproduces for this protein")
    ap.add_argument("-o", "--output", help="write the table as TSV")
    args = ap.parse_args()

    cif = Path(args.cif)
    if not cif.exists():
        print(f"downloading 6CHJ -> {cif}")
        try:
            req = urllib.request.Request(
                CIF_URL, headers={"User-Agent": "wsdgat-mining/0.1"})
            with urllib.request.urlopen(req, timeout=120) as r, open(cif, "wb") as fh:
                fh.write(r.read())
        except Exception as exc:  # some sandboxes give python no DNS; curl works
            print(f"  urllib failed ({exc}); trying curl")
            if subprocess.run(["curl", "-fsS", "-A", "wsdgat-mining/0.1",
                               "-o", str(cif), CIF_URL]).returncode != 0:
                cif.unlink(missing_ok=True)
                sys.exit(f"error: could not fetch {CIF_URL}. Download it by hand "
                         f"and pass it with --cif.")
    chains = read_cif_chains(cif)

    if args.baseline:
        if len(chains) < 2:
            sys.exit("error: 6CHJ has only one chain here, no floor to measure")
        a, b = sorted(chains)[:2]
        return compare(chains[a], chains[b], FLOOR_WARNING.format(a=a, b=b),
                       args.output, confidence_is="B-factor")

    if not args.model:
        sys.exit("error: give a predicted PDB, or --baseline")
    if args.chain not in chains:
        sys.exit(f"error: 6CHJ has no chain {args.chain}; it has {sorted(chains)}")
    return compare(read_pdb(args.model), chains[args.chain],
                   f"PREDICTION {args.model} against 6CHJ chain {args.chain}",
                   args.output)


if __name__ == "__main__":
    sys.exit(main())
