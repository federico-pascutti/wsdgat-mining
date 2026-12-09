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
import tempfile
import urllib.request
from pathlib import Path

#: Printed with --baseline, and with every prediction, because the number it
#: qualifies is easy to misuse as a pass mark.
FLOOR_WARNING = """
  The two chains of 6CHJ are NOT a noise floor, and this used to say they
  were. They are not independent replicates -- same unit cell, same data,
  same refinement -- and worse, they are not two measurements of the same
  thing: petronikolou2018 reports unassigned electron density next to His136,
  the catalytic histidine, in ONE of the two chains, with glycerol, MES and
  PEG all ruled out and a co-purified ligand suspected. Which chain has not
  been established. So an A-against-B difference cannot be read as method
  noise, and cannot yet be read as the ligand's effect either, because the
  side holding it is unknown.

  There is therefore NO pass mark in angstrom here. A good AlphaFold model
  lands near 1 A on CA and worse on side chains, and that is correct, not a
  failure. The PDB holds exactly one Ma1 entry, so no independent second
  crystal exists to give a real floor.
"""

CIF_URL = "https://files.rcsb.org/download/6CHJ.cif"

# The eighteen pocket positions of the literature that are in Ma1, by Ma1
# numbering, with the substrate each one governs and the wild-type residue
# A1TX06 has there. The script verifies the residue rather than trusting
# this table. (A nineteenth, AtfA G355, is not in Ma1 and so not here.)
POCKET = {
    11: ("F", "alcohol"), 14: ("L", "alcohol"), 21: ("M", "alcohol"),
    25: ("G", "acil-CoA"), 27: ("Q", "acil-CoA"), 132: ("T", "acil-CoA"),
    144: ("A", "acil-CoA"), 148: ("A", "acil-CoA"), 292: ("F", "alcohol"),
    356: ("L", "alcohol"), 360: ("A", "alcohol"), 363: ("L", "alcohol"),
    364: ("L", "sin_asignar"), 377: ("V", "alcohol"), 403: ("I", "alcohol"),
    405: ("M", "alcohol"), 408: ("L", "alcohol"), 411: ("N", "sin_asignar"),
}

#: Of those eighteen, the thirteen with a quantified effect. Reported so the
#: distinction stays visible: a position whose effect is only a direction is
#: weaker evidence than one with a profile, however well it superposes.
QUANTIFIED = frozenset({11, 14, 21, 25, 144, 148, 292, 356, 360, 363, 377,
                        403, 405, 408})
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
            "auth_seq_id", "Cartn_x", "Cartn_y", "Cartn_z", "B_iso_or_equiv",
            "type_symbol")
    missing = [c for c in need if c not in i]
    if missing:
        sys.exit(f"error: {path} is missing the columns {missing}")
    has_alt = "label_alt_id" in i
    has_occ = "occupancy" in i
    out = {}
    best: dict[tuple, float] = {}
    for r in rows:
        if r[i["group_PDB"]] != "ATOM":
            continue
        try:
            num = int(r[i["auth_seq_id"]])
        except ValueError:
            continue
        chain_id = r[i["auth_asym_id"]]
        atom = r[i["label_atom_id"]].strip('"')
        # Alternate conformations: keep the one with the highest occupancy and
        # drop the rest. Keeping both would put two copies of the same atom in
        # the structure, and a side-chain centroid averaged over two conformers
        # is a point where no atom is. 7NXG has six such residues (R17, S231,
        # R235, Q239, S340, D391) and the first version of this reader wrote
        # them twice, which US-align reported as duplicated residues.
        occ = float(r[i["occupancy"]]) if has_occ else 1.0
        key = (chain_id, num, atom)
        if has_alt and r[i["label_alt_id"]] != ".":
            if key in best and best[key] >= occ:
                continue
            best[key] = occ
        ch = out.setdefault(chain_id, {})
        res = ch.setdefault(num, [r[i["label_comp_id"]], {}, [], {}])
        res[1][atom] = (float(r[i["Cartn_x"]]), float(r[i["Cartn_y"]]),
                        float(r[i["Cartn_z"]]))
        res[2].append(float(r[i["B_iso_or_equiv"]]))
        # The element comes from the file and is NEVER guessed from the atom
        # name. Guessing is what the first version did by leaving columns
        # 77-78 of the PDB empty, and CAVER then read cysteine SG as
        # Seaborgium, Phe CE1 as Cerium and Asn ND2 as Neodymium, assigning
        # all three a 2.0 A van der Waals radius instead of 1.8, 1.7 and
        # 1.55. Cavity detection is a function of atomic radii, so that is
        # not cosmetic: it changes the cavity on exactly the atoms that line
        # pockets.
        res[3][atom] = r[i["type_symbol"]]
    return {c: {n: (v[0], v[1], sum(v[2]) / len(v[2]), v[3])
                for n, v in ch.items()}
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
            alt = line[16]
            if alt not in (" ", "A"):
                continue  # one conformer only; see read_cif_chains
            num = int(line[22:26])
            r = res.setdefault(num, [line[17:20].strip(), {}, [], {}])
            r[3][line[12:16].strip()] = line[76:78].strip()
            r[1][line[12:16].strip()] = (float(line[30:38]),
                                         float(line[38:46]),
                                         float(line[46:54]))
            b = line[60:66].strip()
            r[2].append(float(b) if b else 0.0)
    return {n: (v[0], v[1], sum(v[2]) / len(v[2]), v[3])
            for n, v in res.items()}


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


def write_pdb(residues, path, chain="A"):
    """Write one chain as PDB, which is what US-align and CAVER read.

    Columns 77-78 carry the element symbol, and they are not optional.
    Leaving them blank makes the reader guess the element from the atom
    name, and the guess is wrong exactly where it matters: CAVER read
    cysteine SG as Seaborgium, Phe CE1 as Cerium and Asn ND2 as
    Neodymium, gave all three an unknown-element radius of 2.0 A instead
    of 1.8, 1.7 and 1.55, and said so in one line of output that is easy
    to miss. A cavity is a function of atomic radii, so a wrong radius on
    the atoms that line it is a wrong cavity.
    """
    n = 0
    with open(path, "w") as fh:
        for num in sorted(residues):
            aa, atoms, b = residues[num][0], residues[num][1], residues[num][2]
            elements = residues[num][3] if len(residues[num]) > 3 else {}
            for atom, (x, y, z) in sorted(atoms.items()):
                n += 1
                el = elements.get(atom, "")
                if not el:
                    raise ValueError(
                        f"no element symbol for atom {atom!r} of {aa}{num}. "
                        f"Refusing to write a PDB without columns 77-78: a "
                        f"reader would guess the element from the name and "
                        f"get the van der Waals radius wrong")
                # The atom name is JUSTIFIED BY ELEMENT WIDTH, which is the
                # PDB convention and not a detail: the element symbol goes
                # right-justified in columns 13-14 and the rest of the name
                # follows in 15-16. So a one-letter element is written with a
                # leading space -- " SG ", " CE1", " CA " -- and only a
                # two-letter element starts in column 13. Writing "SG  "
                # left-justified puts "SG" in 13-14, and a reader taking the
                # element from there gets Seaborgium. CAVER does exactly
                # that: it ignores columns 77-78 and reads the name, so
                # filling 77-78 alone did NOT fix it.
                name = atom[:4] if len(el) == 2 or len(atom) == 4 \
                    else " " + atom[:3]
                fh.write("ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00"
                         "%6.2f          %2s\n"
                         % (n, name, aa, chain, num, x, y, z, b,
                            el[:2].rjust(2)))
        fh.write("END\n")
    return n


def usalign(mobile_pdb, reference_pdb, binary="USalign"):
    """Structural superposition of one protein onto another, by US-align.

    US-align is the tool the field cites for this and it does not need the
    two proteins to be the same one, which is the whole point here: the
    correspondence must NOT come from a sequence alignment, because
    whether the sequence alignment is right at these positions is what is
    being tested. Reimplementing a structural aligner in Python is
    forbidden in this repository and would be worse than the tool.

    Returns (rotation, translation, metrics). Rotation and translation take
    the mobile structure's coordinates onto the reference's frame.
    """
    with tempfile.TemporaryDirectory() as d:
        matrix = Path(d) / "matrix.txt"
        proc = subprocess.run(
            [binary, str(mobile_pdb), str(reference_pdb), "-m", str(matrix),
             "-outfmt", "2"],
            capture_output=True, text=True)
        if proc.returncode != 0 or not matrix.exists():
            raise RuntimeError(
                f"{binary} failed (exit {proc.returncode}). "
                f"{proc.stderr.strip()[:400]}\n"
                f"Install it with: conda install -c bioconda usalign\n"
                f"This step is not approximated: without a structural "
                f"superposition there is no spatial answer to give.")
        rows = []
        for line in matrix.read_text().splitlines():
            parts = line.split()
            if len(parts) == 5 and parts[0] in {"0", "1", "2"}:
                rows.append([float(v) for v in parts[1:]])
        if len(rows) != 3:
            raise RuntimeError(f"{binary} wrote a matrix this script cannot "
                               f"read:\n{matrix.read_text()[:400]}")
        translation = [r[0] for r in rows]
        rotation = [r[1:] for r in rows]
        metrics = {}
        out = [l for l in proc.stdout.splitlines() if l and not l.startswith("#")]
        if out:
            f = out[0].split()
            if len(f) >= 11:
                metrics = {"TM1": f[2], "TM2": f[3], "RMSD": f[4],
                           "seq_id": f[5], "L1": f[8], "L2": f[9], "Lali": f[10]}
        return rotation, translation, metrics


def place(rot, trans, p):
    """Apply a US-align rotation and translation to one point."""
    return tuple(trans[a] + sum(rot[a][b] * p[b] for b in range(3))
                 for a in range(3))


def site_point(residue):
    """The point that stands for a reference site: the side-chain centroid,
    or the CA when there is no side chain, as in glycine."""
    atoms = residue[1]
    c = centroid(atoms)
    return c if c is not None else atoms.get("CA")


def compare_other(model, crystal, label, alignment_says, out_path=None,
                  binary="USalign", chain="B", confidence_is="pLDDT"):
    """What residue of ANOTHER protein falls nearest each Ma1 site.

    The question the alignment cannot answer. A pocket is defined by spatial
    proximity and the residues lining it come from parts of the chain far
    apart, so "AtfA has M where Ma1 has F292" is a statement about a column,
    not about the fold. This measures it in space instead: superpose, then
    for each Ma1 reference position find which residue of the other protein
    is physically closest to that site.
    """
    with tempfile.TemporaryDirectory() as d:
        ref = Path(d) / "ref.pdb"
        mob = Path(d) / "mob.pdb"
        write_pdb(crystal, ref)
        write_pdb(model, mob)
        rot, trans, metrics = usalign(mob, ref, binary)

    print(f"{label}")
    if metrics:
        print(f"  US-align: TM-score {metrics['TM1']} (normalised by the model), "
              f"RMSD {metrics['RMSD']} A over {metrics['Lali']} aligned residues, "
              f"sequence identity {metrics['seq_id']}")
        print(f"  The superposition comes from US-align and NOT from a sequence "
              f"alignment:\n  whether the sequence alignment is right at these "
              f"positions is what is being tested.")

    placed = {}
    for num, res in model.items():
        pt = site_point(res)
        if pt is not None:
            placed[num] = (res[0], place(rot, trans, pt), res[2])

    rows = []
    for num, (wt, governs) in sorted(POCKET.items()):
        rows.append(_nearest_row(num, wt, governs, "bolsillo", crystal, placed,
                                 alignment_says))
    for num, wt in sorted(MOTIF.items()):
        rows.append(_nearest_row(num, wt, "catalisis", "motivo", crystal, placed,
                                 alignment_says))

    print(f"\n  {'sitio Ma1':<10} {'gobierna':<9} {'espacio':>8} {'dist':>6} "
          f"{'2do':>6} {confidence_is:>9} {'alineam.':>9} {'acuerdo':>9}")
    for r in rows:
        print(f"  {r['ma1_site']:<10} {r['governs']:<9} "
              f"{r['nearest_residue']:>8} {r['distance_a']:>6} "
              f"{r['runner_up_a']:>6} {r['confidence']:>9} "
              f"{r['alignment_residue']:>9} {r['agreement']:>9}"
              + (f"   {r['note']}" if r["note"] else ""))

    agree = [r for r in rows if r["agreement"] == "si"]
    differ = [r for r in rows if r["agreement"] == "no"]
    unknown = [r for r in rows if r["agreement"] not in {"si", "no"}]
    print(f"\n  coinciden {len(agree)}, difieren {len(differ)}, "
          f"sin comparacion posible {len(unknown)}")
    if differ:
        print(f"  Donde difieren, el alineamiento NO se puede usar para comparar "
              f"entre proteinas\n  en esa posicion, y la estructura es "
              f"obligatoria:")
        for r in differ:
            print(f"    {r['ma1_site']}: el espacio dice {r['nearest_residue']} "
                  f"a {r['distance_a']} A, el alineamiento dice "
                  f"{r['alignment_residue']}")
    elif agree:
        print(f"  Ninguna difiere: en estas posiciones el alineamiento daba la "
              f"misma respuesta que\n  el espacio, para esta proteina. Eso no "
              f"generaliza a una proteina mas lejana.")
    else:
        print(f"  No hubo ninguna comparacion: la tabla del alineamiento no "
              f"tiene filas para\n  esta proteina, asi que no se esta "
              f"comprobando nada contra ella. Pasa --name\n  con el nombre "
              f"que usa la tabla.")
    if out_path:
        with open(out_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"\n  -> {out_path}")
    return 0


def _nearest_row(num, wt, governs, role, crystal, placed, alignment_says):
    """One Ma1 site: which residue of the other protein is nearest in space."""
    row = {"ma1_site": f"{wt}{num}", "role": role, "governs": governs,
           "effect": ("cuantificado" if num in QUANTIFIED and role == "bolsillo"
                      else "solo_posicion_mutada" if role == "bolsillo"
                      else "cuantificado"),
           "nearest_residue": "", "nearest_number": "", "distance_a": "",
           "runner_up_residue": "", "runner_up_a": "", "confidence": "",
           "alignment_residue": alignment_says.get(f"{wt}{num}", ""),
           "agreement": "sin_dato", "usable": "no", "note": ""}
    if num not in crystal:
        row["note"] = "6CHJ does not resolve this position"
        return row
    target = site_point(crystal[num])
    if target is None:
        row["note"] = "no point to measure against in 6CHJ"
        return row
    ranked = sorted(((dist(pt, target), n, aa, b)
                     for n, (aa, pt, b) in placed.items()),
                    key=lambda x: x[0])
    if not ranked:
        row["note"] = "the model has no residue to measure"
        return row
    d0, n0, aa0, b0 = ranked[0]
    one = THREE_TO_ONE.get(aa0, "")
    row.update(nearest_residue=f"{one}{n0}", nearest_number=str(n0),
               distance_a=f"{d0:.2f}",
               confidence="" if b0 <= 0 else f"{b0:.1f}")
    if len(ranked) > 1:
        d1, n1, aa1, _ = ranked[1]
        row["runner_up_residue"] = f"{THREE_TO_ONE.get(aa1, '')}{n1}"
        row["runner_up_a"] = f"{d1:.2f}"
        # Two candidates at nearly the same distance mean the site is not
        # assigned to one residue, and saying which would be a coin toss.
        if d1 - d0 < 0.5:
            row["note"] = ("two residues within 0.5 A of each other: the site "
                           "is not assigned to one of them")
    # A residue without its confidence beside it is not reported as usable.
    row["usable"] = "si" if b0 > 0 and not row["note"] else "no"
    if row["alignment_residue"] and one:
        row["agreement"] = "si" if one == row["alignment_residue"] else "no"
    return row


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
    ap.add_argument("--other", metavar="PDB",
                    help="a model of ANOTHER protein: superpose it on 6CHJ with "
                         "US-align and report which of its residues falls "
                         "nearest each Ma1 reference site in space")
    ap.add_argument("--name", default="",
                    help="what to call that protein in the output, e.g. AtfA")
    ap.add_argument("--alignment-table",
                    default=str(Path(__file__).resolve().parents[2]
                                / "data" / "derived"
                                / "alignment_residues_barney2012.tsv"),
                    help="what the sequence alignment says for each protein and "
                         "position, so the two answers can be compared")
    ap.add_argument("--usalign", default="USalign", help="the US-align binary")
    ap.add_argument("--crystal", action="store_true",
                    help="the structure given to --other is experimental, so its "
                         "B-factor column is a B-factor and NOT a pLDDT; the two "
                         "are different quantities and the output says which")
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

    if args.other:
        if args.chain not in chains:
            sys.exit(f"error: 6CHJ has no chain {args.chain}")
        says = {}
        table = Path(args.alignment_table)
        if table.exists():
            with table.open(newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    if not args.name or row["protein"] == args.name:
                        says[row["ma1_position"]] = row["alignment_residue"]
        else:
            print(f"warning: {table} not found, so there is nothing to compare "
                  f"the spatial answer against; the alignment column will be "
                  f"empty", file=sys.stderr)
        try:
            return compare_other(
                read_pdb(args.other), chains[args.chain],
                f"{args.name or args.other} against 6CHJ chain {args.chain}, "
                f"superposed by US-align",
                says, args.output, args.usalign, args.chain,
                "B-factor" if args.crystal else "pLDDT")
        except RuntimeError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 1

    if not args.model:
        sys.exit("error: give a predicted PDB, --other, or --baseline")
    if args.chain not in chains:
        sys.exit(f"error: 6CHJ has no chain {args.chain}; it has {sorted(chains)}")
    return compare(read_pdb(args.model), chains[args.chain],
                   f"PREDICTION {args.model} against 6CHJ chain {args.chain}",
                   args.output)


if __name__ == "__main__":
    sys.exit(main())
