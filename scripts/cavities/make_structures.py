#!/usr/bin/env python3
"""Write one hydrogen-free PDB per chain, which is what every cavity tool
reads here.

THE HYDROGEN POLICY, which is settled and applies to everything: hydrogens
are removed from EVERY structure, crystal or model, before any cavity
detection. 6CHJ has none at all, so removing is the only treatment that
does not force hydrogens to be modelled somewhere; and at 7NXG's 1.95 A
they are not observed -- that needs about 1.2 A or better -- so its 3,059
are riding hydrogens added during refinement
-- a decision of the depositors rather than a measurement. Running two
objects as deposited compares refinement choices. This is recorded as a
deliberate deviation from "as deposited", not as the file speaking for
itself.

For a relaxed ColabFold or ESMFold model the same applies, and the order
matters: relaxation fixes the side chains and the hydrogens it adds come
off AFTERWARDS. They are two independent steps and are not merged.

HETATM is not read at all, so waters, the six chlorides of 6CHJ and the
myristic acid of 7NXG are out. That is the same selection CAVER got from
include_residue_names 20_AA: the question is where the ligand GOES, so the
cavity must not be filled by the ligand that occupies it. It also means
7NXG's cavities are measured on a chain whose pocket is empty, while the
protein is in the CLOSED conformation it adopts with the ligand bound.

Usage:
    python make_structures.py 6CHJ.cif A B :: 7NXG.cif A
    python make_structures.py --out DIR 6CHJ.cif A
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "control_6chj"))
import superpose  # noqa: E402

#: Elements that are hydrogen. Deuterium is included because a neutron or
#: joint refinement deposits D, and it is a hydrogen by any question this
#: pipeline asks.
HYDROGEN = {"H", "D"}


def residues_of(pdb):
    """The residue numbers one PDB resolves, for --restrict-to."""
    nums = set()
    with open(pdb) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                nums.add(int(line[22:26]))
    return nums


def strip_hydrogens(chain):
    """Drop every hydrogen atom, returning (chain, kept, removed).

    The element comes from the file's type_symbol and is never guessed from
    the atom name: an atom named HG is mercury in one residue and a gamma
    hydrogen in another.
    """
    out, kept, removed = {}, 0, 0
    for num, (aa, atoms, b, elements) in chain.items():
        keep_atoms, keep_el = {}, {}
        for atom, xyz in atoms.items():
            el = elements.get(atom, "")
            if el.upper() in HYDROGEN:
                removed += 1
                continue
            keep_atoms[atom] = xyz
            keep_el[atom] = el
            kept += 1
        if keep_atoms:
            out[num] = (aa, keep_atoms, b, keep_el)
    return out, kept, removed


def residues_above(pdb, cut):
    """The residues of a model whose pLDDT is at or above `cut`.

    FOR THE SWEEP, AND NO VALUE IS ADOPTED. Trimming a model by pLDDT is
    the only trim a new sequence could have, since it has no crystal to be
    trimmed to, and the question is whether the answer is FLAT over a range
    of cuts or has a cliff. Sweeping is not choosing: the curve is reported
    and the cut stays undecided. The pLDDT is read from the B-factor
    column, which these filters preserve byte for byte.
    """
    keep = set()
    with open(pdb) as fh:
        for line in fh:
            if line.startswith("ATOM") and float(line[60:66]) >= cut:
                keep.add(int(line[22:26]))
    return keep


def filter_pdb(src, dest, allowed=None):
    """Copy a PDB keeping only wanted residues, LINE FOR LINE.

    Used for the predicted models, and deliberately not routed through
    read_pdb/write_pdb: rewriting would average the B-factor column over
    each residue, and in a ColabFold model that column is the per-residue
    pLDDT. A filter that silently coarsens its input is worse than no
    filter. Hydrogens go by element symbol, as everywhere else.

    Returns (residues kept, atoms kept, hydrogens removed, residues dropped).
    """
    kept_res, kept_atoms, hydrogens, dropped = set(), 0, 0, {}
    out = []
    with open(src) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            num = int(line[22:26])
            if line[76:78].strip().upper() in HYDROGEN:
                hydrogens += 1
                continue
            if allowed is not None and num not in allowed:
                dropped[num] = line[17:20].strip()
                continue
            kept_res.add(num)
            kept_atoms += 1
            out.append(line)
    with open(dest, "w") as fh:
        fh.writelines(out)
        fh.write("END\n")
    return kept_res, kept_atoms, hydrogens, dropped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spec", nargs="+",
                    help="CIF path followed by its chains; groups split by ::")
    ap.add_argument("--out", default=".", help="directory for the PDB files")
    ap.add_argument("--min-plddt", type=float, default=None,
                    help="keep only residues whose pLDDT is at or above "
                         "this, for the sweep. NO value is adopted: the "
                         "whole curve is reported")
    ap.add_argument("--restrict-to", metavar="PDB",
                    help="keep only the residues this PDB resolves. This is "
                         "the truncation test and nothing else: the two "
                         "chains of 6CHJ do not model the same residues, so "
                         "comparing their cavities compares two models of "
                         "different completeness as well as two chains. "
                         "Truncating the fuller one to the sparser one's "
                         "residue set removes that difference and leaves the "
                         "chain identity as the only variable. It is the "
                         "INPUT that is truncated; no pyKVFinder parameter "
                         "moves")
    ap.add_argument("--suffix", default="",
                    help="appended to the output file name, e.g. _truncated")
    args = ap.parse_args()

    groups, current = [], []
    for token in args.spec:
        if token == "::":
            if current:
                groups.append(current)
            current = []
            continue
        current.append(token)
    if current:
        groups.append(current)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    allowed = (residues_of(args.restrict_to) if args.restrict_to else None)
    if args.min_plddt is not None and allowed is not None:
        sys.exit("error: --restrict-to and --min-plddt are two different "
                 "trims and must not be combined in one file, or the result "
                 "cannot say which of them produced it")

    # A PDB input is filtered line for line; a CIF is parsed and rewritten.
    # Every PDB token, from every group: a flat list of PDB files is one
    # group, and taking only its first element silently processed one of
    # five models and reported success.
    pdbs = [t for g in groups for t in g if t.lower().endswith(".pdb")]
    for src in pdbs:
        src = Path(src)
        dest = out_dir / f"{src.stem}{args.suffix}.pdb"
        here = (residues_above(src, args.min_plddt)
                if args.min_plddt is not None else allowed)
        kept, atoms, hydrogens, dropped = filter_pdb(src, dest, here)
        note = ""
        if here is not None:
            missing = sorted(here - kept)
            note = (f", dropped {len(dropped)} residues"
                    + (f"; the reference resolves {len(missing)} this file "
                       f"does not" if missing else ""))
        print(f"{dest}: {len(kept)} residues, {atoms} atoms, "
              f"{hydrogens} hydrogens removed{note}")
    groups = [[t for t in g if not t.lower().endswith(".pdb")]
              for g in groups]
    groups = [g for g in groups if g]

    for group in groups:
        cif, chains = Path(group[0]), group[1:]
        if not chains:
            sys.exit(f"error: no chain named for {cif}")
        parsed = superpose.read_cif_chains(cif)
        for chain in chains:
            if chain not in parsed:
                sys.exit(f"error: {cif} has no chain {chain}; it has "
                         f"{sorted(parsed)}")
            residues, kept, removed = strip_hydrogens(parsed[chain])
            if allowed is not None:
                dropped = sorted(set(residues) - allowed)
                # Said out loud, every one of them, before the file is
                # written: a truncation that does not name what it removed
                # is indistinguishable from a bug.
                print(f"  --restrict-to {args.restrict_to}: dropping "
                      f"{len(dropped)} residues "
                      f"{', '.join(f'{residues[n][0]}{n}' for n in dropped)}")
                if missing:
                    print(f"  NOTE: the reference resolves {len(missing)} "
                          f"residues this chain does not "
                          f"({', '.join(map(str, missing))}), so the two sets "
                          f"are not identical even after truncation")
                residues = {n: v for n, v in residues.items() if n in allowed}
                kept = sum(len(v[1]) for v in residues.values())
                missing = sorted(allowed - set(residues))
            path = out_dir / f"{cif.stem.lower()}_{chain}{args.suffix}.pdb"
            n = superpose.write_pdb(residues, path, chain=chain)
            print(f"{path}: {len(residues)} residues, {kept} atoms written, "
                  f"{removed} hydrogens removed")
            assert n == kept, (n, kept)


if __name__ == "__main__":
    main()
