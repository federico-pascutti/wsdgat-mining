#!/usr/bin/env python3
"""Is pLDDT a proxy for "the crystal would not resolve this residue"?

WHY THIS IS THE DECIDING TEST. Truncating a model to the crystal's resolved
residues restored both the cavity volume and the depth ordering in Ma1, but
a new sequence has no crystal to be truncated to, so the truncation
validates and does not produce. The way out, if it exists, is that the
crystal fails to resolve those residues BECAUSE THEY ARE DISORDERED, and
AlphaFold predicts disorder as low pLDDT. If the residues the crystal does
not resolve are the low-pLDDT ones, the trim stops needing a crystal.

THE TWO READINGS, fixed before the run:
  1. They separate cleanly -> pLDDT is a proxy for "the crystal would not
     resolve this", the trim needs no crystal, and the deliverable is
     possible for a new sequence.
  2. They overlap -> that way out is dead, and it has to be said.

NO THRESHOLD IS CHOSEN HERE. What is reported is whether a separating value
EXISTS and where it would fall, with the error it makes in each direction.
Picking one is not this script's decision.

The rank statistic (AUC) is reported because it needs no threshold at all:
it is the probability that a residue the crystal fails to resolve has a
lower pLDDT than one it resolves, ties counted as half. 0.5 is no
information and 1.0 is perfect separation.

The pLDDT is read from the B-factor column of the model, which the
truncation preserves byte for byte precisely so that this test is possible.
"""

import argparse
import collections
import csv
import glob
import itertools
import os
import re
import statistics
import sys
from pathlib import Path

#: Which residues each crystal fails to resolve, and the model it is
#: compared with. Written out as ranges rather than read from the crystal,
#: so that the file states what was pre-registered on 2026-12-09 and a
#: later change to a structure file cannot silently move the test.
MISSING = {
    ("ma1_maquaeolei", "6CHJ_A"): "1, 169-198, 219-225, 296-308, 341-348",
    ("ma1_maquaeolei", "6CHJ_B"): "169-190, 217-225, 296-308",
    ("atfa_abaylyi", "7NXG_A"): "166-217, 295-298, 357-366, 452-458",
}


def expand(spec):
    out = set()
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            lo, hi = part.split("-")
            out |= set(range(int(lo), int(hi) + 1))
        else:
            out.add(int(part))
    return out


def plddt(pdb):
    """{resnum: pLDDT}. ColabFold writes one value per residue, repeated on
    every atom of it, so the mean over atoms IS that value; it is asserted
    rather than assumed."""
    acc = collections.defaultdict(set)
    with open(pdb) as fh:
        for line in fh:
            if line.startswith("ATOM"):
                acc[int(line[22:26])].add(float(line[60:66]))
    for num, values in acc.items():
        if len(values) != 1:
            sys.exit(f"error: {pdb} residue {num} carries {len(values)} "
                     f"different B-factors, so that column is not a "
                     f"per-residue pLDDT and this test does not apply")
    return {n: next(iter(v)) for n, v in acc.items()}


def auc(low, high):
    """P(a removed residue scores below a kept one), ties as half."""
    wins = sum((1.0 if a < b else 0.5 if a == b else 0.0)
               for a, b in itertools.product(low, high))
    return wins / (len(low) * len(high))


def separator(removed, kept):
    """Every cut that could be drawn, and the error it makes each way.

    Returns the cut with the fewest residues misplaced in total, and
    whether a PERFECT one exists. No cut is adopted: the caller reports
    where it would fall.
    """
    best = None
    for cut in sorted({round(v, 2) for v in removed + kept}):
        # "below the cut" predicts the crystal would not resolve it.
        missed = sum(1 for v in removed if v >= cut)   # removed, not caught
        wrong = sum(1 for v in kept if v < cut)        # kept, caught anyway
        if best is None or missed + wrong < best[1] + best[2]:
            best = (cut, missed, wrong)
    perfect = max(removed) < min(kept)
    return best, perfect


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", default="results/models")
    ap.add_argument("--out", default="data/derived/plddt_vs_crystal.tsv")
    args = ap.parse_args()

    rows = []
    for (enz, crystal), spec in MISSING.items():
        prefix = "Ma1" if enz == "ma1_maquaeolei" else "AtfA"
        gone = expand(spec)
        for pdb in sorted(glob.glob(
                f"{args.models}/{enz}/*/{prefix}_*_unrelaxed_rank_00*.pdb")):
            stem = os.path.basename(pdb)[:-4]
            values = plddt(pdb)
            removed = [v for n, v in values.items() if n in gone]
            kept = [v for n, v in values.items() if n not in gone]
            assert len(removed) == len(gone & set(values)), stem
            (cut, missed, wrong), perfect = separator(removed, kept)
            rows.append({
                "reference_enzyme": enz,
                "crystal": crystal,
                "model": stem,
                "rank": re.search(r"rank_(\d+)", stem).group(1),
                "n_unresolved_in_crystal": len(removed),
                "n_resolved_in_crystal": len(kept),
                "unresolved_plddt_median": f"{statistics.median(removed):.1f}",
                "unresolved_plddt_min": f"{min(removed):.1f}",
                "unresolved_plddt_max": f"{max(removed):.1f}",
                "resolved_plddt_median": f"{statistics.median(kept):.1f}",
                "resolved_plddt_min": f"{min(kept):.1f}",
                "resolved_plddt_max": f"{max(kept):.1f}",
                # The overlap, two ways round, so neither direction hides.
                "unresolved_above_min_resolved":
                    sum(1 for v in removed if v >= min(kept)),
                "resolved_below_max_unresolved":
                    sum(1 for v in kept if v <= max(removed)),
                "auc_no_threshold": f"{auc(removed, kept):.3f}",
                "a_perfect_separator_exists": "si" if perfect else "no",
                "best_cut_would_fall_at": f"{cut:.1f}",
                "unresolved_missed_by_that_cut": missed,
                "resolved_caught_by_that_cut": wrong,
            })

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {args.out}: {len(rows)} rows\n")

    for key in sorted({(r["reference_enzyme"], r["crystal"]) for r in rows}):
        here = [r for r in rows if (r["reference_enzyme"], r["crystal"]) == key]
        print(f"=== {key[0]} vs {key[1]}: "
              f"{here[0]['n_unresolved_in_crystal']} unresolved, "
              f"{here[0]['n_resolved_in_crystal']} resolved")
        for r in here:
            print(f"  rank_{r['rank']}: unresolved "
                  f"{r['unresolved_plddt_median']:>5} "
                  f"({r['unresolved_plddt_min']}-{r['unresolved_plddt_max']})"
                  f"   resolved {r['resolved_plddt_median']:>5} "
                  f"({r['resolved_plddt_min']}-{r['resolved_plddt_max']})"
                  f"   AUC {r['auc_no_threshold']}"
                  f"   perfect cut: {r['a_perfect_separator_exists']}"
                  f"   best cut {r['best_cut_would_fall_at']} misses "
                  f"{r['unresolved_missed_by_that_cut']} of "
                  f"{r['n_unresolved_in_crystal']} and catches "
                  f"{r['resolved_caught_by_that_cut']} of "
                  f"{r['n_resolved_in_crystal']}")
        aucs = [float(r["auc_no_threshold"]) for r in here]
        print(f"  AUC over the five: {min(aucs):.3f}-{max(aucs):.3f}, "
              f"median {statistics.median(aucs):.3f}\n")


if __name__ == "__main__":
    main()
