"""Command line: `wsdgat <command>`.

Only the steps no standard tool does. Downloading is curl's job, clustering is
mmseqs2's, alignment MAFFT's, trimming trimAl's and the tree FastTree's; see
pipeline.sh.
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

from . import __version__, curated
from .clades import (conservation, median, nested_clades, read_tree,
                     support_values)
from .cluster import Cluster, prefer_representatives, summarize
from .fetch import parse_uniprot_tsv, read_fasta, write_fasta
from .mapping import map_position, read_alignment, residue_to_column
from . import motif as motif_module
from .motif import KEPT_CHARACTERIZED, motif_class, screen
from .provenance import read_table, write_table


def cmd_validate_data(args) -> int:
    data = curated.load(args.data_dir)
    problems = curated.validate(data)
    print(curated.summary(data))
    if problems:
        print(f"\n{len(problems)} problems:", file=sys.stderr)
        for p in problems:
            print(f"  - {p}", file=sys.stderr)
        return 1
    print("\nTables are consistent.")
    return 0


def cmd_provenance_from_uniprot(args) -> int:
    """Split a UniProt TSV dump into a FASTA and a provenance table."""
    seqs, prov = parse_uniprot_tsv(Path(args.tsv).read_text())
    if not seqs:
        print("error: no rows parsed; is this a UniProt TSV with a sequence column?",
              file=sys.stderr)
        return 1
    write_fasta(seqs, args.fasta)
    write_table(list(prov.values()), args.output)
    print(f"{len(seqs)} sequences -> {args.fasta}")
    print(f"{len(prov)} provenance records -> {args.output}")
    return 0


def cmd_screen(args) -> int:
    seqs = read_fasta(args.fasta)
    enzyme_of = {} if args.no_keep_curated else curated.load(args.data_dir).enzyme_by_accession()
    rows = [screen(acc, s, min_length=args.min_length, max_length=args.max_length,
                   max_ambiguity=args.max_ambiguity,
                   characterized=acc in enzyme_of) for acc, s in seqs.items()]
    kept = {r.accession: seqs[r.accession] for r in rows if r.passed}
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(kept, out)
    with open(out.with_suffix(".screen.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["accession", "length", "motif", "motif_pattern", "catalytic_his",
                    "ambiguity", "passed", "reason"])
        for r in rows:
            w.writerow([r.accession, r.length,
                        r.motif.matched if r.motif else "",
                        r.motif.pattern if r.motif else "",
                        r.motif.catalytic_his if r.motif else "",
                        f"{r.ambiguity:.4f}", r.passed, r.reason])
    print(f"    {len(kept)} of {len(rows)} kept -> {out}")
    for reason in sorted({r.reason for r in rows if not r.passed}):
        print(f"    {sum(1 for r in rows if r.reason == reason):>8}  {reason}")
    # The motif is described, not required: PF03007 decides membership, and
    # Tgs3 is active with the second histidine replaced (rottig2013, Table 1).
    classes = Counter(motif_class(r.motif.matched if r.motif else "")
                      for r in rows if r.passed)
    print(f"    motif in the {sum(classes.values())} kept:")
    for cls in ("HH", "HQ", "other", "none"):
        if classes[cls]:
            print(f"    {classes[cls]:>8}  {cls}")
    found = sorted({enzyme_of[r.accession] for r in rows if r.accession in enzyme_of})
    print(f"    {len(found)} characterized enzymes present, all kept")
    cc = Counter(motif_class(r.motif.matched if r.motif else "")
                 for r in rows if r.accession in enzyme_of)
    print("              their motif: "
          + ", ".join(f"{n} {c}" for c, n in sorted(cc.items()) if n))
    for r in rows:
        if r.reason.startswith(KEPT_CHARACTERIZED):
            print(f"              {enzyme_of[r.accession]} ({r.accession}): {r.reason}")
    return 0


def cmd_join_clusters(args) -> int:
    """Carry provenance through an mmseqs2 clustering.

    mmseqs writes representative<TAB>member. It knows nothing about biomes or
    genome types, so without this step deduplication silently discards the
    environmental spread the search exists to measure.
    """
    groups: dict[str, list[str]] = {}
    with open(args.cluster_tsv) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            groups.setdefault(parts[0], []).append(parts[1])
    clusters = [Cluster(rep, members, args.identity) for rep, members in groups.items()]

    swapped = split = 0
    if not args.no_prefer_curated:
        data = curated.load(args.data_dir)
        rescued = prefer_representatives(clusters, data.enzyme_by_accession())
        new_reps = {c.representative for c in rescued}
        swapped = sum(c.representative not in new_reps for c in clusters)
        split = len(rescued) - len(clusters)
        clusters = rescued

    prov = {r.accession: r for r in read_table(args.provenance)} if args.provenance else {}
    summaries = summarize(clusters, prov)

    if args.rep_fasta:
        if not args.sequences:
            print("error: --rep-fasta needs --sequences", file=sys.stderr)
            return 1
        seqs = read_fasta(args.sequences)
        write_fasta({c.representative: seqs[c.representative] for c in clusters
                     if c.representative in seqs}, args.rep_fasta)

    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["representative", "size", "n_environmental", "source_dbs",
                    "genome_types", "biomes", "organisms", "members"])
        for s in summaries:
            w.writerow([s.representative, s.size, s.n_environmental,
                        ";".join(s.source_dbs), ";".join(s.genome_types),
                        ";".join(s.biomes), ";".join(s.organisms[:5]),
                        ";".join(s.members)])
    total = sum(s.size for s in summaries)
    mixed = sum(s.spans_environments for s in summaries)
    print(f"    {total} sequences -> {len(summaries)} clusters")
    if summaries:
        print(f"    largest cluster: {summaries[0].size} members "
              f"({summaries[0].representative})")
    if mixed:
        print(f"    {mixed} clusters pool more than one biome")
    if swapped:
        print(f"    {swapped} representatives swapped to keep a characterized enzyme")
    if split:
        print(f"    {split} characterized enzymes split out of a cluster that already "
              f"had one, so that none is collapsed away")
    if args.rep_fasta:
        print(f"    {len(summaries)} representatives -> {args.rep_fasta}")
    return 0


def cmd_map_residues(args) -> int:
    """Report what every aligned sequence has at the positions already known
    to be catalytic or to change substrate specificity."""
    aln = read_alignment(args.alignment)
    data = curated.load(args.data_dir)
    wanted = [(r["enzyme_id"], r["position"], r["wt_aa"], r["region"], r["source_id"])
              for r in data.mutations]
    acc_by_enzyme = {r["enzyme_id"]: sorted(data.accessions(r["enzyme_id"]))
                     for r in data.enzymes}

    rows, missing = [], set()
    for enzyme_id, pos, wt, region, source in dict.fromkeys(wanted):
        ref = next((a for a in acc_by_enzyme.get(enzyme_id, []) if a in aln), None)
        if ref is None:
            missing.add(enzyme_id)
            continue
        try:
            m = map_position(aln, ref, int(pos))
        except ValueError as exc:
            print(f"    {enzyme_id} {wt}{pos}: {exc}", file=sys.stderr)
            continue
        if m.reference_residue != wt:
            print(f"    warning: {ref} has {m.reference_residue} at {pos}, "
                  f"the curated table says {wt}", file=sys.stderr)
        for sid, (p, aa) in sorted(m.residues.items()):
            rows.append([enzyme_id, ref, f"{wt}{pos}", region, source, m.column,
                         sid, p or "", aa, f"{m.gap_fraction:.3f}",
                         ";".join(f"{a}:{n}" for a, n in m.conservation.items())])

    if not rows:
        print("error: no reference sequence from the curated set is in the alignment",
              file=sys.stderr)
        return 1
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["enzyme_id", "reference_accession", "reference_mutation", "region",
                    "source_id", "alignment_column", "sequence", "position", "residue",
                    "gap_fraction", "column_composition"])
        w.writerows(rows)
    mapped = len({r[2] for r in rows})
    print(f"    {mapped} positions mapped across {len(aln)} sequences -> {args.output}")
    if missing:
        print(f"    {len(missing)} enzymes absent from the alignment: "
              f"{', '.join(sorted(missing))}")
    return 0


def cmd_clades(args) -> int:
    """Nested clades around each characterized enzyme, with pocket conservation.

    No minimum clade size: the walk reports what is there. It stops when a
    clade absorbs a second characterized enzyme, which is the number the
    analysis exists to produce, or at the root, or at an explicit level budget
    that is recorded as a limitation of the run.
    """
    root = read_tree(args.tree)
    data = curated.load(args.data_dir)
    enzyme_of = data.enzyme_by_accession()
    # Conservation is measured on the untrimmed alignment: trimAl removes the
    # sparse columns, which shifts the numbering and can delete a pocket
    # position outright. The trimmed alignment is what the tree was built on,
    # so that is what the per-clade IQ-TREE runs get.
    aln = read_alignment(args.alignment) if args.alignment else {}
    clade_aln = read_alignment(args.clade_alignment) if args.clade_alignment else aln

    # Pocket positions reported in the literature: every curated mutant outside
    # the catalytic motif, each mapped through the alignment from the enzyme it
    # was numbered against (G25 and A144 of petronikolou2018, the thirteen of
    # mancipe2022, A360 of barney2013, G355 of AtfA).
    positions, unmapped = [], []
    for r in data.mutations:
        if "motif" in r["region"]:
            continue
        key = (r["enzyme_id"], r["wt_aa"] + r["position"])
        if key in {(p[0], p[1]) for p in positions}:
            continue
        ref = next((a for a in sorted(data.accessions(r["enzyme_id"])) if a in aln), None)
        if ref is None:
            unmapped.append(key)
            continue
        try:
            col = residue_to_column(aln[ref], int(r["position"]))
        except (ValueError, IndexError) as exc:
            unmapped.append((*key, str(exc)))
            continue
        positions.append((r["enzyme_id"], r["wt_aa"] + r["position"], r["region"],
                          r["source_id"], ref, col))

    leaves_of = {}
    for r in data.enzymes:
        for acc in sorted(data.accessions(r["enzyme_id"])):
            if acc in aln or not aln:
                leaves_of.setdefault(r["enzyme_id"], acc)

    levels_rows, cons_rows, walked = [], [], []
    for enzyme_id, acc in sorted(leaves_of.items()):
        try:
            levels = nested_clades(root, acc, enzyme_of, enzyme_id=enzyme_id,
                                   max_levels=args.max_levels)
        except ValueError:
            continue
        walked.append((enzyme_id, acc, levels))
        for lv in levels:
            levels_rows.append([enzyme_id, acc, lv.level, lv.n_leaves,
                                lv.n_characterized, ";".join(lv.met),
                                ";".join(sorted(lv.characterized)), lv.stop_reason])
            for p_enzyme, p_label, region, source, ref, col in positions:
                c = conservation(aln, lv.leaves, col)
                aa, frac = c.majority
                cons_rows.append([enzyme_id, lv.level, lv.n_leaves, p_enzyme, p_label,
                                  region, source, ref, col + 1, aa, f"{frac:.3f}",
                                  f"{c.gap_fraction:.3f}", c.text()])

    if not walked:
        print("error: no characterized enzyme is a leaf of this tree", file=sys.stderr)
        return 1

    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["enzyme_id", "leaf", "level", "n_leaves", "n_characterized",
                    "met", "characterized_in_clade", "stop_reason"])
        w.writerows(levels_rows)
    print(f"    {len(walked)} enzymes walked, {len(levels_rows)} levels -> {args.output}")
    if args.conservation and positions:
        with open(args.conservation, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["enzyme_id", "level", "n_leaves", "position_enzyme", "position",
                        "region", "source_id", "reference", "alignment_column",
                        "majority_residue", "majority_fraction", "gap_fraction",
                        "composition"])
            w.writerows(cons_rows)
        print(f"    {len(positions)} pocket positions x {len(levels_rows)} levels "
              f"-> {args.conservation}")
    if unmapped:
        print(f"    {len(unmapped)} pocket positions not mapped: "
              + ", ".join(f"{a} {b}" for a, b, *_ in unmapped[:6]))

    # The number the analysis exists for.
    for enzyme_id, acc, levels in walked:
        last = levels[-1]
        where = f"level {last.level}, {last.n_leaves} leaves"
        if last.met:
            print(f"    {enzyme_id}: meets {', '.join(last.met)} at {where}")
        else:
            print(f"    {enzyme_id}: alone up to {where} ({last.stop_reason})")

    if args.clade_dir:
        d = Path(args.clade_dir)
        d.mkdir(parents=True, exist_ok=True)
        n = 0
        for enzyme_id, acc, levels in walked:
            for lv in levels:
                sub = {a: clade_aln[a] for a in lv.leaves if a in clade_aln}
                if len(sub) < 4:
                    continue
                write_fasta(sub, d / f"{enzyme_id}_L{lv.level}_{len(sub)}.fasta")
                n += 1
        print(f"    {n} clade alignments -> {d}/ (for per-clade branch support)")
    return 0


def cmd_clade_support(args) -> int:
    """Summarise the branch support of per-clade IQ-TREE runs.

    Support belongs to the clade it was computed on. A clade that was not run
    has no support and is reported as such, never given its neighbour's.
    """
    rows = []
    for path in sorted(args.treefiles):
        try:
            vals = support_values(read_tree(path))
        except (ValueError, OSError) as exc:
            print(f"    could not read {path}: {exc}", file=sys.stderr)
            continue
        name = Path(path).name.split(".")[0]
        parts = name.split("_L")
        enzyme_id = parts[0]
        level, _, leaves = (parts[1] if len(parts) > 1 else "").partition("_")
        strong = sum(1 for v in vals if v >= 95)
        rows.append([enzyme_id, level, leaves, len(vals),
                     f"{median(vals):.1f}" if vals else "",
                     strong, f"{strong / len(vals):.3f}" if vals else "",
                     Path(path).name])
    if not rows:
        print("error: no tree file could be read", file=sys.stderr)
        return 1
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["enzyme_id", "level", "n_leaves", "n_branches",
                    "median_support", "n_support_ge_95", "fraction_ge_95", "file"])
        w.writerows(rows)
    print(f"    {len(rows)} clades with branch support -> {args.output}")
    for r in rows:
        print(f"      {r[0]} level {r[1]}, {r[2]} leaves: median UFBoot {r[4]}, "
              f"{r[6]} of branches at 95 or above")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="wsdgat", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    v = sub.add_parser("validate-data", help="check the curated tables")
    v.add_argument("--data-dir", default=None)
    v.set_defaults(func=cmd_validate_data)

    u = sub.add_parser("provenance-from-uniprot",
                       help="split a UniProt TSV into a FASTA and a provenance table")
    u.add_argument("tsv")
    u.add_argument("--fasta", default="sequences.fasta")
    u.add_argument("-o", "--output", default="provenance.tsv")
    u.set_defaults(func=cmd_provenance_from_uniprot)

    s = sub.add_parser("screen", help="filter on length and ambiguity; report the motif")
    s.add_argument("fasta")
    s.add_argument("-o", "--output", default="screened.fasta")
    s.add_argument("--min-length", type=int, default=motif_module.MIN_LENGTH)
    s.add_argument("--max-length", type=int, default=motif_module.MAX_LENGTH)
    s.add_argument("--max-ambiguity", type=float, default=None,
                   help="screen on the ambiguity fraction too; off by default")
    s.add_argument("--no-keep-curated", action="store_true",
                   help="screen characterized enzymes like any other sequence")
    s.add_argument("--data-dir", default=None)
    s.set_defaults(func=cmd_screen)

    j = sub.add_parser("join-clusters",
                       help="carry provenance through an mmseqs2 clustering")
    j.add_argument("cluster_tsv", help="mmseqs *_cluster.tsv")
    j.add_argument("--provenance", default=None)
    j.add_argument("--identity", type=float, default=0.99)
    j.add_argument("-o", "--output", default="clusters.tsv")
    j.add_argument("--sequences", default=None, help="FASTA the clustering ran on")
    j.add_argument("--rep-fasta", default=None,
                   help="write the representative sequences here")
    j.add_argument("--no-prefer-curated", action="store_true",
                   help="do not promote characterized enzymes to representative")
    j.add_argument("--data-dir", default=None)
    j.set_defaults(func=cmd_join_clusters)

    m = sub.add_parser("map-residues",
                       help="what each sequence has at the known key positions")
    m.add_argument("alignment")
    m.add_argument("--data-dir", default=None)
    m.add_argument("-o", "--output", default="key_residues.tsv")
    m.set_defaults(func=cmd_map_residues)

    c = sub.add_parser("clades", help="nested clades around each characterized enzyme")
    c.add_argument("tree", help="Newick tree over the representatives")
    c.add_argument("--alignment", default=None,
                   help="untrimmed alignment, for mapping and conservation")
    c.add_argument("--clade-alignment", default=None,
                   help="the alignment the tree was built on, written per clade")
    c.add_argument("--data-dir", default=None)
    c.add_argument("-o", "--output", default="clade_levels.tsv")
    c.add_argument("--conservation", default=None,
                   help="write pocket-position conservation per level here")
    c.add_argument("--clade-dir", default=None,
                   help="write one alignment per level here, for IQ-TREE")
    c.add_argument("--max-levels", type=int, default=None,
                   help="compute budget; recorded as a limitation, not a criterion")
    c.set_defaults(func=cmd_clades)

    cs = sub.add_parser("clade-support",
                        help="summarise per-clade IQ-TREE branch support")
    cs.add_argument("treefiles", nargs="+")
    cs.add_argument("-o", "--output", default="clade_support.tsv")
    cs.set_defaults(func=cmd_clade_support)

    args = p.parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, FileNotFoundError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
