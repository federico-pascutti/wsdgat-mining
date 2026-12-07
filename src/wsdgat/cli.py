"""Command line: `wsdgat <command>`.

Only the steps no standard tool does. Downloading is curl's job, clustering is
mmseqs2's, alignment MAFFT's, trimming trimAl's and the tree FastTree's; see
pipeline.sh.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from . import __version__, curated
from .cluster import Cluster, prefer_representatives, summarize
from .fetch import parse_uniprot_tsv, read_fasta, write_fasta
from .mapping import map_position, read_alignment
from .motif import KEPT_CHARACTERIZED, screen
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
                   require_motif=not args.keep_motifless,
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
    relaxed = sum(1 for r in rows if r.passed and r.motif and r.motif.pattern == "relaxed")
    if relaxed:
        print(f"    {relaxed:>8}  kept on the relaxed motif, worth inspecting")
    found = sorted({enzyme_of[r.accession] for r in rows if r.accession in enzyme_of})
    print(f"    {len(found)} characterized enzymes present, all kept")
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

    s = sub.add_parser("screen", help="filter on length, ambiguity and HHxxxDG")
    s.add_argument("fasta")
    s.add_argument("-o", "--output", default="screened.fasta")
    s.add_argument("--min-length", type=int, default=250)
    s.add_argument("--max-length", type=int, default=700)
    s.add_argument("--max-ambiguity", type=float, default=0.02)
    s.add_argument("--keep-motifless", action="store_true",
                   help="keep sequences without the motif, flagged in the report")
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

    args = p.parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, FileNotFoundError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
