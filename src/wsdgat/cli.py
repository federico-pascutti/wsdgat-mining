"""Command line: `wsdgat <command>`."""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from . import __version__, curated, fetch
from .cluster import cluster_sequences, summarize
from .motif import screen
from .provenance import write_table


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


def cmd_count(args) -> int:
    """How many UniProt entries carry the domain. One request, no download."""
    n = fetch.count_uniprot(args.pfam, reviewed_only=args.reviewed)
    print(f"{args.pfam}: {n} UniProtKB entries"
          f"{' (reviewed only)' if args.reviewed else ''}")
    return 0


def cmd_fetch(args) -> int:
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    text = fetch.stream_uniprot_tsv(args.pfam, reviewed_only=args.reviewed,
                                    taxon=args.taxon)
    (out / f"{args.pfam}_uniprot.tsv").write_text(text)
    seqs, prov = fetch.parse_uniprot_tsv(text)
    fetch.write_fasta(seqs, out / f"{args.pfam}.fasta", prov)
    write_table(list(prov.values()), out / f"{args.pfam}_provenance.tsv")
    print(f"{len(seqs)} sequences -> {out}/{args.pfam}.fasta")
    return 0


def cmd_screen(args) -> int:
    seqs = fetch.read_fasta(args.fasta)
    rows = [screen(acc, s, min_length=args.min_length, max_length=args.max_length,
                   require_motif=not args.keep_motifless) for acc, s in seqs.items()]
    kept = {r.accession: seqs[r.accession] for r in rows if r.passed}
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    fetch.write_fasta(kept, out)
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
    dropped = len(rows) - len(kept)
    print(f"{len(kept)} of {len(rows)} sequences kept ({dropped} dropped) -> {out}")
    for reason in sorted({r.reason for r in rows if not r.passed}):
        n = sum(1 for r in rows if r.reason == reason)
        print(f"  {n:>6}  {reason}")
    return 0


def cmd_cluster(args) -> int:
    seqs = fetch.read_fasta(args.fasta)
    prov = {}
    if args.provenance:
        from .provenance import read_table
        prov = {r.accession: r for r in read_table(args.provenance)}
    clusters = cluster_sequences(seqs, min_identity=args.identity,
                                 min_coverage=args.coverage, backend=args.backend,
                                 threads=args.threads)
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    reps = {c.representative: seqs[c.representative] for c in clusters}
    fetch.write_fasta(reps, out, prov or None)

    summaries = summarize(clusters, prov)
    with open(out.with_suffix(".clusters.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["representative", "size", "n_environmental", "source_dbs",
                    "genome_types", "biomes", "organisms", "members"])
        for s in summaries:
            w.writerow([s.representative, s.size, s.n_environmental,
                        ";".join(s.source_dbs), ";".join(s.genome_types),
                        ";".join(s.biomes), ";".join(s.organisms[:5]),
                        ";".join(s.members)])
    mixed = sum(s.spans_environments for s in summaries)
    print(f"{len(seqs)} sequences -> {len(clusters)} clusters at {args.identity:.0%} identity")
    print(f"  largest cluster: {summaries[0].size} members" if summaries else "")
    if mixed:
        print(f"  {mixed} clusters pool more than one biome (see the biomes column)")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="wsdgat", description=__doc__)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    v = sub.add_parser("validate-data", help="check the curated tables")
    v.add_argument("--data-dir", default=None)
    v.set_defaults(func=cmd_validate_data)

    c = sub.add_parser("count", help="how many UniProt entries carry the domain")
    c.add_argument("--pfam", default="PF03007")
    c.add_argument("--reviewed", action="store_true")
    c.set_defaults(func=cmd_count)

    f = sub.add_parser("fetch", help="download the domain's sequences from UniProt")
    f.add_argument("--pfam", default="PF03007")
    f.add_argument("--reviewed", action="store_true")
    f.add_argument("--taxon", default=None, help="restrict to an NCBI taxonomy id")
    f.add_argument("-o", "--output", default="results/raw")
    f.set_defaults(func=cmd_fetch)

    s = sub.add_parser("screen", help="filter by length, ambiguity and HHxxxDG motif")
    s.add_argument("fasta")
    s.add_argument("-o", "--output", default="results/screened.fasta")
    s.add_argument("--min-length", type=int, default=250)
    s.add_argument("--max-length", type=int, default=700)
    s.add_argument("--keep-motifless", action="store_true",
                   help="keep sequences without the motif, flagged in the report")
    s.set_defaults(func=cmd_screen)

    k = sub.add_parser("cluster", help="collapse redundancy, keeping provenance")
    k.add_argument("fasta")
    k.add_argument("-o", "--output", default="results/representatives.fasta")
    k.add_argument("--identity", type=float, default=0.99)
    k.add_argument("--coverage", type=float, default=0.80)
    k.add_argument("--provenance", default=None, help="provenance TSV from `fetch`")
    k.add_argument("--backend", default="auto", choices=["auto", "mmseqs", "python"])
    k.add_argument("--threads", type=int, default=0)
    k.set_defaults(func=cmd_cluster)

    args = p.parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, FileNotFoundError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
