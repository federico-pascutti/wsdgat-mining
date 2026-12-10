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
from .clades import (conservation, leaf_index, median, nested_clades, read_tree,
                     support_values)
from .cluster import Cluster, prefer_representatives, summarize
from .fetch import parse_uniprot_tsv, read_fasta, write_fasta
from .figure import clade_svg, not_drawn_svg
from . import hmm
from .mapping import (Condition, column_occupancy, compare_conditions,
                      map_position, read_alignment, read_column_map,
                      residue_to_column)
from . import motif as motif_module
from .motif import KEPT_CHARACTERIZED, find_motif, motif_class, screen
from . import pocket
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


def _literature_positions(data, aln: dict[str, str]):
    """Every position the literature reports as catalytic or specificity-setting.

    One row per (enzyme, position) as the paper numbers it: G25 and A144 of
    petronikolou2018, the thirteen pocket mutants of mancipe2022, A360 of
    barney2013, and the motif positions. Each is mapped to a column through
    the enzyme it was numbered against, because that is the only thing that
    makes numbers from different papers comparable.

    Returns (positions, unmapped, enzymes_absent).
    """
    positions, unmapped, absent = [], [], set()
    seen = set()
    for r in data.mutations:
        label = r["wt_aa"] + r["position"]
        key = (r["enzyme_id"], label)
        if key in seen:
            continue
        seen.add(key)
        ref = next((a for a in sorted(data.accessions(r["enzyme_id"])) if a in aln), None)
        if ref is None:
            absent.add(r["enzyme_id"])
            continue
        try:
            col = residue_to_column(aln[ref], int(r["position"]))
        except (ValueError, IndexError) as exc:
            unmapped.append((*key, str(exc)))
            continue
        positions.append({"enzyme_id": r["enzyme_id"], "label": label,
                          "wt_aa": r["wt_aa"], "position": int(r["position"]),
                          "region": r["region"], "source_id": r["source_id"],
                          "reference": ref, "column": col})
    return positions, unmapped, absent


def cmd_map_residues(args) -> int:
    """Report what every aligned sequence has at the positions already known
    to be catalytic or to change substrate specificity.

    This table, not the tree, is what a specificity prediction is built on, so
    it carries per column what is needed to judge it: how many sequences the
    alignment gives a residue for, how many it is silent about, the majority
    residue and its share, and the whole composition.

    Every row carries a `scope`: `leida` when the alignment has a residue
    for that sequence, `sin_dato` when it has a gap. **`sin_dato` is not an
    absence and is never a reason to discard anything.** A gap says only
    that no residue of that sequence is aligned colinearly to this column;
    the site may well be occupied by another amino acid coming from
    somewhere else in the chain, which is a question for a structure
    (level 2 in docs/roadmap.md) and not for a column.
    """
    aln = read_alignment(args.alignment)
    data = curated.load(args.data_dir)
    prov = ({r.accession: r for r in read_table(args.provenance)}
            if args.provenance else {})
    positions, unmapped, missing = _literature_positions(data, aln)
    for enzyme_id, label, exc in unmapped:
        print(f"    {enzyme_id} {label}: {exc}", file=sys.stderr)

    rows = []
    for p in positions:
        m = map_position(aln, p["reference"], p["position"])
        if m.reference_residue != p["wt_aa"]:
            print(f"    warning: {p['reference']} has {m.reference_residue} at "
                  f"{p['position']}, the curated table says {p['wt_aa']}",
                  file=sys.stderr)
        counts = m.conservation
        non_gap = {a: n for a, n in counts.items() if a != "-"}
        total = sum(non_gap.values())
        top, top_n = (max(non_gap.items(), key=lambda kv: kv[1]) if non_gap
                      else ("-", 0))
        for sid, (pos_in_seq, aa) in sorted(m.residues.items()):
            rows.append([p["enzyme_id"], p["reference"], p["label"], p["region"],
                         p["source_id"], m.column + 1, sid,
                         prov[sid].tag() if sid in prov else "",
                         pos_in_seq or "", aa if pos_in_seq else "",
                         "leida" if pos_in_seq else "sin_dato",
                         m.read_in, m.without_data,
                         f"{1 - m.fraction_without_data:.3f}",
                         top, f"{top_n / total:.3f}" if total else "",
                         ";".join(f"{a}:{n}" for a, n in counts.items()
                                  if a != "-")])

    if not rows:
        print("error: no reference sequence from the curated set is in the alignment",
              file=sys.stderr)
        return 1
    # The table is a full grid and nothing is ever dropped from it: a sequence
    # the alignment is silent about is a `sin_dato` row, not a missing one. So
    # the row count is the product, and anything less is a silent discard —
    # exactly the failure this check exists to make loud.
    expected = len(positions) * len(aln)
    if len(rows) != expected:
        print(f"error: {len(rows)} rows for {len(positions)} positions x "
              f"{len(aln)} sequences; expected {expected}. Something was "
              f"dropped without saying so", file=sys.stderr)
        return 1
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["enzyme_id", "reference_accession", "reference_position", "region",
                    "source_id", "alignment_column", "sequence", "provenance_tag",
                    "position", "residue", "scope", "sequences_read",
                    "sequences_without_data", "fraction_read",
                    "majority_residue_among_read", "majority_fraction_among_read",
                    "composition_among_read"])
        w.writerows(rows)
    print(f"    {len(positions)} positions x {len(aln)} sequences = {len(rows)} rows "
          f"-> {args.output}")
    if not prov:
        print("    no provenance table given, so the tag column is empty")
    if missing:
        print(f"    {len(missing)} enzymes absent from the alignment: "
              f"{', '.join(sorted(missing))}")
    return 0


def cmd_position_stability(args) -> int:
    """Is each literature position read at the same place under every trimming?

    This is the robustness test the residue table needs, and it replaces a
    topology test: nothing downstream depends on the tree, and everything
    depends on these columns. trimAl only deletes columns, so a position
    survives unchanged unless the column holding the reference residue is one
    of the deleted ones — in which case the position silently maps onto a
    different residue and every value read at it is wrong.

    A position that is not stable across the conditions is not usable. Which
    condition gives the nicer answer is not a criterion.

    How much of the family each position answers for is reported first and
    ranked, because it bounds what level 1 can say at all: a position the
    alignment is silent about in most sequences answers for few of them. It
    is **not** a filter and nothing is rejected on it. A gap is not an
    absence — the site may be occupied by another residue from elsewhere in
    the chain — so silence marks a position as needing level 2 (a predicted
    structure superposed on the Ma1 crystal, docs/roadmap.md), not as a
    position that fails.
    """
    base = read_alignment(args.alignment)
    conditions: dict[str, Condition] = {}
    status: list[tuple[str, bool, str, str]] = []   # name, computed, source, note
    for spec in args.condition:
        name, _, paths = spec.partition("=")
        aln_path, _, cols_path = paths.partition(",")
        if not aln_path:
            print(f"error: --condition wants name=alignment[,columns], got {spec!r}",
                  file=sys.stderr)
            return 1
        kept = read_column_map(cols_path) if cols_path else None
        conditions[name] = Condition(read_alignment(aln_path), kept)
        status.append((name, True, aln_path,
                       f"{len(kept)} columns kept" if kept is not None
                       else "no column map given, so positions are re-counted"))
    for spec in args.missing_condition:
        name, _, why = spec.partition("=")
        if not name or not why:
            print(f"error: --missing-condition wants name=reason, got {spec!r}",
                  file=sys.stderr)
            return 1
        status.append((name, False, "", why))
    data = curated.load(args.data_dir)
    positions, _, _ = _literature_positions(data, base)
    if not positions:
        print("error: no literature position could be mapped in this alignment",
              file=sys.stderr)
        return 1

    names = ["untrimmed"] + list(conditions)
    results = [compare_conditions(base, conditions, p["reference"], p["position"],
                                  enzyme_id=p["enzyme_id"], label=p["label"])
               for p in positions]
    # Ordered by how much of the family the position answers for, least last.
    results.sort(key=lambda s: (-s.fraction_read, s.enzyme_id, s.label))
    role = {(p["enzyme_id"], p["label"]): p["region"] for p in positions}
    paper = {(p["enzyme_id"], p["label"]): p["source_id"] for p in positions}
    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["enzyme_id", "position", "reference", "region", "source_id",
                    "rank_by_fraction_read", "sequences_read",
                    "sequences_without_data", "sequences", "fraction_read",
                    "sequences_needing_level_2", "usable", "verdict"]
                   + [f"column_{n}" for n in names]
                   + [f"reference_residue_{n}" for n in names]
                   + [f"sequences_changed_{n}" for n in conditions]
                   + [f"sequences_compared_{n}" for n in conditions]
                   + [f"note_{n}" for n in conditions])
        for rank, s in enumerate(results, 1):
            key = (s.enzyme_id, s.label)
            w.writerow([s.enzyme_id, s.label, s.reference, role.get(key, ""),
                        paper.get(key, ""), rank, s.read_in, s.without_data,
                        s.n_sequences, f"{s.fraction_read:.4f}", s.without_data,
                        s.usable, s.verdict]
                       + [("" if s.columns[n] is None else s.columns[n] + 1)
                          for n in names]
                       + [s.reference_residue[n] for n in names]
                       + [s.changed[n] for n in conditions]
                       + [s.compared[n] for n in conditions]
                       + [s.notes.get(n, "") for n in conditions])
    # The status of every condition that was asked for, computed or not. The
    # table above has one column per condition that ran, and a reader cannot
    # tell a condition that failed from one that was never requested; this
    # file is the difference.
    meta = Path(str(args.output)).with_suffix(".meta.tsv")
    with open(meta, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["condition", "computed", "source", "note"])
        w.writerow(["untrimmed", True, str(args.alignment),
                    f"{len(base)} sequences, {len(next(iter(base.values())))} columns"])
        for name, computed, source, note in status:
            w.writerow([name, computed, source, note])

    print(f"    how much of the family each of the {len(results)} literature "
          f"positions answers for, least last -> {args.output}")
    print(f"      {'':5} {'':5} {'leida':>7} {'sin_dato':>9}")
    for rank, s in enumerate(results, 1):
        print(f"      {rank:2d}. {s.enzyme_id.split('_')[0]:>5} {s.label:<5} "
              f"{s.read_in:7d} {s.without_data:9d} = {s.fraction_read:6.1%} read  "
              f"{role.get((s.enzyme_id, s.label), ''):<22} "
              f"{paper.get((s.enzyme_id, s.label), '')}")
    print("    sin_dato is a gap: the alignment says nothing there, neither that a "
          "residue is present nor that the site is empty. Nothing is rejected on "
          "it; those sequences are the ones that need level 2 (docs/roadmap.md)")
    trimmed_out = [s for s in results if s.removed_by or s.changed_by]
    print(f"    {len(results) - len(trimmed_out)} of {len(results)} positions read "
          f"identically under {', '.join(conditions) or 'no trimming condition'}")
    for s in trimmed_out:
        rank = results.index(s) + 1
        print(f"      {s.enzyme_id} {s.label}: {s.verdict} "
              f"(rank {rank} of {len(results)} by fraction read, "
              f"{s.fraction_read:.1%})")
    if trimmed_out:
        ranks = [results.index(s) + 1 for s in trimmed_out]
        if max(ranks) - min(ranks) == len(ranks) - 1 and max(ranks) == len(results):
            print("    those are the positions the alignment is most silent about: "
                  "trimAl drops a column for being mostly gaps, which is the same "
                  "silence counted again, not a second finding")
    for name, computed, _, note in status:
        if not computed:
            print(f"    condition {name} was NOT computed: {note}")
    print(f"    condition status -> {meta}")
    return 0


# Which substrate each literature position governs, read off the assay it was
# measured in, not off the structure. mancipe2022 measured two different
# things in two different places: Figure 3 varies the acyl-CoA, Figures 1 and
# 2 vary the alcohol, and a position only speaks about the substrate whose
# assay it appeared in. Pooling them would compare a position measured
# against acyl-CoAs with a ratio measured over alcohols.
GOVERNS = {
    # Figure 3 of mancipe2022, plus petronikolou2018: the acyl-CoA site.
    ("ma1_maquaeolei", 25): "acil-CoA",
    ("ma1_maquaeolei", 27): "acil-CoA",
    ("ma1_maquaeolei", 132): "acil-CoA",
    ("ma1_maquaeolei", 144): "acil-CoA",
    ("ma1_maquaeolei", 148): "acil-CoA",
    # Figures 1 and 2 of mancipe2022, plus barney2013: the alcohol site.
    ("ma1_maquaeolei", 11): "alcohol",
    ("ma1_maquaeolei", 14): "alcohol",
    ("ma1_maquaeolei", 21): "alcohol",
    ("ma1_maquaeolei", 292): "alcohol",
    ("ma1_maquaeolei", 356): "alcohol",
    ("ma1_maquaeolei", 360): "alcohol",
    ("ma1_maquaeolei", 363): "alcohol",
    ("ma1_maquaeolei", 377): "alcohol",
    ("ma1_maquaeolei", 403): "alcohol",
    ("ma1_maquaeolei", 405): "alcohol",
    ("ma1_maquaeolei", 408): "alcohol",
    # Measured NEGATIVES, and they are still alcohol-assay results:
    # mancipe2022 reports that substitutions at A357, A359 and L364 "did not
    # significantly alter substrate selectivity toward fatty alcohols", which
    # names the assay. L364 used to be sin_asignar because it is in neither
    # digitised figure; that was about the digitisation, not about what was
    # assayed, and the paper's text settles it.
    ("ma1_maquaeolei", 357): "alcohol",
    ("ma1_maquaeolei", 359): "alcohol",
    ("ma1_maquaeolei", 364): "alcohol",
    ("atfa_abaylyi", 355): "alcohol",
}


def _governs(enzyme_id: str, position: int, region: str) -> str:
    """The substrate a position governs, or why it is not assigned.

    `catalisis` for the motif: it is not a substrate-binding position.
    `sin_asignar` when no assay in the sources pins it to one substrate --
    today that is Ma1 N411 alone: mancipe2022 made N411V and the enzyme was
    inactive and could not be assayed, so no assay ever reported on that
    position and the structure's opinion does not count. An unassigned
    position is not used in a test that is specific to one substrate.
    """
    if "motif" in region:
        return "catalisis"
    return GOVERNS.get((enzyme_id, position), "sin_asignar")


def _effect_of(data, enzyme_id: str, position: int) -> tuple[str, list[str]]:
    """How much the literature actually says about one position.

    Three values, and the difference between them decides what stage 2 can
    claim. `cuantificado`: at least one mutant at this position has a number
    with a unit. `solo_posicion_mutada`: somebody mutated it and reported a
    direction or nothing at all, which says the position matters in that one
    scaffold and no more. `ninguno`: the position is named but no mutant
    exists. A qualitative "shifts the profile" is not a magnitude.
    """
    muts = [r for r in data.mutations
            if r["enzyme_id"] == enzyme_id and int(r["position"]) == position]
    if not muts:
        return "ninguno", []
    # A measured negative and an unassayable mutant are read off the
    # effect_type column rather than off the prose of `effect`, so that a
    # reworded sentence cannot silently change what the position counts as.
    unchanged = [r for r in muts
                 if r["effect_type"] == "specificity_unchanged_data_not_shown"]
    dead = [r for r in muts
            if r["effect_type"] == "not_assayable_inactive_enzyme"]
    quantified = [f"{r['mutation']} = {r['magnitude']} {r['unit']}".strip()
                  for r in muts if r["magnitude"].strip() and r["unit"].strip()]
    # A profile counts as quantified too, and it is the commoner case: a
    # mutant whose effect is a shift in the shape of the product distribution
    # has no single number, which is why `magnitude` is empty for it.
    names = {r["mutation"] for r in muts}
    profiled: dict[str, set[str]] = {}
    for r in data.profiles:
        if r["enzyme_id"] == enzyme_id and r["variant"] in names:
            profiled.setdefault(r["variant"], set()).add(
                f"figure {r['figure']}{r['panel']}")
    for mut in sorted(profiled):
        quantified.append(f"{mut} profile ({', '.join(sorted(profiled[mut]))})")
    if quantified:
        return "cuantificado", quantified
    # Order matters, and it is from stronger evidence to weaker. A measured
    # negative outranks an unassayable mutant, which outranks "somebody
    # mutated it and said nothing": the first is a result, the second says
    # the question could not be asked, the third says nothing was reported.
    if unchanged:
        return pocket.NO_CHANGE, [
            f"{r['mutation']}: no significant change (data not shown)"
            for r in unchanged]
    if dead:
        return pocket.NOT_ASSAYABLE, [
            f"{r['mutation']}: inactive enzyme, specificity not assayable"
            for r in dead]
    return "solo_posicion_mutada", [r["mutation"] for r in muts]


def _motif_class(m: str) -> str:
    """The four constrained residues of HHxxxDG, as `HH-DG`.

    The three middle positions are not part of it: nothing constrains them,
    and folding them in would turn every ordinary sequence into its own
    variant.
    """
    return f"{m[0]}{m[1]}-{m[5]}{m[6]}"


#: The motif patterns a characterized enzyme is known to carry, keyed on the
#: four constrained positions. Anything else found in the family is a new
#: observation, not a known one, and is reported as unreported rather than
#: quietly folded into the canonical class.
REPORTED_MOTIF = {
    "HH-DG": "canonical; most characterized members (rottig2013, Table 1)",
    "HQ-NG": "Tgs3 of M. tuberculosis (HQALING): second histidine -> glutamine "
             "and aspartate -> asparagine, with DGAT activity anyway "
             "(rottig2013, Table 1)",
    "DH-DG": "Sco1280 of S. coelicolor (DHTFQDG): first histidine -> aspartate "
             "(arabolaza2008)",
    "HH-DA": "MhWS3 of M. hydrocarbonoclasticus (HHAAIDA): the closing glycine "
             "-> alanine (holtzapple2007)",
}


def cmd_motif_census(args) -> int:
    """What the whole family has where the catalytic motif sits.

    This is mining, not quality control. Röttig & Steinbüchel 2013 report the
    motif modified in 3 of 15 characterized homologues, Tgs3 among them with
    the second histidine replaced by glutamine and DGAT activity anyway. That
    is a finding about 15 proteins. The same question asked of every PF03007
    protein in UniProt is a different and bigger result, and it is the reason
    the motif is recorded and never used as a filter.

    The seven residues are read off the alignment at the columns the
    reference's motif occupies, not by matching a pattern: a pattern can only
    find what it was written to allow, so it cannot discover a variant. A
    sequence with a gap in any of the seven columns is `sin_dato` and is
    counted apart — the alignment says nothing there, which is not the same
    as an unusual residue.
    """
    aln = read_alignment(args.alignment)
    data = curated.load(args.data_dir)
    prov = ({r.accession: r for r in read_table(args.provenance)}
            if args.provenance else {})

    ref = next((a for a in sorted(data.accessions(args.reference)) if a in aln), None)
    if ref is None:
        print(f"error: no accession of {args.reference} is in the alignment",
              file=sys.stderr)
        return 1
    hits = find_motif(aln[ref].replace("-", "").replace(".", ""))
    if not hits:
        print(f"error: {args.reference} ({ref}) has no motif to read the columns "
              f"from", file=sys.stderr)
        return 1
    hit = hits[0]
    # 1-based residue numbers of the seven motif positions in the reference.
    span = [hit.start + 1 + i for i in range(len(hit.matched))]
    columns = [residue_to_column(aln[ref], n) for n in span]
    print(f"    motif columns from {args.reference} ({ref}) {hit.matched} at "
          f"{span[0]}-{span[-1]} -> alignment columns "
          f"{', '.join(str(c + 1) for c in columns)}")

    observed: dict[str, str] = {}
    for sid, seq in aln.items():
        observed[sid] = "".join(
            seq[c] if c < len(seq) and seq[c] not in "-." else "-" for c in columns)

    full = {s: m for s, m in observed.items() if "-" not in m}
    partial = {s: m for s, m in observed.items() if "-" in m}
    counts = Counter(full.values())
    by_class: Counter = Counter()
    for m, n in counts.items():
        by_class[_motif_class(m)] += n

    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["motif", "constrained_positions", "sequences",
                    "fraction_of_read", "reported_in_the_literature",
                    "reference"])
        for m, n in counts.most_common():
            key = _motif_class(m)
            w.writerow([m, key, n, f"{n / len(full):.5f}",
                        "si" if key in REPORTED_MOTIF else "no",
                        REPORTED_MOTIF.get(key, "")])
    print(f"    {len(counts)} distinct motifs over {len(full)} sequences read "
          f"-> {args.output}")
    print(f"    {len(partial)} sequences have a gap in at least one of the seven "
          f"columns: sin_dato, counted apart and not called a variant")
    for key in sorted(by_class, key=lambda k: -by_class[k])[:args.show]:
        n = by_class[key]
        print(f"      {key:<6} {n:6d} = {n / len(full):6.2%}  "
              f"{REPORTED_MOTIF.get(key, 'NOT reported in the literature')}")
    known_n = sum(n for k, n in by_class.items() if k in REPORTED_MOTIF)
    print(f"    {known_n} of {len(full)} sequences ({known_n / len(full):.2%}) "
          f"carry one of the {len(REPORTED_MOTIF)} patterns a characterized "
          f"enzyme is known to have; {len(full) - known_n} do not")
    # Position by position, because the motif is four constraints, not one.
    for name, expect, col in [("1, first H", "H", 0), ("2, second H", "H", 1),
                              ("6, D", "D", 5), ("7, G", "G", 6)]:
        c = Counter(m[col] for m in full.values())
        other = sum(n for a, n in c.items() if a != expect)
        rest = ", ".join(f"{a}:{n}" for a, n in c.most_common(6) if a != expect)
        print(f"      position {name}: {c[expect]} {expect} "
              f"({c[expect] / len(full):.2%}), {other} something else ({rest})")

    # Everything that is not the canonical HH, sequence by sequence, so an
    # unreported variant can be looked up rather than believed.
    odd = sorted((s, m) for s, m in full.items()
                 if _motif_class(m) != "HH-DG")
    if args.variants:
        with open(args.variants, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["sequence", "motif", "constrained_positions",
                        "reported_in_the_literature", "organism",
                        "provenance_tag", "characterized"])
            known = {a: e["enzyme_id"] for e in data.enzymes
                     for a in data.accessions(e["enzyme_id"])}
            for s, m in odd:
                rec = prov.get(s)
                w.writerow([s, m, _motif_class(m),
                            "si" if _motif_class(m) in REPORTED_MOTIF else "no",
                            rec.organism if rec else "", rec.tag() if rec else "",
                            known.get(s, "")])
        print(f"    {len(odd)} sequences that are not canonical HHxxxDG "
              f"-> {args.variants}")
    unreported = Counter(m for _, m in odd
                         if _motif_class(m) not in REPORTED_MOTIF)
    if unreported:
        print(f"    {sum(unreported.values())} sequences carry a pattern the "
              f"literature does not report, in {len(unreported)} variants:")
        for m, n in unreported.most_common(args.show):
            orgs = [prov[s].organism for s, mm in odd
                    if mm == m and s in prov and prov[s].organism]
            print(f"      {m}  {n:5d}  {', '.join(sorted(set(orgs))[:3]) or 'organism unknown'}")
    return 0


def _crystal_residues(path):
    """The residue names of a PDB chain, by residue number.

    Only ATOM records and only the highest-occupancy conformer, the same rule
    the cavity work uses: an alternate conformation is not a second residue.
    """
    three = {}
    best = {}
    for line in open(path):
        if not line.startswith("ATOM"):
            continue
        num = int(line[22:26])
        occ = float(line[54:60] or 1.0)
        if occ >= best.get(num, -1.0):
            best[num] = occ
            three[num] = line[17:20].strip().title()
    return three


def cmd_characterized_fasta(args) -> int:
    """The characterized enzymes' own sequences, pulled out of a FASTA.

    Matched through `curated.accessions()`, never on one column: the same
    protein is Q8GGG1 in UniProt, WP_004922247.1 in RefSeq and AAO17391 in
    GenBank, and keying on one of them silently matches nothing when the
    download came from another database.

    What it is for: an HMM of the family built from the enzymes somebody
    measured, which are full-length, so every position this project reports
    has a match state. Which enzymes are NOT in the file is printed, because
    two of the 24 have no UniProt accession and so cannot be in a UniProt
    download at all.
    """
    data = curated.load(args.data_dir)
    seqs = dict(read_fasta(args.fasta))
    found, missing = [], []
    for e in data.enzymes:
        hit = next((a for a in sorted(data.accessions(e["enzyme_id"]))
                    if a in seqs), None)
        if hit is None:
            missing.append(e["enzyme_id"])
        else:
            found.append((hit, seqs[hit], e["enzyme_id"]))
    if not found:
        print(f"error: not one characterized enzyme is in {args.fasta}",
              file=sys.stderr)
        return 1
    write_fasta({acc: seq for acc, seq, _ in found}, args.output)
    print(f"    {len(found)} of {len(data.enzymes)} characterized enzymes "
          f"-> {args.output}")
    for acc, seq, eid in found:
        print(f"      {eid:<22}{acc:<10}{len(seq):>5} aa")
    if missing:
        print(f"    {len(missing)} are not in {args.fasta} and so are not in "
              f"it: {', '.join(missing)}")
    return 0


def cmd_hmm_coverage(args) -> int:
    """Which reference positions a profile HMM has a match state for.

    This is what decides which HMM the pipeline aligns against, and it is
    not a choice of criterion: a position that falls in an insert state has
    no coordinate in that model, so the model cannot be used to read it.
    Every candidate model is reported with its count, and so is whether the
    models together leave anything uncovered.
    """
    defs = pocket.reference_positions(args.positions)
    positions = [d["position"] for d in defs]
    labels = {d["position"]: d["label"] for d in defs}

    rows = []
    per_model: dict[str, set[int]] = {}
    for spec in args.model:
        name, _, path = spec.partition("=")
        if not path:
            print(f"error: --model wants NAME=file.a2m, got {spec!r}",
                  file=sys.stderr)
            return 1
        a2m = hmm.read_a2m(path)
        if len(a2m) != 1:
            print(f"error: {path} holds {len(a2m)} sequences; the coverage of "
                  f"a model is read on the reference alone", file=sys.stderr)
            return 1
        (ref, row), = a2m.items()
        cov = hmm.coverage(row, positions)
        per_model[name] = {p for p, state in cov if state == hmm.MATCH}
        for p, state in cov:
            rows.append([name, Path(path).name, ref, labels[p], p, state,
                         "si" if state == hmm.MATCH else "no"])

    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["modelo", "archivo", "referencia", "posicion_label",
                    "posicion", "estado", "cubierta"])
        w.writerows(rows)
    print(f"    {len(rows)} rows = {len(per_model)} models x "
          f"{len(positions)} positions -> {args.output}")
    for name, covered in per_model.items():
        missing = [labels[p] for p in positions if p not in covered]
        print(f"      {name:<28}{len(covered):>3} of {len(positions)} "
              f"covered; not covered: {', '.join(missing) or 'none'}")
    # A union has to be asked for by name. Two Pfam domains of one family
    # can be used together, and whether they cover everything between them is
    # the question that decides the step; silently unioning every model asked
    # about would answer a different question, because one of them is the
    # model built to cover everything.
    for spec in args.union:
        name, _, members = spec.partition("=")
        parts = [m for m in members.split("+") if m]
        unknown = [m for m in parts if m not in per_model]
        if not parts or unknown:
            print(f"error: --union wants NAME=MODEL+MODEL over the models "
                  f"given with --model; {spec!r} names {unknown or 'nothing'}",
                  file=sys.stderr)
            return 1
        union = set().union(*(per_model[m] for m in parts))
        left = [labels[p] for p in positions if p not in union]
        print(f"      {name + ' (' + ' + '.join(parts) + ')':<28}"
              f"{len(union):>3} of {len(positions)} covered; not covered: "
              f"{', '.join(left) or 'none'}")
    return 0


def cmd_pocket_table(args) -> int:
    """THE DELIVERABLE: what a new sequence carries at every Ma1 position with
    published evidence.

    One row per (sequence, position), and nothing else. There is no score, no
    probability, no ranking, no prediction of activity, no conservative /
    non-conservative call (that needs a substitution matrix and a cut-off, and
    both are decisions), and no confidence threshold that drops a position.

    A position that falls in a gap keeps its row with `es_gap = si`. The
    alignment being silent there says only that no residue of that sequence is
    aligned colinearly to the column; it does not say the site is empty in the
    folded protein, which is the same rule as `sin_dato` everywhere else in
    this repository. Dropping the row would turn missing data into a measured
    absence.

    The positions, their pocket, their evidence category and their sources come
    from `docs/reference_positions.md`, transcribed from the papers' text; the
    correspondence comes from `mapping.map_position`, which is the alignment
    and nothing more.
    """
    aln = read_alignment(args.alignment)
    data = curated.load(args.data_dir)
    defs = pocket.reference_positions(args.positions)

    ref = next((a for a in sorted(data.accessions(args.reference))
                if a in aln), None)
    if ref is None:
        print(f"error: no accession of {args.reference} is in "
              f"{args.alignment}; the deliverable cannot be numbered without "
              f"its reference", file=sys.stderr)
        return 1
    occupancy = column_occupancy(aln)
    crystal = _crystal_residues(args.crystal) if args.crystal else {}

    # The query's residue sits NEXT TO Ma1's, because that pair is the
    # comparison the table is read for: with the three widest columns between
    # them the table could not be read in a spreadsheet at all. Same ten
    # columns, in the order they are looked at.
    header = ["secuencia_id", "posicion_ma1", "residuo_ma1",
              "residuo_secuencia", "numero_en_secuencia", "es_gap",
              "bolsillo", "evidencia", "fuentes", "ocupacion_columna"]
    # Read by name, so that reordering the header moves the columns and
    # nothing else: every index below comes from here.
    I = {name: i for i, name in enumerate(header)}
    rows = []
    disagreements = []
    for d in defs:
        m = map_position(aln, ref, d["position"])
        # Two free controls, reported and never silently corrected: the
        # alignment's reference residue and the crystal's residue must both be
        # what the verified table declares for Ma1.
        if m.reference_residue != d["one_letter"]:
            disagreements.append(
                f"{d['label']}: the verified table says "
                f"{d['residue_ma1']} and {ref} has {m.reference_residue} "
                f"in the alignment")
        if crystal and crystal.get(d["position"]) != d["residue_ma1"]:
            disagreements.append(
                f"{d['label']}: the verified table says {d['residue_ma1']} "
                f"and the crystal has "
                f"{crystal.get(d['position'], 'no residue')}")
        for sid, (pos_in_seq, aa) in sorted(m.residues.items()):
            gap = aa == "-"
            rows.append([
                sid, d["position"], d["residue_ma1"],
                "" if gap else aa,
                # Its own numbering, counted from its own residues, never the
                # alignment column.
                "" if gap else pos_in_seq,
                "si" if gap else "no",
                d["pocket"], d["evidence"], ";".join(d["sources"]),
                f"{occupancy[m.column]:.3f}",
            ])

    with open(args.output, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)
    print(f"    {len(rows)} rows = {len(aln)} sequences x {len(defs)} "
          f"positions of {args.reference} -> {args.output}")
    if disagreements:
        print("    the reference residue does not agree everywhere:",
              file=sys.stderr)
        for d in disagreements:
            print(f"      {d}", file=sys.stderr)
    else:
        print(f"    every one of the {len(defs)} reference residues agrees "
              f"with {ref}" + (" and with the crystal" if crystal else ""))

    # The per-sequence view: the same rows, grouped, so one sequence can be
    # read at a glance. It is the same data and not a second table.
    if args.by_sequence:
        by = {}
        for r in rows:
            by.setdefault(r[I["secuencia_id"]], []).append(r)
        with open(args.by_sequence, "w") as fh:
            for sid, group in by.items():
                gaps = sum(1 for r in group if r[I["es_gap"]] == "si")
                fh.write(f"# {sid}  ({len(group) - gaps} leidas, "
                         f"{gaps} en gap)\n")
                for r in group:
                    fh.write(f"  Ma1 {r[I['residuo_ma1']]}"
                             f"{r[I['posicion_ma1']]:<5} "
                             f"{r[I['bolsillo']]:<14} "
                             f"{(r[I['residuo_secuencia']] or '-'):<2} "
                             f"{(str(r[I['numero_en_secuencia']]) or '-'):<5} "
                             f"{r[I['evidencia']]}\n")
                fh.write("\n")
        print(f"    one block per sequence -> {args.by_sequence}")

    # What was mapped and what fell in a gap. Counts, never a filter: no
    # sequence and no position is dropped for having a gap.
    per_seq = Counter()
    per_pos = Counter()
    for r in rows:
        if r[I["es_gap"]] == "si":
            per_seq[r[I["secuencia_id"]]] += 1
            per_pos[f"{r[I['residuo_ma1']]}{r[I['posicion_ma1']]}"] += 1
    whole = len(aln) - len(per_seq)
    print(f"    {whole} of {len(aln)} sequences have all {len(defs)} "
          f"positions read; {len(per_seq)} have at least one gap")
    if per_pos:
        print("    the positions most often in a gap:")
        for label, n in per_pos.most_common(10):
            print(f"      {label:<6}{n:>7} sequences ({n / len(aln):.1%})")
    return 0


def cmd_key_positions(args) -> int:
    """One row per literature position: the summary that is the finding.

    `09_key_residues.tsv` is 55 MB of working material, one row per sequence
    per position. What can be read and argued over is this: nineteen rows,
    each saying what the position is, who measured it, how much of the
    family the alignment answers for there, what residues were seen, and
    whether the position survives the trimming conditions.

    It also checks the big table is complete. The table is a full grid —
    silence is a `sin_dato` row, never a missing one — so every position
    must have exactly as many rows as there are sequences. Fewer means
    something was dropped without saying so.
    """
    stable: dict[tuple[str, str], str] = {}
    if args.stability:
        for r in csv.DictReader(open(args.stability), delimiter="\t"):
            stable[(r["enzyme_id"], r["position"])] = r["usable"]

    seen: dict[tuple[str, str], dict] = {}
    counts: dict[tuple[str, str], Counter] = {}
    sequences: set[str] = set()
    with open(args.residues) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            key = (r["enzyme_id"], r["reference_position"])
            seen.setdefault(key, r)
            counts.setdefault(key, Counter())[r["scope"]] += 1
            sequences.add(r["sequence"])

    if not seen:
        print(f"error: {args.residues} holds no rows", file=sys.stderr)
        return 1
    # The number of sequences is not counted from the rows: that would be
    # circular, since a dropped row takes its sequence with it. Every row
    # carries sequences_read + sequences_without_data, which is the size of
    # the alignment the table was built from, so the file states what it
    # should contain and can be checked against itself.
    bad, totals = [], set()
    for key, c in counts.items():
        r = seen[key]
        declared = int(r["sequences_read"]) + int(r["sequences_without_data"])
        totals.add(declared)
        if sum(c.values()) != declared:
            bad.append(f"{key[0]} {key[1]}: {sum(c.values())} rows, but the row "
                       f"itself declares {declared} sequences")
        if c["leida"] != int(r["sequences_read"]):
            bad.append(f"{key[0]} {key[1]}: {c['leida']} rows say leida, but the "
                       f"row declares {r['sequences_read']} read")
    if len(totals) > 1:
        bad.append(f"the positions disagree on how many sequences there are: "
                   f"{sorted(totals)}")
    n_seq = max(totals) if totals else 0
    if len(sequences) != n_seq:
        bad.append(f"{len(sequences)} distinct sequences for {n_seq} declared")
    if bad:
        print("error: the residue table is not complete; something was dropped "
              "without saying so:", file=sys.stderr)
        for b in bad:
            print(f"    {b}", file=sys.stderr)
        return 1

    data = curated.load(args.data_dir)
    rows = []
    for (enzyme_id, label), r in seen.items():
        effect, detail = _effect_of(data, enzyme_id, int(label[1:]))
        motif = "motif" in r["region"]
        rows.append({
            "position": label,
            "reference_enzyme": enzyme_id,
            "reference_accession": r["reference_accession"],
            "source_id": r["source_id"],
            "role": "motivo" if motif else "bolsillo",
            # Every row of this table was measured by somebody. A position
            # proposed from a structure is never quantified and never lands
            # here with an effect; see wsdgat.pocket.
            "evidence": pocket.MEASURED,
            "governs": _governs(enzyme_id, int(label[1:]), r["region"]),
            "region": r["region"],
            "effect": effect,
            "effect_detail": "; ".join(detail),
            "n_leida": counts[(enzyme_id, label)]["leida"],
            "n_sin_dato": counts[(enzyme_id, label)]["sin_dato"],
            "occupancy": r["fraction_read"],
            "residues_among_read": r["composition_among_read"],
            "stable_across_trimmings": {"True": "si", "False": "no"}.get(
                stable.get((enzyme_id, label), ""), "sin probar"),
        })
    rows.sort(key=lambda d: (-float(d["occupancy"]), d["position"]))

    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"    {len(rows)} positions x {n_seq} sequences in {args.residues}, "
          f"complete -> {args.output}")

    # The list stage 2 can work with today, and nothing is widened to fill it.
    short = [d for d in rows
             if d["role"] == "bolsillo" and d["effect"] == "cuantificado"]
    print(f"    {len(short)} of {len(rows)} positions are both outside the motif "
          f"and carry a quantified effect:")
    for d in short:
        print(f"      {d['reference_enzyme'].split('_')[0]} {d['position']}: "
              f"{float(d['occupancy']):.1%} read, {d['region']}, "
              f"{d['source_id']} ({d['effect_detail']})")
    only_position = [d for d in rows if d["effect"] == "solo_posicion_mutada"]
    print(f"    {len(only_position)} positions have a mutant but no magnitude: "
          f"the position is known to matter in one scaffold and no more "
          f"({', '.join(d['position'] for d in only_position)})")
    # The two categories that are measurements and are NOT magnitudes. They
    # are printed apart from the line above, because a measured negative is
    # evidence about the position and an unassayable mutant is the absence of
    # any measurement at all. Collapsing either into "no magnitude" would
    # erase the difference.
    for effect, what in ((pocket.NO_CHANGE,
                          "assayed and NOT significantly changed (the data "
                          "are not published, so unverifiable)"),
                         (pocket.NOT_ASSAYABLE,
                          "mutant made, enzyme inactive, specificity never "
                          "assayed: NOT an absence of effect")):
        sel = [d for d in rows if d["effect"] == effect]
        if sel:
            print(f"    {len(sel)} positions {what}: "
                  f"{', '.join(d['position'] for d in sel)}")
    if len(short) < 5:
        print("    fewer than five: that is the ceiling on what stage 2 can say "
              "today, and it is a limit of the literature, not of this pipeline "
              "(see docs/roadmap.md)")
    return 0


def cmd_column_variability(args) -> int:
    """How much every alignment column varies, crudely and by clade.

    Half of the pocket map. The literature positions are a sample two
    laboratories chose; this says which columns vary at all. Which of them
    line the cavity is a structural question and is not answered here.
    """
    from .variability import read_partition, variability

    groups = None
    if args.partition:
        groups = read_partition(args.partition)
        print(f"    {len(groups)} clades over "
              f"{sum(len(v) for v in groups.values())} sequences, from "
              f"{args.partition}")
        print(f"    keyed on the smallest sub-clade holding each sequence, so "
              f"the clades are disjoint: a sequence votes once")
    try:
        cols = variability(args.alignment, groups)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    # Which columns the literature positions land in, so the two halves of
    # the map can be joined without anybody re-deriving the mapping.
    literature: dict[int, list[str]] = {}
    if args.residues:
        with open(args.residues, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                col = int(row["alignment_column"])
                tag = f"{row['enzyme_id']}:{row['reference_position']}"
                if tag not in literature.setdefault(col, []):
                    literature[col].append(tag)

    fields = ["column", "literature_position", "read", "ambiguous",
              "without_data", "occupancy", "majority", "majority_fraction",
              "n_distinct", "entropy_bits", "volume_entropy_bits",
              "character_entropy_bits", "volume_mean_a3", "volume_sd_a3",
              "volume_range_a3", "composition",
              "clades_evaluated", "clades_informative", "clades_singleton",
              "clades_fixed", "fraction_clades_fixed", "n_clade_majorities",
              "clade_entropy_bits", "clade_majorities",
              "varies_between_clades_only"]
    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields)
        w.writeheader()
        for c in cols:
            w.writerow({
                "column": c.column,
                "literature_position": ";".join(literature.get(c.column, [])),
                "read": c.read, "ambiguous": c.ambiguous,
                "without_data": c.without_data,
                "occupancy": f"{c.occupancy:.4f}",
                "majority": c.majority,
                "majority_fraction": f"{c.majority_fraction:.4f}",
                "n_distinct": c.n_distinct,
                "entropy_bits": f"{c.entropy:.4f}",
                "volume_entropy_bits": f"{c.volume_entropy:.4f}",
                "character_entropy_bits": f"{c.character_entropy:.4f}",
                "volume_mean_a3": f"{c.volume_mean:.1f}",
                "volume_sd_a3": f"{c.volume_sd:.1f}",
                "volume_range_a3": f"{c.volume_range:.1f}",
                "composition": ";".join(f"{a}:{n}" for a, n
                                        in c.composition.most_common()),
                "clades_evaluated": c.groups_evaluated,
                "clades_informative": c.groups_informative,
                "clades_singleton": c.groups_singleton,
                "clades_fixed": c.groups_fixed,
                "fraction_clades_fixed": f"{c.fraction_clades_fixed:.4f}",
                "n_clade_majorities": c.n_clade_majorities,
                "clade_entropy_bits": f"{c.clade_entropy:.4f}",
                "clade_majorities": ";".join(f"{a}:{n}" for a, n
                                             in c.group_majorities.most_common()),
                "varies_between_clades_only":
                    "si" if c.varies_between_clades_only else "no",
            })
    occupied = [c for c in cols if c.read or c.ambiguous]
    print(f"    {len(cols)} columns, {len(occupied)} with a residue in at "
          f"least one sequence -> {args.output}")
    print(f"    a gap never enters the majority, the distinct count or the "
          f"entropy: it is counted apart as without_data")

    # The distribution, because a threshold on entropy would be a number
    # with no derivation and none is chosen here.
    print("\n    crude entropy over the columns with a residue:")
    for lo, hi in ((0.0, 0.01), (0.01, 0.25), (0.25, 0.5), (0.5, 1.0),
                   (1.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 10.0)):
        n = sum(1 for c in occupied if lo <= c.entropy < hi)
        label = "exactly 0 (invariant)" if hi == 0.01 else f"{lo:.2f}-{hi:.2f}"
        print(f"      {label:>22}  {n:>6}")
    between = [c for c in occupied if c.varies_between_clades_only]
    print(f"\n    {len(between)} columns are fixed inside every clade that "
          f"could vary and yet differ between clades.")
    print(f"    That is the case the crude count cannot see, and it is why "
          f"both numbers are reported.")
    if literature:
        lit = [c for c in cols if c.column in literature]
        print(f"\n    the {len(lit)} columns the literature positions sit in:")
        print(f"      {'col':>6} {'position':<22} {'occup':>6} {'Hid':>5} "
              f"{'Hvol':>5} {'Hcar':>5} {'sdVol':>6} {'Hclade':>7}")
        for c in sorted(lit, key=lambda c: -c.entropy):
            print(f"      {c.column:>6} {';'.join(literature[c.column]):<22} "
                  f"{c.occupancy:>6.3f} {c.entropy:>5.2f} "
                  f"{c.volume_entropy:>5.2f} {c.character_entropy:>5.2f} "
                  f"{c.volume_sd:>6.1f} {c.clade_entropy:>7.2f}")
        print(f"      Hid = entropia de identidad; Hvol y Hcar sobre clases de "
              f"volumen y caracter;\n      sdVol = dispersion de volumen en A^3, "
              f"que no necesita ninguna frontera de clase")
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

    # The literature positions, mapped through the enzyme each was numbered
    # against: G25 and A144 of petronikolou2018, the thirteen of mancipe2022,
    # A360 of barney2013, and the motif positions.
    positions, unmapped, _ = _literature_positions(data, aln)
    prov = ({r.accession: r for r in read_table(args.provenance)}
            if args.provenance else {})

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
            for p in positions:
                c = conservation(aln, lv.leaves, p["column"])
                aa, frac = c.majority
                cons_rows.append([enzyme_id, lv.level, lv.n_leaves, p["enzyme_id"],
                                  p["label"], p["region"], p["source_id"],
                                  p["reference"], p["column"] + 1, aa, f"{frac:.3f}",
                                  c.n - c.without_data, c.without_data, c.text()])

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
                        "majority_residue_among_read", "majority_fraction_among_read",
                        "leaves_read", "leaves_without_data", "composition"])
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
        print(f"    {n} clade alignments -> {d}/ (under 4 leaves has no internal "
              f"branch, so it is not written)")

    # One figure per sub-clade, with no minimum size. They are informative:
    # branch support is not drawn and nothing about function or sisterhood is
    # claimed from them. The residues beside each leaf come from the
    # alignment, which is where the prediction lives.
    if args.figure_dir:
        d = Path(args.figure_dir)
        d.mkdir(parents=True, exist_ok=True)
        # One annotation column per alignment column, labelled with the first
        # enzyme that numbers it: two papers numbering the same column against
        # different proteins are one column, not two.
        by_col: dict[int, str] = {}
        for p in positions:
            # Short enzyme name: the header is rotated, and a full enzyme_id
            # would run off the top of the page.
            by_col.setdefault(p["column"],
                              f"{p['enzyme_id'].split('_')[0]} {p['label']}")
        cols = sorted(by_col)
        col_labels = [by_col[c] for c in cols]
        n, too_big = 0, []
        for enzyme_id, acc, levels in walked:
            for lv in levels:
                if lv.node is None:
                    continue
                # A clade of thousands of leaves cannot be drawn legibly, and a
                # 200,000-pixel image is not a figure. The limit decides which
                # clades get drawn and nothing else: every clade is in
                # 10_clade_levels.tsv whatever its size, and the ones not drawn
                # are listed by name. See data/parameters.csv.
                met = ", ".join(lv.met)
                sub = (f"level {lv.level}, {lv.n_leaves} leaves, "
                       f"{lv.n_characterized} characterized"
                       + (f"; meets {met}" if met else ""))
                stem = f"{enzyme_id}_L{lv.level}_{lv.n_leaves}"
                if lv.n_leaves > args.figure_max_leaves:
                    too_big.append(f"{enzyme_id}_L{lv.level} ({lv.n_leaves} leaves)")
                    # A placeholder goes in its place, labelled on its face.
                    # Nothing is truncated: see figure.not_drawn_svg for why
                    # drawing part of a clade is not an option.
                    (d / f"{stem}_not_drawn.svg").write_text(
                        not_drawn_svg(f"{enzyme_id} ({acc})", sub, lv.n_leaves,
                                      args.figure_max_leaves))
                    continue
                labels, ann = {}, {}
                for name in lv.leaves:
                    rec = prov.get(name)
                    labels[name] = (f"{name} {rec.organism} {rec.tag()}" if rec
                                    else name)
                    seq = aln.get(name, "")
                    ann[name] = {by_col[c]: (seq[c] if c < len(seq) else "")
                                 for c in cols}
                svg = clade_svg(lv.node, f"{enzyme_id} ({acc})", labels=labels,
                                annotations=ann, positions=col_labels,
                                highlight=acc, subtitle=sub)
                (d / f"{stem}.svg").write_text(svg)
                n += 1
        print(f"    {n} clade figures -> {d}/ (informative only, no support drawn)")
        if too_big:
            (d / "not_drawn.txt").write_text(
                "Clades larger than the legibility limit of "
                f"{args.figure_max_leaves} leaves. They are analysed in the TSVs "
                "like any other; only the drawing was skipped. Each one has a "
                "*_not_drawn.svg in this directory saying so on its face: no "
                "figure here is a truncated clade.\n"
                + "\n".join(too_big) + "\n")
            print(f"    {len(too_big)} clades too large to draw legibly: a "
                  f"*_not_drawn.svg placeholder each, listed in {d}/not_drawn.txt")

    # Which sequences have a characterized enzyme anywhere near them. A
    # sequence inside no sub-clade has none, and any prediction about it is
    # extrapolation; the count is the honest size of that problem.
    if args.extrapolation:
        # A sequence counts as inside when it falls in any level of any walk,
        # which is the most generous reading: the outermost level is the one
        # where two characterized enzymes already meet. For each walk the
        # smallest level that holds the sequence is recorded, so the radius is
        # visible and not just the yes/no.
        inside: dict[str, list[str]] = {}
        nearest: dict[str, tuple[int, str]] = {}
        for enzyme_id, acc, levels in walked:
            placed: set[str] = set()
            for lv in levels:
                for name in lv.leaves:
                    if name in placed:
                        continue
                    placed.add(name)
                    inside.setdefault(name, []).append(f"{enzyme_id}:L{lv.level}")
                    if name not in nearest or lv.n_leaves < nearest[name][0]:
                        nearest[name] = (lv.n_leaves, f"{enzyme_id}:L{lv.level}")
        all_leaves = sorted(set(leaf_index(root)))
        with open(args.extrapolation, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["sequence", "in_subclade", "n_subclades",
                        "nearest_clade_leaves", "nearest_subclade", "subclades"])
            for name in all_leaves:
                hits = sorted(inside.get(name, []))
                near = nearest.get(name, (0, ""))
                w.writerow([name, bool(hits), len(hits), near[0] or "", near[1],
                            ";".join(hits)])
        outside = len(all_leaves) - len(inside)
        print(f"    {len(inside)} of {len(all_leaves)} sequences fall inside a "
              f"sub-clade -> {args.extrapolation}")
        print(f"    {outside} have no characterized enzyme in their clade: any "
              f"prediction about them is extrapolation")
        # A yes/no is worth little when one enzyme's walk reaches the whole
        # tree, because then every sequence is "inside". What carries the
        # information is how small the smallest clade holding a sequence is:
        # being inside a clade of 3 leaves with a characterized enzyme and
        # being inside one of 12,000 are not the same statement. Binned by
        # order of magnitude, which is a way of reporting a distribution and
        # not a threshold.
        bins = [(1, 10), (11, 100), (101, 1000), (1001, 10000), (10001, 10 ** 9)]
        sizes = [n for n, _ in nearest.values()]
        print("    smallest clade that holds each sequence together with a "
              "characterized enzyme:")
        for lo, hi in bins:
            k = sum(lo <= s <= hi for s in sizes)
            if k:
                top = "or more" if hi > 10 ** 8 else f"to {hi}"
                print(f"    {k:>8}  in a clade of {lo} {top} leaves")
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
    m.add_argument("--provenance", default=None,
                   help="provenance table, to carry each sequence's origin tag")
    m.add_argument("-o", "--output", default="key_residues.tsv")
    m.set_defaults(func=cmd_map_residues)

    ps = sub.add_parser("position-stability",
                        help="is each literature position read at the same place "
                             "under every trimming condition?")
    ps.add_argument("alignment", help="the untrimmed alignment")
    ps.add_argument("--condition", action="append", default=[],
                    metavar="NAME=ALIGNMENT[,COLUMNS]",
                    help="a trimmed alignment to compare against, and the file "
                         "`trimal -colnumbering` wrote for it; repeatable")
    ps.add_argument("--missing-condition", action="append", default=[],
                    metavar="NAME=REASON",
                    help="a condition that was asked for and could not be "
                         "computed, with why and after how long; it is recorded "
                         "in the .meta.tsv so a reader cannot mistake a failed "
                         "condition for one that was never requested")
    ps.add_argument("--data-dir", default=None)
    ps.add_argument("-o", "--output", default="position_stability.tsv")
    ps.set_defaults(func=cmd_position_stability)

    kp = sub.add_parser("key-positions",
                        help="one row per literature position: the summary of "
                             "the residue table, and a completeness check on it")
    kp.add_argument("residues", help="the residue table, 09_key_residues.tsv")
    kp.add_argument("--stability", default=None,
                    help="13_position_stability.tsv, for the stable column")
    kp.add_argument("--data-dir", default=None)
    kp.add_argument("-o", "--output", default="key_positions.tsv")
    kp.set_defaults(func=cmd_key_positions)

    cf = sub.add_parser("characterized-fasta",
                        help="the characterized enzymes' own sequences, "
                             "matched through every accession they are known by")
    cf.add_argument("fasta", help="a FASTA to pull them out of, 02_raw.fasta")
    cf.add_argument("--data-dir", default=None)
    cf.add_argument("-o", "--output", default="characterized.fasta")
    cf.set_defaults(func=cmd_characterized_fasta)

    hc = sub.add_parser("hmm-coverage",
                        help="which reference positions a profile HMM has a "
                             "match state for; this is what decides the model")
    hc.add_argument("--model", action="append", default=[], metavar="NAME=A2M",
                    help="an A2M of the REFERENCE aligned to one candidate "
                         "model, as hmmalign --outformat A2M writes it; "
                         "repeatable")
    hc.add_argument("--union", action="append", default=[],
                    metavar="NAME=MODEL+MODEL",
                    help="also report what two or more of those models cover "
                         "between them, for models meant to be used together")
    hc.add_argument("--positions", default=None,
                    help="the verified table; docs/reference_positions.md")
    hc.add_argument("-o", "--output", default="hmm_coverage.tsv")
    hc.set_defaults(func=cmd_hmm_coverage)

    pt = sub.add_parser("pocket-table",
                        help="THE DELIVERABLE: what every sequence carries at "
                             "the Ma1 positions with published evidence")
    pt.add_argument("alignment", help="the untrimmed alignment, 06_aln.fasta")
    pt.add_argument("--positions", default=None,
                    help="the verified table; docs/reference_positions.md")
    pt.add_argument("--reference", default="ma1_maquaeolei",
                    help="the enzyme whose numbering the table uses")
    pt.add_argument("--crystal", default=None,
                    help="a PDB of the reference, to check its residues")
    pt.add_argument("--by-sequence", default=None,
                    help="also write one block per sequence, to read at a "
                         "glance")
    pt.add_argument("--data-dir", default=None)
    pt.add_argument("-o", "--output", default="pocket_table.tsv")
    pt.set_defaults(func=cmd_pocket_table)

    mc = sub.add_parser("motif-census",
                        help="what the whole family has where the catalytic "
                             "motif sits; mining, not quality control")
    mc.add_argument("alignment", help="the untrimmed alignment")
    mc.add_argument("--reference", default="ma1_maquaeolei",
                    help="the enzyme whose motif fixes the columns to read")
    mc.add_argument("--provenance", default=None)
    mc.add_argument("--variants", default=None,
                    help="write every sequence without the canonical HH here")
    mc.add_argument("--show", type=int, default=20,
                    help="how many unreported variants to print; the file holds "
                         "all of them either way")
    mc.add_argument("--data-dir", default=None)
    mc.add_argument("-o", "--output", default="motif_census.tsv")
    mc.set_defaults(func=cmd_motif_census)

    cv = sub.add_parser("column-variability",
                        help="how much every alignment column varies, crude "
                             "and by clade; one half of the pocket map")
    cv.add_argument("alignment", help="the untrimmed alignment")
    cv.add_argument("--partition", default=None,
                    help="extrapolation table, read as a partition into clades "
                         "so related sequences do not count as independent")
    cv.add_argument("--residues", default=None,
                    help="residue table, to label the literature columns")
    cv.add_argument("-o", "--output", default="column_variability.tsv")
    cv.set_defaults(func=cmd_column_variability)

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
                   help="write one alignment per level here, if a clade is ever "
                        "published and needs its own support run")
    c.add_argument("--figure-dir", default=None,
                   help="write one SVG per sub-clade here, annotated with the "
                        "literature positions")
    c.add_argument("--provenance", default=None,
                   help="provenance table, for the tag on each leaf")
    c.add_argument("--figure-max-leaves", type=int, default=59,
                   help="clades larger than this are not drawn, only listed")
    c.add_argument("--extrapolation", default=None,
                   help="write per sequence whether it falls in any sub-clade")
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
