import collections
import random

import pytest

from wsdgat import curated
from wsdgat.cluster import cluster_python, cluster_sequences, identity, summarize
from wsdgat.motif import ambiguity_fraction, find_motif, screen
from wsdgat.provenance import Provenance, read_table, write_table

random.seed(0)
AA = "ACDEFGHIKLMNPQRSTVWY"


def random_seq(n: int) -> str:
    return "".join(random.choice(AA) for _ in range(n))


def mutate(seq: str, n: int) -> str:
    s = list(seq)
    for i in random.sample(range(len(s)), n):
        s[i] = random.choice([a for a in AA if a != s[i]])
    return "".join(s)


# ------------------------------------------------------------------ motif ---
def test_canonical_motif_found_with_correct_numbering():
    seq = "M" * 131 + "HHIFADG" + "A" * 200          # motif starts at index 131
    hit, = find_motif(seq, relaxed=False)
    assert hit.pattern == "canonical"
    assert hit.matched == "HHIFADG"
    assert hit.catalytic_his == 132                   # 1-based, as papers number it
    assert hit.catalytic_asp == 137
    assert seq[hit.catalytic_asp - 1] == "D"


def test_relaxed_pattern_catches_the_one_variant_an_enzyme_shows():
    """Tgs3 has the second histidine replaced by glutamine (rottig2013,
    Table 1). That substitution, and nothing invented beyond it, is relaxed."""
    seq = "M" * 100 + "HQIFADG" + "A" * 100
    assert find_motif(seq, relaxed=False) == []
    hit, = find_motif(seq, relaxed=True)
    assert hit.pattern == "relaxed"


@pytest.mark.parametrize("window", ["HNIFADG", "HYIFADG", "HHIFADA", "HHIFADC"])
def test_the_invented_relaxations_are_gone(window):
    """N and Y at the second position and [GASC] for the glycine had no
    enzyme behind them; a pattern must not be wider than the evidence."""
    assert find_motif("M" * 100 + window + "A" * 100) == []


def test_canonical_hits_are_reported_before_relaxed_ones():
    seq = "HQIFADG" + "M" * 50 + "HHIFADG"
    hits = find_motif(seq, relaxed=True)
    assert [h.pattern for h in hits] == ["canonical", "relaxed"]


def test_ambiguity_fraction():
    assert ambiguity_fraction("AAXX") == 0.5
    assert ambiguity_fraction("") == 1.0


# ----------------------------------------------------------------- screen ---
def test_screen_accepts_a_plausible_member():
    seq = random_seq(130) + "HHIFADG" + random_seq(320)   # 457 aa, like AtfA
    r = screen("TEST001", seq)
    assert r.passed and r.motif.matched == "HHIFADG"


@pytest.mark.parametrize("seq,expected", [
    (random_seq(100) + "HHIFADG", "shorter than"),
    (random_seq(800) + "HHIFADG", "longer than"),
    (random_seq(200) + "HHXFADG" + random_seq(200), "inside the motif"),
])
def test_screen_reports_why_it_dropped_a_sequence(seq, expected):
    r = screen("TEST", seq)
    assert not r.passed and expected in r.reason


def test_the_length_floor_is_the_length_of_the_pfam_model():
    """263 is the PF03007 HMM length (Pfam model WS_DGAT_cat), not a round
    number someone liked: a protein shorter than the model cannot carry a
    complete catalytic domain. Tgs3, the shortest characterized enzyme at
    271 aa, is above it."""
    from wsdgat.motif import MIN_LENGTH
    assert MIN_LENGTH == 263
    assert not screen("T", random_seq(262) + "").passed
    assert screen("T", random_seq(271)).passed
    data = curated.load()
    lengths = [int(r["length_aa"]) for r in data.enzymes if r["length_aa"]]
    assert min(lengths) >= MIN_LENGTH


def test_ambiguity_is_screened_where_it_is_read_not_as_a_global_fraction():
    """A global fraction removed 4 sequences out of 14,930, so it was doing no
    work. What breaks an analysis is an X at a position being read, so an X in
    the motif fails and the fraction alone does not."""
    noisy = "X" * 50 + random_seq(300) + "HHIFADG"
    assert screen("T", noisy).passed                      # fraction alone: in
    assert not screen("T", noisy, max_ambiguity=0.02).passed   # unless asked for
    assert not screen("T", random_seq(200) + "HHXFADG" + random_seq(200)).passed


def test_the_motif_is_recorded_and_never_screened_on():
    """PF03007 decides membership; the download is already filtered on it.
    Tgs3 is active with a modified motif, and the motif is modified in 3 of
    the 15 homologues of rottig2013 Table 1, so a motif filter would reject
    enzymes with measured activity."""
    from wsdgat.motif import motif_class, motif_text
    assert screen("T", random_seq(450)).passed            # no motif, still in
    assert screen("T", random_seq(450)).motif is None     # and reported as such
    r = screen("T", random_seq(200) + "HQIFADG" + random_seq(200))
    assert r.passed and r.motif.matched == "HQIFADG"
    assert motif_text(random_seq(450)) == ""
    assert motif_class("") == "none" and motif_class("HQIFADG") == "HQ"


def test_the_motif_travels_in_the_provenance_table(tmp_path):
    """The motif is per-sequence data, so it has to survive the step that
    builds the table, not be recomputed by whoever needs it later."""
    from wsdgat.cli import main
    from wsdgat.provenance import read_table
    seq = random_seq(200) + "HQIFADG" + random_seq(200)
    tsv = tmp_path / "raw.tsv"
    tsv.write_text("Entry\tOrganism\tLength\tSequence\n"
                   f"Q8GGG1\tAcinetobacter baylyi\t407\t{seq}\n"
                   f"A0A000TEST\tsomething else\t450\t{random_seq(450)}\n")
    out = tmp_path / "prov.tsv"
    assert main(["provenance-from-uniprot", str(tsv), "--fasta",
                 str(tmp_path / "s.fasta"), "-o", str(out)]) == 0
    got = {r.accession: r.motif for r in read_table(out)}
    assert got == {"Q8GGG1": "HQIFADG", "A0A000TEST": ""}


@pytest.mark.parametrize("seq,failed", [
    (random_seq(100) + "HHIFADG", "shorter than"),
    (random_seq(800) + "HHIFADG", "longer than"),
    (random_seq(200) + "HHXFADG" + random_seq(200), "inside the motif"),
])
def test_a_characterized_enzyme_is_never_screened_out(seq, failed):
    """A criterion that rejects an enzyme with measured activity is wrong for
    that enzyme; the enzyme stays, and the report says what it failed."""
    r = screen("P9WKC5", seq, characterized=True)
    assert r.passed and r.reason.startswith("characterized") and failed in r.reason
    assert not screen("P9WKC5", seq).passed     # the flag is what keeps it


def test_screen_command_keeps_curated_sequences_by_any_accession(tmp_path):
    """End to end: a curated sequence that fails a criterion is kept, and an
    unknown one that fails it the same way is dropped. Tgs3 is 271 aa, close
    to the lower bound, so the window is what it is tested against."""
    from wsdgat.cli import main
    tgs3 = "MSRPLLE" + "A" * 120 + "HQALINGVTAL" + random_seq(33)   # 171 aa, too short
    fa = tmp_path / "in.fasta"
    fa.write_text(f">P9WKC5\n{tgs3}\n>UNKNOWN1\n{tgs3}\n")
    out = tmp_path / "out.fasta"
    assert main(["screen", str(fa), "-o", str(out)]) == 0
    kept = [l[1:].strip() for l in out.read_text().splitlines() if l.startswith(">")]
    assert kept == ["P9WKC5"]
    report = out.with_suffix(".screen.tsv").read_text()
    assert "characterized enzyme, kept despite: shorter than" in report


# --------------------------------------------------------------- identity ---
def test_identity_of_a_sequence_with_itself_is_one():
    s = random_seq(400)
    assert identity(s, s) == 1.0


def test_identity_tracks_the_number_of_substitutions():
    s = random_seq(400)
    assert identity(s, mutate(s, 4)) == pytest.approx(0.99, abs=0.005)
    assert identity(s, mutate(s, 40)) < 0.95


# --------------------------------------------------------------- clustering ---
def test_identical_sequences_collapse_to_one_representative():
    s = random_seq(450)
    clusters = cluster_python({"a": s, "b": s, "c": s})
    assert len(clusters) == 1 and clusters[0].size == 3


def test_threshold_decides_what_counts_as_redundant():
    s = random_seq(500)
    near = mutate(s, 3)       # 99.4% identical
    far = mutate(s, 50)       # 90% identical
    seqs = {"ref": s, "near": near, "far": far}
    at99 = cluster_python(seqs, min_identity=0.99)
    assert len(at99) == 2                      # near merges, far does not
    assert len(cluster_python(seqs, min_identity=0.999)) == 3


def test_a_short_fragment_is_not_absorbed_into_a_longer_protein():
    """A 271-aa member such as Tgs3 must survive next to a 460-aa relative."""
    full = random_seq(460)
    fragment = full[:271]                      # 100% identical over its own length
    clusters = cluster_python({"full": full, "frag": fragment},
                              min_identity=0.99, min_coverage=0.80)
    assert len(clusters) == 2, "coverage guard did not protect the short sequence"
    # with the guard relaxed, it is absorbed, which is the behaviour being guarded against
    assert len(cluster_python({"full": full, "frag": fragment},
                              min_identity=0.99, min_coverage=0.5)) == 1


def test_clustering_is_deterministic():
    seqs = {f"s{i}": mutate(random_seq(300), 2) for i in range(12)}
    a = [(c.representative, sorted(c.members)) for c in cluster_python(seqs)]
    b = [(c.representative, sorted(c.members)) for c in cluster_python(seqs)]
    assert a == b


def test_backend_auto_falls_back_to_python_without_mmseqs():
    s = random_seq(400)
    assert len(cluster_sequences({"a": s, "b": s}, backend="python")) == 1


# -------------------------------------------------------- provenance union ---
def test_a_collapsed_cluster_keeps_every_biome_it_came_from():
    """Deduplication must not erase the environmental diversity of the hits."""
    s = random_seq(450)
    seqs = {"iso": s, "mag1": mutate(s, 2), "mag2": mutate(s, 2)}
    prov = {
        "iso": Provenance("iso", "refseq", organism="Rhodococcus sp.",
                          genome_type="isolate", biome="laboratory culture"),
        "mag1": Provenance("mag1", "mgnify", organism="unclassified",
                           genome_type="MAG", biome="hypersaline lake"),
        "mag2": Provenance("mag2", "mgnify", organism="unclassified",
                           genome_type="SAG", biome="permafrost"),
    }
    summary, = summarize(cluster_python(seqs, min_identity=0.99), prov)
    assert summary.size == 3
    assert summary.biomes == ["hypersaline lake", "laboratory culture", "permafrost"]
    assert summary.genome_types == ["MAG", "SAG", "isolate"]
    assert summary.n_environmental == 2
    assert summary.spans_environments


def test_provenance_rejects_malformed_input():
    with pytest.raises(ValueError, match="source_db"):
        Provenance("A0A123", "not-a-db")
    with pytest.raises(ValueError, match="genome_type"):
        Provenance("A0A123", "uniprot", genome_type="metagenome")
    with pytest.raises(ValueError, match="accession"):
        Provenance("", "uniprot")


def test_provenance_tags_and_labels():
    p = Provenance("A0A123", "mgnify", organism="Marinobacter sp.",
                   genome_type="MAG", biome="deep sea")
    assert p.tag() == "[mgnify|MAG|deep_sea]"
    assert p.header().startswith("A0A123 Marinobacter sp.")
    assert p.leaf_label().endswith("*")          # the star marks environmental origin


def test_provenance_survives_a_write_read_round_trip(tmp_path):
    recs = [Provenance("A0A123", "uniprot", organism="Acinetobacter baylyi",
                       strain="ADP1", genome_type="isolate")]
    write_table(recs, tmp_path / "p.tsv")
    assert read_table(tmp_path / "p.tsv") == recs


# ------------------------------------------------------------ curated data ---
def test_curated_tables_are_internally_consistent():
    problems = curated.validate(curated.load())
    assert problems == [], "\n".join(problems)


def test_curated_set_covers_the_enzymes_the_project_is_anchored_to():
    data = curated.load()
    assert {"AAO17391", "YP_957462", "YP_701572", "Q8GGG1"} <= data.accessions()
    assert data.n_proteins >= 24


def test_every_accession_form_of_one_protein_maps_back_to_it():
    """AtfA appears as Q8GGG1, WP_004922247.1, AAO17391 and YP_045555. A step
    that recognises characterized enzymes in a FASTA must match all of them,
    because a UniProt download names them one way and NCBI another."""
    data = curated.load()
    by_acc = data.enzyme_by_accession()
    for acc in ("Q8GGG1", "WP_004922247.1", "WP_004922247", "AAO17391", "YP_045555"):
        assert by_acc[acc] == "atfa_abaylyi", acc


def test_the_curated_set_carries_uniprot_accessions():
    """The pipeline downloads from UniProt, so without these the rescue step
    silently matches nothing."""
    data = curated.load()
    assert sum(1 for r in data.enzymes if r["uniprot"]) >= 12


def test_a_uniprot_named_sequence_is_rescued_as_representative():
    """The real failure this guards against: clustering a UniProt download and
    rescuing against NCBI accessions, which never match."""
    from wsdgat.cluster import Cluster, prefer_representatives
    preferred = curated.load().accessions()
    c = [Cluster("A0A123X4Y5", ["A0A123X4Y5", "Q8GGG1", "A0A999Z9Z9"])]
    assert prefer_representatives(c, preferred)[0].representative == "Q8GGG1"


def test_validator_catches_a_broken_reference():
    data = curated.load()
    data.activities[0]["enzyme_id"] = "does_not_exist"
    assert any("unknown enzyme_id" in p for p in curated.validate(data))


def test_validator_catches_a_malformed_uniprot_accession():
    data = curated.load()
    data.enzymes[0]["uniprot"] = "NOT_AN_ACCESSION"
    assert any("malformed UniProt" in p for p in curated.validate(data))


def test_validator_requires_the_defining_domain():
    data = curated.load()
    data.enzymes[0]["pfam_domains"] = "PF06974"
    assert any("does not carry PF03007" in p for p in curated.validate(data))


def test_the_two_single_domain_members_are_the_short_ones():
    """Sco1280 and TGS3 lack the C-terminal PF06974 domain and are also the
    two shortest and the two with the weakest reported activity. The length
    window must not exclude them."""
    data = curated.load()
    single = [r for r in data.enzymes
              if r["pfam_domains"] and "PF06974" not in r["pfam_domains"]]
    assert {r["enzyme_id"] for r in single} == {"sco1280_scoeli", "tgs3_mtb"}
    assert all(int(r["length_aa"]) >= 250 for r in single)


# --------------------------------------------------- representative rescue ---
def test_a_characterized_enzyme_is_never_collapsed_away():
    """A reference protein absorbed into a cluster disappears from the
    alignment and the tree, and with it the anchor for mapping positions."""
    from wsdgat.cluster import Cluster, prefer_representatives
    clusters = [Cluster("env_mag_01", ["env_mag_01", "YP_957462", "env_mag_02"]),
                Cluster("env_mag_09", ["env_mag_09"])]
    rescued = prefer_representatives(clusters, {"YP_957462", "AAO17391"})
    assert rescued[0].representative == "YP_957462"
    assert sorted(rescued[0].members) == sorted(clusters[0].members)  # membership intact
    assert rescued[1].representative == "env_mag_09"                  # untouched


def test_representative_choice_is_reproducible_with_two_candidates():
    from wsdgat.cluster import Cluster, prefer_representatives
    c = [Cluster("x", ["x", "AAO17391", "YP_957462"])]
    out = prefer_representatives(c, {"YP_957462", "AAO17391"})
    assert out[0].representative == "AAO17391"
    assert [x.representative for x in out] == ["AAO17391", "YP_957462"]


def test_every_characterized_enzyme_in_a_shared_cluster_is_a_representative():
    """Ma1 (A1TX06) and MhWS1 (A3RE50) differ at 2 of 455 residues and fall
    in one cluster at 99 % identity. Keeping only one representative dropped
    Ma1, the enzyme with the crystal structure and most curated mutants."""
    from wsdgat.cluster import Cluster, prefer_representatives
    enzyme_of = curated.load().enzyme_by_accession()
    c = [Cluster("A3RE50", ["A3RE50", "A1TX06", "A0A000ENV1"])]
    out = prefer_representatives(c, enzyme_of)
    reps = {x.representative for x in out}
    assert {"A1TX06", "A3RE50"} <= reps
    # membership is split, not duplicated: every sequence is counted once
    assert sorted(m for x in out for m in x.members) == sorted(c[0].members)


def test_two_accessions_of_one_enzyme_give_one_representative():
    """The same protein under two names is one enzyme, not two to keep."""
    from wsdgat.cluster import Cluster, prefer_representatives
    enzyme_of = curated.load().enzyme_by_accession()
    c = [Cluster("env1", ["env1", "Q8GGG1", "AAO17391"])]
    out = prefer_representatives(c, enzyme_of)
    assert len(out) == 1 and out[0].representative in {"Q8GGG1", "AAO17391"}


def test_curated_accessions_are_what_gets_rescued():
    """The rescue set comes from the curated table, so the two must agree."""
    from wsdgat.cluster import Cluster, prefer_representatives
    preferred = curated.load().accessions()
    c = [Cluster("other", ["other", "YP_701572"])]
    assert prefer_representatives(c, preferred)[0].representative == "YP_701572"


# ---------------------------------------------------------- position mapping ---
def test_map_position_across_a_gapped_alignment():
    from wsdgat.mapping import map_position
    aln = {"ref": "MKAHHIFADGTT", "other": "MK-HHIFADGTT", "far": "MKAHHIFADGTT"}
    m = map_position(aln, "ref", 4)            # the first catalytic histidine
    assert m.reference_residue == "H"
    assert m.residues["other"] == (3, "H")     # same column, different numbering
    assert m.conservation == {"H": 3}


def test_a_gap_is_reported_as_missing_data_not_as_an_absence():
    """A gap says only that no residue of that sequence is aligned
    colinearly here. It does not say the site is empty in the fold: the
    residues lining a pocket come from parts of the chain far apart, so
    another amino acid can occupy the same physical place. Counting it as an
    absence is counting missing data as a measured zero."""
    from wsdgat.mapping import map_position
    m = map_position({"ref": "MKAHH", "other": "MK--H"}, "ref", 4)
    assert m.residues["other"] == (0, "-")
    assert m.without_data == 1 and m.read_in == 1
    assert m.fraction_without_data == 0.5


def test_mapping_rejects_a_position_past_the_end():
    from wsdgat.mapping import map_position
    with pytest.raises(ValueError, match="fewer than"):
        map_position({"ref": "MKAHH"}, "ref", 99)


def test_reading_an_unaligned_file_is_an_error(tmp_path):
    from wsdgat.mapping import read_alignment
    p = tmp_path / "x.fasta"
    p.write_text(">a\nMKAHH\n>b\nMKA\n")
    with pytest.raises(ValueError, match="not an alignment"):
        read_alignment(p)


# ------------------------------------------------------------------ clades ---
# ((A,B),(C,(D,E)))  with the characterized enzymes placed by hand
TREE = "(((A:0.1,B:0.1):0.2,(C:0.1,(D:0.1,E:0.1):0.1):0.2):0.3,F:0.4);"


def test_newick_round_trips_the_leaves_and_the_nesting():
    from wsdgat.clades import leaf_index, parse_newick
    root = parse_newick(TREE)
    assert sorted(root.leaves()) == list("ABCDEF")
    idx = leaf_index(root)
    assert sorted(idx["A"].parent.leaves()) == ["A", "B"]
    assert idx["D"].parent.length == 0.1


def test_a_level_is_reported_at_the_size_it_has():
    """No minimum clade size: a first level of two leaves is two leaves. A
    threshold would be a parameter chosen to make the output look bigger, and
    it would decide the answer."""
    from wsdgat.clades import parse_newick, nested_clades
    levels = nested_clades(parse_newick(TREE), "D", {"D": "d_enzyme"})
    assert [lv.n_leaves for lv in levels] == [2, 3, 5, 6]
    assert levels[0].leaves == ["D", "E"] or sorted(levels[0].leaves) == ["D", "E"]


def test_the_walk_stops_where_two_characterized_enzymes_meet():
    """That level is the point of the analysis: the phylogenetic radius at
    which two enzymes of known function cross."""
    from wsdgat.clades import STOP_MET, parse_newick, nested_clades
    enzyme_of = {"D": "d_enzyme", "C": "c_enzyme"}
    levels = nested_clades(parse_newick(TREE), "D", enzyme_of)
    assert [lv.level for lv in levels] == [1, 2]
    assert levels[-1].met == ["c_enzyme"] and levels[-1].n_leaves == 3
    assert levels[-1].stop_reason == STOP_MET
    assert levels[0].met == []


def test_two_accessions_of_one_enzyme_are_not_a_meeting():
    """The same protein under two names must not look like two enzymes
    crossing; that would report a radius of zero for every enzyme that has a
    RefSeq and a UniProt accession in the tree."""
    from wsdgat.clades import parse_newick, nested_clades
    enzyme_of = {"D": "one_enzyme", "E": "one_enzyme"}
    levels = nested_clades(parse_newick(TREE), "D", enzyme_of)
    assert levels[0].met == [] and levels[0].n_characterized == 1
    assert len(levels) == 4            # walks on to the root


def test_a_budget_stop_is_labelled_as_a_limitation_of_the_run():
    from wsdgat.clades import STOP_BUDGET, parse_newick, nested_clades
    levels = nested_clades(parse_newick(TREE), "D", {"D": "d"}, max_levels=2)
    assert len(levels) == 2 and levels[-1].stop_reason == STOP_BUDGET
    assert "not by biology" in STOP_BUDGET


def test_conservation_counts_gaps_apart_from_residues():
    from wsdgat.clades import conservation
    aln = {"A": "GA-", "B": "GA-", "C": "VA-", "D": "-AX"}
    c = conservation(aln, list("ABCD"), 0)
    assert c.majority == ("G", 2 / 3)
    assert c.without_data == 1 and c.fraction_without_data == 0.25
    assert conservation(aln, list("ABCD"), 1).majority == ("A", 1.0)


def test_support_is_read_from_the_clade_it_was_computed_on():
    """IQ-TREE writes support as internal node labels. The global FastTree
    tree has none, and a clade that was not run must not borrow one."""
    from wsdgat.clades import median, parse_newick, support_values
    iqtree = "((A:0.1,B:0.1)100:0.2,(C:0.1,D:0.1)72:0.2)95:0.1;"
    assert sorted(support_values(parse_newick(iqtree))) == [72.0, 100.0]
    assert support_values(parse_newick(TREE)) == []
    assert median([72.0, 100.0]) == 86.0 and median([]) is None


# ------------------------------------------------- the residue table ---
def test_the_residue_table_says_what_the_column_it_read_looks_like(tmp_path):
    """The deliverable is read at specific alignment columns, so every row
    carries what the column looks like and a scope: `leida` where the
    alignment has a residue for that sequence, `sin_dato` where it has a gap.
    `sin_dato` is missing data, never an absence and never a reason to
    discard; the counts are reported separately so the two cannot be
    confused."""
    from wsdgat.cli import main
    from wsdgat.provenance import Provenance, write_table
    ref = random_seq(420)
    aln = tmp_path / "aln.fasta"
    aln.write_text(f">Q8GGG1\n{ref}\n>ENV1\n{ref}\n>ENV2\n{'-' * 420}\n")
    prov = tmp_path / "prov.tsv"
    write_table([Provenance("ENV1", "uniprot", genome_type="MAG", biome="deep sea")],
                prov)
    out = tmp_path / "res.tsv"
    assert main(["map-residues", str(aln), "--provenance", str(prov),
                 "-o", str(out)]) == 0
    lines = out.read_text().splitlines()
    head = lines[0].split("\t")
    for col in ("provenance_tag", "scope", "sequences_read",
                "sequences_without_data", "fraction_read",
                "majority_residue_among_read", "alignment_column"):
        assert col in head
    assert "gap" not in " ".join(head), "a gap is not what this column counts"
    rows = [dict(zip(head, l.split("\t"))) for l in lines[1:]]
    env1 = [r for r in rows if r["sequence"] == "ENV1"]
    assert env1 and all(r["provenance_tag"] == "[uniprot|MAG|deep_sea]" for r in env1)
    # two of the three sequences are read; the third the alignment is silent about
    assert all(r["sequences_read"] == "2" for r in rows)
    assert all(r["sequences_without_data"] == "1" for r in rows)
    assert all(r["fraction_read"] == "0.667" for r in rows)
    assert all(r["scope"] == "leida" for r in env1)
    env2 = [r for r in rows if r["sequence"] == "ENV2"]
    assert env2 and all(r["scope"] == "sin_dato" for r in env2)
    assert all(r["residue"] == "" and r["position"] == "" for r in env2)
    # The composition is of what was read; the silence is counted apart.
    assert all("-" not in r["composition_among_read"] for r in rows)


# ------------------------------------------------ mapping robustness ---
def test_a_position_whose_column_survives_the_trimming_is_stable():
    """trimAl only deletes columns. If the column holding the reference
    residue is kept, every sequence reads the same residue in it, and that is
    what makes the residue table independent of GAP_THRESHOLD."""
    from wsdgat.mapping import Condition, compare_conditions
    base = {"R": "MKGA-H", "B": "MKVA-H", "C": "M-GAQH"}
    trimmed = {"R": "MKGAH", "B": "MKVAH", "C": "M-GAH"}   # column 4 gone
    cond = Condition(trimmed, kept=[0, 1, 2, 3, 5])
    s = compare_conditions(base, {"gappyout": cond}, "R", 3, label="G3")
    assert s.usable and s.verdict == "stable"
    assert s.changed["gappyout"] == 0 and s.compared["gappyout"] == 3
    assert s.columns["untrimmed"] == 2 and s.columns["gappyout"] == 2


def test_a_position_whose_column_the_trimming_deletes_is_not_usable():
    """Said as what it is: the column was thrown away, not that the mapping
    drifted. A conclusion drawn from a column trimAl judged too gappy to keep
    has to carry that on the record."""
    from wsdgat.mapping import Condition, compare_conditions
    base = {"R": "MKGAQH", "B": "MKVAQH", "C": "M-GAQH"}
    trimmed = {"R": "MKAQH", "B": "MKAQH", "C": "M-AQH"}   # the G column is gone
    cond = Condition(trimmed, kept=[0, 1, 3, 4, 5])
    s = compare_conditions(base, {"automated1": cond}, "R", 3, label="G3")
    assert not s.usable and s.removed_by == ["automated1"]
    assert "removed by automated1" in s.verdict
    assert s.columns["automated1"] is None


def test_without_a_column_map_the_position_is_re_derived_and_said_to_be():
    """The mistake the whole test exists to catch: counting residues in a
    trimmed sequence. Any earlier residue of the reference that sat in a
    deleted column shifts the count, so the position lands on the next residue
    along and still looks like a residue. Asking trimAl which columns it kept
    is the fix; doing without it is recorded as re-counted."""
    from wsdgat.mapping import RECOUNTED, compare_conditions
    base = {"R": "MKGAQH", "B": "MKVAQH"}
    trimmed = {"R": "MGAQH", "B": "MVAQH"}        # the K column is gone
    s = compare_conditions(base, {"gt0.5": trimmed}, "R", 3, label="G3")
    assert s.notes["gt0.5"] == RECOUNTED
    assert not s.usable and s.changed_by == ["gt0.5"]      # G3 now reads A
    assert "residues read at it change" in s.verdict


def test_the_column_map_is_read_from_what_trimal_prints(tmp_path):
    from wsdgat.mapping import read_column_map
    good = tmp_path / "cols.txt"
    good.write_text("trimAl v1.4\n#ColumnsMap\t13, 20, 31, 40\n")
    assert read_column_map(good) == [13, 20, 31, 40]
    empty = tmp_path / "nothing.txt"
    empty.write_text("trimAl v1.4\n")
    with pytest.raises(ValueError, match="no #ColumnsMap"):
        read_column_map(empty)


def test_the_stability_report_names_the_positions_it_cannot_vouch_for(tmp_path):
    from wsdgat.cli import main
    ref = random_seq(420)
    aln = tmp_path / "aln.fasta"
    aln.write_text(f">Q8GGG1\n{ref}\n>ENV1\n{ref}\n")
    cut = tmp_path / "cut.fasta"      # the first 10 columns are gone
    cut.write_text(f">Q8GGG1\n{ref[10:]}\n>ENV1\n{ref[10:]}\n")
    cols = tmp_path / "cut.cols.txt"
    cols.write_text("#ColumnsMap\t" + ", ".join(str(i) for i in range(10, 420)) + "\n")
    out = tmp_path / "stab.tsv"
    assert main(["position-stability", str(aln), "--condition", f"cut={cut},{cols}",
                 "-o", str(out)]) == 0
    rows = out.read_text().splitlines()
    assert "usable" in rows[0] and "verdict" in rows[0]
    # M21, G25 and Q27 of Ma1 are numbered against a protein absent here; the
    # positions that do map are AtfA's, and its G355 column survived the cut
    assert any("stable" in r for r in rows[1:])


def test_a_position_the_alignment_is_mostly_silent_about_is_not_rejected():
    """Missing data is not a criterion. A position the alignment says nothing
    about in most sequences answers for few of them at level 1, and that is
    reported — but it is a mark that those sequences need level 2, not a
    reason to drop the position."""
    from wsdgat.mapping import compare_conditions
    ref = "MKA"
    aln = {"REF": ref, **{f"ENV{i}": "MK-" for i in range(9)}}
    s = compare_conditions(aln, {}, "REF", 3, label="A3")
    assert s.read_in == 1 and s.without_data == 9 and s.fraction_read == 0.1
    assert s.usable and s.verdict == "stable"
    assert "not transferable" not in s.verdict


def test_silence_and_a_deleted_column_are_counted_as_one_thing_not_two():
    """trimAl deletes a column for being mostly gaps, which is the same
    silence the scope columns already report. The verdict says what trimAl
    did and nothing about transferability."""
    from wsdgat.mapping import Condition, compare_conditions
    ref = "MKA" + "D" * 7
    aln = {"REF": ref, **{f"ENV{i}": ref[:2] + "-" * 8 for i in range(8)}}
    kept = Condition({k: v[:2] for k, v in aln.items()}, [0, 1])
    s = compare_conditions(aln, {"gt": kept}, "REF", 3, label="A3")
    assert s.read_in == 1 and s.without_data == 8
    assert s.removed_by == ["gt"] and not s.usable
    assert s.verdict.startswith("not usable: the column holding it is removed")


def test_a_condition_that_could_not_be_computed_is_recorded_as_such(tmp_path):
    """The table has one column per condition that ran, so a reader cannot
    tell a condition that failed from one that was never asked for. The
    .meta.tsv beside it is that difference, and it is why the pipeline no
    longer has to abort to stay honest."""
    from wsdgat.cli import main
    ref = random_seq(420)
    aln = tmp_path / "aln.fasta"
    aln.write_text(f">Q8GGG1\n{ref}\n>ENV1\n{ref}\n")
    out = tmp_path / "stab.tsv"
    assert main(["position-stability", str(aln), "--condition", f"kept={aln}",
                 "--missing-condition",
                 "automated1=timed out: ran 1851s and was killed",
                 "-o", str(out)]) == 0
    meta = {r.split("\t")[0]: r.split("\t")
            for r in (tmp_path / "stab.meta.tsv").read_text().splitlines()[1:]}
    assert meta["kept"][1] == "True"
    assert meta["automated1"][1] == "False"
    assert "1851s" in meta["automated1"][3]
    assert "untrimmed" in meta


# ------------------------------------------- the one-row-per-position summary ---
def test_the_residue_table_is_a_full_grid_and_a_short_one_is_an_error(tmp_path):
    """Silence is a `sin_dato` row, never a missing one, so the table has
    exactly n_positions x n_sequences rows. Anything less is a discard
    nobody announced, which is the one failure that cannot be seen by
    reading the file."""
    from wsdgat.cli import main
    ref = random_seq(420)
    aln = tmp_path / "aln.fasta"
    aln.write_text(f">Q8GGG1\n{ref}\n>ENV1\n{ref}\n>ENV2\n{'-' * 420}\n")
    out = tmp_path / "res.tsv"
    assert main(["map-residues", str(aln), "-o", str(out)]) == 0
    lines = out.read_text().splitlines()
    head = lines[0].split("\t")
    rows = [dict(zip(head, l.split("\t"))) for l in lines[1:]]
    n_positions = len({(r["enzyme_id"], r["reference_position"]) for r in rows})
    assert len(rows) == n_positions * 3, (len(rows), n_positions)

    summary = tmp_path / "key.tsv"
    assert main(["key-positions", str(out), "-o", str(summary)]) == 0
    assert len(summary.read_text().splitlines()) == n_positions + 1

    # Drop one row and the summary must refuse to be written.
    short = tmp_path / "short.tsv"
    short.write_text("\n".join(lines[:-1]) + "\n")
    assert main(["key-positions", str(short), "-o", str(tmp_path / "x.tsv")]) == 1
    assert not (tmp_path / "x.tsv").exists()


def test_a_quantified_effect_is_not_the_same_as_a_mutated_position(tmp_path):
    """What stage 2 can claim depends on this difference. A144F has a number
    with a unit; the pocket survey of mancipe2022 has a mutant and no
    magnitude, which says the position matters in one scaffold and no more.
    A qualitative "shifts the profile" is not a magnitude."""
    from wsdgat import curated
    from wsdgat.cli import _effect_of
    data = curated.load()
    assert _effect_of(data, "ma1_maquaeolei", 144)[0] == "cuantificado"
    assert _effect_of(data, "ma1_maquaeolei", 25)[0] == "cuantificado"
    # A substrate profile is a magnitude too: a mutant whose effect is a shift
    # in the shape of the product distribution has no single number, so
    # `magnitude` is empty and the profile is where the numbers are.
    effect, detail = _effect_of(data, "ma1_maquaeolei", 360)
    assert effect == "cuantificado"
    assert any("profile" in d for d in detail), detail
    # barney2013 reports a direction for AtfA G355 and never a number, and no
    # profile was digitised for it.
    assert _effect_of(data, "atfa_abaylyi", 355)[0] == "solo_posicion_mutada"
    # Q27F and T132F are in mancipe2022's survey but in no digitised figure.
    assert _effect_of(data, "ma1_maquaeolei", 27)[0] == "solo_posicion_mutada"
    assert _effect_of(data, "ma1_maquaeolei", 132)[0] == "solo_posicion_mutada"
    assert _effect_of(data, "ma1_maquaeolei", 1)[0] == "ninguno"


def test_a_substrate_profile_adds_up_and_says_it_was_read_off_a_plot(tmp_path):
    """A value a person read off a published figure is the weakest kind of
    datum in these tables, so it carries its own provenance and whether
    anybody checked it against the paper. The only automatic check available
    is arithmetic: a share of the total has to add up to about 100."""
    from wsdgat import curated
    data = curated.load()
    assert data.profiles, "substrate_profiles.csv is empty"
    assert all(r["provenance"] == "leido_de_figura" for r in data.profiles)
    assert all(r["verified_against_text"] in {"si", "no"} for r in data.profiles)
    totals: dict[tuple, float] = {}
    for r in data.profiles:
        if r["profile_complete"] != "si":
            continue
        key = (r["figure"], r["panel"], r["variant"])
        totals[key] = totals.get(key, 0.0) + float(r["value"])
    assert totals and all(95 <= v <= 105 for v in totals.values()), \
        {k: round(v, 1) for k, v in totals.items() if not 95 <= v <= 105}
    # Every panel carries its own wild-type control, which is why Ma1's own
    # numbers differ between panels and must never be pooled.
    wt = {k for k in totals if k[2] == "wild_type"}
    assert len(wt) == len({k[:2] for k in totals}), wt
    # A profile that does not add up is allowed only if it says it is partial
    # and says why, and it is never renormalised to make it add up.
    partial = [r for r in data.profiles if r["profile_complete"] == "no"]
    assert partial, "figure 3A of mancipe2022 sums to 79.4 % and must be marked"
    assert all(r["notes"].strip() for r in partial)
    broken_partial = curated.CuratedData(
        sources=data.sources, enzymes=data.enzymes, activities=data.activities,
        mutations=data.mutations,
        profiles=[dict(r, notes="") if r["profile_complete"] == "no" else r
                  for r in data.profiles])
    assert any("marked incomplete" in p for p in curated.validate(broken_partial))


def test_the_acyl_coa_figure_is_not_filed_as_an_alcohol_profile():
    """Figure 3 of mancipe2022 varies the acyl-CoA and Figures 1 and 2 vary the
    alcohol. Filing them in one column called `alcohol` would make a test of
    alcohol specificity silently pick up acyl-CoA measurements."""
    from wsdgat import curated
    data = curated.load()
    varied = {r["substrate_varied"] for r in data.profiles}
    assert varied == {"alcohol", "acil-CoA"}, varied
    a148 = [r for r in data.profiles if r["variant"] == "A148I"]
    assert a148, "A148I has no profile"
    assert all(r["substrate_varied"] == "acil-CoA" for r in a148)
    assert all(r["figure"] == "3" for r in a148)
    # Its own panel control, so A148I is never compared against another panel.
    ctrl = [r for r in data.profiles
            if r["figure"] == "3" and r["panel"] == "A" and r["variant"] == "wild_type"]
    assert ctrl, "figure 3A has no wild-type control"
    # A profile that does not sum to 100 must be caught by validate(), not
    # only by this test.
    broken = curated.CuratedData(
        sources=data.sources, enzymes=data.enzymes, activities=data.activities,
        mutations=data.mutations,
        profiles=[dict(r, value="0.0") for r in data.profiles])
    assert any("sums to" in p for p in curated.validate(broken))


# ------------------------------------------------------------ motif census ---
def test_the_motif_census_reads_columns_and_does_not_match_a_pattern(tmp_path):
    """A pattern can only find what it was written to allow, so it cannot
    discover a variant. The census reads the seven columns the reference's
    motif occupies and counts whatever is there, including heptapeptides no
    pattern in motif.py would accept."""
    from wsdgat.cli import main
    head = random_seq(134)
    tail = random_seq(314)
    seqs = {
        "A1TX06": head + "HHSLVDG" + tail,      # Ma1, the reference
        "ENV1": head + "HHSLVDG" + tail,        # canonical
        "ENV2": head + "WWSLVKK" + tail,        # no pattern allows this
        "ENV3": head + "HQALING" + tail,        # Tgs3's, which is reported
    }
    aln = tmp_path / "aln.fasta"
    aln.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    out, var = tmp_path / "census.tsv", tmp_path / "var.tsv"
    assert main(["motif-census", str(aln), "-o", str(out),
                 "--variants", str(var)]) == 0
    rows = {r.split("\t")[0]: r.split("\t")
            for r in out.read_text().splitlines()[1:]}
    assert "WWSLVKK" in rows, sorted(rows)
    assert rows["WWSLVKK"][1] == "WW-KK" and rows["WWSLVKK"][4] == "no"
    assert rows["HQALING"][1] == "HQ-NG" and rows["HQALING"][4] == "si"
    assert rows["HHSLVDG"][2] == "2"
    names = [l.split("\t")[0] for l in var.read_text().splitlines()[1:]]
    assert sorted(names) == ["ENV2", "ENV3"]   # the canonical two are not variants


def test_a_gap_in_the_motif_columns_is_not_a_variant(tmp_path):
    """The gap rule again: a sequence the alignment is silent about at the
    motif is sin_dato, counted apart. Calling it a variant would invent an
    unreported motif out of missing data."""
    from wsdgat.cli import main
    head = random_seq(134)
    tail = random_seq(314)
    aln = tmp_path / "aln.fasta"
    aln.write_text(f">A1TX06\n{head}HHSLVDG{tail}\n"
                   f">ENV1\n{head}HH---DG{tail}\n")
    out = tmp_path / "census.tsv"
    assert main(["motif-census", str(aln), "-o", str(out)]) == 0
    rows = [r.split("\t")[0] for r in out.read_text().splitlines()[1:]]
    assert rows == ["HHSLVDG"], rows


# -------------------------------------------------------- clade figures ---
def test_a_clade_figure_never_shows_branch_support():
    """The figures are informative. Drawing the support FastTree writes on
    every internal node would be quoting the global tree, which this project
    claims nothing from."""
    from wsdgat.clades import parse_newick
    from wsdgat.figure import clade_svg
    root = parse_newick("((A:0.1,B:0.1)100:0.2,(C:0.1,D:0.1)72:0.2)95:0.1;")
    svg = clade_svg(root, "ma1_maquaeolei (A1TX06)",
                    labels={"A": "A1TX06 Marinobacter [uniprot|isolate]"},
                    annotations={"A": {"ma1 G25": "G"}, "B": {"ma1 G25": "V"}},
                    positions=["ma1 G25"], highlight="A")
    assert "100" not in svg and ">72<" not in svg
    assert "no branch support" in svg
    assert "A1TX06 Marinobacter [uniprot|isolate]" in svg
    assert svg.count("<text") >= 6      # title lines, header, labels, residues


def test_a_clade_figure_is_drawn_at_whatever_size_the_clade_has():
    from wsdgat.clades import parse_newick
    from wsdgat.figure import clade_svg
    svg = clade_svg(parse_newick("(A:0.1,B:0.1);"), "two leaves")
    assert svg.startswith("<svg") and ">A<" in svg and ">B<" in svg


def test_a_clade_too_large_to_draw_gets_a_figure_that_says_so(tmp_path):
    """Skipping the drawing silently would let `figures/` read as the whole
    set of sub-clades. The placeholder is not a truncated clade and says
    that on its face, because part of a clade drawn as a tree is a different
    topology."""
    from wsdgat.cli import main
    from wsdgat.figure import NOT_DRAWN
    ref = random_seq(420)
    aln = tmp_path / "aln.fasta"
    names = ["Q8GGG1", "A1TX06"] + [f"ENV{i}" for i in range(6)]
    aln.write_text("".join(f">{a}\n{ref}\n" for a in names))
    tree = tmp_path / "t.nwk"
    tree.write_text("((Q8GGG1:0.1,(ENV0:0.1,(ENV1:0.1,(ENV2:0.1,(ENV3:0.1,"
                    "(ENV4:0.1,ENV5:0.1):0.1):0.1):0.1):0.1):0.1):0.2,"
                    "A1TX06:0.3);")
    figs = tmp_path / "figs"
    assert main(["clades", str(tree), "--alignment", str(aln),
                 "-o", str(tmp_path / "levels.tsv"), "--figure-dir", str(figs),
                 "--figure-max-leaves", "3"]) == 0
    placeholders = sorted(p.name for p in figs.glob("*_not_drawn.svg"))
    assert placeholders, sorted(p.name for p in figs.glob("*"))
    text = (figs / placeholders[0]).read_text()
    assert NOT_DRAWN in text and "over the legibility limit of 3" in text
    assert "not a truncated figure" in text
    # Every clade that was skipped is both listed and placed.
    listed = [l for l in (figs / "not_drawn.txt").read_text().splitlines()[1:] if l]
    assert len(listed) == len(placeholders)
    # And no drawn figure holds more leaves than the limit.
    for p in figs.glob("*.svg"):
        if p.name.endswith("_not_drawn.svg"):
            continue
        assert int(p.stem.rsplit("_", 1)[1]) <= 3


# ---------------------------------------------------- extrapolation mark ---
def test_a_sequence_in_no_subclade_is_counted_as_extrapolation(tmp_path, capsys):
    """A candidate with no characterized enzyme in its clade is the one case
    where a prediction is extrapolation, so the count has to be reported, not
    left to be inferred from the clade files."""
    from wsdgat.cli import main
    ref = random_seq(420)
    aln = tmp_path / "aln.fasta"
    aln.write_text("".join(f">{a}\n{ref}\n" for a in
                           ("Q8GGG1", "A1TX06", "ENV1", "ENV2", "ENV3")))
    tree = tmp_path / "t.nwk"
    tree.write_text("(((Q8GGG1:0.1,ENV1:0.1):0.1,(A1TX06:0.1,ENV2:0.1):0.1):0.2,"
                    "ENV3:0.5);")
    out, extra = tmp_path / "levels.tsv", tmp_path / "extra.tsv"
    assert main(["clades", str(tree), "--alignment", str(aln), "-o", str(out),
                 "--extrapolation", str(extra),
                 "--figure-dir", str(tmp_path / "figs")]) == 0
    rows = [l.split("\t") for l in extra.read_text().splitlines()[1:]]
    inside = {r[0]: r[1] for r in rows}
    assert inside["ENV1"] == "True" and inside["ENV2"] == "True"
    assert inside["ENV3"] == "False"
    assert "1 have no characterized enzyme" in capsys.readouterr().out
    assert sorted(p.name for p in (tmp_path / "figs").glob("*.svg"))


# -------------------------------------------------------------- parameters ---
#: Names that are not parameters of the analysis: identifiers, paths, labels
#: and the arguments that carry data rather than settings.
NOT_A_PARAMETER = {
    "accession", "sequence", "path", "reference", "enzyme_id", "leaf", "name",
    "label", "prefix", "suffix", "url", "params", "text", "value", "column",
    "title", "subtitle", "highlight",
    "position", "data_dir", "metadata_tsv", "taxon", "fields", "provenance",
    "source_db", "genome_type", "organism", "taxid", "lineage", "strain",
    "assembly", "biome", "source_url", "retrieved", "motif", "stop_reason",
    "length", "children", "parent", "members", "leaves", "characterized",
    "residues", "n", "read_in", "n_sequences",
}


def _scanned_parameters():
    """Every numeric or string default in the package, with where it is.

    Booleans and None are not scanned: they are switches, not quantities.
    """
    import inspect

    from wsdgat import clades, cluster, curated as curated_mod, fetch, figure
    from wsdgat import mapping, motif
    from wsdgat import provenance as prov

    found = {}
    for mod in (motif, cluster, fetch, prov, mapping, clades, curated_mod, figure):
        members = list(vars(mod).items())
        for _, obj in list(members):
            if inspect.isclass(obj) and obj.__module__ == mod.__name__:
                members += list(vars(obj).items())
        for fname, fn in members:
            if not (inspect.isfunction(fn) or inspect.ismethod(fn)):
                continue
            if getattr(fn, "__module__", None) != mod.__name__:
                continue
            for p in inspect.signature(fn).parameters.values():
                if p.default is inspect.Parameter.empty or p.default is None:
                    continue
                if isinstance(p.default, bool) or not isinstance(p.default, (int, float, str)):
                    continue
                if p.name in NOT_A_PARAMETER:
                    continue
                found.setdefault(p.name, (mod.__name__, fname, p.default))
    return found


def _pipeline_parameters():
    import re
    from pathlib import Path
    text = (Path(__file__).resolve().parents[1] / "pipeline.sh").read_text()
    return {m.group(1): m.group(2)
            for m in re.finditer(r'^(\w+)="\$\{\1:-([^}]*)\}"', text, re.M)}


def test_every_parameter_of_the_code_is_in_the_parameters_table():
    """A number in the pipeline with no recorded provenance is a result that
    cannot be defended. The table may say SIN_JUSTIFICAR; it may not be
    silent."""
    table = {r["nombre"].lower() for r in curated.load_parameters()}
    missing = {name: where for name, where in _scanned_parameters().items()
               if name.lower() not in table}
    missing |= {name: ("pipeline.sh", "", val)
                for name, val in _pipeline_parameters().items()
                if name.lower() not in table}
    assert not missing, f"not in data/parameters.csv: {missing}"


#: The vocabulary of data/parameters.csv. The last two say that a number is
#: not a scientific choice at all: `sin_consecuencia` for one that cannot
#: change a value the project reports (a label width, an HTTP timeout), and
#: `no_en_uso` for one on a code path no run takes. They are not a softer
#: SIN_JUSTIFICAR: a row that claims either has to say in `referencia` why no
#: result depends on it, and the test below enforces that.
PROVENANCE = {"usuario", "literatura", "default_de_la_herramienta",
              "derivado_de_los_datos", "sin_consecuencia", "no_en_uso",
              "SIN_JUSTIFICAR"}


def test_the_parameters_table_only_uses_the_known_provenance_values():
    rows = curated.load_parameters()
    assert rows and all(r["procedencia"] in PROVENANCE for r in rows), \
        sorted({r["procedencia"] for r in rows} - PROVENANCE)


def test_there_is_only_one_length_ceiling():
    """MAX_LEN in pipeline.sh and motif.MAX_LENGTH were two copies of 700,
    and two copies of a number drift. The ceiling lives in motif.py, which is
    the default of `wsdgat screen --max-length`, so the pipeline passes none."""
    from pathlib import Path
    text = (Path(__file__).resolve().parents[1] / "pipeline.sh").read_text()
    code = "\n".join(l for l in text.splitlines() if not l.lstrip().startswith("#"))
    assert "MAX_LEN=" not in code, "pipeline.sh defines a second length ceiling"
    assert "--max-length" not in code, "pipeline.sh overrides motif.MAX_LENGTH"
    names = [r["nombre"] for r in curated.load_parameters()]
    ceilings = [n for n in names if n.lower() in {"max_len", "max_length"}]
    assert ceilings == ["max_length"], f"two rows for one ceiling: {ceilings}"


def test_every_parameter_carries_a_reference_or_is_marked_unjustified():
    """A provenance of literatura or default_de_la_herramienta with no
    reference is an assertion, not a citation."""
    for r in curated.load_parameters():
        if r["procedencia"] in PROVENANCE - {"SIN_JUSTIFICAR", "usuario"}:
            assert r["referencia"].strip(), f"{r['nombre']} cites nothing"


def test_a_position_only_speaks_about_the_substrate_it_was_assayed_against():
    """mancipe2022 measured two things in two places: Figure 3 varies the
    acyl-CoA, Figures 1 and 2 vary the alcohol. A position only speaks about
    the substrate whose assay it appeared in, and one that no assay pins to a
    substrate says `sin_asignar` rather than being quietly assigned."""
    from wsdgat.cli import _governs
    assert _governs("ma1_maquaeolei", 25, "substrate channel") == "acil-CoA"
    assert _governs("ma1_maquaeolei", 144, "active site") == "acil-CoA"
    # A148 comes from figure 3A, which varies the acyl-CoA.
    assert _governs("ma1_maquaeolei", 148, "acyl-CoA binding pocket") == "acil-CoA"
    assert _governs("ma1_maquaeolei", 356, "substrate pocket") == "alcohol"
    assert _governs("atfa_abaylyi", 355, "alcohol-binding pocket") == "alcohol"
    # The motif is not a substrate-binding position.
    assert _governs("ma1_maquaeolei", 136,
                    "HHxxxDG catalytic motif, second histidine") == "catalisis"
    # L364 used to be sin_asignar because it is in neither digitised figure.
    # That was a fact about the digitisation, not about the assay: the text of
    # mancipe2022 says its substitution "did not significantly alter substrate
    # selectivity toward fatty alcohols", which names the assay. Same for the
    # two measured negatives that came in with it.
    for pos in (357, 359, 364):
        assert _governs("ma1_maquaeolei", pos, "substrate pocket") == "alcohol"
    assert _governs("ma1_maquaeolei", 411, "substrate pocket") == "sin_asignar"


def test_the_summary_says_which_substrate_each_position_governs():
    """The committed summary carries the division, because a test of alcohol
    specificity must be able to exclude the acyl-CoA positions without
    anybody re-deriving which is which by hand."""
    import csv
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "data" / "derived" / "key_positions.tsv"
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    assert rows, "key_positions.tsv is empty"
    assert "governs" in rows[0], sorted(rows[0])
    allowed = {"alcohol", "acil-CoA", "catalisis", "sin_asignar"}
    bad = {r["governs"] for r in rows} - allowed
    assert not bad, bad
    # Every motif row is catalysis, and no motif row claims a substrate.
    assert all(r["governs"] == "catalisis"
               for r in rows if r["role"] == "motivo")
    assert all(r["role"] == "motivo"
               for r in rows if r["governs"] == "catalisis")


def test_the_6chj_control_measures_each_position_and_not_only_the_rmsd():
    """The control exists to catch a model whose global fit is fine and whose
    pocket is wrong, so a global RMSD alone cannot be its output, and no
    angstrom threshold may be hardcoded: the floor is measured from the
    crystal's two chains."""
    from pathlib import Path
    root = Path(__file__).resolve().parents[1] / "scripts" / "control_6chj"
    src = (root / "superpose.py").read_text()
    assert "--baseline" in src
    # Thirteen pocket positions, each with the substrate it governs.
    assert src.count('"alcohol"') + src.count('"acil-CoA"') >= 13
    # The side chain is measured, not only the CA.
    assert "centroid" in src and "side_chain_deviation" in src
    # The confidence travels with every residue.
    assert "confidence" in src and "pLDDT" in src
    # A fit that excludes the pocket, so the pocket's error is not absorbed.
    assert "sin las 13" in src
    readme = (root / "README.md").read_text()
    assert "template_mode" in readme and "none" in readme


def test_a_structural_candidate_is_never_a_measurement():
    """The rule that must not be allowed to blur: a position this pipeline
    proposes by looking at a structure has NO measured effect. It is a
    hypothesis for stage 4, not evidence, and in six months nobody reading
    the table should be able to mistake one for the other."""
    from wsdgat import pocket

    measured = {"position": "A144", "evidence": pocket.MEASURED,
                "effect": "cuantificado",
                "effect_detail": "A144F = 6.5 fold", "source_id": "petronikolou2018"}
    assert pocket.validate_candidates([measured]) == []

    honest = {"position": "V350", "evidence": pocket.STRUCTURAL_CANDIDATE,
              "effect": "ninguno", "effect_detail": "", "source_id": ""}
    assert pocket.validate_candidates([honest]) == []

    # Each of these is the failure the rule exists to catch.
    quantified = dict(honest, effect="cuantificado")
    problems = pocket.validate_candidates([quantified])
    assert problems and "invents a measurement" in problems[0], problems

    mutated = dict(honest, effect="solo_posicion_mutada")
    assert pocket.validate_candidates([mutated]), "a mutant nobody made"

    detailed = dict(honest, effect_detail="shifts the profile")
    assert any("no measurement to detail" in p
               for p in pocket.validate_candidates([detailed]))

    cited = dict(honest, source_id="mancipe2022")
    assert any("this pipeline proposed it" in p
               for p in pocket.validate_candidates([cited]))

    nonsense = dict(honest, evidence="probablemente")
    assert pocket.validate_candidates([nonsense])


def test_the_published_summary_says_every_row_was_measured():
    """key_positions.tsv holds only measured positions today. It carries the
    evidence column anyway, so that a structural candidate joining this
    family of tables cannot arrive unlabelled."""
    import csv
    from pathlib import Path

    from wsdgat import pocket

    path = Path(__file__).resolve().parents[1] / "data" / "derived" / "key_positions.tsv"
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    assert rows and "evidence" in rows[0], sorted(rows[0])
    assert all(r["evidence"] == pocket.MEASURED for r in rows)
    assert pocket.validate_candidates(rows) == []


def test_a_gap_is_not_a_state_in_the_column_variability():
    """The same rule as everywhere else, in the place it would be easiest to
    break: a gap must not become a twenty-first residue in the majority, the
    distinct count or the entropy, and an X is read but unidentified."""
    import textwrap

    from wsdgat.variability import variability

    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as d:
        aln = Path(d) / "a.fasta"
        aln.write_text(textwrap.dedent("""\
            >s1
            AC-X
            >s2
            AD-X
            >s3
            A--L
            """))
        cols = variability(aln)
        first, second, third, fourth = cols

        # Column 1: three A, no gap.
        assert (first.read, first.without_data) == (3, 0)
        assert first.majority == "A" and first.n_distinct == 1
        assert first.entropy == 0.0

        # Column 2: C, D and a gap. The gap is not a third residue.
        assert (second.read, second.without_data) == (2, 1)
        assert second.n_distinct == 2, second.composition
        assert abs(second.entropy - 1.0) < 1e-9, second.entropy
        assert second.majority_fraction == 0.5
        assert abs(second.occupancy - 2 / 3) < 1e-9

        # Column 3: all gaps. Nothing is read, and the column is not called
        # invariant-with-a-majority-of-gap.
        assert (third.read, third.without_data) == (0, 3)
        assert third.majority == "" and third.n_distinct == 0
        assert third.occupancy == 0.0

        # Column 4: two X and an L. X is read but unidentified, so it counts
        # towards occupancy and not towards the composition.
        assert (fourth.read, fourth.ambiguous, fourth.without_data) == (1, 2, 0)
        assert fourth.occupancy == 1.0
        assert fourth.composition == {"L": 1}


def test_clades_must_be_a_partition_or_a_sequence_votes_twice():
    """Related sequences are not independent observations, which is the whole
    reason for the per-clade count. Overlapping clades would let one sequence
    vote several times and make that count meaningless."""
    import tempfile
    import textwrap
    from pathlib import Path

    import pytest

    from wsdgat.variability import variability

    with tempfile.TemporaryDirectory() as d:
        aln = Path(d) / "a.fasta"
        aln.write_text(textwrap.dedent("""\
            >s1
            AA
            >s2
            AV
            """))
        with pytest.raises(ValueError, match="partition"):
            variability(aln, {"c1": ["s1", "s2"], "c2": ["s2"]})
        with pytest.raises(ValueError, match="not in"):
            variability(aln, {"c1": ["s1", "ghost"]})


def test_a_column_fixed_within_clades_is_told_apart_from_one_that_varies():
    """The distinction the crude count cannot make. Both columns below have
    the same crude composition; one is fixed inside each clade and differs
    between them, the other varies everywhere."""
    import tempfile
    import textwrap
    from pathlib import Path

    from wsdgat.variability import variability

    with tempfile.TemporaryDirectory() as d:
        aln = Path(d) / "a.fasta"
        # Column 1: clade A is all L, clade B is all V -> between clades only.
        # Column 2: both clades hold one L and one V -> varies everywhere.
        aln.write_text(textwrap.dedent("""\
            >a1
            LL
            >a2
            LV
            >b1
            VL
            >b2
            VV
            """))
        groups = {"A": ["a1", "a2"], "B": ["b1", "b2"]}
        between, everywhere = variability(aln, groups)

        assert between.composition == everywhere.composition  # same crude view
        assert between.entropy == everywhere.entropy

        assert between.n_clade_majorities == 2
        assert between.groups_fixed == between.groups_informative == 2
        assert between.varies_between_clades_only is True

        assert everywhere.groups_fixed == 0
        assert everywhere.varies_between_clades_only is False


def test_the_spatial_answer_is_not_taken_from_the_alignment():
    """Which residue of another protein occupies the same physical place as a
    Ma1 reference position is a spatial question. Taking the correspondence
    from the sequence alignment would be circular, because whether the
    alignment is right at these positions is what is being tested."""
    from pathlib import Path

    src = (Path(__file__).resolve().parents[1] / "scripts" / "control_6chj"
           / "superpose.py").read_text()
    # The superposition comes from US-align, and the script stops without it.
    assert "USalign" in src and "def usalign(" in src
    assert "not approximated" in src
    # All eighteen Ma1 literature pocket positions, not only the quantified.
    assert src.count('("F", "alcohol")') >= 1
    for pos in (27, 132, 148, 364, 411):
        assert f"{pos}: (" in src, pos
    # The second-nearest distance is reported, because two residues at the
    # same distance mean the site is assigned to neither.
    assert "runner_up" in src and "0.5 A of each other" in src
    # And the two answers are compared, with disagreements named.
    assert "agreement" in src and "alignment_residue" in src


def test_the_alignment_answer_is_recorded_per_algorithm():
    """The residues the Barney comparison rests on were read off alignment
    columns, so the table has to say what each alignment gave and whether the
    position is stable to the algorithm. A position where they disagree
    cannot be used to compare proteins without a structure."""
    import csv
    from pathlib import Path

    path = (Path(__file__).resolve().parents[1] / "data" / "derived"
            / "alignment_residues_barney2012.tsv")
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    assert rows, "the table is empty"
    assert {"auto_12883", "auto_483", "linsi_483",
            "stable_across_alignments"} <= set(rows[0]), sorted(rows[0])
    assert {r["protein"] for r in rows} == {"Ma2", "AtfA", "Ps1"}
    for r in rows:
        agree = len({r["auto_12883"], r["auto_483"], r["linsi_483"]}) == 1
        assert r["stable_across_alignments"] == ("si" if agree else "no"), r
        if not agree:
            assert r["note"].strip(), r
        # The residue used elsewhere must be one of the three measured, never
        # something a person typed in.
        assert r["alignment_residue"] in {r["auto_12883"], r["auto_483"],
                                          r["linsi_483"]}


def test_a_published_cavity_is_neither_ours_nor_a_measurement():
    """A residue lining a cavity that a paper detected is a third thing. It
    must cite the paper, because it is not this pipeline's hypothesis; and it
    must carry no effect, because lining a cavity in a crystal is not an
    activity measurement. Both halves are enforced, or the C4 residues of
    vollheyde2022 would read as twenty measured positions."""
    from wsdgat import pocket

    ours = {"position": "L99", "evidence": pocket.STRUCTURAL_CANDIDATE,
            "effect": "ninguno", "source_id": ""}
    assert pocket.validate_candidates([ours]) == []

    theirs = {"position": "V139", "evidence": pocket.PUBLISHED_CAVITY,
              "effect": "ninguno", "source_id": "vollheyde2022"}
    assert pocket.validate_candidates([theirs]) == []

    # A published cavity with no paper behind it is our own candidate.
    orphan = dict(theirs, source_id="")
    assert any("cites no source_id" in p
               for p in pocket.validate_candidates([orphan]))

    # And it never acquires an effect by being in a crystal.
    for bad in ("cuantificado", "solo_posicion_mutada"):
        assert any("not\nan activity measurement" in p.replace(" ", " ")
                   or "activity measurement" in p
                   for p in pocket.validate_candidates([dict(theirs,
                                                             effect=bad)]))


def test_the_c4_cavity_is_mapped_to_ma1_by_structure_and_says_where_it_cannot_be():
    """vollheyde2022 gives cavity C4 in AtfA numbering. The offset to Ma1 is
    +3 near the motif but there are insertions, so adding 3 is wrong for most
    of the cavity. Where no Ma1 residue is within contact distance the row
    says sin_dato, which is not an absence: eight of the twenty fall on an
    unresolved loop of 6CHJ or on the part of the fold that moved."""
    import csv
    from pathlib import Path

    from wsdgat import pocket

    path = (Path(__file__).resolve().parents[1] / "data" / "characterized"
            / "cavities.csv")
    everything = list(csv.DictReader(path.open()))
    # The AtfA cavity is what this test is about. mancipe2022's Ma1 lining
    # residues live in the same file and are a different question: they need
    # no mapping, because they are already in Ma1 numbering.
    rows = [r for r in everything if r["protein"] == "atfa_abaylyi"]
    assert len(rows) == 20, len(rows)
    assert pocket.validate_candidates(
        [r for r in everything if r["evidence"] == pocket.PUBLISHED_CAVITY]) == []

    # Every row says which structure and which conformational state it is
    # from, so a cavity of the closed form is never pooled with the open one.
    for r in everything:
        assert r["structure"] and r["conformational_state"], r
        assert r["mapping"] in {"por_estructura", "ambiguo", "sin_dato",
                                "misma_proteina"}, r
        if r["mapping"] == "por_estructura":
            assert r["ma1_position"] and float(r["distance_to_ma1_site_a"]) <= 4.0
        elif r["mapping"] == "misma_proteina":
            # Same protein: the counterpart is the residue itself, so there
            # is no distance and no offset to report, and claiming either
            # would invent a measurement.
            assert r["ma1_position"] == r["position"], r
            assert r["ma1_residue"] == r["residue"], r
            assert float(r["distance_to_ma1_site_a"]) == 0.0, r
        else:
            # Silence, and it has to say why it is silent.
            assert not r["ma1_position"] and r["notes"].strip(), r

    # Adding a fixed offset would have been wrong, which is why it was not done.
    offsets = {int(r["offset_if_mapped"]) for r in rows if r["offset_if_mapped"]}
    assert len(offsets) > 1, f"only one offset {offsets}: the mapping looks arithmetic"

    # No Ma1 residue is claimed as the counterpart of two AtfA residues.
    taken = [r["ma1_position"] for r in rows if r["mapping"] == "por_estructura"]
    assert len(taken) == len(set(taken)), "one Ma1 residue maps to two of AtfA"


def test_every_structural_number_says_which_chain_and_which_state():
    """Nothing is pooled across conformational states or across the two
    chains of 6CHJ. The two chains are not replicates: petronikolou2018
    reports unassigned density next to the catalytic His136 in one of them,
    so they differ chemically and averaging them would erase the one
    variable that makes the comparison worth anything."""
    import csv
    from pathlib import Path

    path = (Path(__file__).resolve().parents[1] / "data" / "derived"
            / "structural_matrix.tsv")
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    objects = {r["source_object"] for r in rows}
    assert objects == {"6CHJ chain A", "6CHJ chain B"}, objects
    for r in rows:
        assert r["conformational_state"], r
    # One row per position per chain: a position never appears once, pooled.
    from collections import Counter
    per = Counter(r["ma1_position"] for r in rows)
    assert set(per.values()) == {2}, [p for p, n in per.items() if n != 2]


def test_a_pocket_position_in_contact_with_a_neighbour_is_flagged():
    """If a pocket position touches another subunit, a single chain is half a
    site. In 6CHJ nothing does; in 7NXG four positions do, and at one of them
    the nearest neighbouring residue is an expression tag, which is not the
    protein at all. The table has to carry both distances, or a cavity
    analysed on one chain would look complete when it is not."""
    import csv
    from pathlib import Path

    path = (Path(__file__).resolve().parents[1] / "data" / "derived"
            / "structural_matrix.tsv")
    rows = [r for r in csv.DictReader(path.open(), delimiter="\t")
            if r["resolved"] == "si"]
    assert rows

    for r in rows:
        # The 6CHJ interface: measured, and nothing is in contact.
        assert float(r["d_to_6chj_other_chain_a"]) > 8.0, r["ma1_position"]
        # The 7NXG interface: measured too, and it says whether the nearest
        # residue of the neighbour is even part of AtfA.
        assert r["mate_residue_is_expression_tag"] in {"si", "no"}, r

    contact = {r["ma1_position"] for r in rows
               if float(r["d_to_7nxg_symmetry_mate_a"]) <= 5.0}
    assert {"L356", "A360"} <= contact, contact
    tagged = {r["ma1_position"] for r in rows
              if r["mate_residue_is_expression_tag"] == "si"}
    assert "L356" in tagged, tagged


def test_a_pdb_is_never_written_without_element_symbols():
    """Columns 77-78 of a PDB carry the element. Left blank, the reader
    guesses it from the atom name, and CAVER guessed cysteine SG as
    Seaborgium, Phe CE1 as Cerium and Asn ND2 as Neodymium, giving all three
    a 2.0 A van der Waals radius instead of 1.8, 1.7 and 1.55. A cavity is a
    function of atomic radii, so the writer refuses rather than produce a
    file that will be misread."""
    import importlib.util
    import tempfile
    from pathlib import Path

    src = (Path(__file__).resolve().parents[1] / "scripts" / "control_6chj"
           / "superpose.py")
    spec = importlib.util.spec_from_file_location("superpose", src)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    with_elements = {1: ("CYS", {"SG": (0.0, 0.0, 0.0)}, 30.0, {"SG": "S"})}
    without = {1: ("CYS", {"SG": (0.0, 0.0, 0.0)}, 30.0, {})}

    with tempfile.TemporaryDirectory() as d:
        good = Path(d) / "good.pdb"
        assert mod.write_pdb(with_elements, good) == 1
        line = good.read_text().splitlines()[0]
        # The element is in columns 77-78, counting from 1.
        assert line[76:78].strip() == "S", repr(line)

        try:
            mod.write_pdb(without, Path(d) / "bad.pdb")
        except ValueError as exc:
            assert "element symbol" in str(exc)
        else:
            raise AssertionError("wrote a PDB with no element symbols")


def test_cavity_detection_strips_hydrogens_from_every_structure():
    """6CHJ has no hydrogens and 7NXG has 3,059 -- half its atoms. At 7NXG's
    1.95 A hydrogens are not observed, so 7NXG's are riding hydrogens added during
    refinement: a decision of the depositors, not data. Running both as
    deposited compares refinement choices, and
    include_residue_names 20_AA does NOT help, because it filters on RESIDUE
    names so the hydrogens of standard amino acids pass through and narrow
    every tunnel. Measured: 7 tunnel clusters as deposited against 15 with
    them gone. Two objects are comparable only if measured the same way."""
    from pathlib import Path

    runner = (Path(__file__).resolve().parents[1] / "scripts" / "cavities"
              / "run_caver.sh").read_text()
    # The strip happens, and CAVER is pointed at the stripped copy.
    assert 'substr($0,77,2) !~ /H/' in runner
    assert '-pdb "$STRIPPED"' in runner
    assert '-pdb "$PDB_DIR"' not in runner, "CAVER still reads the raw input"
    # It says it is a deviation from as-deposited, with the numbers.
    assert "deliberate deviation" in runner and "3,059" in runner
    # And it refuses to run without the tool rather than approximating.
    assert "no java on PATH" in runner

    # The configs compute tunnels rather than loading them: load_tunnels yes
    # finishes "successfully" with an empty warnings.txt and no output at all.
    for cfg in (Path(__file__).resolve().parents[1] / "scripts"
                / "cavities").glob("config_*.txt"):
        text = cfg.read_text()
        assert "load_tunnels no" in text, cfg.name
        # Chain B is analysed as chain B: the whole point is the difference.
        if "6chj_B" in cfg.name:
            assert "starting_point_residue B:136 B:379" in text


# --------------------------------------------------------------- pyKVFinder
# The objective changed: the deliverable is now a MAPPING -- which amino
# acids of a new sequence line the substrate pockets, and what residue sits
# at each position that has published biochemical evidence. Cavity detection
# is the instrument for that, so these tests are about the instrument not
# quietly deciding the answer.

def _cavities_dir():
    from pathlib import Path
    return Path(__file__).resolve().parents[1] / "scripts" / "cavities"


def _derived(name):
    import csv
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "data" / "derived" / name
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_hydrogens_come_off_every_structure_before_cavity_detection():
    """The policy is settled and it is one policy for crystals and models.
    6CHJ holds zero hydrogens and 7NXG 3,059, so running them as deposited
    compares refinement decisions; at 7NXG's 1.95 A a hydrogen is not seen.
    pyKVFinder must REFUSE a file that still holds them rather than measure
    a cavity narrowed by atoms nobody saw."""
    runner = (_cavities_dir() / "run_pykvfinder.py").read_text()
    maker = (_cavities_dir() / "make_structures.py").read_text()
    assert "still holds" in runner and "hydrogens" in runner
    assert "sys.exit" in runner.split("still holds")[0].rsplit("\n", 3)[0]
    # The element comes from the file, never guessed from the atom name: an
    # atom called HG is mercury in one residue and a gamma hydrogen in
    # another.
    assert 'HYDROGEN = {"H", "D"}' in maker
    assert "never guessed from" in maker
    # And it is recorded as a deviation, with a provenance of usuario: it is
    # a decision, not something the files say for themselves.
    rows = {r["nombre"]: r for r in curated.load_parameters()}
    assert rows["HYDROGENS_STRIPPED"]["procedencia"] == "usuario"


def test_every_pykvfinder_parameter_is_recorded_as_the_tools_default():
    """No paper publishes pyKVFinder settings for 6CHJ or 7NXG, so there is
    nothing to cite and nothing was tuned. Recording them as `literatura`
    would credit a paper with choices it never made -- the same error that
    was caught for four of CAVER's seven settings. The values in the table
    must also BE the installed tool's defaults, which the runner asserts at
    run time; here the table is checked against the runner."""
    import ast
    text = (_cavities_dir() / "run_pykvfinder.py").read_text()
    tree = ast.parse(text)
    defaults = None
    for node in tree.body:
        if isinstance(node, ast.Assign) and \
                getattr(node.targets[0], "id", "") == "DEFAULTS":
            defaults = ast.literal_eval(node.value)
    assert defaults, "run_pykvfinder.py no longer records its defaults"

    rows = {r["nombre"]: r for r in curated.load_parameters()
            if r["nombre"].startswith("PYKVFINDER_")}
    for name, value in defaults.items():
        row = rows[f"PYKVFINDER_{name}"]
        assert row["procedencia"] == "default_de_la_herramienta", name
        assert row["valor"] == str(value), (name, row["valor"], value)
        assert row["referencia"].strip(), name

    # The two switches that are NOT at the tool's default: include_depth and
    # include_hydropathy ship False and were turned on. They may not hide
    # among the defaults, because a setting the project chose and a setting
    # it inherited are different kinds of thing -- and each has to say why
    # turning it on does not decide what enters the analysis. Depth and
    # hydropathy ADD a per-point measurement; no threshold on either exists.
    chosen = {n: r for n, r in rows.items()
              if f"PYKVFINDER_{n.split('PYKVFINDER_')[1]}" not in
              {f"PYKVFINDER_{k}" for k in defaults}}
    assert set(chosen) == {"PYKVFINDER_include_depth",
                           "PYKVFINDER_include_hydropathy"}, sorted(chosen)
    for name, row in chosen.items():
        assert row["procedencia"] == "usuario", name
        assert row["valor"] == "True", name
        assert "False" in row["referencia"], \
            f"{name} must record the default it departs from"


def test_no_detected_cavity_is_declared_to_be_a_published_one():
    """pyKVFinder names its cavities KAA, KAB, ...; vollheyde2022 names
    theirs C1 to C4. Saying KAB IS C2 is an equivalence between two tools'
    output, and this project does not assert one it has not measured -- it
    already had to retract Ma1 A360 = AtfA G355. So the detected id and the
    published id live in two columns and no row merges them."""
    rows = _derived("cavity_control.tsv")
    assert rows
    published = {r["published_cavity"] for r in rows}
    assert published <= {"", "C4", "bolsillo_alcohol"}, published
    for r in rows:
        for cav in filter(None, r["cavities_lined"].split(";")):
            assert cav.startswith("K"), (r["position"], cav)
            assert cav not in published


def test_a_position_that_lines_no_cavity_is_not_reported_as_missing_data():
    """The first version of the control read each position's residue off the
    cavity lists, so a position lining NO cavity came out as "not resolved".
    That turns a measurement into missing data, which is the same error as
    reading an alignment gap as an absence. The residue is read from the
    structure instead, independently of any cavity."""
    rows = _derived("cavity_control.tsv")
    empty = [r for r in rows if not r["cavities_lined"]]
    assert empty, "the table no longer holds a position that lines nothing"
    for r in empty:
        assert r["resolved_in_structure"] == "si", r["position"]
        assert r["residue_in_structure"] == r["position"][0], r["position"]
        assert r["residue_matches_table"] == "si", r["position"]


def test_every_cavity_number_says_which_object_and_which_state():
    """Nothing is pooled between 6CHJ chain A, 6CHJ chain B and 7NXG: they
    are three objects in two conformational states, and where a cavity
    exists in one and not another THAT is the datum. So a volume with no
    object and no state attached cannot be written at all."""
    states = {"6chj_A": "abierta", "6chj_B": "abierta",
              "6chj_A_truncated": "abierta", "6chj_B_truncated": "abierta",
              "7nxg_A": "cerrada"}
    for name in ("cavity_control.tsv", "cavities_pykvfinder.tsv"):
        rows = _derived(name)
        assert rows, name
        for r in rows:
            assert r["object"] in states, (name, r["object"])
            assert r["conformational_state"].startswith(states[r["object"]]), \
                (name, r["object"], r["conformational_state"])


# ------------------------------------------- a measured negative is evidence

def _mutations():
    import csv
    from pathlib import Path
    path = (Path(__file__).resolve().parents[1] / "data" / "characterized"
            / "mutations.csv")
    return {r["mutation"]: r for r in csv.DictReader(path.open())}


def test_a_measured_negative_is_not_an_unassayed_position():
    """mancipe2022 assayed A357V, A359I and L364F and they came back with no
    significant change in selectivity toward fatty alcohols. That is a result
    about those positions: `solo_posicion_mutada` would lose it and `ninguno`
    would claim nobody looked. And the data are NOT published -- the paper
    says "results not shown" -- so nothing about them can be verified, which
    is why the marker is in effect_type and not in prose."""
    from wsdgat import curated, pocket
    from wsdgat.cli import _effect_of

    muts = _mutations()
    for name in ("A357V", "A359I", "L364F"):
        r = muts[name]
        assert r["effect_type"] == "specificity_unchanged_data_not_shown", r
        assert r["source_id"] == "mancipe2022"
        # A negative result has no magnitude, and inventing one would be the
        # worst possible form of this error.
        assert not r["magnitude"] and not r["unit"], r
        assert "results not shown" in r["notes"], r

    data = curated.load()
    for pos in (357, 359, 364):
        effect, detail = _effect_of(data, "ma1_maquaeolei", pos)
        assert effect == pocket.NO_CHANGE, (pos, effect)
        assert effect in pocket.EFFECTS
        assert detail and "no significant change" in detail[0]


def test_an_inactive_mutant_is_never_read_as_an_absence_of_effect():
    """N411V "resulted in an inactive enzyme that could not be assayed". No
    specificity measurement exists for that position at all, so it is neither
    a null result nor a measured zero -- the same rule as `nd` in
    enzymes.csv. It also stays `sin_asignar`, because no assay ever reported
    on it and the structure's opinion is not an assay."""
    from wsdgat import curated, pocket
    from wsdgat.cli import _effect_of, _governs

    r = _mutations()["N411V"]
    assert r["effect_type"] == "not_assayable_inactive_enzyme", r
    assert not r["magnitude"] and not r["unit"], r
    assert "NOT AN ABSENCE OF EFFECT" in r["notes"].upper()

    effect, detail = _effect_of(curated.load(), "ma1_maquaeolei", 411)
    assert effect == pocket.NOT_ASSAYABLE, effect
    assert effect in pocket.EFFECTS
    assert "not assayable" in detail[0]
    assert _governs("ma1_maquaeolei", 411, "substrate pocket") == "sin_asignar"


def test_a_lining_residue_nobody_mutated_carries_no_effect():
    """mancipe2022 lists seventeen residues lining the fatty alcohol pocket.
    L10 and F374 have no mutant in any paper this repository cites, so they
    are the published cavity's own evidence kind and carry no effect: lining
    a cavity in a crystal is not an activity measurement."""
    import csv
    from pathlib import Path

    from wsdgat import pocket

    path = (Path(__file__).resolve().parents[1] / "data" / "characterized"
            / "cavities.csv")
    rows = [r for r in csv.DictReader(path.open())
            if r["cavity_id"] == "bolsillo_alcohol"]
    assert len(rows) == 17, len(rows)
    never = {r["position"]: r for r in rows if not r["mutated_in"]}
    assert sorted(never) == ["10", "374"], sorted(never)
    for r in never.values():
        assert r["evidence"] == pocket.PUBLISHED_CAVITY, r
        assert r["effect"] == "ninguno", r
        assert r["source_id"], r


def test_the_a403_discrepancy_of_the_paper_is_recorded_not_hidden():
    """mancipe2022's lining list reads "A403" while its own next sentence,
    its plasmid table and 6CHJ all say I403. The residue loaded is I, and
    the paper's literal wording stays in the note so the correction is
    visible and reversible rather than silently applied."""
    import csv
    from pathlib import Path

    path = (Path(__file__).resolve().parents[1] / "data" / "characterized"
            / "cavities.csv")
    row = next(r for r in csv.DictReader(path.open())
               if r["cavity_id"] == "bolsillo_alcohol" and r["position"] == "403")
    assert row["residue"] == "I", row
    assert "A403" in row["notes"] and "6CHJ" in row["notes"]
    assert "I403A" in row["notes"]


def test_the_truncation_test_keeps_its_columns_apart():
    """The two chains of 6CHJ do not model the same residues, so both are
    truncated to the 394 they share and all four are reported side by side.
    Averaging them would erase the result, which is that the same 394
    residues merge in one chain and not in the other -- so the cause is in
    the coordinates, not in what was modelled."""
    rows = _derived("cavity_control.tsv")
    objects = {r["object"] for r in rows}
    assert {"6chj_A", "6chj_B", "6chj_A_truncated",
            "6chj_B_truncated"} <= objects, objects
    for r in rows:
        if r["object"].endswith("_truncated"):
            assert "394" in r["conformational_state"], r["conformational_state"]

    maker = (_cavities_dir() / "make_structures.py").read_text()
    # The truncation names every residue it removes before writing the file.
    assert "dropping" in maker and "--restrict-to" in maker
    # And it is the INPUT that is truncated: no parameter moves.
    runner = (_cavities_dir() / "run_pykvfinder.py").read_text()
    assert "check_defaults" in runner


# ------------------------------------------------- the predicted models

def _models_dir():
    from pathlib import Path
    return Path(__file__).resolve().parents[1] / "scripts" / "models"


def test_the_noise_floor_is_measured_on_all_five_models_not_on_rank_001():
    """ColabFold ranks by GLOBAL mean pLDDT and the five models sit inside
    four points of it, with a different model winning in each of the two
    proteins -- so rank_001 is close to a coin toss. Measuring only rank_001
    would measure that toss, and "the model reproduces the crystal" would
    have no scale: if the five differ from each other as much as one differs
    from the crystal, the comparison measures nothing."""
    rows = _derived("model_cavity_noise.tsv")
    assert rows
    for r in rows:
        ranks = [x.split(":")[0] for x in
                 r["largest_cavity_per_rank_a3"].split(";")]
        assert ranks == ["001", "002", "003", "004", "005"], r
        assert 0 <= int(r["lines_a_cavity_in_n_of_5"]) <= 5, r
        # The numbering of a prediction has to be the numbering of the
        # papers, or every position in this table points somewhere else.
        assert r["residue_matches_table"] == "si", r

    script = (_models_dir() / "noise_floor.py").read_text()
    # The five UNRELAXED ones, and the reason has to be on the record:
    # num_relax was 1, so only rank_001 was relaxed, and mixing one relaxed
    # model with four unrelaxed ones would put the relaxation inside the
    # spread it is meant to be measured against.
    assert "unrelaxed" in script and "num_relax was 1" in script
    # One seed, no dropout: this is model-to-model variation between five
    # networks and NOT the sampling noise of one network.
    assert "not the sampling noise" in script.lower()


def test_no_plddt_threshold_exists_anywhere():
    """pLDDT is reported per residue and nothing is discarded by it. A
    confidence cutoff would be a criterion deciding what enters the
    analysis, and this project does not invent those."""
    rows = _derived("model_cavity_noise.tsv")
    # The table keeps its low-confidence rows: the lowest here is in the 60s.
    assert min(float(r["plddt_min"]) for r in rows) < 75, \
        "no low-confidence position survived, which suggests one was filtered"
    assert len(rows) == 24, len(rows)

    table = {r["nombre"].lower() for r in curated.load_parameters()}
    assert not [n for n in table
                if "plddt" in n and ("min" in n or "cut" in n
                                     or "threshold" in n or "umbral" in n)]
    script = (_models_dir() / "noise_floor.py").read_text()
    assert "NO pLDDT THRESHOLD EXISTS" in script


def test_the_models_are_recorded_by_hash_because_they_are_not_in_git():
    """The ColabFold results are 66 MB and live under results/, which
    .gitignore excludes -- deliberately, because a PDB carries the sequence
    and this repository never commits sequence data. So the files everything
    downstream rests on are not versioned, and a committed manifest of
    sha256 plus the two configs verbatim is what keeps the record. A hash is
    not sequence data, which is what makes it committable."""
    import json
    from pathlib import Path

    rows = _derived("models_manifest.tsv")
    assert rows
    for r in rows:
        assert len(r["sha256"]) == 64, r
        assert int(r["bytes"]) >= 0
        assert r["role"], r
    kinds = {k for r in rows for k in
             ("relaxed", "unrelaxed", "scores", "config") if k in r["file"]}
    assert kinds == {"relaxed", "unrelaxed", "scores", "config"}, kinds

    # A file name is NEVER normalised: it states the rank and which of the
    # five models won, and a different model won in each protein.
    import re
    models_won = set()
    for r in rows:
        if "_relaxed_rank_001_" in r["file"]:
            models_won.add(re.search(r"model_(\d+)", r["file"]).group(1))
    assert len(models_won) == 2, \
        f"the same model won in both proteins ({models_won}): check the files"

    path = (Path(__file__).resolve().parents[1] / "data" / "derived"
            / "models_config.json")
    cfg = json.loads(path.read_text())
    # The user's instruction was identical parameters for every sequence, so
    # whether they are identical is asserted in the file, not in a sentence.
    assert cfg["identical_across_proteins"] is True
    for one in cfg["configs"].values():
        assert one["num_relax"] == 1 and one["use_templates"] is False
        # The setting that decides whether two runs of one sequence agree.
        assert one["recycle_early_stop_tolerance"] == 0.0
        assert one["num_recycles"] == 3 and one["num_models"] == 5


def test_every_colabfold_setting_in_the_table_matches_the_run():
    """A parameters row that disagrees with the config.json of the run it
    describes is a false statement about which numbers produced the
    models."""
    import json
    from pathlib import Path

    path = (Path(__file__).resolve().parents[1] / "data" / "derived"
            / "models_config.json")
    cfg = next(iter(json.loads(path.read_text())["configs"].values()))
    rows = {r["nombre"]: r for r in curated.load_parameters()
            if r["nombre"].startswith("COLABFOLD_")}
    assert rows
    for name, key in (("num_relax", "num_relax"),
                      ("num_models", "num_models"),
                      ("num_recycles", "num_recycles"),
                      ("recycle_early_stop_tolerance",
                       "recycle_early_stop_tolerance"),
                      ("model_type", "model_type"),
                      ("msa_mode", "msa_mode"),
                      ("pair_mode", "pair_mode"),
                      ("num_seeds", "num_seeds"),
                      ("use_dropout", "use_dropout"),
                      ("rank_by", "rank_by")):
        row = rows[f"COLABFOLD_{name}"]
        assert row["valor"] == str(cfg[key]), (name, row["valor"], cfg[key])
        assert row["referencia"].strip(), name
    # num_relax = 1 is the ONE setting that was chosen rather than inherited:
    # the notebook at that commit ships 0.
    assert rows["COLABFOLD_num_relax"]["procedencia"] == "usuario"
    assert rows["COLABFOLD_template_mode"]["procedencia"] == "usuario"


# ------------------------------------- truncating a model, and depth

def test_truncating_a_model_keeps_the_plddt_column_byte_for_byte():
    """The truncation of a predicted model is a LINE filter, not a parse and
    rewrite, and the reason is the B-factor column: in a ColabFold model it
    holds the per-residue pLDDT, and rewriting through the CIF path would
    average it over each residue. A filter that silently coarsens its input
    is worse than no filter. Hydrogens still go by element symbol."""
    import importlib.util
    import tempfile
    from pathlib import Path

    spec = importlib.util.spec_from_file_location(
        "make_structures", _cavities_dir() / "make_structures.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    # Real column widths, so the element symbol lands in 77-78 where the
    # reader looks for it: an atom called HA is a gamma hydrogen in one
    # residue and mercury in another, so the element is never guessed from
    # the name.
    def atom(serial, name, resname, num, plddt, element):
        return (f"ATOM  {serial:>5}  {name:<4}{resname} A{num:>4}"
                f"    {0.0:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{plddt:6.2f}"
                f"          {element:>2}\n")

    lines = [atom(1, "N", "MET", 1, 77.11, "N"),
             atom(2, "CA", "MET", 1, 77.11, "C"),
             atom(3, "HA", "MET", 1, 77.11, "H"),
             atom(4, "N", "GLY", 2, 42.37, "N")]
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "model.pdb"
        src.write_text("".join(lines))
        dest = Path(tmp) / "out.pdb"
        kept, atoms, hydrogens, dropped = mod.filter_pdb(src, dest,
                                                         allowed={1})
        assert kept == {1} and atoms == 2 and hydrogens == 1
        assert dropped == {2: "GLY"}
        written = [l for l in dest.read_text().splitlines()
                   if l.startswith("ATOM")]
        # Byte for byte, so 77.11 is still 77.11 and not a residue mean.
        assert written == [lines[0].rstrip("\n"), lines[1].rstrip("\n")]
        # And the dropped residue's pLDDT is gone with it, not averaged in.
        assert "42.37" not in dest.read_text()


def test_the_depth_table_compares_a_position_with_its_own_cavity():
    """Depth is reported against the OTHER interface residues of the SAME
    cavity. Comparing a pocket position with the whole protein would compare
    pocket against not-pocket, which is an easier and different question
    than the one the deliverable needs: which residues of one pocket the
    literature singled out."""
    rows = _derived("pocket_depth.tsv")
    assert rows
    for r in rows:
        assert float(r["depth_a"]) >= 0, r
        assert 0 <= float(r["depth_percentile_in_cavity"]) <= 100, r
        assert int(r["cavity_n_interface_residues"]) >= 1, r
        # Nothing is pooled: every row says which object and which state.
        assert r["object"] and r["state"] and r["reference_enzyme"], r
        assert r["is_largest_cavity"] in ("si", "no"), r
        # Hydropathy exists only at surface points, so it may be empty --
        # and an empty one is never written as a zero.
        assert r["hydropathy"] == "" or -5 < float(r["hydropathy"]) < 5, r

    # Crystals and models are both measured, and the crystals keep their
    # conformational state on every row.
    states = {r["state"] for r in rows}
    assert {"cristal_cadena_A", "cristal_cadena_B"} <= states, states
    assert any("truncado" in s for s in states), states
    for r in rows:
        if r["source"] == "6CHJ":
            assert r["conformation"] == "abierto", r
        if r["source"] == "7NXG":
            assert r["conformation"] == "cerrado", r


def test_no_depth_cutoff_is_introduced_anywhere():
    """Depth is the variable that may separate residues inside one cavity,
    which is what membership and volume cannot do. That makes a depth
    threshold the obvious next thing to invent, and it is exactly what this
    project does not do alone: what is reported is one distribution against
    another."""
    table = {r["nombre"].lower() for r in curated.load_parameters()}
    assert not [n for n in table
                if "depth" in n and ("min" in n or "cut" in n
                                     or "threshold" in n or "umbral" in n)]
    script = (_cavities_dir() / "depth_profile.py").read_text()
    assert "NO DEPTH CUTOFF IS CHOSEN HERE" in script
    # The cutoff-free reading rule, and the one place a cutoff would hide:
    # which residues line which cavity is pyKVFinder's own answer, never a
    # distance of ours. That is what disqualified CAVER for this job.
    assert "never a distance cutoff of ours" in script

    rows = _derived("pocket_depth.tsv")
    # The background has to be IN the table, or a reader has no distribution
    # to compare against and a threshold becomes the only way to read it.
    for key in ("cavity_depth_median_a", "cavity_depth_max_a",
                "cavity_n_interface_residues", "depth_percentile_in_cavity"):
        assert all(r[key] != "" for r in rows), key


def _assert_the_plddt_row_is_a_range():
    rows = {r["nombre"]: r for r in curated.load_parameters()
            if "PLDDT" in r["nombre"]}
    row = rows["PLDDT_TRIM_RANGE"]
    lo, hi = row["valor"].split("-")
    assert (int(lo), int(hi)) == (65, 75), row["valor"]
    # Derived, not chosen: the basin came out of the sweep against the
    # crystal trim, and its WIDTH is the margin inside which the answer
    # does not change.
    assert row["procedencia"] == "derivado_de_los_datos", row
    for must in ("65, 70 y 75", "MARCADA", "plddt_sweep.tsv",
                 "no son replicas independientes"):
        assert must in row["referencia"], must
    # And no row anywhere is a single pLDDT cut on a residue or a position.
    assert not [n for n in rows if n not in
                ("PLDDT_TRIM_RANGE", "PLDDT_TRIM_STEP")], sorted(rows)


def test_the_plddt_proxy_is_reported_without_a_threshold_being_chosen():
    """Whether pLDDT predicts which residues a crystal fails to resolve is
    the test that decides if the trim needs a crystal at all -- and it is
    exactly where a threshold would get invented. What the table carries is
    a rank statistic that needs no threshold (AUC), the overlap in both
    directions, and where a cut WOULD fall with the error it makes each
    way. Choosing one is the project owner's decision."""
    rows = _derived("plddt_vs_crystal.tsv")
    assert rows
    for r in rows:
        assert 0.0 <= float(r["auc_no_threshold"]) <= 1.0, r
        assert r["a_perfect_separator_exists"] in ("si", "no"), r
        # Both error directions, always, so neither can hide.
        missed = int(r["unresolved_missed_by_that_cut"])
        caught = int(r["resolved_caught_by_that_cut"])
        assert missed <= int(r["n_unresolved_in_crystal"]), r
        assert caught <= int(r["n_resolved_in_crystal"]), r
        # And the overlap stated from both sides.
        assert r["unresolved_above_min_resolved"] != "", r
        assert r["resolved_below_max_unresolved"] != "", r

    # The five models of each comparison, never one: a model that wins on
    # global pLDDT is close to a coin toss.
    for key in {(r["reference_enzyme"], r["crystal"]) for r in rows}:
        ranks = sorted(r["rank"] for r in rows
                       if (r["reference_enzyme"], r["crystal"]) == key)
        assert ranks == ["001", "002", "003", "004", "005"], key

    # No single pLDDT CUT has been adopted, and that is the whole point.
    # What the table holds is the RANGE, which is a different object: every
    # structure is processed at all three of its values and anything that
    # changes between them is flagged, the same way the five models, the
    # two chains and the two trims are all carried rather than collapsed.
    _assert_the_plddt_row_is_a_range()


def test_the_unresolved_residue_sets_are_the_pre_registered_ones():
    """The sets were named in writing before the truncation ran. Reading
    them back off a structure file would let a later change to that file
    move the test silently, which is the opposite of pre-registering it."""
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "plddt_vs_crystal", _models_dir() / "plddt_vs_crystal.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sizes = {k: len(mod.expand(v)) for k, v in mod.MISSING.items()}
    assert sizes == {("ma1_maquaeolei", "6CHJ_A"): 59,
                     ("ma1_maquaeolei", "6CHJ_B"): 44,
                     ("atfa_abaylyi", "7NXG_A"): 73}, sizes
    # 7NXG's five expression-tag residues (-4 to 0) are in neither the
    # protein nor the model, so they are not part of any set.
    assert min(mod.expand(mod.MISSING[("atfa_abaylyi", "7NXG_A")])) >= 1


def test_the_plddt_trim_is_swept_and_no_cut_is_adopted():
    """Sweeping is not choosing. Trimming a model by pLDDT is the only trim
    a new sequence could have, and the question is whether the answer is
    flat over a range or has a cliff -- which is answered by running the
    whole range, not by picking a number. The crystal-trimmed numbers sit
    in the same table as the reference they are compared against."""
    rows = _derived("plddt_sweep.tsv")
    cuts = sorted({float(r["plddt_cut"]) for r in rows if r["plddt_cut"]})
    assert cuts == [float(c) for c in range(40, 95, 5)], cuts
    # Five models per cut per protein, never one.
    seen = collections.Counter((r["reference_enzyme"], r["trim"])
                               for r in rows)
    assert set(seen.values()) == {5}, seen
    # The reference is in the table, so the sweep can never be read alone.
    assert {r["trim"] for r in rows if not r["plddt_cut"]} == {
        "cristal_6CHJ_A", "cristal_6CHJ_B", "cristal_7NXG_A"}

    for r in rows:
        assert int(r["n_residues_kept"]) > 0, r
        assert float(r["largest_cavity_a3"]) > 0, r
        # A position trimmed away is NOT a position that lines no cavity,
        # and the count only ever covers positions still in the structure.
        assert int(r["n_evidence_positions_in_largest"]) <= 22, r
        assert r["alcohol_shallower_than_acylcoa"] in ("si", "no", ""), r

    # The sweep is what the range was derived from, so the row must cite
    # being derived and not chosen.
    _assert_the_plddt_row_is_a_range()


# ------------------------------- published conservation, and no DOI

def test_a_published_conservation_position_is_not_a_measurement():
    """Galvan et al.'s ten rvET positions come from a computational
    conservation analysis and nobody mutated or assayed any of them. They
    need an evidence level of their own: not MEASURED, which would claim an
    assay nobody ran, and not STRUCTURAL_CANDIDATE, which is reserved for
    what this pipeline proposes and which may not cite a paper."""
    from wsdgat import pocket

    rows = curated.load().conservation
    assert len(rows) == 10, len(rows)
    assert {r["evidence"] for r in rows} == {pocket.PUBLISHED_CONSERVATION}
    assert {r["effect"] for r in rows} == {"ninguno"}
    assert not pocket.validate_candidates(rows)

    # The two obligations, each checked by breaking it.
    assert pocket.validate_candidates(
        [dict(rows[0], source_id="")]), "a source_id must be required"
    assert pocket.validate_candidates(
        [dict(rows[0], effect="cuantificado")]), \
        "a conservation score is not an activity measurement"

    # Whose numbering the number is in IS the datum: the same position is
    # Arg234 in AbWSD1 and Arg252 in enzyme 150478.
    for r in rows:
        assert r["reference_numbering"].strip(), r
    # The four in enzyme 144528's numbering have no solved structure, so
    # they name no protein of enzymes.csv and cannot be measured.
    unmeasurable = [r for r in rows if not r["protein"]]
    assert len(unmeasurable) == 4, unmeasurable
    measured = _derived("conservation_depth.tsv")
    assert not [r for r in measured
                if r["position"] in {f"{u['residue']}{u['position']}"
                                     for u in unmeasurable}]


def test_an_unpublished_manuscript_is_identified_by_hash_not_by_a_fake_doi():
    """A requirement that forces an identifier to be invented is worse than
    one that admits "there is none, and here is how to identify it anyway".
    So the DOI may say `manuscrito_inedito` -- which is not an empty cell,
    because an empty cell would mean nobody looked -- but only when the row
    carries the sha256 of the exact file the rows were read from, which is
    what makes "which version" answerable."""
    data = curated.load()
    row = next(r for r in data.sources if r["source_id"] == "galvan2026")
    assert row["doi"] == curated.UNPUBLISHED
    assert len(row["file_sha256"]) == 64
    assert row["file_name"] and row["file_date"]
    assert not curated.validate(data)

    import dataclasses
    for broken in ("file_sha256", "file_name", "file_date"):
        bad = dataclasses.replace(
            data, sources=[dict(r, **{broken: ""})
                           if r["source_id"] == "galvan2026" else r
                           for r in data.sources])
        assert any("galvan2026" in m for m in curated.validate(bad)), broken
    # And a DOI is still required of everybody else.
    bad = dataclasses.replace(
        data, sources=[dict(r, doi="") for r in data.sources])
    assert len(curated.validate(bad)) >= len(data.sources)


def test_the_predicted_conformation_is_measured_per_residue():
    """AlphaFold predicts ONE conformation, and for a protein with an open
    and a closed state it can predict the one that does not answer the
    question. A global RMSD hides exactly that: a local hinge is a few
    large deviations inside an otherwise good fit. So the deviation is
    recorded per residue, and the crystal's state travels with every row.

    The finding this asserts: both models put the mobile helix where the
    OPEN crystal has it. For Ma1, whose crystal is open, that is agreement;
    for AtfA, whose crystal is closed, it is a 6-11 A disagreement at the
    helix inside a 1.2 A median fit."""
    rows = _derived("model_conformation.tsv")
    assert rows
    assert {r["crystal_state"] for r in rows} == {
        "cerrado, con acido miristico", "abierto, sin acil-CoA"}

    def dev(enz, pos):
        return [float(r["ca_deviation_a"]) for r in rows
                if r["reference_enzyme"] == enz
                and int(r["position"]) == pos]

    # The catalytic centre agrees in both proteins, which is what makes the
    # helix number mean something rather than being a bad model.
    assert max(dev("atfa_abaylyi", 139)) < 2.5
    assert max(dev("ma1_maquaeolei", 136)) < 2.5
    # AtfA's mobile helix does NOT agree with its closed crystal.
    assert min(dev("atfa_abaylyi", 355)) > 5.0, dev("atfa_abaylyi", 355)
    # Ma1's same helix DOES agree with its open crystal.
    for pos in (356, 357, 359, 360, 363, 364):
        assert max(dev("ma1_maquaeolei", pos)) < 4.0, (pos,
                                                       dev("ma1_maquaeolei", pos))


def test_the_positive_control_processes_the_whole_basin_not_one_cut():
    """The rule the basin became: every structure at 65, 70 AND 75, with
    anything that changes between them flagged. Collapsing to one cut here
    would be inconsistent with carrying five models, two chains and two
    trims everywhere else."""
    rows = _derived("positive_control_depth.tsv")
    cuts = {s.split("recortado_plddt_")[1] for r in rows
            if "recortado_plddt_" in (s := r["state"])}
    assert cuts == {"65", "70", "75"}, cuts
    # And the untrimmed relaxed model too, which is what the trim is
    # measured against.
    assert any(r["state"].endswith("sin_hidrogenos") for r in rows)

    # The hydrogens of the relaxation come off AFTER it, two steps in that
    # order, and the state column says so on every row.
    for r in rows:
        assert "_relaxed" in r["state"] and "sin_hidrogenos" in r["state"], r
        assert r["conformation"].startswith("abierto_medido"), r

    # The finding: membership is stable across the basin and depth is not.
    # Nothing here may silently become a threshold on depth.
    by = collections.defaultdict(dict)
    for r in rows:
        if "recortado_plddt_" in r["state"] and r["is_largest_cavity"] == "si":
            by[r["position"]][r["state"].split("plddt_")[1]] = r
    ma1 = {p: v for p, v in by.items() if len(v) == 3}
    assert ma1, by
    moved = [p for p, v in ma1.items()
             if max(float(x["depth_a"]) for x in v.values())
             - min(float(x["depth_a"]) for x in v.values()) > 2.0]
    assert moved, ("if no position's depth moved across the basin, the "
                   "finding that membership is stable and depth is not has "
                   "changed and the roadmap says otherwise")


def test_relaxation_changes_the_cavity_less_than_the_model_to_model_spread():
    """The free control of num_relax = 1. Relaxing rank_001 shrinks its
    largest cavity by about 8 % and moves no position in or out of it --
    against a factor of 2.15 between the five models of the same protein.
    So the decision to relax one model is not what the cavity numbers rest
    on, which is the only reason the five unrelaxed ones could be used as
    the noise floor."""
    control = _derived("positive_control_depth.tsv")
    unrelaxed = _derived("pocket_depth.tsv")

    def largest(rows, pred):
        hit = [float(r["cavity_volume_a3"]) for r in rows
               if pred(r) and r["is_largest_cavity"] == "si"]
        return max(hit) if hit else None

    for enz in ("ma1_maquaeolei", "atfa_abaylyi"):
        rel = largest(control, lambda r, e=enz:
                      r["reference_enzyme"] == e
                      and r["state"].endswith("sin_hidrogenos"))
        unr = largest(unrelaxed, lambda r, e=enz:
                      r["reference_enzyme"] == e
                      and r["state"] == "modelo_colabfold"
                      and "rank_001" in r["object"])
        assert rel and unr, enz
        assert abs(rel - unr) / unr < 0.15, (enz, unr, rel)


def test_the_separation_flag_is_known_to_be_decided_by_two_positions():
    """The contradiction that had to be reconciled: the sweep said the
    alcohol/acyl-CoA depth ordering does not hold at cut 75 and the
    positive control said it does. It is neither the relaxation nor the
    model: the flag compares one group's MAXIMUM with the other's MINIMUM,
    so two positions of eighteen decide it, and L408 moved 15.5 percentile
    points on relaxation while both group medians moved about one.

    This test exists so that nobody later reads that flag as a result. It
    asserts the medians agree and leaves the flag out of it."""
    control = _derived("positive_control_depth.tsv")
    key = {r["position"]: r for r in _derived("key_positions.tsv")
           if r["reference_enzyme"] == "ma1_maquaeolei"}

    at75 = {r["position"]: r for r in control
            if r["reference_enzyme"] == "ma1_maquaeolei"
            and r["state"].endswith("plddt_75")
            and r["is_largest_cavity"] == "si"}
    assert at75
    import statistics
    groups = collections.defaultdict(list)
    for pos, r in at75.items():
        groups[key[pos]["governs"]].append(
            float(r["depth_percentile_in_cavity"]))
    alcohol = groups["alcohol"]
    acyl = groups["acil-CoA"]
    assert len(alcohol) >= 10 and len(acyl) == 5, (len(alcohol), len(acyl))
    # The medians agree with the unrelaxed object's (56.7 and 88.1): the
    # distributions are the same object seen twice.
    assert abs(statistics.median(alcohol) - 56.7) < 5, statistics.median(alcohol)
    assert abs(statistics.median(acyl) - 88.1) < 5, statistics.median(acyl)
    # And the gap that decides the flag is a handful of points, which is
    # the whole point: it is not a separation with any margin.
    assert abs(max(alcohol) - min(acyl)) < 15, (max(alcohol), min(acyl))

    # No cut was adopted and no depth tolerance invented in the process.
    names = {r["nombre"].lower() for r in curated.load_parameters()}
    assert not [n for n in names if "depth" in n and
                ("tol" in n or "cut" in n or "min" in n or "umbral" in n)]
    _assert_the_plddt_row_is_a_range()


def test_only_rank_001_was_relaxed_so_there_is_no_relaxed_quintuplet():
    """num_relax = 1, so ColabFold relaxed rank_001 and nothing else: there
    are two relaxed PDBs in the whole run, one per protein. Any question of
    the form "do the five relaxed models agree" cannot be answered from
    this run, and relaxing the other four would be a new run and a
    decision. The manifest is where that is checked, because the models
    themselves are not in git."""
    rows = _derived("models_manifest.tsv")
    relaxed = [r for r in rows if "_relaxed_rank_" in r["file"]
               and "_unrelaxed_" not in r["file"]
               and r["file"].endswith(".pdb")]
    assert len(relaxed) == 2, [r["file"] for r in relaxed]
    assert {r["protein"] for r in relaxed} == {"ma1_maquaeolei",
                                               "atfa_abaylyi"}
    unrelaxed = [r for r in rows if "_unrelaxed_rank_" in r["file"]
                 and r["file"].endswith(".pdb")]
    assert len(unrelaxed) == 10, len(unrelaxed)


# --------------------- the verified reference-position table, docs/

def _reference_positions():
    from pathlib import Path
    return (Path(__file__).resolve().parents[1] / "docs"
            / "reference_positions.md").read_text()


def _reference_rows():
    """The 22 pocket rows of docs/reference_positions.md, parsed."""
    rows = {}
    for line in _reference_positions().splitlines():
        if not line.startswith("| "):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        if len(cells) != 6 or cells[1] not in (
                "Leu", "Phe", "Met", "Gly", "Gln", "Thr", "Ala", "Val",
                "Ile", "Asn", "His", "Asp"):
            continue
        # The motif's four rows are a block apart and are never pocket
        # positions, so they are not counted among the 22 -- the same
        # separation pocket.reference_positions() makes by the pocket cell.
        if cells[2] == "motivo HHxxxDG":
            continue
        rows[cells[0]] = {"wt": cells[1], "pocket": cells[2],
                          "mutants": cells[3], "evidence": cells[4],
                          "source": cells[5]}
    return rows


def test_the_reference_table_has_its_twentytwo_positions():
    rows = _reference_rows()
    assert len(rows) == 22, sorted(rows)
    # The motif is a separate block and is never a pocket position.
    assert not {"H135", "H136", "D140", "G141"} & set(rows)
    assert "H135, H136, D140, G141" in _reference_positions()
    # D8 was deliberately not invented.
    assert "D8 queda PENDIENTE DE VERIFICAR" in _reference_positions()


def test_position_403_is_isoleucine_and_not_alanine():
    """Mancipe's lining-residue sentence reads "A403" and everything else in
    the same paper says I403: the plasmids are pWEMBa1-I403A/-I403F/-I403L,
    the body says I403 throughout, and 6CHJ carries ILE at 403 in both
    chains. The typo is recorded with its evidence so that nobody
    "corrects" it the other way round."""
    row = _reference_rows()["I403"]
    assert row["wt"] == "Ile"
    assert row["mutants"] == "I403A, I403F, I403L"
    doc = _reference_positions()
    assert "error de imprenta" in doc and "pWEMBa1-I403A" in doc

    # And the curated table already agrees, by an independent route.
    import csv
    from pathlib import Path as _P
    with (_P(__file__).resolve().parents[1] / "data" / "characterized"
          / "cavities.csv").open() as fh:
        cavities = list(csv.DictReader(fh))
    cav = [r for r in cavities
           if r["protein"] == "ma1_maquaeolei" and r["position"] == "403"]
    assert cav and {r["residue"] for r in cav} == {"I"}, cav
    muts = {r["mutation"] for r in curated.load().mutations
            if r["enzyme_id"] == "ma1_maquaeolei" and r["position"] == "403"}
    assert muts == {"I403A", "I403F", "I403L"}, muts
    assert not [m for m in muts if m.startswith("A403")]


def test_l356_and_m405_point_at_barney_and_not_at_mancipe():
    """Mancipe's plasmid table marks both "see reference 28", which is a THIRD
    Barney paper -- not barney2012 (AEM 78) and not barney2013 (AEM 79).
    Verified by exclusion on 2026-12-09: barney2013 is on disk and mentions
    neither L356 nor M405, so reference 28 is the only candidate left. The
    paper itself is NOT on disk, and its source row says so."""
    rows = _reference_rows()
    for pos in ("L356", "M405"):
        assert "barney2015" in rows[pos]["source"], rows[pos]

    data = curated.load()
    src = {r["source_id"]: r for r in data.sources}
    assert "barney2015" in src, "the source of L356 and M405 has to exist"
    row = src["barney2015"]
    assert row["doi"] == "10.1007/s00253-015-6783-y", row
    assert "9675-9684" in row["journal"], row
    assert "Ohlert" in row["authors"] and "Lijewski" in row["authors"], row
    # It is a third Barney paper, not one of the two already there.
    assert row["doi"] not in {src["barney2012"]["doi"],
                              src["barney2013"]["doi"]}
    # And the attribution rests on a marker plus metadata, not on a reading.
    assert "NOT ON DISK" in row["notes"], row["notes"]

    # Every construct of those two positions now cites it, and none cites
    # mancipe2022, who re-assayed them but did not make them.
    for r in data.mutations:
        if r["enzyme_id"] == "ma1_maquaeolei" and r["position"] in ("356",):
            assert curated.cited_sources(r) == ["barney2015"], r
        if r["mutation"] in ("M405F", "M405W"):
            assert curated.cited_sources(r) == ["barney2015"], r


def test_a360_is_barneys_construct_and_the_correction_is_recorded():
    """The one difference where the repository was right and the transcribed
    table was wrong. Mancipe's plasmid table reads "see reference 27, 28" for
    pWEMBa1-A360F/-A360I/-A360V and his text says the residue was identified
    before the structure was solved, so the construct is Barney's. Reference
    27 is barney2013, which is on disk and contains all three."""
    row = _reference_rows()["A360"]
    assert "barney2013" in row["source"] and "barney2015" in row["source"], row
    assert "mancipe2022" not in row["source"], row
    doc = _reference_positions()
    assert "see reference 27, 28" in doc
    assert "el repo tenía razón y esta tabla estaba mal" in doc

    for r in curated.load().mutations:
        if r["enzyme_id"] == "ma1_maquaeolei" and r["position"] == "360":
            assert curated.cited_sources(r) == ["barney2013", "barney2015"], r
            assert "CORRECTED" in r["notes"], r


def test_a_construct_can_cite_more_than_one_paper():
    """Two papers reporting the same construct is not an error of either: a
    column that holds one source forces a choice that deletes a fact.
    Petronikolou reported G25V and A144F, and Mancipe's plasmid table carries
    both WITHOUT crediting him. The column holds both and neither is
    chosen."""
    data = curated.load()
    muts = {r["mutation"]: r for r in data.mutations
            if r["enzyme_id"] == "ma1_maquaeolei"}
    for name in ("G25V", "A144F"):
        cited = curated.cited_sources(muts[name])
        assert set(cited) == {"petronikolou2018", "mancipe2022"}, (name, cited)

    # A144V is Petronikolou's alone and A144I is Mancipe's alone: both were
    # verified absent from the other paper, so neither row was ever wrong.
    assert curated.cited_sources(muts["A144V"]) == ["petronikolou2018"]
    assert curated.cited_sources(muts["A144I"]) == ["mancipe2022"]
    # A144I arrives with no magnitude, because none is reported for it.
    assert not muts["A144I"]["magnitude"], muts["A144I"]

    # And the validator reads every element of the list, not just the first.
    bad = dict(muts["G25V"], source_id="petronikolou2018;no_such_paper")
    problems = curated.validate(curated.CuratedData(
        sources=data.sources, enzymes=data.enzymes, activities=[],
        mutations=[bad], profiles=[], conservation=data.conservation))
    assert any("no_such_paper" in p for p in problems), problems
    empty = dict(muts["G25V"], source_id="")
    problems = curated.validate(curated.CuratedData(
        sources=data.sources, enzymes=data.enzymes, activities=[],
        mutations=[empty], profiles=[], conservation=data.conservation))
    assert any("no source_id" in p for p in problems), problems


def test_provenance_is_never_inferred_from_a_missing_marker():
    """"No suffix means it is Mancipe's" is false in both directions of that
    same plasmid table: it credits Barney in the alcohol pocket and does not
    credit Petronikolou for G25V or A144F. The document says so, and the
    arithmetic that does not close is reported rather than fixed."""
    doc = _reference_positions()
    assert "es FALSA" in doc
    assert "La cuenta no cierra en 27, cierra en 28" in doc
    # The eight constructs from previous references, and the twenty of
    # Mancipe's own, are 28 names and not 27. Counted here so that the
    # document and the test cannot drift apart.
    previous = "A360F A360I A360V L356A L356F L356V M405F M405W".split()
    mancipes = ("F11W L14V M21L G25V Q27F T132F A144F A144I A148I F292M "
                "A357V A359I L363F L364F V377L I403A I403F I403L L408F "
                "N411V").split()
    assert len(previous) == 8 and len(mancipes) == 20
    assert len(set(previous + mancipes)) == 28

    known = {r["mutation"] for r in curated.load().mutations
             if r["enzyme_id"] == "ma1_maquaeolei"}
    assert set(previous + mancipes) <= known,         set(previous + mancipes) - known


def test_m405a_is_recorded_as_a_discrepancy_and_not_as_a_mancipe_mutant():
    """The only mutants of 405 are M405F and M405W. M405A appears nowhere in
    Mancipe, yet the repository holds a row for it and a digitised profile
    citing that paper. It is reported and NOT deleted, so the test asserts
    the discrepancy is marked -- not that the row is gone."""
    assert "M405A" not in _reference_rows()["M405"]["mutants"]
    assert "M405A no existe en Mancipe" in _reference_positions()

    data = curated.load()
    row = next((r for r in data.mutations if r["mutation"] == "M405A"), None)
    assert row is not None, \
        "M405A was deleted; the instruction was to report it, not remove it"
    assert "DISCREPANC" in row["notes"].upper(), row["notes"]
    assert any(r["variant"] == "M405A" for r in data.profiles), \
        "the digitised profile that cites it is part of the discrepancy"


def test_a357_is_present_and_marked_as_absent_from_the_other_paper():
    """Mancipe mutated A357 (pWEMBa1-A357V, "this study") and groups it with
    A359 and L364. The sixteen-position alcohol list of the project owner's
    own paper does not include it. The difference is marked, and A357 is NOT
    removed from the table."""
    rows = _reference_rows()
    assert "A357" in rows
    assert rows["A357"]["mutants"] == "A357V"
    assert "SIN cambio significativo" in rows["A357"]["evidence"]
    doc = _reference_positions()
    assert "no** en el paper de Federico" in doc or \
           "no en el paper de Federico" in doc
    assert "las 22 de arriba menos A357" in doc

    # And it is still in the curated tables, with the measured negative that
    # is not the same thing as an unassayed position.
    row = next(r for r in curated.load().mutations
               if r["mutation"] == "A357V")
    assert row["effect_type"] == "specificity_unchanged_data_not_shown"


# ------------------------------------------- the deliverable: pocket-table

def _synthetic_alignment():
    """One alignment whose reference carries exactly what the table declares.

    Built from the verified positions themselves rather than from a pasted
    sequence, so the fixture cannot drift from the table it is testing.
    """
    from wsdgat import pocket
    defs = pocket.reference_positions()
    n = max(d["position"] for d in defs) + 5
    ref = ["G"] * n
    for d in defs:
        ref[d["position"] - 1] = d["one_letter"]
    ref = "".join(ref)
    # A second sequence, identical but with a gap where Ma1 has N411: the
    # alignment is silent there and the row must survive it.
    gapped = ref[:410] + "-" + ref[411:]
    return {"A1TX06": ref, "other": gapped}, defs


def _run_pocket_table(tmp, alignment, **kw):
    import argparse
    import csv
    from pathlib import Path
    from wsdgat import cli
    fasta = Path(tmp) / "aln.fasta"
    fasta.write_text("".join(f">{k}\n{v}\n" for k, v in alignment.items()))
    out = Path(tmp) / "pocket.tsv"
    args = argparse.Namespace(
        alignment=str(fasta), positions=None, reference="ma1_maquaeolei",
        crystal=None, by_sequence=str(Path(tmp) / "by_seq.txt"),
        data_dir=None, output=str(out))
    for k, v in kw.items():
        setattr(args, k, v)
    code = cli.cmd_pocket_table(args)
    with out.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return code, rows, Path(tmp) / "by_seq.txt"


def test_the_deliverable_is_one_row_per_sequence_and_position():
    """The whole grid, and a position in a gap keeps its row.

    A gap says only that no residue of that sequence is aligned colinearly to
    the column; it does not say the site is empty in the folded protein. So
    `es_gap = si` is a mark and never a reason to drop the row -- the same
    rule `sin_dato` follows everywhere else here."""
    import tempfile
    from wsdgat import pocket
    aln, defs = _synthetic_alignment()
    with tempfile.TemporaryDirectory() as tmp:
        code, rows, by_seq = _run_pocket_table(tmp, aln)
        assert code == 0
        assert len(rows) == len(aln) * len(defs) == 2 * 26, len(rows)
        seen = {(r["secuencia_id"], r["posicion_ma1"]) for r in rows}
        assert len(seen) == len(rows), "a (sequence, position) pair is repeated"

        # The reference maps onto itself: same residue, same number.
        for r in [r for r in rows if r["secuencia_id"] == "A1TX06"]:
            assert r["es_gap"] == "no", r
            assert r["numero_en_secuencia"] == r["posicion_ma1"], r
            assert r["residuo_secuencia"] == pocket.THREE_TO_ONE[
                r["residuo_ma1"]], r

        # The gapped sequence keeps all 26 rows, with one marked.
        other = [r for r in rows if r["secuencia_id"] == "other"]
        assert len(other) == 26
        gapped = [r for r in other if r["es_gap"] == "si"]
        assert [r["posicion_ma1"] for r in gapped] == ["411"], gapped
        assert gapped[0]["residuo_secuencia"] == "", gapped
        assert gapped[0]["numero_en_secuencia"] == "", gapped
        # And its own numbering is its own, not the alignment column: the
        # sequence has lost a residue, so everything after the gap shifts.
        after = next(r for r in other if r["posicion_ma1"] == "411")
        before = next(r for r in other if r["posicion_ma1"] == "408")
        assert before["numero_en_secuencia"] == "408", before
        assert after["numero_en_secuencia"] == "", after

        assert by_seq.exists() and "# A1TX06" in by_seq.read_text()


def test_the_deliverable_carries_no_score_and_no_threshold():
    """What the table does NOT hold, asserted rather than trusted: no score,
    no probability, no ranking, no activity prediction, no conservative /
    non-conservative call -- that needs a substitution matrix and a cut-off,
    and both are decisions -- and no confidence threshold that drops a
    position."""
    import inspect
    import tempfile
    from wsdgat import cli, curated
    aln, _ = _synthetic_alignment()
    with tempfile.TemporaryDirectory() as tmp:
        _, rows, _ = _run_pocket_table(tmp, aln)
    assert list(rows[0]) == [
        "secuencia_id", "posicion_ma1", "residuo_ma1", "residuo_secuencia",
        "numero_en_secuencia", "es_gap", "bolsillo", "evidencia", "fuentes",
        "ocupacion_columna"], list(rows[0])
    # The query's residue is NEXT TO Ma1's: that pair is what the table is
    # read for, and the three widest columns used to sit between them.
    cols = list(rows[0])
    assert cols.index("residuo_secuencia") == cols.index("residuo_ma1") + 1

    # The docstring NAMES what it refuses, so only the code is scanned.
    src = inspect.getsource(cli.cmd_pocket_table).split('"""')[2]
    for word in ("score", "probabil", "rank", "blosum", "pam",
                 "conservativ", "min-occupancy", "min_occupancy",
                 "threshold", "umbral", "plddt", "cavity", "depth"):
        assert word not in src.lower(), word
    names = {r["nombre"].lower() for r in curated.load_parameters()}
    assert not [n for n in names if "pocket_table" in n], \
        "the deliverable introduced a parameter; it has no numbers to justify"


def test_the_reference_positions_come_from_the_verified_table():
    """26 positions: the 22 of the pocket, with the papers' own four evidence
    categories, plus the four of the motif as a separate block. Since
    2026-12-10 the motif's four carry a category and a source too: all four
    have published evidence, and an empty cell there said implicitly that
    nobody ever measured the catalytic histidine."""
    import pathlib
    import re
    import tempfile
    from wsdgat import curated, pocket
    defs = pocket.reference_positions()
    assert len(defs) == 26, len(defs)
    pockets = [d for d in defs if d["role"] == "bolsillo"]
    motif = [d for d in defs if d["role"] == "motivo"]
    assert len(pockets) == 22 and len(motif) == 4
    assert [d["label"] for d in motif] == ["H135", "H136", "D140", "G141"]
    for d in motif:
        assert d["evidence"] in pocket.EVIDENCE_CATEGORIES, d
        assert d["sources"], d
    for d in pockets:
        assert d["evidence"] in pocket.EVIDENCE_CATEGORIES, d
        assert d["sources"], d
    # The sources are ids, as a list, and they all exist.
    known = {r["source_id"] for r in curated.load().sources}
    for d in pockets:
        assert set(d["sources"]) <= known, d
    assert next(d for d in pockets if d["label"] == "A360")["sources"] == \
        ["barney2013", "barney2015"]
    # A table that lost a row is refused rather than quietly delivered short.
    text = (pathlib.Path(__file__).resolve().parents[1] / "docs"
            / "reference_positions.md").read_text()
    short = re.sub(r"\n\| L10 \|[^\n]*", "", text, count=1)
    tmp = pathlib.Path(tempfile.mkdtemp()) / "short.md"
    tmp.write_text(short)
    try:
        pocket.reference_positions(tmp)
    except ValueError as exc:
        assert "22" in str(exc), exc
    else:
        raise AssertionError("a short table was accepted")


def test_the_reference_residue_is_checked_and_a_disagreement_is_reported():
    """Two free controls in the command: the alignment's reference residue and
    the crystal's residue must both be what the verified table declares. They
    are reported, never corrected, and they do not stop the table."""
    import tempfile
    aln, defs = _synthetic_alignment()
    ref = list(aln["A1TX06"])
    ref[359] = "W"            # Ma1 A360 is Ala, so this must be reported
    aln = dict(aln, A1TX06="".join(ref))
    with tempfile.TemporaryDirectory() as tmp:
        code, rows, _ = _run_pocket_table(tmp, aln)
    assert code == 0, "a disagreement is reported, not fatal"
    assert len(rows) == 2 * 26
    row = next(r for r in rows
               if r["secuencia_id"] == "A1TX06" and r["posicion_ma1"] == "360")
    # The table still says what Ma1's verified residue is, and the sequence
    # column still says what the alignment holds: neither is overwritten.
    assert row["residuo_ma1"] == "Ala" and row["residuo_secuencia"] == "W"


# ------------------------------- the motif's four rows, and whose enzyme they are

def test_no_motif_position_is_silent_about_its_evidence():
    """An empty evidence cell on the catalytic histidine said implicitly that
    nobody ever measured it, which is false: H136N retains 1.5 % of wild-type
    activity (petronikolou2018). All four motif positions carry a category
    and at least one source, and the parser refuses a table where one of them
    does not."""
    import pathlib
    import re
    import tempfile
    from wsdgat import curated, pocket
    motif = [d for d in pocket.reference_positions() if d["role"] == "motivo"]
    assert len(motif) == 4
    known = {r["source_id"] for r in curated.load().sources}
    by = {d["label"]: d for d in motif}
    for label, sources in (("H135", ["stoveken2009", "villa2014"]),
                           ("H136", ["petronikolou2018"]),
                           ("D140", ["petronikolou2018"]),
                           ("G141", ["stoveken2009"])):
        assert by[label]["sources"] == sources, by[label]
        assert set(sources) <= known, label
        assert by[label]["evidence"] in pocket.EVIDENCE_CATEGORIES, by[label]

    # Emptying one of them is refused, not delivered.
    text = (pathlib.Path(__file__).resolve().parents[1] / "docs"
            / "reference_positions.md").read_text()
    blanked = re.sub(r"\| H136 \| His \| motivo HHxxxDG \|[^\n]*",
                     "| H136 | His | motivo HHxxxDG | H136N |  |  |", text,
                     count=1)
    assert blanked != text
    tmp = pathlib.Path(tempfile.mkdtemp()) / "blank.md"
    tmp.write_text(blanked)
    try:
        pocket.reference_positions(tmp)
    except ValueError as exc:
        assert "H136" in str(exc), exc
    else:
        raise AssertionError("a motif row with no evidence was accepted")


def test_evidence_measured_in_another_enzyme_says_which_enzyme():
    """H135 and G141 have NO mutant in Ma1. Their evidence is Ma2's (villa2014,
    H140A, at least 10-fold down -- a lower bound and not a measurement) and
    AbWSD1's (stoveken2009). The deliverable has ten columns and none of them
    names an enzyme, so if the category does not say it, nothing does."""
    from wsdgat import curated, pocket
    by = {d["label"]: d for d in pocket.reference_positions()}
    for label, named in (("H135", ("Ma2", "AbWSD1")), ("G141", ("AbWSD1",))):
        ev = by[label]["evidence"]
        assert ev in pocket.MEASURED_IN_ANOTHER_ENZYME, ev
        for enzyme in named:
            assert enzyme in ev, (label, ev)
        assert "no en Ma1" in ev, (label, ev)
    # And the two measured in Ma1 do not claim another enzyme.
    for label in ("H136", "D140"):
        assert by[label]["evidence"] not in pocket.MEASURED_IN_ANOTHER_ENZYME
        assert "Ma1" in by[label]["evidence"]

    # The rows behind them, in the curated tables, with the enzyme they were
    # measured in: Ma2 for villa2014, AbWSD1 (atfa_abaylyi) for stoveken2009.
    muts = curated.load().mutations
    ma2 = next(r for r in muts if r["mutation"] == "H140A")
    assert ma2["enzyme_id"] == "ma2_maquaeolei"
    assert "villa2014" in curated.cited_sources(ma2)
    assert "lower bound" in ma2["unit"], ma2
    g138 = next(r for r in muts if r["mutation"] == "G138A")
    assert g138["enzyme_id"] == "atfa_abaylyi"
    assert "stoveken2009" in curated.cited_sources(g138)
    assert not g138["magnitude"], "no significant change is not a number"


def test_the_motif_equivalences_are_verified_against_the_sequences():
    """Ma1's motif starts at 135, Ma2's at 140 and AbWSD1's at 132, and the
    register is fixed by AbWSD1's catalytic histidine being H133 (vollheyde2022),
    which is offset 1. So H135 <-> Ma2 H140 <-> AbWSD1 H132 (offset 0) and
    G141 <-> AbWSD1 G138 (offset 6). Every row that carries evidence from
    another enzyme states the offset it was checked at."""
    from wsdgat import curated
    muts = {r["mutation"]: r for r in curated.load().mutations}
    for mutation, start, offset in (("H136N", 135, 1), ("D140A", 135, 5),
                                    ("H140A", 140, 0), ("G138A", 132, 6)):
        r = muts[mutation]
        assert f"starts at {start}" in r["notes"], r
        assert f"ffset {offset}" in r["notes"], r
        assert int(r["position"]) == start + offset, r


# ------------------------------------- aligning against a profile HMM instead

def test_a_match_state_is_read_by_case_and_the_numbering_is_the_protein_s():
    """A2M says the state by case: upper case is a match column of the model,
    lower case an insertion it has no coordinate for. The number reported is
    the protein's own -- what a paper would cite -- and never a column index."""
    from wsdgat import hmm
    # M A T c h . . G  ->  residues 1-3 match, 4 insert, 5 match; the '-' is a
    # deletion in a match column and the '.' is another sequence's insertion.
    states = hmm.residue_states("MAT-c..G")
    assert states == {1: hmm.MATCH, 2: hmm.MATCH, 3: hmm.MATCH,
                      4: hmm.INSERT, 5: hmm.MATCH}, states
    assert hmm.coverage("MAT-c..G", [1, 4, 5, 9]) == [
        (1, hmm.MATCH), (4, hmm.INSERT), (5, hmm.MATCH),
        (9, "fuera_de_la_secuencia")]


def test_a_position_in_an_insert_state_is_not_covered_and_decides_the_model():
    """Which HMM the step uses is decided by coverage and by nothing else: a
    position in an insert state has no coordinate in that model, so the model
    cannot read it. The run of 2026-12-10 is why the step does not use Pfam:
    PF03007 covers 13 of the 26 positions, PF06974 12, and F292 falls in an
    insert state of BOTH, so the two together give 25 of 26."""
    import csv
    import pathlib
    path = (pathlib.Path(__file__).resolve().parents[1] / "data" / "derived"
            / "hmm_coverage.tsv")
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    models = {r["modelo"] for r in rows}
    assert models == {"PF03007", "PF06974", "propio"}, models
    covered = {m: {r["posicion_label"] for r in rows
                   if r["modelo"] == m and r["cubierta"] == "si"}
               for m in models}
    assert len(covered["PF03007"]) == 13, covered["PF03007"]
    assert len(covered["PF06974"]) == 12, covered["PF06974"]
    assert len(covered["propio"]) == 26, covered["propio"]
    pfam = covered["PF03007"] | covered["PF06974"]
    assert len(pfam) == 25 and "F292" not in pfam, sorted(pfam)
    # Every position of the verified table has a row for every model: a model
    # that could not read a position must say so, not omit it.
    from wsdgat import pocket
    labels = {d["label"] for d in pocket.reference_positions()}
    for m in models:
        assert {r["posicion_label"] for r in rows if r["modelo"] == m} == labels


def test_hmm_coverage_refuses_a_union_of_models_it_was_not_given():
    """Two Pfam domains of one family can be used together, and whether they
    cover everything between them is the question that decides the step. It
    has to be asked for by name: silently unioning every model asked about
    would include the model built to cover everything, which answers a
    different question."""
    import argparse
    import tempfile
    from pathlib import Path
    from wsdgat import cli, pocket
    defs = pocket.reference_positions()
    n = max(d["position"] for d in defs)
    row = "".join("G" for _ in range(n))
    with tempfile.TemporaryDirectory() as tmp:
        a2m = Path(tmp) / "ref.a2m"
        a2m.write_text(f">A1TX06\n{row}\n")
        args = argparse.Namespace(
            model=[f"one={a2m}"], union=["both=one+two"], positions=None,
            output=str(Path(tmp) / "cov.tsv"))
        assert cli.cmd_hmm_coverage(args) == 1
        args.union = ["just one=one"]
        assert cli.cmd_hmm_coverage(args) == 0


def test_the_characterized_enzymes_are_matched_through_every_accession():
    """The same protein is Q8GGG1 in UniProt, WP_004922247.1 in RefSeq and
    AAO17391 in GenBank. The profile is built from the characterized enzymes,
    so the step that pulls them out of a FASTA matches all of their names;
    keying on one column means it silently matches nothing."""
    import argparse
    import tempfile
    from pathlib import Path
    from wsdgat import cli, curated
    data = curated.load()
    with tempfile.TemporaryDirectory() as tmp:
        fasta = Path(tmp) / "in.fasta"
        # AtfA under its GenBank name and Ma1 under its UniProt one.
        fasta.write_text(">AAO17391\nMKAL\n>A1TX06\nMMTE\n>stranger\nMM\n")
        out = Path(tmp) / "out.fasta"
        args = argparse.Namespace(fasta=str(fasta), data_dir=None,
                                  output=str(out))
        assert cli.cmd_characterized_fasta(args) == 0
        written = out.read_text()
    assert ">AAO17391" in written and ">A1TX06" in written
    assert "stranger" not in written
    assert len(data.accessions("atfa_abaylyi")) > 1
