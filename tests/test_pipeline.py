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


def test_relaxed_pattern_catches_variants_the_canonical_one_misses():
    seq = "M" * 100 + "HNIFADA" + "A" * 100
    assert find_motif(seq, relaxed=False) == []
    hit, = find_motif(seq, relaxed=True)
    assert hit.pattern == "relaxed"


def test_canonical_hits_are_reported_before_relaxed_ones():
    seq = "HNIFADA" + "M" * 50 + "HHIFADG"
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
    (random_seq(450), "no HHxxxDG motif"),
    ("X" * 50 + random_seq(300) + "HHIFADG", "ambiguous residues"),
])
def test_screen_reports_why_it_dropped_a_sequence(seq, expected):
    r = screen("TEST", seq)
    assert not r.passed and expected in r.reason


def test_motifless_sequences_can_be_kept_deliberately():
    assert screen("T", random_seq(450), require_motif=False).passed


@pytest.mark.parametrize("seq,failed", [
    (random_seq(450), "no HHxxxDG motif"),           # Tgs3 and Sco1280 lack it
    (random_seq(100) + "HHIFADG", "shorter than"),
    (random_seq(800) + "HHIFADG", "longer than"),
    ("X" * 50 + random_seq(300) + "HHIFADG", "ambiguous residues"),
])
def test_a_characterized_enzyme_is_never_screened_out(seq, failed):
    """A criterion that rejects an enzyme with measured activity is wrong for
    that enzyme; the enzyme stays, and the report says what it failed."""
    r = screen("P9WKC5", seq, characterized=True)
    assert r.passed and r.reason.startswith("characterized") and failed in r.reason
    assert not screen("P9WKC5", seq).passed     # the flag is what keeps it


def test_screen_command_keeps_curated_sequences_by_any_accession(tmp_path):
    """End to end: Tgs3 under its UniProt name has no HHxxxDG; the command
    must recognise it from the curated table and keep it, and still drop an
    unknown sequence that fails the same way."""
    from wsdgat.cli import main
    tgs3 = "MSRPLLE" + "A" * 120 + "HQALINGVTAL" + random_seq(133)   # 271 aa, D->N
    fa = tmp_path / "in.fasta"
    fa.write_text(f">P9WKC5\n{tgs3}\n>UNKNOWN1\n{tgs3}\n")
    out = tmp_path / "out.fasta"
    assert main(["screen", str(fa), "-o", str(out)]) == 0
    kept = [l[1:].strip() for l in out.read_text().splitlines() if l.startswith(">")]
    assert kept == ["P9WKC5"]
    report = out.with_suffix(".screen.tsv").read_text()
    assert "characterized enzyme, kept despite: no HHxxxDG motif" in report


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


def test_a_gap_is_reported_as_a_gap_not_guessed():
    from wsdgat.mapping import map_position
    m = map_position({"ref": "MKAHH", "other": "MK--H"}, "ref", 4)
    assert m.residues["other"] == (0, "-")
    assert m.gap_fraction == 0.5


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
