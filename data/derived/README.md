# Derived tables

Small results, committed because they are the finding. Each one is produced by
a `wsdgat` command from `results/`, which is never committed: the working
material behind these is 55 MB of one row per sequence per position, and it is
regenerable from the pipeline.

| File | What it is | How to regenerate |
|---|---|---|
| `key_positions.tsv` | One row per literature position (24 today): what it is, who measured it, how much of the family the alignment answers for there, the residues seen, and whether the position survives the trimming conditions. | `wsdgat key-positions results/09_key_residues.tsv --stability results/13_position_stability.tsv -o results/14_key_positions.tsv` |
| `motif_census.tsv` | Every distinct HHxxxDG-position heptapeptide in the family, with how many sequences carry it and whether a characterized enzyme is known to have that pattern. | `wsdgat motif-census results/06_aln.fasta --provenance results/02_provenance.tsv -o results/15_motif_census.tsv` |

Both are aggregates: counts and fractions, no sequences and no accessions.
The per-sequence companion of the census (`results/16_motif_variants.tsv`,
one row per sequence that is not canonical, with its organism and provenance
tag) is **not** committed, because it is sequence-level data.

Run of 2026-12-08: 12,883 representatives, 24 literature positions.
