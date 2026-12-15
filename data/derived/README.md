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
tag) is **not** committed, because it is 12,827 rows of sequence-level data.

**What "never commit sequence data" prohibits, and what it does not.** It
prohibits the full tables — the download, the alignments, the 55 MB residue
table, the 12,883 × 26 pocket table — whose versioned record is their sha256 in
`hmm_manifest.tsv` and `models_manifest.tsv`, and any other bulk of mined
sequences. It does **not** prohibit a documented, small, regenerable sample
such as `pocket_sample.txt`, which carries each sequence's accession and is
rebuilt by a committed script. The reason, so that the exception is not read as
a loophole: **the point of the rule is volume and not duplicating primary data,
not confidentiality.** Twenty-six residues of a sequence, beside the accession
they came from, are recoverable from UniProt by anybody; a copy of the whole
download is a second copy of somebody else's database that drifts out of date
inside this repository. A sample qualifies only while it names every accession
and a committed script regenerates it — otherwise it is a fragment nobody can
check, which is worse than no sample.

Run of 2026-12-08: 12,883 representatives, 24 literature positions.

| `column_variability_literature.tsv` | The 21 alignment columns the 24 literature positions sit in — 21 and not 24 because Ma1 A360 and AtfA G355 fall in the same column of the alignment, as do the motif pairs. **Sharing a column is not being the same position**: those two sites were measured 7.57 Å apart by superposing 7NXG on 6CHJ (see rule 3 of [`docs/method_rules.md`](../../docs/method_rules.md)), so this is a count of columns and nothing in it says the positions are structurally equivalent. Each column carries how much it varies in the family, counted two ways — crude over the 12,883, and over the 268 disjoint clades, so that related sequences do not count as independent observations. Sorted by crude entropy. | `wsdgat column-variability results/06_aln.fasta --partition results/12_extrapolation.tsv --residues results/09_key_residues.tsv -o results/17_column_variability.tsv` and keep the rows with a `literature_position` |

The full 15,769-row table stays in `results/` as working material. There is no
entropy threshold and no occupancy threshold anywhere in the code: the 50 % and
90 % figures quoted in `docs/roadmap.md` are strata for reading a distribution,
not filters, which is why neither has a row in `data/parameters.csv`.

| `alignment_residues_barney2012.tsv` | What residue the sequence alignment assigns to Ma2, AtfA and Ps1 at each of the 20 Ma1 literature positions, in three alignments: `--auto` over 12,883, and `--auto` and L-INS-i over the same 483 diversity-covering sequences. All 60 assignments agree in all three and none falls in a gap, so the correspondence is stable to the algorithm — which is not the same as being spatially right, and `scripts/control_6chj/superpose.py --other` is what checks that. | `mafft --maxiterate 1000 --localpair` on the 483-sequence subset, then read the Ma1 columns in each alignment |

| `cavities_pykvfinder.tsv` | Every cavity pyKVFinder found in each of the three objects — 6CHJ chain A, 6CHJ chain B, 7NXG chain A — with its volume, its area and its **complete** interface residue list, not only the positions that carry published evidence. The complete list is the point: a cavity-lining residue nobody has mutated is where a new position would come from, so trimming it to the known ones would close that door before it is opened. 61 cavities over the three. | `conda run -n kvfinder python -I scripts/cavities/run_pykvfinder.py --out results/cavities results/structures/*.pdb` then `scripts/cavities/control_published_cavities.py` |
| `cavity_control.tsv` | The gate: for every position with published biochemical evidence, every cavity of every object that lines it, with volumes. 61 rows, 21 positions over three objects. Carries the residue read **from the structure** and not from the cavity lists, so that a position lining no cavity reads as a measurement and not as missing data. It does **not** say which detected cavity is C2 or C4 — detected ids (KAA, KAB, …) and published ids (C4) live in two columns and no row merges them, because that equivalence has not been measured. | `scripts/cavities/control_published_cavities.py` |

Run of 2026-12-09: pyKVFinder 0.9.7, every parameter at the tool's default,
hydrogens removed from all three objects first. Neither file is pooled across
objects or conformational states, and a test enforces that every row names
both.

Run of 2026-12-09, second pass: `key_positions.tsv` went from 24 to **27**
positions. A357 and A359 of Ma1 arrived with mancipe2022's measured
negatives, and **V139 of AtfA had been in `mutations.csv` since vollheyde2022
was loaded without ever reaching this table** — the derived file was one
position stale and nothing said so. `control_published_cavities.py` now
cross-checks itself against this file and refuses to run when the two
disagree on a position's `governs` or `effect`, which is the check that would
have caught it.

| `models_manifest.tsv` | sha256, size and role of every file of the two ColabFold runs that the pipeline reads: the ten unrelaxed models, the two relaxed ones, the ten score JSONs, both `config.json`, both logs and both query CSVs. The models themselves are 66 MB under `results/` and `.gitignore` excludes them, because a PDB carries the sequence — so this is the only versioned record that the file on disk is the file the numbers came from. A hash is not sequence data. | `scripts/models/manifest.py` |
| `models_config.json` | Both ColabFold `config.json` verbatim, plus `identical_across_proteins`, which asserts in the file itself what the instruction required: every sequence predicted with the same settings. | `scripts/models/manifest.py` |
| `model_cavity_noise.tsv` | The noise floor. One row per literature position per protein (24, not 27: Ma2 was not predicted), saying in how many of the five models it lines a cavity, the volume of the largest cavity it lines in each, and its per-residue pLDDT as min / max / mean over the five. **There is no pLDDT threshold**: the number is reported and nothing is dropped by it. | `scripts/models/noise_floor.py` |

| `pocket_depth.tsv` | Depth, hydropathy and cavity volume for every literature position in every object where it lines a cavity: 3 crystals, 10 predicted models and 15 models truncated to a crystal's resolved residues. Each row also carries the BACKGROUND of its own cavity — how many interface residues it has, their median and maximum depth, and this position's percentile among them — because the comparison that matters is one position against the rest of the same pocket, and because without the distribution in the table a reader would need a threshold to read it. There is no depth threshold anywhere. | `scripts/cavities/depth_profile.py` |
| `pocket_depth_summary.tsv` | One row per object: the largest cavity's volume, the depth distribution of all its interface residues, and that of the literature positions inside it. This is where the answer to "are the positions with published evidence deeper than the rest of the pocket" is read, and the answer is no. | `scripts/cavities/depth_profile.py` |

| `plddt_vs_crystal.tsv` | The test of whether pLDDT is a proxy for "the crystal would not resolve this residue", which is what decides whether the model trim needs a crystal at all. One row per protein per crystal per model (15): the pLDDT distribution of the residues the crystal fails to resolve against that of the ones it resolves, the overlap stated from both sides, a rank statistic that needs no threshold (AUC), and where an error-minimising cut WOULD fall with the residues it misplaces in each direction. **No cut is adopted**, here or in `parameters.csv`. | `scripts/models/plddt_vs_crystal.py` |

| `plddt_sweep.tsv` | The pLDDT trim swept from 40 to 90 in steps of 5 over all ten models (110 pyKVFinder runs), with the fifteen crystal-trimmed objects in the same table as the reference. Per object: residues kept, cavity count, largest cavity volume, interface size, how many positions with published evidence line that cavity, and the alcohol/acyl-CoA depth percentiles with whether the crystal's ordering holds. **Sweeping is not choosing**: no cut is adopted here or in `parameters.csv`. | `scripts/models/plddt_sweep.py` |

| `conservation_depth.tsv` | The six AbWSD1 rvET positions of `conservation_positions.csv` measured in eleven objects — 7NXG, the five AtfA models and the five truncated ones — for which cavity they line, its volume, their depth and their percentile inside it. Their residue identity was verified against 7NXG first, because AbWSD1 is WP_004922247 is Q8GGG1 is 7NXG. The paper asserts conservation, not cavity membership: whether they line a cavity is this project's measurement, which is why it lives in `derived/` and not in the curated table. | `scripts/cavities/depth_profile.py --conservation` |
| `model_conformation.tsv` | Per-residue CA deviation of each model against the crystal OF ITS OWN PROTEIN, by residue number, after Kabsch superposition on the residues both resolve — plus the global RMSD, which is reported and is not the answer. Every row carries the crystal's conformational state, because that is the point: both proteins' models put the mobile helix where the OPEN crystal has it, which is agreement for Ma1 and a 6-11 Å disagreement for AtfA. | `scripts/models/conformation.py` |

| `positive_control_depth.tsv` | The positive control: the **relaxed** rank_001 model of each protein, hydrogens stripped AFTER relaxing, measured untrimmed and trimmed at all three cuts of the basin (65, 70, 75), with depth, hydropathy, cavity volume and the in-cavity percentile for every literature position. Read against the crystal rows of `pocket_depth.tsv`. For AtfA it is read apart: that model is the open conformation and 7NXG is the closed one, so its control measures the difference between two states and not whether the model reproduces the crystal. | `scripts/cavities/depth_profile.py` |

| `hmm_coverage.tsv` | Which of the 26 reference positions each candidate profile HMM has a **match state** for, read on Ma1 (A1TX06) aligned to each model on its own: 78 rows = 3 models × 26 positions, with the state (`match` / `insert`) per position. This is what decides which model the deliverable is built on, and it is not a choice of criterion — a position in an insert state has no coordinate in that model, so the model cannot read it. PF03007 covers 13, PF06974 12, the two together 25 (**F292 falls in an insert state of both**), and a profile built from the 22 characterized enzymes in the UniProt dump covers 26. | `scripts/hmm_alignment/run.sh` → `wsdgat hmm-coverage` |
| `hmm_manifest.tsv` | sha256 and size of the three candidate models, of the alignment of the characterized enzymes the own profile was built from, of the 12,883-sequence HMM alignment and of the deliverable built on it. The alignment and the table are under `results/` and `.gitignore` excludes them, because committing 12,883 aligned sequences would be a second, drifting copy of somebody else's database — so this is the only versioned record that the file on disk is the file the numbers came from. | `scripts/hmm_alignment/run.sh` |
| `pocket_sample.txt` | A **sample** of that deliverable, one readable block per sequence: at each of the 26 Ma1 positions with published biochemical evidence, the Ma1 residue, the pocket it lines, and the residue and residue number the query carries. 42 sequences — the 22 characterized enzymes that are in the alignment, which are the control (for Ma1 itself the query residue must be the reference residue in all 26), plus 20 mined, one per taxonomic group of the provenance table and then alternating between sequences with all 26 read and sequences with a gap. `genome_type` and `biome` could not be covered: UniProt publishes neither per entry, so all 14,930 entries read `unknown` and empty. | `scripts/hmm_alignment/sample.py --mined 20 -o data/derived/pocket_sample.txt` |
