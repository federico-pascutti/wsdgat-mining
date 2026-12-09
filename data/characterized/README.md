# Characterized WS/DGAT enzymes

A hand-curated table of WS/DGAT (PF03007) acyltransferases whose activity has been measured and reported. Every row cites the papers it came from (`source_ids` → `sources.csv`). Nothing here is inferred or predicted.

This is the reference set the rest of the project is anchored to, and its size is the main limit on what can be learned from it: **24 proteins across 21 publications**, assayed in different labs, with different substrates, in different expression systems.

## Files

| File | Content |
|---|---|
| `sources.csv` | One row per publication, with DOI |
| `enzymes.csv` | One row per protein, with every accession it is known by |
| `activities.csv` | Quantitative measurements: enzyme, acyl donor, acyl acceptor, value, unit |
| `mutations.csv` | Point mutants and their reported effect |

## Accessions

Each protein carries up to three kinds of accession, because the databases do not agree:

| Column | Example (AtfA) |
|---|---|
| `uniprot` | `Q8GGG1` |
| `ncbi_accession` | `WP_004922247.1`, the current RefSeq entry |
| `other_accessions` | `AAO17391;YP_045555` — GenBank, and the retired RefSeq accession papers still cite |

Anything that has to recognise a characterized enzyme inside a FASTA file must match **all** of them: a UniProt download names the sequence one way and an NCBI download another. `curated.accessions()` returns the full set; use it instead of reading one column.

Thirteen of the 24 have a UniProt accession. The other eleven are a lookup away and worth resolving, since the pipeline's main download comes from UniProt.

## Activity vocabulary

`ws_activity` and `dgat_activity` use a controlled vocabulary. The distinctions matter and are not interchangeable:

| Value | Meaning |
|---|---|
| `yes` | Activity detected and reported |
| `weak` | Detected only under restrictive conditions, or reported in parentheses by the source |
| `no` | **Measured negative**: assayed and not detected, stated as such. Sco0958 is the clear case — the purified enzyme esterified no 1-hexadecanol under any condition tested |
| `uncertain` | The source itself flags the assignment with a question mark |
| `unknown` | Not assayed |
| `nd` | Blank in the source. **Ambiguous** between "assayed, not detected" and "not reported" |

The difference between `no` and `nd` is the difference between evidence of absence and absence of evidence. Treating `nd` as a measured zero is the mistake this vocabulary exists to prevent.

`mhws2_mhydro` shows why one label per enzyme is not enough: no DGAT activity in vitro, but trace TAG when expressed in *E. coli*. It is recorded as `weak`, with the detail in `notes`.

## Domain architecture

`pfam_domains` records the architecture. Most members carry both the N-terminal catalytic domain **PF03007** (WES_acyltransf) and the C-terminal **PF06974** (DUF1298).

Two do not: **Sco1280** (413 aa) and **TGS3** (271 aa) carry PF03007 alone. They are also the two shortest members and among the weakest — Sco1280 is active only when overexpressed. Whether the missing C-terminal domain explains that is an open question, not a settled one. The length filter in the pipeline is deliberately wide enough to keep members like them.

## Known limitations

These constrain what can be concluded downstream.

1. **It is small.** Twenty-four proteins is not a training set. A supervised model built on it will fit noise unless validated by leaving whole clades out.
2. **The labels are not comparable across papers.** A `yes` earned by heterologous expression in *E. coli* and one earned with purified protein are different claims. `assay_systems` records which.
3. **The categories may not be real.** Most characterized members show both activities to some degree. "WS", "DGAT" and "bifunctional" are a convenient vocabulary, not an established partition of the family.
4. **Units are not comparable between papers.** Values run from pmol/min/mg to mmol/min/mg; some are per mg of purified fusion protein, where over half the mass is the tag (`barney2012`), and one is a cell lysate (`atf8_rjostii`). Compare within a paper, not across.
5. **The sampling is biased.** Proteobacteria and actinobacteria dominate, because those are the organisms people study.

## What is still missing

- UniProt accessions for eleven enzymes.
- Full substrate profiles across alcohol and acyl-CoA chain lengths, which exist as figures in `barney2012`, `roettig2016` and `mancipe2022` but have not been digitised.
- Author lists for `srep24985` and `wenning2021`.
- Whether `rh1_rjostii` and `atf8_rjostii`, both from *R. jostii* RHA1, are the same protein. RHA1 carries several *atf* genes, so they may not be.
- The quantitative effect of most mutations in `mutations.csv`; several rows record only that the position was mutated.

## Adding a row

Run `wsdgat validate-data` after editing. It checks accession formats, the activity vocabulary, Pfam ids, that every row carries PF03007, that no accession is claimed by two enzymes, and that every `source_id` and `enzyme_id` referenced elsewhere exists.

## `conservation_positions.csv`

The ten positions Galván *et al.* singled out with a real-value Evolutionary
Trace analysis over structural alignments, six more conserved in bifunctional
enzymes and four more conserved in WS enzymes. **Nobody mutated or assayed any
of them**, so they carry `conservacion_publicada_nunca_medida` and
`effect = ninguno`, and like a published cavity they must cite a `source_id`:
the analysis is somebody else's, not this pipeline's.

They are **not** in `cavities.csv` on purpose. That table records cavity
membership and these rows claim none — the four in enzyme 144528's numbering
have no solved structure at all, and whether the six AbWSD1 ones line a cavity
is something this project measured afterwards, into
`data/derived/conservation_depth.tsv`.

`reference_numbering` is required, because whose numbering the number is in is
part of the datum: the same position is Arg234 in AbWSD1 and Arg252 in enzyme
150478. `predictor_dependence` carries the paper's own caveat that Glu15 falls
below its 2.5-fold cutoff when the analysis is run on ESMFold2 models.
