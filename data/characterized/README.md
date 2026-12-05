# Characterized WS/DGAT enzymes

A hand-curated table of WS/DGAT (PF03007) acyltransferases for which enzymatic activity has been measured and reported. Every row cites the paper it came from (`source_id` → `sources.csv`). Nothing here is inferred or predicted.

This is the reference set the rest of the project is anchored to. Its size is the main limit on what can be learned: **this release holds 21 proteins across 11 papers**, and most of them were assayed in different labs with different substrates and different expression systems.

## Files

| File | Content |
|---|---|
| `sources.csv` | One row per publication, with DOI |
| `enzymes.csv` | One row per protein × accession × source. A protein assayed in two papers, or deposited under two accessions, appears more than once under the same `enzyme_id` |
| `activities.csv` | Quantitative measurements: enzyme, acyl donor, acyl acceptor, value, unit |
| `mutations.csv` | Point mutants and their reported effect |

## Activity vocabulary

`ws_activity` and `dgat_activity` use a controlled vocabulary. The distinctions matter and are not interchangeable:

| Value | Meaning in the source |
|---|---|
| `yes` | Activity detected and reported |
| `weak` | Detected only under restrictive conditions, or reported in parentheses by the source |
| `uncertain` | The source itself flags the assignment with a question mark |
| `unknown` | Not assayed |
| `nd` | Blank in the source table. **Ambiguous**: it may mean assayed and not detected, or simply not reported |

The `nd` ambiguity is not sloppiness in the curation; it is in the primary literature. Any analysis that treats `nd` as a measured zero is making an assumption that the data does not support.

## Known limitations of this dataset

These constrain what can be concluded downstream, and should be read before using the table for anything quantitative.

1. **It is small.** Twenty proteins is not a training set. Any supervised model built on it will be fitting noise unless validated by leaving whole clades out.
2. **The labels are not comparable across papers.** `rottig2013` reports heterologous activity in *E. coli*; `barney2012` reports specific activities of purified protein. A `yes` in one row and a `yes` in another were not earned the same way. The `assay_system` column records which.
3. **The categories may not be real.** Most characterized members show both activities to some degree. "WS", "DGAT" and "bifunctional" are a convenient vocabulary, not an established partition of the family.
4. **The specific activities in `activities.csv` are per mg of fusion protein**, and the source notes that over half of that mass is the purification tag. Comparisons between enzymes within that one paper are valid; absolute values are not comparable to other papers.
5. **The sampling is biased.** Proteobacteria and actinobacteria dominate because those are the organisms people study. The family as it exists in nature is not sampled this way.

## What is still missing

- Full substrate profiles across alcohol and acyl-CoA chain lengths, which exist as figures in `barney2012`, `roettig2016` and `mancipe2022` but have not been digitised here.
- Kinetic constants (Km, kcat) where reported.
- The quantitative effect of each mutation in `mutations.csv`; several rows record only that the position was mutated, under `effect_type = unspecified`.
- Protein lengths for the four enzymes taken from `barney2012`.

## Adding a row

Run `wsdgat validate-data` after editing. It checks that every `source_id` exists, that the activity vocabulary is respected, that accessions are well formed, and that every `enzyme_id` in `activities.csv` and `mutations.csv` is present in `enzymes.csv`.
