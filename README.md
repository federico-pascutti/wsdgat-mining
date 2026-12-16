# wsdgat: mining bacterial WS/DGAT acyltransferases

Wax ester synthase / acyl-CoA:diacylglycerol acyltransferases (WS/DGAT, Pfam **PF03007**) are the terminal enzymes of bacterial neutral-lipid biosynthesis. They make wax esters and triacylglycerols from an acyl-CoA and an alcohol, and because most of them accept a broad range of substrates they are of interest for biodiesel, lubricants and oleochemicals.

This repository does two things:

1. **Curates what is actually known.** A hand-built table of every WS/DGAT whose activity has been measured and published, with the substrates, the assay system and the DOI behind each row. See [`data/characterized/`](data/characterized/).
2. **Finds the rest.** A pipeline that collects PF03007 sequences across public databases, filters them on the catalytic motif, collapses redundancy, and keeps a record of where every sequence came from — including whether it was assembled from an environmental sample, and from which biome.

The second part is only as useful as the first. There are 24 characterized enzymes in the entire literature, which is the binding constraint on anything predictive built downstream. That limit is documented rather than worked around; see [`docs/roadmap.md`](docs/roadmap.md).

## Why provenance is a first-class object here

Public sequence databases are dominated by repeatedly sequenced organisms, so a domain search returns the same protein thousands of times. The usual fix is to cluster at high identity and keep one sequence per group.

Done naively, that throws away the thing the search was for. If one cluster holds a soil isolate and three metagenome-assembled genomes from a hypersaline lake, permafrost and a hydrothermal vent, keeping only the representative erases the fact that this enzyme is found across four environments.

So every sequence carries a provenance record, and a cluster representative inherits the **union** of its members' origins:

```
representative  size  n_environmental  genome_types      biomes
copy0           6     4                MAG;SAG;isolate   deep sea;hydrothermal vent;hypersaline lake;...
```

## Install and run

```bash
git clone https://github.com/federico-pascutti/wsdgat-mining.git
cd wsdgat-mining
conda env create -f environment.yml && conda activate wsdgat
pip install -e ".[dev]"
./pipeline.sh results/
```

`pipeline.sh` is the whole of stage A: download, screen, cluster, align, trim three ways, tree, the residue table, its stability test, then informative sub-clades around each characterized enzyme. Standard tools do the sequence work — curl, mmseqs2, mafft, trimal, FastTree — and Python only does the parts no tool does. Each step reports what it dropped and why:

```
3/11 screening on length, ambiguity and the catalytic motif
    16 of 18 kept -> 03_screened.fasta
           1  ambiguous residues 12.2% above 2.0%
           1  shorter than 250 aa
    motif in the 16 kept:
          13  HH
           1  HQ
           2  none
    3 characterized enzymes present, all kept
              their motif: 2 HH, 1 none
4/11 clustering at 0.99 identity
    16 sequences -> 8 clusters
    largest cluster: 9 members (YP_957462)
    1 representatives swapped to keep a characterized enzyme
```

Thresholds are environment variables: `IDENTITY`, `COVERAGE`, `MIN_LEN`, `GAP_THRESHOLD`, `THREADS`, `TRIMAL_TIMEOUT` and `SKIP_AUTOMATED1`. No occupancy cut is among them, because none exists: see below. The length ceiling is deliberately not one of them: it lives only in `motif.MAX_LENGTH`, so there is no second copy to drift from it. Every one of them has a row in [`data/parameters.csv`](data/parameters.csv) saying where the number came from.

### The Python commands

```bash
wsdgat validate-data                 # check the curated tables
wsdgat provenance-from-uniprot ...   # split a UniProt dump into FASTA + provenance
wsdgat screen ...                    # length and ambiguity, with the motif reported
wsdgat join-clusters ...             # carry provenance through mmseqs2 clustering
wsdgat map-residues ...              # the residue table: what every sequence has at the key positions
wsdgat position-stability ...        # does a key position move when the trimming changes?
wsdgat key-positions ...             # one row per position: the summary, and a completeness check
wsdgat motif-census ...              # what the whole family has where the catalytic motif sits
wsdgat clades ...                    # informative sub-clades, figures, extrapolation mark
wsdgat clade-support ...             # branch support, for a single clade that gets published
```

### The screening step

A PF03007 hit is kept when it is between 263 and 700 aa. The floor is derived: 263 is the length of the PF03007 HMM (Pfam model WS_DGAT_cat), so a shorter protein cannot carry a complete catalytic domain, and the shortest characterized enzyme (Tgs3, 271 aa) is above it. The ceiling has no derivation and is recorded as unjustified in `data/parameters.csv`; it is defined in exactly one place, `motif.MAX_LENGTH`, which is the default of `wsdgat screen --max-length`. Ambiguous residues are screened where they are read — an X inside the motif fails — rather than as a global fraction, which was removing 4 sequences out of 14,930 and so doing no work. **The catalytic motif is not a criterion**: PF03007 decides membership and the download is already filtered on it. Röttig & Steinbüchel 2013 (Table 1) report the motif modified in 3 of 15 characterized homologues, Tgs3 among them — second histidine replaced by glutamine, and significant DGAT *and* WS activity. Filtering on it would throw away one in five enzymes with measured activity.

Instead the seven observed positions travel as the `motif` column of the provenance table, empty when neither pattern matches, so a later analysis can group on the residues rather than on a pattern written before the family was understood. The canonical pattern is `HH[A-Z]{3}DG`; the relaxed one allows only the glutamine that Tgs3 actually has.

A characterized enzyme is never dropped, whatever criterion it fails; it is kept and the report records what it failed. Nothing is dropped silently.

The length window spans the characterized family (Tgs3 at 271 aa to PhWS1 at 521 aa). Widen it when hunting for divergent members.

### The residue table, which is the deliverable

What a candidate *is* comes from the alignment, not from the phylogeny. Petronikolou 2018 is the reason: A144F alone shifts the product profile 6.5-fold, so a phylogenetic distance averages over 450 positions a signal that lives in a handful of them.

`wsdgat map-residues` writes one row per sequence per literature position — G25 and A144 of Petronikolou 2018, the eighteen positions Mancipe 2022 mutated (21 rows of `mutations.csv` cite it), A360 of Barney 2013, the motif positions — with the residue observed and, beside it, what the column it was read from looks like: how many sequences the alignment gives a residue for, how many it is silent about, the majority residue among those read and its share, and the whole composition. Each row also carries the sequence's provenance tag.

**A gap is not an absence.** Every row has a `scope`: `leida` where the alignment has a residue for that sequence, `sin_dato` where it has a gap. A gap says only that no residue of that sequence is aligned colinearly to that column — not that the site is empty in the folded protein, since the residues lining a pocket come from parts of the chain far apart and another amino acid may occupy the same place. `sin_dato` is therefore **never a reason to discard a sequence or a position**: it marks a question that only a structure can answer, which is level 2 in [`docs/roadmap.md`](docs/roadmap.md). There is no occupancy threshold anywhere in the code, and the counts are kept in separate columns so that missing data cannot be added to measured data.

**The table to read is the summary, not the 55 MB file.** `wsdgat key-positions` reduces it to one row per literature position — **27 rows** in the run of 2026-12-09, which is what the committed file holds: 22 pocket positions and 5 motif rows — in [`data/derived/key_positions.tsv`](data/derived/key_positions.tsv): what the position is, who measured it, whether the effect is quantified or only a mutated position, how much of the family the alignment answers for there, the residues seen, and whether the position survives the trimming. It also checks the big table is a full grid: every position must have exactly as many rows as the alignment has sequences, measured against what the rows declare, so a silent discard fails loudly. **Fourteen of the twenty-seven are outside the motif and carry a quantified effect**, after Figures 1, 2 and 3A of Mancipe 2022 were digitised into [`data/characterized/substrate_profiles.csv`](data/characterized/substrate_profiles.csv) (31 profiles, 194 values, marked `leido_de_figura` and not yet verified against the paper's text); five pocket positions still have a mutant and no magnitude, and the fourteen split into eleven that govern the alcohol and three the acyl-CoA. All fourteen are in one protein, Ma1, which is the real ceiling on stage 2 today.

What one sequence looks like in it: AtfA of *Acinetobacter baylyi* (Q8GGG1), a characterized enzyme and therefore the control, read against Ma1's numbering — the Ma1 position and residue, which pocket it lines, and the residue and residue number the query carries there. These are the first thirteen of its twenty-six lines, copied from [`data/derived/pocket_sample.txt`](data/derived/pocket_sample.txt):

```
# Q8GGG1  (26 de 26 leidas)  CARACTERIZADA: AtfA (Acinetobacter baylyi)
#   Acinetobacter baylyi (strain ATCC 33305 / BD413 / ADP1)  [Pseudomonadati (kingdom)]
  Ma1 Leu10    alcohol        I  10    solo listado como tapizante, nunca mutado
  Ma1 Phe11    alcohol        F  11    selectividad alterada
  Ma1 Leu14    alcohol        L  14    selectividad alterada
  Ma1 Met21    alcohol        M  21    selectividad alterada
  Ma1 Gly25    acil-CoA       G  25    selectividad alterada
  Ma1 Gln27    acil-CoA       F  27    selectividad alterada
  Ma1 Thr132   acil-CoA       F  129   selectividad alterada
  Ma1 His135   motivo HHxxxDG H  132   actividad reducida, medida en Ma2 y en AbWSD1, no en Ma1
  Ma1 His136   motivo HHxxxDG H  133   actividad reducida, medida en Ma1
  Ma1 Asp140   motivo HHxxxDG D  137   actividad reducida, medida en Ma1
  Ma1 Gly141   motivo HHxxxDG G  138   SIN cambio significativo, medido en AbWSD1, no en Ma1
  Ma1 Ala144   acil-CoA       G  141   selectividad alterada
  Ma1 Ala148   acil-CoA       I  145   selectividad alterada
```

The query number is the sequence's own, not Ma1's plus a constant: the first six positions sit at the same number and T132 is already at 129, which is why an offset is not a mapping.

`wsdgat position-stability` is the robustness test, and it replaces a topology test: nothing downstream depends on the tree and everything depends on these columns. The same alignment is trimmed three ways — `-gt`, `-automated1`, `-gappyout` — and each position is read again in each. trimAl only deletes columns, so a position breaks in exactly one way: if the column holding the reference residue is one of the deleted ones, the position lands on the next residue along and every value read at it is wrong while still looking like a residue. **A position that is not stable across the conditions is reported as not usable.** The condition that gives the nicer answer is not a criterion. This is a check that a position is read at the same column, and nothing more: trimAl deletes a column for being mostly gaps, so a deletion is the same silence the `scope` columns already report, not a second finding about transferability.

trimAl is asked which columns it kept (`-colnumbering`) rather than being reverse-engineered: re-deriving a trimmed position by counting residues is the error the test exists to catch, and it fabricates failures. In the run of 2026-12-08, 17 of the 19 **pocket** positions it covered read identically under `-gt 0.5` and `-gappyout` (24 positions tested in all, 22 of them identical, since the five motif rows are stable too); the three pocket positions added on 2026-12-09 — A357 and A359 of Ma1 and V139 of AtfA — were not in that run and carry `sin probar`. The two that do not read identically, L356 and L363 of Ma1 (Mancipe 2022), sit in columns both conditions delete as too gappy, so no choice between conditions rescues them. `-automated1` needs trimAl's similarity statistic, an all-against-all comparison over 12,883 sequences; it was stopped after 31 minutes with no output and is reported as not computed rather than replaced.

### The tree, and what it is not

The tree is used for three things: picking diverse candidates, drawing who resembles whom, and marking a candidate with no characterized enzyme anywhere near it. **No sisterhood, no branch support and nothing about function is claimed from it.**

`wsdgat clades` walks up from each characterized leaf — level 1 is the smallest clade containing it, with no minimum size — and stops when a clade absorbs a second characterized enzyme. That level is the phylogenetic radius at which two enzymes of known function meet. One SVG is drawn per sub-clade, with each leaf's provenance tag and its residues at the positions above, so a clade can be read next to its pocket. These figures are informative: **no IQ-TREE and no bootstrap is run on them**, and the support FastTree writes on internal nodes is deliberately not drawn. If one of them is ever published, support is computed for that clade then, and belongs to it alone.

Every sequence is also marked with whether it falls inside any sub-clade. The ones that do not have no characterized enzyme near them, and any prediction about them is extrapolation; the count is reported.

### The clustering step

Redundancy is collapsed at 99% identity by default, with an 80% coverage requirement. Two guards, each with a test:

- **Coverage.** A 271-aa protein fully contained in a 460-aa relative is 100% identical over its own length. Without the guard, genuine short paralogs disappear into their longer neighbours.
- **Characterized enzymes are promoted to representative.** A reference protein absorbed into a cluster of near-identical environmental sequences vanishes from the alignment and the tree, taking with it the anchor for mapping residue positions. Clustering decides what is redundant; it does not decide which copy survives. The match runs over every accession form a protein is known by, because a UniProt download calls AtfA `Q8GGG1` and an NCBI one calls it `WP_004922247.1`.

### Mapping residue positions

Papers number mutations against whichever protein they studied: V377 of Ma1 is V372 of AtfA — one of the fourteen correspondences the superposition of 7NXG on 6CHJ confirms, with the residue the alignment names 0.07 to 2.48 Å from the site it is said to be — and the catalytic histidine is H133 in AtfA, H136 in Ma1 and H140 in Ma2. **Sharing an alignment column is not being the same position**: Ma1 A360 and AtfA G355 share one and the two sites are 7.57 Å apart, with G352 the AtfA residue nearest the A360 site at 3.09 Å, so that pair is not used as a correspondence anywhere. `wsdgat map-residues` reads the alignment and the curated mutation table and reports what every sequence carries at each position already known to be catalytic or to change specificity. It flags a mismatch between the sequence and the curated table rather than silently trusting either.

## Status

Every number the pipeline depends on is listed in [`data/parameters.csv`](data/parameters.csv) with its provenance, including the three still marked `SIN_JUSTIFICAR` (the length ceiling, the figure legibility limit and the trimAl compute budget). A test fails if a default in the code is missing from that table, or if it carries a provenance outside the seven allowed values. Two of those values say a number decides nothing: `sin_consecuencia` for one that cannot change a reported value, `no_en_uso` for one on a code path no run takes.

| Part | State |
|---|---|
| Curated dataset of characterized enzymes | 24 proteins (22 with a UniProt accession), 24 sources, 17 quantitative measurements, 42 distinct mutants in 43 rows of `mutations.csv` |
| Screening, clustering, provenance, motif recording | Implemented and tested |
| Alignment, trimming, phylogeny | Run end to end over the full UniProt PF03007 set |
| Residue mapping across enzymes | Implemented and tested |
| The download step | Executed: 14,930 PF03007 entries from UniProtKB (query verified 2026-12-08); 12,883 cluster representatives reach the alignment |
| The residue table and its stability test | Implemented and tested; the test is what the table is validated with |
| Informative sub-clades and figures | Implemented and tested; no bootstrap is run on them by design |
| Structural superposition of the two crystals | Run: 7NXG superposed on 6CHJ with US-align, which verified 14 of the 18 position correspondences at 0.07-2.48 Å and refuted the A360/G355 one at 7.57 Å (rule 3 of [`docs/method_rules.md`](docs/method_rules.md)) |
| Cavity detection in the crystals | Run: pyKVFinder 0.9.7 at the tool's defaults over 6CHJ chain A, 6CHJ chain B and 7NXG, hydrogens stripped first — 61 cavities, every position with published evidence resolved against every object (`data/derived/cavities_pykvfinder.tsv`, `cavity_control.tsv`, `structural_matrix.tsv`). The pre-registered gate **has two readings and is not closed**: the 7NXG control passes, the 6CHJ one is ambiguous because one cavity holds both substrate sites at once |
| CAVER | Run with vollheyde2022's published parameters for these two structures. Their four cavities in Ma1 and three in AtfA **did not reproduce**, and no parameter was adjusted. What it does give is a statement about the enclosure of a route: 3.79 Å bottleneck open against 1.70 Å closed |
| fpocket, the independent control | **Not run** |
| Structure prediction | Run: ten ColabFold / AlphaFold2 models, five of Ma1 and five of AtfA, measured all five rather than rank_001 alone. Their configs and the sha256 of all 32 files read are in `data/derived/models_config.json` and `models_manifest.tsv`; the models themselves are not committed. Ma2 was not predicted |
| pLDDT against the crystal | Run: the unresolved residues are ranked almost perfectly (AUC 0.925-0.992 over 15 model/crystal pairs) and no cut separates them cleanly. The trim was **swept** from 40 to 90, not chosen — Ma1 has a ten-point basin at 65-75, AtfA has none. **No pLDDT cut is adopted anywhere**, and none is in `data/parameters.csv` |
| What the models are good for | Bounded, and the bound is reported: the largest cavity spans a factor of 2.15 between the five models of one protein, and on a complete model — which is all a new sequence has — the alcohol/acyl-CoA depth ordering does not hold. AlphaFold predicted the **open** conformation of both proteins, so for AtfA the model and its closed crystal are two states and not one |
| Pocket residue mapping, the deliverable | Run: each sequence aligned to a profile HMM built from the 22 characterized enzymes in the download, which has a match state for all 26 reference positions, and read into one row per sequence per position. A readable 42-sequence sample is `data/derived/pocket_sample.txt`; the full table is not committed |

The whole test suite is **141 tests**, all passing as of 2026-12-15, and it is one suite — no row has a count of its own. It covers the Python package in `src/wsdgat/`: the screening, clustering, provenance, motif, mapping, clade and curated-table logic, including the curated tables' own validation. The structural steps live in `scripts/` and are **not** under it; each one is checked by the control it was run as, and what the control gave is in `data/derived/` and `docs/roadmap.md`.

```bash
pytest
```

## Limitations

- Candidates are identified by domain match, not by demonstrated activity. A PF03007 protein is a *candidate*, nothing more, and the catalytic motif is recorded rather than required.
- The global tree supports coarse placement only, and no branch support is claimed anywhere. The sub-clade figures have none by design.
- The residue table says what residue a sequence carries at a position someone measured in another protein. It does not say what that sequence does.
- Specificity cannot currently be predicted from sequence. The reference set is too small and the labels come from incompatible assays; see [`data/characterized/README.md`](data/characterized/README.md).
- Environmental metadata only exists for the fraction of sequences that come from resources that record it. Most of UniProt does not.

## License

MIT
