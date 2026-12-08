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

`pipeline.sh` is the whole of stage A: download, screen, cluster, align, trim, tree, then nested clades around each characterized enzyme with per-clade branch support. Standard tools do the sequence work — curl, mmseqs2, mafft, trimal, FastTree — and Python only does the parts no tool does. Each step reports what it dropped and why:

```
3/10 screening on length, ambiguity and the catalytic motif
    16 of 18 kept -> 03_screened.fasta
           1  ambiguous residues 12.2% above 2.0%
           1  shorter than 250 aa
    motif in the 16 kept:
          13  HH
           1  HQ
           2  none
    3 characterized enzymes present, all kept
              their motif: 2 HH, 1 none
4/10 clustering at 0.99 identity
    16 sequences -> 8 clusters
    largest cluster: 9 members (YP_957462)
    1 representatives swapped to keep a characterized enzyme
```

Thresholds are environment variables: `IDENTITY`, `COVERAGE`, `MIN_LEN`, `MAX_LEN`, `GAP_THRESHOLD`, `THREADS`, and `IQTREE_BUDGET` for the per-clade bootstrap runs.

### The Python commands

```bash
wsdgat validate-data                 # check the curated tables
wsdgat provenance-from-uniprot ...   # split a UniProt dump into FASTA + provenance
wsdgat screen ...                    # length and ambiguity, with the motif reported
wsdgat join-clusters ...             # carry provenance through mmseqs2 clustering
wsdgat map-residues ...              # what each sequence has at the known key positions
wsdgat clades ...                    # nested clades around each characterized enzyme
wsdgat clade-support ...             # per-clade IQ-TREE branch support
```

### The screening step

A PF03007 hit is kept when it is between 263 and 700 aa. The floor is derived: 263 is the length of the PF03007 HMM (Pfam model WS_DGAT_cat), so a shorter protein cannot carry a complete catalytic domain, and the shortest characterized enzyme (Tgs3, 271 aa) is above it. The ceiling has no derivation and is recorded as unjustified in `data/parameters.csv`. Ambiguous residues are screened where they are read — an X inside the motif fails — rather than as a global fraction, which was removing 4 sequences out of 14,930 and so doing no work. **The catalytic motif is not a criterion**: PF03007 decides membership and the download is already filtered on it. Röttig & Steinbüchel 2013 (Table 1) report the motif modified in 3 of 15 characterized homologues, Tgs3 among them — second histidine replaced by glutamine, and significant DGAT *and* WS activity. Filtering on it would throw away one in five enzymes with measured activity.

Instead the seven observed positions travel as the `motif` column of the provenance table, empty when neither pattern matches, so a later analysis can group on the residues rather than on a pattern written before the family was understood. The canonical pattern is `HH[A-Z]{3}DG`; the relaxed one allows only the glutamine that Tgs3 actually has.

A characterized enzyme is never dropped, whatever criterion it fails; it is kept and the report records what it failed. Nothing is dropped silently.

The length window spans the characterized family (Tgs3 at 271 aa to PhWS1 at 521 aa). Widen it when hunting for divergent members.

### The tree, and what it is not

The tree over all representatives supports **coarse placement only**: that a candidate falls in the same region as a given characterized enzyme. No sisterhood and no branch support are claimed from it.

`wsdgat clades` walks up from each characterized leaf — level 1 is the smallest clade containing it, with no minimum size — and stops when a clade absorbs a second characterized enzyme. That level is the phylogenetic radius at which two enzymes of known function meet, reported with the leaf count and the conservation at the pocket positions of `mutations.csv`. Branch support is then computed per clade with IQ-TREE and ultrafast bootstrap, smallest clades first; whatever the budget does not reach is reported as not run, and no clade is trimmed to fit.

### The clustering step

Redundancy is collapsed at 99% identity by default, with an 80% coverage requirement. Two guards, each with a test:

- **Coverage.** A 271-aa protein fully contained in a 460-aa relative is 100% identical over its own length. Without the guard, genuine short paralogs disappear into their longer neighbours.
- **Characterized enzymes are promoted to representative.** A reference protein absorbed into a cluster of near-identical environmental sequences vanishes from the alignment and the tree, taking with it the anchor for mapping residue positions. Clustering decides what is redundant; it does not decide which copy survives. The match runs over every accession form a protein is known by, because a UniProt download calls AtfA `Q8GGG1` and an NCBI one calls it `WP_004922247.1`.

### Mapping residue positions

Papers number mutations against whichever protein they studied: A360 of Ma1 is the same position as G355 of AtfA, and the catalytic histidine is H132 in AtfA, H136 in Ma1 and H140 in Ma2. `wsdgat map-residues` reads the alignment and the curated mutation table and reports what every sequence carries at each position already known to be catalytic or to change specificity. It flags a mismatch between the sequence and the curated table rather than silently trusting either.

## Status

Every number the pipeline depends on is listed in [`data/parameters.csv`](data/parameters.csv) with its provenance, including the eight still marked `SIN_JUSTIFICAR`. A test fails if a default in the code is missing from that table.

| Part | State |
|---|---|
| Curated dataset of characterized enzymes | 24 proteins (22 with a UniProt accession), 21 papers, 17 quantitative measurements, 25 mutants |
| Screening, clustering, provenance, motif recording | Implemented and tested (59 tests) |
| Alignment, trimming, phylogeny | Run end to end over the full UniProt PF03007 set |
| Residue mapping across enzymes | Implemented and tested |
| The download step | Executed: 14,930 PF03007 entries from UniProtKB |
| Nested clades and per-clade branch support | Implemented and tested; IQ-TREE coverage is limited by the compute budget of each run |
| Structural comparison | Not started |

```bash
pytest
```

## Limitations

- Candidates are identified by domain match, not by demonstrated activity. A PF03007 protein is a *candidate*, nothing more, and the catalytic motif is recorded rather than required.
- The global tree supports coarse placement only. Branch support exists for the clades IQ-TREE was run on, and nowhere else.
- Specificity cannot currently be predicted from sequence. The reference set is too small and the labels come from incompatible assays; see [`data/characterized/README.md`](data/characterized/README.md).
- Environmental metadata only exists for the fraction of sequences that come from resources that record it. Most of UniProt does not.

## License

MIT
