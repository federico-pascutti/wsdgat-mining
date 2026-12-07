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

`pipeline.sh` is the whole of stage A: download, screen, cluster, align, trim, tree. Standard tools do the sequence work — curl, mmseqs2, mafft, trimal, FastTree — and Python only does the parts no tool does. Each step reports what it dropped and why:

```
3/7 screening on length, ambiguity and the catalytic motif
    15 of 18 kept -> 03_screened.fasta
           1  ambiguous residues 12.2% above 2.0%
           1  no HHxxxDG motif
           1  shorter than 250 aa
4/7 clustering at 0.99 identity
    15 sequences -> 7 clusters
    largest cluster: 9 members (YP_957462)
    1 representatives swapped to keep a characterized enzyme
```

Thresholds are environment variables: `IDENTITY`, `COVERAGE`, `MIN_LEN`, `MAX_LEN`, `GAP_THRESHOLD`, `THREADS`.

### The Python commands

```bash
wsdgat validate-data                 # check the curated tables
wsdgat provenance-from-uniprot ...   # split a UniProt dump into FASTA + provenance
wsdgat screen ...                    # length, ambiguity and HHxxxDG, with a report
wsdgat join-clusters ...             # carry provenance through mmseqs2 clustering
wsdgat map-residues ...              # what each sequence has at the known key positions
```

### The screening step

A PF03007 hit is kept when it is between 250 and 700 aa, has under 2% ambiguous residues, and carries the **HHxxxDG** catalytic motif. Mutating either histidine or the aspartate abolishes activity, so most hits without the motif are fragments, pseudogenes or misannotations. Not all: Tgs3 (HQALING) and Sco1280 (DHTFQDG) have demonstrated DGAT activity without it, so a motifless hit may be a divergent active protein. A characterized enzyme is never dropped, whatever criterion it fails; it is kept and flagged in the report. Nothing is dropped silently, and `--keep-motifless` keeps the rest in, flagged.

The length window spans the characterized family (Tgs3 at 271 aa to PhWS1 at 521 aa). Widen it when hunting for divergent members.

### The clustering step

Redundancy is collapsed at 99% identity by default, with an 80% coverage requirement. Two guards, each with a test:

- **Coverage.** A 271-aa protein fully contained in a 460-aa relative is 100% identical over its own length. Without the guard, genuine short paralogs disappear into their longer neighbours.
- **Characterized enzymes are promoted to representative.** A reference protein absorbed into a cluster of near-identical environmental sequences vanishes from the alignment and the tree, taking with it the anchor for mapping residue positions. Clustering decides what is redundant; it does not decide which copy survives. The match runs over every accession form a protein is known by, because a UniProt download calls AtfA `Q8GGG1` and an NCBI one calls it `WP_004922247.1`.

### Mapping residue positions

Papers number mutations against whichever protein they studied: A360 of Ma1 is the same position as G355 of AtfA, and the catalytic histidine is H132 in AtfA, H136 in Ma1 and H140 in Ma2. `wsdgat map-residues` reads the alignment and the curated mutation table and reports what every sequence carries at each position already known to be catalytic or to change specificity. It flags a mismatch between the sequence and the curated table rather than silently trusting either.

## Status

| Part | State |
|---|---|
| Curated dataset of characterized enzymes | 24 proteins, 21 papers, 17 quantitative measurements, 25 mutants |
| Motif screening, clustering, provenance | Implemented and tested (37 tests) |
| Alignment, trimming, phylogeny | Wired into `pipeline.sh`; MAFFT and FastTree verified end to end on synthetic data |
| Residue mapping across enzymes | Implemented and tested |
| The download step | Written, **not yet executed against UniProt** — the machine it was built on has no outbound network |
| Structural comparison | Not started |

```bash
pytest
```

## Limitations

- Species are identified by domain match and motif, not by demonstrated activity. A PF03007 protein with an intact motif is a *candidate*, nothing more.
- Specificity cannot currently be predicted from sequence. The reference set is too small and the labels come from incompatible assays; see [`data/characterized/README.md`](data/characterized/README.md).
- Environmental metadata only exists for the fraction of sequences that come from resources that record it. Most of UniProt does not.

## License

MIT
