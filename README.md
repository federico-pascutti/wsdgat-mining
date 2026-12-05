# wsdgat: mining bacterial WS/DGAT acyltransferases

Wax ester synthase / acyl-CoA:diacylglycerol acyltransferases (WS/DGAT, Pfam **PF03007**) are the terminal enzymes of bacterial neutral-lipid biosynthesis. They make wax esters and triacylglycerols from an acyl-CoA and an alcohol, and because most of them accept a broad range of substrates they are of interest for biodiesel, lubricants and oleochemicals.

This repository does two things:

1. **Curates what is actually known.** A hand-built table of every WS/DGAT whose activity has been measured and published, with the substrates, the assay system and the DOI behind each row. See [`data/characterized/`](data/characterized/).
2. **Finds the rest.** A pipeline that collects PF03007 sequences across public databases, filters them on the catalytic motif, collapses redundancy, and keeps a record of where every sequence came from — including whether it was assembled from an environmental sample, and from which biome.

The second part is only as useful as the first. There are on the order of twenty characterized enzymes in the entire literature, which is the binding constraint on anything predictive built downstream. That limit is documented rather than worked around; see [`docs/roadmap.md`](docs/roadmap.md).

## Why provenance is a first-class object here

Public sequence databases are dominated by repeatedly sequenced organisms, so a domain search returns the same protein thousands of times. The usual fix is to cluster at high identity and keep one sequence per group.

Done naively, that throws away the thing the search was for. If one cluster holds a soil isolate and three metagenome-assembled genomes from a hypersaline lake, permafrost and a hydrothermal vent, keeping only the representative erases the fact that this enzyme is found across four environments.

So every sequence carries a provenance record, and a cluster representative inherits the **union** of its members' origins:

```
representative  size  n_environmental  genome_types      biomes
copy0           6     4                MAG;SAG;isolate   deep sea;hydrothermal vent;hypersaline lake;...
```

## Install

```bash
git clone https://github.com/federico-pascutti/wsdgat-mining.git
cd wsdgat-mining
pip install -e ".[dev]"
```

No dependencies beyond the standard library. `mmseqs2` is used for clustering when it is on PATH, and a pure-Python fallback runs without it.

## Use

```bash
wsdgat validate-data                      # check the curated tables
wsdgat count --pfam PF03007               # how big is the problem, one request
wsdgat fetch --pfam PF03007 -o results/   # sequences + provenance from UniProt
wsdgat screen results/PF03007.fasta -o results/screened.fasta
wsdgat cluster results/screened.fasta -o results/representatives.fasta \
       --identity 0.99 --coverage 0.80 --provenance results/PF03007_provenance.tsv
```

Each step writes a report alongside its output saying what it dropped and why:

```
7 of 10 sequences kept (3 dropped)
     1  ambiguous residues 13.5% above 2.0%
     1  no HHxxxDG motif
     1  shorter than 250 aa
```

### The screening step

A PF03007 hit is kept when it is between 250 and 700 aa, has under 2% ambiguous residues, and carries the **HHxxxDG** catalytic motif. Mutating either histidine or the aspartate abolishes activity, so a hit without the motif is a fragment, a pseudogene or a misannotation — or a genuinely divergent protein worth examining separately. Nothing is dropped silently, and `--keep-motifless` keeps them in, flagged.

The length window spans the characterized family (Tgs3 at 271 aa to PhWS1 at 521 aa). Widen it when hunting for divergent members.

### The clustering step

Redundancy is collapsed at 99% identity by default, with an 80% coverage requirement. The coverage guard matters: a 271-aa protein fully contained in a 460-aa relative is 100% identical over its own length, and without the guard genuine short paralogs disappear into their longer neighbours. There is a test for exactly this.

## Status

| Part | State |
|---|---|
| Curated dataset of characterized enzymes | 21 proteins, 11 papers, 10 quantitative measurements, 25 mutants |
| Motif screening, clustering, provenance | Implemented and tested (25 tests) |
| UniProt / GTDB fetchers | Written, **not yet executed** — the development environment has no network access to EBI or NCBI |
| Alignment, trimming, phylogeny | Not started |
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
