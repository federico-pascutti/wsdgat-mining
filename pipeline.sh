#!/usr/bin/env bash
# Stage A: find every PF03007 protein, keep the plausible ones, collapse
# redundancy, align and build a tree — without losing where each sequence
# came from.
#
#   conda env create -f environment.yml && conda activate wsdgat
#   pip install -e .
#   ./pipeline.sh results/
#
# Standard tools do the sequence work. Python only does the three things no
# standard tool does: build the provenance table, carry it through clustering,
# and map residue positions between proteins.
set -euo pipefail

OUT="${1:-results}"
PFAM="${PFAM:-PF03007}"
IDENTITY="${IDENTITY:-0.99}"     # redundancy threshold
COVERAGE="${COVERAGE:-0.80}"     # guards short paralogs against absorption
# Derived: the PF03007 HMM is 263 positions long (Pfam model WS_DGAT_cat), so
# a shorter protein cannot carry a complete catalytic domain.
MIN_LEN="${MIN_LEN:-263}"
# No derivation; recorded as unjustified in data/parameters.csv.
MAX_LEN="${MAX_LEN:-700}"
GAP_THRESHOLD="${GAP_THRESHOLD:-0.5}"
# Compute budget for the per-clade IQ-TREE runs, in seconds. It is a budget,
# not a biological criterion: whatever it does not reach is reported as not run.
IQTREE_BUDGET="${IQTREE_BUDGET:-5400}"
THREADS="${THREADS:-$(nproc 2>/dev/null || echo 4)}"

mkdir -p "$OUT"
cd "$OUT"
log() { printf '\n=== %s\n' "$*"; }

for tool in curl mmseqs mafft trimal FastTree iqtree wsdgat; do
  command -v "$tool" >/dev/null || { echo "missing: $tool (see environment.yml)" >&2; exit 1; }
done

# 1. Everything UniProt knows carries this domain. InterPro has already run the
#    HMM against all of UniProtKB, so this costs a download and no compute.
if [ ! -s 01_raw.tsv ]; then
  log "1/10 downloading $PFAM from UniProt"
  curl -sS --fail --retry 3 --compressed \
    "https://rest.uniprot.org/uniprotkb/stream?query=xref:pfam-${PFAM}&format=tsv&fields=accession,id,protein_name,organism_name,organism_id,lineage,length,sequence" \
    -o 01_raw.tsv
fi
wc -l < 01_raw.tsv | xargs printf '    %s lines\n'

# 2. Split that dump into sequences and a provenance record per sequence.
log "2/10 building the provenance table"
wsdgat provenance-from-uniprot 01_raw.tsv --fasta 02_raw.fasta -o 02_provenance.tsv

# 3. Length, ambiguity and the HHxxxDG catalytic motif. Mutating either
#    histidine or the aspartate abolishes activity (villa2014,
#    petronikolou2018), so most hits without the motif are fragments,
#    pseudogenes or misannotations. Not all: Tgs3 and
#    Sco1280 are active and lack it (see src/wsdgat/motif.py), so a motifless
#    sequence is unusual, not disproven. A characterized enzyme is never
#    dropped, whatever it fails. Nothing is dropped silently:
#    03_screened.screen.tsv says what went and why.
log "3/10 screening on length and ambiguity; recording the motif"
wsdgat screen 02_raw.fasta -o 03_screened.fasta \
  --min-length "$MIN_LEN" --max-length "$MAX_LEN"

# 4. Public databases are dominated by repeatedly sequenced organisms. Collapse
#    near-identical copies; the coverage flag keeps a short paralog such as
#    Tgs3 (271 aa) from disappearing into a 460-aa relative.
log "4/10 clustering at ${IDENTITY} identity"
rm -rf mmseqs_tmp && mkdir -p mmseqs_tmp
mmseqs easy-cluster 03_screened.fasta 04_clu mmseqs_tmp \
  --min-seq-id "$IDENTITY" -c "$COVERAGE" --cov-mode 0 --threads "$THREADS" >/dev/null

# 5. mmseqs says which sequence represents which; it knows nothing about
#    biomes or whether a genome is a MAG. This is where the two are joined, so
#    a representative inherits the union of its members' origins.
log "5/10 carrying provenance through the clustering"
#    It also promotes any characterized enzyme to representative, so a
#    reference protein is never collapsed into a cluster of near-identical
#    environmental sequences and lost from the alignment and the tree.
wsdgat join-clusters 04_clu_cluster.tsv --provenance 02_provenance.tsv \
  --sequences 03_screened.fasta --rep-fasta 05_representatives.fasta \
  -o 05_clusters.tsv

# 6. Align, then drop columns present in fewer than half the sequences: they
#    are insertions in one or two members and let a single divergent sequence
#    distort the tree.
log "6/10 aligning and trimming"
mafft --auto --thread "$THREADS" --quiet 05_representatives.fasta > 06_aln.fasta
trimal -in 06_aln.fasta -out 07_trimmed.fasta -gt "$GAP_THRESHOLD"

# 7. Approximate maximum likelihood. Good enough to see the shape of the
#    family; use IQ-TREE when a published tree needs real branch support.
log "7/10 building the tree"
FastTree -quiet -nopr -lg 07_trimmed.fasta > 08_tree.nwk

# What every sequence has at the positions already known to change specificity
# or to be catalytic (data/characterized/mutations.csv).
log "mapping the known specificity-determining positions"
wsdgat map-residues 06_aln.fasta -o 09_key_residues.tsv || \
  echo "    skipped: no reference sequence from the curated set is in the alignment"

# 8. The tree is an analytic object, not a figure. For each characterized
#    enzyme, walk up from its leaf: level 1 is the smallest clade holding it,
#    and the walk stops where a second characterized enzyme appears. That
#    level is the phylogenetic radius at which two enzymes of known function
#    meet. No minimum clade size: four leaves are reported as four.
log "8/10 nested clades around each characterized enzyme"
wsdgat clades 08_tree.nwk --alignment 06_aln.fasta \
  --clade-alignment 07_trimmed.fasta \
  -o 10_clade_levels.tsv --conservation 11_clade_conservation.tsv \
  --clade-dir clades

# 9. Branch support, per clade, from IQ-TREE with ultrafast bootstrap. The
#    global tree gives none and none is claimed from it. Smallest clades
#    first, so level 1 of every enzyme is covered before anything larger. A
#    clade is never trimmed to fit the budget; it is either run whole or
#    reported as not run.
log "9/10 branch support per clade (IQ-TREE, budget ${IQTREE_BUDGET}s)"
mkdir -p iqtree
started=$(date +%s); ran=0; skipped=0
for fa in $(ls -S -r clades/*.fasta 2>/dev/null); do
  name=$(basename "$fa" .fasta)
  elapsed=$(( $(date +%s) - started ))
  if [ "$elapsed" -ge "$IQTREE_BUDGET" ]; then
    skipped=$((skipped + 1)); echo "    not run (budget): $name" >> iqtree/not_run.txt
    continue
  fi
  if [ -s "iqtree/$name.treefile" ]; then ran=$((ran + 1)); continue; fi
  if iqtree -s "$fa" -m LG -B 1000 -T AUTO -ntmax "$THREADS" \
       --prefix "iqtree/$name" --quiet -redo >/dev/null 2>&1; then
    ran=$((ran + 1))
  else
    echo "    failed: $name" >> iqtree/failed.txt
  fi
done
printf '    %s clades with support, %s left unrun by the budget\n' "$ran" "$skipped"

log "10/10 collecting per-clade support"
if ls iqtree/*.treefile >/dev/null 2>&1; then
  wsdgat clade-support iqtree/*.treefile -o 12_clade_support.tsv
else
  echo "    no clade was small enough to finish inside the budget"
fi

log "done"
printf '  representatives : %s\n' "$(grep -c '^>' 05_representatives.fasta)"
# Aligned FASTA is wrapped, so the length of the first record is the sum of
# its sequence lines up to the second header, not the length of one line.
aln_cols() { awk '/^>/ { if (n++) exit; next } { L += length($0) } END { print L }' "$1"; }
printf '  alignment       : %s columns -> %s after trimming\n' \
  "$(aln_cols 06_aln.fasta)" "$(aln_cols 07_trimmed.fasta)"
printf '  tree            : %s leaves\n' "$(grep -o ',' 08_tree.nwk | wc -l | awk '{print $1 + 1}')"
