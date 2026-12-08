#!/usr/bin/env bash
# Stage A: find every PF03007 protein, keep the plausible ones, collapse
# redundancy, align and build a tree — without losing where each sequence
# came from.
#
#   conda env create -f environment.yml && conda activate wsdgat
#   pip install -e .
#   ./pipeline.sh results/
#
# Standard tools do the sequence work. Python only does what no standard tool
# does: build the provenance table, carry it through clustering, map residue
# positions between proteins, test that those positions do not move when the
# trimming changes, and cut the tree into clades around each characterized
# enzyme.
set -euo pipefail

OUT="${1:-results}"
PFAM="${PFAM:-PF03007}"
IDENTITY="${IDENTITY:-0.99}"     # redundancy threshold
COVERAGE="${COVERAGE:-0.80}"     # guards short paralogs against absorption
# Derived: the PF03007 HMM is 263 positions long (Pfam model WS_DGAT_cat), so
# a shorter protein cannot carry a complete catalytic domain.
MIN_LEN="${MIN_LEN:-263}"
# There is deliberately no MAX_LEN here. The length ceiling lives in exactly
# one place, motif.MAX_LENGTH, which is the default of `wsdgat screen
# --max-length`; step 3 passes no ceiling so there is no second copy to drift
# from it. See data/parameters.csv (max_length) and the test
# test_there_is_only_one_length_ceiling.
# Passed to trimal -gt for the alignment the tree is built on. Step 7 also
# trims the same alignment with -automated1 and -gappyout, and step 10 reports
# whether any literature position is read differently under the three. Nothing
# downstream reads a column off the trimmed alignment, so this number affects
# the tree only, and nothing is claimed from the tree.
GAP_THRESHOLD="${GAP_THRESHOLD:-0.5}"
THREADS="${THREADS:-$(nproc 2>/dev/null || echo 4)}"

mkdir -p "$OUT"
cd "$OUT"
log() { printf '\n=== %s\n' "$*"; }

for tool in curl mmseqs mafft trimal FastTree wsdgat; do
  command -v "$tool" >/dev/null || { echo "missing: $tool (see environment.yml)" >&2; exit 1; }
done

# 1. Everything UniProt knows carries this domain. InterPro has already run the
#    HMM against all of UniProtKB, so this costs a download and no compute.
if [ ! -s 01_raw.tsv ]; then
  log "1/13 downloading $PFAM from UniProt"
  curl -sS --fail --retry 3 --compressed \
    "https://rest.uniprot.org/uniprotkb/stream?query=xref:pfam-${PFAM}&format=tsv&fields=accession,id,protein_name,organism_name,organism_id,lineage,length,sequence" \
    -o 01_raw.tsv
fi
wc -l < 01_raw.tsv | xargs printf '    %s lines\n'

# 2. Split that dump into sequences and a provenance record per sequence.
log "2/13 building the provenance table"
wsdgat provenance-from-uniprot 01_raw.tsv --fasta 02_raw.fasta -o 02_provenance.tsv

# 3. Length, ambiguity and the HHxxxDG catalytic motif. Mutating either
#    histidine or the aspartate abolishes activity (villa2014,
#    petronikolou2018), so most hits without the motif are fragments,
#    pseudogenes or misannotations. Not all: Tgs3 and
#    Sco1280 are active and lack it (see src/wsdgat/motif.py), so a motifless
#    sequence is unusual, not disproven. A characterized enzyme is never
#    dropped, whatever it fails. Nothing is dropped silently:
#    03_screened.screen.tsv says what went and why.
log "3/13 screening on length and ambiguity; recording the motif"
wsdgat screen 02_raw.fasta -o 03_screened.fasta --min-length "$MIN_LEN"

# 4. Public databases are dominated by repeatedly sequenced organisms. Collapse
#    near-identical copies; the coverage flag keeps a short paralog such as
#    Tgs3 (271 aa) from disappearing into a 460-aa relative.
log "4/13 clustering at ${IDENTITY} identity"
rm -rf mmseqs_tmp && mkdir -p mmseqs_tmp
mmseqs easy-cluster 03_screened.fasta 04_clu mmseqs_tmp \
  --min-seq-id "$IDENTITY" -c "$COVERAGE" --cov-mode 0 --threads "$THREADS" >/dev/null

# 5. mmseqs says which sequence represents which; it knows nothing about
#    biomes or whether a genome is a MAG. This is where the two are joined, so
#    a representative inherits the union of its members' origins.
log "5/13 carrying provenance through the clustering"
#    It also promotes any characterized enzyme to representative, so a
#    reference protein is never collapsed into a cluster of near-identical
#    environmental sequences and lost from the alignment and the tree.
wsdgat join-clusters 04_clu_cluster.tsv --provenance 02_provenance.tsv \
  --sequences 03_screened.fasta --rep-fasta 05_representatives.fasta \
  -o 05_clusters.tsv

# 6. Align every representative. Everything downstream that reads a column —
#    the residue table, the conservation per clade — reads it here, on the
#    untrimmed alignment, so that no literature position can have been
#    trimmed away before it was looked at.
log "6/13 aligning"
mafft --auto --thread "$THREADS" --quiet 05_representatives.fasta > 06_aln.fasta

# 7. Three trimming conditions on the same alignment. -gt is the one the tree
#    is built on; the other two are trimAl's own heuristics, and they exist
#    here so that step 10 can test whether the residue table depends on the
#    choice. The condition that looks best is not the one that gets picked:
#    a position read differently under any of them is reported unusable.
#    -colnumbering makes trimAl say which columns it kept. Step 10 needs
#    that: re-deriving it by counting residues in a trimmed sequence is the
#    very error the step exists to catch.
log "7/13 trimming, three conditions"
trimal -in 06_aln.fasta -out 07_trimmed.fasta -gt "$GAP_THRESHOLD" \
  -colnumbering > 07_trimmed.cols.txt
trimal -in 06_aln.fasta -out 07_trimmed_gappyout.fasta -gappyout \
  -colnumbering > 07_trimmed_gappyout.cols.txt
# -automated1 needs trimAl's similarity statistic, which is an all-against-all
# comparison; on an alignment of this size it did not finish in 31 minutes. It
# is attempted under a timeout, and if it does not finish the condition is
# recorded as not computed, with the reason and the seconds it ran, in
# 13_position_stability.meta.tsv. That file is what keeps a failed condition
# from reading like one that was never asked for — which is the whole risk —
# and it does it without leaving the default path of the pipeline broken on a
# machine where -automated1 cannot finish. A partial trimAl output is deleted
# rather than read: trimal writes as it goes, and a truncated alignment would
# be read as a trimming condition.
TRIMAL_TIMEOUT="${TRIMAL_TIMEOUT:-1800}"
SKIP_AUTOMATED1="${SKIP_AUTOMATED1:-}"
AUTOMATED1=()
rm -f 07_trimmed_automated1.fasta 07_trimmed_automated1.cols.txt
if [ -n "$SKIP_AUTOMATED1" ]; then
  AUTOMATED1=(--missing-condition \
    "automated1=not run: SKIP_AUTOMATED1 was set, so this condition was not attempted")
  printf '    SKIP_AUTOMATED1 is set: -automated1 is not attempted\n'
else
  started=$SECONDS
  if timeout "$TRIMAL_TIMEOUT" trimal -in 06_aln.fasta \
       -out 07_trimmed_automated1.fasta -automated1 \
       -colnumbering > 07_trimmed_automated1.cols.txt; then
    AUTOMATED1=(--condition \
      "automated1=07_trimmed_automated1.fasta,07_trimmed_automated1.cols.txt")
  else
    status=$?
    elapsed=$((SECONDS - started))
    rm -f 07_trimmed_automated1.fasta 07_trimmed_automated1.cols.txt
    if [ "$status" -eq 124 ]; then
      why="timed out: trimal -automated1 ran ${elapsed}s and was killed at the \
TRIMAL_TIMEOUT of ${TRIMAL_TIMEOUT}s without producing output. It needs trimAl's \
similarity statistic, an all-against-all comparison over every sequence"
    else
      why="failed: trimal -automated1 exited with status ${status} after ${elapsed}s"
    fi
    AUTOMATED1=(--missing-condition "automated1=$why")
    printf '    -automated1 %s\n' "$why"
    printf '    recorded as not computed; step 10 compares the conditions that finished\n'
  fi
fi

# 8. Approximate maximum likelihood over the -gt alignment. The tree is used for three things and no more: picking diverse
#    candidates, drawing who resembles whom, and marking a candidate with no
#    characterized enzyme near it. Specificity is predicted from the
#    alignment, not from the phylogeny.
log "8/13 building the tree"
FastTree -quiet -nopr -lg 07_trimmed.fasta > 08_tree.nwk

# 9. The main deliverable: what every sequence has at every position the
#    literature reports as catalytic or as specificity-setting, with the
#    count of sequences the alignment is silent about and the composition
#    beside it, and a scope of leida or sin_dato per row. Read on the
#    untrimmed alignment, so no position can have been trimmed away.
log "9/13 the residue table"
wsdgat map-residues 06_aln.fasta --provenance 02_provenance.tsv \
  -o 09_key_residues.tsv

# 10. Does that table depend on how the alignment was trimmed? This is the
#     robustness test that matters here, and it needs no trees.
log "10/13 how much of the family each literature position answers for, and its stability"
# Nothing is rejected on how much of the family a position answers for: a
# gap is not an absence, so a position the alignment is mostly silent about
# is one that needs level 2 (a structure), not one that fails. The command
# ranks the 19 positions by how much they answer for and says no more.
wsdgat position-stability 06_aln.fasta \
  --condition "gt${GAP_THRESHOLD}=07_trimmed.fasta,07_trimmed.cols.txt" \
  --condition gappyout=07_trimmed_gappyout.fasta,07_trimmed_gappyout.cols.txt \
  "${AUTOMATED1[@]}" \
  -o 13_position_stability.tsv

# 11. One row per literature position: the summary that can be read and
#     argued over, and a completeness check on the big table. The table is a
#     full grid — silence is a sin_dato row, never a missing one — so every
#     position must have exactly as many rows as there are sequences.
log "11/13 the summary of the residue table, one row per position"
wsdgat key-positions 09_key_residues.tsv --stability 13_position_stability.tsv \
  -o 14_key_positions.tsv

# 12. What the whole family has where the catalytic motif sits. This is
#     mining, not quality control: Rottig & Steinbuchel 2013 report the motif
#     modified in 3 of 15 characterized homologues, and the same question
#     asked of every PF03007 protein in UniProt is a bigger result. The seven
#     residues are read off the alignment columns, never matched against a
#     pattern: a pattern can only find what it was written to allow.
log "12/13 the catalytic motif across the whole family"
wsdgat motif-census 06_aln.fasta --provenance 02_provenance.tsv \
  --variants 16_motif_variants.tsv -o 15_motif_census.tsv

# 13. Sub-clades, informative only. For each characterized enzyme, walk up
#     from its leaf: level 1 is the smallest clade holding it, and the walk
#     stops where a second characterized enzyme appears. No minimum size:
#     four leaves are reported as four. One figure per clade, annotated with
#     the provenance tag and the residues of step 9. No IQ-TREE and no
#     bootstrap: these are not published figures. If one ever is, support is
#     computed for that clade then, and for that clade only.
log "13/13 sub-clades, figures, and which sequences have nothing nearby"
wsdgat clades 08_tree.nwk --alignment 06_aln.fasta \
  --clade-alignment 07_trimmed.fasta --provenance 02_provenance.tsv \
  -o 10_clade_levels.tsv --conservation 11_clade_conservation.tsv \
  --figure-dir figures --extrapolation 12_extrapolation.tsv

log "done"
printf '  representatives : %s\n' "$(grep -c '^>' 05_representatives.fasta)"
# Aligned FASTA is wrapped, so the length of the first record is the sum of
# its sequence lines up to the second header, not the length of one line.
aln_cols() { awk '/^>/ { if (n++) exit; next } { L += length($0) } END { print L }' "$1"; }
printf '  alignment       : %s columns -> %s after trimming\n' \
  "$(aln_cols 06_aln.fasta)" "$(aln_cols 07_trimmed.fasta)"
printf '  tree            : %s leaves\n' "$(grep -o ',' 08_tree.nwk | wc -l | awk '{print $1 + 1}')"
printf '  residue table   : %s rows\n' "$(($(wc -l < 09_key_residues.tsv) - 1))"
# Read by column name, not by position: the table gained the scope columns
# in front of the verdict and an index would have silently moved.
col() { awk -F'\t' -v n="$2" 'NR==1 { for (i=1;i<=NF;i++) if ($i==n) c=i; next }
                              c && $c=="True"' "$1" | wc -l; }
printf '  positions       : %s of %s stable; %s to %s of the family read\n' \
  "$(col 13_position_stability.tsv usable)" \
  "$(($(wc -l < 13_position_stability.tsv) - 1))" \
  "$(awk -F'\t' 'NR==2 { printf "%.1f%%", $10 * 100 }' 13_position_stability.tsv)" \
  "$(awk -F'\t' 'END { printf "%.1f%%", $10 * 100 }' 13_position_stability.tsv)"
printf '  conditions      : %s\n' \
  "$(awk -F'\t' 'NR>1 { printf "%s=%s ", $1, ($2=="True" ? "computed" : "NOT computed") }' \
      13_position_stability.meta.tsv)"
printf '  key positions   : %s summarised -> 14_key_positions.tsv\n' \
  "$(($(wc -l < 14_key_positions.tsv) - 1))"
printf '  motif variants  : %s distinct heptapeptides, %s sequences not canonical\n' \
  "$(($(wc -l < 15_motif_census.tsv) - 1))" \
  "$(($(wc -l < 16_motif_variants.tsv) - 1))"
# Placeholders for clades too large to draw are SVGs too, and they are not
# figures of a clade; counting them as drawn would overstate what exists.
printf '  clade figures   : %s drawn, %s placeholders for clades too large\n' \
  "$(ls figures/*.svg 2>/dev/null | grep -vc '_not_drawn\.svg$' || true)" \
  "$(ls figures/*_not_drawn.svg 2>/dev/null | wc -l)"
