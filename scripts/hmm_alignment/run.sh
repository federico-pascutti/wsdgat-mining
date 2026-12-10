#!/usr/bin/env bash
# Align every representative to a profile HMM, one sequence at a time, and
# rebuild the deliverable on that alignment.
#
#   ./scripts/hmm_alignment/run.sh results/
#
# WHY, and it is the only reason: in one MAFFT alignment of 12,883 sequences a
# sequence's coordinate depends on every other sequence in the file, so adding
# sequences moves the answer for the ones already there, and the columns
# spread -- Ma1 A360 and L363 are three residues apart and their columns came
# out 40.7 % and 82.7 % gap. Against a profile each sequence is aligned alone,
# the model's match states are the common coordinate, and nothing about one
# sequence depends on which others were in the file.
#
# WHICH MODEL is decided by coverage and by nothing else. Step 2 aligns Ma1 to
# each candidate and `wsdgat hmm-coverage` says how many of the reference
# positions fall in match states. A position in an insert state has no
# coordinate in that model, so the model cannot read it.
set -euo pipefail

OUT="${1:-results}"
# The two Pfam models of this family, fetched from InterPro's own API so the
# accession and version are the ones recorded in data/derived/hmm_coverage.tsv.
PFAM_CAT="${PFAM_CAT:-PF03007}"   # WS_DGAT_cat, 263 match states
PFAM_C="${PFAM_C:-PF06974}"       # WS_DGAT_C, 145 match states
REFERENCE="${REFERENCE:-A1TX06}"  # Ma1, the numbering the deliverable uses
THREADS="${THREADS:-$(nproc 2>/dev/null || echo 4)}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

for tool in hmmbuild hmmalign esl-reformat mafft curl wsdgat; do
  command -v "$tool" >/dev/null || { echo "missing: $tool (see environment.yml)" >&2; exit 1; }
done

mkdir -p "$OUT/hmm"
cd "$OUT"
log() { printf '\n=== %s\n' "$*"; }

# 1. The candidate models. Two are Pfam's; the third is built from the
#    enzymes somebody measured, which are full length, so it can cover the
#    whole protein and not one domain of it.
log "1/5 the candidate models"
for pf in "$PFAM_CAT" "$PFAM_C"; do
  if [ ! -s "hmm/$pf.hmm" ]; then
    curl -sS --fail --retry 3 \
      "https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/$pf/?annotation=hmm" \
      | gunzip > "hmm/$pf.hmm"
  fi
  printf '    %s %s\n' "$pf" "$(awk '/^LENG/ {print $2 " match states"}' "hmm/$pf.hmm")"
done
wsdgat characterized-fasta 02_raw.fasta -o hmm/20_characterized.fasta
# L-INS-i, not --auto: 22 sequences cost a second and the alignment the model
# is built from is the one thing in this step that is not aligned per sequence.
mafft --localpair --maxiterate 1000 --amino --quiet \
  hmm/20_characterized.fasta > hmm/20_characterized_linsi.fasta
hmmbuild --amino -n WSDGAT_characterized \
  hmm/21_wsdgat_characterized.hmm hmm/20_characterized_linsi.fasta | tail -2

# 2. Coverage, which is what picks the model. The reference is aligned to each
#    candidate on its own.
log "2/5 coverage of the reference positions, per model"
awk -v r=">$REFERENCE" '
  $0 ~ "^>" { keep = ($1 == r) } keep' 02_raw.fasta > "hmm/$REFERENCE.fasta"
for m in "$PFAM_CAT:hmm/$PFAM_CAT.hmm" "$PFAM_C:hmm/$PFAM_C.hmm" \
         "propio:hmm/21_wsdgat_characterized.hmm"; do
  hmmalign --amino --outformat A2M -o "hmm/22_${m%%:*}.a2m" "${m#*:}" \
    "hmm/$REFERENCE.fasta"
done
wsdgat hmm-coverage \
  --model "$PFAM_CAT=hmm/22_$PFAM_CAT.a2m" \
  --model "$PFAM_C=hmm/22_$PFAM_C.a2m" \
  --model "propio=hmm/22_propio.a2m" \
  --union "los dos de Pfam=$PFAM_CAT+$PFAM_C" \
  -o "$HERE/data/derived/hmm_coverage.tsv"

# 3. Align every representative to the model that covers every position. The
#    run above is what says which that is; if it ever stops being the
#    characterized-enzyme model, this line is what has to change, and the
#    coverage table is the reason to change it.
log "3/5 aligning every representative to the profile, one at a time"
hmmalign --amino -o hmm/23_hmmaln.sto hmm/21_wsdgat_characterized.hmm \
  05_representatives.fasta
# Stockholm, then afa: hmmalign's own A2M does not pad the insert columns, so
# its rows have different lengths and are not an alignment. The afa keeps the
# inserts (lower case), which is what makes each sequence's own residue
# numbering readable, and the match columns are the shared coordinate.
esl-reformat -o 24_hmmaln.fasta afa hmm/23_hmmaln.sto

# 4. The deliverable, on the new alignment, with the same ten columns.
log "4/5 the deliverable"
wsdgat pocket-table 24_hmmaln.fasta --by-sequence 26_pocket_by_sequence.txt \
  -o 25_pocket_table.tsv

# 5. A hash of each model and of the alignment, which is the record: an
#    alignment of mined sequences is sequence data and is not committed.
log "5/5 manifest"
{
  printf 'archivo\tsha256\tbytes\n'
  for f in hmm/"$PFAM_CAT".hmm hmm/"$PFAM_C".hmm hmm/21_wsdgat_characterized.hmm \
           hmm/20_characterized_linsi.fasta 24_hmmaln.fasta 25_pocket_table.tsv; do
    printf '%s\t%s\t%s\n' "$f" "$(sha256sum "$f" | cut -d' ' -f1)" \
      "$(stat -c %s "$f")"
  done
} > "$HERE/data/derived/hmm_manifest.tsv"
printf '    -> data/derived/hmm_manifest.tsv\n'
