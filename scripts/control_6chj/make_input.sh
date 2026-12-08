#!/usr/bin/env bash
# Writes the four sequences of the Barney 2012 batch as FASTA, ready to paste
# into ColabFold, and prints them.
#
# The FASTA is not committed: "Never commit sequence data. No FASTA" is a rule
# of this repository, and four reference sequences are not an exception worth
# making. They are fetched from UniProt, which is where the pipeline gets them
# too, so there is one source and no second copy to drift.
#
# The four are the enzymes barney2012 measured a C12/C16 ratio for:
#
#   A1TX06  Ma1   Marinobacter aquaeolei VT8     ratio 54.9   IS 6CHJ
#   A1U572  Ma2   Marinobacter aquaeolei VT8     ratio 20.7
#   Q8GGG1  AtfA  Acinetobacter baylyi ADP1      ratio 10.5
#   Q1QE72  Ps1   Psychrobacter cryohalolentis   ratio 10.4
#
# Ma1 is predicted anyway, as the positive control: 6CHJ is the answer it must
# reproduce. The other three feed the transfer test. Rh1 of R. jostii is the
# fifth enzyme of barney2012 and has no UniProt accession, so it is not here.
set -euo pipefail
OUTDIR="${1:-.}"
declare -A WANT=( [A1TX06]=Ma1 [A1U572]=Ma2 [Q8GGG1]=AtfA [Q1QE72]=Ps1 )
for acc in A1TX06 A1U572 Q8GGG1 Q1QE72; do
  name="${WANT[$acc]}"
  out="$OUTDIR/${name}_${acc}.fasta"
  curl -fsS -A "wsdgat-mining/0.1" \
    "https://rest.uniprot.org/uniprotkb/${acc}.fasta" -o "$out"
  n=$(grep -v '^>' "$out" | tr -d '\n' | wc -c)
  echo "# $name ($acc): $n aa -> $out" >&2
  if [ "$n" -lt 400 ] || [ "$n" -gt 520 ]; then
    echo "error: $acc came back $n aa, which is not a WS/DGAT of this family." \
         "Stopping rather than folding the wrong thing." >&2
    exit 1
  fi
done
echo >&2
echo "# Paste each of these into ColabFold as a separate job." >&2
echo >&2
cat "$OUTDIR"/Ma1_A1TX06.fasta "$OUTDIR"/Ma2_A1U572.fasta \
    "$OUTDIR"/AtfA_Q8GGG1.fasta "$OUTDIR"/Ps1_Q1QE72.fasta
