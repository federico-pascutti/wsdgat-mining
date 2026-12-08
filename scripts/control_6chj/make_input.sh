#!/usr/bin/env bash
# Writes the Ma1 sequence as FASTA, ready to paste into ColabFold.
#
# The FASTA is not committed: "Never commit sequence data. No FASTA" is a
# rule of this repository, and one reference sequence is not an exception
# worth making. It is fetched from UniProt instead, which is also how the
# pipeline gets it, so there is one source and no second copy to drift.
set -euo pipefail
ACC=A1TX06   # Ma1, Maqu_0168, Marinobacter aquaeolei VT8; 6CHJ is this protein
OUT="${1:-ma1.fasta}"
curl -fsS -A "wsdgat-mining/0.1" "https://rest.uniprot.org/uniprotkb/${ACC}.fasta" -o "$OUT"
n=$(grep -v '^>' "$OUT" | tr -d '\n' | wc -c)
echo "wrote $OUT: $n aa" >&2
if [ "$n" -ne 455 ]; then
  echo "error: expected 455 aa for $ACC, got $n. Stopping rather than folding the wrong thing." >&2
  exit 1
fi
cat "$OUT"
