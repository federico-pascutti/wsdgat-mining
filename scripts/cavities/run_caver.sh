#!/usr/bin/env bash
# Runs CAVER 3.0.3 on one chain of one structure and reports what it found.
#
# This reproduces vollheyde2022's protocol. The control was written BEFORE the
# run, in docs/roadmap.md, and it is theirs: FOUR cavities in Ma1 and THREE in
# AtfA. If those come out, the protocol is reproducible and nothing had to be
# invented. If they do not, that gets said and NO parameter is adjusted until
# they do -- moving a published number until the output matches is fitting the
# method to the answer, and the number would stop being theirs without
# stopping being cited as theirs.
#
# Two further questions that are also pre-registered:
#   - does the cavity next to His136 DIFFER between 6CHJ chains A and B?
#     petronikolou2018 reports unassigned electron density there in one of the
#     two chains and never names it. A difference is consistent with that
#     density, and that is enough: no ligand needs identifying and no density
#     map needs downloading.
#   - on 7NXG, the monomer is not the whole story. Four pocket sites are in
#     van der Waals contact with the crystallographic symmetry mate (A360 at
#     3.03 A, L356 3.81, L363 4.05, L14 4.43), and at L356 the nearest
#     neighbouring residue is an EXPRESSION TAG. So CAVER runs on the dimer
#     too and the two are compared. vollheyde2022 ran it per chain, so this
#     is not settled in the published paper.
#
# CAVER is NOT in conda. The command-line package is
#   https://www.caver.cz/fil/download/caver30/303/caver_3.0.3.zip   (33 MB)
# and it is version 3.0.3, the same one vollheyde2022 used through the PyMOL
# plugin, which wraps this same caver.jar. So no plugin and no GUI is needed,
# which is what lets this run from a script at all.
set -euo pipefail

CAVER_HOME="${CAVER_HOME:?set CAVER_HOME to the caver_3.0.3/caver directory}"
CONFIG="${1:?usage: run_caver.sh config_6chj_A.txt input_dir output_dir}"
PDB_DIR="${2:?}"
OUT_DIR="${3:?}"

# -Xmx6000m is vollheyde2022's "maximum Java heap size 6000". It is a JVM
# flag, not a CAVER setting: it decides whether the run finishes, never what
# it finds. So it belongs here as a run resource and NOT in parameters.csv as
# a criterion. The machine has 7.43 GB of RAM in one DIMM, so 6000m is most
# of it; if the run is killed, that is the reason, and the fix is the second
# memory module, not a smaller pocket.
java -Xmx6000m -cp "$CAVER_HOME/lib" -jar "$CAVER_HOME/caver.jar" \
     -home "$CAVER_HOME" -pdb "$PDB_DIR" -conf "$CONFIG" -out "$OUT_DIR"

echo
echo "CAVER finished. What to read, and what NOT to:"
echo "  $OUT_DIR/analysis/tunnel_characteristics.csv   one row per tunnel per snapshot"
echo "  $OUT_DIR/analysis/summary.txt                  the cavity count: the control"
echo "  $OUT_DIR/analysis/residues.txt                 which residues line each one"
echo
echo "The count is the control. Do not read a topology, a ranking or a"
echo "druggability score off this: CAVER reports tunnels and their geometry,"
echo "and nothing here says which cavity binds which substrate."
