#!/usr/bin/env python3
"""Write a readable sample of the pocket table, for reading and for git.

The whole table is 12,883 sequences x 26 positions and is not committed: an
aligned residue of a mined sequence is sequence data, which is why
`data/derived/hmm_manifest.tsv` records it by sha256 and nothing else. This
writes a sample small enough to read and to version, and it says on its face
that it is a sample, how big the whole table is and how to regenerate it.

    ./scripts/hmm_alignment/sample.py -o data/derived/pocket_sample.txt

Selection, and it is not a sample of convenience:

  - every characterized enzyme that is in the alignment, which is the control:
    for Ma1 itself the query residue must be the reference residue in all 26;
  - with --mined N, N mined sequences as well, one per taxonomic group of the
    provenance table and then alternating between sequences with all 26 read
    and sequences with a gap, so both states the table can be in are shown.

Standard library only, so it runs wherever the pipeline does.
"""
import argparse
import collections
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(HERE / "src"))

from wsdgat import curated  # noqa: E402

AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
       "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
       "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
       "Y": "Tyr", "V": "Val"}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--table", default="results/25_pocket_table.tsv",
                    help="the pocket table wsdgat pocket-table wrote")
    ap.add_argument("--alignment", default="results/24_hmmaln.fasta",
                    help="only for the order the sequences are taken in")
    ap.add_argument("--provenance", default="results/02_provenance.tsv")
    ap.add_argument("--data-dir", default="data/characterized")
    ap.add_argument("--mined", type=int, default=0,
                    help="how many mined sequences to include as well")
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()

    data = curated.load(args.data_dir)
    by_acc = data.enzyme_by_accession()

    order = []
    with open(args.alignment) as fh:
        for line in fh:
            if line.startswith(">"):
                order.append(line[1:].split()[0])

    prov = {r["accession"]: r for r in read_tsv(args.provenance)}

    def group(acc):
        parts = [p.strip() for p in prov[acc]["lineage"].split(",")]
        return parts[2] if len(parts) > 2 else "?"

    rows = collections.defaultdict(list)
    for r in read_tsv(args.table):
        rows[r["secuencia_id"]].append(r)
    total_seqs = len(rows)
    total_rows = sum(len(v) for v in rows.values())

    def n_read(acc):
        return sum(1 for r in rows[acc] if r["es_gap"] == "no")

    characterized = [a for a in order if a in by_acc]

    mined = []
    if args.mined:
        seen = set()
        for acc in order:
            if acc in by_acc:
                continue
            g = group(acc)
            if g not in seen:
                seen.add(g)
                mined.append(acc)
        rest = [a for a in order if a not in by_acc and a not in mined]
        full = [a for a in rest if n_read(a) == 26]
        gappy = [a for a in rest if n_read(a) < 26]
        i = j = 0
        while len(mined) < args.mined and (i < len(full) or j < len(gappy)):
            if i < len(full):
                mined.append(full[i])
                i += 1
            if len(mined) < args.mined and j < len(gappy):
                mined.append(gappy[j])
                j += 1
        mined = mined[:args.mined]

    picked = characterized + mined

    with open(args.output, "w") as out:
        w = out.write
        w("# MUESTRA del entregable: que lleva una secuencia en cada posicion\n")
        w("#   de Ma1 con evidencia bioquimica publicada.\n")
        w("#\n")
        w(f"# ESTO ES UNA MUESTRA, NO LA TABLA. La tabla completa tiene"
          f" {total_seqs:,} secuencias\n")
        w(f"#   x 26 posiciones = {total_rows:,} filas y no esta en git: su"
          " registro versionado\n")
        w("#   es su sha256 en data/derived/hmm_manifest.tsv.\n")
        w("#\n")
        w("# POR QUE ESTA MUESTRA SI SE COMMITEA. La regla 'never commit"
          " sequence data' prohibe\n")
        w("#   las tablas completas y cualquier volumen de secuencias"
          " minadas, no una muestra\n")
        w("#   documentada, chica y regenerable (ver data/derived/README.md y"
          " docs/method_rules.md):\n")
        w("#   el fin de la regla es el volumen y no duplicar datos primarios,"
          " no la confidencialidad,\n")
        w("#   y 26 residuos por secuencia con su accession al lado los puede"
          " recuperar\n")
        w("#   cualquiera de UniProt. Por eso cada bloque lleva su accession y"
          " el script que\n")
        w("#   lo reconstruye esta commiteado.\n")
        w("#\n")
        w("# Se regenera con:\n")
        w("#   ./scripts/hmm_alignment/run.sh results/   # alineamiento +"
          " tabla completa\n")
        w(f"#   ./scripts/hmm_alignment/sample.py --mined {len(mined)}"
          f" -o {args.output}\n")
        w("#\n")
        w(f"# Secuencias en esta muestra: {len(picked)}"
          f" ({len(characterized)} caracterizadas, {len(mined)} minadas).\n")
        w("#\n")
        w("# COMO SE ELIGIERON, y lo que no se pudo cubrir:\n")
        w(f"#   - Las caracterizadas: TODAS las que estan en el alineamiento"
          f" ({len(characterized)} de las\n")
        w("#     24 de data/characterized/enzymes.csv; rh1_rjostii y"
          " atf2_ropacus no tienen\n")
        w("#     accession de UniProt, asi que no estan en la descarga). Son"
          " el control: en\n")
        w("#     Ma1 (A1TX06) el residuo de la query tiene que ser el residuo"
          " de referencia\n")
        w("#     en las 26 posiciones.\n")
        if mined:
            w("#   - Las minadas: una por grupo taxonomico de la procedencia,"
              " y despues\n")
            w("#     alternando secuencias con las 26 leidas y secuencias con"
              " algun hueco, para\n")
            w("#     que la muestra muestre los dos estados en los que la"
              " tabla puede estar.\n")
        w("#   - NO se pudo cubrir genome_type ni bioma: las 14.930 entradas"
          " de la descarga\n")
        w("#     traen genome_type = unknown y biome vacio, porque UniProt no"
          " publica ese\n")
        w("#     metadato por entrada (docs/roadmap.md). La columna de"
          " procedencia existe y\n")
        w("#     esta lista; no hay con que llenarla desde esta fuente, asi"
          " que el eje\n")
        w("#     taxonomico es el unico que trae valores distintos.\n")
        w("#\n")
        w("# Columnas: posicion y residuo de Ma1 | bolsillo | residuo de la"
          " query | numero en\n")
        w("#   la query | evidencia publicada en esa posicion. Un \"-\" es un"
          " hueco del\n")
        w("#   alineamiento: eso es sin_dato, no un sitio vacio, y nunca es"
          " motivo para\n")
        w("#   descartar la secuencia ni la posicion.\n")
        w("\n")

        names = {e["enzyme_id"]: e for e in data.enzymes}
        for acc in picked:
            tag = by_acc.get(acc)
            label = ""
            if tag:
                e = names[tag]
                label = f"  CARACTERIZADA: {e['name']} ({e['organism']})"
            w(f"# {acc}  ({n_read(acc)} de 26 leidas){label}\n")
            w(f"#   {prov[acc]['organism']}  [{group(acc)}]\n")
            for r in rows[acc]:
                gap = r["es_gap"] != "no"
                res = "-" if gap else r["residuo_secuencia"]
                num = "-" if gap else r["numero_en_secuencia"]
                ref = AA3.get(r["residuo_ma1"], r["residuo_ma1"])
                w(f"  Ma1 {ref + r['posicion_ma1']:<8} {r['bolsillo']:<14}"
                  f" {res:<2} {num:<5} {r['evidencia']}\n")
            w("\n")

    print(f"{len(picked)} sequences -> {args.output}"
          f" ({len(characterized)} characterized, {len(mined)} mined)")


if __name__ == "__main__":
    main()
