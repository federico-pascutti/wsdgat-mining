#!/usr/bin/env python3
"""A committed record of the predicted models, which live outside git.

WHY THIS FILE EXISTS. The ColabFold results are 66 MB and they sit under
`results/`, which `.gitignore` excludes -- and that is deliberate, because a
PDB carries the protein's sequence and this repository never commits
sequence data. But then the models everything downstream is built on are not
versioned, and in six months there would be no way to tell whether the file
on disk is the file the numbers came from.

So: a sha256 per file the pipeline reads, plus the two config.json verbatim.
A hash is not sequence data, which is what makes this committable. The
query sequences themselves are hashed and NOT written out, and their
identity was established another way: both were compared character by
character against UniProt (A1TX06 455 aa, Q8GGG1 458 aa) and both matched
exactly, so the folders are not trusted to their names.

Usage:
    python manifest.py --models results/models --out data/derived
"""

import argparse
import hashlib
import json
from pathlib import Path

#: What each kind of file is for, so the manifest says why it is listed and
#: not only that it exists. Order matters: first match wins.
ROLES = (
    ("_relaxed_rank_", "relaxed model; hydrogens added by the relaxation and "
                       "removed afterwards, in that order"),
    ("_unrelaxed_rank_", "unrelaxed model; no hydrogens at all"),
    ("_scores_rank_", "per-residue pLDDT and PAE for that model"),
    ("config.json", "every setting of the run"),
    ("_predicted_aligned_error", "PAE matrix"),
    ("log.txt", "the run log, which is where the per-model pLDDT and the "
                "recycle count are stated"),
    (".csv", "the query sequence; hashed, never copied out"),
    (".done.txt", "ColabFold's completion marker"),
)


def role_of(name):
    for key, role in ROLES:
        if key in name:
            return role
    return ""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", default="results/models")
    ap.add_argument("--out", default="data/derived")
    args = ap.parse_args()

    root = Path(args.models)
    out = Path(args.out)
    rows, configs = [], {}
    for protein_dir in sorted(root.iterdir()):
        if not protein_dir.is_dir():
            continue
        protein = protein_dir.name
        for run_dir in sorted(protein_dir.iterdir()):
            if not run_dir.is_dir():
                continue
            for path in sorted(run_dir.iterdir()):
                if not path.is_file():
                    continue
                role = role_of(path.name)
                if not role:
                    continue  # pictures and the MSA: nothing reads them
                rows.append({
                    "protein": protein,
                    "run": run_dir.name,
                    # The file name is NOT normalised: it states the rank and
                    # which of the five models won, and that has to be on the
                    # record. A different model won in each protein.
                    "file": path.name,
                    "bytes": path.stat().st_size,
                    "sha256": sha256(path),
                    "role": role,
                })
            cfg = run_dir / "config.json"
            if cfg.exists():
                configs[protein] = json.loads(cfg.read_text())

    manifest = out / "models_manifest.tsv"
    with open(manifest, "w", newline="") as fh:
        import csv as _csv
        w = _csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # The configs verbatim, and a line that says whether they agree. The
    # user's instruction was that every sequence gets IDENTICAL parameters,
    # so whether they do is a fact worth asserting in the file itself rather
    # than in a sentence somewhere else.
    identical = len({json.dumps(c, sort_keys=True) for c in configs.values()}) == 1
    (out / "models_config.json").write_text(json.dumps({
        "identical_across_proteins": identical,
        "configs": configs,
    }, indent=1, sort_keys=True) + "\n")

    print(f"{manifest}: {len(rows)} files over {len(configs)} proteins")
    print(f"{out / 'models_config.json'}: configs identical across "
          f"proteins: {identical}")


if __name__ == "__main__":
    main()
