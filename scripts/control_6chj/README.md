# Positive control: is the predicted pocket where the crystal has it?

Before any candidate is modelled, one question has to be answered: **does a
structure predicted from sequence put the pocket residues where the crystal
has them?** The global RMSD does not answer it. A model can fit well overall
and have the pocket wrong, and the pocket is the whole point — the thirteen
positions in `data/derived/key_positions.tsv` are what a specificity claim
would rest on.

So this control predicts **Ma1 from its sequence as if 6CHJ did not exist**,
superposes the model on 6CHJ, and measures the deviation of each of the
thirteen pocket positions one by one.

**If the thirteen do not land where they belong, no prediction for any
candidate is trustworthy, and that has to be said before going on.**

## It needs one prediction, not twelve thousand

Which is why it runs on free Google Colab and nothing is installed here. The
machine this repository lives on has a GTX 1650 with 4 GB of VRAM behind
WSL1, which has no GPU passthrough at all; see `docs/roadmap.md`.

## Running it

**1. Get the sequence.**

```bash
./make_input.sh            # writes ma1.fasta and prints it
```

**2. Fold it in Colab.** Open the ColabFold notebook —
<https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb>
— paste the sequence into `query_sequence`, set `jobname` to `ma1_control`,
leave `template_mode` at **`none`**, and run all cells.

`template_mode: none` is the point of the control. With templates on,
ColabFold can find 6CHJ itself and copy the coordinates the control is meant
to predict, and the answer would be circular. The same reason is why the
homology-modelling route cannot give this control at all: for Ma1 the
template *is* the answer.

**3. Measure.** Download the `*_relaxed_rank_001_*.pdb` (or
`*_unrelaxed_rank_001_*.pdb`) and run:

```bash
python superpose.py ma1_control_relaxed_rank_001_*.pdb -o control.tsv
```

It downloads 6CHJ on first use. Stdlib only, so it runs in Colab, in this
repository's environment, or anywhere with Python 3.

## What it reports, and what it refuses to report

- **The global RMSD, twice**: fitted on every shared CA, and fitted on the
  core *excluding* the thirteen. The second is the honest one for the
  pocket; fitting through the pocket absorbs part of the pocket's own error
  into the rotation. Pocket deviations are measured off that second fit.
- **Per position**: the CA deviation, the side-chain centroid deviation, and
  the confidence. The side chain matters as much as the CA, because a
  backbone can be right while the rotamer points the wrong way, and it is the
  side chain that lines the pocket.
- **The confidence travels pegged to every residue, always** — pLDDT from
  the model's B-factor column. A region the family is mostly silent about is
  a variable loop, which is where AlphaFold is least confident, so the
  method is least reliable exactly where it is being run. **A residue
  reported without its confidence beside it would be swapping missing data
  for confidently wrong data**, so the script marks such a row `usable=no`
  rather than printing the number alone.
- It **stops** if the two structures disagree on the residue at any shared
  position, because then the numbering does not line up and no deviation
  measured would mean anything.

## There is no threshold in angstrom, and there is a floor

A pass/fail cutoff in angstrom would be a number with no derivation, and
this repository does not accept one of those. The script measures the floor
from the data instead: **6CHJ holds two copies of the protein**, chains A and
B, so the A-against-B deviation at the same positions is what the experiment
reproduces for the same protein under the same conditions.

```bash
python superpose.py --baseline
```

Measured on 2026-12-08:

| | A against B |
|---|---|
| global RMSD, all shared CA | 0.52 Å over 394 CA |
| the thirteen, CA | median **0.20 Å**, worst 0.82 Å (L14) |
| the thirteen, side-chain centroid | median 0.27 Å, worst 0.61 Å (L14) |

So a prediction deviating by a few tenths of an angstrom at these positions
is as close as the crystal is to itself. One deviating by several angstrom is
not, whatever the global RMSD says. The comparison is reported; the verdict
is a person's.

In `--baseline` the confidence column is the crystal's **B-factor**, not a
pLDDT. They are different quantities and the header says which one it is.

## What the crystal does not say either

6CHJ leaves **169-189, 217-224 and 296-307 unresolved**, 42 residues of 455,
and 296-307 sits right beside F292. All thirteen pocket positions *are*
resolved, with complete side chains, so the control is measurable at every
one of them — but the crystal is silent near the pocket too, and a model's
deviation cannot be measured where there is nothing to measure it against.
