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

## One batch of four predictions, not one

The same Colab session produces everything two separate questions need:

| | ratio C12/C16 | why it is in the batch |
|---|---|---|
| **Ma1** A1TX06 | 54.9 | **the positive control**: 6CHJ is the answer it has to reproduce |
| **Ma2** A1U572 | 20.7 | the transfer test |
| **AtfA** Q8GGG1 | 10.5 | the transfer test |
| **Ps1** Q1QE72 | 10.4 | the transfer test |

The ratios are Barney 2012's, palmitoyl-CoA against dodecanol over
hexadecanol. Rh1 of *R. jostii* is that paper's fifth enzyme and has no
UniProt accession, so it is not here. Ma1 is folded even though 6CHJ exists,
because a prediction that cannot reproduce a known structure says nothing
about the other three.

## Running it

**1. Get the four sequences.**

```bash
./make_input.sh            # writes four FASTA files and prints them
```

**2. Fold them in Colab**, as four jobs in one session. Open the ColabFold
notebook —
<https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb>
— paste each sequence into `query_sequence`, name the jobs `ma1_control`,
`ma2`, `atfa`, `ps1`, leave `template_mode` at **`none`**, and run all cells.

`template_mode: none` is the point of the control. With templates on,
ColabFold can find 6CHJ itself and copy the coordinates the control is meant
to predict, and the answer would be circular. The same reason is why the
homology-modelling route cannot give this control at all: for Ma1 the
template *is* the answer.

**3. Measure.** Download each `*_relaxed_rank_001_*.pdb` (or
`*_unrelaxed_rank_001_*.pdb`).

The control, which has to pass before the other three mean anything:

```bash
python superpose.py ma1_control_relaxed_rank_001_*.pdb -o control.tsv
```

### The second positive control: predicted AtfA against 7NXG

7NXG **is** AtfA solved, so the prediction of AtfA has an answer to reproduce
just as Ma1 does, and it is the harder test: 7NXG is the **closed**
conformation, with myristic acid bound.

```bash
python superpose.py --other atfa_relaxed_rank_001_*.pdb --name AtfA \
    --reference 7nxg.cif --chain A -o atfa_vs_7nxg.tsv
```

**The extra question, and it is a result in itself: does the prediction come
back closed or open?** ColabFold runs with `template_mode: none`, so it has
neither structure to copy. If it returns the **open** conformation — Ma1's —
while the right answer for AtfA is the closed one, then there is
**conformational bias in this family**, and that bounds every prediction of a
candidate: an open-form model of a sequence nobody has crystallised cannot
then be read as evidence that the sequence's pocket is open.

The helix to look at is **α10 of AtfA / α9 of Ma1**, the one vollheyde2022
reports moving inward on substrate binding. The measurement is the deviation
of that helix after superposing on each reference in turn: closer to 7NXG
means closed, closer to 6CHJ means open. **Report both numbers**, never the
better one.

One caveat that has to travel with the answer: in 7NXG that helix is in
**van der Waals contact with the crystallographic symmetry mate** — A360's
site at 3.03 Å, L356 at 3.81 Å, L363 at 4.05 Å, and at L356 the nearest mate
residue is **F−2, an expression tag**. So "closed" in 7NXG is not purely a
substrate-induced state, and a prediction of an isolated monomer is not
obliged to reproduce a packing effect.

Then, for each of the other three, which residue falls nearest each Ma1 site
**in space**:

```bash
conda install -c bioconda usalign      # 1.5 MB, needed for this step only
python superpose.py --other atfa_relaxed_rank_001_*.pdb --name AtfA -o atfa.tsv
python superpose.py --other ma2_relaxed_rank_001_*.pdb  --name Ma2  -o ma2.tsv
python superpose.py --other ps1_relaxed_rank_001_*.pdb  --name Ps1  -o ps1.tsv
```

6CHJ is downloaded on first use. Everything but the US-align step is stdlib
only, so it runs in Colab, in this repository's environment, or anywhere with
Python 3.

## Why `--other` does not use the sequence alignment

The question is which residue of another protein occupies the same *physical
place* as a reference position of Ma1. A sequence alignment cannot answer it:
a pocket is defined by spatial proximity and the residues lining it come from
parts of the chain far apart, so "AtfA has M where Ma1 has F292" is a
statement about a column, not about the fold. And **whether the alignment is
right at these positions is exactly what is being tested**, so taking the
correspondence from it would be circular.

So the superposition comes from **US-align**, which aligns two structures
without needing them to be the same protein, and which is what the field
cites for this. If it is not installed the script **stops**: without a
structural superposition there is no spatial answer, and an approximation
here would be worse than no answer. Reimplementing a structural aligner in
Python is forbidden in this repository and would be worse than the tool.

What the script then does is what no tool does: for each Ma1 reference
position it finds the nearest residue of the other protein by side-chain
centroid, reports the distance, the **second** nearest, and the pLDDT, and
compares the answer against `alignment_residues_barney2012.tsv` — what the
sequence alignment says for that protein and position — flagging every
disagreement. **Where they disagree, the alignment cannot be used to compare
that position between proteins.** The second-nearest distance is reported
because two residues within 0.5 Å of each other mean the site is not assigned
to either, and saying which would be a coin toss.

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

## There is no threshold in angstrom, and there is no floor at all

A pass/fail cutoff in angstrom would be a number with no derivation, and
this repository does not accept one of those. The script measures a floor
from the data instead — **6CHJ holds two copies of the protein**, chains A
and B:

```bash
python superpose.py --baseline
```

Measured on 2026-12-08:

| | A against B |
|---|---|
| global RMSD, all shared CA | 0.52 Å over 394 CA |
| the thirteen, CA | median **0.20 Å**, worst 0.82 Å (L14) |
| the thirteen, side-chain centroid | median 0.27 Å, worst 0.61 Å (L14) |

⚠️ Chain A against chain B is NOT a noise floor, and treating it as one was wrong

**Retracted on 2026-12-08.** This file used to say that superposing the two
chains of 6CHJ measures the reproducibility of the method, and that the
0.20 Å it gives is a floor a prediction is judged against. That is false,
and it was a trap: it would have made a correct AlphaFold model look like a
failure.

Two reasons, and the second is the one that matters.

**They are not independent replicates.** Same unit cell, same diffraction
data, same refinement, and often non-crystallographic symmetry restraints
that force them to resemble each other. So whatever they agree on is a floor
of the floor, not the reproducibility of an experiment.

**And they are not two measurements of the same thing at all.**
petronikolou2018 reports that in ONE of the two chains there is unassigned
electron density adjacent to **His136**, the catalytic histidine. They tested
glycerol, MES and PEG; none fits. They suspect a co-purified ligand. So the
two chains differ in a way that is chemically meaningful: same protein, same
crystal, same refinement, and **the only variable is that density**. That
makes the comparison the cleanest measurement available here of a ligand's
effect on the pocket — the opposite of a noise floor.

**Which chain it is has not been established.** pubs.acs.org serves 403 to an
automated client, the RCSB entry does not mention the density, and no source
that could be read says. Until it is known, an A-against-B difference cannot
be interpreted, because which side holds the ligand is unknown. What the file
does say: A resolves 396 residues and B resolves 411, and the only
heteroatoms are 6 chlorides and 39 waters, none of them modelled as the
suspected ligand.

**So there is no pass mark here.** A good AlphaFold model lands around 1 Å on
CA and worse on side chains, far above 0.20 Å, and that is **correct, not a
failure**. The PDB holds exactly one Ma1 entry, so no independent second
crystal exists to give a real floor.

**Every number reported from 6CHJ says which chain it came from.** That is
why `data/derived/structural_matrix.tsv` has 44 rows for 22 positions: one
per position per chain, never averaged.

## What the crystal does not say either

6CHJ leaves **169-189, 217-224 and 296-307 unresolved**, 42 residues of 455,
and 296-307 sits right beside F292. All thirteen pocket positions *are*
resolved, with complete side chains, so the control is measurable at every
one of them — but the crystal is silent near the pocket too, and a model's
deviation cannot be measured where there is nothing to measure it against.
