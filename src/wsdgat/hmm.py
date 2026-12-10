"""Reading an HMM alignment: which reference positions are match states.

The residue table used to be read off one MAFFT alignment of every
representative at once. In that alignment a sequence's coordinate depends on
every other sequence in the file, so adding sequences moves the answer for
the ones already there, and the columns spread: Ma1 A360 and L363 are three
residues apart and their columns were 40.7 % and 82.7 % gap, which is the
alignment's expansion and not the proteins.

Aligning each sequence to a profile HMM on its own replaces that. The
profile's match states are the common coordinate, every sequence is aligned
alone, and nothing about one sequence depends on which others were in the
file.

What no standard tool does, and so what lives here: say whether a position
this project reports has a match state at all. A position that falls in an
insert state has no coordinate in the model, so the model cannot be used to
read it -- which is what decides WHICH HMM the pipeline uses, by coverage and
not by preference.

hmmbuild, hmmalign and esl-reformat do the alignment itself; see
scripts/hmm_alignment/run.sh.
"""
from __future__ import annotations

#: The two states a residue of an aligned sequence can be in. A2M spells them
#: by case: an upper-case letter is a match (or delete) column of the model, a
#: lower-case one is an insertion the model has no coordinate for.
MATCH = "match"
INSERT = "insert"

#: A2M's two gap characters: '-' is a deletion in a match column, '.' is the
#: padding of a column another sequence inserted. Neither is a residue.
GAPS = "-."


def read_a2m(path) -> dict[str, str]:
    """The rows of an A2M file, unaligned lengths and all.

    Deliberately not `mapping.read_alignment`: hmmalign's A2M output does not
    pad insert columns, so the rows have different lengths and are not an
    alignment. Each row is read on its own, which is the whole point of the
    format here.
    """
    rows: dict[str, str] = {}
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    rows[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name is not None:
                buf.append(line)
    if name is not None:
        rows[name] = "".join(buf)
    return rows


def residue_states(row: str) -> dict[int, str]:
    """Residue number (1-based, in the sequence's own numbering) -> state.

    The numbering is the protein's own: gaps are not counted, so the number
    is what a paper would cite, and it is never the column index.
    """
    states: dict[int, str] = {}
    n = 0
    for ch in row:
        if ch in GAPS:
            continue
        n += 1
        states[n] = MATCH if ch.isupper() else INSERT
    return states


def coverage(row: str, positions) -> list[tuple[int, str]]:
    """For each reference position, the state the model puts it in.

    A position past the end of the sequence is reported as such rather than
    silently missing, because a short reference is a different problem from
    an insert state and the two must not read alike.
    """
    states = residue_states(row)
    return [(p, states.get(p, "fuera_de_la_secuencia")) for p in positions]
