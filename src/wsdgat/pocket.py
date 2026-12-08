"""The pocket map: what lines the cavity, crossed with what varies.

This module holds the part of the pocket map that must never be allowed to
blur, which is the difference between a position somebody measured in a
laboratory and a position this pipeline proposed by looking at a structure.

**A position derived from a structure has no measured effect.** It is a
hypothesis for stage 4 and not evidence, so it carries
`evidence = candidata_estructural_nunca_medida` and `effect = ninguno`, and
`validate_candidates` refuses any row that says otherwise. The point is not
tidiness: in six months the table has to be unmisreadable by somebody who
was not here, and a structural candidate that has drifted into looking
quantified would be an invented measurement.

The geometric half -- which residues line the cavity -- is deliberately not
implemented here yet. It waits on the 6CHJ positive control
(`scripts/control_6chj/`), because a cavity read off a structure nobody has
checked is a number with no standing. 6CHJ holds no ligand and no analogue,
only six chlorides and thirty-nine waters, so the cavity has to be detected
rather than read off a bound molecule; fpocket is in `environment.yml` for
that, and the plan is in `docs/roadmap.md`.
"""

from __future__ import annotations

#: A position whose effect somebody measured, in a paper this repository
#: cites. The effect and its magnitude come from `mutations.csv` or
#: `substrate_profiles.csv`.
MEASURED = "medida_en_laboratorio"

#: A position this pipeline proposed because it lines the cavity and varies
#: in the family. Nobody has mutated it. It is a hypothesis to assay.
STRUCTURAL_CANDIDATE = "candidata_estructural_nunca_medida"

EVIDENCE = frozenset({MEASURED, STRUCTURAL_CANDIDATE})

#: The effect vocabulary of `key-positions`. A structural candidate may only
#: ever carry `ninguno`.
EFFECTS = frozenset({"cuantificado", "solo_posicion_mutada", "ninguno"})


def validate_candidates(rows) -> list[str]:
    """Problems with a pocket-candidate table; empty means it is consistent.

    The rule this exists to enforce: a structural candidate is never
    quantified and never even a mutated position, because nobody mutated
    it. Anything else would be presenting a hypothesis as a measurement.
    """
    problems: list[str] = []
    for i, r in enumerate(rows, start=1):
        where = f"row {i} ({r.get('position', '?')})"
        evidence = r.get("evidence", "")
        if evidence not in EVIDENCE:
            problems.append(f"{where}: evidence is {evidence!r}, not one of "
                            f"{sorted(EVIDENCE)}")
            continue
        effect = r.get("effect", "")
        if effect not in EFFECTS:
            problems.append(f"{where}: effect is {effect!r}, not one of "
                            f"{sorted(EFFECTS)}")
            continue
        if evidence == STRUCTURAL_CANDIDATE:
            if effect != "ninguno":
                problems.append(
                    f"{where}: a structural candidate carries effect "
                    f"{effect!r}. Nobody measured it; a position derived from "
                    f"a structure has no measured effect, and saying it does "
                    f"invents a measurement")
            if r.get("effect_detail", "").strip():
                problems.append(
                    f"{where}: a structural candidate has effect_detail "
                    f"{r['effect_detail']!r}; there is no measurement to detail")
            if r.get("source_id", "").strip():
                problems.append(
                    f"{where}: a structural candidate cites source "
                    f"{r['source_id']!r}; no paper reports it, this pipeline "
                    f"proposed it")
    return problems
