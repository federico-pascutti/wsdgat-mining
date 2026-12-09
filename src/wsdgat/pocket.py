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

#: A cavity-lining residue that a PAPER proposed from a structure and that
#: nobody mutated: vollheyde2022's cavity C4 is twenty of these, two of which
#: were later mutated and so are measured instead. It needs a value of its
#: own because it is neither ours nor a measurement: unlike a candidate this
#: pipeline proposes it MUST cite the source that proposed it, and unlike a
#: measured position it carries no effect.
PUBLISHED_CAVITY = "cavidad_publicada_nunca_medida"

EVIDENCE = frozenset({MEASURED, STRUCTURAL_CANDIDATE, PUBLISHED_CAVITY})

#: A position somebody mutated and assayed, where the assay came back with
#: NO significant change. A measured negative is not the same thing as an
#: unassayed position, and it is not the same thing as a position with no
#: number: mancipe2022 reports that substitutions at A357, A359 and L364 did
#: not significantly alter selectivity toward fatty alcohols, which is
#: evidence about those positions. Filing it as `solo_posicion_mutada` would
#: lose the result, and filing it as `ninguno` would claim nobody looked.
NO_CHANGE = "sin_cambio_significativo"

#: The mutant was made, and then no specificity could be measured because
#: the enzyme was dead. mancipe2022's N411V "resulted in an inactive enzyme
#: that could not be assayed". This must NEVER be read as an absence of
#: effect on specificity -- the same rule as `nd` in enzymes.csv, in another
#: place: a measurement that could not be taken is not a measured zero.
NOT_ASSAYABLE = "no_ensayable_enzima_inactiva"

#: The effect vocabulary of `key-positions`. A structural candidate may only
#: ever carry `ninguno`.
EFFECTS = frozenset({"cuantificado", "solo_posicion_mutada", "ninguno",
                     NO_CHANGE, NOT_ASSAYABLE})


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
        if evidence == PUBLISHED_CAVITY:
            # The mirror image of the rule below. A cavity a paper published
            # is not ours, so it MUST say whose it is; and lining a cavity in
            # a crystal is still not an activity measurement.
            if not r.get("source_id", "").strip():
                problems.append(
                    f"{where}: is marked {PUBLISHED_CAVITY} and cites no "
                    f"source_id. A published cavity has a paper behind it; "
                    f"with none it is this pipeline's own candidate and "
                    f"belongs under {STRUCTURAL_CANDIDATE}")
            if effect != "ninguno":
                problems.append(
                    f"{where}: is marked {PUBLISHED_CAVITY} and carries "
                    f"effect {effect!r}. Lining a cavity in a crystal is not "
                    f"an activity measurement. If somebody mutated it the row "
                    f"is {MEASURED} and the number lives in mutations.csv")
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
