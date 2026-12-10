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

#: A position a PAPER singled out from a computational conservation
#: analysis, which nobody has mutated or assayed. Galvan et al.'s ten rvET
#: positions are these: they come from comparing real-value Evolutionary
#: Trace scores between a structural alignment of bifunctional enzymes and
#: one of WS enzymes, with that work's own criterion of at least a 2.5-fold
#: difference. It is the exact parallel of PUBLISHED_CAVITY and carries the
#: same two obligations -- it MUST cite a source_id, because the analysis is
#: somebody else's and not this pipeline's, and it carries effect
#: "ninguno", because a conservation score is not an activity measurement.
#: It is NOT STRUCTURAL_CANDIDATE: that value is reserved for what this
#: pipeline proposes, and validate_candidates refuses to let one cite a
#: paper. And it is NOT MEASURED, which would claim an assay that nobody
#: ran.
PUBLISHED_CONSERVATION = "conservacion_publicada_nunca_medida"

EVIDENCE = frozenset({MEASURED, STRUCTURAL_CANDIDATE, PUBLISHED_CAVITY,
                      PUBLISHED_CONSERVATION})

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
        if evidence == PUBLISHED_CONSERVATION:
            # Same two obligations as a published cavity, for the same
            # reasons: the analysis is somebody else's, and a conservation
            # score is not an activity measurement.
            if not r.get("source_id", "").strip():
                problems.append(
                    f"{where}: is marked {PUBLISHED_CONSERVATION} and cites "
                    f"no source_id. A published conservation analysis has a "
                    f"paper behind it; with none it is this pipeline's own "
                    f"candidate and belongs under {STRUCTURAL_CANDIDATE}")
            if effect != "ninguno":
                problems.append(
                    f"{where}: is marked {PUBLISHED_CONSERVATION} and "
                    f"carries effect {effect!r}. A conservation score is not "
                    f"an activity measurement: nobody mutated this position")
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


# ------------------------------------- the reference positions, from the doc

#: The three-letter names, for reading the verified table's `WT` column.
THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}

#: What `docs/reference_positions.md` is allowed to say in its evidence
#: column. These are the paper's own four categories, transcribed; a fifth
#: value appearing here means somebody wrote a category that was never
#: verified, so the parser refuses it instead of passing it through.
EVIDENCE_CATEGORIES = (
    "selectividad alterada",
    "SIN cambio significativo",
    "ENZIMA INACTIVA, no ensayable",
    "solo listado como tapizante, nunca mutado",
    # The motif's four, added 2026-12-10. They are a different kind of
    # statement -- about catalysis, not about selectivity -- and two of them
    # were measured in ANOTHER enzyme, so the category says so on its face:
    # the deliverable carries `evidencia` and `fuentes` and nothing else, so
    # if the enzyme is not in the category it is nowhere.
    "actividad reducida, medida en Ma1",
    "actividad reducida, medida en Ma2 y en AbWSD1, no en Ma1",
    "SIN cambio significativo, medido en AbWSD1, no en Ma1",
)

#: The categories whose measurement is not Ma1's. A row carrying one of
#: these says which enzyme it was measured in, because nothing downstream
#: would otherwise: the deliverable has no column for the enzyme.
MEASURED_IN_ANOTHER_ENZYME = (
    "actividad reducida, medida en Ma2 y en AbWSD1, no en Ma1",
    "SIN cambio significativo, medido en AbWSD1, no en Ma1",
)

#: The catalytic motif of Ma1. It is NOT a pocket -- it is read apart and
#: never counted as a specificity position -- but since 2026-12-10 its four
#: rows DO carry an evidence category and a source list, because all four
#: have published evidence: H136 and D140 measured in Ma1
#: (`petronikolou2018`), H135 in Ma2 and in AbWSD1 (`villa2014`,
#: `stoveken2009`) and G141 in AbWSD1 (`stoveken2009`). An empty cell there
#: said implicitly that nobody ever measured the catalytic histidine, which
#: is false, and that is a worse claim than any of these.
MOTIF_BLOCK = "motivo HHxxxDG"


def _doc_path():
    from pathlib import Path
    return (Path(__file__).resolve().parents[2] / "docs"
            / "reference_positions.md")


def reference_positions(path=None) -> list[dict]:
    """The reference positions of Ma1, read off the verified table.

    `docs/reference_positions.md` is the single place those positions live,
    transcribed from the text of the papers and carrying their provenance, so
    this reads that file rather than keeping a second copy that could drift
    from it. Nothing here interprets: the evidence category and the source
    list are the document's own strings, and the motif block comes back with
    both empty because the document gives it neither.

    Raises if the table is not the shape it was verified in -- 22 pocket rows
    and a motif of four -- because a silently short table would turn into a
    silently short deliverable. The motif's four rows are read from their own
    table and cross-checked against the prose block that names them, so the
    two places cannot drift apart.
    """
    import re
    text = (path or _doc_path()).read_text() if hasattr(
        path or _doc_path(), "read_text") else open(
            path or _doc_path()).read()
    rows = []
    for line in text.splitlines():
        if not line.startswith("| "):
            continue
        # The document is written for a person, so its cells carry markdown
        # emphasis. It is stripped here and nowhere else: the words are the
        # data, the asterisks are typography.
        cells = [c.strip().replace("**", "").strip()
                 for c in line.strip("|").split("|")]
        if len(cells) != 6 or cells[1] not in THREE_TO_ONE:
            continue
        label, wt, pocket_, mutants, evidence, sources = cells
        if evidence not in EVIDENCE_CATEGORIES:
            raise ValueError(
                f"{label}: {evidence!r} is not one of the four verified "
                f"evidence categories; the deliverable will not pass through "
                f"a category nobody checked")
        rows.append({
            "label": label,
            "position": int(label[1:]),
            "residue_ma1": wt,
            "one_letter": THREE_TO_ONE[wt],
            "pocket": pocket_,
            "mutants": mutants,
            "evidence": evidence,
            # The source column of that table is prose for a reader ("barney2013
            # + barney2015", "**barney2015** (ver §2a)"); the ids are what
            # travels, as a list, the same shape curated.cited_sources() gives.
            "sources": sorted(set(re.findall(r"[a-z]+\d{4}", sources))),
            # The motif is read apart and is never a specificity position, so
            # the role comes off the pocket cell and not off a position range.
            "role": "motivo" if pocket_ == MOTIF_BLOCK else "bolsillo",
        })
    pocket_rows = [r for r in rows if r["role"] == "bolsillo"]
    motif_rows = [r for r in rows if r["role"] == "motivo"]
    if len(pocket_rows) != 22:
        raise ValueError(f"the verified table has {len(pocket_rows)} pocket "
                         f"rows, not the 22 it was checked in")

    # The prose block that names the motif is kept as a cross-check: the four
    # rows have to be exactly the four positions it states, so the table and
    # the sentence cannot say different things.
    m = re.search(r"\*\*(H\d+), (H\d+), (D\d+), (G\d+)\*\*", text)
    if not m:
        raise ValueError("the motif block of the verified table is missing")
    if [r["label"] for r in motif_rows] != list(m.groups()):
        raise ValueError(
            f"the motif table has {[r['label'] for r in motif_rows]} and the "
            f"block that names the motif has {list(m.groups())}; the two "
            f"places disagree")
    for r in motif_rows:
        # Not one of the four may be silent. An empty evidence cell on the
        # catalytic histidine would say that nobody ever measured it.
        if not r["evidence"] or not r["sources"]:
            raise ValueError(
                f"{r['label']} of the motif carries evidence "
                f"{r['evidence']!r} and sources {r['sources']}; all four "
                f"motif positions have published evidence and an empty cell "
                f"there claims nobody measured them")
    rows.sort(key=lambda d: d["position"])
    return rows
