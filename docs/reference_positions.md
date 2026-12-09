# Posiciones de referencia con evidencia experimental publicada

Transcripción verificada contra el texto de los papers. **No hay análisis acá**:
ningún alineamiento, ningún modelo, ningún puntaje, ninguna posición que no
venga de una tabla de plásmidos o del cuerpo de un paper.

Numeración de **MaWSD1 / Ma1** (Maqu_0168, PDB **6CHJ**). El residuo WT sale del
nombre del mutante: `F11W` ⇒ el WT es Phe11.

Fuente principal: **Mancipe et al. 2022**, *Biochemistry* 61:922-932,
`10.1021/acs.biochem.2c00076` (`mancipe2022`), verificado el 2026-12-09 contra su
tabla de plásmidos —para saber qué se mutó realmente— y contra el cuerpo, para el
resultado de cada mutante.

## Las 22 posiciones de bolsillo

| pos | WT | bolsillo | mutantes | evidencia | fuente |
|---|---|---|---|---|---|
| L10 | Leu | alcohol | — | solo listado como tapizante, nunca mutado | mancipe2022 |
| F11 | Phe | alcohol | F11W | selectividad alterada | mancipe2022 |
| L14 | Leu | alcohol | L14V | selectividad alterada | mancipe2022 |
| M21 | Met | alcohol | M21L | selectividad alterada | mancipe2022 |
| G25 | Gly | acil-CoA | G25V | selectividad alterada | mancipe2022 |
| Q27 | Gln | acil-CoA | Q27F | selectividad alterada | mancipe2022 |
| T132 | Thr | acil-CoA | T132F | selectividad alterada | mancipe2022 |
| A144 | Ala | acil-CoA | A144F, A144I | selectividad alterada | mancipe2022 |
| A148 | Ala | acil-CoA | A148I | selectividad alterada | mancipe2022 |
| F292 | Phe | alcohol | F292M | selectividad alterada | mancipe2022 |
| L356 | Leu | alcohol | L356A, L356F, L356V | selectividad alterada | **barney2015** (ver §2) |
| A357 | Ala | alcohol (?) | A357V | **SIN cambio significativo** | mancipe2022 |
| A359 | Ala | alcohol | A359I | **SIN cambio significativo** | mancipe2022 |
| A360 | Ala | alcohol | A360F, A360I, A360V | selectividad alterada | mancipe2022 |
| L363 | Leu | alcohol | L363F | selectividad alterada | mancipe2022 |
| L364 | Leu | alcohol | L364F | **SIN cambio significativo** | mancipe2022 |
| F374 | Phe | alcohol | — | solo listado como tapizante, nunca mutado | mancipe2022 |
| V377 | Val | alcohol | V377L | selectividad alterada | mancipe2022 |
| I403 | Ile | alcohol | I403A, I403F, I403L | selectividad alterada | mancipe2022 |
| M405 | Met | alcohol | M405F, M405W | selectividad alterada | **barney2015** (ver §2) |
| L408 | Leu | alcohol | L408F | selectividad alterada | mancipe2022 |
| N411 | Asn | alcohol | N411V | **ENZIMA INACTIVA, no ensayable** | mancipe2022 |

## El motivo catalítico, bloque aparte

`HHxxxDG`, en numeración de Ma1: **H135, H136, D140, G141**. Va separado y **no**
cuenta como posición de bolsillo.

**D8 queda PENDIENTE DE VERIFICAR.** Mancipe lo menciona junto con D140 en un
contexto que no está verificado, así que **no** hay fila para D8 y no se inventa
una.

## Las cuatro categorías de evidencia, textuales

| categoría | qué dice el paper |
|---|---|
| **selectividad alterada** | el mutante cambió el perfil de sustrato |
| **SIN cambio significativo** | textual: *"Substitutions to A357, A359, and L364 selected in this study did not significantly alter substrate selectivity toward fatty [alcohols] … in comparison to other residues of the pocket (results not shown)"*. **"results not shown" ⇒ el dato NO es verificable contra nada.** |
| **enzima inactiva, no ensayable** | textual: *"Modification of N411 to a valine residue resulted in an inactive enzyme that could not be assayed."* **No se lee como ausencia de efecto sobre la especificidad.** |
| **solo listado como tapizante, nunca mutado** | aparecen únicamente en *"Additional residues lining this pocket include L10, F11, L14, M21, F292, A359, L363, L364, F374, V377, A403, L408, and N411"*. No hay mutante de L10 ni de F374 en la tabla de plásmidos ni en el cuerpo. |

---

# Las cuatro cosas registradas, no resueltas

## 1. A403 es un error de imprenta en Mancipe: el residuo es **Ile403**

La frase de residuos tapizantes dice "A403". Contra eso, tres evidencias del mismo
paper: la tabla de plásmidos dice **pWEMBa1-I403A, pWEMBa1-I403F y pWEMBa1-I403L**,
el cuerpo dice **I403** en todas sus menciones, y **6CHJ lleva ILE en 403 en las dos
cadenas**. El residuo es **isoleucina**. Queda registrado con su evidencia para que
nadie lo "corrija" al revés más adelante.

## 2. L356 y M405 **no son de Mancipe**, y su fuente **no existe en el repo**

La tabla de plásmidos de Mancipe los marca *"see reference 28"*. Esa referencia 28
es, verificada contra Crossref el 2026-12-09:

> **Barney BM; Ohlert JM; Timler JG; Lijewski AM** (2015). *Altering small and
> medium alcohol selectivity in the wax ester synthase.* Applied Microbiology and
> Biotechnology **99**:9675-9684. DOI **10.1007/s00253-015-6783-y**

**Es un TERCER paper de Barney**, distinto de los dos que `sources.csv` ya tiene
(`barney2012` = AEM 78:5734-5745, `barney2013` = AEM 79:396-399). Citar L356 o M405
como `mancipe2022` es incorrecto. **`sources.csv` necesita una entrada nueva**
—propuesta de `source_id`: `barney2015`— y hasta que exista, el `barney2015` de la
tabla de arriba **no resuelve contra `sources.csv`**. Eso no se arregla acá.

## 3. **M405A no existe en Mancipe**

Los únicos mutantes de la posición 405 son **M405F y M405W**, y son de
`barney2015`. El repo **sí tiene** una fila `M405A` en `mutations.csv` citando
`mancipe2022`, y un perfil digitalizado en `substrate_profiles.csv` que la cita.
**Eso está mal.** Queda **reportado y no borrado**: la fila de `mutations.csv` ya
lleva la discrepancia anotada en `notes` y necesita la figura para resolverse.

## 4. A357 está en Mancipe y **no** en el paper de Federico

Mancipe lo mutó (**pWEMBa1-A357V**, *"this study"*) y lo agrupa con A359 y L364 al
hablar de selectividad de alcoholes. La lista del paper de Federico —16 del alcohol
más 5 de acil-CoA— **no lo incluye**:

> L10, F11, L14, M21, F292, L356, A359, A360, L363, L364, F374, V377, I403, M405,
> L408, N411 / G25, Q27, T132, A144, A148

Son exactamente **las 22 de arriba menos A357**. La diferencia queda **marcada y sin
resolver**, y **A357 no se saca de la tabla**.

---

# La lista de diferencias contra lo que ya había en el repo

Comparado contra `data/characterized/mutations.csv` (41 filas),
`data/characterized/cavities.csv` (17 filas de Ma1, todas `bolsillo_alcohol`) y
`data/derived/key_positions.tsv` (22 posiciones de Ma1). **Ninguna se arregló.**

## Fuente mal atribuida (4)

| # | qué | el repo dice | esta tabla dice |
|---|---|---|---|
| D1 | L356A, L356F, L356V | `mancipe2022` | `barney2015` — y `barney2015` no existe en `sources.csv` |
| D2 | M405F, M405W | `mancipe2022` | `barney2015` — ídem |
| D3 | A360F, A360I, A360V | `barney2013` | `mancipe2022` |
| D4 | G25V | `petronikolou2018` (con `notes` que ya dice *"Also appears in mancipe2022"*) | `mancipe2022` |

D3 y D4 van en la dirección contraria a D1 y D2: ahí el repo cita el paper que lo
reportó primero y esta tabla cita Mancipe. **No se puede decidir sin ver qué paper
reclama cada plásmido**, y no se decide acá.

## Mutante que una tiene y la otra no (2)

| # | qué | detalle |
|---|---|---|
| D5 | **A144I** | está en esta tabla y **no** en `mutations.csv` |
| D6 | **A144V** | está en `mutations.csv` (fuente `petronikolou2018`) y **no** en esta tabla |

Las dos pueden ser ciertas a la vez si son de papers distintos — Petronikolou hizo
A144F y A144V, Mancipe hizo A144F y A144I — pero eso **no está verificado**, así que
quedan las dos anotadas.

## Mutante que el repo tiene y el paper no (1)

| # | qué | detalle |
|---|---|---|
| D7 | **M405A** | ver §3. En `mutations.csv` y en `substrate_profiles.csv`, citando `mancipe2022`; no está en el paper |

## Posición que falta en la tabla derivada (4)

| # | qué | detalle |
|---|---|---|
| D8 | **L10** y **F374** | están en `cavities.csv` como `cavidad_publicada_nunca_medida`, y **no** en `key_positions.tsv`, que se deriva de `mutations.csv` y por eso sólo ve posiciones mutadas |
| D9 | **H135** y **G141** | el bloque del motivo es H135, H136, D140, G141; **H135 y G141 no tienen fila en ninguna tabla curada** — sólo H136N y D140A, que son los que alguien mutó |

## Bolsillo distinto (1)

| # | qué | el repo dice | esta tabla dice |
|---|---|---|---|
| D10 | **N411** | `governs = sin_asignar`, porque ningún ensayo reportó sobre él (el mutante fue inactivo) | bolsillo `alcohol`, por la frase de residuos tapizantes |

Las dos afirmaciones son sobre cosas distintas —qué sustrato se ensayó contra qué
posición, y qué bolsillo tapiza según el texto— y por eso la diferencia se anota en
vez de resolverse.

## Cobertura de la tabla curada de cavidades (1)

| # | detalle |
|---|---|
| D11 | `cavities.csv` **no tiene bloque de acil-CoA para Ma1**: sus 17 filas son todas `bolsillo_alcohol`, y las cinco posiciones de acil-CoA (G25, Q27, T132, A144, A148) existen sólo en `mutations.csv` y en la columna `governs` de la tabla derivada |

## Lo que coincide

Las 14 filas restantes coinciden en posición, residuo WT, bolsillo y mutantes:
F11, L14, M21, Q27, T132, A148, F292, A357, A359, L363, L364, V377, I403, L408,
N411 (N411 sólo en el bolsillo, ver D10). **I403 ya estaba bien en el repo**, con
residuo `I` y la discrepancia de "A403" anotada — §1 lo confirma por un camino
independiente.
