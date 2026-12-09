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
| L356 | Leu | alcohol | L356A, L356F, L356V | selectividad alterada | **barney2015** (ver §2a) |
| A357 | Ala | alcohol (?) | A357V | **SIN cambio significativo** | mancipe2022 |
| A359 | Ala | alcohol | A359I | **SIN cambio significativo** | mancipe2022 |
| A360 | Ala | alcohol | A360F, A360I, A360V | selectividad alterada | **barney2013 + barney2015** (ver §2b) |
| L363 | Leu | alcohol | L363F | selectividad alterada | mancipe2022 |
| L364 | Leu | alcohol | L364F | **SIN cambio significativo** | mancipe2022 |
| F374 | Phe | alcohol | — | solo listado como tapizante, nunca mutado | mancipe2022 |
| V377 | Val | alcohol | V377L | selectividad alterada | mancipe2022 |
| I403 | Ile | alcohol | I403A, I403F, I403L | selectividad alterada | mancipe2022 |
| M405 | Met | alcohol | M405F, M405W | selectividad alterada | **barney2015** (ver §2a) |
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

## 2a. L356 y M405 **no son de Mancipe**, y su fuente ya está en `sources.csv`

La tabla de plásmidos de Mancipe los marca *"see reference 28"*. Esa referencia 28
es, verificada contra Crossref el 2026-12-09:

> **Barney BM; Ohlert JM; Timler JG; Lijewski AM** (2015). *Altering small and
> medium alcohol selectivity in the wax ester synthase.* Applied Microbiology and
> Biotechnology **99**:9675-9684. DOI **10.1007/s00253-015-6783-y**

**Es un TERCER paper de Barney**, distinto de los dos que `sources.csv` ya tenía
(`barney2012` = AEM 78:5734-5745, `barney2013` = AEM 79:396-399). Entró a
`sources.csv` como **`barney2015`** el 2026-12-09, y las seis filas de
`mutations.csv` (L356A/F/V, M405F/W) ahora lo citan en vez de `mancipe2022`.

**La atribución es por exclusión, y el paper NO está en disco.** Lo que la
sostiene: el marcador *"see reference 28"* de Mancipe, más que **Barney 2013 sí
está en disco y no menciona ni L356 ni M405** —cero menciones—, más los metadatos
de Crossref. **No descansa en haber leído barney2015**, y eso queda escrito en su
fila de `sources.csv`.

Quién hizo el constructo y quién lo midió son preguntas distintas: los perfiles de
`substrate_profiles.csv` siguen siendo de figuras de `mancipe2022`, que lo
reensayó. Por eso `cavities.csv` sigue citando `mancipe2022` en esas filas — ahí lo
que se cita es **quién publicó la lista de residuos tapizantes**, que es Mancipe.

## 2b. A360 **tampoco es de Mancipe**, y acá la tabla de arriba estaba mal

**Corregido el 2026-12-09.** La primera versión de este archivo daba A360F, A360I y
A360V como `mancipe2022`, y **el repo tenía razón y esta tabla estaba mal.** La
tabla de plásmidos de Mancipe dice:

```
pWEMBa1-A360F   see reference 27, 28
pWEMBa1-A360I   see reference 27, 28
pWEMBa1-A360V   see reference 27, 28
```

y su texto lo dice explícito: *"In addition to residues L356, A360, and M405 that
were identified prior to solving the structure,27,28 we generated [the others]"*.

**Referencia 27 = `barney2013`**, que el repo ya tenía y que **está en disco**: ese
paper contiene A360, A360F, A360I y A360V. Así que la fuente es
**`barney2013` + `barney2015`**, y `mutations.csv` —que decía `barney2013` solo—
queda completado en vez de corregido al revés. **La diferencia D3 era un error de
esta tabla, no del repo.**

## 3. **M405A no existe en Mancipe** — el alcance se angosta y no se cierra

Los únicos mutantes de la posición 405 en la tabla de Mancipe son **M405F y
M405W**, los dos *"see reference 28"*. Verificado el 2026-12-09: **M405A no existe
en `mancipe2022` ni en `barney2013`**, los dos leídos en disco.

**No se puede descartar del todo**, porque `barney2015` no está en disco. El repo
sigue teniendo la fila en `mutations.csv` y el perfil digitalizado en
`substrate_profiles.csv`, los dos citando `mancipe2022`, que es la atribución que
está mal. **Queda marcado y no borrado**, con el alcance actualizado en `notes`.

## 4. A357 está en Mancipe y **no** en el paper de Federico

Mancipe lo mutó (**pWEMBa1-A357V**, *"this study"*) y lo agrupa con A359 y L364 al
hablar de selectividad de alcoholes. La lista del paper de Federico —16 del alcohol
más 5 de acil-CoA— **no lo incluye**:

> L10, F11, L14, M21, F292, L356, A359, A360, L363, L364, F374, V377, I403, M405,
> L408, N411 / G25, Q27, T132, A144, A148

Son exactamente **las 22 de arriba menos A357**. La diferencia queda **marcada y sin
resolver**, y **A357 no se saca de la tabla**.

---

# El esquema: la fuente de un constructo es una LISTA

`source_id` en `mutations.csv`, `activities.csv` y `substrate_profiles.csv` admite
**varias fuentes separadas por `;`**, y `curated.cited_sources()` las lee todas —
la misma regla que `accessions()` ya aplica a los nombres de una enzima: leer todos
los valores, nunca una columna.

La razón no es cosmética. **Un constructo puede estar reportado por más de un
paper, y una columna de un solo valor obliga a elegir entre ellos, lo que borra un
dato.** Verificado el 2026-12-09: `petronikolou2018` contiene G25V (3 menciones) y
A144F (4), y la tabla de plásmidos de `mancipe2022` los lleva **sin acreditar a
Petronikolou**. Las dos cosas son ciertas, así que las dos van.

**Y la regla "sin sufijo ⇒ es de Mancipe" es FALSA**, en las dos direcciones de esa
misma tabla: acredita a Barney en el bolsillo del alcohol (*"see reference 27, 28"*)
y no acredita a Petronikolou en G25V ni en A144F. **La procedencia se verifica paper
por paper**, y nunca por la ausencia de un marcador.

# La procedencia de los constructos de la tabla de Mancipe

**De referencias previas (8):**

| constructos | fuente |
|---|---|
| A360F, A360I, A360V | `barney2013` + `barney2015` (*"see reference 27, 28"*) |
| L356A, L356F, L356V | `barney2015` (*"see reference 28"*) |
| M405F, M405W | `barney2015` (*"see reference 28"*) |

**De Mancipe (20 nombres):** F11W, L14V, M21L, G25V, Q27F, T132F, A144F, A144I,
A148I, F292M, A357V, A359I, L363F, L364F, V377L, I403A, I403F, I403L, L408F, N411V.

**Y de Petronikolou, fuera de la tabla de Mancipe (1):** A144V.

### La cuenta no cierra en 27, cierra en 28 — reportado y no resuelto

8 + 20 = **28**, no 27. Contados los nombres uno por uno, sin duplicados: las ocho
previas son ocho constructos distintos y la lista de Mancipe tiene **veinte**
nombres distintos, no diecinueve. Así que o la tabla de plásmidos tiene 28
constructos, o uno de esos veinte no está en ella. **Cuál de los dos no se puede
decir sin la tabla de plásmidos a la vista, y no se adivina acá.**

Para el contraste: `mutations.csv` tiene ahora **32 filas de Ma1**, que son esos 28
más A144V, M405A y los dos del motivo que mutó Petronikolou (H136N, D140A).

# La lista de diferencias, actualizada: 6 cerradas, 6 abiertas

Ninguna de las cerradas se cerró eligiendo: se cerraron verificando contra los PDF
—Mancipe 2022, Barney 2013 y Petronikolou & Nair 2018— o ensanchando el esquema
para que las dos cosas quepan.

## Cerradas (6)

| # | qué era | cómo cerró |
|---|---|---|
| **D1** | L356A/F/V: el repo decía `mancipe2022` | **`barney2015`**, por el marcador *"see reference 28"* más la exclusión de `barney2013`, que está en disco y no menciona L356. Corregido en `mutations.csv`. |
| **D2** | M405F/W: ídem | **`barney2015`**, mismo camino. Corregido en `mutations.csv`. |
| **D3** | A360F/I/V: el repo decía `barney2013`, esta tabla decía `mancipe2022` | **El repo tenía razón y esta tabla estaba mal** (§2b). Queda `barney2013` + `barney2015`. |
| **D4** | G25V: el repo decía `petronikolou2018`, esta tabla decía `mancipe2022` | **No era un error de nadie**: los dos papers lo reportan. El esquema ahora admite los dos. |
| **D5** | A144I estaba en esta tabla y no en el repo | **Agregada a `mutations.csv`** como constructo de `mancipe2022`, sin magnitud, porque ninguna se reporta para ella. |
| **D6** | A144V estaba en el repo y no en esta tabla | **No era un error del repo**: A144V es de Petronikolou y no aparece en Mancipe (cero menciones). A144F queda con los dos papers. |

## Abiertas (6)

| # | qué | estado |
|---|---|---|
| **D7** | **M405A** | **Alcance angostado, no cerrada** (§3): no está en `mancipe2022` ni en `barney2013`, los dos leídos; `barney2015` no está en disco, así que no se descarta. La fila sigue en `mutations.csv` y el perfil en `substrate_profiles.csv`, los dos citando `mancipe2022`. |
| **D8** | **L10** y **F374** | Siguen en `cavities.csv` como `cavidad_publicada_nunca_medida` y fuera de `key_positions.tsv`, que se deriva de `mutations.csv` y por eso sólo ve posiciones mutadas. |
| **D9** | **H135** y **G141** | El motivo es H135, H136, D140, G141 y **H135 y G141 no tienen fila en ninguna tabla curada**: sólo H136N y D140A, los que alguien mutó. |
| **D10** | **N411** | `governs = sin_asignar` en el repo (el mutante fue inactivo y nunca se ensayó su especificidad) contra bolsillo `alcohol` acá, por la frase de residuos tapizantes. Son afirmaciones sobre cosas distintas. |
| **D12** | **La tabla derivada quedó vieja** | `results/09_key_residues.tsv` y `data/derived/key_positions.tsv` llevan la atribución de una sola fuente que había antes: L356 y M405 como `mancipe2022`, A360 como `barney2013` solo, G25 y A144 como `petronikolou2018` solos. El `source_id` de esa tabla viene horneado en el archivo de 82 MB, así que **corregirlo es volver a correr `map-residues` sobre el alineamiento de 12.883 secuencias** — una corrida de pipeline, no una transcripción, y por eso no se hizo acá. |
| **D11** | `cavities.csv` **sin bloque de acil-CoA para Ma1** | Sus 17 filas son todas `bolsillo_alcohol`; G25, Q27, T132, A144 y A148 existen sólo en `mutations.csv` y en la columna `governs` de la tabla derivada. |

## Lo que coincide

Las catorce filas restantes coinciden en posición, residuo WT, bolsillo y mutantes:
F11, L14, M21, Q27, T132, A148, F292, A357, A359, L363, L364, V377, I403, L408,
N411 (N411 sólo en el bolsillo, ver D10). **I403 ya estaba bien en el repo**, con
residuo `I` y la discrepancia de "A403" anotada — §1 lo confirma por un camino
independiente.

---

# El entregable: `wsdgat pocket-table`

`results/14_pocket_table.tsv`, una fila por (secuencia, posición), y
`results/15_pocket_by_sequence.txt`, un bloque por secuencia para leerla de un
vistazo. **Van a `results/`, que no se commitea: un residuo de una secuencia
minada es dato de secuencia.** Corrido el 2026-12-09 sobre `results/06_aln.fasta`:
**334.958 filas = 12.883 secuencias × 26 posiciones.**

Las posiciones, su bolsillo, su categoría de evidencia y sus fuentes salen de la
tabla verificada de este archivo; la correspondencia sale de `mapping.map_position`,
que es el alineamiento y nada más. **No lleva puntaje, probabilidad, ranking,
predicción de actividad, categoría conservativo/no conservativo ni umbral de
confianza**, y un test lo verifica contra el código.

**Dos controles que salieron gratis y pasaron los dos: las 26 posiciones de
referencia coinciden con A1TX06 en el alineamiento Y con 6CHJ cadena A.** Y Ma1
contra sí misma da 26/26 con el mismo número en su propia numeración, que es el
control de identidad.

**Un gap no borra la fila**: va con `es_gap = si`, `residuo_secuencia` vacío y
`numero_en_secuencia` vacío. **1.582 de 12.883 secuencias tienen las 26 posiciones
leídas**; 11.301 tienen al menos un gap. Las peores son L356 (85,0 %) y L363
(82,7 %) — el mismo silencio que ya estaba contado en `key_positions.tsv`, no un
hallazgo nuevo.

**Las cuatro filas del motivo llevan `evidencia` y `fuentes` vacías**, porque el
bloque del motivo de la tabla verificada da posiciones y nada más, y H135 y G141 no
tienen fila en ninguna tabla curada (D9). Una celda vacía es información; una
categoría inventada para ellas no lo sería. **Si tienen que llevar la evidencia de
mutagénesis de H136N y D140A (`petronikolou2018`), eso es una decisión y está sin
tomar.**
