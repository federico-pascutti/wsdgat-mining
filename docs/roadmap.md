# Plan del proyecto y qué se puede sostener en cada etapa

Este documento existe para separar lo que el pipeline puede afirmar de lo que no. Cada etapa dice qué produce, con qué se valida y cuál es su límite.

## EL OBJETIVO, reformulado el 2026-12-09

**Dada una secuencia nueva, decir qué aminoácidos suyos tapizan los bolsillos de unión de sustrato, y cuál es el residuo en cada posición que tiene evidencia bioquímica publicada.** Es un problema de **mapeo**, y la salida es una tabla por secuencia.

Lo que esto saca del camino crítico, y por qué:

| Fuera del camino crítico | Por qué |
|---|---|
| Clasificar en WS estricta / DGAT estricta / bifuncional | No hay con qué: 24 enzimas, y vollheyde2022 ya publicó que los residuos de C4 no separan las monofuncionales de las bifuncionales. El Control B de este repo dio lo mismo por otro camino. |
| Entrenar cualquier modelo | Misma razón, más la homología que infla toda validación cruzada ordinaria. |
| Estadística de grupos sobre alineamientos | Mide filogenia antes que especificidad. |
| Entropía de Shannon por columna | Medido: las posiciones de la literatura quedan en el percentil 40,8 de 426 columnas, mid-pack. Un criterio de variabilidad se quedaría con casi toda la proteína. |

**Nada de eso se borra** — está medido y el resultado negativo es un resultado — pero no se toca y no se usa como insumo de lo nuevo.

**Objetivo secundario, y solo después de que el mapeo funcione:** un **score de similitud de bolsillo** contra las caracterizadas. No es un clasificador, no es una probabilidad de actividad y no se lo llama predicción: es correlativo y se declara correlativo. Si los vecinos más cercanos se contradicen entre sí, se reporta la contradicción y no se resuelve.

**RIESGO DEL ENTREGABLE, medido el 2026-12-09, y es el más grave que tiene el plan nuevo.** El objetivo es decir **qué aminoácidos de una secuencia nueva tapizan los bolsillos**. Pero sobre los cinco modelos de Ma1 y los cinco de AtfA, **todas las posiciones de bolsillo tapizan una sola cavidad de 1.348 a 2.898 Å³**, y 19 de las 22 de Ma1 lo hacen en los cinco modelos. Si eso es lo que una estructura predicha devuelve, **la tabla por secuencia va a decir lo mismo para cualquier secuencia: "todas las posiciones tapizan la cavidad grande". Una salida que no discrimina no es una salida.**

No es una limitación del control de validación, es un problema del producto. El control saturado es solo el síntoma por el que se notó.

**El dato que lo confirma, y es el que no deja escaparse por la tangente:** **D140 y F292 tapizan la cavidad grande en los modelos y NO tapizan ninguna en el cristal.** O sea que **la cavidad del modelo incluye espacio que el cristal no tiene**. No es que el modelo encuentre más detalle: encuentra volumen que no está.

**Pero hay que matizarlo con un número, porque el filtro de cavidad SÍ sirve: es grueso.** La cavidad grande tiene **65 a 112 residuos de interfaz sobre 455** en los modelos completos (14 a 25 %) y **31 a 67 sobre 396** en los truncados (8 a 17 %); en los cristales, 53 de 396 en 6CHJ A, 26 de 411 en 6CHJ B y 59 de 390 en 7NXG. O sea que **descarta entre el 75 y el 92 % de la proteína**. Eso no es nada: pasar de 455 posiciones a un centenar es trabajo hecho. Lo que no hace es separar C1 de C2, y no se le puede pedir — **la pertenencia discrimina grueso y la profundidad es lo que discrimina adentro.** La frase de arriba vale para la tabla final, no para el filtro.

**Y la cavidad única está publicada, por el propio grupo, así que no es un fallo de este pipeline.** El manuscrito de Galván *et al.* (en el disco del dueño del proyecto, `Manuscript WS-DGAT VG 191126.docx`, sin DOI y todavía sin `source_id`) dice **"near the detected cavity of the model"**, en singular, y sobre las posiciones conservadas en WS dice que están **"surrounding the predicted cavity, encompassing both the acyl-CoA and the fatty alcohol binding pockets (Mancipe et al. 2022)"**. Dos precisiones que importan y que no estaban en el planteo: **esa cavidad es la de un MODELO** (AlphaFold 3), no la de un cristal, y la frase del "encompassing both" es sobre las cuatro posiciones conservadas en WS, no sobre las seis de bifuncionales. **Que la cavidad publicada sea de un modelo encaja exactamente con lo medido acá**: un modelo está completo, no le falta pared, y entonces fusiona — es el régimen donde medimos 2,8 a 6,1 veces el volumen del cristal. No lo debilita: lo explica.

**Y define qué tiene que resolver este pipeline y qué no.** Ese trabajo **no le pidió a la cavidad que discriminara**: las posiciones salieron de un análisis de Evolutionary Trace sobre alineamiento estructural y la cavidad dio contexto espacial. Acá se le está pidiendo más, y de ahí sale el riesgo del entregable.

Las dos cosas que se hacen al respecto, y ninguna es un umbral elegido a dedo: medir cuánto de ese volumen es pared que al cristal le falta (la truncación del modelo) y buscar una variable que sí separe posiciones dentro de una misma cavidad (la profundidad). Las dos están más abajo.

**La política de hidrógenos, cerrada:** se quitan de **todas** las estructuras, cristales y modelos, antes de cualquier detección de cavidades. 6CHJ no tiene ninguno, así que quitar es el único tratamiento que no obliga a modelar hidrógenos en algún lado. En un modelo *relaxed* el orden es relajar primero y quitar después: son dos pasos independientes y no se mezclan. Queda anotado como desviación deliberada de «tal como se depositó», y `run_pykvfinder.py` **se niega a correr** sobre un archivo que todavía los tenga.

## Etapa A — Descubrimiento (en curso)

**El sesgo de la fuente, que es la limitación mayor del alcance actual.** Hoy la única fuente es UniProtKB, y **UniProtKB está dominado por organismos cultivables**: sus entradas vienen en su enorme mayoría de genomas de aislamientos depositados en ENA/GenBank. La tesis es sobre WS/DGAT de **entornos inusuales**, y mientras la única fuente sea UniProt **el conjunto no representa lo que el proyecto dice buscar**. Esto no es un detalle de implementación: es una limitación del alcance, y cualquier afirmación sobre diversidad ambiental hecha sobre este conjunto está describiendo qué se cultivó, no qué existe.

Medido sobre las 12.883 representantes de la corrida del 2026-12-08:

- **Ninguna trae bioma.** Las 12.883 tienen `genome_type = unknown` y la columna `biome` vacía, porque UniProt no publica ese metadato por entrada. La columna de procedencia existe y está lista; no hay con qué llenarla desde esta fuente.
- **Cero MAGs identificables como tales.** No se puede distinguir un genoma de aislamiento de un MAG, así que tampoco se puede medir cuánto del conjunto es ambiental.
- **Concentración taxonómica fuerte:** 927 géneros, y los diez más frecuentes cubren el **39,7 %**. Los nueve primeros son actinobacterias y *Marinobacter* de cultivo: *Mycobacterium* 9,3 %, *Mycolicibacterium* 7,0 %, *Streptomyces* 5,4 %, *Nocardia* 3,7 %, *Nocardioides* 3,2 %, *Amycolatopsis* 2,8 %, *Rhodococcus* 2,6 %, *Gordonia* 2,3 %, *Marinobacter* 1,9 %. Es el perfil de los géneros que se cultivan y se secuencian repetidamente, no el de un muestreo ambiental.

La consulta a UniProt **no está acotada** por ningún filtro de subconjunto: verificado el 2026-12-08, `xref:pfam-PF03007` da 14.930 y el mismo número con `includeIsoform=true` y vía `xref:interpro-IPR004255`; agregar `reviewed:true` lo bajaría a 46, y ese filtro no está. La descarga tampoco se trunca: el endpoint `stream` no pagina y el archivo trae 14.930 registros con 14.930 accessions únicas, igual al `x-total-results` de la API. InterPro reporta para PF03007 entre 15.370 y 15.638 proteínas según cuál de sus dos contadores se lea —que difieren entre sí en 268— contra 14.930 de UniProt; de 2.200 accessions de InterPro que se pudieron bajar antes de que su API diera *timeout*, **las 2.200 están en la descarga**, así que la diferencia de unos cientos (~3 %) es desfase de release entre InterPro y UniProt 2026_04, no una consulta cortada. **El problema no es que falten 400 proteínas de UniProt: es que falta todo lo que no está en UniProt.**

**Qué hace.** Junta todas las secuencias PF03007 disponibles, registra el motivo catalítico de cada una sin filtrar por él (rottig2013 reporta el motivo modificado en 3 de 15 homólogos caracterizados), filtra por largo y ambigüedad, colapsa la redundancia al 99 % de identidad y conserva la procedencia de cada una.

**Por qué no se acota por grupo taxonómico.** Acotar a actinobacterias, o a cualquier otro clado, es una decisión arbitraria que sesga el resultado. Lo que sí hay que acotar es la redundancia: las bases públicas están dominadas por organismos secuenciados miles de veces, y sin colapsarlos el árbol queda dominado por copias del mismo gen.

**El orden importa.** Primero se buscan los dominios, después se colapsa. InterPro ya corrió PF03007 contra todo UniProtKB, así que el conjunto base no cuesta cómputo. Correr HMMER tiene sentido solo sobre lo que *no* está en UniProt: MAGs y catálogos de metagenomas, que es donde puede aparecer algo de ambientes extremos.

**Validación.** Cada paso es objetivo y verificable: el motivo está o no está, la identidad está por encima o por debajo del umbral. Hay 89 tests. Esta es la única etapa que se puede dejar corriendo sin supervisión.

**Los parámetros.** Cada número del que depende el pipeline tiene una fila en `data/parameters.csv` con su procedencia. Hoy tres están marcados `SIN_JUSTIFICAR` —el techo de longitud, el límite de legibilidad de las figuras y el presupuesto de cómputo de trimAl— y eso se lee como lo que es: no son umbrales validados. Otros cuatro quedaron reclasificados `sin_consecuencia`, que no es una versión suave de lo mismo: dicen que el número no puede cambiar ningún valor reportado, y la fila tiene que explicar por qué. `GAP_THRESHOLD` es uno de ellos, porque solo afecta al árbol y la tabla de residuos se lee sin recortar. Uno más, `k`, quedó `no_en_uso`: es el prefiltro del fallback en Python puro, y el pipeline exige mmseqs2. El piso de longitud sí está derivado: 263 es el largo del HMM de PF03007 (modelo WS_DGAT_cat), así que una proteína más corta no puede llevar el dominio catalítico completo. El techo de 700 vive en un solo lugar (`motif.MAX_LENGTH`, el default de `wsdgat screen --max-length`) y no tiene derivación y el criterio que lo reemplazaría es la arquitectura de dominios, que UniProt ya anota y que no necesita ningún número.

**Límite.** Una proteína PF03007 con el motivo intacto es una candidata. No es una WS/DGAT demostrada.

**Qué se puede afirmar del árbol global.** El árbol se usa para tres cosas y ninguna más: elegir candidatas diversas, graficar quién se parece a quién, y marcar cuándo una candidata no tiene ninguna caracterizada cerca. **No se afirma hermandad, ni soporte de ramas, ni nada sobre función.** FastTree sobre miles de homólogos no da esa resolución.

**Los sub-clados son solo informativos.** Se definen subiendo desde la hoja de cada caracterizada, sin umbral de tamaño, y se para cuando el clado absorbe a otra caracterizada. Ese nivel es el radio filogenético al que se cruzan dos enzimas de función conocida. Se dibuja una figura por sub-clado, con el tag de procedencia y los residuos observados en cada hoja. **No se corre IQ-TREE ni bootstrap sobre ellos**: no son figuras publicadas. Si alguno se publica, se le calcula soporte en ese momento y solo a ese clado. Un clado demasiado grande para dibujarse legible se analiza igual en las tablas; lo único que se saltea es el dibujo, y queda listado por nombre y con una tarjeta `*_not_drawn.svg` en `figures/` que dice cuántas hojas tiene y que no es una figura truncada. Nunca se dibuja un clado con parte de sus hojas: un subárbol dibujado con parte de sus hojas es otra topología, y eso es peor que una figura que falta.

**Marca de extrapolación.** Para cada secuencia del conjunto se registra si cae dentro de algún sub-clado. Las que no caen en ninguno no tienen ninguna caracterizada cerca, y cualquier predicción sobre ellas es extrapolación. El número se reporta; no se deja para inferir.

## Etapa 2 — Qué es cada candidata: la tabla de residuos

**La etapa 2 se apoya en la tabla de residuos y en su prueba de estabilidad, no en el árbol.** La razón es petronikolou2018: una sola mutación, A144F, corre el perfil de producto 6,5 veces. Una distancia filogenética promedia sobre 450 posiciones una señal que vive en unas pocas, así que la filogenia no puede ser el soporte de una afirmación sobre especificidad.

**Qué produce.** `wsdgat map-residues` escribe, para cada secuencia del conjunto y cada posición reportada en la literatura como catalítica o determinante de especificidad (G25 y A144 de petronikolou2018, las 21 de mancipe2022, A360 de barney2013, las del motivo; 24 posiciones en la corrida del 2026-12-08): accession, tag de procedencia, posición de referencia y su numeración en el paper, columna del alineamiento, residuo observado, el alcance (`leida` o `sin_dato`), cuántas secuencias se leyeron y de cuántas no hay dato, el residuo mayoritario entre las leídas con su fracción y la composición de lo leído. Se lee sobre el alineamiento sin recortar, para que ninguna posición pueda haber desaparecido antes de mirarla.

**Un gap no es una ausencia, y la pregunta del bolsillo tiene dos niveles.** Un gap dice solamente que ningún residuo de esa secuencia está alineado colinealmente a esa columna. No dice que el sitio esté vacío en el plegado: un bolsillo se define por proximidad espacial, y los residuos que lo tapizan vienen de partes alejadas de la secuencia, así que otro aminoácido puede ocupar el mismo lugar físico. Tomar el gap como sitio vacío es tratar un dato faltante como un cero medido, que es lo que la regla de `nd` prohíbe.

**Nivel 1, secuencia.** Barato, corre sobre las 12.883. Contesta **solo donde el alineamiento tiene residuo**: cada fila de la tabla de residuos lleva un alcance, `leida` o `sin_dato`, y las que salen `sin_dato` **quedan sin responder**. No se descartan. Para L356 son 1.934 leídas y 10.949 sin dato; para L363, 2.235 y 10.648. El silencio del nivel 1 es una marca de "necesita nivel 2", no una descalificación, y no hay ningún umbral de ocupación en el código ni en `data/parameters.csv`.

**Nivel 2, estructura.** Caro, corre sobre pocas candidatas. Predecir la estructura con AlphaFold, superponerla sobre la estructura cristalográfica de Ma1 (petronikolou2018, PDB 6CHJ, 2,43 Å, cadena completa 1-455) y leer **qué residuo de la candidata cae espacialmente más cerca de cada posición de referencia**. Es la única forma de saber si el sitio lo ocupa otro aminoácido en lugar de estar vacío. El nivel 2 responde preguntas que el nivel 1 no puede ni plantear, y por eso no lo reemplaza: lo complementa donde el alineamiento se queda callado.

**El pLDDT va siempre al lado del residuo encontrado.** Cuando se implemente el nivel 2, cada residuo que se reporte lleva pegado el pLDDT de esa posición en el modelo. La razón es exactamente la misma que hace falta el nivel 2: una región con 85 % de `sin_dato` en la familia es un lazo variable, y un lazo variable es donde AlphaFold predice con confianza baja. O sea que el nivel 2 es menos fiable justo en las posiciones por las que se lo corre. Sin el pLDDT al lado se estaría cambiando un dato faltante por un dato confiadamente equivocado, que es peor. Ya está medido en el modelo de AFDB de Ma1: las posiciones de las que más calla el alineamiento (L364 69,2; L363 71,6; A360 73,1; L356 78,8) son las de pLDDT más bajo del conjunto, contra 94-98 para G25, Q27 o T132.

**Lo que trimAl aporta y lo que no.** El recorte está aguas abajo del alcance: trimAl borra una columna *por* estar mayormente vacía, así que las dos columnas que borró (L356 y L363) son el mismo silencio contado otra vez, no un hallazgo nuevo. Sigue valiendo como control de que la posición se lee en la misma columna, no como criterio de transferibilidad.

**El recuento se hace sobre las posiciones de especificidad solas.** De las 24, cinco filas (tres columnas distintas) son el motivo HHxxxDG, y están casi perfectamente ocupadas y son estables casi por construcción: PF03007 se define alrededor de ellas, así que la descarga ya viene preseleccionada. Contarlas infla el resultado. Las 19 de especificidad (18 columnas, porque A360 de Ma1 y G355 de AtfA son la misma) son las que sostienen la afirmación.

**Con qué se valida.** Con `wsdgat position-stability`, que reemplaza a una prueba de topología: el mismo alineamiento se recorta con `-gt`, `-automated1` y `-gappyout`, y para cada posición de referencia se reporta si la columna mapeada cambia y si cambia el residuo observado en alguna secuencia. trimAl solo borra columnas, así que una posición se rompe de una sola forma: si la columna que lleva su residuo de referencia es una de las borradas, la posición cae sobre otro residuo y todo lo que se lea ahí está mal, pero sigue pareciendo un residuo. **Una posición que no es estable entre condiciones no es usable, y se dice.** No se elige la condición que da el resultado más lindo.

**Lo que dio la prueba (corrida del 2026-12-08).** 22 de las 24 posiciones de la literatura se leen idénticas bajo `-gt 0.5` y `-gappyout`. Las dos que no, L356 y L363 de Ma1 (mancipe2022), están en columnas que las dos condiciones borran por gappy: no son usables, y ninguna elección entre condiciones las rescata. `-automated1` no se pudo computar: necesita el estadístico de similitud de trimAl, que es una comparación todos contra todos sobre 12.883 secuencias, y se cortó a los 31 minutos sin haber producido salida. Eso es una limitación de la corrida. La condición queda registrada como no computada en `13_position_stability.meta.tsv`, con el motivo y los segundos que corrió (1851 s). Ese archivo lista todas las condiciones pedidas y si se computaron, que es lo que impide confundir una condición fallida con una que nunca se pidió; la tabla principal no puede decirlo, porque tiene una columna por condición que corrió. El pipeline **no aborta** por eso: dejar el camino por defecto roto en la máquina donde corre es peor que el problema que arregla. Una salida parcial de trimAl se borra, nunca se lee como condición. Un detalle de método que importa: a trimAl se le pregunta qué columnas conservó (`-colnumbering`); volver a derivar la posición contando residuos en la secuencia recortada es justamente el error que esta prueba existe para detectar, y en esta corrida habría convertido 14 posiciones estables en fallas falsas.

**El techo de la etapa 2: pasó de DOS a CATORCE posiciones, y sigue siendo una sola proteína.** De las 24 posiciones de la literatura (5 del motivo, 19 de bolsillo), **14 de bolsillo tienen hoy efecto cuantificado**: F11, L14, M21, G25, F292, L356, A360, L363, V377, I403, M405, L408, A144 y A148. Eran dos —G25 y A144, las dos de petronikolou2018— hasta que el 2026-12-08 se digitalizaron las Figuras 1, 2 y 3A de mancipe2022: **31 perfiles de sustrato, 194 valores, 17 mutantes**, en `data/characterized/substrate_profiles.csv`.

**Y las 14 se parten en dos grupos que no se mezclan: 11 gobiernan el alcohol y 3 el acil-CoA** (G25, A144 y A148). Un test de especificidad de alcohol usa las 11; uno de acil-CoA usa las 3. Esas tres son el techo real de cualquier cosa que se quiera afirmar sobre selectividad de acil-CoA, y A148 es la primera que entró con un perfil.

**Un perfil es una magnitud.** Un mutante cuyo efecto es un corrimiento en la forma de la distribución de productos no tiene un número único, y por eso la columna `magnitude` de `mutations.csv` le queda vacía: los números están en el perfil. `wsdgat key-positions` cuenta `cuantificado` cuando hay magnitud **o** cuando hay perfil.

**Las cinco de bolsillo que siguen sin cuantificar** son Q27, T132, L364 y N411 de Ma1 (están en el barrido de mancipe2022 pero no en las figuras digitalizadas) y G355 de AtfA (barney2013 reporta dirección, nunca un número).

**Un perfil que no suma 100 lo dice y no se renormaliza.** La Figura 3A varía el acil-CoA, y los cinco valores de A148I suman **79,4 %**: o un quinto de los ésteres está en especies que el panel no muestra, o el panel no es una fracción del total. Esa fila lleva `profile_complete = no` con el motivo en `notes`; `validate()` aplica la suma de 95-105 % solo a un perfil que se declara completo, y a uno que no, le exige un motivo. **Renormalizar a 100 % inventaría el quinto que falta**, que es el mismo error que tratar un gap como ausencia. Del control Ma1 de ese panel se pasó solo el valor de C8 (4,1 %), así que A148I se compara con su control en C8 y en ningún otro largo de cadena.

**Qué falta todavía de mancipe2022, revisado fila por fila el 2026-12-08.** De los paneles pasados no se perdió nada: están cargados 1A, 1B, 1C, 1D, 1F, 2B, 2C, 2D, 2E, 2F y 3A, que son todos los que se pasaron. Faltan del paper el panel **1E**, el panel **2A**, el resto de la **Figura 3** (incluidos los otros cuatro valores del silvestre de 3A) y, si existen, los paneles 3B en adelante. Y quedan **cinco mutantes registrados sin perfil**: Q27F y T132F (acil-CoA, o sea Figura 3), L356V (alcohol, que presumiblemente está en el panel 2C junto con L356A y L356F, de donde se pasaron solo dos de los tres), L364F y N411V (sin asignar).

**El orden correcto, y está preparado para una sola corrida de Colab.** Las cuatro enzimas de barney2012 con razón medida se predicen en el mismo lote: **Ma1** (A1TX06), que es el control positivo porque 6CHJ es la respuesta que tiene que reproducir, más **Ma2** (A1U572), **AtfA** (Q8GGG1) y **Ps1** (Q1QE72), que alimentan la validación. `scripts/control_6chj/make_input.sh` baja las cuatro secuencias y las imprime listas para pegar; `superpose.py --other` toma cada predicción, la superpone sobre 6CHJ **con US-align** y reporta, por cada posición de referencia de Ma1, **qué residuo de esa proteína cae más cerca de ese sitio en el espacio**, su distancia, el segundo más cercano, y su pLDDT — y compara esa respuesta contra lo que dice el alineamiento, marcando dónde difieren. Donde coinciden, el alineamiento servía para esa posición; donde no, ahí es donde falla y la estructura es obligatoria.

La superposición la hace **US-align** y no el alineamiento de secuencia, por dos motivos: alinea dos estructuras sin necesitar que sean la misma proteína, y tomar la correspondencia del alineamiento sería circular, porque si el alineamiento acierta en estas posiciones es justamente lo que se está probando. Si US-align no está instalado el script **para**, en lugar de aproximar.

**Lo que NO arregla la digitalización, y acota la etapa 2 igual:**

1. **Las 14 posiciones están todas en Ma1.** Catorce posiciones de una sola proteína no son catorce observaciones independientes de la familia: son catorce observaciones de un andamiaje. La regla de mutagénesis sigue en pie —la esencialidad y el efecto son propiedades del andamiaje donde se midieron— y la validación dejando clados afuera no se vuelve posible por tener más posiciones de la misma enzima.
2. **Los 188 valores son `leido_de_figura` y están sin verificar contra el texto del paper**, que es de acceso cerrado (ACS, sin copia en PMC; lo único accesible es el resumen, que no trae números). Cada fila lo dice en su columna `verified_against_text`. Lo que sí se verificó: los 29 perfiles suman entre 99,0 % y 101,8 % —consistente con "porcentaje de ésteres totales"— y los 19 residuos silvestres que las mutaciones declaran coinciden uno por uno con la secuencia de A1TX06, incluidos los cuatro nuevos (F11, L14, F292, I403). Ninguna de esas dos cosas detecta un valor leído tres puntos corrido.
3. **Cada panel trae su propio control Ma1**, y los controles difieren entre paneles (por ejemplo etanol: 14,3 % en la Figura 2B, 22,5 % en 2C, 12,5 % en 2D). Los perfiles de Ma1 **no se promedian ni se juntan entre paneles**: cada mutante se compara contra el control de su propio panel. La tabla guarda `figure` y `panel` justamente para que esa comparación sea la única posible.

**Límite.** La tabla dice qué residuo tiene cada secuencia en una posición que alguien midió en otra proteína. No dice qué hace esa secuencia. El efecto medido es del andamiaje donde se midió (ver la regla de mutagénesis en `docs/method_rules.md`).

## El motivo catalítico en toda la familia — resultado de minería

Röttig & Steinbüchel 2013 reportan el motivo modificado en 3 de 15 homólogos caracterizados. La misma pregunta hecha a cada proteína PF03007 de UniProt es un resultado distinto y más grande, y es la razón por la que el motivo se registra y no se filtra.

**Cómo se mide.** Los siete residuos se leen en las columnas del alineamiento que ocupa el motivo de Ma1 (HHSLVDG, residuos 135-141), **no se buscan con un patrón**: un patrón solo encuentra lo que se escribió para permitir, así que no puede descubrir una variante. Una secuencia con gap en cualquiera de las siete columnas es `sin_dato` y se cuenta aparte: llamarla variante sería inventar un motivo a partir de un dato faltante.

**Lo que dio sobre 12.883 representantes** (12.827 leídas, 56 `sin_dato`): **939 heptapéptidos distintos**. Clasificados por las cuatro posiciones que el motivo restringe —las dos histidinas, el aspartato y la glicina— y comparados contra los cuatro patrones que lleva alguna enzima caracterizada:

| Patrón | Secuencias | ¿Reportado? |
|---|---|---|
| HH–DG canónico | 10.576 (82,45 %) | sí |
| HQ–DG | 493 (3,84 %) | **no** |
| SH–DG | 459 (3,58 %) | **no** |
| HQ–NG | 199 (1,55 %) | sí, Tgs3 (HQALING) |
| HH–DA | 140 (1,09 %) | sí, MhWS3 (HHAAIDA) |
| HS–DG | 116 (0,90 %) | **no** |
| DH–DG | 94 (0,73 %) | sí, Sco1280 (DHTFQDG) |

**1.818 de 12.827 secuencias (14,2 %) llevan un patrón que ninguna enzima caracterizada tiene, en 472 variantes distintas.** Posición por posición: la primera histidina está en 93,40 % (le siguen S con 508 y D con 102), la segunda —la esencial en AtfA según stoveken2009— en 90,83 % (Q con 718, P con 127, S con 124), el aspartato en 97,33 % y la glicina en 97,17 %.

**Lo que esto no dice.** Ninguna de esas 1.818 tiene actividad medida. El motivo variante puede significar una enzima activa con otro mecanismo, una pseudogen, o una mala anotación; el conjunto no distingue. Lo que sí sostiene es la decisión de no filtrar: un criterio que exija HHxxxDG exacto descarta una de cada siete secuencias de la familia, incluidas MhWS3, Tgs3 y Sco1280, que tienen actividad publicada.

## Etapa B — El conjunto de referencia (parcial)

**Qué hace.** Mantiene la tabla curada de enzimas con actividad medida y publicada, con el DOI de cada dato.

**Por qué es la pieza central.** Son del orden de veinte enzimas caracterizadas en toda la literatura. Ese número, y no la potencia de cómputo, es lo que limita todo lo que viene después. Una tabla pública, con procedencia y con las condiciones de ensayo de cada medición, no existe hoy y es útil por sí sola.

**Lo que falta.** Digitalizar los perfiles completos de sustrato que están como figuras en barney2012, roettig2016 y mancipe2022; las constantes cinéticas; y el efecto cuantitativo de cada mutante.

**Límite.** Las etiquetas no son comparables entre papers. Un ✓ obtenido por expresión heteróloga en *E. coli* y uno obtenido con proteína purificada no significan lo mismo. La columna `assay_system` registra cuál es cuál, y cualquier análisis que los mezcle sin tenerlo en cuenta está asumiendo algo que el dato no sostiene.

## El mapa del bolsillo — las posiciones publicadas son una muestra, no el conjunto

Las 24 posiciones de la literatura son las que eligieron dos laboratorios. El conjunto de las que tapizan el bolsillo lo define la estructura, no la bibliografía. El mapa se arma en tres partes, y las dos mitades son independientes: **qué columnas varían en la familia** (secuencia, barato, hecho) y **qué columnas tapizan la cavidad** (estructura, caro, espera el control).

### Parte 1 — variabilidad por columna, hecha el 2026-12-08

`wsdgat column-variability` recorre las 15.769 columnas del alineamiento y da, por columna: residuo mayoritario y su fracción, número de residuos distintos, entropía en bits, ocupación, y lo mismo contado **por clado**. Las dos cuentas van siempre juntas porque **secuencias emparentadas no son observaciones independientes**: una columna que cambia entre clados lejanos pero está fija dentro de cada uno no es lo mismo que una que cambia en todas partes, y la cuenta cruda no las distingue — está dominada por los clados que más se secuenciaron.

Los clados son los 268 que salen de `12_extrapolation.tsv`, tomando para cada secuencia **el sub-clado más chico** que la contiene junto a una enzima caracterizada. Así son disjuntos por construcción —una secuencia tiene exactamente un mínimo— y cada secuencia vota una sola vez. La función **verifica la partición y falla** si una secuencia aparece en dos clados, porque entonces votaría dos veces y la cuenta por clado no significaría nada. Un clado de una sola secuencia no puede mostrar variación interna, así que se cuenta aparte (`clades_singleton`) y no entra en la fracción de clados fijos.

Las reglas de siempre, en el lugar donde era más fácil romperlas: **un gap no es un estado**, no es un residuo número veintiuno y no entra en el mayoritario, ni en el conteo de distintos, ni en la entropía; y **una X tampoco es un residuo**, dice que hay un residuo pero no cuál, así que cuenta para la ocupación y no para la composición. Hay un test por cada una.

**Lo que dio, y dos resultados son trampas que conviene conocer antes de la Parte 3:**

- **No hay prácticamente ninguna columna conservada fuera del motivo.** Las 6.052 columnas con entropía exactamente 0 son un artefacto de columnas casi vacías: la mediana de secuencias leídas entre ellas es **1**, solo 754 se leen en 2 o más, 63 en 5 o más, **una sola** en 50 o más y **ninguna** en 500 o más. Entre las columnas que el alineamiento contesta para al menos la mitad de la familia, **ninguna es invariante**.
- **Las 452 columnas que varían solo entre clados son el mismo artefacto.** Ocupación mediana 0,000, mediana de 4 secuencias leídas, y **ninguna** con ocupación ≥ 50 %. Es silencio contado otra vez, no un hallazgo. La distinción entre las dos cuentas sigue siendo la correcta de hacer; en este alineamiento no produce una clase interesante.
- **El alineamiento es abrumadoramente disperso**: de 15.769 columnas, solo **426** se leen en al menos la mitad de la familia y **239** en al menos el 90 %, para proteínas de unos 450 aa. El resto son inserciones de pocas secuencias.
#### Los dos controles, y cuál de los dos importa

Hay dos, dan resultados opuestos, y presentarlos juntos sin decir cuál pesa fue un error de la primera versión de esta sección.

**Control A — ¿encuentra lo conservado? Pasa, y no estaba en duda.** Las tres columnas del motivo HHxxxDG son las **tres menos variables** de las 426 bien ocupadas (ranks 416, 420 y 425; entropías 0,23, 0,49 y 0,63 bits contra 2,13-3,53 de las de bolsillo). O sea que el método señala como conservado exactamente lo que está conservado. **Pero eso no era lo que había que probar**: que el motivo esté conservado se sabía antes de escribir una línea de código, y PF03007 se define alrededor de él, así que la descarga viene preseleccionada para que lo esté. Es una verificación de que la cuenta no está rota, nada más.

**Control B — ¿el ranking reencuentra las posiciones de bolsillo de la literatura? FALLA, y es el que importa.** Es el control que define el uso que le vamos a dar: la Parte 3 quiere una lista de candidatas, y si el criterio no recupera las posiciones que ya se sabe que determinan selectividad, no hay razón para creer lo que proponga sobre las que no. Entre las 426 columnas bien ocupadas la entropía mediana es **2,83 bits** y **352 de 426 muestran los veinte aminoácidos**; las 16 posiciones de bolsillo de la literatura que caen ahí rankean **44 a 356 de 426**, con mediana 174. Están en el medio del pelotón, y **355 columnas son más variables que la menos variable de ellas**.

**Consecuencia, y es la que manda sobre la Parte 3:** un criterio de variabilidad de identidad se quedaría con casi toda la proteína y **no reencontraría las posiciones de la literatura**. En el cruce el trabajo lo hace la cavidad; la variabilidad de identidad es una anotación, no un filtro. Lo único que podría rescatarla como filtro es que la variabilidad **fisicoquímica** rankee distinto, que es la pregunta de la sección siguiente.

#### ¿Y si todo esto fuera un artefacto del alineamiento? La prueba, planteada antes del resultado

**La objeción es buena y hay que descartarla antes de aceptar nada de arriba.** 426 columnas bien ocupadas de 15.769 para proteínas de ~450 aa es un alineamiento con ~97 % de huecos, y 352 de 426 columnas mostrando los veinte aminoácidos no se parece a biología, se parece a error de alineamiento. El paso 6 del pipeline usa **`mafft --auto`**, y con 12.883 secuencias `--auto` elige un algoritmo progresivo rápido y poco preciso (FFT-NS-2). Columnas mal alineadas apilan residuos no homólogos y **suben la entropía en todas partes**, lo que produciría exactamente el resultado observado: un fondo uniformemente variable en el que nada se destaca.

**La prueba, y está diseñada para poder fallar:** se toma un subconjunto que cubra la diversidad —**hasta dos secuencias por sub-clado, elegidas por orden alfabético de accession, más las 22 caracterizadas: 483 secuencias**, sin muestreo aleatorio para que sea reproducible desde las tablas—, se alinea **dos veces**, con `--auto` y con **MAFFT L-INS-i** (`--maxiterate 1000 --localpair`), y se recalcula la variabilidad en los dos.

**Las mismas 483 secuencias en los dos casos.** Comparar el alineamiento grande con `--auto` contra un L-INS-i de 483 confundiría el método de alineamiento con el tamaño de la muestra; alineando el mismo subconjunto de las dos formas, lo único que cambia es el método.

**Y la lectura, fijada de antemano:** si en L-INS-i las posiciones de la literatura **se separan del fondo**, el resultado de hoy era del alineamiento y el Control B falla por una razón técnica que se arregla alineando mejor. Si **siguen en el medio del pelotón**, la conclusión se sostiene y es un hallazgo sobre la familia y no sobre MAFFT.

**Primer resultado, las 483 con el mismo `--auto`:** el ancho baja de 15.769 a **2.305 columnas** y las bien ocupadas pasan del 2,7 % al 19,0 % del ancho, lo que confirma que la dispersión extrema del alineamiento grande viene de inserciones de pocas secuencias entre 12.883. Y una corrección a la objeción: **"352 de 426 columnas con los veinte aminoácidos" era efecto del tamaño de la muestra, no error de alineamiento.** Con las mismas 483 secuencias y el mismo algoritmo son **13 de 437 columnas (3 %)**. Con 12.883 secuencias se ven los veinte en casi cualquier columna variable simplemente porque se muestreó 12.883 veces; **`n_distinct` no es comparable entre alineamientos de distinto tamaño** y hay que leer la entropía, que sí pondera frecuencias.

**Resultado de L-INS-i, corrido el 2026-12-08: el Control B sigue fallando, así que la conclusión se sostiene y es un hallazgo sobre la familia y no sobre MAFFT.** L-INS-i tardó **1.037 s** contra 58 s de `--auto` (688 MB contra 527 MB de RSS) y produjo un alineamiento claramente más compacto: **1.856 columnas contra 2.305**, con el 24,5 % del ancho bien ocupado contra el 19,0 %. Alineó mejor, y las posiciones de la literatura no se movieron del medio del pelotón.

Percentil de la mediana de las posiciones de bolsillo, en los tres alineamientos:

| métrica | 12.883, `--auto` | 483, `--auto` | 483, **L-INS-i** |
|---|---|---|---|
| identidad | 40,8 % | 51,7 % | **52,6 %** |
| volumen | 23,5 % | 18,5 % | **29,3 %** |
| carácter | 59,9 % | 72,1 % | **66,5 %** |
| dispersión de volumen | 30,5 % | 27,2 % | **24,9 %** |

**Y el detalle que cierra el mecanismo que la objeción proponía:** si el alineamiento rápido estuviera apilando residuos no homólogos y subiendo la entropía en todas partes, un alineamiento mejor debería **bajar** la entropía de fondo. Sobre las mismas 483 secuencias la mediana del fondo **subió**, de 2,83 bits con `--auto` a **2,95 con L-INS-i**. No hay inflación de entropía que corregir: esta familia es así de variable en las columnas que el alineamiento contesta para la mayoría de sus miembros.

Queda en pie, eso sí, que el alineamiento del pipeline es `--auto` sobre 12.883 secuencias y que L-INS-i no escala a ese tamaño: 1.037 s para 483 secuencias, y el costo del alineamiento de pares crece con el cuadrado del número de secuencias. Que el resultado no dependa del algoritmo **en una muestra de 483 que cubre la diversidad** es la evidencia que se puede tener hoy, y es la que hay. No es una demostración de que no dependa de él en las 12.883.

#### La variabilidad fisicoquímica, que es la pregunta que puede rescatar el filtro

A un bolsillo le importan el volumen y el carácter de la cadena lateral, no cuál de los veinte es. La evidencia es propia: **AtfA y Ps1 difieren en cuatro posiciones de alcohol —M/F, I/L, V/I, L/F— y la razón C12/C16 no se mueve.** Entropía de identidad alta, cambio de volumen casi nulo. Una métrica de identidad cuenta esas cuatro como variación plena; una de volumen no.

Así que cada columna lleva ahora, al lado de la entropía de identidad: **entropía sobre cinco clases de volumen**, **entropía sobre cuatro clases de carácter** (hidrofóbico, polar, cargado, aromático), y **la dispersión de volumen en Å³**, que es la medida a preferir porque **no necesita ninguna frontera de clase** y por lo tanto no hay corte que justificar. Los volúmenes son los de Zamyatnin 1972; las fronteras de clase están en los cinco huecos más anchos de la lista ordenada de los veinte valores, o sea donde esos números se separan de verdad y no en cifras redondas elegidas a mano; las cuatro clases de carácter las fijó el dueño del proyecto y la asignación sigue a Taylor 1986, con los cuatro casos discutibles nombrados en el docstring (Y como aromático aunque también es polar, H como cargado, G como hidrofóbico, C como polar). Las cuatro constantes tienen fila en `data/parameters.csv`.

Comprobación de que las métricas hacen lo que se espera: una columna M/F/I/L —el caso de AtfA contra Ps1— da entropía de identidad **2,00** bits y de volumen **0,81**, con dispersión de **10,7 Å³**; una columna G/W/D/K da la misma identidad **2,00** y volumen **2,00**, con dispersión de **62,7 Å³**. La métrica de identidad no las distingue y las fisicoquímicas sí.

**¿Rankean distinto las posiciones de la literatura? Sí, y el volumen es la mejor de las cuatro. Pero no rescata el filtro.** Percentil de la mediana de las 16 posiciones de bolsillo que caen entre las 426 columnas bien ocupadas, por cada métrica:

| métrica | mediana del fondo | ranks del bolsillo | percentil de la mediana |
|---|---|---|---|
| identidad | 2,83 bits | 44-356 | **40,8 %** |
| **volumen** | 1,15 bits | **6-283** | **23,5 %** |
| dispersión de volumen | 28,9 Å³ | 14-316 | 30,5 % |
| carácter | 1,16 bits | 56-377 | **59,9 %** |

Tres cosas que salen de ahí:

1. **El volumen mejora, del percentil 41 al 23,5.** Es la señal que la métrica de identidad estaba diluyendo, y confirma tu razonamiento sobre AtfA y Ps1. Pero **sigue habiendo 100 de 426 columnas más variables en volumen que la posición de bolsillo mediana**: mejora el ranking, no separa las clases.
2. **Por carácter las posiciones de bolsillo son MENOS variables que el fondo** (percentil 59,9, al otro lado de la mediana). Es interpretable y tiene sentido físico: un bolsillo hidrofóbico se mantiene hidrofóbico, lo que varía es el tamaño de lo que lo tapiza. La firma observada no es "variable", es **varía en volumen y se conserva en carácter**.
3. **Y esa firma tampoco funciona como criterio.** Cruzando "entropía de volumen por encima de la mediana del bolsillo" con "entropía de carácter por debajo de la mediana del fondo" quedan 16 columnas de 426, y **capturan solo 3 de las 16 conocidas**. Las distribuciones se solapan demasiado: las medianas difieren (volumen 1,37 contra 1,15; carácter 1,09 contra 1,16) y los rangos se montan casi por completo.

**Y una advertencia de método sobre el punto 3, porque es el error en el que este tipo de análisis se cae:** ese cruce se eligió **después** de ver dónde caen las 16 y usando su propia mediana como corte. Es ajuste al conjunto de control y **no se puede reportar como poder predictivo**; vale como descripción de la firma y nada más. No hay un score combinado en el código, y no lo va a haber mientras el conjunto de control sean 16 posiciones de una sola proteína: ajustar dos cortes sobre 16 observaciones es el problema del clasificador que `docs/method_rules.md` prohíbe, otra vez.

**Conclusión: ninguna métrica de variabilidad, ni de identidad ni fisicoquímica, separa las posiciones de bolsillo del fondo en esta familia, y no es artefacto del alineamiento.** El Control B falla con las cuatro métricas, en los tres alineamientos y con el algoritmo preciso. La variabilidad entra en la Parte 3 como anotación y no como filtro, y quien quiera usarla como filtro tiene que explicar por qué, contra esta medición.

El deliverable chico es `data/derived/column_variability_literature.tsv`, las 21 columnas donde caen las 24 posiciones de la literatura (21 y no 24 porque A360 de Ma1 y G355 de AtfA comparten columna, y lo mismo los pares del motivo). La tabla completa de 15.769 filas queda en `results/17_column_variability.tsv`, que es material de trabajo. **Ningún umbral de entropía ni de ocupación existe en el código**: los cortes de 50 % y 90 % de arriba son estratos para leer la distribución, no filtros, y no hay fila para ellos en `data/parameters.csv` porque no deciden nada.

### El dímero, la interfaz, y el residuo que no es proteína: el resultado más importante de esta ronda

La pregunta era si un bolsillo toca la interfaz, porque entonces analizar una cadena sola es analizar medio sitio. **La respuesta es distinta en los dos cristales, y eso es el hallazgo.**

**En 6CHJ, no.** Ninguna de las 22 posiciones de la literatura queda a menos de **9,62 Å** de la otra cadena; la más cercana es H135. Las dos cadenas están medidas por separado y dan lo mismo. Así que para 6CHJ, **analizar una cadena sola no es analizar medio sitio** — al menos no para las posiciones conocidas. Para las *cavidades* la pregunta sigue abierta hasta que corra la detección, porque una cavidad puede extenderse hacia la interfaz aunque sus posiciones conocidas no lleguen, y la misma medición hay que repetirla sobre los residuos tapizantes.

**En 7NXG, sí, y con todo.** 7NXG es **I 4 2 2** y su dímero es **cristalográfico**, operador `2_655`, (−x+1, −y, z). Contra esa subunidad vecina:

| sitio de Ma1 | contraparte de AtfA | al vecino cristalográfico |
|---|---|---|
| **A360** | G352 | **3,03 Å** |
| **L356** | V349 | **3,81 Å** |
| **L363** | P353 | **4,05 Å** |
| **L14** | L14 | **4,43 Å** |
| F11 | F11 | 6,38 Å |
| F292 | M287 | 7,60 Å |

**Y las tres primeras son exactamente L356, A360 y L363: las mismas tres que no coincidían con el alineamiento y que yo había atribuido a la hélice que se mueve.** Hay entonces una tercera explicación que antes no estaba sobre la mesa, y es la más incómoda: **en 7NXG esa región está empaquetada contra un vecino del cristal.** Lo que yo leí como "la conformación cerrada" puede ser, en parte, empaquetamiento.

**Y el remate: parte de lo que ocupa ese espacio no es AtfA.** Superponiendo 6CHJ sobre 7NXG y preguntando qué hay donde Ma1 tiene su sitio de alcohol, el residuo más cercano del vecino en **L356** es **F−2**, a 4,00–4,43 Å según la cadena. Los residuos **−4 a 0 de 7NXG están anotados en el propio CIF como `expression tag`**: la secuencia es AYFAG y **no pertenece a AtfA**. Es un artefacto de clonado de la molécula vecina metido en la región del bolsillo del alcohol.

**Qué se puede afirmar y qué no.** Se puede afirmar que **la ausencia de la cavidad C2 en 7NXG tiene una explicación alternativa concreta y medida: el espacio está ocupado por el vecino cristalográfico, y en un punto por su tag de expresión.** No se puede afirmar que *por eso* no esté: distinguir "la hélice se cerró al unir sustrato" de "el empaquetamiento la empujó" necesita otra forma cristalina de AtfA, o la medición en solución que no existe. Lo que sí queda cerrado es que **la lectura que yo hice —C2 ausente porque la hélice se cierra al unir el acil-CoA— no es la única compatible con los datos, y la reporté como si lo fuera.**

**Consecuencia operativa, y va antes de CAVER:** sobre 7NXG, CAVER **tiene que** correr también sobre el dímero completo y compararse contra el monómero, porque cuatro posiciones de bolsillo están en contacto. Sobre 6CHJ el monómero alcanza para las posiciones conocidas, y se verifica igual para los residuos tapizantes cuando se tengan. **vollheyde2022 lo corrió por cadena separada**, así que esta pregunta no está resuelta en el paper publicado.

### El estado oligomérico NO está demostrado en solución

Es anotación de cristal, y conviene que quede escrito porque todo lo de arriba se apoya en qué es "la otra cadena".

**Lo que sí dice petronikolou2018:** 6CHJ fue cristalizada **"as a dimer"** en P2₁ y las dos cadenas son un **"non-crystallographic dimer"** — dos copias en la unidad asimétrica relacionadas por simetría **no** cristalográfica. Eso es una descripción del cristal y nada más.

**Que ese sea el homodímero biológico NO está medido.** Y el "biological assembly" que muestra el PDB lo genera **PISA**: es una **predicción**, no una observación.

- **petronikolou2018** purificó con exclusión molecular y **no reporta el estado oligomérico**. La anotación de 6CHJ lo dice sin ambigüedad: `_pdbx_struct_assembly_auth_evidence.experimental_support = none`.
- **vollheyde2022** intentó medirlo por **DLS y no pudo**, porque las partículas no eran homogéneas.
- Los dos ensamblados declarados como `dimeric` vienen de **PISA**, o sea de software sobre el cristal.
- Y los dos números que PISA deja en el archivo apuntan en contra: área enterrada **3.190 Å² en 6CHJ** y **3.640 Å² en 7NXG**, con el campo `MORE` en **−70** y **−15** respectivamente. (No doy por cerrada la definición exacta de `MORE`; lo anoto como lo que el archivo dice y como algo a verificar antes de citarlo.)
- **Y hay una discrepancia que vale anotar**: la deposición de **7NXG declara `experimental_support = 'gel filtration'`** para el dímero, mientras que el paper, según la lectura, no estableció el estado en solución. Una anotación de deposición que afirma respaldo experimental que el texto no sostiene es exactamente la clase de cosa que no se debe heredar sin mirar.

Así que **"el dímero" no es una cosa**: en 6CHJ es no cristalográfico y en 7NXG es cristalográfico, son **interfaces distintas**, y ninguno de los dos está demostrado en solución. Cualquier afirmación que dependa de la otra subunidad lleva esa salvedad.

### El control de reproducibilidad del pipeline estructural: PASA, y encontró un bug

vollheyde2022 reporta su propia superposición de AtfA contra Ma1, así que es un número publicado contra el que medirse. Corrido el 2026-12-08 con US-align sobre las dos cadenas de 6CHJ:

| | publicado | US-align, todos los pares | US-align, al mismo n que ellos |
|---|---|---|---|
| contra cadena A | 48 % id, **1,9 Å sobre 355** | 2,34 Å sobre 367 | **1,71 Å sobre 355** |
| contra cadena B | 49 % id, **1,9 Å sobre 356** | 2,55 Å sobre 371 | **1,61 Å sobre 356** |

**El criterio correcto NO es el RMSD, y yo lo había especificado mal.** El 1,9 Å publicado sale de **PyMOL 2.2.0a0**, que el paper cita para su Figura 2. US-align optimiza TM-score y alinea más residuos tolerando más desviación; PyMOL recorta outliers. **RMSD distintos sobre conjuntos distintos es lo esperado, no un problema**, y presentarlo como la prueba de que el pipeline anda era pedirle a dos métodos que den el mismo número.

**El control que sí decide es la CORRESPONDENCIA DE RESIDUOS.** Y pasa, limpio:

| debe caer sobre | cae sobre | distancia (centroide) |
|---|---|---|
| AtfA **H133** → Ma1 **H136** | H133 | **0,76 Å** |
| AtfA **D137** → Ma1 **D140** | D137 | **2,24 Å** |
| AtfA **G138** → Ma1 **G141** | G138 | **2,37 Å** |
| AtfA H132 → Ma1 H135 | H132 | 1,11 Å |

El motivo completo se corresponde, y de las 18 posiciones de bolsillo **14 se corresponden** con el residuo del alineamiento a 0,07–2,49 Å. **Las cuatro que no se corresponden son un resultado, no un fallo del pipeline**, y están tratadas abajo. Así que el pipeline anda aunque el RMSD difiera del publicado.

**Los dos números, dichos como lo que son.** La identidad reproduce exacto: **48,0 %** sobre la región alineada contra el 48 % publicado. El RMSD: **2,34 Å sobre 367 pares** (cadena A) y **2,55 Å sobre 371** (cadena B) con US-align, contra **1,9 Å sobre 355 y 356** con PyMOL. Recortando nuestra lista a los 355 mejores pares da 1,71 Å y a 360 da 1,94 Å, o sea que el valor de ellos cae dentro de nuestra curva — pero **eso es una comprobación de consistencia, no la reproducción del número**, porque elegir el n que hace coincidir el resultado es elegir el corte después de ver la respuesta. **Para comparar contra lo publicado de verdad hace falta correr PyMOL `super`/`align` sobre las mismas cadenas**, y ahí sí el número tiene que acercarse.

**PyMOL no está instalado y no entra en el env actual**: `pymol-open-source` choca con el pin de Python de `wsdgat`. En un env propio son **109 paquetes y 236 MB de descarga** (qt-main 50 MB, libllvm 43 MB), con 92 GB libres en disco. Está por debajo del umbral de 5 GB, pero crear un segundo env conda es una decisión sobre cómo queda organizado el proyecto, así que **no lo instalé**.

#### Qué números cambiaron al arreglar el lector, uno por uno

El bug corrompe centroides de cadena lateral, que es lo que usa todo el análisis de bolsillo, así que había que rehacer y decir qué se movió. Lo primero que hay que decir es **por qué el daño quedó acotado**: **6CHJ no tiene ninguna conformación alternativa** — los 6.425 átomos de proteína tienen `label_alt_id = '.'` y ocupancia 1,00. Las alternativas eran solo de 7NXG, seis residuos: R17, S231, R235, Q239, S340, D391.

**Nada de 6CHJ se rehace, y eso quedó verificado, no supuesto:** los 6.425 átomos de proteína de 6CHJ tienen `label_alt_id = '.'` y ocupancia 1,00. Así que **el RMSD de A contra B (0,52 Å), los desvíos por sitio (0,04–0,70 Å) y los factores B quedan en pie tal como los reporté.** Se rehizo **solo 7NXG**, que es donde estaban las seis alternativas: R17, S231, R235, Q239, S340, D391.

**La causa raíz, que es lo que explica todo lo demás:** el archivo tenía **396 residuos con CA cuando la proteína tiene 390**. Seis fantasmas. Y `L1`, la longitud con la que US-align normaliza el TM-score de la primera estructura, era **396 en lugar de 390**.

| número de 7NXG | antes | después | |
|---|---|---|---|
| **L1**, largo de 7NXG | 396 | **390** | **la causa de lo demás** |
| vs 6CHJ-**A**: RMSD / pares | 2,34 Å / 367 | 2,34 Å / 367 | igual |
| vs 6CHJ-**A**: **TM-score (TM1)** | 0,8695 | **0,8824** | **cambia** |
| vs 6CHJ-**B**: **RMSD / pares** | 2,61 Å / 372 | **2,55 Å / 371** | **cambia** |
| vs 6CHJ-**B**: **TM-score (TM1)** | 0,8761 | **0,8887** | **cambia** |
| identidad sobre lo alineado (`IDali`) | — | **0,480 / 0,469** | — |

El TM-score se mueve exactamente lo que predice la corrección de longitud: 0,8695 × 396/390 = 0,8829, contra el 0,8824 medido. O sea que **el cambio es aritmético y entendido**, no un número nuevo que apareció.

**Y un error de reporte mío, independiente del bug.** En la primera corrida leí mal la columna y reporté la identidad como **0,444 / 0,423**: ese es el campo `ID2`, identidad normalizada por la segunda estructura. El campo comparable con el 48 % publicado es **`IDali` = 0,480 / 0,469**, que es el que usé después. El 48,0 % que te di está bien; el 0,444 de la primera corrida estaba mal leído.

**Nada más se rehace porque nada más fue calculado antes del arreglo**: el mapeo de C4, las distancias al mirístico, la comparación por sitio y las de la interfaz del dímero se calcularon todas con el lector ya corregido.

Ninguno de los seis residuos con confórmero alternativo es posición de bolsillo ni del motivo, que es la razón de que solo se muevan los números globales. **Pero eso se sabe después de medirlo**: el bug era del tipo que no avisa, y si uno de los seis hubiera sido una posición de bolsillo el error habría entrado en silencio al deliverable.

### RETIRADO: el piso de cadena A contra cadena B no mide el ruido del método

**Yo escribí que comparar las dos cadenas de 6CHJ mide la reproducibilidad del método y que 0,20 Å era un piso. Es falso, y la retractación es del dueño del proyecto.** petronikolou2018 reporta que en **una** de las dos cadenas hay **densidad electrónica sin asignar adyacente a His136**, la histidina catalítica; probaron glicerol, MES y PEG y ninguno entra, y sospechan un **ligando co-purificado**.

Entonces las dos cadenas **no son dos medidas de lo mismo**. Son algo mejor: misma proteína, mismo cristal, mismos datos, mismo refinamiento, y **la única variable es esa densidad**. Es la medición más limpia disponible en el proyecto del efecto de un ligando sobre el bolsillo — lo contrario de un piso de ruido.

**Cuál cadena es NO se puede leer, y buscarlo en el texto está cerrado.** El dueño del proyecto verificó el PDF: el paper dice *"en una de las dos cadenas"* y **nunca la nombra**. Y en las coordenadas tampoco está, por definición: **densidad sin asignar significa que no se depositó ningún átomo ahí.** Así que no hay nada que leer ni en el paper ni en el archivo, y mis 403 contra ACS eran, además de un obstáculo, la pregunta equivocada.

**Se encuentra por medición.** Cuando CAVER corra **sobre las dos cadenas por separado**, la pregunta concreta es si **la cavidad junto a His136 difiere entre A y B**. Si difiere, esa diferencia es consistente con la densidad que reporta el paper, **y eso alcanza**: no hace falta identificar el ligando ni bajar mapas. Queda escrito **antes** de correr, como el resto de los controles de esta sección, así que no se puede elegir la interpretación después de ver el resultado.

Lo que el archivo da como contexto, y que no identifica la cadena: las dos difieren en residuos resueltos, **396 en A y 411 en B**, y los únicos heteroátomos son 6 cloruros y 39 aguas, ninguno modelado como el ligando sospechado.

(PDBe sirve los coeficientes del mapa si alguna vez se quiere mirar la densidad directamente. **Es una línea de trabajo aparte y no está abierta.**)

**Hasta que esa medición se haga, una comparación A contra B no se puede interpretar**, porque no se sabe cuál lado tiene el ligando.

**Y de acá en adelante, todo lo que se reporte de "6CHJ" dice de qué cadena salió.** `structural_matrix.tsv` tiene 44 filas y no 22 por eso: una por posición y por cadena, nunca promediadas.

**Y el control hizo lo que un control existe para hacer: encontró un bug.** US-align avisó `Duplicated residue 17, 231, 235, 239, 340, 391`. El lector de CIF estaba escribiendo las **conformaciones alternativas** como residuos repetidos, porque ignoraba `label_alt_id` y `occupancy`. Consecuencia concreta y silenciosa: el centroide de cadena lateral de esos seis residuos se promediaba sobre dos confórmeros, dando **un punto donde no hay ningún átomo**. Corregido: se queda el confórmero de mayor ocupancia, en `read_cif_chains` y en `read_pdb`.

### La comparación de Barney, rehecha sobre estructura para AtfA: 14 de 18 sirven, y dos equivalencias se caen

Esto **ya se pudo hacer**, sin Colab y sin predecir nada, porque **7NXG es AtfA resuelta**. Superponiendo 7NXG sobre 6CHJ con US-align y leyendo qué residuo de AtfA cae más cerca de cada sitio de Ma1 — y comparándolo contra lo que decía el alineamiento. **Las dos cadenas de 6CHJ dan la misma respuesta**, que es la reproducibilidad interna que se puede pedir acá.

**17 de 20 coinciden con el alineamiento, 3 difieren.** Pero la pregunta más dura no es si coinciden: es **a qué distancia del sitio cae el residuo que el alineamiento nombra**. Y ahí:

| sitio de Ma1 | el alineamiento dice | dónde cae ese residuo | el más cercano de verdad |
|---|---|---|---|
| 14 sitios | F11, L14, M21, G25, F27, F129, G141, I145, M287, V372, I398, L400, Q403, N406 | **0,07 a 2,48 Å** | el mismo |
| **A360** | **G355** | **7,57 Å** | G352 a 3,09 Å |
| **L356** | **Y351** | **10,33 Å** | V349 a 1,55 Å |
| L363 | I358 | **no está en el cristal** | P353 a 2,89 Å |
| L364 | I359 | **no está en el cristal** | G352 a 5,49 Å |

**El resultado que más cuesta: "A360 de Ma1 y G355 de AtfA son la misma posición" es falso, y lo veníamos arrastrando en las tablas.** Era una equivalencia de columna, y en el espacio los dos sitios están a **7,57 Å**. De ahí salía el recuento "18 columnas distintas porque A360 y G355 son la misma", y de ahí salía la nota de `mutations.csv` que decía "residuo equivalente a A360 de Ma1". Las dos quedan marcadas; la fila de G355I lleva ahora la medición y la refutación.

**L356 es peor en magnitud y más fácil de explicar**: el alineamiento pone ahí Y351, que está a **10,33 Å**. L356 es una de las dos columnas con 15-17 % de ocupación, las dos que trimAl borra. **El alineamiento falla exactamente donde ya sabíamos que estaba más vacío**, lo cual es coherente y es el peor lugar posible para haber construido una comparación.

**Y hay una explicación alternativa que no se puede descartar con lo que hay, así que no se descarta.** L356, A360, L363 y L364 están en la hélice que vollheyde2022 dice que **se mueve** entre los dos estados. 7NXG es la cerrada y 6CHJ la abierta. Entonces los 7,57 y los 10,33 Å pueden ser **el movimiento y no un error del alineamiento**. Distinguirlos necesitaría una AtfA en forma abierta, **que no existe**. La conclusión defendible es la más restrictiva de las dos: **en esas cuatro posiciones no se puede comparar AtfA con Ma1 ni por alineamiento ni entre estas dos estructuras**, y cualquier afirmación que las use queda en suspenso.

**Qué sobrevive de lo que ya estaba escrito.** De las cuatro diferencias de alcohol entre AtfA y Ps1, tres se sostienen estructuralmente —F292→M287 a 1,87 Å, V377→V372 a 0,90 Å, M405→L400 a 1,38 Å— y **una se cae, L363**. Ps1 no tiene estructura, así que su mitad sigue siendo del alineamiento y sigue siendo provisoria.

### El mirístico de 7NXG valida las posiciones de acil-CoA, y es independiente de todo lo nuestro

Esta es la mejor noticia de la lectura, y conviene ver por qué es fuerte. Las posiciones de acil-CoA de nuestra tabla salen de **mutagénesis en Ma1**, de la Figura 3 de mancipe2022 y de petronikolou2018. El ácido mirístico de **7NXG** está unido a **AtfA**, resuelto por **otro laboratorio**, en **otro cristal**, y nadie lo puso ahí mirando nuestra tabla. Si las posiciones que la mutagénesis señaló tapizan el lugar donde el ligando aparece, son dos caminos independientes dando el mismo resultado.

Medido el 2026-12-08, **dentro de 7NXG sola, sin mezclar los dos estados**, distancia de átomo pesado al mirístico, con la contraparte de AtfA determinada por superposición y no por offset:

| sitio de Ma1 | contraparte en AtfA | a los carbonos 7-11 | átomo | ¿contacto de van der Waals? |
|---|---|---|---|---|
| **G25** | G25 | **3,54 Å** | C8 | sí |
| **A144** | G141 | **4,12 Å** | C10 | sí |
| T132 | F129 | 3,73 Å | C11 | sí |
| A148 | I145 | 3,86 Å | C10 | sí |
| **Q27** | F27 | **4,58 Å** | C10 | **no, al límite** |

**G25 y A144 quedan en contacto con la parte media de la cadena acilo, que es lo que había que verificar.** A144 es la posición de petronikolou2018, donde A144F corre el perfil de producto 6,5 veces, y es la mutación puntual de mayor efecto registrado en el proyecto; que caiga a 4,12 Å del C10 del acilo unido explica el efecto en términos físicos y no solo estadísticos. **Cuatro de las cinco posiciones de acil-CoA tapizan el acilo.** Es validación estructural independiente, y es la primera vez en el proyecto que una posición identificada por ensayo se confirma por una medición que no viene de un alineamiento.

**Q27 es la excepción y queda anotada como tal**: 4,58 Å, afuera de 4,5 y adentro de 5, o sea en el borde de cualquier corte razonable. Es además una de las que siguen `solo_posicion_mutada`, sin número. Que esté al límite no la refuta ni la confirma; dice que el corte de distancia **sí es load-bearing para esta posición**, que es justamente lo que la Parte 2 pide reportar a 4, 5 y 6 Å en lugar de elegir uno.

Dos salvedades que no se omiten. La contraparte de A144 es G141 de AtfA, a **2,48 Å** del sitio de Ma1, que es el mapeo menos ajustado de los cuatro que dan contacto. Y 7NXG es la forma **cerrada**: el bolsillo del acilo es el que existe en ese estado, así que la medición es la correcta para acil-CoA y **no** se puede repetir el ejercicio para el alcohol, cuya cavidad no está en esta estructura.

### Parte 2 — el entorno del bolsillo desde la estructura (espera el control del 6CHJ)

#### 6CHJ y 7NXG son DOS ESTADOS CONFORMACIONALES, y eso reordena toda la Parte 2

Leído en vollheyde2022 el 2026-12-08. **No son dos proteínas cualesquiera que se parecen: son el mismo mecanismo en dos momentos.** Los autores proponen **6CHJ como la conformación abierta, sin acil-CoA**, y **7NXG como la cerrada, con acil-CoA**. La hélice α10 de AtfA / α9 de Ma1 se mueve hacia adentro al unir el sustrato, y la consecuencia es la que importa: **la cavidad C2, el bolsillo del alcohol, está AUSENTE en 7NXG.** CAVER da **4 cavidades en Ma1 y 3 en AtfA**.

**RETIRADO el 2026-12-08, por el dueño del proyecto, y la retractación es correcta: no se asigna un bolsillo a una estructura.** Lo que estaba escrito abajo —acil-CoA se define sobre 7NXG, alcohol sobre 6CHJ— **excluía datos medibles** y estaba mal planteado. Si una cavidad existe en un objeto y no en otro, eso **es el dato**, no una razón para mirar un solo objeto.

**El plan correcto: medir TODO en los tres objetos y reportar la matriz completa.** Los tres son **6CHJ cadena A, 6CHJ cadena B y 7NXG**, y cada cifra dice de qué estructura, qué cadena y qué estado salió. **Nada se fusiona ni se promedia entre estados**, y las diferencias son el resultado. Eso está hecho para las 22 posiciones de la literatura en `data/derived/structural_matrix.tsv`, 44 filas, con seis mediciones por fila. Las cavidades esperan a CAVER.

Lo que sigue abajo queda como registro de lo que decía el paper, **no** como criterio:

Así que no hay una estructura que sirva para las dos preguntas, y el plan se parte en dos:

| bolsillo | se define sobre | por qué |
|---|---|---|
| **pocket 1, acil-CoA** | **7NXG** | tiene el ligando real, **ácido mirístico** (`MYR`, 43 átomos, verificado en el CIF el 2026-12-08). Ahí el criterio de "residuos a 4-5 Å del ligando" **sí es aplicable** y no hay que detectar nada |
| **pocket 2, alcohol** | **6CHJ** | es la única abierta. En la cerrada la cavidad del alcohol **no existe**, así que buscarla ahí no es una detección difícil, es una pregunta mal planteada |

**Cada cavidad que se reporte tiene que decir de qué estructura y de qué estado conformacional salió, y no se mezclan.** Esto es la misma regla que "cada panel trae su propio control Ma1", un nivel más arriba: comparar un residuo de la forma cerrada con uno de la abierta es comparar entre controles distintos. `data/characterized/cavities.csv` lleva por eso las columnas `structure` y `conformational_state` en cada fila, y un test las exige no vacías.

**6CHJ no tiene ligando ni análogo**, y eso sigue valiendo para el bolsillo del alcohol: verificado el 2026-12-08, los únicos heteroátomos son **6 iones cloruro y 39 aguas**, y un cloruro es un aditivo de cristalización, no un análogo de sustrato. Así que para **pocket 2** la cavidad hay que **detectarla**. Para **pocket 1** no: el mirístico de 7NXG la define.

#### CAVER reemplaza a fpocket como criterio, y fpocket pasa a control independiente

vollheyde2022 publicó los parámetros **para estas dos estructuras exactas**, así que no hay ningún número que inventar — que es la diferencia entre reproducir un protocolo y elegir uno:

| parámetro | valor |
|---|---|
| versión | CAVER 3.0.3 |
| radio de sonda mínimo | 0,9 |
| shell depth | 4 |
| shell radius | 6 |
| umbral de clustering | 3,5 |
| bolas aproximantes | 12 |
| input atoms | solo `20_AA` |
| punto de partida | AbH133/AbS374 y MaH136/MaS379 |

Esos ocho van a `data/parameters.csv` con procedencia `literatura` cuando se corra, no antes. **El control es reproducir sus cuatro cavidades en Ma1 y tres en AtfA.** Si salen, el protocolo es reproducible. **Si no salen, se dice y no se ajusta ningún parámetro hasta que salgan**: mover un parámetro publicado hasta que la salida coincida es ajustar el método al resultado, y el número dejaría de ser de ellos sin dejar de citarse como si lo fuera.

**fpocket deja de ser el criterio y pasa a ser control independiente.** Sigue en `environment.yml`, sin instalar. Que dos detectores distintos coincidan en los residuos que tapizan una cavidad es evidencia de que la cavidad no es un artefacto de un algoritmo; que no coincidan es un resultado a reportar, no un empate a romper eligiendo el que convenga.

#### La Tabla S2, que no pude bajar

El material suplementario de vollheyde2022 interesa por la **Tabla S2**: las 25 WSD caracterizadas con su actividad WS y DGAT, que cruzada contra nuestras 24 diría cuáles están en las dos, cuáles solo en la de ellos, y si hay alguna discrepancia de actividad asignada. **Una discrepancia entre dos conjuntos curados es un hallazgo, no un error a tapar**, y es la razón de querer la tabla.

**No la pude bajar.** `pubs.acs.org` devuelve **403** a un cliente automático, tanto para la página del artículo como para el PDF suplementario directo. No es un enlace roto ni un paywall del suplemento —que es gratis—: es protección contra automatización. No insistí ni busqué una vía alternativa para saltearla. Queda como un paso que necesita una persona con un navegador.

#### Estado de CAVER: existe de línea de comandos, en la versión exacta, y NO necesita PyMOL

Corregido el 2026-12-08. Lo que escribí antes —que no estaba en conda, que la página no publicaba enlace seguible y que hacía falta un formulario— **era falso y salió de buscar mal**: busqué `href` sobre la página de descarga y los enlaces están en otra forma. Están publicados, son directos y no hay formulario:

| qué | dónde | peso |
|---|---|---|
| **CAVER 3.0.3, línea de comandos** | `caver.cz/fil/download/caver30/303/caver_3.0.3.zip` | **33,10 MB** |
| CAVER 3.0.2, línea de comandos | `.../caver30/302/caver_3.0.2.zip` | 31,76 MB |
| plugin de PyMOL 3.0.3 | `github.com/loschmidt/caver-pymol-plugin` | fuente, sin longitud declarada |
| openjdk 8, porque CAVER es Java | conda-forge | 88 MB |
| pymol-open-source, en env aparte | conda-forge | 236 MB, 109 paquetes |

Ninguno se acerca a los 5 GB; hay 92 GB libres.

**El hallazgo que simplifica todo: la versión de línea de comandos ES la 3.0.3**, la misma que usó vollheyde2022 con el plugin, y el plugin envuelve el mismo `caver.jar`. Así que **CAVER no necesita PyMOL**, y el pipeline usa la de línea de comandos, que es lo que corresponde: un plugin de GUI no se corre desde `pipeline.sh`.

**Instalado y verificado el 2026-12-08**: openjdk 8 (`1.8.0_514`) en el env `wsdgat`, y el paquete de CAVER 3.0.3 descargado y extraído — trae `caver/caver.jar` más sus jars de `lib/`, 1.160 entradas, ninguna ruta peligrosa. **PyMOL sigue haciendo falta, pero para otra cosa**: correr `super`/`align` sobre las mismas cadenas y compararse de verdad contra el 1,9 Å publicado.

#### Cuatro de los siete parámetros son defaults de CAVER, no decisiones de vollheyde2022

Verificado contra el manual el 2026-12-09, y es la diferencia entre citar un protocolo y atribuirle decisiones a quien no las tomó. Las siete filas están en `data/parameters.csv`:

| parámetro | valor | procedencia |
|---|---|---|
| `probe_radius` | 0,9 | `default_de_la_herramienta` |
| `shell_depth` | 4 | `default_de_la_herramienta` |
| `clustering_threshold` | 3,5 | `default_de_la_herramienta` |
| `number_of_approximating_balls` | 12 | `default_de_la_herramienta` |
| **`shell_radius`** | **6** | **`literatura`** |
| `starting_point_residue` | ver abajo | `literatura`, sin default |
| `include_residue_names` | `20_AA` | `literatura`, sin default |

**`shell_radius` es el único número que eligieron**, y por eso es el único que necesita justificación. El default es **3**; 6 es **el doble**. El manual dice qué está en juego: si `shell_radius` queda **por debajo del radio máximo de algún túnel, esos túneles se pierden**. Errar para arriba conserva túneles anchos, que es la dirección segura para un bolsillo que admite una cadena C16 — pero es una elección, y es de ellos. **Si las cuentas de cavidades no reproducen las suyas, este es el primer número a interrogar**, y interrogarlo significa reportar qué dan otros valores, **nunca moverlo hasta que la respuesta coincida.**

Yo había escrito que faltaba confirmar una clave llamada `input_atoms`. **No existe con ese nombre**: es `include_residue_names 20_AA`. Y la semántica importa: CAVER **primero selecciona todo lo que matchean los `include` y después saca lo que matchean los `exclude`**, así que `20_AA` admite solo los veinte aminoácidos estándar y deja afuera las aguas, **los 6 cloruros de 6CHJ y el ácido mirístico de 7NXG**. Eso es correcto para esta pregunta —se quiere la cavidad **donde entra** el ligando, no la cavidad tapada por él— pero es una elección y no un default neutro, y queda escrito.

#### El chequeo de MSE, hecho antes de correr, y da negativo

`20_AA` cubre **solo** las veinte abreviaturas estándar, y cualquier otra notación se cae **en silencio**. 7NXG se faseó por SAD con cristales de **selenometionina**: si el modelo depositado llevara **MSE** en lugar de MET, `20_AA` habría excluido **todas** las metioninas y CAVER **no avisa** — devolvería cavidades calculadas sobre una proteína con agujeros.

Medido el 2026-12-09: **7NXG tiene 187 átomos de MET y CERO MSE**; 6CHJ tiene 256 y cero; la cadena `MSE` no aparece ni una vez en ninguno de los dos archivos, y **no hay selenio** entre los elementos de ninguno (7NXG: N, C, O, H, S; 6CHJ: N, C, O, S, Cl). Así que el modelo depositado es MET genuina, `20_AA` alcanza, y **no hay que desviarse de vollheyde2022 en esta clave.** El chequeo valía igual: el modo de falla era silencioso.

Los cuatro puntos de partida también se verificaron presentes y con la identidad publicada: **6CHJ cadenas A y B llevan H136 y S379**, y **7NXG cadena A lleva H133 y S374**. El prefijo de cadena es parte del identificador, que el manual confirma, así que la cadena B se analiza con `B:` y nunca con `A:` — usar `A:` ahí analizaría dos veces la cadena A, y la diferencia entre las dos cadenas es justamente lo que se quiere medir.

#### El protocolo, verificado corriendo

`scripts/cavities/` tiene los tres configs y `run_caver.sh`. La invocación es la de vollheyde2022:

```
java -Xmx6000m -cp $CAVER/lib -jar $CAVER/caver.jar \
     -home $CAVER -pdb ./ -conf ./config.txt -out ./salida
```

`-Xmx6000m` es su "maximum Java heap size 6000", y es **una bandera de la JVM, no un parámetro de CAVER**: decide si la corrida termina, nunca qué encuentra. Va como recurso de corrida y **no** a `parameters.csv` como criterio. En esta máquina 6000m es casi toda la RAM (7,43 GB en un solo módulo), así que si la corrida se muere, esa es la razón y el arreglo es el segundo módulo.

Verificado el 2026-12-09 corriendo CAVER sobre una estructura de ejemplo del propio paquete: produce `summary.txt`, `analysis/tunnel_characteristics.csv` y `analysis/tunnel_profiles.csv`. La invocación anda.

#### Dos modos de falla silenciosa que aparecieron al correrlo, no al leerlo

**`load_tunnels yes` no calcula nada.** El config base que me pasaron llevaba `load_tunnels yes`, y con eso CAVER **carga túneles de una corrida anterior** en lugar de calcularlos. Sobre 6CHJ cadena A terminó diciendo **"Finished successfully"**, con `warnings.txt` **vacío**, y produjo **cero túneles** y ningún directorio `analysis/`. Un paso que no hizo nada y no se queja es peor que uno que falla. La clave correcta es **`load_tunnels no`**, verificada: con eso aparecen `summary.txt`, `analysis/tunnel_characteristics.csv` y `analysis/tunnel_profiles.csv`, y el log echa los parámetros leídos, que es además la forma de confirmar que `starting_point_residue A:136 A:379` se parseó.

**Y un bug mío que CAVER encontró, con consecuencia física directa.** Al correr avisó, en una sola línea fácil de pasar por alto:

> `Unknown VDW radius for element(s) Sg, Ce, Nd. Using radius of 2.0 A.`

Sg es seaborgio, Ce cerio, Nd neodimio. No hay nada de eso en una proteína: **mi escritor de PDB dejaba vacías las columnas 77-78**, el símbolo del elemento, y CAVER lo adivinaba del nombre del átomo — leyendo `SG` de cisteína como seaborgio, `CE1` de fenilalanina como cerio y `ND2` de asparagina como neodimio. A los tres les daba **2,0 Å** de radio de van der Waals en lugar de 1,8, 1,7 y 1,55.

**Una cavidad es una función de los radios atómicos**, así que esto no es cosmético: cambia la cavidad justo en los átomos que tapizan bolsillos — el azufre de cisteínas, los carbonos de anillos aromáticos, los nitrógenos de asparagina e histidina.

**Y el primer arreglo no alcanzó, que es la parte que vale anotar.** Llené las columnas 77-78 con el `type_symbol` del CIF, verifiqué que estaban escritas, volví a correr — y **el aviso seguía igual**. CAVER **ignora las columnas 77-78** y saca el elemento del **nombre del átomo**. El error real estaba en la justificación: la convención del PDB pone el símbolo del elemento **justificado a la derecha en las columnas 13-14** y el resto del nombre en 15-16, así que un elemento de una letra se escribe con espacio adelante — `" SG "`, `" CE1"`, `" CA "` — y solo uno de dos letras arranca en la 13. Mi `%-4s` escribía `"SG  "`, que deja `SG` en 13-14, y de ahí salía el seaborgio.

Arreglado de las dos formas, porque las dos están mal por separado: el elemento sale del `type_symbol` y **nunca se adivina**, `write_pdb` **falla** si le falta, y el nombre del átomo se justifica según el ancho del elemento. Es el segundo bug del mismo tipo que el de los altlocs —silencioso, encontrado por correr la herramienta y no por leer sobre ella— y el primer intento de arreglarlo fue el tercero: **un arreglo que no verifiqué contra la salida de la herramienta, y que no servía.**

#### El control de vollheyde2022 NO reproduce, y los parámetros quedan donde están

Corrido el 2026-12-09 sobre los tres objetos, con los siete parámetros publicados sin tocar, sin avisos de radio y sin excepciones:

| objeto | estado | clusters de túnel | publicado |
|---|---|---|---|
| **6CHJ cadena A** | abierta, apo | **17** | 4 en Ma1 |
| **6CHJ cadena B** | abierta, apo | **16** | 4 en Ma1 |
| **7NXG cadena A** | cerrada, con mirístico | **7** | 3 en AtfA |

**No reproduce, ni de lejos: 17 y 16 contra 4, y 7 contra 3.** Según la regla escrita antes de correr, **esto se dice y no se ajusta ningún parámetro.** `shell_radius` queda en 6 y los otros seis donde están.

**Tres explicaciones posibles, y no sé cuál es.** (1) Que "cavidad" en el paper no sea "cluster de túnel" de CAVER: pueden haber contado solo los significativos, o haber usado CAVER Analyst, que agrupa distinto. (2) Que falte algo de su configuración que el paper no reporta. (3) Una divergencia real. **Lo que no se puede hacer es elegir un corte que dé 4**, y hay uno a mano que es exactamente la trampa: en la cadena A los clusters 1, 2 y 3 tienen cuello de 3,79, 3,34 y 3,79 Å y el 4 se cae a **1,29 Å**, un acantilado limpio. Quedarse con "los anchos" daría 3, y moviendo el corte un poco daría 4. **Elegir el corte después de ver la respuesta es ajustar el método al resultado**, así que el número que queda reportado es 17.

#### Los hidrógenos: la comparación entre 6CHJ y 7NXG NO estaba medida igual

**6CHJ no tiene ningún hidrógeno y 7NXG tiene 3.059**, la mitad de sus átomos. Y yo corrí los tres objetos con el mismo config y comparé las salidas como si fueran comparables. **No lo eran.** `include_residue_names 20_AA` filtra por nombre de **residuo**, no de átomo, así que los hidrógenos de los aminoácidos estándar pasan enteros, y un hidrógeno ocupa espacio y angosta un túnel.

Y no es una diferencia de la biología sino del refinamiento: a 1,95 Å de resolución, que es la de 7NXG, los hidrógenos **no se ven** (hacen falta del orden de 1,2 Å o mejor), así que los de 7NXG son hidrógenos *riding* agregados en el refinamiento, una decisión de quien depositó, no un dato. **Comparar una estructura con hidrógenos riding contra una sin ellos es comparar decisiones de refinamiento.**

Medido el 2026-12-09, volviendo a correr 7NXG con los hidrógenos quitados y nada más cambiado:

| objeto | hidrógenos | clusters | cuello, top 3 |
|---|---|---|---|
| 6CHJ cadena A | 0 | 17 | 3,79 · 3,79 · 3,34 |
| 6CHJ cadena B | 0 | 16 | 3,61 · 3,60 · 2,71 |
| **7NXG, como se depositó** | **3.059** | **7** | **1,52** · 1,18 · 1,18 |
| **7NXG, sin hidrógenos** | 0 | **15** | **1,70** · 1,33 · 1,28 |

**Una de las dos cosas que te reporté era un artefacto y la otra sobrevivió.**

**Mal: "7 clusters en 7NXG contra 17 en 6CHJ".** Medido igual son **15 contra 17 y 16**, o sea prácticamente lo mismo. El contraste de cuentas que reporté era casi todo hidrógeno. Y eso también afecta la comparación con vollheyde2022: **no sabemos si ellos quitaron los hidrógenos**, así que el "7 contra 3" tenía un confundido más del que dije.

**Bien: la forma abierta tiene túneles anchos y la cerrada no.** 6CHJ llega a **3,79 Å** y 7NXG sin hidrógenos a **1,70 Å** — un factor de 2,2 — y quitar 3.059 hidrógenos movió ese número solo **0,18 Å**. Así que la diferencia de ancho **no es un artefacto de hidrógenos**, y esa parte queda en pie: es la primera evidencia de los dos estados que sale de una medición propia y no del paper.

**Regla, de acá en adelante: los hidrógenos se quitan de todas las estructuras antes de detectar cavidades**, y queda anotado como desviación deliberada de "tal como se depositó". Es la misma clase de regla que no mezclar estados conformacionales: dos objetos solo se comparan si se midieron igual. La cuenta de 7 queda registrada arriba para que no parezca que la de 15 fue la única que se hizo.

#### Las dos cadenas de 6CHJ difieren, pero el test queda confundido

El test pre-registrado era si la cavidad junto a His136 difiere entre A y B, porque petronikolou2018 reporta densidad sin asignar ahí en una de las dos. **Difieren**: 17 clusters contra 16, y el perfil de los anchos no es el mismo — la cadena A tiene tres por encima de 3,3 Å y después un acantilado, la B tiene **cuatro** por encima de 2,6 Å (3,61, 3,60, 2,64, 2,71).

**Pero el test está confundido y no identifica la cadena.** La cadena B **resuelve 411 residuos y la A 396**: quince residuos más de proteína cambian la superficie, y por lo tanto los túneles, **sin que haga falta ningún ligando**. Una diferencia en cavidades es lo esperado por esa sola razón. Así que la diferencia medida **es compatible con la densidad y también con el modelado desigual**, y no distingue entre las dos. Para que el test sirviera habría que comparar solo la región común, o mirar la densidad directamente — que es la línea de PDBe que está cerrada.

Queda anotado así: **medido, difiere, no concluyente, y la causa del confundido está identificada.**

#### Y tres bugs míos que esta corrida encontró

Van juntos porque son el mismo tipo: silenciosos, y ninguno aparece leyendo el código.

1. **`load_tunnels yes` no calcula nada** y termina diciendo "Finished successfully" con `warnings.txt` vacío. La clave es `no`.
2. **El nombre del átomo mal justificado** hacía que CAVER leyera `SG` como seaborgio y le diera 2,0 Å de radio en lugar de 1,8. Y **el primer arreglo no sirvió**: llenar las columnas 77-78 no alcanza porque CAVER las ignora.
3. **`write_pdb` escribía todas las cadenas como "A"**, así que el config de la cadena B, que pide `B:136 B:379`, no encontraba el punto de partida y CAVER tiraba un `NullPointerException` seguido de un mensaje engañoso que culpaba a `load_tunnels`. Ahora el identificador de cadena real va al archivo.

El tercero es el que más vale como advertencia: **el mensaje de error de CAVER apuntaba al parámetro equivocado**, y si le hubiera creído habría cambiado `load_tunnels` en lugar de arreglar el archivo.

**Y una limitación de CAVER que hay que tener presente para la matriz:** CAVER reporta **túneles** y su geometría —radio de cuello de botella, largo, curvatura, throughput— y **no reporta volumen de cavidad**. La matriz que pide "volumen por cavidad" no se puede llenar con CAVER. fpocket sí da volumen, así que **fpocket no es solo un control independiente: es el único de los dos que da esa columna**, y la matriz va a tener que combinar los dos diciendo qué número vino de cuál.

Cuando se corra: **no se elige un corte único.** Se reporta la lista de residuos que tapizan la cavidad a **4, 5 y 6 Å** y cuánto cambia entre las tres. Si cambia poco, el corte no sostiene nada y no hace falta justificarlo; si cambia mucho, el corte es un parámetro con consecuencia y va a `data/parameters.csv` con su derivación.

#### El control de la detección de cavidad, escrito ANTES de correrla

Vale igual para CAVER y para fpocket, y es el que decide si hay algo que cruzar. Se escribió antes de correr cualquiera de los dos.

Esto queda fijado acá para que no se pueda ajustar después de ver el resultado, que es la forma en que este tipo de análisis se rompe.

**6CHJ es apo**, así que un detector va a devolver **varias** cavidades, y rankearlas no es trivial: su puntaje combina descriptores geométricos y fisicoquímicos y no sabe nada de este sustrato. Por eso:

> **La cavidad que se use TIENE que contener las 18 posiciones de bolsillo de la literatura.** Si la cavidad mejor rankeada no las contiene, **la detección está mal y no hay nada que cruzar.**

Y las reglas de cómo se resuelve ese caso, decididas de antemano:

1. **Si la mejor rankeada las contiene**, se usa y se reporta su ranking y su puntaje.
2. **Si no las contiene pero otra sí**, se usa esa, y se reporta explícitamente **que no era la mejor rankeada, cuál era su puesto y cuál su puntaje**. Elegir la cavidad que contiene lo que se quería encontrar es legítimo solo si queda dicho que se hizo eso; presentarla como "la cavidad que detectó la herramienta" sería ocultar el paso.
3. **Si ninguna cavidad las contiene**, se para. No se baja el criterio, no se unen dos cavidades y no se amplía el radio hasta que entren. Se reporta que la detección falló sobre esta estructura y la Parte 3 no se hace.
4. **Las 18 no se cuentan sobre los lazos que el cristal no resuelve.** Las 18 están todas resueltas en 6CHJ con cadena lateral completa (verificado el 2026-12-08), así que el control es exigible sobre las 18 enteras y no hay excusa de dato faltante para ninguna.
5. **El criterio de "contiene" se fija antes**: la posición está entre los residuos que fpocket lista como tapizantes de esa cavidad, con el mismo corte de distancia con el que se reporta la lista. Se reporta a 4, 5 y 6 Å, así que el control se evalúa en los tres y se dice en cuáles pasa.

**Los lazos que 6CHJ no resuelve van marcados como no determinables, nunca omitidos:** 169-189, 217-224 y 296-307, 42 residuos de 455, y el último pegado a F292. Donde el cristal calla no se puede afirmar si el residuo tapiza la cavidad ni si no, que es la misma regla que `sin_dato` en el alineamiento aplicada a la estructura. Omitirlos los convertiría en "no tapiza", que es un dato faltante presentado como medido.

**Esta parte no empieza hasta que pase el control de `scripts/control_6chj/`.** Una cavidad leída de una estructura que nadie verificó no tiene respaldo, y si la predicción no reproduce el bolsillo de Ma1 nada de lo que salga de acá significa algo.

### pyKVFinder pasa a herramienta primaria, y CAVER queda midiendo otra cosa

**Por qué el cambio.** CAVER reporta túneles: una ruta desde un punto de partida hasta el solvente, con un radio de cuello y una longitud. **Nunca reporta volumen**, y no dice qué residuos tapizan una cavidad — para sacarlos de CAVER hay que elegir un corte de distancia de 4, 5 o 6 Å, que es justo el número por intuición que este proyecto no elige. pyKVFinder da **volumen, área y los residuos de interfaz directo**, así que el corte desaparece. Es paquete de Python, con salida en NumPy.

**CAVER no se borra y el hallazgo de abierto contra cerrado queda donde está**, reescrito como lo que es: una afirmación sobre el **encierro de la ruta** (cuello de 3,79 Å en la forma abierta contra 1,70 Å en la cerrada), no sobre el tamaño del bolsillo. Encierro y volumen son dos preguntas distintas.

**Los siete parámetros son defaults de pyKVFinder 0.9.7 y van a `parameters.csv` como `default_de_la_herramienta`, no como literatura.** Ningún paper publicó parámetros de pyKVFinder para 6CHJ ni para 7NXG, así que no hay nada que citar y no se afinó nada: los dos controles se corren contra los defaults y, si fallan, **los defaults no se mueven hasta que pasen**. `run_pykvfinder.py` verifica al arrancar que los defaults instalados sigan siendo los que la tabla dice, y para si cambiaron.

**El que descarta algo es uno solo y hay que recordarlo:** `volume_cutoff 5.0` — por debajo de 5,0 Å³ una cavidad se reporta como espacio vacío y no como cavidad. La más chica que quedó en los tres objetos mide 5,4 Å³, así que hoy no recorta nada visible, pero una posición que tapizara **solo** una cavidad por debajo del umbral se leería como que no tapiza ninguna. Es el modo de falla a tener en cuenta cuando una posición sale vacía.

**El ligando no entra, y eso tiene una consecuencia que hay que decir.** Solo se leen registros `ATOM`, así que quedan afuera las aguas, los 6 cloruros de 6CHJ y el ácido mirístico de 7NXG — la misma selección que `include_residue_names 20_AA` le daba a CAVER, y es la correcta para la pregunta: queremos la cavidad **donde entra** el ligando, no la cavidad tapada por él. Pero entonces **el volumen de 7NXG incluye el espacio que el mirístico realmente ocupa, y el de 6CHJ no incluye nada**, así que los 907,6 Å³ de 7NXG y los 476,9 Å³ de 6CHJ **no son comparables como «espacio disponible»**. Medir cuánto de esa cavidad es el ligando es una medición que falta y que se puede hacer.

### El control de mancipe2022 sobre 6CHJ: ADMITE DOS LECTURAS y no elijo

Corrido el 2026-12-09 con los defaults intactos sobre los tres objetos. Las 18 posiciones de bolsillo de Ma1 están **todas resueltas** en las dos cadenas y **todas con el residuo que la tabla declara** — 61 pares posición/objeto verificados contra el archivo, cero discrepancias de numeración.

**Lo que salió, sin interpretar:**

| | 6CHJ cadena A | 6CHJ cadena B | 7NXG cadena A |
|---|---|---|---|
| cavidades detectadas | 20 | 22 | 19 |
| la más grande | KAB, 476,9 Å³, 53 residuos | KAC, 434,4 Å³, 26 residuos | KAG, 907,6 Å³, 59 residuos |
| posiciones de alcohol (11) en la más grande | 9 | 3 | — |
| posiciones de acil-CoA (5) en la más grande | 5 | 0 (las 5 en KAM, 301,3 Å³) | — |
| H136 catalítica | en la más grande | en KAM | — |
| de las 18 de la literatura, en la más grande | 16 | 4 | — |

**La cadena A no separa el bolsillo del alcohol del de acil-CoA: es una sola cavidad.** KAB tapiza al mismo tiempo 9 de las 11 posiciones de alcohol, las 5 de acil-CoA y la histidina catalítica. Entonces **«cuántas caen en C2» no tiene respuesta en la cadena A**, porque no hay nada que sea C2 y no sea a la vez C1.

Las dos lecturas, las dos compatibles con lo medido:

1. **La cavidad grande es el canal entero (C1+C2 fusionadas).** Entonces el control pasa en el sentido que importa para el mapeo: 16 de las 18 posiciones medidas tapizan una cavidad detectada, L356 tapiza solo una propia de 24,2 Å³ y F292 no tapiza ninguna. La tabla por secuencia se puede construir.
2. **Las cavidades que devuelve la herramienta son las cavidades.** Entonces hay que identificar una con C2, y en la cadena A no existe ninguna que tenga el conjunto del alcohol separado del de acil-CoA: el control **falla por falta de un C2 contra el que medir**. En la cadena B sí hay separación, y ahí, leyendo C2 = KAC, los tres números son **3 en C2, 5 en otra cavidad, 3 en ninguna** (F292, V377, L408).

**Decidir cuál de las dos es la buena es decidir qué cuenta como equivalente a qué, y no lo hago solo.** Las dos cadenas del mismo cristal dan dos respuestas distintas, así que tampoco hay un desempate interno.

**El G355I de 7NXG, de paso:** G355, la posición que vollheyde2022 mutó y que pierde la formación de TAG, **no tapiza ninguna cavidad en la forma cerrada**. Está resuelta y es una glicina, como dice la tabla. Es consistente con que C2 esté ausente en 7NXG, pero consistente no es demostrado.

#### Por qué la diferencia entre cadena A y cadena B no es interpretable, con el número

El test pre-registrado era si la cavidad junto a His136 difiere entre las dos cadenas, porque petronikolou2018 reporta densidad sin asignar ahí en una de las dos. Difiere: en la cadena A está fusionada con todo el canal y en la B es KAM, de 301,3 Å³, separada. **Pero el test está confundido y ahora se puede decir cuánto.**

La cadena A **no resuelve 191-198 ni 341-348**, que la cadena B sí resuelve. Y de los 26 residuos de interfaz de KAC — la cavidad grande del lado del alcohol en la cadena B — **ocho son exactamente G191, L192, S193, G194, R195, Q196, L197 y G198**, los que a la cadena A le faltan. Es decir: casi un tercio de la pared de esa cavidad **no está modelada en la cadena A**. Con `probe_out` en 4,0 Å, un agujero así deja escapar la cavidad al solvente o la fusiona con la vecina. Los residuos que faltan quedan a 7,8-10,6 Å de las posiciones de bolsillo (F11 7,81; L356 8,18; L14 8,20; A360 8,92; H136 9,96; F292 10,60).

#### CORRECCIÓN del 2026-12-09: la densidad sin asignar no puede explicar esto, y la cuenta de residuos tampoco

Escribí que la diferencia A contra B era "igual de compatible con la densidad sin asignar que con dos modelos de distinta completitud". **Eso estaba mal, y por una razón que no admite discusión:** petronikolou2018 intentó ajustar glicerol, MES y PEG a esa densidad y no pudo, así que **no modeló nada ahí**. No hay átomos en el archivo. pyKVFinder y CAVER leen **coordenadas**, así que una densidad sin asignar es **invisible** para esta medición, y lo es por igual en las dos cadenas. No podía ser una de las dos explicaciones porque no es una explicación disponible.

**Pero la que quedaba tampoco sobrevivió.** La explicación por los residuos modelados —396 contra 411— la refuta el test de truncación de más abajo: con el **mismo** conjunto de 394 residuos, la cadena A sigue fusionando y la B sigue separando.

**Lo que queda, dicho con precisión:** la diferencia está en las **coordenadas** de los 394 residuos que las dos cadenas comparten, no en qué residuos se modelaron. Y ahí hay dos causas posibles que estos datos **no** separan:

1. **Variación conformacional ordinaria** entre dos copias de la unidad asimétrica.
2. **Un ligando co-purificado que desplaza cadenas laterales.** La densidad en sí es invisible, pero los residuos que un ligando empujaría **sí están depositados**, así que el efecto *indirecto* no está excluido — solo lo está verlo directamente.

**La medición que las separaría** y que no está hecha: desviación de centroide de cadena lateral entre A y B, residuo por residuo sobre los 394 compartidos, y ver si las desviaciones grandes se agrupan junto a His136 —compatible con un ligando ahí— o si están repartidas por toda la proteína.

#### mancipe2022 ya había publicado este artefacto, sobre esta misma estructura

Y lo dice de los mismos residuos. Texto literal del paper, leído del PDF el 2026-12-09:

> "A large void at the top of the binding pocket may represent part of the residues near G191 that are missing from the structure, and might be further probed in the future to provide evidence about their role in the absence of structural information related to these residues."

O sea: **los propios autores del control identificaron que los residuos que faltan cerca de G191 inflan el bolsillo en 6CHJ**. Y la cadena A es justamente la que no resuelve 191-198.

Esto **no decide la lectura por sí solo** —y el test de truncación de más abajo muestra que no es la causa de la fusión—, pero significa que la medición de la cadena A tiene un problema **identificado y publicado** por el grupo que hizo las mutaciones.

#### Vollheyde y Petronikolou tampoco promediaron las cadenas, y Vollheyde usó la B

Contexto que faltaba, verificado contra los dos PDF el 2026-12-09:

- **vollheyde2022 corrió las dos cadenas por separado y nunca las promedió**: la Figura 3 tiene un panel **c** para MaWSD1 cadena A y un panel **d** para la cadena B, y el texto reporta las dos superposiciones aparte ("48% identity … 355 aligned residues" para la cadena A, "49% … 356" para la B).
- **Y para las figuras de superficie interna y del bolsillo de acil-CoA usó la cadena B**: Figura 2b, "Inner surfaces of AbWSD1 and MaWSD1 **chain B**", y Figura 4a, "Superimposition of AbWSD1 … and MaWSD1 **chain B**".
- **petronikolou2018 muestra un monómero.**

Nadie publicó un promedio de las dos cadenas, y el único grupo que eligió una para mirar el bolsillo eligió la **B**. Eso no decide nada por sí mismo —es una elección de otros, no una medición— pero es el antecedente.

#### El test de truncación, pre-registrado el 2026-12-09 ANTES de correrlo

**Qué se saca, dicho antes:** la cadena B se trunca al conjunto exacto de residuos que resuelve la cadena A. Son **17 residuos**, y son estos: **MET1, GLY191, LEU192, SER193, GLY194, ARG195, GLN196, LEU197, GLY198, ARG341, HIS342, MET343, SER344, PRO345, GLU346, GLU347, ILE348**. Quedan 394 residuos y 3.140 átomos.

**Queda una asimetría de 2 residuos que no se puede sacar:** la cadena A resuelve 217 y 218, que la B no resuelve. Así que el conjunto de la A es 396 y la intersección es 394. Por eso se corre **también** la cadena A truncada a esos mismos 394 — no es una lectura más, es quitar el último residuo de diferencia para que la única variable sea la cadena.

**Ningún parámetro de pyKVFinder se mueve.** Lo que se trunca es la entrada.

**Las dos lecturas, fijadas antes del resultado:**

1. **Si la B truncada TAMBIÉN fusiona** → la fusión de la cadena A es el agujero, y la cadena B completa es la medición válida.
2. **Si la B truncada SIGUE separando** → la fusión no es por los residuos faltantes, hay otra causa, y hay que encontrarla antes de confiar en ninguna de las dos.

#### RESULTADO del test de truncación: se dio la lectura 2. La fusión NO es por los residuos que faltan

Corrido el 2026-12-09, los defaults de pyKVFinder sin tocar. Cuatro columnas, nunca promediadas:

| | 6CHJ cad. A (396 res.) | 6CHJ cad. A truncada (394) | 6CHJ cad. B (411 res.) | 6CHJ cad. B truncada (394) |
|---|---|---|---|---|
| cavidades | 20 | 21 | 22 | 20 |
| la más grande | KAB **476,9 Å³** | KAB **460,9 Å³** | KAC **434,4 Å³** | KAL **301,3 Å³** |
| cavidad compartida por una posición de alcohol **y** una de acil-CoA | KAB (476,9) | KAB (460,9) | KAM (301,3) | KAL (301,3) |
| posiciones de alcohol (11) en la más grande | **9** | **9** | 3 | **1** |
| posiciones de acil-CoA (5) en la más grande | **5** | **5** | 0 | 5 |
| H136 catalítica | en la más grande | en la más grande | en KAM | en la más grande |

**La cadena B truncada SIGUE SEPARANDO.** Su cavidad grande pasa a ser la de acil-CoA (301,3 Å³, las 5 posiciones de acil-CoA más H136 más I403, exactamente la KAM de la B completa), y el conjunto del alcohol sigue repartido fuera de ella. No se fusionó.

**Y la cadena A truncada sigue fusionando**, con los mismos 9 de 11 de alcohol y 5 de 5 de acil-CoA en una sola cavidad. Quitarle ASP217 y PRO218 le bajó el volumen de 476,9 a 460,9 Å³ y no cambió nada más.

**Las dos truncadas tienen el MISMO conjunto de 394 residuos y los mismos 3.140 átomos.** Misma herramienta, mismos parámetros, misma lista de residuos. Una fusiona y la otra no. **Así que la diferencia está en las coordenadas, no en qué se modeló**, y la explicación por completitud del modelo queda refutada por su propio test.

**Lo que el test sí mostró de los residuos que faltan:** no producen la fusión, pero **destruyen la cavidad grande del lado del alcohol en la cadena B**. KAC, de 434,4 Å³ y tapizada en ocho de sus 26 residuos por G191-G198, **desaparece** al truncar: A360 pasa a no tapizar ninguna cavidad, y lo que queda de ese bolsillo son KAG (31 Å³) y KAA (45 Å³). Es exactamente el "large void at the top of the binding pocket" que mancipe2022 atribuye a esos residuos faltantes, medido.

**Entonces, según lo pre-registrado: hay otra causa y hay que encontrarla antes de confiar en ninguna de las dos cadenas.** Ninguna de las dos mediciones está limpia: la A fusiona por una razón que todavía no sé, y la B tiene una cavidad de 434 Å³ que depende por completo de un lazo que la otra cadena no resuelve.

### El control de vollheyde2022 sobre 7NXG: PASA LIMPIO

**18 de los 20 residuos que el paper lista para C4 tapizan una sola cavidad, KAG, de 907,6 Å³ y 59 residuos de interfaz.** Incluye las dos posiciones que alguien mutó, V139 e I303. Las dos que no tapizan ninguna son **S300 y R380**, las dos resueltas y con el residuo correcto.

Esto es lo más fuerte que hay hasta ahora a favor del método: una cavidad publicada por otro grupo, con otra herramienta y otros parámetros, sale como **una** cavidad de pyKVFinder con los defaults y sin tocar nada. Y el punto de partida que vollheyde2022 usó para CAVER, S374, también tapiza KAG.

### La compuerta con los negativos medidos: las tres categorías por separado

Vuelta a correr el 2026-12-09 con las filas nuevas, defaults sin tocar. "En la más grande" es la cavidad de mayor volumen de cada objeto, que **no** es lo mismo que decir que esa cavidad es C2 — eso sigue sin decidirse.

| categoría de mancipe2022 | cad. A | cad. A trunc. | cad. B | cad. B trunc. |
|---|---|---|---|---|
| **alteran selectividad (11)** | 9 / 1 / 1 | 9 / 1 / 1 | 3 / 5 / 3 | 1 / 6 / 4 |
| **sin cambio significativo (3)** | 2 / 0 / 1 | 2 / 1 / 0 | 2 / 0 / 1 | 0 / 1 / 2 |
| **no ensayable, enzima inactiva (1)** | 1 / 0 / 0 | 1 / 0 / 0 | 0 / 1 / 0 | 0 / 1 / 0 |
| **tapiza y nunca se mutó (2)** | 1 / 0 / 1 | 1 / 0 / 1 | 1 / 0 / 1 | 0 / 0 / 2 |

*(en la más grande / solo en otra cavidad / en ninguna)*

**Los negativos medidos se comportan como los positivos**, que es la predicción que el control estaba hecho para chequear: 2 de 3 tapizan la cavidad grande en la cadena A y 2 de 3 en la cadena B, igual que los que sí alteran la selectividad. **Eso es información sobre el pipeline y no sobre la enzima**: un residuo puede tapizar una cavidad y no cambiar la especificidad al mutarlo, y el detector los encuentra igual. Si los negativos **no** hubieran aparecido, el detector estaría encontrando "lo que cambia la actividad" en vez de "lo que tapiza", que es otra cosa y sería un problema.

**F292 no tapiza ninguna cavidad en ninguno de los cuatro objetos.** Es una posición medida y cuantificada (F292M, Figura 2F) y está resuelta en las dos cadenas con la fenilalanina correcta. Es la falla más robusta de la compuerta y no se explica por truncación, por cadena ni por hidrógenos.

**Y los dos tapizantes que nadie mutó salen uno en cada cadena:** L10 no tapiza nada en la cadena A pero sí en la B, y F374 al revés. Las dos son las que mancipe2022 propuso desde la estructura y nunca se ensayaron.

### Las filas que faltaban, leídas del texto de mancipe2022 el 2026-12-09

El PDF del paper está en el disco del proyecto, así que el texto dejó de ser inaccesible y se pudo verificar. Lo que entró, y cómo:

**Tres negativos MEDIDOS**, que la tabla no tenía. Texto literal: *"Substitutions to A357, A359, and L364 selected in this study did not significantly alter substrate selectivity toward fatty alcohols in comparison to other residues of the pocket (results not shown)."* Son **A357V** y **A359I** (plásmidos `pWEMBa1-A357V`, BBP1601/1602, y `pWEMBa1-A359I`, BBP1738/1739) y **L364F**, que ya estaba cargada como "Pocket survey" y perdía el resultado.

**Un negativo medido no es lo mismo que una posición no ensayada.** Entraron con un valor de efecto propio, `sin_cambio_significativo`, y con la marca de que **los datos no están publicados** en `effect_type` (`specificity_unchanged_data_not_shown`), porque eso es lo que dice que no se pueden verificar contra nada.

**Un `nd` de manual: N411.** *"Modification of N411 to a valine residue resulted in an inactive enzyme that could not be assayed."* Efecto `no_ensayable_enzima_inactiva`. **No se lee como ausencia de efecto sobre especificidad**: no existe ninguna medición de especificidad para esa posición. Es la misma regla que `nd` en `enzymes.csv`, en otro lugar. Y por eso N411 queda como la **única** posición `sin_asignar` que queda: ningún ensayo informó nunca sobre ella.

**Y L364 dejó de ser `sin_asignar`.** Lo era porque no está en ninguna de las dos figuras digitalizadas — un hecho sobre la digitalización, no sobre el ensayo. El texto dice contra qué se ensayó.

**Los diecisiete tapizantes que lista el paper**, en `cavities.csv`: L10, F11, L14, M21, F292, A359, L363, L364, F374, V377, A403, L408 y N411, más L356, A357, A360 y M405. Dieciséis de los diecisiete llevan el residuo que 6CHJ tiene en esa posición. **L10 y F374 no tienen mutante en ningún paper que este repositorio cite**, así que entran como `cavidad_publicada_nunca_medida` con `effect = ninguno` — el espejo de los veinte de C4.

#### Dos discrepancias del propio paper: una se resuelve, la otra no

**A403 se resuelve, y contra el paper mismo.** La lista de tapizantes dice "A403", pero (1) la oración siguiente lista el residuo mutado como "I403", (2) la Table 1 del mismo paper da los plásmidos `pWEMBa1-I403A`, `-I403F` y `-I403L`, y (3) 6CHJ tiene ILE en 403 en las dos cadenas. Así que "A403" es un error en esa lista y el residuo es I403. **El texto literal del paper queda en `notes`** para que la corrección sea visible y reversible, no aplicada en silencio.

**M405A NO se resuelve.** Este repositorio tiene un perfil digitalizado para M405A citando mancipe2022, y **M405A no aparece en ninguna parte de ese paper**: ni en la Table 1, cuyos plásmidos para esa posición son `pWEMBa1-M405F` y `pWEMBa1-M405W` (los dos "see reference 28"), ni en el texto. O un panel está rotulado M405A y la Table 1 está incompleta, o la variante se leyó mal al digitalizar. **Hace falta la figura y queda marcado, no arreglado.**

**A148I fue para el otro lado:** la Table 1 no lista plásmido, pero el texto dice *"only A148 to isoleucine and A144 to phenylalanine…"*, así que la incompleta es la Table 1 y la fila está bien.

**Y la lista de acil-CoA quedó verificada sin cambios:** *"…that G25, Q27, T132, A144, and A148 constitute residues lining the binding pocket for fatty acyl-CoAs"* — son las cinco que ya estaban.

### Los modelos de ColabFold, y el piso de ruido medido ANTES de comparar con nada

Dos corridas de ColabFold 1.6.3 (commit `eb061aa`), AlphaFold 2, descomprimidas en `results/models/ma1_maquaeolei/` y `results/models/atfa_abaylyi/`. **Identificadas por secuencia y no por el nombre de la carpeta**: la consulta de Ma1 es idéntica carácter por carácter a A1TX06 (455 aa) y la de AtfA a Q8GGG1 (458 aa).

**Los dos `config.json` son idénticos byte a byte**, que es lo que pedía la regla de parámetros iguales para todas, y el único ajuste que se eligió en vez de heredar es **`num_relax = 1`**: el notebook en ese commit trae 0. Lo verifiqué bajando `AlphaFold2.ipynb` **en el commit exacto de la corrida**, no en el notebook de hoy, así que las trece filas `COLABFOLD_*` de `parameters.csv` dicen cuáles son defaults y cuáles no sin atribuirle a nadie una decisión que no tomó.

**`recycle_early_stop_tolerance` está en el archivo y vale `0.0`.** El notebook trae `"auto"`, y `config.json` registra que auto resolvió a 0.0 para estos monómeros. La consecuencia la confirma el log: los diez modelos reportan *"took ~200 s (3 recycles)"* con tolerancias por reciclado de 0,131 a 3,49, todas por encima de 0,0. **Ningún modelo cortó temprano y los tres reciclados corrieron siempre**, así que no quedó a suerte si dos corridas de la misma secuencia hacen lo mismo.

**Y los modelos no están en git**, porque un PDB lleva la secuencia dentro y `results*/` está en `.gitignore`. El registro queda en dos archivos chicos commiteados: `data/derived/models_manifest.tsv` (sha256 de los 32 archivos que el pipeline lee, 8 KB) y `data/derived/models_config.json` (los dos config completos, 4 KB). **Un hash no es dato de secuencia, que es lo que lo hace commiteable.**

#### El piso de ruido: los cinco modelos, no el rank_001

El rank_001 es casi un volado — los cinco caben en cuatro puntos de pLDDT y **ganó un modelo distinto en cada proteína** (Ma1 el `model_3`, AtfA el `model_4`). Así que corrí los **cinco** con los mismos defaults de pyKVFinder.

**Se usan los cinco unrelaxed**, y la razón va en el registro: con `num_relax = 1` ColabFold relajó el rank_001 y nada más, así que los cinco unrelaxed son los cinco que existen y usarlos deja **a los cinco medidos igual**. Mezclar un relaxed con cuatro unrelaxed metería la relajación adentro del ruido contra el que hay que medirla.

| | Ma1 | AtfA |
|---|---|---|
| cavidades | **19 a 28** | **21 a 28** |
| la más grande | **1.348,5 a 2.897,9 Å³** (factor 2,15) | **974,8 a 2.588,3 Å³** (factor 2,66) |
| posiciones que tapizan en 5/5 | 19 de 22 | 1 de 2 |
| en 4/5 | L356, A357, A359 | G355 |
| en 0/5 | ninguna | ninguna |

**Y acá está el resultado que importa: a nivel de posición el test está saturado y no discrimina nada.** En los modelos **todas** las posiciones de bolsillo tapizan **una sola cavidad enorme**, y 19 de 22 lo hacen en los cinco modelos — **incluidas D140 y F292, que no tapizan ninguna cavidad en el cristal.** Un test que da 5/5 para casi todo no puede distinguir un modelo bueno de uno malo, así que tampoco puede validar ninguno.

**A357 es la excepción informativa**: tapiza en 4 de 5, pero la cavidad que tapiza mide 28, 22, 294 y 2.898 Å³ según el modelo. O sea que **está en la cavidad grande en 1 de 5**. "Tapiza una cavidad" y "tapiza *la* cavidad" son dos preguntas distintas y esta posición las separa.

#### La escala, que es para lo que servía el piso

| | volumen de la cavidad más grande |
|---|---|
| 6CHJ cadena A (cristal) | 476,9 Å³ |
| 6CHJ cadena B (cristal) | 434,4 Å³ |
| los cinco modelos de Ma1 | 1.348,5 a 2.897,9 Å³ |

El modelo da entre **2,8 y 6,1 veces** el volumen del cristal. La dispersión entre modelos es **2,15 veces**. **Son el mismo orden de magnitud**, así que la diferencia modelo-cristal apenas supera el ruido entre modelos: al extremo bajo es 1,3 veces el ruido. **La comparación de volumen tampoco discrimina mucho**, y eso no se sabía antes de medir el piso.

**Y hay un confundido conocido que apunta en esa dirección:** el cristal **no resuelve** 169-198, 217-225, 296-308 ni 341-348, y una pared que falta drena la cavidad al solvente — ya está medido que la cavidad de 434 Å³ de la cadena B desaparece al quitarle G191-G198. Los modelos están completos. **La medición que separaría "el modelo infla el bolsillo" de "al cristal le falta pared" es truncar el modelo al conjunto de residuos que el cristal resuelve y volver a medir**, exactamente el mismo test que se corrió entre las dos cadenas. No está hecha.

#### pLDDT por residuo en las posiciones, sin umbral

En `data/derived/model_cavity_noise.tsv`, con mínimo, máximo y media sobre los cinco. Va de **69,6** (AtfA V139) a **98,1** (Ma1 Q27); entre las de Ma1, D140 es la más baja con 73,5 de media y A144 le sigue con 80,8. **No hay umbral de pLDDT en ninguna parte y nada se descarta por confianza**, que es lo que pide la regla; el número se reporta y se sigue.

**Tres de las 27 posiciones no tienen fila**, y es porque son de Ma2 (D145, H140, H141) y Ma2 no se predijo. Son 24 filas, no 27.

### El test de truncación del MODELO, pre-registrado el 2026-12-09 ANTES de correrlo

Mismo test ya validado entre las dos cadenas, ahora del modelo al cristal. **Qué se saca, dicho antes:**

| modelo | referencia | residuos que quedan | se sacan | cuáles |
|---|---|---|---|---|
| Ma1 (455) | 6CHJ **cadena A** (396) | 396 | **59** | 1, 169-198, 219-225, 296-308, 341-348 |
| Ma1 (455) | 6CHJ **cadena B** (411) | 411 | **44** | 169-190, 217-225, 296-308 |
| AtfA (458) | 7NXG cadena A (385 con número ≥ 1) | 385 | **73** | 166-217, 295-298, 357-366, 452-458 |

**Se trunca contra las dos cadenas de 6CHJ, no contra una.** Elegir cadena es justamente lo que está sin decidir, y cada comparación se hace contra la cadena a la que se compara, así que son dos columnas y no una elección. De 7NXG se descartan además los cinco residuos de la etiqueta de expresión (−4 a 0), que no existen en la proteína ni en el modelo.

**Los cinco modelos de cada proteína, no el rank_001.** Y ningún parámetro de pyKVFinder se mueve: lo que se trunca es la entrada.

**La dirección esperada, dicha antes del resultado:** al cristal le falta pared —169-198, 217-225, 296-308 y 341-348— y ya está medido que quitarle G191-G198 a la cadena B hace desaparecer una cavidad de 434 Å³, porque la cavidad drena al solvente y se achica. Entonces:

1. **Si el modelo truncado baja hacia el rango del cristal**, la diferencia era pared faltante y no que el modelo infle.
2. **Si NO baja**, el modelo infla por su cuenta, y eso es un problema distinto y peor.

**Y lo que la truncación NO arregla, que hay que decir antes de que parezca una solución:** a una secuencia nueva **no se le puede truncar nada**, porque no hay cristal al cual truncarla. **La truncación valida; no produce.** El entregable sigue necesitando una variable que discrimine sin cristal de referencia, y para eso está la profundidad.

### El resultado de la truncación del modelo, 2026-12-09: **las dos proteínas dan lecturas distintas**

Los cinco modelos de cada proteína, truncados a los residuos que resuelve cada cristal, mismos defaults de pyKVFinder. Lo que se truncó fue la entrada y nada más: 396 residuos / 3.155 átomos contra 6CHJ A, 411 / 3.270 contra 6CHJ B, 385 / 3.072 contra 7NXG — y los recuentos de átomos pesados del modelo truncado coinciden exactamente con los del cristal, que es el control de que la truncación hizo lo que decía.

| | cavidad más grande | cavidades |
|---|---|---|
| Ma1, cinco modelos completos | 1.348,5 – 2.897,9 Å³ (mediana 2.271,5) | 19-28 |
| Ma1, truncado a 6CHJ **A** | **354,5 – 1.135,7 Å³** (mediana 666,6) | 20-25 |
| Ma1, truncado a 6CHJ **B** | **354,5 – 1.087,6 Å³** (mediana 672,0) | 20-25 |
| 6CHJ A / 6CHJ B (cristal) | 476,9 / 434,4 Å³ | 20 / 22 |
| AtfA, cinco modelos completos | 974,8 – 2.588,3 Å³ (mediana 1.860,8) | 21-28 |
| AtfA, truncado a 7NXG | **1.001,2 – 1.832,8 Å³** (mediana 1.690,2) | 15-18 |
| 7NXG (cristal) | 907,6 Å³ | 19 |

**Ma1 da la lectura 1, y de forma limpia.** El rango truncado (354-1.136 Å³) **contiene** los dos valores del cristal (477 y 434), y la mediana baja de 2.272 a 667 Å³: un factor de 3,4. **La diferencia entre modelo y cristal era pared que al cristal le falta, no que el modelo infle.** Y no es solo el volumen: las posiciones que tapizan *la cavidad más grande* caen de 5/5 a 3/5 en el grupo del alcohol mientras el grupo del acil-CoA se queda en 5/5, o sea que **la saturación se rompe en parte** al reponerle al modelo la misma incompletitud del cristal.

**AtfA da la lectura 2.** Truncar le saca **más** residuos que a Ma1 — 73 contra 59, incluido un tramo de 52 (166-217) — y la cavidad **casi no se mueve**: la mediana baja de 1.861 a 1.690 Å³ y sigue siendo 1,1 a 2,0 veces los 907,6 Å³ del cristal. **Quitarle más pared no la drenó**, que es la dirección contraria a la esperada. Así que para AtfA la pared faltante no explica la diferencia y queda otro problema, sin identificar. Lo único que sí bajó es el número de cavidades, de 21-28 a 15-18.

**Las dos proteínas no se promedian ni se elige una.** Son dos objetos y dos estados conformacionales distintos — 6CHJ abierto, 7NXG cerrado con mirístico — y el resultado es que el test discrimina en el abierto y no en el cerrado.

**Y lo que la truncación no arregla, dicho otra vez porque es lo que importa:** a una secuencia nueva no hay cristal al que truncarla. Esto valida; no produce.

### La profundidad, y la pregunta que el entregable necesitaba: **la respuesta literal es NO, y hay otra cosa**

`pyKVFinder` calcula profundidad e hidropatía por punto de cavidad y hasta ahora solo se usaba pertenencia y volumen. Las dos se prendieron el 2026-12-09 (`include_depth`, `include_hydropathy`, las dos `False` por default y las dos en `parameters.csv` como decisión y no como default), sobre los 3 cristales, los 10 modelos y los 15 truncados. **Las dos columnas del PDB exportado se identificaron por aislamiento, no leyendo el docstring**: corriendo solo profundidad la ocupación queda en 1,00 y el B-factor trae la profundidad; corriendo solo hidropatía el B-factor queda en 0,00 y la ocupación trae la hidropatía. **B-factor = profundidad, ocupación = hidropatía**, y la hidropatía existe **solo en los puntos de superficie**: en los interiores no hay valor, y un valor ausente se deja vacío y nunca se escribe 0.

**La pregunta era si las posiciones con evidencia bioquímica están más profundas que el resto de los residuos que tapizan la misma cavidad. No lo están.** En la cavidad de 476,9 Å³ de 6CHJ cadena A, las 18 posiciones de la literatura tienen profundidad mediana **0,72 Å** contra una mediana de fondo de **1,80 Å** (máximo 13,90) sobre los 53 residuos de interfaz: **percentil 36,8**, o sea *menos* profundas que el residuo medio de su propia pared. La profundidad **no marca "tiene evidencia publicada"**, y un criterio de profundidad no habría encontrado estas posiciones.

**Pero separa otra cosa, y es más útil que lo que se preguntó: separa los dos sitios de sustrato dentro de la única cavidad fusionada.**

| 6CHJ cadena A, cavidad KAB de 476,9 Å³ | profundidad mediana | percentil mediano | n |
|---|---|---|---|
| posiciones que gobiernan el **alcohol** | **0,6 Å** | **32** | 11 |
| posiciones que gobiernan el **acil-CoA** | **9,0 Å** | **81** | 5 |

**Sin solapamiento: la posición del alcohol más profunda es más superficial que la del acil-CoA más superficial.** Y eso es exactamente la distinción que la pertenencia **no puede** hacer en la cadena A, donde los dos grupos tapizan una sola cavidad y por eso la compuerta de mancipe quedó con dos lecturas. El sitio del acil-CoA está en el fondo y el del alcohol en la boca del mismo canal.

**Tres advertencias, y la primera es la que le pone techo a la idea.** `governs` se lee **del ensayo** —qué sustrato se varió en qué figura— y nunca de la estructura, así que la agrupación no es circular por ese lado; pero que el sitio del acil-CoA caiga más hondo que el del alcohol puede ser una consecuencia trivial de la química, porque el tioéster tiene que llegar al centro catalítico. **Entonces esto no demuestra que la profundidad vaya a ordenar posiciones nuevas cualesquiera**, solo que ordena estas dos clases en este objeto. Segunda: **la profundidad por residuo se lee en el punto de cavidad más cercano**, que es la única regla que no necesita un radio elegido; sesga a los residuos de pared hacia valores bajos, y la alternativa —la profundidad máxima entre los puntos a menos de *r* Å— **necesita un *r*, que es un criterio y no se elige acá.** Tercera: la hidropatía va en la misma dirección pero separa peor —alcohol mediana **−1,09** (−1,42 a −0,64) contra acil-CoA **−0,49** (−0,64 a +0,87), con la media de la cavidad en −0,59—, **los dos rangos se tocan en −0,64**, y el lado del alcohol graso sale *más hidrofílico*, que es contraintuitivo y probablemente sea el mismo artefacto de la boca: los puntos superficiales están al lado del solvente.

**En los modelos completos el orden se desarma.** La separación alcohol/acil-CoA sin solapamiento se da en **1 de 5** modelos; en 2 de 5 las posiciones del alcohol salen *más profundas* que las del acil-CoA (percentil 92 y 93 contra 69 y 81). En la cavidad inflada la profundidad se mezcla.

**En los modelos truncados vuelve el orden del cristal.** El grupo del acil-CoA queda en percentil **77 a 91 en los cinco**, el del alcohol entre 0 y 40, y no hay solapamiento en 3 de 5 (los otros 2 quedan con una sola posición de alcohol o ninguna, así que no hay con qué comparar). **La truncación recupera el volumen y el orden de profundidad a la vez**, que son dos lecturas independientes apuntando a lo mismo.

**Lo que esto deja decidido y lo que no.** Queda que la profundidad **no** sirve como criterio para encontrar posiciones con evidencia, y que **sí** distingue bolsillo de alcohol de bolsillo de acil-CoA dentro de una cavidad fusionada, en el cristal abierto y en los modelos truncados. Lo que no queda resuelto es el único camino que el entregable necesita: **en un modelo completo, que es todo lo que hay para una secuencia nueva, el orden no se sostiene.** Ninguna de las salidas posibles de ahí es una decisión de este documento.

### ¿El pLDDT es proxy de "el cristal no resolvería esto"? Corrido el 2026-12-09: **ordena casi perfecto y no corta limpio**

El razonamiento que lo motiva: el cristal no resuelve esos residuos porque están **desordenados**, y AlphaFold predice desorden como pLDDT bajo. Si los residuos que el cristal no resuelve son los de pLDDT más bajo, **el recorte deja de necesitar cristal** y el entregable vuelve a ser posible para una secuencia nueva. Los datos ya estaban: el pLDDT por residuo está en la columna B-factor, que la truncación preserva byte a byte justamente para esto.

El estadístico principal **no usa ningún umbral**: el AUC es la probabilidad de que un residuo que el cristal no resuelve tenga pLDDT más bajo que uno que sí resuelve, empates como medio. 0,5 es no saber nada, 1,0 es separación perfecta.

| comparación | no resueltos: mediana (rango) | resueltos: mediana (rango) | AUC (5 modelos) | ¿corte perfecto? |
|---|---|---|---|---|
| Ma1 vs 6CHJ **A** (59 contra 396) | 41,1 a 65,2 (26,5-87,9) | 93,7 a 94,8 (40,8-98,8) | **0,966 - 0,980** | no, en ninguno |
| Ma1 vs 6CHJ **B** (44 contra 411) | 39,3 a 57,9 (26,5-81,2) | 93,5 a 94,4 (31,2-98,8) | **0,973 - 0,992** | no, en ninguno |
| AtfA vs 7NXG (73 contra 385) | 63,3 a 74,1 (32,9-89,7) | 92,9 a 94,9 (32,7-98,8) | **0,925 - 0,960** | no, en ninguno |

**Ninguna de las dos lecturas pre-registradas se dio pura, y hay que decirlo así.** No es la lectura 1 —no existe ningún valor que separe los dos grupos sin error en ninguno de los quince modelos— y no es la lectura 2 —las distribuciones no se solapan en el sentido que mataría la idea, están **fuertemente ordenadas**: medianas de 39-74 contra 93-95, un hueco de 20 a 55 puntos, con AUC de 0,93 a 0,99. **Lo que hay es un orden casi perfecto y colas que se tocan.**

Dónde está el solapamiento, en los dos sentidos, porque ninguno se esconde: entre 24 y 41 de los 44-59 no resueltos de Ma1 están por encima del *mínimo* de los resueltos (que baja a 31-57, o sea que el grupo resuelto tiene su propia cola baja), y entre 18 y 83 de los ~400 resueltos están por debajo del *máximo* de los no resueltos (81-88). En AtfA es más extremo: **los 73 no resueltos están todos por encima del mínimo resuelto**, porque ese mínimo es 32,7.

**El corte, que no elijo: existe, con error, y se mueve.** El que menos residuos coloca mal en cada modelo cae en **47,4 a 74,8** para Ma1 contra 6CHJ A — **27 puntos de corrimiento entre modelos de la misma proteína**, que es un resultado sobre el pLDDT como criterio y no un detalle. En el mejor caso (Ma1 rank_002 contra 6CHJ B) un corte en 68,8 deja afuera **2 de 44** no resueltos y arrastra **12 de 411** resueltos; en el peor (Ma1 rank_003 contra 6CHJ A) uno en 47,4 deja afuera **27 de 59** y arrastra solo 3. **Los dos errores no se pueden minimizar a la vez y la elección entre ellos es una decisión, no un cálculo.**

**El bonus: NO explica lo de AtfA.** La hipótesis era que el pLDDT separara en Ma1 y no en AtfA, y por eso una diera lectura 1 y la otra lectura 2 en la truncación. **No es así: AtfA separa casi igual de bien** (AUC 0,925-0,960 contra 0,966-0,992 de Ma1). Así que el pLDDT identifica bien los residuos que 7NXG no resuelve **y la cavidad del modelo de AtfA igual no se drena al quitarlos.** La causa de la lectura 2 de AtfA sigue sin identificar, y ahora con una explicación menos.

**Y lo que dije de que eso "ya necesita un corte" estaba mal: barrer no es elegir.** La curva completa está abajo. `data/derived/plddt_vs_crystal.tsv` tiene las quince filas de este test.

### El barrido de cortes de pLDDT, 40 a 90 de a 5, sobre los diez modelos: **hay una cuenca de 10 puntos en Ma1 y ninguna en AtfA**

110 estructuras recortadas por pLDDT, 110 corridas de pyKVFinder con los mismos defaults, y al lado como referencia los mismos números del recorte **por cristal**. La pregunta era si el resultado es plano en un rango o si hay acantilado. **La respuesta es una tercera cosa: hay una cuenca con paredes de los dos lados.**

Desacuerdo del recorte por pLDDT contra el recorte por cristal, por modelo y después la mediana de los cinco:

| corte | Ma1: error de volumen | Ma1: diferencia en posiciones con evidencia | AtfA: error de volumen |
|---|---|---|---|
| 40 | 255 % | 1 | 8 % |
| 50 | 130 % | 1 | 7 % |
| 60 | 134 % | 1 | 9 % |
| **65** | **21 %** | **0** | 19 % |
| **70** | **12 %** | **0** | 30 % |
| **75** | **17 %** | **0** | 61 % |
| 80 | 54 % | 3 | 75 % |
| 90 | 90 % | 17 | 94 % |

**En Ma1 el recorte por pLDDT reproduce el recorte por cristal entre 65 y 75, y en ningún otro lado.** Tres cortes seguidos con 12-21 % de error de volumen y **cero** diferencia en cuántas posiciones con evidencia tapizan la cavidad grande — contra 130-255 % por debajo de la cuenca y 54-90 % por encima. Y lo reproduce **modelo por modelo**, que es más fuerte que reproducir la mediana: el recorte por cristal da 21, 9, 21, 20 y 7 posiciones en los cinco modelos, y el recorte a pLDDT 70 da 21, 6, 21, 21 y 7. **Acierta incluso cuáles son los dos modelos que se desarman** (rank_002 y rank_005) y cuáles no.

**Entonces el corrimiento de 27 puntos sí importa, pero no por lo que parecía.** El corte que mejor separa resueltos de no resueltos cae en 47,4-74,8 según el modelo, y **47,4 está afuera de la cuenca**: ahí el volumen se equivoca por 130 %. **Son dos objetivos distintos** —separar residuos resueltos de no resueltos, y reproducir la cavidad— y el óptimo de uno no es el óptimo del otro. La cuenca es lo que importa para el entregable, y tiene 10 puntos de ancho.

**En AtfA no hay cuenca, y la razón es que el recorte no hace nada.** El desacuerdo ya es del 7-8 % en el corte 40, o sea **antes de recortar nada**, y crece monótono desde ahí. Es la lectura 2 otra vez, ahora barrida: ningún corte de pLDDT mejora nada en AtfA porque la cavidad es grande con pared y sin pared. Y los 907,6 Å³ del cristal no se reproducen en ningún corte: lo más cerca es 80, donde ya quedan 0-1 posiciones con evidencia de 2 y el volumen cayó a 165-744 Å³.

**Lo que la cuenca NO reproduce es el orden de profundidad.** En la cuenca el orden alcohol-más-superficial-que-acil-CoA se da en 1 de 3 modelos comparables (en 75, en 0 de 3), contra 3 de 4 con el recorte por cristal. Los dos indicadores gruesos —volumen y pertenencia— coinciden en la cuenca; el fino no. Y por debajo de 65, donde el volumen se equivoca por 130 %, el orden se da en 2 de 5: **ni el régimen malo ni la cuenca reproducen el orden del cristal de forma confiable.**

**Y falta un número que la cuenca no cierra:** el recorte por cristal da una mediana de 667 Å³ contra los **476,9** del propio cristal, o sea un 40 % de más que la truncación nunca cerró. La cuenca reproduce **el modelo truncado por cristal**, que es la referencia que se pidió; **no** reproduce el cristal. Son dos cosas y la tabla las separa.

**La cuenca se adopta ENTERA, no un punto de ella.** La regla no es "recortar a 70": **cada estructura se procesa a 65, 70 y 75, se reportan los tres, y toda posición cuya respuesta cambie entre ellos queda MARCADA.** Tres corridas en vez de una no cuestan nada y la incertidumbre viaja con el resultado en lugar de esconderse dentro de un parámetro — lo mismo que ya se hace con los cinco modelos, las dos cadenas y los dos recortes; colapsar justo acá sería inconsistente. En `parameters.csv` va como **rango, `derivado_de_los_datos`**, con la derivación escrita: la cuenca sale del barrido contra el recorte por cristal y **su ancho es el margen dentro del cual la respuesta no cambia.**

**La cuenca contra cada cadena por separado, que es la réplica que faltaba reportar:**

| corte | cadena A: volumen / posiciones | cadena B: volumen / posiciones |
|---|---|---|
| 60 | 134 % / 1 | 132 % / 1 |
| **65** | **21 % / 0** | **26 % / 1** |
| **70** | **12 % / 0** | **17 % / 1** |
| **75** | **17 % / 0** | **17 % / 1** |
| 80 | 54 % / 3 | 54 % / 3 |

**Los tres mejores cortes son los mismos tres contra las dos cadenas**, con el mínimo en 70 contra A (12 %) y en 75 contra B (17 %). **Pero esto NO lleva la cuenca de n=1 a n=2**, y decirlo sería contradecir una regla que este proyecto ya tiene escrita: **las dos cadenas de 6CHJ no son réplicas independientes** — mismo cristal, misma celda, mismos datos de difracción y posiblemente restringidas una a la otra en el refinamiento. Lo que sí son es dos conjuntos distintos de residuos resueltos (396 contra 411) con coordenadas distintas, que en el test de truncación se comportaron **al revés** una de la otra, así que la coincidencia prueba que la cuenca no depende de cuál de los dos conjuntos se tome. **Sigue validada en una sola proteína**, y se va a aplicar a secuencias metagenómicas al 14-23 % de identidad.

**Y el límite por modelo, que la mediana esconde: el rank_001 se desvía +134 %, +103 % y +65 % en los tres cortes de la cuenca**, mientras los otros cuatro quedan entre −23 % y +21 %. La cuenca es una propiedad de **la mediana de cinco modelos**, no de cada modelo — y el rank_001 es justamente el modelo sobre el que corre el control positivo.

**LAS DOS APROXIMACIONES, JUNTAS, QUE ES LA ÚNICA FORMA HONESTA DE LEER EL 12 %:** el recorte por pLDDT reproduce **el recorte por cristal** con 12-21 % de error, y el recorte por cristal da una mediana de **667 Å³ contra los 476,9 Å³ del cristal** — o sea que reproduce bien algo que ya está un 40 % corrido, y los dos errores se suman en la misma dirección.

`data/derived/plddt_sweep.tsv` tiene las 125 filas: 110 del barrido y 15 de referencia.


### Las diez posiciones del Evolutionary Trace de Galván *et al.*: medidas, no cargadas

El análisis rvET de ese manuscrito identificó diez posiciones, y **ninguna fue mutada ni ensayada por nadie**: salen de comparar puntajes de conservación entre alineamientos estructurales de bifuncionales y de WS, con un corte del propio trabajo de 2,5 veces de diferencia en rvET. Seis son más conservadas en **bifuncionales** —en AbWSD1: **Arg234, Pro379, Ser291, Pro395, Arg107, Glu15**; las mismas en la enzima 150478: Arg252, Pro404, Ser309, Pro420, Arg114, Glu15— y cuatro más conservadas en **WS**, en numeración de la enzima 144528: **Leu270, Asp77, Arg116, Gly310**. Dato del propio trabajo que hay que arrastrar: con modelos de **ESMFold2** las primeras cinco se repiten y **Glu15 cae por debajo del corte (2,01)**, así que Glu15 depende del predictor.

**No están cargadas todavía**, porque necesitan un nivel de evidencia propio y distinto —no son `medida_en_laboratorio` ni `candidata_estructural_nunca_medida`, que es para las que propone este pipeline— y porque `sources.csv` exige un DOI por fuente y el manuscrito no tiene. Las dos cosas son decisiones del dueño del proyecto.

**Lo que sí se midió, que sale gratis: AbWSD1 es WP_004922247, que es Q8GGG1, que es 7NXG.** Las seis posiciones traen en 7NXG exactamente el residuo que el manuscrito declara —E15, R107, R234, S291, P379, P395, las seis— así que **la numeración queda verificada** antes de leer cualquier otra cosa.

| posición | 7NXG (cristal cerrado) | los cinco modelos de AtfA |
|---|---|---|
| **Glu15** | no tapiza ninguna cavidad | ninguna, en los cinco |
| **Arg107** | no tapiza ninguna cavidad | ninguna, en los cinco |
| **Arg234** | solo cavidades chicas (77,3 y 41,0 Å³) | solo chicas (34-122 Å³), en los cinco |
| **Ser291** | no tapiza ninguna cavidad | **la cavidad grande en los cinco**, superficial (0,0-1,2 Å, percentil 0-35) |
| **Pro379** | la grande (C4, 907,6 Å³), profundidad **0,00 Å**, percentil 0 | la grande en 2 de 5; cavidades de 22-57 Å³ en los otros 3 |
| **Pro395** | la grande, profundidad **8,67 Å**, percentil **53** | **la grande en los cinco**, 7,91-10,24 Å, percentil **81-89** |

**El grupo de referencia del mismo objeto, que es lo que hace legible la columna de profundidad:** de los veinte residuos C4 publicados por vollheyde2022, los dieciocho que tapizan KAG tienen profundidad mediana **0,99 Å** (rango 0,00-8,25) y percentil mediano **8,5** — o sea que **el C4 publicado es la parte superficial de KAG**, y la cavidad de 907,6 Å³ se extiende a una zona honda cuya pared no está en esa lista. **Pro395, con 8,67 Å, es más profunda que los dieciocho**: está en la continuación honda de la cavidad, más allá de la pared que el paper describe. Eso es información nueva sobre su propio resultado.

**Y lo que esto NO hace, que es lo que se esperaba de él.** No se puede traducir percentil de profundidad a "qué sitio gobierna", porque **el eje alcohol/acil-CoA se midió en Ma1 (6CHJ cadena A) y en AtfA no existe**: AtfA tiene dos posiciones con evidencia publicada, V139 y G355, y ninguna está asignada a un sustrato. Ponerlas en el eje de Ma1 exigiría equiparar posiciones de AtfA con posiciones de Ma1, que es precisamente lo que quedó refutado para A360/G355. **Tampoco verifica el "near the detected cavity" del manuscrito**, por dos razones: "near" no es "tapiza", y la cavidad del manuscrito es la de un modelo de AbWSD1 mientras 7NXG es el cristal **cerrado**, donde el bolsillo del alcohol está ausente. Que Glu15 y Arg107 no tapicen nada en seis objetos es compatible con estar cerca; "cerca" no se midió y necesitaría una distancia elegida.

### Por qué AtfA da la lectura 2: **AlphaFold predijo la conformación ABIERTA de las dos proteínas**

La candidata que faltaba en la lista. **7NXG es la conformación cerrada, con ácido mirístico unido, y AlphaFold predijo la proteína sin ligando.** Quitarle pared a una estructura abierta no la cierra, así que si el modelo está abierto ninguna truncación va a reproducir una cavidad cerrada. Ma1 calza: su cristal es el **abierto** y su truncación funcionó.

**Medido de dos formas, y las dos dicen lo mismo.**

**Primero, global, con US-align.** El modelo de AtfA contra **7NXG, que es su propia proteína** (94 % de identidad en el alineamiento): RMSD **2,54-2,59 Å**. Contra **6CHJ, que es otra proteína** (48 %): RMSD **1,79-2,22 Å**. **Ajusta mejor al cristal abierto de otra proteína que al cerrado de la suya**, en los cinco modelos. El TM-score va al revés y por poco (0,913-0,919 contra 7NXG, 0,888-0,910 contra 6CHJ), y esa discrepancia **es el dato**: el TM-score está normalizado por longitud y no se deja mover por unas pocas desviaciones grandes, el RMSD sí. Que uno diga "parecido" y el otro "peor" significa que el ajuste global es bueno **con regiones de desviación grande**, que es la firma de una diferencia conformacional local y no de un modelo malo.

**Segundo, por residuo, sin alineamiento ninguno**, porque un modelo contra el cristal de su propia proteína se corresponde por número de residuo. Superposición de Kabsch sobre los CA de los residuos que las dos resuelven, y después la desviación de cada residuo:

| | desviación mediana global | ventana de 10 residuos peor |
|---|---|---|
| AtfA contra 7NXG (cerrado) | **1,16 Å** | **290-299: 9,34 Å**, 350-359: 8,18 Å, 330-349: 7,5 Å |
| Ma1 contra 6CHJ A (abierto) | 1,13 Å | 190-199: 18,00 Å, 200-219: 9,6-9,9 Å |
| Ma1 contra 6CHJ B (abierto) | 1,22 Å | 190-199: 12,47 Å, 200-219: 9,3-9,8 Å |

Las ventanas malas de Ma1 son **169-219**, que es justo el borde del lazo que el cristal no resuelve: ruido de una región desordenada, no un cambio de estado. Las de AtfA incluyen **350-359**, que es la hélice que vollheyde2022 reporta que se mueve entre los dos estados (α10 de AtfA / α9 de Ma1).

**Y en las posiciones, que es donde se ve sin ambigüedad:**

| posición | desviación modelo-cristal (mediana de 5) |
|---|---|
| AtfA V139 (centro catalítico) | **1,10 Å** |
| AtfA 352 | 6,18 Å |
| **AtfA G355** (la de G355I que pierde TAG) | **8,33 Å** |
| AtfA 356 | **11,06 Å** |
| Ma1 H136 (centro catalítico) | 1,07 Å |
| **Ma1 L356, A357, A359, A360, L363, L364** | **1,46 - 2,13 Å** |

**El modelo de AtfA coincide con su cristal en todas partes menos en esa hélice, donde se va 6 a 11 Å; el modelo de Ma1 coincide con su cristal también ahí, 1,5 a 2,1 Å.** Las dos predicciones pusieron la hélice donde la tiene el cristal **abierto**. En Ma1 eso es acertar; en AtfA es predecir el estado que no sirve para la pregunta.

**Eso explica la lectura 2 completa**, y de paso por qué ningún corte de pLDDT la arregla: el problema no es pared de más, es que la hélice está en otro lugar. **Y es una limitación general que hay que escribir sin suavizarla: AlphaFold predice UNA conformación, y para una proteína con estados abierto y cerrado puede predecir el que no responde la pregunta.** Para el entregable significa que una secuencia nueva va a venir con la conformación que el predictor elija, sin aviso y sin forma de saber cuál es sin un cristal de esa misma proteína. `data/derived/model_conformation.tsv` tiene las 5.960 filas por residuo.

Dos salvedades: 7NXG no resuelve 357-366, así que **parte de la hélice que se mueve falta en el cristal cerrado** y la ventana 350-359 se mide sobre 7 residuos de cada modelo, no 10; y la ventana 290-299 de AtfA, que desvía más todavía (9,34 Å), **no** es esa hélice y no tiene explicación por ahora.

### La correspondencia de posiciones contra las dos cadenas de 6CHJ: **coinciden 22 de 22, en los cinco modelos**

El test que pediste antes de construir la tabla encima: si el modelo de la **misma** proteína ya discrepa entre cadenas, una secuencia nueva va a discrepar más. Los cinco modelos de Ma1, superpuestos con US-align sobre 6CHJ cadena A y sobre 6CHJ cadena B, y las correspondencias comparadas posición por posición.

**No discrepa ninguna.** Las 22 posiciones de Ma1 que tienen estructura — las otras dos de las 24 son de Ma2, que no tiene — dan **el mismo residuo contra las dos cadenas en los cinco modelos**, y las 22 caen sobre **su propio número de residuo**, que es lo que debe dar para un modelo de la misma proteína. Las distancias medianas son 0,66-1,33 Å y la máxima 3,15 Å.

**Una sola marca, y es la regla de empate funcionando:** en el rank_003, H136 tiene su propio residuo a 3,02 Å y F11 a 3,16 Å, o sea dos residuos dentro de 0,5 Å, así que el script la deja **sin asignar** en vez de elegir. Pasa igual contra las dos cadenas, así que no es una discrepancia entre cadenas sino el criterio de ambigüedad disparando donde corresponde.

**Lo que esto NO dice:** que la correspondencia de una secuencia **nueva** vaya a coincidir entre cadenas. Un modelo de Ma1 contra el cristal de Ma1 es el caso fácil — 100 % de identidad — y lo que se midió es que el procedimiento no inventa diferencias donde no hay ninguna. La prueba contra una proteína distinta ya está hecha para AtfA y ahí sí hubo discrepancias, que es de donde salió la refutación de A360/G355.

### Las diez posiciones del rvET, cargadas

Con las tres respuestas: valor **`conservacion_publicada_nunca_medida`** en `pocket.py`, con las dos obligaciones del paralelo —tiene que citar `source_id` y lleva `effect = ninguno`—; fuente **`galvan2026`**, el año del nombre del archivo (19-11-26) y no el mtime del sistema, que es de hoy y solo dice cuándo llegó el archivo a ese disco; y el DOI resuelto como pediste: **`doi = manuscrito_inedito`** más `file_sha256`, `file_name` y `file_date`. El validador acepta esa exención **sólo** con el hash de 64 caracteres y los dos campos, y lo dice así: un requisito que fuerza a inventar un identificador es peor que uno que admite "no existe, y acá está cómo identificarlo igual". El día que se publique, se reemplaza por el DOI real.

Van en **`data/characterized/conservation_positions.csv`** y **no** en `cavities.csv`, a propósito: esa tabla registra pertenencia a una cavidad y estas filas no afirman ninguna. Las cuatro en numeración de la enzima 144528 (Leu270, Asp77, Arg116, Gly310) **no tienen estructura resuelta ni mapeo hecho**, así que su columna `protein` queda vacía y no se pueden medir acá.

**Y las dos que no tapizan nada, que es un hallazgo y no una nota al pie.** Medidas en once objetos —el cristal 7NXG, los cinco modelos y los cinco truncados— con la identidad de residuo verificada contra 7NXG en las seis antes de leer nada:

| posición | en 11 objetos |
|---|---|
| **Glu15** | **no tapiza ninguna cavidad en ninguno** |
| **Arg107** | **no tapiza ninguna cavidad en ninguno** |
| Arg234 | sólo cavidades chicas (29-122 Å³), en los once |
| Ser291 | la cavidad grande en los 10 modelos; **ninguna en el cristal** |
| Pro379 | la grande en el cristal (boca, prof. 0,00 Å) y sólo en 3 de 10 modelos |
| **Pro395** | **la grande en los once**, 6,5-10,2 Å de profundidad, percentil 52 en el cristal y 74-94 en los modelos |

Con la salvedad que ya estaba: **"near" no es "tapiza"**, y 7NXG es el estado cerrado, donde el bolsillo del alcohol está ausente — y ahora además sabemos que los modelos de AtfA están en el estado abierto, así que los once objetos son dos estados y no uno. Dicho eso, **que dos de las seis no toquen ninguna cavidad en ningún objeto es información sobre ese resultado**, y el manuscrito dice "most of these residues", no todas.

### AtfA sí tiene salida computacional, y no es la que dije

Escribí que un modelo cerrado de AtfA "requeriría predecir con ligando, que AF2 no hace". **Lo de AF2 es cierto y la conclusión era falsa: AlphaFold 3 predice con ligandos, es su función principal, y el AlphaFold Server es gratis para uso no comercial.** Así que AtfA no está sin salida: está sin esta corrida.

**Lo que haría falta**, y es manual y lo decide el dueño del proyecto: predecir **AbWSD1 con ácido mirístico** en el AlphaFold Server, bajar el modelo, y repetir sobre él la truncación y el barrido. **Si ese modelo da la conformación cerrada, AtfA pasa de "causa identificada sin acción posible" a un segundo caso de prueba de la cuenca** — que es exactamente lo que falta, porque hoy está validada en una proteína sola.

Dos cosas que van anotadas al lado, no después: los términos del AlphaFold Server dicen que su salida **no puede usarse en herramientas de docking o screening**, y la detección de cavidades no es ninguna de las dos **pero está cerca y hay que leer los términos antes de publicar, no antes de correr**; y ese modelo sería **AF3 mientras los diez actuales son AF2**, así que **no entra al mismo conjunto**: va como objeto aparte, etiquetado, igual que el cristal abierto y el cerrado no se promedian.

### El control positivo, corrido el 2026-12-09 sobre el relaxed rank_001 recortado a 65, 70 y 75

Hidrógenos quitados **después** de relajar: la relajación agregó 3.591 (Ma1) y 3.711 (AtfA), y se fueron todos leyendo el `type_symbol`. Dos pasos independientes, en ese orden.

**Ma1 — y acá el control mide lo que debe medir, porque el modelo está en la conformación que su cristal tiene.**

**Las 22 posiciones tapizan una cavidad en los tres cortes, y ninguna queda MARCADA**: la pertenencia es idéntica a 65, 70 y 75. Eso es la primera aplicación de la regla de la cuenca entera, y da cero posiciones marcadas.

**Lo que el recorte NO arregla**: **D140 y F292 no tapizan ninguna cavidad en ninguna de las dos cadenas del cristal y sí tapizan una en el modelo, en los tres cortes.** Las dos discrepancias conocidas sobreviven al recorte.

**Y lo que sí cambia con el corte es la profundidad, que es justo la variable que discrimina.** A360 pasa de 10,9 a 9,8 a 4,0 Å (percentil 84, 76, 41) entre 65, 70 y 75; L364 de 11,1 a 10,5 a 3,8 Å. **La pertenencia es estable en la cuenca y la profundidad no**, así que la regla "marcar lo que cambie" necesita, para la profundidad, una tolerancia — y una tolerancia es un criterio. **No la elijo.**

**Y hay un resultado que obliga a parar antes de leerlo como bueno:**

| objeto | alcohol | acil-CoA | ¿separan? |
|---|---|---|---|
| 6CHJ cadena A (cristal) | p32 (n=11) | p81 (n=5) | **sí, sin solapamiento** |
| modelo, sin recortar | p93 (n=13) | p69 (n=5) | no, y **al revés** |
| modelo a **65** | p87 | p65 | no, y al revés |
| modelo a **70** | p70 | p86 | no, solapan |
| modelo a **75** | **p58** | **p91** | **sí, sin solapamiento** |

**El orden alcohol/acil-CoA del cristal aparece sólo en 75.** A 65 está invertido, a 70 solapa. **Los tres cortes de la cuenca no son equivalentes para esta variable**, y la cuenca se derivó de volumen y pertenencia, no de ésta. **Quedarse con 75 porque da la respuesta linda es exactamente lo que la regla de trimAl prohíbe**, así que lo reporto y no elijo.

**AtfA — se lee aparte, y declarado: el modelo está en la conformación equivocada.** Sólo hay dos posiciones con evidencia. **V139** tapiza en el cristal y en los tres cortes. **G355 no tapiza ninguna cavidad en el cristal cerrado y tapiza una en el modelo en los tres cortes**, a 2,5 Å y percentil 34-44. Eso es **consistente con lo medido antes** —el modelo es el estado abierto, donde C2 existe, y el cristal es el cerrado, donde está ausente— y por eso **el control positivo de AtfA no mide si el modelo reproduce el cristal: mide la diferencia entre dos conformaciones.** No se promedia con el de Ma1 ni se cuenta en la misma línea.

**El control gratis de `num_relax`, que sale limpio.** Relaxed contra unrelaxed del **mismo** modelo, sin recortar: la cavidad más grande baja **7,8 %** en Ma1 (2.408,2 → 2.219,8 Å³) y **8,3 %** en AtfA (2.588,3 → 2.373,2 Å³), **ninguna posición entra ni sale** de ella (21 y 2 en los dos casos) y la profundidad se mueve 0,68 Å de mediana (máximo 2,15 Å). **Un 8 % está por debajo del piso de la cuenca (12-21 %) y muy por debajo del factor 2,15 entre modelos**, así que la decisión de relajar uno solo **no es de lo que dependen estos números** — que es la única razón por la que los cinco unrelaxed servían como piso de ruido. Una diferencia menor que queda anotada: el modelo relajado trae un **OXT** terminal que el no relajado no tiene, y pyKVFinder le asigna un radio de O genérico (1,69 Å) con un aviso; es un átomo de 3.618.

`data/derived/positive_control_depth.tsv` tiene las 123 filas.

#### La contradicción del corte 75, reconciliada midiendo: **la decide UNA posición**

El barrido (cinco unrelaxed) dio 0 de 3 modelos con el orden en 75; el control positivo (relaxed rank_001) lo dio. Mismo corte, resultado opuesto, dos diferencias posibles: la relajación y el modelo.

**Primero, un hecho que cierra la mitad de la pregunta antes de medirla: los cinco modelos relaxed no existen.** `num_relax = 1`, así que ColabFold relajó el rank_001 y nada más, y en todo el disco hay **dos** PDB relaxed, uno por proteína. Correr el orden en "los cinco relaxed" no se puede hacer; relajar los otros cuatro es una corrida nueva y una decisión, no un dato que ya esté ahí.

**Lo que sí se puede separar, y lo que dice: no es la relajación ni es el modelo. Es que el criterio sí/no lo deciden dos posiciones sueltas.**

| objeto | volumen | alcohol: mediana (máx) | acil-CoA: mediana (mín) | ¿separan? |
|---|---|---|---|---|
| unrelaxed p65 | 1557 Å³ | p80,8 (máx p98,7) | p65,4 (mín p47,4) | no |
| **relaxed p65** | 1443 Å³ | p86,7 (máx p96,0) | p65,3 (mín p45,3) | no |
| unrelaxed p70 | 1355 Å³ | p62,7 (máx p98,7) | p78,7 (mín p60,0) | no |
| **relaxed p70** | 1245 Å³ | p70,4 (máx p91,5) | p85,9 (mín p62,0) | no |
| unrelaxed p75 | 1099 Å³ | **p56,7** (máx p77,6) | **p88,1** (mín p71,6) | **no** |
| **relaxed p75** | 997 Å³ | **p57,6** (máx p71,2) | **p90,9** (mín p75,8) | **sí** |

**Las medianas son las mismas** —56,7 contra 57,6 en el alcohol, 88,1 contra 90,9 en el acil-CoA— **y la bandera es opuesta.** Porque la bandera compara el **máximo** de un grupo con el **mínimo** del otro, o sea dos posiciones de las dieciocho: en el unrelaxed el alcohol más profundo es **L408 a p77,6** contra **A144 a p71,6**, 6,0 puntos de solapamiento; en el relaxed **L408 cae a p62,1**, el alcohol más profundo pasa a ser A359 a p71,2 contra el mismo A144 a p75,8, y queda un hueco de 4,5 puntos. **Una posición se movió 15,5 puntos al relajar y dio vuelta la respuesta mientras las medianas se movieron 1 punto.**

Así que **el resultado de 75 no existe como propiedad del corte**: existe como propiedad de dónde cae L408. Y de paso: **el criterio de "separan sin solapamiento" es frágil por construcción** y no sirve para decidir nada acá.

**Y la tendencia monótona es del rank_001 sola.** Puesta la curva de los cinco, 40 a 90, con los dos percentiles y no con un sí/no:

| corte | rank_001 | rank_002 | rank_003 | rank_004 | rank_005 |
|---|---|---|---|---|---|
| 40 | 91,7 / 68,8 | 92,9 / 88,1 | 28,6 / 85,7 | 18,8 / 81,2 **sí** | 35,2 / 93,2 **sí** |
| 55 | 80,8 / 65,4 | 60,7 / 93,4 | 38,1 / 85,7 | 22,9 / 88,6 **sí** | 32,8 / 92,5 **sí** |
| 65 | 80,8 / 65,4 | — / 75,0 (0 alcohol) | 38,5 / 92,3 | 23,5 / 88,2 **sí** | — / 83,9 (0) |
| 70 | 62,7 / 78,7 | — / 61,5 (0) | 41,3 / 92,1 | 24,5 / 81,1 **sí** | — / 83,3 (0) |
| 75 | 56,7 / 88,1 | — / 64,3 (0) | 40,0 / 91,7 | 24,5 / **75,5 → no** | — / 80,8 (0) |
| 80 | 47,6 / — (0 acil-CoA) | 38,5 / — (0) | 23,4 / 83,0 **sí** | 0,0 / 77,8 no | — (0) |
| cristal | 20,8 / 77,1 **sí** | 0,0 / 78,1 **sí** | 38,8 / 91,0 no | 21,6 / 78,4 **sí** | — (0) |

**El rank_001 converge al cristal de forma monótona y es el único que lo hace.** El **rank_004 separaba de 40 a 70 y deja de separar justo en 75** — la tendencia contraria. El **rank_003** no separa nunca dentro de la cuenca y su mediana de alcohol **sube** (28,6 → 40,0) en vez de bajar. Los **rank_002 y rank_005 pierden las trece posiciones de alcohol** de la cavidad grande a partir de 65, porque su cavidad grande se desarma a 325 y 389 Å³: por eso el "0 de 3" contaba **un n distinto en cada corte**.

**Y pasado 75 la pregunta no mejora ni empeora: se queda sin datos.** En 80 el rank_001 conserva las trece de alcohol y **ninguna** de acil-CoA, y el rank_002 igual; en 85 y 90 quedan uno o ningún grupo en casi todos. **Así que no se puede decir si la profundidad querría un corte mayor que el volumen: la medición se corta antes.** El rank_003 es el único que llega a 80 con los dos grupos y ahí sí separa (23,4 / 83,0), que es una observación sola.

**Lo que queda establecido, y es un límite del método y no una nota al pie: LA CUENCA ES PLANA PARA VOLUMEN Y PERTENENCIA Y NO LO ES PARA PROFUNDIDAD.** Los tres cortes son equivalentes para dos de las tres variables. Eso acota para qué sirve la cuenca y para qué no, y no se arregla moviendo el rango.

**La consecuencia para el entregable, sin elegir nada: la tabla por secuencia lleva la profundidad a los TRES cortes, igual que lleva la pertenencia a los tres.** Quien la lea ve p87 / p70 / p58 y ve que se mueve y hacia dónde; eso informa más que una bandera y no decide nada. **No se redefine la cuenca con la profundidad adentro** —quedarse con 75 porque da la respuesta linda es lo que la regla de trimAl prohíbe, y ahora además esa observación la contradicen tres modelos— **y no se descarta la profundidad por "depender del corte"**, porque la dirección en la que se mueve apunta al cristal y eso es información. **No hay tolerancia de profundidad y no se adoptó ningún corte nuevo.**

### Lo que falta para que haya una tabla por secuencia

El mapeo necesita estructuras predichas, y **en esta máquina no se pueden predecir**: no hay GPU, y ColabFold corre en Colab. ESMFold tampoco entra — los pesos son del orden de los GB y la máquina tiene 7,43 GB de RAM en un solo módulo. Así que los pasos (a) y (c) del pipeline de mapeo esperan una decisión de cómputo, y los dos controles de arriba se corrieron sobre los cristales, que es donde se podían correr.

**A359 no está en las tablas.** Figura en la lista de posiciones del bolsillo de alcohol que me pasaron, pero no tiene fila ni en `key_positions.tsv` ni en `mutations.csv`: los mutantes de mancipe2022 que sí están son L356A/F/V, L363F, L364F, V377L, I403A/F/L, M405A/F/W, L408F, N411V, F11W, L14V, F292M, M21L, G25V, Q27F, T132F y A148I, y A360 viene de barney2013. **No la agrego inventando una fila.** Si está en el paper y se me pasó, hace falta la figura o la tabla donde aparece.

### Parte 3 — el cruce, y el esquema que no se negocia

La lista de candidatas a determinante de selectividad es **tapiza el bolsillo Y varía en la familia** (con la variabilidad como anotación y no como filtro, por el Control B de la Parte 1), ordenada, con: posición en Ma1, distancia a la cavidad, variabilidad cruda, variabilidad por clado, ocupación, y si ya tiene efecto medido. Las que ya lo tienen son el control de que el método encuentra lo que debe: **si las 24 de la literatura no aparecen en la lista, el criterio está mal.**

**Y el esquema, que es lo que hace que la tabla siga siendo legible en seis meses:** una posición propuesta desde la estructura **no tiene efecto medido**. Lleva `effect = ninguno` y `evidence = candidata_estructural_nunca_medida`, contra `evidence = medida_en_laboratorio` de las que alguien midió. `wsdgat.pocket.validate_candidates` **rechaza** una candidata estructural que traiga `cuantificado`, que traiga `solo_posicion_mutada` (nadie la mutó), que traiga un `effect_detail` (no hay medición que detallar) o que cite un `source_id` (ningún paper la reporta: la propuso este pipeline). Hay un test por cada uno de esos cuatro casos. **Es generación de hipótesis para la etapa 4, no evidencia**, y `key_positions.tsv` ya lleva la columna `evidence` aunque hoy todas sus filas sean medidas, para que una candidata estructural no pueda llegar sin etiqueta.

## Etapa C — Comparación estructural (no empezada)

**Qué haría.** Modelar las candidatas, describir el bolsillo de sustrato (volumen, residuos que lo tapizan) y ubicar cada una respecto de las caracterizadas.

**AlphaFold DB no alcanza, y es una corrección al plan anterior.** AFDB solo cubre entradas de UniProt. Las secuencias que importan para esta tesis vienen de MAGs y metagenomas, **no están en UniProt y por lo tanto no están en AFDB**. Bajar modelos hechos resuelve el caso que menos importa. El método tiene que funcionar sobre secuencias arbitrarias desde el principio, o no sirve para el objetivo.

**Orden del pipeline: la estructura es el instrumento caro y va último, sobre pocas.** Lo que reduce de miles a una lista corta es el nivel de secuencia, el censo del motivo y la posición en el árbol — los tres baratos y los tres ya corriendo. **No se predicen estructuras para tamizar**: tamizar es lo que hace la secuencia, y la estructura solo responde la pregunta que la secuencia no puede plantear, que es qué residuo ocupa físicamente un sitio donde el alineamiento calla. Un pipeline que predice miles de estructuras para después descartarlas gastó el instrumento caro en el paso barato.

**Hay GPU, y lo que falta es el passthrough. Medido el 2026-12-08, corrigiendo una conclusión anterior equivocada:**

| | medido |
|---|---|
| GPU | **NVIDIA GeForce GTX 1650, 4.096 MiB de VRAM**, driver 555.97, CUDA 12.5, vista desde `/mnt/c/Windows/System32/nvidia-smi.exe` |
| por qué Linux no la ve | **la distribución corre en WSL 1**: kernel `4.4.0-26100-Microsoft`, `wsl --list --verbose` dice `VERSION 1`, y **no existe `/dev/dxg`**. WSL 1 no tiene passthrough de GPU, punto; no es un driver que falte adentro |
| RAM | **7,43 GB físicos** (un solo DIMM de 8 GB a 3200, un zócalo libre), de los que quedaban 791 MB disponibles |
| techo de WSL | **ninguno**: no hay `.wslconfig` en `/mnt/c/Users/ASUS/` ni en ningún perfil, y en WSL 1 no hay VM, así que el `MemTotal` **es** la RAM de la máquina. Los 791 MB son presión real de memoria, no un límite asignado |
| CPU | 8 hilos (4 núcleos × 2), Ryzen 5 3550H |
| disco libre | 95 GB |
| instalado | nada: ni torch, ni jax, ni PyMOL, ni TM-align, ni foldseek, ni MODELLER, ni `colabfold_batch` |

**La mejora de hardware de mayor rendimiento es la RAM, y no es la GPU.** La máquina tiene **un zócalo libre** y un solo módulo de 8 GB DDR4-3200. Un segundo módulo lleva a 16 GB y además habilita doble canal. Eso **no** resuelve ESMFold —4 GB de VRAM no alcanzan igual— pero sí resuelve los 791 MB disponibles, que son lo que hoy limita **todo el trabajo de secuencia que ya corre**: el alineamiento de 12.883 secuencias, trimAl, el árbol y las recorridas de la tabla de residuos. Es la única mejora de hardware que destraba trabajo que ya existe, en lugar de habilitar trabajo que de todas formas va a correr afuera.

**No se convierte a WSL 2, y no se recomienda.** Daría la GPU, pero la GTX 1650 de 4 GB **no alcanza para el trabajo estructural**: ESMFold necesita del orden de 16 GB de VRAM para el modelo de 3B parámetros, y para AlphaFold2 sobre 455 aa 4 GB es ajustado. Mover el disco entero de la distribución —donde vive este repositorio— para ganar una GPU que no sirve para el trabajo que se quiere hacer no compra nada, y encima en WSL 2 la RAM queda limitada por defecto a la mitad del host, o sea ~3,7 GB, peor que ahora. **La predicción va en Colab o en una máquina de la facultad**, y el control positivo necesita **una** predicción, no doce mil.

**Pesos de descarga, medidos por `Content-Length` el 2026-12-08** (no bajado nada; los que pasan de 5 GB quedan sin bajar y a la espera de una decisión):

| ruta | qué hay que bajar | peso medido |
|---|---|---|
| ColabFold, MSA por servidor público | parámetros AlphaFold2 (5 modelos) | **5,20 GB** |
| ColabFold, MSA local | uniref30_2302 **95,9 GB** + colabfold_envdb_202108 **109,9 GB** + pdb100 foldseek **17,9 GB** | **223,7 GB comprimidos**, y después hay que descomprimir e indexar con mmseqs |
| ESMFold | `esmfold_3B_v1.pt` 2,58 GB (+ `esm2_t36_3B_UR50D.pt` 5,29 GB si no viene embebido) | **2,58 a 7,87 GB** |
| homología sobre 6CHJ | 6CHJ.cif **0,67 MB**; 7NXG para el caso sin molde propio | **< 1 MB** |

El MSA local **no entra en el disco**: 223,7 GB comprimidos contra 95 GB libres, y eso antes de descomprimir. Esa ruta queda descartada por disco, no por GPU. La alternativa real es el servidor público de MSA de ColabFold, que no baja bases de datos pero manda la secuencia a un servicio externo — una decisión aparte, porque las candidatas de la tesis son secuencias no publicadas.

**Tiempos por secuencia: no medidos, y no se estiman de memoria.** No se puede medir sin instalar, y no se puede instalar sin bajar lo que está arriba del corte. Quedan como **no medidos**. Lo único que se puede afirmar sin instalar nada es el orden de magnitud que la propia documentación de ColabFold y ESMFold da para CPU, que es de decenas de minutos a horas por cadena de este tamaño; eso es **estimado y no medido**, y no se usa para planificar hasta tener un número propio.

**El control está preparado y commiteado en `scripts/control_6chj/`, para correr en Colab.** `make_input.sh` baja la secuencia de Ma1 de UniProt y la deja lista para pegar en el notebook de ColabFold —con `template_mode: none`, porque si ColabFold encuentra 6CHJ copia las coordenadas que el control quiere predecir y la respuesta sería circular—, y `superpose.py` toma el PDB predicho, lo superpone sobre 6CHJ y mide posición por posición. Solo biblioteca estándar, así que corre en Colab, acá o donde haya Python 3.

Dos decisiones de método que están en el código:

- **Dos ajustes, y el que vale para el bolsillo es el segundo**: uno sobre todas las CA compartidas y otro sobre el núcleo **excluyendo las 13**. Ajustar pasando por el bolsillo absorbe parte del error del bolsillo en la rotación, así que los desvíos de las 13 se miden contra el segundo ajuste.
- **No hay umbral en ångström, y el piso medido es un piso del piso.** Un corte de pasa/no pasa en ångström sería un número sin derivación. En su lugar, `superpose.py --baseline` mide las dos copias que 6CHJ tiene de la proteína: RMSD global **0,52 Å** sobre 394 CA, y en las 13 del bolsillo **CA mediana 0,20 Å, peor 0,82 Å (L14)**; centroide de cadena lateral, mediana 0,27 Å, peor 0,61 Å.

  **Ese 0,20 Å no es una nota de aprobación, y usarlo como tal rompería el control.** Las cadenas A y B **no son réplicas independientes**: mismo cristal, misma celda unidad, mismos datos de difracción, y dos copias en una unidad asimétrica se restringen con frecuencia una hacia la otra durante el refinamiento, lo que las hace parecerse por construcción (la entrada de 6CHJ no declara restricciones de NCS, pero tampoco declara su ausencia). Es **el desvío más chico que esos datos pueden mostrar**, no la reproducibilidad del experimento. **Un modelo bueno de AlphaFold de una proteína de este tamaño anda por el orden de 1 Å en CA y peor en cadenas laterales, varias veces ese piso, y eso es una predicción correcta y no un fracaso.** Un control que descarta predicciones correctas es peor que no tener control, así que el script imprime esa advertencia en cada corrida y el número no viaja sin ella.

  **No existe un segundo piso independiente, y es una limitación real.** Lo daría otro cristal de Ma1 resuelto con otros datos. Buscado en el PDB el 2026-12-08: UniProt **A1TX06** devuelve **una sola entrada**, 6CHJ, y la búsqueda de texto completo por *wax ester synthase Marinobacter* devuelve la misma única entrada. No hay con qué sustituirlo. Para lo que sirve el piso es para detectar un desvío de decenas de ångström, o un bolsillo que se desvía mucho más que el RMSD global — que es exactamente lo que este control existe para encontrar.

Además mide el **centroide de la cadena lateral** y no solo la CA, porque el esqueleto puede estar bien con el rotámero apuntando para otro lado, y lo que tapiza el bolsillo es la cadena lateral.

**El control positivo del punto 3, y por qué una de las tres rutas no lo puede dar.** Antes de cualquier candidata: predecir Ma1 desde su secuencia como si 6CHJ no existiera, superponer contra 6CHJ y medir el desvío en ångström **de cada una de las 13 posiciones del bolsillo, no el RMSD global**, porque el RMSD global puede estar bien y el bolsillo mal, que es justo lo que importa. Si las 13 no caen donde van, ninguna predicción de ninguna candidata es confiable y hay que decirlo antes de seguir.

Lo que ya se puede afirmar sobre ese control, medido sobre el cristal el 2026-12-08:

- **Las 13 posiciones están todas resueltas en 6CHJ**, cadena B, con cadena lateral completa, así que el control es medible posición por posición. B-factor medio de la cadena 65,3; en las posiciones del bolsillo va de 42,5 (I403) a 71,2 (A144).
- **6CHJ no resuelve tres lazos**: 169-189, 217-224 y 296-307, o sea 42 residuos de 455. El 296-307 está pegado a F292. El cristal también calla, y calla cerca del bolsillo.
- **La ruta de homología sobre 6CHJ no puede dar este control.** Para Ma1 el molde *es* la respuesta: modelar Ma1 sobre 6CHJ es copiar las coordenadas que se quieren predecir, y el desvío daría ~0 Å por construcción, sin informar nada. Para esa ruta el control honesto es con molde ajeno —7NXG, AtfA— o no existe. El control del punto 3 es informativo para ColabFold y ESMFold, y vacío para la tercera ruta.

**El escalonamiento por identidad del punto 2, resuelto con los datos y no con un número redondo.** Identidad a Ma1 de las 12.882 restantes, sobre las columnas donde las dos tienen residuo:

| identidad a Ma1 | secuencias | del conjunto |
|---|---|---|
| ≥ 90 % | 1 | 0,0 % |
| ≥ 70 % | 43 | 0,3 % |
| ≥ 50 % | 92 | 0,7 % |
| ≥ 40 % | 1.220 | 9,5 % |
| ≥ 30 % | 4.509 | 35,0 % |

**La mediana es 27,0 %** y el mínimo 13,8 %. El modelado por homología sobre un molde único es razonable arriba del 50 % de identidad y se degrada rápido abajo del 30 %. Con esta distribución, **la ruta de homología cubre a lo sumo el 0,7 % del conjunto**, y el 99,3 % cae en el régimen donde hace falta predicción *de novo*. El corte no hay que elegirlo: la distribución dice que esa ruta no es una ruta para este proyecto, es un caso borde para un puñado de secuencias. Y las candidatas de MAGs y metagenomas, que son las que importan, van a caer más abajo todavía, no más arriba.

**El pLDDT, o la confianza local equivalente, viaja pegado a cada residuo leído, siempre.** Los lazos del bolsillo son las regiones variables de la familia, o sea la parte peor predicha con cualquiera de los tres métodos; para un modelo por homología el equivalente es la cobertura y la identidad local del molde en esa ventana, no un número global. **Un residuo leído sin su confianza al lado no se reporta.** Ya está medido en el modelo de AFDB de Ma1: las posiciones de las que más calla el alineamiento (L364 69,2; L363 71,6; A360 73,1; L356 78,8) son las de pLDDT más bajo, contra 94-98 para G25, Q27 o T132. El método es menos fiable justo donde se lo corre.

**La validación de que la regla transfiere (punto 6), que es distinta del control del punto 3 y va después.** Las 13 posiciones están calibradas en una sola proteína, Ma1, y que transfieran es un supuesto. barney2012 midió cinco WS/DGAT bacterianas distintas, y las cinco ya están en `enzymes.csv`: AtfA de *A. baylyi*, Ma1 y Ma2 de *M. aquaeolei*, Rh1 de *R. jostii* y Ps1 de *P. cryohalolentis*. El test es: hacer el procedimiento estructural sobre esas cinco y ver si desde sus residuos en las 13 posiciones se predicen los perfiles que barney2012 midió. **No se corre hasta que pase el control del punto 3**: si la predicción no reproduce el bolsillo de Ma1, este test no significa nada.

Tres cosas que acotan ese test y que conviene saber antes de montarlo, las tres medidas ya:

1. **Son cuatro enzimas, no cinco, y tres independientes.** Rh1 es una de las dos sin accession de UniProt, así que no está en la descarga ni en la tabla de residuos; habría que alinearla aparte desde YP_701572. Y Ma1 es el conjunto de calibración, así que de las cinco quedan **tres enzimas verdaderamente independientes**.
2. **Lo que barney2012 da hoy en las tablas son dos puntos por enzima, no un perfil**: palmitoil-CoA contra dodecanol (C12) y contra hexadecanol (C16), en nmol/min/mg de proteína purificada. La variable que se puede predecir es la razón C12/C16, que vale 54,9 en Ma1, 28,1 en Rh1, 20,7 en Ma2, 10,5 en AtfA y 10,4 en Ps1: un rango de 5,3 veces. Para predecir *perfiles* hay que digitalizar las figuras de barney2012, igual que se hizo con mancipe2022.
3. **Trece predictores y tres observaciones independientes.** Eso no permite ajustar una regla ni validarla; es el problema del clasificador que `docs/method_rules.md` prohíbe, en otra forma. El test sirve para **falsar** —si la regla predice mal estas cuatro, no transfiere y hay que decirlo antes de aplicarla a desconocidas— y no para calibrar. Con n=3 incluso la falsación es débil, y eso hay que escribirlo junto con el resultado, cualquiera sea.

**Los dos bolsillos se separan, y el test usa solo uno.** mancipe2022 midió dos cosas distintas en dos lugares distintos: la Figura 3 varía el acil-CoA y las Figuras 1 y 2 varían el alcohol. Una posición solo habla del sustrato en cuyo ensayo apareció. `key_positions.tsv` lleva ahora una columna **`governs`** con esa división, leída del ensayo y no de la estructura: **12 de alcohol** (F11, L14, M21, F292, L356, A360, L363, V377, I403, M405, L408 de Ma1, y G355 de AtfA), **5 de acil-CoA** (G25, Q27, T132, A144, A148), **5 de catálisis** (el motivo, que no es una posición de unión a sustrato) y **2 `sin_asignar`**: L364 y N411 de Ma1 están en el barrido de mancipe2022 pero en ninguna de las figuras digitalizadas, así que a qué sitio pertenecen no está registrado en ninguna parte todavía. Una posición sin asignar **no se usa** en un test específico de un sustrato. A148 **sí** tiene datos cuantificados, en la Figura 3A: A148I, cargada el 2026-12-08 con procedencia `leido_de_figura`. Es uno de los dos únicos mutantes que superan al silvestre sobre octanoil-CoA, 16,6 % contra 4,1 %. Con eso el conjunto pasa de 23 a **24 posiciones** y las de acil-CoA de 4 a 5.

**La razón C12/C16 de barney2012 es de alcoholes, así que el test usa las 11 de alcohol cuantificadas de Ma1 y no las 14.** Las de acil-CoA quedan fuera: ponerlas a prueba contra una razón entre dos alcoholes sería comparar una posición medida variando acil-CoAs contra un número que no varía acil-CoAs.

**⚠️ TODO EL ANÁLISIS QUE SIGUE ES PROVISORIO Y DEPENDE DEL ALINEAMIENTO.** Los residuos de AtfA, Ma2 y Ps1 en las posiciones de Ma1 se leyeron de **columnas del alineamiento**, y el proyecto tiene escrito que un gap no es una ausencia y que el bolsillo es una pregunta **espacial** que el alineamiento no puede contestar: un bolsillo se define por proximidad y los residuos que lo tapizan vienen de partes alejadas de la cadena. "AtfA tiene M donde Ma1 tiene F292" es una afirmación sobre una columna, no sobre el plegado. **Se rehace estructuralmente** con `superpose.py --other` sobre las predicciones de ColabFold, y hasta entonces ni el análisis de AtfA contra Ps1 ni la coincidencia de las tres posiciones son resultados firmes.

**Lo que sí se pudo acotar, y acota bastante: la correspondencia en estas posiciones es estable al algoritmo de alineamiento.** Medido el 2026-12-08 sobre las **mismas 483 secuencias** alineadas con `--auto` y con L-INS-i, más el alineamiento grande de 12.883: **las 60 asignaciones —20 posiciones × 3 proteínas— coinciden en los tres, y ninguna cae en un gap.** Cero discrepancias. Está commiteado en `data/derived/alignment_residues_barney2012.tsv`, con una columna por alineamiento y una que dice si la posición es estable.

Eso dice **cuánto del análisis actual hay que rehacer**, que es menos de lo que parecía, y **no sustituye la verificación estructural**, por dos razones que conviene tener claras:

1. **Dos algoritmos pueden coincidir y estar los dos equivocados igual.** Comparten el mismo modelo —matriz de sustitución y penalización afín de huecos— y los guía la misma similitud local de secuencia. Que coincidan descarta un artefacto arbitrario de uno de ellos; no establece equivalencia espacial.
2. **Estas tres proteínas son el caso fácil**: 37,4 % de identidad con Ma1 para Ma2, 45,9 % para AtfA y 46,2 % para Ps1. Ahí el alineamiento es razonablemente confiable. Las candidatas que importan para la tesis están alrededor del 27 % de mediana y las de MAGs van a estar más abajo, donde esta estabilidad habría que volver a medirla y no se puede suponer.

**Un resultado negativo que ya está medido, sin estructura y sin GPU, y provisorio por lo de arriba.** AtfA y Ps1 tienen razones C12/C16 prácticamente idénticas —10,5 y 10,4— y difieren en **6 de las 23** posiciones: A144 (G→A, acil-CoA), F292 (M→F), L363 (I→L), L364 (I→A, sin asignar), V377 (V→I) y M405 (L→F). De esas, **las cuatro que gobiernan el alcohol son F292, L363, V377 y M405**, y son las únicas que esa razón puede poner a prueba. En estos dos fondos, **esas cuatro sustituciones no mueven la preferencia C12 contra C16.** Es un resultado aunque sea negativo, y acota: las cuatro son conservativas en volumen y en carácter (M↔F, I↔L, V↔I, L↔F), lo que es una explicación plausible y no una conclusión. Y es una razón de dos puntos, no un perfil: cuatro sustituciones que no mueven C12/C16 podrían redistribuir entre otros largos de cadena sin que esta medición lo vea.

**Y una trampa que conviene dejar anotada, porque parece un hallazgo y no lo es — y que además hereda la provisionalidad de arriba.** Tres posiciones de alcohol —L356, A360 y L408— ordenan perfectamente las razones de las cuatro enzimas (Ma1 54,9 > Ma2 20,7 > AtfA 10,5 = Ps1 10,4). No significa nada: son exactamente las tres posiciones cuyo patrón de residuos tiene **la misma forma que la razón** (Ma1 distinto, Ma2 distinto, AtfA = Ps1), y cualquier posición con esa forma la ordena bien por construcción. No son tres confirmaciones independientes: es una sola coincidencia de forma contada tres veces. Con cuatro enzimas, dos de las cuales son las que fijan el empate, no hay con qué separar una posición causal de una concordante por casualidad. Esto es lo que se vería como señal si no se contara.

Las cuatro que están en el alineamiento **difieren entre sí en 12 de las 13 posiciones** (la única compartida por las cuatro es M21), así que hay variación con la que trabajar. Todo lo de este párrafo se midió leyendo la tabla de residuos, que es el paso barato, y es exactamente el motivo por el que la estructura va último.

**Qué produce.** Un ranking de candidatas *para ensayar*, con el criterio explícito. No una predicción de especificidad.

**Límite.** Hay una sola estructura cristalográfica de la familia (petronikolou2018, Ma1 de *M. aquaeolei* VT8) más la de AtfA (vollheyde2022). Todo lo demás son modelos, y un modelo no resuelve la conformación del bolsillo con ligando unido.

## La etapa 3 tal como estaba planteada YA SE INTENTÓ Y FALLÓ, y está publicado

Leído en vollheyde2022 el 2026-12-08. El paper tiene una sección **titulada** así:

> **"DGAT Activity of WSD Cannot be Predicted from the Amino Acid Sequence"**

Lo que hicieron es, casi literalmente, lo que la etapa 3 proponía hacer: **alinearon 25 WSD caracterizadas, miraron los residuos de la cavidad C4 —el bolsillo del DAG, el que decide la actividad DGAT— y las monofuncionales y las bifuncionales NO se separan.** La causa que proponen es la misma que medimos nosotros: **la señal filogenética pesa más que la de especificidad.**

**Es nuestro Control B, por otro camino y con revisión por pares.** Nosotros lo medimos sin estructura, rankeando 426 columnas por variabilidad: las posiciones de bolsillo de la literatura quedan en el percentil 40,8 por identidad, mezcladas con el fondo, y el ranking no las reencuentra. Ellos lo midieron **con la estructura ya resuelta y con el bolsillo correcto ya identificado**, que es la versión fuerte del experimento: no falló por no saber dónde mirar. Dos métodos independientes, dos conjuntos distintos, la misma conclusión.

**Qué significa para el plan, y es un cambio de fondo, no un matiz:**

1. **"Predecir WS contra DGAT desde la secuencia" no es una pregunta abierta que este proyecto podría contestar. Es una pregunta con una respuesta negativa publicada.** Reintentarla con los mismos insumos —un alineamiento y los residuos de un bolsillo— no es investigación, es repetir un experimento conocido con menos datos: ellos tenían 25 caracterizadas y nosotros 24, y suyas son 25 miradas desde la estructura.
2. **La regla de `docs/method_rules.md` contra entrenar un clasificador sobre las 24 ahora tiene una razón externa, no solo estadística.** Antes el argumento era el tamaño de muestra y la homología; ahora además hay un resultado que dice que la señal no está ahí para encontrar, ni con 25 ni con el bolsillo correcto.
3. **Se cita como el motivo de que la secuencia sola no alcanza**, y pasa a ser la justificación de todo lo estructural: es la referencia que explica por qué el trabajo se mueve a la estructura en lugar de insistir con filogenia.
4. **Lo que queda abierto es más chico y más honesto**: no "qué es cada candidata" sino **qué posiciones del bolsillo varían en la familia y cuáles valdría la pena ensayar** — generación de hipótesis para la etapa D, que es exactamente lo que la Parte 3 del mapa del bolsillo dice que es, y no más.

**Y una pista de dónde sí había señal, que es de ellos y es la más fuerte del paper:** el doble mutante **V139W-I303W** de AtfA, dos residuos de C4, **abole TAG y deja WS intacta, incluyendo su selectividad de sustrato.** Separar las dos actividades con dos cambios puntuales es lo contrario de "no se puede predecir": dice que los determinantes existen y son pocos, y que lo que no funciona es leerlos de la secuencia. Está cargado en `mutations.csv`.

## Etapa D — ¿Se puede predecir la especificidad? (no empezada)

**La pregunta correcta no es "predigamos la especificidad", es "¿alcanzan los datos que existen para predecirla?".** Y para la variante WS-contra-DGAT ya está contestada que no: ver la sección de arriba.

Cuatro razones para dudarlo, todas visibles en el conjunto curado:

1. **Tamaño.** Veintiún proteínas y cientos de posiciones alineadas. Cualquier modelo supervisado sobre eso ajusta ruido.
2. **Ruido en las etiquetas.** Condiciones de ensayo distintas en cada trabajo.
3. **Las categorías pueden no existir.** Casi todas las caracterizadas muestran las dos actividades en algún grado. "WS estricta", "DGAT estricta" y "bifuncional" son vocabulario cómodo, no una partición establecida de la familia.
4. **Las secuencias no son independientes.** Son homólogas. Una validación cruzada común da una exactitud altísima y falsa, porque el modelo aprende de qué clado es cada secuencia. La validación honesta es dejar clados enteros afuera.

**Cómo se haría bien.** Entrenar lo que se pueda, validar dejando clados afuera, y reportar lo que dé. Si falla, mostrar la curva de aprendizaje y cuántas enzimas más harían falta. Un resultado negativo bien hecho vale más que un predictor que anda mal.

**Qué sí se puede ofrecer.** Una plataforma de diseño experimental: posiciones del bolsillo que difieren entre enzimas de especificidad distinta, con el soporte de cada una y la evidencia publicada (`data/characterized/mutations.csv` ya tiene 25 mutantes de cuatro trabajos). Propone mutaciones para ensayar; no predice su resultado.

**Lo que está fuera de alcance.** Simular mutaciones y devolver un perfil de sustratos. El docking no predice preferencia de sustrato de forma confiable en esta familia, y los predictores de ΔΔG predicen estabilidad, no especificidad.

## Sobre dejarlo corriendo sin supervisión

La etapa A tiene criterios de pass/fail en cada paso y se puede dejar sola. Las etapas C y D no tienen una verdad conocida contra la cual chequear, así que un agente va a terminar lo que se le pida y va a entregar algo que parece completo: un clasificador con 95 % de exactitud que en realidad no predice nada. El riesgo no es que falle, es que no se note.
