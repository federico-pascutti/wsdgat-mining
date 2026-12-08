# Plan del proyecto y qué se puede sostener en cada etapa

Este documento existe para separar lo que el pipeline puede afirmar de lo que no. Cada etapa dice qué produce, con qué se valida y cuál es su límite.

## Etapa A — Descubrimiento (en curso)

**Qué hace.** Junta todas las secuencias PF03007 disponibles, registra el motivo catalítico de cada una sin filtrar por él (rottig2013 reporta el motivo modificado en 3 de 15 homólogos caracterizados), filtra por largo y ambigüedad, colapsa la redundancia al 99 % de identidad y conserva la procedencia de cada una.

**Por qué no se acota por grupo taxonómico.** Acotar a actinobacterias, o a cualquier otro clado, es una decisión arbitraria que sesga el resultado. Lo que sí hay que acotar es la redundancia: las bases públicas están dominadas por organismos secuenciados miles de veces, y sin colapsarlos el árbol queda dominado por copias del mismo gen.

**El orden importa.** Primero se buscan los dominios, después se colapsa. InterPro ya corrió PF03007 contra todo UniProtKB, así que el conjunto base no cuesta cómputo. Correr HMMER tiene sentido solo sobre lo que *no* está en UniProt: MAGs y catálogos de metagenomas, que es donde puede aparecer algo de ambientes extremos.

**Validación.** Cada paso es objetivo y verificable: el motivo está o no está, la identidad está por encima o por debajo del umbral. Hay 59 tests. Esta es la única etapa que se puede dejar corriendo sin supervisión.

**Los parámetros.** Cada número del que depende el pipeline tiene una fila en `data/parameters.csv` con su procedencia. Hoy ocho están marcados `SIN_JUSTIFICAR`, y eso se lee como lo que es: no son umbrales validados. El piso de longitud sí está derivado: 263 es el largo del HMM de PF03007 (modelo WS_DGAT_cat), así que una proteína más corta no puede llevar el dominio catalítico completo. El techo de 700 no tiene derivación y el criterio que lo reemplazaría es la arquitectura de dominios, que UniProt ya anota y que no necesita ningún número.

**Límite.** Una proteína PF03007 con el motivo intacto es una candidata. No es una WS/DGAT demostrada.

**Qué se puede afirmar del árbol global.** Solo ubicación gruesa: que una candidata cae en la misma región que una enzima caracterizada. **No se afirma hermandad ni soporte de ramas**, porque FastTree sobre miles de homólogos no da esa resolución. El soporte sale de correr IQ-TREE sobre un clado, se reporta por clado junto con cuántas hojas cubre, y un clado que no se corrió no tiene soporte.

**Los sub-clados.** Se definen subiendo desde la hoja de cada caracterizada hacia la raíz, sin umbral de tamaño, y se para cuando el clado absorbe a otra caracterizada. Ese nivel es el dato más informativo del análisis: el radio filogenético al que se cruzan dos enzimas de función conocida. Parar por presupuesto de cómputo es una limitación de la corrida, no un criterio biológico, y se escribe como tal.

## Etapa B — El conjunto de referencia (parcial)

**Qué hace.** Mantiene la tabla curada de enzimas con actividad medida y publicada, con el DOI de cada dato.

**Por qué es la pieza central.** Son del orden de veinte enzimas caracterizadas en toda la literatura. Ese número, y no la potencia de cómputo, es lo que limita todo lo que viene después. Una tabla pública, con procedencia y con las condiciones de ensayo de cada medición, no existe hoy y es útil por sí sola.

**Lo que falta.** Digitalizar los perfiles completos de sustrato que están como figuras en barney2012, roettig2016 y mancipe2022; las constantes cinéticas; y el efecto cuantitativo de cada mutante.

**Límite.** Las etiquetas no son comparables entre papers. Un ✓ obtenido por expresión heteróloga en *E. coli* y uno obtenido con proteína purificada no significan lo mismo. La columna `assay_system` registra cuál es cuál, y cualquier análisis que los mezcle sin tenerlo en cuenta está asumiendo algo que el dato no sostiene.

## Etapa C — Comparación estructural (no empezada)

**Qué haría.** Modelar las candidatas, describir el bolsillo de sustrato (volumen, residuos que lo tapizan) y ubicar cada una respecto de las caracterizadas.

**Cómo, sin GPU.** AlphaFold DB ya tiene estructuras predichas para las entradas de UniProt: se descargan en lugar de calcularse. Solo haría falta GPU para secuencias que no están en UniProt.

**Qué produce.** Un ranking de candidatas *para ensayar*, con el criterio explícito. No una predicción de especificidad.

**Límite.** Hay una sola estructura cristalográfica de la familia (petronikolou2018, Ma1 de *M. aquaeolei* VT8) más la de AtfA (vollheyde2022). Todo lo demás son modelos, y un modelo no resuelve la conformación del bolsillo con ligando unido.

## Etapa D — ¿Se puede predecir la especificidad? (no empezada)

**La pregunta correcta no es "predigamos la especificidad", es "¿alcanzan los datos que existen para predecirla?".**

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
