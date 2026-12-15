# Reglas de método

Las reglas con las que trabajo en este repositorio, escritas acá para que el
resto de la documentación pueda citarlas. No son preferencias de estilo: cada
una es la forma corta de un error concreto que ya cometí o que estuve a punto de
cometer, y en varios casos la medición que lo mostró está en `docs/roadmap.md`.
Un resultado que viole una de estas reglas no es un resultado que pueda
defender.

## 1. La regla de mutagénesis: el efecto medido pertenece al andamiaje donde se midió

`data/characterized/mutations.csv` dice si una proteína tolera un cambio en una
posición. **No dice qué residuos existen en la familia**, así que no lo convierto
nunca en un filtro de secuencia.

La esencialidad es una propiedad del andamiaje en el que se midió, no de la
posición. El caso que lo fija: Stöveken 2009 reporta que en AtfA la segunda
histidina del motivo HHxxxDG es esencial y que la primera solo reduce la
actividad cuando se reemplaza; Tgs3 tiene una glutamina donde va esa histidina
esencial, y tiene actividad DGAT. La misma lógica acota la etapa 2 entera: las
catorce posiciones con efecto cuantificado están todas en Ma1, así que son
catorce observaciones de un andamiaje y no catorce observaciones de la familia.

De ahí se sigue el uso legítimo de esas filas: proponer mutaciones para ensayar
y leer qué posiciones difieren entre enzimas de especificidad distinta. Lo que
no hago con ellas es decidir qué pertenece al conjunto principal.

Y el límite que esta regla le pone al entregable: la tabla de residuos dice qué
residuo tiene cada secuencia en una posición que alguien midió **en otra
proteína**. No dice qué hace esa secuencia.

## 2. No entreno un clasificador sobre las 24 posiciones

El conjunto curado tiene 24 enzimas caracterizadas, 13 con accession de UniProt,
y las posiciones con efecto publicado son del orden de dos docenas en una sola
proteína. **No entreno sobre eso un clasificador de WS contra DGAT contra
bifuncional.** Sobreajusta, y una validación cruzada ordinaria va a reportar una
exactitud alta que es un artefacto de la homología entre secuencias.

Hay además una razón externa y no solo estadística. Vollheyde *et al.* 2022
tienen una sección titulada *"DGAT Activity of WSD Cannot be Predicted from the
Amino Acid Sequence"*: alinearon 25 WSD caracterizadas, leyeron los residuos de
la cavidad C4 —el bolsillo del DAG, el que fija la actividad DGAT— y las enzimas
monofuncionales y las bifuncionales **no se separan**. Lo atribuyen a que la
señal filogenética pesa más que la de especificidad. Es el Control B de este
proyecto por otro camino, con revisión por pares, y es la versión fuerte del
experimento porque ellos ya sabían dónde mirar. Así que la señal no está ahí
para encontrar, y eso se cita como el motivo de que la secuencia sola no
alcance.

La regla no es sobre la palabra "clasificador". Ajustar dos cortes sobre 16
observaciones de una sola proteína es el mismo problema en otra forma, y también
está prohibido. Lo mismo vale para una regla ajustada después de ver dónde caen
las posiciones conocidas y usando su propia mediana como corte: eso es ajuste al
conjunto de control y no se reporta como poder predictivo.

Si igual se intenta un modelo predictivo, se valida **dejando clados enteros
afuera**, nunca con particiones al azar ni con leave-one-out, y se reporta lo que
dé, incluido cuando falla. Con tres enzimas verdaderamente independientes, un
test así sirve para **falsar** y no para calibrar, y eso se escribe al lado del
resultado.

## 3. Ma1 A360 y AtfA G355 no son la misma posición

Compartir una columna del alineamiento no es ser la misma posición. Las tablas
de este repositorio llevaron esa equivalencia como un error: venía de una columna
del alineamiento y nada más.

Medido el 2026-12-08 superponiendo 7NXG (AtfA, cerrada, con ácido mirístico)
sobre 6CHJ con US-align: **los dos sitios están a 7,57 Å**, y el residuo de AtfA
más cercano al sitio de Ma1 A360 es G352, a 3,09 Å. L356 está peor: el
alineamiento pone ahí a Y351 y Y351 está a **10,33 Å**. Las dos están en la
hélice que vollheyde2022 reporta moviéndose entre el estado abierto y el
cerrado, así que la distancia puede ser el cambio conformacional y no un error de
alineamiento —cosa que no se puede distinguir sin una AtfA abierta, que no
existe. En cualquiera de los dos casos **esas posiciones no se pueden comparar
entre AtfA y Ma1**, ni por alineamiento ni entre estas dos estructuras, y ese par
no se usa como correspondencia en ninguna parte.

Catorce de las dieciocho equivalencias sí verifican, con el residuo del
alineamiento a 0,07-2,48 Å del sitio. Y los conteos que decían "18 columnas
distintas porque A360 y G355 son la misma" quedan retirados: la cuenta es de
**21 columnas** para **22 posiciones**, y la afirmación se apoya en las
posiciones, no en las columnas.

El corolario general: un desplazamiento no es un mapeo. AtfA H133 es Ma1 H136,
así que +3 parece funcionar, pero hay inserciones, y de los veinte residuos de C4
mapeados por estructura los desplazamientos que salen son +3, +5 y +7 — sumar 3
sería incorrecto para 15 de 20.

## 4. Nunca se commitean datos de secuencia en bruto, y qué significa eso exactamente

La regla prohíbe el **volumen**: la descarga, los alineamientos, la tabla de
residuos de 55 MB, la tabla de bolsillo de 12.883 × 26, los modelos PDB (un PDB
lleva la secuencia) y cualquier otro conjunto grande de secuencias minadas. El
registro versionado de cada uno de esos archivos es su sha256 en
`data/derived/hmm_manifest.tsv` o `data/derived/models_manifest.tsv`; un hash no
es un dato de secuencia, que es lo que lo hace commiteable. `.gitignore` cubre
esto y no lo anulo.

**Lo que la regla no prohíbe es una muestra documentada, chica y regenerable**,
como `data/derived/pocket_sample.txt`: 42 secuencias, cada una con su accession,
reconstruida por `scripts/hmm_alignment/sample.py`, que está commiteado. La razón,
escrita para que la excepción no se lea como una grieta: **el fin de la regla es
el volumen y no duplicar datos primarios, no la confidencialidad.** Veintiséis
residuos de una secuencia, al lado de la accession de la que salieron, los
recupera cualquiera de UniProt; una copia de la descarga entera o de la tabla
entera es una segunda copia —que además se desactualiza— de la base de datos de
otra gente adentro de este repositorio, y eso es lo que hay que evitar.

Una muestra califica **solo mientras nombre la accession de cada secuencia y un
script commiteado la regenere.** Si no, es un fragmento que nadie puede
verificar, que es peor que no tener muestra.

## 5. Un hueco no es una ausencia, y un valor que falta no es un cero

Es la misma regla en varios lugares:

- Un **hueco en el alineamiento** dice solo que ningún residuo de esa secuencia
  está alineado colinealmente a esa columna. No dice que el sitio esté vacío en
  la proteína plegada. Por eso cada fila lleva un `scope`: `leida` o `sin_dato`,
  y `sin_dato` **nunca** es criterio para descartar una secuencia ni una
  posición.
- **`nd` en `enzymes.csv`** significa "en blanco en la fuente", que es ambiguo
  entre "se ensayó y no se detectó" y "no se reportó". No es un cero medido. `no`
  sí es un negativo reportado, y son cosas distintas.
- Un **mutante no ensayable** porque la enzima quedó inactiva no es una ausencia
  de efecto sobre la especificidad.
- Un **perfil que no suma 100 %** se reporta incompleto con su motivo y **no se
  renormaliza**: renormalizar inventa la fracción que falta, que es el mismo
  error que tratar un hueco como una ausencia.

Y nunca invento un valor. Si un paper no reporta algo, la celda queda vacía: una
celda vacía es información, una conjetura verosímil es contaminación.

## 6. Un candidato estructural no es una medición

Una posición que este proyecto propone porque tapiza una cavidad y varía en la
familia lleva `evidence = candidata_estructural_nunca_medida` y `effect =
ninguno`, contra `medida_en_laboratorio` para las que alguien midió. No cita
`source_id`, porque ningún paper la reporta. Lo que otra gente propuso desde una
estructura o desde un análisis de conservación, y nadie mutó, tiene sus propias
categorías y **tiene que** citar la fuente, porque el análisis no es mío — y
igual lleva `effect = ninguno`, porque tapizar una cavidad en un cristal no es
una medición de actividad.

## 7. Cada número del que depende el pipeline tiene su procedencia escrita

Todo número tiene una fila en `data/parameters.csv` con una de siete
procedencias. Un parámetro sin procedencia registrada es un resultado que no
puedo defender. La tabla puede decir `SIN_JUSTIFICAR`; lo que no puede es quedar
callada. **No elijo un parámetro por intuición**: si no se puede derivar de los
datos ni citar, lo marco injustificado en vez de inventar un número.

Y no elijo la condición que da la respuesta más linda. Si un resultado cambia
entre tres cortes razonables, reporto los tres y marco lo que se mueve, en vez de
quedarme con uno.
