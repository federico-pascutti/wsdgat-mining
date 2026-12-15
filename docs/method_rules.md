# Reglas de método

Notas de trabajo. Son las reglas que sigo en este repositorio, escritas acá para
que el resto de la documentación pueda citarlas por número. Cada una viene de un
error concreto, y en varios casos la medición que lo mostró está en
`docs/roadmap.md`.

## 1. La regla de mutagénesis: el efecto medido pertenece al andamiaje donde se midió

`data/characterized/mutations.csv` dice si una proteína tolera un cambio en una
posición. No dice qué residuos existen en la familia, así que no lo uso como
filtro de secuencia.

El caso que me fijó la regla: Stöveken 2009 encuentra que en AtfA la segunda
histidina del motivo HHxxxDG es esencial y la primera solo baja la actividad al
reemplazarla. Tgs3 tiene glutamina donde va esa histidina esencial y tiene
actividad DGAT. La esencialidad es del andamiaje donde se midió.

Lo mismo acota la etapa 2: las catorce posiciones con efecto cuantificado están
todas en Ma1, así que son catorce observaciones de un andamiaje.

Para qué sirven esas filas: proponer mutaciones para ensayar, y ver qué
posiciones difieren entre enzimas de especificidad distinta. Con eso no decido
qué entra al conjunto principal.

Esto también acota el entregable. La tabla de residuos dice qué residuo tiene
cada secuencia en una posición que alguien midió en otra proteína. No dice qué
hace esa secuencia.

## 2. No entreno un clasificador sobre las 24 posiciones

El conjunto curado tiene 24 enzimas caracterizadas, 13 con accession de UniProt,
y las posiciones con efecto publicado son unas dos docenas, todas de una
proteína. Sobre eso no entreno un clasificador de WS contra DGAT contra
bifuncional: sobreajusta, y una validación cruzada común va a dar una exactitud
alta que es artefacto de la homología.

Hay además una razón externa. Vollheyde *et al.* 2022 tienen una sección
titulada "DGAT Activity of WSD Cannot be Predicted from the Amino Acid
Sequence": alinearon 25 WSD caracterizadas, leyeron los residuos de la cavidad
C4 (el bolsillo del DAG, el que fija la actividad DGAT) y las monofuncionales y
las bifuncionales no se separan. Lo atribuyen a que la señal filogenética pesa
más que la de especificidad. Es el Control B de este proyecto por otro camino y
con revisión por pares, y ellos ya sabían dónde mirar. La cito como el motivo de
que la secuencia sola no alcance.

La regla no es sobre la palabra "clasificador". Ajustar dos cortes sobre 16
observaciones de una proteína es el mismo problema, y una regla elegida después
de ver dónde caen las posiciones conocidas, usando su propia mediana como corte,
es ajuste al conjunto de control y no se reporta como poder predictivo.

Si igual se intenta un modelo, se valida dejando clados enteros afuera, nunca con
particiones al azar ni leave-one-out, y se reporta lo que dé, incluido cuando
falla. Con tres enzimas independientes el test sirve para falsar, no para
calibrar, y eso va escrito al lado del resultado.

## 3. Ma1 A360 y AtfA G355 no son la misma posición

Las tablas llevaron esa equivalencia como un error. Venía de una columna del
alineamiento, y compartir columna no es ser la misma posición.

Medido el 2026-12-08, superponiendo 7NXG (AtfA, cerrada, con ácido mirístico)
sobre 6CHJ con US-align: los dos sitios están a 7,57 Å, y el residuo de AtfA más
cercano al sitio de Ma1 A360 es G352, a 3,09 Å. Con L356 es peor: el alineamiento
pone ahí a Y351, que está a 10,33 Å.

Las dos están en la hélice que vollheyde2022 reporta moviéndose entre el estado
abierto y el cerrado, así que la distancia puede ser el cambio conformacional y
no un error de alineamiento. Distinguirlo pide una AtfA abierta, que no existe.
En cualquier caso, esas posiciones no se pueden comparar entre AtfA y Ma1, ni por
alineamiento ni entre estas dos estructuras, y ese par no se usa como
correspondencia en ninguna parte.

Catorce de las dieciocho equivalencias sí verifican, con el residuo del
alineamiento a 0,07-2,48 Å del sitio. Los conteos que decían "18 columnas
distintas porque A360 y G355 son la misma" quedan retirados: son 21 columnas para
22 posiciones, y lo que afirmo se apoya en las posiciones.

Un desplazamiento tampoco alcanza como mapeo. AtfA H133 es Ma1 H136, así que +3
parece andar, pero hay inserciones: de los veinte residuos de C4 mapeados por
estructura los desplazamientos son +3, +5 y +7, y sumar 3 sería incorrecto para
15 de 20.

## 4. Nunca se commitean datos de secuencia en bruto, y qué significa eso exactamente

Lo que no entra es el volumen: la descarga, los alineamientos, la tabla de
residuos de 55 MB, la tabla de bolsillo de 12.883 × 26, los modelos PDB (un PDB
lleva la secuencia) y cualquier otro conjunto grande de secuencias minadas. El
registro versionado de cada uno es su sha256 en `data/derived/hmm_manifest.tsv` o
`data/derived/models_manifest.tsv`. Un hash no es un dato de secuencia, y por eso
se puede commitear. `.gitignore` cubre esto y no lo anulo.

Lo que sí entra es una muestra documentada, chica y regenerable, como
`data/derived/pocket_sample.txt`: 42 secuencias, cada una con su accession,
reconstruida por `scripts/hmm_alignment/sample.py`, que está commiteado.

La razón, para que la excepción no se lea como una grieta: lo que busco evitar es
el volumen y la duplicación de datos primarios, no una cuestión de
confidencialidad. Veintiséis residuos de una secuencia, al lado de su accession,
los saca cualquiera de UniProt. Una copia de la descarga entera es una segunda
copia, que además se desactualiza, de la base de datos de otra gente.

La muestra vale solo mientras nombre la accession de cada secuencia y un script
commiteado la regenere. Si no, es un fragmento que nadie puede verificar.

## 5. Un hueco no es una ausencia, y un valor que falta no es un cero

Es la misma regla en varios lugares:

- Un hueco en el alineamiento dice que ningún residuo de esa secuencia está
  alineado colinealmente a esa columna. No dice que el sitio esté vacío en la
  proteína plegada. Por eso cada fila lleva un `scope`, `leida` o `sin_dato`, y
  `sin_dato` nunca es criterio para descartar una secuencia ni una posición.
- `nd` en `enzymes.csv` significa "en blanco en la fuente", ambiguo entre "se
  ensayó y no se detectó" y "no se reportó". `no` sí es un negativo reportado.
- Un mutante que no se pudo ensayar porque la enzima quedó inactiva no dice nada
  sobre la especificidad.
- Un perfil que no suma 100 % se reporta incompleto con su motivo y no se
  renormaliza, porque renormalizar inventa la fracción que falta.

Tampoco invento valores. Si un paper no reporta algo, la celda queda vacía.

## 6. Un candidato estructural no es una medición

Una posición que propongo porque tapiza una cavidad y varía en la familia lleva
`evidence = candidata_estructural_nunca_medida` y `effect = ninguno`, contra
`medida_en_laboratorio` para las que alguien midió. No cita `source_id`, porque
ningún paper la reporta.

Lo que otra gente propuso desde una estructura o desde un análisis de
conservación, y nadie mutó, tiene sus propias categorías y tiene que citar la
fuente, porque el análisis no es mío. Igual lleva `effect = ninguno`: tapizar una
cavidad en un cristal no mide actividad.

## 7. Cada número del que depende el pipeline tiene su procedencia escrita

Todo número tiene una fila en `data/parameters.csv` con una de siete
procedencias. Un parámetro sin procedencia registrada es un resultado que no
puedo defender. La tabla puede decir `SIN_JUSTIFICAR`; lo que no puede es quedar
callada.

No elijo un parámetro por intuición: si no se puede derivar de los datos ni
citar, lo marco injustificado. Y si un resultado cambia entre tres cortes
razonables, reporto los tres y marco lo que se mueve, en vez de quedarme con uno.
