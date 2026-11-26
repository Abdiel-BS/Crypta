# Reinterpretación de los informes de `MD_POCKET_ANALYSIS`

Qué decían, qué sigue en pie, qué cambia ahora que existen datos de GaMD reales, y
qué se hacía de una forma que no se puede transferir a otro sistema.

`MD_POCKET_ANALYSIS/` se conserva intacto. Este documento no lo corrige: lo lee a
la luz de lo que se sabe hoy.

---

## 1. Lo primero, para situarse

El análisis del 31 de agosto se hizo sobre **300 ns de MD convencional**, aunque el
segundo bloque estuviera etiquetado «GaMD». El propio informe lo declara sin
ambigüedad (decisión **D-02**, y el aviso de `analysis_definitions.md` §6). Fue una
lectura correcta de unos datos que resultaron no ser lo que su nombre decía.

Lo que ha cambiado desde entonces:

| | antes (31 ago) | ahora |
|---|---|---|
| datos de GaMD con boost | **no existían** | 237.5 ns, `06_gamd/work/03_prod_*` |
| comparación cMD ↔ GaMD | imposible | posible, con una salvedad grande (§3) |
| reponderación | no aplicable | ΔV disponible, γ = 0.061, válida |
| detección de cavidades | centrada en los 13 residuos predichos | ciega, cuatro métodos, proteína completa |
| ventana válida | 50–300 ns, fijada a mano | medida, propuesta y decidida explícitamente |

---

## 2. Qué sigue en pie sin cambios

Estas conclusiones no dependían de que el segundo bloque fuera GaMD, y siguen
siendo válidas:

**El sitio del Mg²⁺ estaba mal construido y se reordena.** Se armó sin las cuatro
aguas cristalográficas de la primera esfera; TYR32 y THR58 ocuparon los huecos
hasta que el artefacto se deshizo. El pipeline nuevo lo **redescubre solo**: su
detección de primera esfera por distancia sobre el frame inicial devuelve

```
SER17 OG · TYR32 OH · THR58 O · GDP PB, O2A, O2B, O3B
```

TYR32 y THR58 no deberían estar ahí. La conclusión operativa —descartar el
transitorio inicial— sigue siendo la correcta, y ahora el instante de corte se
**mide** en vez de fijarse a mano.

**La verificación de numeración fue impecable.** Los 13 residuos de PocketMiner
casan 1:1 con la topología, sin desfase, y la G12V está confirmada en el residuo 12.
El nuevo preflight lo vuelve a comprobar y da lo mismo: `13/13 residuos`,
`res 12 = VAL`. Ese trabajo no hay que repetirlo.

**El contraste geométrico entre los tres grupos.** Que los 13 residuos resilientes
estén en la hoja β central y su empaquetamiento contra α1, en la cara **opuesta** a
las regiones switch, y que su intersección con los 25 *mutation-sensitive* sea
vacía, es un hecho estructural que no depende de la dinámica.

**La honestidad sobre la convergencia.** El informe decía que la trayectoria no
había convergido, que los clusters eran bloques temporales que no se recruzaban y
que el último bloque de 50 ns visitaba un 45 % de espacio nuevo. Eso era correcto,
y ahora está cuantificado con umbral: contenido cosenoidal, KL contra partición
aleatoria y cobertura acumulada.

---

## 3. La salvedad que hay que tener presente al comparar

**La GaMD nueva corrió con otra topología.** La cMD usa 12-6-4 de Li–Merz para
Mg²⁺/Na⁺/Cl⁻; la GaMD usa Lennard-Jones 12-6 ordinario. Fue deliberado, para
esquivar un fallo del kernel de GPU con `igamd=3` + 12-6-4. El detalle completo
está en `PROVENANCE_KRAS_G12V.md` §2.1.

Consecuencia concreta sobre las conclusiones del informe anterior:

* Todo lo que se dijo del **sitio del Mg²⁺, la coordinación, el P-loop y SER17**
  no se puede contrastar limpiamente entre cMD y GaMD. Una diferencia ahí queda
  confundida entre el efecto del método y el del campo de fuerza.
* Todo lo que se dijo del **esqueleto proteico lejos del catión** —RMSF de los 13
  residuos, DCCM interno, PCA, la partición núcleo/periferia— sí es comparable, con
  el NPT↔NVT como diferencia menor.

Hay además un **control interno** que no existía en el análisis anterior: los 4 ns
de `01_stats` son cMD sin boost con el Hamiltoniano y el ensemble **exactos** de la
producción GaMD. Sirven para verificar que el cambio de catión no mueve las
observables concretas que vayas a medir. Es corto, pero es la única comparación con
Hamiltoniano igualado que existe hoy — y en cualquier GaMD futura esa etapa estará
siempre ahí.

---

## 4. Lo que ahora se puede decir y antes no

### 4.1 Cuánta aceleración hubo de verdad

**5.5 *k*ᴮ*T*** de boost medio. Es poco. Los cruces de barrera se aceleran
aproximadamente por exp(ΔV/*k*ᴮ*T*).

Esto reencuadra la frase con la que cerraba el resumen de congreso —«la apertura
del bolsillo predicho requiere muestreo mejorado, que este conjunto de datos no
incluye»—. Ahora **sí** hay muestreo mejorado, pero suave. Si la apertura tampoco
aparece con GaMD, la afirmación correcta no es «el bolsillo no se abre» sino «no
se abre en 237 ns con 5.5 *k*ᴮ*T* de aceleración», que es una cota, no una
negación.

### 4.2 La reponderación es viable, y su alternativa no

γ(ΔV) = 0.061, muy por debajo de 0.1: el desarrollo en cumulantes de 2º orden es
fiable. Y el tamaño de muestra efectivo del promedio exponencial exacto es de
**1.5 sobre 47 504 frames**, que es la demostración cuantitativa de por qué no se
puede usar el estimador insesgado.

Sin reponderar, comparar poblaciones de GaMD con las de cMD sería sencillamente
incorrecto. Ese paso no existía en el análisis anterior porque no había boost que
deshacer.

### 4.3 Búsqueda de cavidades sin sesgo

El análisis anterior partía de los 13 residuos y preguntaba «¿se abre esto?». La
respuesta fue que no (≤ 25 Å³ de volumen local en 250 ns), y que en el **borde** sí
había una cavidad de ~180 Å³ presente en el 35 % de las estructuras, pero que no era
el sitio predicho y ya estaba en la estructura de partida.

La pregunta que no se podía contestar así es: **¿y en el resto de la proteína?**

Con los cuatro detectores barriendo la proteína completa, sin recibir ningún
residuo, la respuesta en una prueba sobre `01_stats` fue:

| sitio | métodos que lo ven | revestimiento | qué es |
|---|---|---|---|
| 1 | grid, mdpocket, voronoi | 11, 12, 61, 62, 64, 68, 92, 95, 96, 99 | **Switch-II Pocket (SII-P)** — el sitio de sotorasib y adagrasib |
| 2 | grid, mdpocket, voronoi | 32, 34, 36, 37, 58, 59, 60, 63, 64, 65 | **interfaz Switch I/II (SI/II-P)** — el sitio de BI-2852 |
| 8 | grid, mdpocket | 8, 10–18, 21, 24 | sitio del nucleótido — **control positivo** |

Los dos bolsillos crípticos druggables conocidos de KRAS aparecen solos, sin que
nadie se lo dijera al detector, y el sitio del nucleótido aparece como control
positivo porque el GDP se retira a propósito antes de detectar.

Esto no contradice el análisis anterior: lo **completa**. Los 13 residuos siguen sin
abrirse; lo que cambia es que ahora se ve qué **sí** se abre en el resto de la
proteína, y que el detector demuestra que funciona encontrando lo que ya se sabía.

Nota importante sobre esa tabla: sale de una prueba de 12–40 frames sobre un tramo
de 4 ns. Los valores de persistencia son groseros. Sirve para validar el método, no
como resultado.

### 4.5 Una pregunta que la corrida completa debería contestar

En una prueba de 8 instantáneas de MD, **PocketMiner ejecutado sobre la dinámica no
reproduce la preferencia por el núcleo resiliente** que dio sobre el conjunto de
estructuras cristalinas:

| conjunto | score críptico medio |
|---|---|
| `pocketminer_candidate` (los 13 residuos) | 0.687 |
| `mutation_sensitive` (los 25 de las switch) | **0.716** |
| media de toda la proteína | 0.502 |

y los residuos con mayor puntuación son TYR32, LYS117, VAL29, PHE156, GLY13, SER17,
ALA59 — dominados por Switch I y Switch II, justo el conjunto que el análisis
anterior usaba como **control negativo**.

**Esto es una observación, no un resultado.** Ocho instantáneas de un tramo de 4 ns
no son base para nada. Pero apunta a una pregunta concreta que la corrida completa
sí puede contestar: si la propensión críptica que predice la red depende de si se
evalúa sobre estructuras cristalinas o sobre conformaciones de MD, la partición
«núcleo resiliente frente a periferia sensible» podría ser en parte un artefacto de
evaluar sobre cristales, que están todos en conformaciones parecidas.

Es exactamente el tipo de comprobación que sólo se puede hacer con la red corriendo
**por frame** sobre la trayectoria, que es lo que el pipeline nuevo permite y el
anterior no.

### 4.4 La convergencia, con números

| métrica | qué contesta |
|---|---|
| CV del RMSF entre bloques | ¿depende la flexibilidad medida de qué trozo mires? |
| contenido cosenoidal | ¿es el modo distinguible de deriva difusiva? |
| KL(mitades) / KL(azar) | ¿se repite la trayectoria a sí misma, por encima del ruido? |
| cobertura acumulada | ¿satura la exploración? |

El «no ha convergido» cualitativo pasa a ser cuatro números con umbral, y el último
es directamente el argumento para justificar más tiempo de simulación si hace falta.

---

## 5. Lo que estaba demasiado atado a este sistema

Esto no es un reproche al análisis anterior —hizo su trabajo— sino el inventario de
lo que impedía llevarlo a otra proteína.

| qué | dónde estaba | por qué costaba transferirlo |
|---|---|---|
| los 13 residuos del bolsillo | `00_env.sh` **y repetidos literalmente en ~20 scripts** | cambiar de sistema exigía editar veinte ficheros |
| los pares de apertura OC1–OC5 | elegidos a mano tras inspeccionar la estructura | no hay procedimiento que los regenere en otra proteína |
| los grupos G1/G2/G3 | máscaras fijas | dependen de una ejecución concreta de PocketMiner |
| la ventana 50–300 ns | fijada a mano tras ver la figura QC-1 | correcta, pero no reproducible sin repetir el juicio |
| pares `*_cMD` / `*_GaMD` | 8 pares de scripts casi idénticos | añadir un tercer brazo obligaba a duplicar de nuevo |
| centro de la búsqueda de cavidades | el centroide de los 13 residuos | por construcción, sólo podía confirmar o desmentir la predicción |
| `run_chain.sh` | 6 de los ~33 pasos | el resto había que lanzarlo a mano y en el orden correcto |

**El cambio de fondo** no es el refactor. Es que los 13 residuos han pasado de ser
el **punto de partida** de todo a ser un `target_set` que se usa **sólo después** de
detectar, para medir cuánto solapa lo encontrado con lo que se esperaba. La búsqueda
es ciega; la comparación con la predicción viene detrás.

La equivalencia script a script está en `TUTORIAL.md` §6.

---

## 6. Qué haría falta para cerrar la pregunta original

La pregunta era: *¿el bolsillo mutation-resilient de PocketMiner se abre?*

Con lo que hay hoy, la respuesta honesta es **«no se ha visto abrirse en 100 ns de
cMD ni en 237 ns de GaMD con 5.5 *k*ᴮ*T*»**, que es una cota superior a su
frecuencia de apertura, no una negación.

Para convertir eso en una respuesta:

1. **Un control de Hamiltoniano igualado.** Como ya has decidido no volver a usar
   12-6-4, en el próximo sistema el problema desaparece solo: la cMD y la GaMD
   compartirán topología y la comparación será limpia sin trabajo extra.

2. **Más boost, si el objetivo es abrir un bolsillo concreto.** 5.5 *k*ᴮ*T* es poco
   para una apertura que implique reorganizar una hoja β. Subir `sigma0`, o usar
   boost selectivo (`igamd` 4–5) sobre la región de interés, da más aceleración a
   costa de más anarmonicidad — que hay que vigilar, porque es lo que sostiene la
   validez del reweighting.

3. **Arreglar la detección de etapa completa del driver de simulación.** Es la
   causa de que se perdieran 12.4 ns de producción y de que la equilibración del
   boost no ocurriera. El parche está en `PROVENANCE_KRAS_G12V.md` §5.

4. **Y lo que ya no hace falta discutir:** con la detección ciega, la pregunta deja
   de ser «¿se abre *este* bolsillo?» y pasa a ser «¿qué bolsillos hay, y cuáles se
   abren?». Es una pregunta mejor, y tiene la ventaja de que su respuesta se
   valida sola con el sitio del nucleótido.
