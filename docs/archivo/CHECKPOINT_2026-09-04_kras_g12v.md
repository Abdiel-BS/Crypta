# CHECKPOINT — estado del trabajo al pausar

Fecha: **4 de septiembre de 2026, ~10:20**. Todo terminado y verificado.

Sesión anterior: 3 sep ~18:00 (estética de las figuras heredada de
`MD_POCKET_ANALYSIS`, PCA arreglada, consenso pasado a líder codicioso).
Esta sesión: **corrección de cruces de información entre brazos** y **volcado
crudo de cada detector**.

---

## 1. Lo primero, en una línea

Se encontró y se corrigió un **error de fondo que invalidaba toda comparación
entre brazos**: la numeración de sitios del consenso es interna de cada brazo, y
la hidratación, las coordenadas de apertura y los renders la estaban usando para
cruzar brazos — comparando bolsillos distintos y presentándolos como el mismo.
Ahora existe un emparejamiento entre brazos con etiquetas globales `G<n>`.
Además, cada detector se vuelca crudo y documentado en `per_detector/`.

**No queda nada pendiente.** La corrida completa termina sin errores (0 error ·
15 aviso · 84 info) y todo está verificado dentro del pipeline: 25 figuras (7
renders de PyMOL incluidos), los cuatro informes en `.md`/`.docx`/`.pdf`, 67
estructuras representativas y el volcado crudo de los cuatro detectores.

---

## 2. Cómo relanzar

Nada obliga a relanzar; el estado en disco es el bueno. Si aun así hace falta:

```bash
cd /home/yiyo/Escritorio/PAN_KRAS/AMBER/Amber_Tutorial/MD_CRYPTIC_ANALYSIS
conda activate AmberTools25
python driver.py --config config/kras_g12v.yaml --yes
```

Tarda **~25 min**, y de esos ~20 son los renders de PyMOL (ray-tracing a
1500×1250, minutos por panel). El resto se relee de disco: en esta sesión se hizo
reanudable la etapa 15, que era la única cara que quedaba —recorría los 47 504
frames del brazo GaMD en cada corrida— y ahora dice «ya calculada, se relee».

Sólo figuras, tablas e informes:
`--only figures,tables,reports`. Rehacer algo desde cero: `--force`.

## 3. El error que se encontró (lo importante de esta sesión)

### 3.1 El síntoma

El `CHECKPOINT` anterior daba por hecho que faltaba «regenerar tres cosas».
Al mirarlo de cerca, el estado era peor:

* `09_pocket_dynamics/` sólo tenía coordenadas de apertura para **un** brazo,
  `cmd_ref_nvt` — el de 4 ns, el menos interesante. Los brazos `cmd` (10 000
  frames) y `gamd` (47 504) estaban **vacíos**: `site_geometry.json` decía
  `cmd: []`, `gamd: []`.
* `10_figures/pymol/` estaba **vacío**: ningún render se llegó a producir nunca.
* En `10_figures/` convivían figuras de dos numeraciones distintas: había
  **dos «figura 13»** (`fig13_dccm.png` de las 17:08 y `fig13_pocketminer.png`
  de las 17:52) con contenidos distintos, y lo mismo con la 10, la 11 y la 12.
* Todo lo posterior al consenso (09, 14, hidratación, figuras, informes) estaba
  calculado con el consenso **viejo y degenerado** de las 17:52 — el que daba un
  único sitio gigante con revestimiento vacío — mientras `08_pockets/consensus/`
  ya tenía el consenso arreglado de las 17:57. Datos incoherentes entre sí.

### 3.2 La causa de fondo

**La numeración de sitios del consenso es INTERNA de cada brazo.** `sites_cmd.txt`
numera 1, 2, 3… por evidencia *dentro de la cMD*; `sites_gamd.txt` hace lo mismo
*dentro de la GaMD*. El «sitio 1» de uno y el «sitio 1» de otro no son el mismo
bolsillo — y de hecho no lo eran: sitio 1 de cMD = residuos 17,21,25,…; sitio 1
de GaMD = residuos 7,8,9,10,16,56…

Todo lo que cruzaba brazos usaba ese número:

| dónde | qué hacía |
|---|---|
| `qc.py :: HydrationQC` | escribía `hydration_site2_<brazo>.dat` |
| `figures.py :: fig_hydration` | ponía todos los `site2_*` en **un mismo panel** titulado «Sitio 2» |
| `pocket_dynamics.py` | derivaba coordenadas por brazo, con nombre `S2_OC1_22-28` |
| `render.py` | `glob("max_open_*S{id}_*.pdb")` sin mirar el brazo |

Resultado: figuras perfectamente plausibles comparando cavidades distintas. No
daba error ni número absurdo. Es el modo de fallo peor.

### 3.3 El arreglo

**Módulo nuevo `mdcryptic/pockets/crossarm.py`.** Empareja los sitios de todos
los brazos por centro y revestimiento —mismos criterios que el consenso dentro de
un brazo, con la restricción extra de **un sitio por brazo como máximo**— y les
da una etiqueta **global** `G<n>`. Es la única numeración comparable entre
brazos.

Salidas nuevas:

```
08_pockets/consensus/global_sites.txt    la tabla que hay que citar
08_pockets/consensus/global_sites.json
13_tables/tabla5_sitios_globales.csv
```

Con los datos completos salen **83 sitios globales**, 32 de ellos presentes en
los tres brazos. Ejemplo de lo que ahora se puede afirmar y antes no:

```
G5   nucleotide_site (J=0.348)   cmd 93%  ref 100%  gamd 99%   <- control positivo
G13  nucleotide_site (J=0.447)   cmd  7%  ref  21%  gamd 41%   <- se abre con boost
G1                               cmd 76%  ref  58%  gamd 19%
```

**Coordenadas de apertura: una sola definición para todos los brazos.**
`derive_coords` ya no recibe el consenso por brazo sino los sitios globales, y
deriva las coordenadas **una vez** sobre la estructura de referencia común.
`measure` mide **el mismo juego** en cada brazo. Verificado: los tres
`opening_<brazo>.dat` tienen columnas idénticas (mismo MD5 de la lista de
nombres) — **21 coordenadas** de 7 sitios globales, sobre 10 000 / 800 / 47 504
frames.

Antes: 3 coordenadas, en 1 brazo, con nombre que no correspondía entre brazos.
Ahora la figura 14 superpone cMD y GaMD sobre **la misma distancia entre los
mismos dos residuos**, que es lo que el estudio quería medir.

### 3.4 Los demás cruces y errores encontrados

| qué | qué producía | arreglo |
|---|---|---|
| hidratación por sitio local | un panel «Sitio 2» con dos cavidades distintas | ficheros `hydration_G<n>_<brazo>.dat`, misma máscara en todos los brazos |
| máscara de ligando numérica (`:169`) | `_resname()` devolvía `None` → **GDP y Mg²⁺ desaparecían de todos los renders**, sin aviso. La figura enseñaba el bolsillo del nucleótido sin el nucleótido | `_pymol_sel()` traduce por número o por nombre |
| `name.split("_OC")[0]` en `Representatives` | los tres pares manuales daban el mismo tag `MAN`, así que **OC2 y OC3 se descartaban en silencio** | tag por sitio real, con regex |
| `render_site_extremes` sin mirar el brazo | podía emparejar el frame más abierto de un brazo con el más cerrado de otro | prioriza el brazo base y usa **el mismo** para abierto y cerrado |
| `fig02_structure` | chocaba con `fig02_thermodynamic_qc` | pasa a `fig16_structure` |
| pies de figura con el número escrito a mano | el informe citaba «Figura 13. Correlación cruzada» cuando el fichero era `fig15_dccm.png` | `_fig_number()` deriva el número **del nombre del fichero**; ya no puede desincronizarse |
| figuras viejas conviviendo con las nuevas | dos «figura 13» en el directorio | `Figures.prune()` borra las que la corrida ya no produce |
| persistencia de mdpocket | frecuencia de un mapa mezclada con fracción de frames en el mismo `max()` | separadas; se usa la del mapa sólo si ningún método por frame ve el sitio, y `persistence_kind` lo declara |
| docstring de `consensus.py` | seguía diciendo «el agrupamiento es por enlace simple» después de haberlo cambiado | reescrito, con el porqué |
| PMF y figura de apertura ordenaban alfabéticamente | `G1, G10, G11, G2…`; y las 3 coordenadas redundantes de 2 sitios en vez de la mejor de 6 | orden por `(rango del par, sitio)`: la mejor coordenada de seis bolsillos distintos |
| figura del sitio metálico | no avisaba de `HAM-04` | pie que declara que **no es comparable entre brazos** |

### 3.5 PyMOL: por qué no producía imágenes (resuelto)

Venía fallando desde la sesión anterior sin explicación. Son **dos** fallos
encadenados:

1. **El binario elegido estaba roto.** `_find_pymol` devolvía el primero del
   PATH, que aquí es `/usr/bin/pymol`: un envoltorio de Debian que ejecuta
   `python3 -c "import importlib.util; ..."` y luego `python3 -m pymol.__init__`.
   Con el python del sistema en **3.12** ese envoltorio usa el módulo `imp`, que
   ya no existe; y con el env de conda por delante en el PATH ni siquiera
   encuentra el módulo `pymol`. Salía con código 1 las cuatro veces.
   **En la misma máquina hay dos entornos de conda con un PyMOL sano**
   (`~/miniconda3/envs/pymol` y `~/miniconda3/envs/pymolopen`), pero nunca se
   llegaba a ellos.

   Arreglo: `_find_pymol` ahora **valida** cada candidato arrancándolo con un
   script trivial (`_works()`) y devuelve el primero que funciona. Existir no es
   funcionar. Si ninguno arranca, emite `PML-05` explicando exactamente esto.

2. **El ligando y el metal desaparecían.** Ver §3.4: máscaras numéricas.

**Verificado a mano**: `pymolopen/bin/pymol -cq overview.pml` → código 0 y los
cuatro paneles `overview_A..D.png`. En `overview_A.png` **se ve el GDP** (naranja)
y el Mg²⁺, que es justo lo que faltaba antes.

### 3.6 La reanudación de la etapa 15 no reanudaba (resuelto)

Se hizo reanudable la dinámica de bolsillos (§4.4) y **no reusaba nunca**: pedía
la columna `G5_OC3_15-19_SC`, que cpptraj no puede producir porque **el residuo
15 es una glicina** y la máscara `:15&!@H=,C,CA,N,O` no selecciona nada. cpptraj
lo dice con un `Warning: One or both masks have no atoms` perdido entre otros
doscientos, y deja la columna sin crear.

Arreglo doble: no se emite la variante `_SC` cuando uno de los dos residuos no
tiene cadena lateral pesada (se deja un comentario en el guion diciendo por qué),
y las columnas esperadas se calculan con la misma regla. Sin esto, cada corrida
recalculaba los 47 504 frames del brazo GaMD aunque el fichero estuviera
completo y bien.

### 3.7 El panel A de mdpocket salía plano (resuelto)

`residue_participation.dat` contaba «en cuántos frames distintos aparece este
residuo revistiendo algo». mdpocket **no tiene frames**: sus cavidades llevan
`frame = -1`, así que todos sus residuos daban 1/2000 ≈ 0 y su figura parecía
decir que mdpocket no ve nada.

Arreglo: para los métodos de ensemble la participación es la **frecuencia de
ocupación de su mapa** (`mean_frequency`), que es la magnitud equivalente. El
fichero, el README y el título del panel dicen cuál de las dos se usó, porque no
se calculan igual aunque se puedan comparar.

De paso, las marcas de los conjuntos de interés bajo el eje se colocan a una
fracción del rango **real** de los datos y no en un `-0.03` fijo, que aplastaba
los perfiles de los métodos con valores pequeños.

---

## 4. Lo nuevo que se añadió

### 4.1 Salida cruda de cada detector — `mdcryptic/pockets/export.py`

Lo pediste explícitamente: poder mirar cada programa por su cuenta sin pasar por
el consenso.

```
08_pockets/per_detector/README.md               índice y lo comparable entre métodos
08_pockets/per_detector/<brazo>/<método>/
    cavities.tsv               una fila por cavidad y frame, SIN agrupar, con
                               frame de muestra, frame de trayectoria, t_sim_ps,
                               t_ana_ns, centro, volumen, score y revestimiento
    per_frame.dat              por frame: nº de cavidades, V total y V máximo
    residue_participation.dat  por residuo, fracción de frames en que reviste
    native/                    ficheros del programa original, copiados FUERA
                               de scratch/ (que es borrable)
    ver_en_pymol.pml           (mdpocket) abre los mapas montados
    README.md                  qué significa cada número EN ESE MÉTODO
```

`native/` trae, según el método:

* **mdpocket**: `mdpout_freq.dx`, `mdpout_dens.dx`, las isosuperficies ya
  extraídas y la estructura de referencia. Es *la* forma nativa de mirarlo.
  `pymol ver_en_pymol.pml` lo abre con isovalores 0.5 y 0.2 ya puestos.
* **pocketminer**: `residue_scores.npy` (matriz instantánea × residuo) más la
  misma matriz en `.tsv`, y `residue_scores_mean.dat`.
* **grid / voronoi**: `centros.pdb`, los centros como pseudoátomos con el
  volumen en el campo B, para cargarlos en PyMOL y colorear por volumen.

Cada `README.md` dice, en sus propios términos: qué es el método, **qué
significa su `score`**, qué significa su persistencia, cómo mirarlo en su forma
nativa y sus **trampas conocidas**.

**Lo único comparable entre métodos** es `residue_participation.dat`: todos
definen igual la fracción de frames en que un residuo reviste alguna cavidad y
cada uno la normaliza por su propia muestra. Los `score` **no** lo son (el de
mdpocket es una frecuencia de ocupación, el de PocketMiner una probabilidad de
red neuronal, el de la rejilla es el propio volumen), y el `volumen_A3` de
PocketMiner es un **proxy** (25 Å³ por residuo) porque la red no mide geometría.
Está escrito en cada README y en la figura.

### 4.2 Figuras nuevas

| figura | qué enseña |
|---|---|
| `fig11b_global_sites` | **la comparación que justifica el estudio**: el mismo bolsillo brazo a brazo, con Δ persistencia GaMD − cMD ordenado, y un panel que declara que la atribución al boost no es limpia |
| `figD1`–`figD4` | un detector por figura: perfil por residuo, distribución de volúmenes, cavidades por frame, y un panel D con **el método explicado en sus propios términos** |
| `figD5_detector_agreement` | los cuatro perfiles por residuo superpuestos, un panel por brazo, más cuántos métodos coinciden en cada residuo |
| `fig16_structure` | el compuesto de PyMOL (antes `fig02`, que chocaba) |

`fig12_site_lining` pasa a estar sobre sitios **globales**, así que ya no enseña
sólo el primer brazo. `fig11` panel B y D, también.

### 4.3 Documentación

* `README.md`: sección nueva sobre la numeración `G<n>` (con tabla de qué
  fichero lleva qué numeración) y sobre `per_detector/`.
* `TUTORIAL.md`: consenso reescrito (líder codicioso y por qué el enlace simple
  falla), persistencia de mdpocket, numeración interna, auditoría por detector, y
  por qué las coordenadas se derivan una sola vez.
* `docs/QC_REFERENCE.md`: cuatro apartados nuevos en el Nivel 7 — la persistencia
  no siempre se mide igual, la numeración es interna de cada brazo, qué mirar
  cuando el consenso da un solo sitio gigante — y tres líneas nuevas en la lista
  mínima.
* `notebooks/MD_CRYPTIC_WALKTHROUGH.ipynb`: celda del consenso corregida (decía
  «enlace simple»), tres celdas nuevas (emparejamiento entre brazos, qué
  bolsillos se abren más, auditoría por detector) y la celda de `derive_coords`
  actualizada a la firma nueva — **antes habría dado error al ejecutarla**.

### 4.4 Rendimiento

`PocketDynamics.measure` es ahora **reanudable**: si el fichero de un brazo ya
trae todas las columnas que toca medir, se relee. La comprobación es por nombre
de columna y no por existencia del fichero, porque un fichero de otra corrida
puede tener las columnas de otro juego de sitios; en ese caso se recalcula.

Era la única etapa cara que quedaba después de la detección: cpptraj recorría los
47 504 frames del brazo GaMD en cada corrida. Con esto, rehacer sólo las figuras
ya no la cuesta.

---

## 5. Ficheros tocados en esta sesión

```
mdcryptic/pockets/crossarm.py    NUEVO      emparejamiento entre brazos, etiquetas G<n>
mdcryptic/pockets/export.py      NUEVO      volcado crudo por detector + su documentacion
mdcryptic/pockets/consensus.py              persistencia de mdpocket separada; docstring
mdcryptic/pocket_dynamics.py                coordenadas globales; reanudable; PDY-02/03/04
mdcryptic/qc.py                             hidratacion por sitio global; tag de representantes
mdcryptic/style.py                          escalonado de etiquetas de brazo estrecho
mdcryptic/figures.py                        fig_global_sites, fig_detector x2, prune(),
                                            fig_sites/site_lining/hydration a sitios globales
mdcryptic/render.py                         _pymol_sel, _tag, fig16, globs por brazo,
                                            PML-04, _find_pymol validante + PML-05
mdcryptic/reports.py                        numero de figura derivado del fichero; seccion
                                            5.1 (sitios globales) y 5.3 (por detector)
driver.py                                   cablea crossarm + export; tabla 5; prune; force
config/kras_g12v.yaml                       bloque pockets.cross_arm
README.md · TUTORIAL.md · docs/QC_REFERENCE.md · notebooks/  documentacion
```

Todo compila (`python -m compileall mdcryptic driver.py`).

---

## 6. Qué está verificado y qué queda por mirar

### Verificado en esta sesión

* **Las coordenadas de apertura son las mismas en los tres brazos** — mismo MD5
  de la lista de columnas. Era el arreglo de fondo; funcionó.
* **La corrida completa termina sin errores**: 0 error, 18 aviso, 84 info.
* **No quedan figuras con número duplicado.** `prune()` borró
  `fig10_pocket_sites`, `fig11_pocketminer_scores`, `fig12_opening`,
  `fig13_dccm` y `fig14_clusters`, que eran de la numeración vieja. Quedan 24
  PNG, cada uno con su número.
* **Las figuras nuevas se generan**: `fig11b_global_sites`, `figD1`–`figD5`.
* **Los informes salen en `.md`, `.docx` y `.pdf`**, los cuatro.
* **`per_detector/` está completo**: 3 brazos × 4 métodos, con `cavities.tsv`,
  `residue_participation.dat`, `native/` y `README.md`. Los `.dx` de mdpocket
  copiados fuera de `scratch/`, con su `ver_en_pymol.pml`.
* **PyMOL funciona y el GDP y el Mg²⁺ se ven.** Comprobado a mano
  (`overview.pml` con `~/miniconda3/envs/pymolopen/bin/pymol`: código 0, los
  cuatro paneles, GDP naranja y Mg²⁺ visibles) **y dentro del pipeline**, que
  ahora imprime:
  `PyMOL: se descarta /usr/bin/pymol (no arranca); se usa .../envs/pymol/bin/pymol`
* **La reanudación de la etapa 15 reusa de verdad**: los tres brazos dicen
  «dinámica de bolsillos ya calculada, se relee». Antes recalculaba los 47 504
  frames del brazo GaMD en cada corrida por una columna que cpptraj no podía
  producir (§3.6).
* **Los pares manuales ya no se pierden**: están OC1, OC2 y OC3 en los tres
  brazos. 67 estructuras representativas frente a las 14 de antes.
* **La figura 14 tiene una curva por brazo en cada fila**, y cada fila es un
  bolsillo distinto (G2…G7). Es la comprobación visual del arreglo de fondo.
  El resultado se lee ahí: G4 (residuos 61,62,64,68,95,96,99) pasa de p95 =
  13.9 Å en cMD a 19.2 Å en GaMD, con máximo de 26.6 Å.

* **Los renders de PyMOL salen**: `fig16_structure` más 7 PNG en
  `10_figures/pymol/` (`overview_A..D`, `G2_open`, `G3_open`, `G4_open`).
  Hallazgo `PML-03`.
* **`figD1` ya tiene señal** en su panel A (§3.7).
* **`fig11b` se lee**: leyenda completa arriba, panel A con los residuos del
  revestimiento en cada fila, panel B con las etiquetas `G<n>` a la derecha.
* **Los informes salen en los tres formatos**, con las secciones 5.1 (sitios
  globales) y 5.3 (por detector).

### Lo único que conviene mirar a ojo

Nada bloquea, pero merece una lectura tuya: **`12_reports/02_resultados.pdf`**,
sección 5.1, y **`08_pockets/consensus/global_sites.txt`**. Ahí está el resultado
del estudio y las decisiones de §7 que quizá quieras ajustar.

### Defectos de figura corregidos al revisarlas

* **`figD*` panel A plano para mdpocket** (§3.7).
* **`fig11b` panel B sin etiquetas de fila** y leyenda cortada
  («cmd_ref_n»): ahora repite las etiquetas `G<n>` a la derecha y la leyenda de
  brazos es de figura, no de eje. Ojo con el atajo: se probó con `sharey` y
  **borró las etiquetas del panel A** —las que llevan los residuos del
  revestimiento, que es la información útil de la fila— porque compartir el eje
  comparte también el formateador. Se replican los límites a mano.
  Se fijaron además `top`/`bottom` del GridSpec: en una figura alta, el 12 % que
  matplotlib reserva arriba se mide en fracción de figura, así que dejaba un
  palmo en blanco que `bbox_inches='tight'` no recorta.
* **Etiquetas de brazo pisándose en el eje cronológico**: el escalonado de los
  brazos estrechos empezaba en `level % 2`, o sea que **el primer brazo estrecho
  no se escalonaba**. Es justo el caso a separar aquí — `cmd_ref_nvt` (4 ns)
  pegado a `cmd` (100 ns). Ahora empieza en 1.

## 7. Decisiones que conviene que revises

1. **Umbral de emparejamiento entre brazos.** `pockets.cross_arm` usa
   `max_center_dist_A: 6.0` (frente a 5.0 dentro de un brazo) y el mismo
   `min_jaccard: 0.30`. Se relajó la distancia porque entre brazos el centro de
   un mismo bolsillo se desplaza más: cambian el Hamiltoniano, el ensemble y el
   muestreo. Relajarlo de más funde bolsillos vecinos en una etiqueta; de menos
   parte un bolsillo en dos etiquetas que parecen sitios distintos.

2. **83 sitios globales es mucho.** La cola son sitios que un solo método ve en
   un 1–2 % de los frames de un solo brazo. Están todos en el `.txt` y el `.json`
   por completitud, pero las figuras enseñan sólo los mejor soportados (16 en la
   11b, 14 en la 12). Si prefieres cortar antes, sube `min_persistence` o pon
   `min_methods` como condición **y** en vez de **o** en
   `Consensus._summarise` — ahora mismo entra un sitio si lo ven 2+ métodos **o**
   si su persistencia pasa de 0.20.

3. **`max_sites: 8`** en `pocket_dynamics` (7 sitios acabaron con coordenadas, 21
   coordenadas en total, 3 por sitio). Subirlo multiplica el coste de la etapa 15, que es la
   cara; ahora que es reanudable, subirlo se paga una sola vez.

4. **La atribución al boost.** Está escrita como aviso en la figura 11b, en el
   informe y en el hallazgo `PKT-06`, pero conviene que la leas: los brazos **no
   comparten Hamiltoniano ni ensemble** (`HAM-04`, `ENS-01`), así que una
   diferencia de persistencia entre cMD y GaMD es una **observación**, no una
   demostración de que la haya causado el boost. No se puede separar con estos
   datos.

5. **No se ha tocado `MD_POCKET_ANALYSIS/`.** Sigue intacto.

---

## 8. Hallazgos nuevos que emite el pipeline

| código | qué dice |
|---|---|
| `PKT-04` | cuántos sitios globales hay y cuántos están en todos los brazos |
| `PKT-06` | qué bolsillos suben de persistencia del brazo base al acelerado |
| `PKT-07` | bolsillos que **sólo** aparecen en el brazo acelerado |
| `PKX-01` | dónde está la salida cruda de cada detector |
| `PDY-01` | coordenadas de apertura derivadas, y en qué brazos se vio cada sitio |
| `PDY-02` | sitios que se quedaron **sin** coordenada, y por qué |
| `PDY-03` | no hay ninguna coordenada que seguir (aviso) |
| `PDY-04` | qué coordenadas se abren más en el brazo acelerado (compara p95, no la media) |
| `PDY-05` | el fichero de apertura de un brazo está **incompleto**, se recalcula |
| `PML-04` | ningún sitio tiene revestimiento: síntoma de agrupamiento degenerado |
| `PML-05` | hay PyMOL instalado pero ninguno arranca, con el diagnóstico |

---

## 9. Si algo sale mal

* Log de esta corrida: `/tmp/run_fix.log` (se pierde al reiniciar).
  Permanente: `logs/KRAS_G12V_GDP.log`.
* Cada script de `cpptraj` está junto a su salida:
  `cpptraj -i results/.../pocketdyn_gamd.cpptraj`.
* Rehacer una etapa desde cero: `--force`. Sólo una: `--only <etapa>`
  (`--list-analyses` las lista). Las etapas de presentación (`figures`, `tables`,
  `reports`) reactivan solas sus fuentes de datos, que están cacheadas.
* Si el consenso vuelve a dar **un solo sitio con revestimiento vacío**, es
  encadenamiento: mira `_link` en `consensus.py`. El revestimiento vacío es la
  señal de alarma.

---

## 10. Pendiente / no resuelto

* **«prueba la ip»** — lo pediste al final de la sesión y no supe a qué te
  referías. En este proyecto no hay ninguna IP, host ni puerto: es todo local
  (cpptraj, PyMOL, ficheros en disco). Si era de otro proyecto —¿`Docking_Forge`,
  que aparece en el `git status`?— dime cuál y lo miro.
* **Nada está commiteado.** `MD_CRYPTIC_ANALYSIS/` entero sigue sin seguimiento
  en git (`?? ./`). Si quieres historial, hay que añadirlo — ojo con
  `results/`, que son 5 GB, y con `.gitignore`.
