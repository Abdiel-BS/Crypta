# TUTORIAL — `MD_CRYPTIC_ANALYSIS`

Qué es cada pieza, para qué sirve, cómo se invoca y qué deja detrás.

Está escrito para que puedas (a) repetir este análisis, (b) entender qué hace
cada bloque cuando lo ejecutes paso a paso en el notebook, y (c) llevártelo a
otro sistema molecular sin tocar una sola línea de Python.

---

## 0. La regla que gobierna todo el diseño

> **Ningún módulo de `mdcryptic/` contiene números de residuo, rutas de fichero
> ni nombres de sistema.** Todo eso vive en el YAML de configuración. Si para
> cambiar de sistema molecular tuvieras que editar un `.py`, es un bug.

De ahí salen las tres consecuencias prácticas:

1. Cambiar de proteína = copiar `config/template.yaml`, rellenarlo y lanzar.
2. Cualquier valor que aparezca en un informe se puede rastrear hasta el YAML
   o hasta un fichero de salida de `pmemd`.
3. Las decisiones que no se pueden automatizar se **preguntan**, y quedan
   escritas en `04_decisiones` para que la corrida sea reproducible.

---

## 1. Puesta en marcha

```bash
# 1) instalar (una sola vez por máquina)
./bootstrap.sh                    # crea los entornos que falten
./bootstrap.sh --check            # sólo comprobar, no instala nada
./bootstrap.sh --minimal          # sin detectores de bolsillos

# 2) preparar el sistema — tres caminos
python driver.py --wizard                      # a) asistente: autodetecta máscaras y brazos
python driver.py --import-amby /ruta/proyecto  # b) importar un proyecto de Amby
cp config/template.yaml config/mi_sistema.yaml # c) a mano, campo a campo
$EDITOR config/mi_sistema.yaml

# 3) verificar SIN calcular nada
python driver.py --config config/mi_sistema.yaml --preflight

# 4) correr
python driver.py --config config/mi_sistema.yaml
```

`bootstrap.sh` crea hasta tres entornos de conda, deliberadamente separados
porque sus dependencias son incompatibles entre sí:

| entorno | contiene | por qué va aparte |
|---|---|---|
| `mdcryptic` | cpptraj, numpy, scipy, matplotlib, jupyterlab | es el entorno de trabajo |
| `fpocket4` | el binario `mdpocket` | es C, y sus dependencias chocan con AmberTools |
| `pocketminer` | TensorFlow y el modelo | su versión de numpy es incompatible con la del resto |

El driver los localiza solo: busca los binarios en el `PATH` y luego en los
`envs` de conda del usuario.

Para reutilizar un entorno de AmberTools que ya tengas:
`ANALYSIS_ENV=AmberTools26 ./bootstrap.sh`

---

## 2. El driver

`driver.py` es el único punto de entrada. Todo lo demás son módulos que él
orquesta.

| opción | para qué |
|---|---|
| `--config`, `-c` | el YAML. Obligatorio (salvo con `--wizard` o `--import-amby`). |
| `--wizard` | asistente interactivo: genera `config/<nombre>.yaml` desde cero, conservando los comentarios de la plantilla |
| `--import-amby DIR` | construye el YAML desde un proyecto del driver Amby (ensambla fragmentos con cpptraj) |
| `--preflight` | verifica todo y estima el coste, **sin calcular nada**. Úsalo siempre antes de una corrida larga. |
| `--yes`, `-y` | no preguntar; acepta todos los valores por defecto. Para lanzar desatendido. |
| `--only A,B` | ejecutar sólo esos análisis |
| `--skip A,B` | saltar esos análisis |
| `--force` | rehacer las etapas que ya tienen salida en disco |
| `--list-analyses` | listar los análisis disponibles y salir |
| `--telegram` | las ventanas de decisión y el progreso llegan por el bot de Telegram (token en `~/.config/mdcryptic/telegram.json` o `$TELEGRAM_TOKEN`) |

Los logs del wizard y del importador quedan en `logs/`.

Es **reanudable**: una etapa que ya dejó su salida se salta. Si algo muere a
mitad, relanzas el mismo comando y continúa donde iba.

### Lo que hace el driver, en orden

```
1. Verificación de entradas ......... preflight.py
2. Procedencia de las trayectorias .. provenance.py + amberout.py
3. Qué se va a calcular ............. selección interactiva de análisis
4. Coste estimado ................... tiempo, disco y RAM, contra tu presupuesto
5. Preprocesado ..................... preprocess.py
6. QC termodinámico ................. qc.py :: ThermoQC
7. QC estructural ................... qc.py :: StructuralQC
8. Sitio del metal .................. qc.py :: MetalSiteQC
9. QC del boost de GaMD ............. gamd.py :: GamdQC
10. Ventana válida .................. discard.py    <- ventana interactiva
11. Dinámica global ................. dynamics.py :: GlobalDynamics
12. Clustering ...................... dynamics.py :: Clustering
13. Convergencia .................... convergence.py
14. Detección de bolsillos .......... pockets/
15. Dinámica de los bolsillos ....... pocket_dynamics.py
15b. Hidratación .................... qc.py :: HydrationQC
15c. Representantes ................. qc.py :: Representatives
16. Reponderación ................... gamd.py :: Reweighter
17. Figuras ......................... figures.py
18. Tablas .......................... driver.py :: _tables
19. Informes ........................ reports.py
```

### Las tres ventanas interactivas

**(a) Requisitos que faltan.** Si falta algo no imprescindible, el driver dice
qué análisis quedan afectados, por qué ese requisito hace falta y cómo
conseguirlo, y te pregunta si sigues. Si aceptas, desactiva sólo los métodos
afectados y lo anota como hallazgo.

**(b) Qué análisis correr.** Lista con casillas, todo marcado por defecto.
Escribes los números que quieras **alternar**: lo normal es querer casi todo y
apagar uno o dos, y escribir sólo lo que se apaga es menos trabajo. Si apagas
un análisis del que depende otro, el segundo se apaga en cascada y se te dice.

**(c) Ventana inicial a descartar.** Sólo aparece si alguna señal se sale de su
umbral. Llega con los números delante, la explicación de qué significa cada
señal, y tres opciones: aceptar la propuesta, escribir otra ventana, o no
descartar nada.

---

## 3. Los módulos, uno a uno

### `mdcryptic/config.py` — carga y validación
Lee el YAML, lo valida y resuelve todos los `null`. Falla temprano y con
explicación: una clave mal escrita, una ruta inexistente o un brazo `gamd` sin
`gamd.log` se detectan aquí, antes de gastar horas.

Deja en `results/<sistema>/config_resolved.yaml` el config **efectivo**, con
una cabecera que dice qué valores se resolvieron solos y a qué. Ese fichero
reproduce la corrida exactamente.

### `mdcryptic/amberout.py` — leer lo que pmemd declaró
Parsea `md.out` y `gamd.log`.

La distinción que importa: **un `.in` expresa la intención de una simulación; un
`md.out` expresa lo que realmente ocurrió.** No siempre coinciden. Todo el
módulo de procedencia se apoya en leer el segundo.

Dos detalles que resuelven problemas reales:

* **Identidad de la topología por sello de fecha.** `pmemd` trunca la ruta del
  `prmtop` a 30 caracteres en el `md.out`, así que dos variantes del mismo
  nombre (`sistema.prmtop` y `sistema_1264.prmtop`) son indistinguibles por la
  ruta. Pero también copia el sello `Version = ... Date = ...` de la cabecera
  del `prmtop`, y **ese sí** identifica el fichero sin ambigüedad.
* **`ntt` no se imprime.** `pmemd` no escribe `ntt` en el bloque `CONTROL DATA`;
  escribe el encabezado del termostato que eligió (`Langevin dynamics
  temperature regulation:`). El ensemble se deduce de ahí, no del `.in`.

### `mdcryptic/provenance.py` — reconstruir la cadena y buscar incoherencias
Reconstruye la cadena temporal tramo a tramo y compara los brazos entre sí.
Emite hallazgos con códigos estables que se pueden citar:

| código | qué detecta |
|---|---|
| `PRV` | procedencia, huecos y solapamientos en la cadena temporal |
| `HAM` | Hamiltoniano: topologías distintas, 12-6-4 presente en unos brazos y no en otros, cortes o SHAKE distintos |
| `ENS` | ensemble, temperatura, `dt_ps` mal declarado |
| `TRN` | tramos que no llegaron a su `nstlim`, `NaN` en las energías |
| `ALN` | desajuste entre frames de trayectoria y filas de `gamd.log` |
| `GMD` | `ntcmd`/`nteb` no múltiplos de `ntave`, `ntave` corto, `sigma0` no estándar, boost que nunca se aplicó, parámetros de boost distintos entre tramos |

Éste es el módulo que automatiza el trabajo de detective: lo que antes había
que sacar leyendo `md.out` a mano, ahora sale solo.

### `mdcryptic/preflight.py` — verificar antes de gastar
Comprueba, **organizado por análisis** y no por tipo de recurso: binarios,
módulos de Python, topologías, máscaras (resolviéndolas contra la topología),
conjuntos de interés previo y estructura de referencia. Después estima tiempo,
disco y RAM, y los compara con la máquina y con tu presupuesto.

Cuando algo falla, lo que hace falta saber no es «falta el binario X» sino «el
análisis de cavidades no se puede hacer porque falta X, y éstas son tus tres
salidas». Por eso los requisitos van agrupados por análisis afectado.

### `mdcryptic/traj.py` — lectura de prmtop y NetCDF
Lector propio, sin dependencias más allá de numpy y scipy.

Existe porque **`pytraj` puede abortar el proceso entero** con
`double free or corruption` en algunas combinaciones con numpy 2.x. Un fallo
nativo así no se puede capturar desde Python —mata el intérprete— y en un
pipeline largo eso significa perder todo el trabajo hecho. Leer los dos formatos
a mano son doscientas líneas y elimina el problema, además de quitar una
dependencia binaria a la hora de llevar esto a otra máquina.

`cpptraj` se sigue usando para todo lo que hace mejor que nosotros: `autoimage`,
alineamientos, SASA, clustering, PCA, DSSP.

### `mdcryptic/preprocess.py` — concatenación
Produce **dos versiones** de cada brazo:

* **Soluto** — sin aguas ni sal, con `autoimage` y alineado por RMS. Todos los
  frames. Base de RMSD, RMSF, PCA, DCCM, clustering, cavidades.
* **Sistema completo** — con solvente, sólo `autoimage`, estriado. Base de la
  hidratación y de la coordinación del metal.

Lo que **no** hace en silencio: no rellena huecos entre tramos, no promedia
sobre frames solapados, no descarta ventana por su cuenta.

Escribe dos ejes de tiempo por brazo:

* `t_simulation_ps` — tiempo real de Amber, **conserva los huecos**. Es el eje
  honesto.
* `t_analysis_ns` — índice × dt desde 0, equiespaciado. Es el eje que permite
  superponer brazos que empiezan en instantes distintos de la cadena.

Concatena también los `gamd.log` **aplicando los mismos recortes** que a la
trayectoria. Es el punto donde un *reweighting* se rompe en silencio si no se
cuida: el ΔV de la fila *i* tiene que ser el del frame *i*.

### `mdcryptic/qc.py` — controles de calidad
Tres clases:

* `ThermoQC` — de los `md.out`: temperatura frente a `temp0`, deriva de volumen
  y densidad, estacionariedad de la energía total, `NaN`. Se hace **antes** de
  mirar ninguna estructura.
* `StructuralQC` — vía `cpptraj`: RMSD, RMSF, radio de giro, SASA, puentes de
  hidrógeno, DSSP.
* `HydrationQC` — aguas en la capa de solvatación y **dentro de cada sitio
  detectado**. Una cavidad que se abre pero no se hidrata no es un sitio de
  unión: es un hueco de empaquetamiento, y la distinción decide si un bolsillo
  críptico es drugable.
* `Representatives` — extrae los PDB que hay que mirar a ojo: un representante
  por *cluster*, y por cada coordenada de apertura el frame **más abierto** y el
  más cerrado. El más abierto es el que usarías para acoplamiento molecular.

**Tres opciones que existen porque el coste importa** (todas en `structural_qc`
del YAML):

| opción | por defecto | por qué |
|---|---|---|
| `sasa_method` | `surf` | LCPO tarda ~0.02 s/frame; `molsurf` (Connolly exacto) ~0.17. En 47 000 frames son **16 minutos frente a 2.2 horas**, para una diferencia de pocos Å² que ninguna conclusión de este pipeline distingue |
| `hbond_series` | `false` | guardar la serie temporal de cada puente son miles de vectores de longitud n_frames, y domina el coste de la etapa sin que el pipeline lo use |
| `dssp_per_frame` | `false` | el mapa residuo × frame es útil para una figura y caro de generar; el resumen por residuo se calcula siempre |
* `MetalSiteQC` — **detecta la primera esfera de coordinación por distancia** en
  el primer frame, y sigue esos átomos. No recibe una lista de residuos, así que
  vale para cualquier catión de cualquier sistema.

Un detalle no obvio del parser de energías: `pmemd` intercala bloques de
PROMEDIOS y de FLUCTUACIONES RMS con el mismo formato que un bloque normal. Si
se cuelan, el de fluctuaciones mete una «temperatura» de 2 K en la serie y
arruina cualquier media. Se detectan por su encabezado y se descartan.

### `mdcryptic/gamd.py` — QC del boost y reponderación
**Por qué hay que reponderar.** GaMD no muestrea V(r) sino V(r) + ΔV(r). Un
histograma crudo de GaMD no es comparable con uno de cMD: las poblaciones están
sesgadas justo donde el boost fue mayor.

**Por qué no se usa el promedio exponencial exacto.** exp(βΔV) está dominado por
la cola de ΔV: unos pocos frames se llevan casi todo el peso. El módulo calcula
el **tamaño de muestra efectivo** para que veas la magnitud del problema con tus
datos.

**Qué certifica que el cumulante de 2º orden vale.** La **anarmonicidad** γ:

```
γ = S_gauss(σ) − S_estimada  =  ½·ln(2πe·σ²) − S_hist
```

γ ≈ 0 significa que ΔV es prácticamente gaussiano. γ grande significa que el PMF
reponderado arrastra un error **sistemático** que no se reduce simulando más
tiempo, porque no es error estadístico sino de la aproximación.

Se comprueban además: magnitud del boost en unidades de *k*ᴮ*T* (un boost de
pocos *k*ᴮ*T* no acelera nada apreciable, y hay que saberlo **antes** de
atribuir a la aceleración cualquier diferencia), estacionariedad por bloques, y
fracción de frames con ΔV = 0.

### `mdcryptic/discard.py` — ventana inicial
Mide tres señales y propone descartar hasta la más tardía:
RMSD frente a la referencia, ⟨ΔV⟩ en los brazos GaMD, y rotura de contactos de
la primera esfera del metal.

El criterio de estacionariedad compara cada bloque con el **valor convergido**
(la media de la segunda mitad), no con el bloque anterior. Comparar bloques
consecutivos es muy frágil al ruido: un único salto grande cerca del final
empujaría el corte hasta el final y acabaría proponiendo tirar el 90 % de los
datos por una fluctuación.

Si el criterio exigiera recortar más de la mitad, no propone nada: dice que la
serie **no converge**, que es una conclusión distinta de «hay que recortar».

### `mdcryptic/dynamics.py` — PCA, DCCM, clustering
La PCA se hace sobre **todos los brazos apilados, en una base común**. Dos PCA
independientes producen dos bases distintas, y proyectar cada brazo sobre «su»
PC1 compara dos ejes que no son el mismo.

Del clustering, lo informativo no es cuántos clusters salen sino **cómo se
reparten en el tiempo**: si cada cluster ocupa un bloque temporal contiguo y no
se vuelve a visitar, la trayectoria no está muestreando un equilibrio, está
derivando. Eso se mide y se reporta (`CLU-01`).

### `mdcryptic/convergence.py` — cuatro métricas independientes
| métrica | qué mide | cuándo preocupa |
|---|---|---|
| CV del RMSF entre bloques | ¿la flexibilidad medida depende de qué trozo mires? | > 25 % |
| contenido cosenoidal (Hess 2000) | ¿es el modo distinguible de deriva difusiva? | > 0.5 |
| KL entre mitades / KL de partición aleatoria | ¿se repite la trayectoria a sí misma? | ≫ 1 |
| cobertura conformacional acumulada | ¿satura la exploración? | último bloque aporta > 10 % |

La KL se compara contra el suelo de ruido —la divergencia que da partir los
mismos datos **al azar**— porque la KL absoluta depende del número de frames y
de bins, y el cociente no.

El contenido cosenoidal es el control más exigente y suele ser el primero en
fallar. Un valor alto **no** dice que el modo sea ruido: dice que, con los datos
disponibles, es indistinguible de deriva difusiva.

### `mdcryptic/pockets/` — búsqueda no sesgada
**Ningún detector recibe una lista de residuos.** Los cuatro barren la proteína
completa y devuelven los residuos de revestimiento como *salida*.

| fichero | qué contiene |
|---|---|
| `base.py` | estructuras comunes, muestreo de frames, escritura de submuestras y PDB |
| `grid.py` | rejilla de sondas con enterramiento por lanzamiento de 26 rayos |
| `voronoi.py` | teselación de Delaunay; esferas vacías entre 3.0 y 6.2 Å |
| `runner.py` | envoltorios de `mdpocket` y de PocketMiner, y lector de OpenDX |
| `detect.py` | orquestador: prepara submuestras, lanza cada método, recoge |
| `consensus.py` | agrupa detecciones en sitios persistentes y mide solapamientos |
| `crossarm.py` | empareja el **mismo** sitio entre brazos y le da etiqueta `G<n>` |
| `export.py` | vuelca la salida **cruda** de cada detector, documentada |

Los detectores ven **sólo la proteína**, sin ligando ni metal. Es deliberado:
con el ligando dentro su sitio queda ocupado y no se detecta, y se pierde el
mejor control positivo que existe. El sitio del nucleótido aparecerá como una
cavidad grande y persistente: **no es un falso positivo, es la validación de que
los umbrales están bien puestos.**

**Consenso.** Dos detecciones son del mismo sitio si sus centros están cerca
**y** comparten revestimiento. Se exigen las dos condiciones porque cada una
falla por su lado.

El agrupamiento es por **líder codicioso**: cada detección se compara con el
*representante* de cada sitio ya abierto, y el representante se actualiza de
forma incremental. Se probó antes con enlace simple y no vale: **encadena**. Con
miles de detecciones repartidas por la superficie siempre existe una cadena de
vecinos compatibles que une dos bolsillos opuestos, y todo acaba en un único
sitio gigante cuyo revestimiento «presente en más de la mitad de las
detecciones» es el conjunto vacío. El representante incremental conserva lo que
motivaba el enlace simple —un bolsillo críptico se **desplaza** al abrirse y debe
seguir acumulando en el mismo sitio— sin heredar el encadenamiento.

**Criptidad** = 0.6·4p(1−p) + 0.4·CV(volumen). Un sitio siempre abierto no es
críptico; uno que no aparece nunca no es un sitio. El máximo está en
persistencia intermedia.

**Persistencia: cuidado con mdpocket.** Para los métodos que detectan por frame,
la persistencia es la fracción de frames en que el sitio aparece. mdpocket no
detecta por frame: acumula sobre el ensemble y devuelve un mapa de densidad, así
que su «persistencia» es la frecuencia media de ese mapa. Mide lo mismo
conceptualmente, pero **no es la misma magnitud**, así que sólo se usa cuando
ningún método por frame ve el sitio, y el JSON lo declara en `persistence_kind`.

**La numeración del consenso es INTERNA de cada brazo.** El «sitio 1» de la cMD
y el «sitio 1» de la GaMD no son el mismo bolsillo: el orden depende de cuántos
métodos vieron cada sitio *en ese brazo*. Por eso existe `crossarm.py`, que
empareja los sitios de todos los brazos por centro y revestimiento y les da una
etiqueta **global** `G<n>` — la única con la que se puede afirmar *«este bolsillo
se abre más en la GaMD que en la cMD»*. Esa etiqueta es la que usan las figuras,
las coordenadas de apertura, los ficheros de hidratación, los renders de PyMOL y
la tabla 5.

**Auditar el consenso.** El consenso funde: agrupa, promedia, filtra y ordena.
Para comprobarlo, `export.py` deja a cada programa por su cuenta en
`08_pockets/per_detector/<brazo>/<método>/`: la detección sin agrupar, el perfil
de participación por residuo, los ficheros nativos del programa —los mapas `.dx`
de mdpocket con un `.pml` listo para abrirlos, la matriz cruda de PocketMiner,
los centros como pseudoátomos— y un `README.md` que explica qué significa cada
número **en ese método**. Lo único comparable entre métodos es la fracción de
frames en que cada residuo reviste alguna cavidad; los `score` no lo son.

### `mdcryptic/pocket_dynamics.py` — coordenadas derivadas
Aquí está la diferencia con el análisis anterior: las coordenadas de apertura
**se derivan** de la geometría de cada sitio detectado.

1. Se toman los Cα del revestimiento del sitio.
2. Se descompone la nube por SVD; el signo de la proyección sobre el primer
   vector singular separa los residuos en dos **paredes**.
3. Se buscan pares inter-pared **en contacto** en la referencia **y separados en
   secuencia**. En contacto: un par ya lejano puede alejarse más por simple
   deriva y no distingue apertura de ruido. Separados en secuencia: dos residuos
   consecutivos están a ~3.8 Å de Cα a Cα *siempre*, porque los une el enlace
   peptídico, así que su distancia no puede cambiar y como coordenada no mide
   nada. Es el modo de fallo silencioso de este paso.

**Se derivan una sola vez, de los sitios globales, y se miden iguales en todos
los brazos.** Derivarlas por brazo daba a un mismo bolsillo un nombre distinto en
cada uno —y a bolsillos distintos el mismo nombre—, así que sus series no se
podían superponer y la figura de apertura acababa con una fila por brazo en vez
de una curva por brazo sobre la misma fila. Con la definición común, comparar
cMD y GaMD es comparar **la misma distancia entre los mismos dos residuos**.

Un sitio puede quedarse sin coordenada: si su revestimiento tiene menos de cuatro
residuos, o si la SVD no encuentra ningún par de paredes opuestas en contacto y a
la vez separado en secuencia (cavidades muy planas, o revestidas por un solo
tramo de cadena, donde «apertura» como distancia entre dos residuos no está bien
definida). Se registra como hallazgo `PDY-02` y el sitio se sigue reportando; lo
que no se reporta es una coordenada que no mide lo que dice medir.

### `mdcryptic/figures.py` y `reports.py`
Las figuras llevan los rótulos en **inglés científico**, para que sean
directamente reutilizables en un manuscrito. Los informes van en el idioma de
`reports.report_language`. Es una decisión expuesta en `figures.language`.

Los informes se escriben primero en Markdown (la fuente editable) y de ahí a
`.docx` (pandoc) y `.pdf` (HTML + weasyprint, sin necesidad de LaTeX).

---

## 4. Qué deja en `results/<sistema>/`

```
config_resolved.yaml         el config efectivo, con los null resueltos
findings.json                todos los hallazgos, con su evidencia
01_provenance/               cadena reconstruida, preflight, decisiones de descarte
02_preprocessing/            trayectorias derivadas + ejes de tiempo + gamd.log concatenado
03_quality_control/          thermodynamic/ structural/ metal_site/
04_gamd_qc/                  estadística del boost
05_global_dynamics/          PCA, DCCM, correlaciones por grupo
06_clustering/               clusters y representantes por brazo
07_convergence/              RMSF por bloques, métricas de convergencia
08_pockets/                  detecciones por método y brazo
                             consensus/     sitios por brazo + global_sites.txt
                             per_detector/  salida CRUDA de cada detector,
                                            con sus ficheros nativos y su README
09_pocket_dynamics/          coordenadas de apertura derivadas y sus series
10_figures/                  PNG a 300 dpi + PDF vectorial + pymol/ (renders)
14_representatives/          PDB de clusters y de los extremos de apertura
11_reweighting/              PMF 1D y 2D
13_tables/                   CSV + Markdown
12_reports/                  los cuatro informes en .md/.docx/.pdf
scratch/                     temporales de los detectores (se puede borrar)
```

**Cada script de `cpptraj` que se ejecutó queda guardado junto a su salida** y se
puede relanzar tal cual con `cpptraj -i <fichero>`. Es el registro reproducible
de lo que se hizo.

---

## 5. Llevarlo a otro sistema molecular

Sólo se edita el YAML. La lista de lo que hay que cambiar, por orden:

1. `system.name`, `system.description`, `system.temperature` — la temperatura
   debe coincidir con `temp0`; el preflight lo verifica leyendo los `md.out`.
2. `topologies` — una entrada por `prmtop`. Todas deben tener el mismo número y
   orden de átomos.
3. `masks` — al menos `protein`. `ca` y `backbone` se derivan solas si las dejas
   en `null`. `ligand`, `metal` y `regions` son opcionales.
4. `arms` — un brazo por trayectoria a comparar. Al menos uno con
   `role: baseline`. Los brazos `gamd` exigen `gamdlog` en cada tramo.
5. `target_sets` — opcional. Déjalo en `{}` para una búsqueda completamente
   ciega.
6. `preprocess.reference` — la estructura contra la que se alinea y se miden los
   RMSD.

Después:

```bash
python driver.py --config config/mi_sistema.yaml --preflight
```

El preflight resuelve cada máscara contra la topología y te dice cuántos átomos
y residuos selecciona. **Una máscara que seleccione cero átomos detiene el
análisis**: casi siempre es un desfase de numeración entre el `prmtop` y la
fuente de la que copiaste los residuos, y produciría resultados silenciosamente
equivocados.

---

## 6. Los scripts del análisis anterior (`MD_POCKET_ANALYSIS`)

Para qué se usó cada uno y dónde está su equivalente ahora. El directorio
antiguo se conserva intacto como referencia histórica.

| script antiguo | para qué se usó | equivalente ahora |
|---|---|---|
| `00_env.sh` | rutas, topologías y las 13 máscaras, todo fijado a mano | `config/*.yaml` |
| `01_preprocess_cMD.cpptraj` / `_GaMD` | dos copias del mismo script con las rutas cambiadas | `preprocess.py`, una implementación sobre la lista de brazos |
| `02_reference_structure.cpptraj` | extraer el t=0 de producción | `preprocess.reference` en el YAML |
| `03_pocket_geometry_probe.py` | separar el bolsillo en dos paredes por SVD | `pocket_dynamics.py`, ahora sobre los sitios **detectados** |
| `04_hydration_*.cpptraj` | aguas del bolsillo | `qc.py`, análisis `hydration` |
| `05_qc_*.cpptraj` | RMSD, RMSF, Rg, SASA, puentes de H | `qc.py :: StructuralQC` |
| `06_parse_mdout_v2.py` | leer series de energía de los `md.out` | `qc.py :: parse_energy_series` |
| `07_pocket_dynamics_*.cpptraj` | distancias OC1–OC5 fijadas a mano | `pocket_dynamics.py`, coordenadas derivadas |
| `08_pca_joint.cpptraj` | PCA en espacio común | `dynamics.py :: GlobalDynamics.run_pca` |
| `09_cluster_*.cpptraj` | clustering por brazo | `dynamics.py :: Clustering` |
| `10_coupling_analysis.py` | DCCM y correlación entre grupos | `dynamics.py :: run_dccm`, `group_correlations` |
| `11_style.py` … `28_fig1_workflow.py` | 14 scripts de figuras, uno por figura | `figures.py`, una clase |
| `15_mg_site_history.cpptraj` | seguimiento del sitio del Mg²⁺ con residuos fijos | `qc.py :: MetalSiteQC`, **detecta** la primera esfera |
| `16_validated_window.cpptraj` | ventana 50–300 ns, fijada a mano | `discard.py`, ventana interactiva con criterio medido |
| `17_window_stats.py` | estadística de la ventana | integrado en el QC |
| `19_cavity_grid.py`, `20_cavity_ensemble.py` | detector de rejilla centrado en el bolsillo predicho | `pockets/grid.py`, ahora barre la proteína entera |
| `32_adjacent_cavity_scan.py` | búsqueda en el borde del bolsillo predicho | `pockets/`, los cuatro detectores sin centro previo |
| `29_tables.py` | tablas 1–4 | `driver.py :: _tables` |
| `30_make_reports.sh`, `31_render_reports.py` | render a docx/pdf | `reports.py` |
| `run_chain.sh` | cadena de 6 de los ~33 pasos | `driver.py`, las 19 etapas |

**Lo que cambia de fondo**, más allá del refactor: en el análisis anterior los
13 residuos de PocketMiner eran el **punto de partida** de todo, y los
detectores de cavidades se centraban en ellos. Ahora son un `target_set` que se
usa **sólo después** de detectar, para medir cuánto solapa lo encontrado con lo
que se esperaba. La búsqueda es ciega.

---

## 7. Preguntas frecuentes de la vida real

**El preflight dice que una máscara selecciona 0 átomos.**
Es un desfase de numeración. Mira la numeración real:
`cpptraj -p tu.prmtop --resmask '*'` y ajusta la máscara.

**`mdpocket` aborta con `malloc(): corrupted top size`.**
Es un desbordamiento de búfer de fpocket con rutas largas (>~100 caracteres).
El pipeline ya lo esquiva escribiendo la lista de PDB en rutas **relativas**. Si
lo ves lanzando fpocket a mano, acorta las rutas.

**El brazo GaMD tiene más frames que filas de `gamd.log`.**
El proceso murió con el buffer del log por detrás del `.nc`. El hallazgo
`ALN-01` te dice el recorte exacto que hay que poner en `keep`.

**El driver propone descartar casi toda la trayectoria.**
No debería: si el criterio exigiera más de la mitad, dice que la serie **no
converge** en vez de proponer un recorte. Si aun así lo ves, mira `<dV>` y el
RMSD en las figuras 3 y 6 antes de aceptar.

**Quiero rehacer sólo las figuras y los informes.**

```bash
python driver.py -c config/x.yaml --only figures,tables,reports
```

Ojo con un matiz: el driver **vuelve a recorrer el pipeline**, pero las etapas
caras están cacheadas y se releen del disco en vez de recalcularse —
preprocesado, QC estructural, sitio del metal y las detecciones de cavidades.
Lo que sí se recalcula cada vez es lo barato: PCA, DCCM, *clustering*,
convergencia y reponderación. En la práctica, rehacer figuras e informes de una
corrida ya hecha son unos minutos, no la corrida entera. Con `--force` se
rehace todo.

**Se me quedó sin espacio.**
`results/*/scratch/` se puede borrar entero; se regenera. Y subir
`preprocess.full.stride` divide el peso de la versión con solvente
proporcionalmente.
