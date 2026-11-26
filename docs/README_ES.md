# `MD_CRYPTIC_ANALYSIS`

Análisis comparativo de dinámica molecular y **búsqueda no sesgada de bolsillos
crípticos** sobre trayectorias de Amber.

Todo lo que depende del sistema molecular vive en un YAML. Ningún módulo de
`mdcryptic/` contiene números de residuo, rutas ni nombres de sistema: cambiar de
proteína es copiar `config/template.yaml`, rellenarlo y lanzar.

---

## Empezar

```bash
./bootstrap.sh                                              # instalar lo que falte
python driver.py --wizard                                   # genera el YAML preguntando
#   (o a mano: cp config/template.yaml config/mi_sistema.yaml && $EDITOR …)
#   (o desde un proyecto Amby: python driver.py --import-amby /ruta/al/proyecto)
python driver.py -c config/mi_sistema.yaml --preflight      # verificar, sin calcular
python driver.py -c config/mi_sistema.yaml                  # correr
```

| si quieres… | mira |
|---|---|
| **retomar el trabajo donde se dejó** | **`CHECKPOINT.md`** |
| entender qué hace cada pieza | **`TUTORIAL.md`** |
| la teoría detrás de cada métrica | **`wiki/`** (ábrela como vault de Obsidian; índice en `wiki/00_Index.md`) |
| aprender el flujo paso a paso | `notebooks/MD_CRYPTIC_WALKTHROUGH.ipynb` |
| los controles de calidad, en general | `docs/QC_REFERENCE.md` |
| la campaña anterior (tutorial `kras_g12v`) | `docs/archivo/` — checkpoint, procedencia y reinterpretación de aquella corrida |
| los resultados | `results/<sistema>/RESULTADOS/` (informes en `12_reports/`, figuras en `10_figures/`) |
| el control de calidad que los respalda | `results/<sistema>/CONTROL_CALIDAD/` |
| dónde vive cada cosa en el código | `PROJECT_MAP.md`, o `python graphify.py query "<tema>"` |

---

## Las tres ideas de diseño

**1. Un `.in` expresa la intención de una simulación; un `md.out` expresa lo que
realmente ocurrió.** No siempre coinciden, y cuando no coinciden es exactamente
cuando importa. Todo lo que este pipeline afirma sobre las trayectorias está
leído de los `md.out`.

**2. Los problemas se reportan como datos.** Cada incidencia detectada va a un
registro de hallazgos con código estable, evidencia numérica y, como mucho, una
línea de comentario. El pipeline no decide por ti si un hallazgo invalida tu
estudio.

**3. Ningún detector de cavidades recibe una lista de residuos.** Los cuatro
métodos barren la proteína completa y devuelven el revestimiento como *salida*.
Los conjuntos de interés previo se usan sólo después, para medir solapamiento.

---

## Qué detecta solo

El módulo de procedencia reconstruye la cadena de simulación y busca:

* topologías distintas entre brazos, identificadas por el **sello de fecha** del
  `prmtop` (la ruta que imprime `pmemd` viene truncada a 30 caracteres, así que
  dos variantes del mismo nombre son indistinguibles por la ruta)
* presencia del flag `LENNARD_JONES_CCOEF` en unos brazos y no en otros — un
  cambio de Hamiltoniano disfrazado de detalle
* ensembles, temperaturas, cortes o restricciones SHAKE distintos
* tramos que no llegaron a su `nstlim`, y `NaN` en las energías (que no se
  detectan por el código de salida: hay combinaciones que terminan con 0 y dejan
  una trayectoria de basura)
* huecos y solapamientos en la cadena temporal
* desajuste entre frames de trayectoria y filas de `gamd.log` — el fallo que
  rompe una reponderación **en silencio**
* parámetros de GaMD fuera de norma: `ntcmd`/`nteb` no múltiplos de `ntave`,
  `ntave` demasiado corto para el tamaño del sistema, `sigma0` no estándar,
  boost que nunca llegó a aplicarse, parámetros distintos entre tramos de
  producción

---

## Qué calcula

```
QC             termodinámico · estructural · integridad PBC · sitio del metal · hidratación
GaMD           magnitud del boost en k_BT · anarmonicidad · estacionariedad · ESS
               PMF 1D y 2D reponderados por cumulantes de 2º orden
dinámica       PCA en base común a todos los brazos · DCCM · clustering
convergencia   RMSF por bloques · contenido cosenoidal · KL contra partición aleatoria
               · cobertura conformacional acumulada
bolsillos      mdpocket · PocketMiner · rejilla de sondas · Voronoi · consenso
               emparejamiento del MISMO bolsillo entre brazos (etiquetas G<n>)
               coordenadas de apertura DERIVADAS de la geometría de cada sitio
               salida CRUDA de cada detector, por separado y documentada
salidas        ~24 figuras (rótulos en inglés científico) · tablas CSV/MD
               · renders de PyMOL · 4 informes en .md/.docx/.pdf
```

---

## La numeración de sitios: `G<n>` es la única comparable

El consenso agrupa detecciones **dentro de un brazo** y numera los sitios 1, 2,
3… por evidencia. Esa numeración es **interna de cada brazo**: el «sitio 1» de la
cMD y el «sitio 1» de la GaMD no son el mismo bolsillo.

Por encima del consenso hay un segundo emparejamiento, `pockets/crossarm.py`, que
une los sitios de todos los brazos por centro y revestimiento y les pone una
etiqueta **global** `G<n>`. Es la que usan las figuras, las coordenadas de
apertura, los ficheros de hidratación, los renders y la tabla 5, y es la única
con la que se puede decir *«este bolsillo se abre más en la GaMD que en la cMD»*.

| dónde mirar (bajo `results/<sistema>/`) | qué numeración lleva |
|---|---|
| `RESULTADOS/08_pockets/consensus/sites_<brazo>.txt` | local del brazo — **no** comparable |
| `RESULTADOS/08_pockets/consensus/global_sites.txt` | global `G<n>` — comparable |
| `RESULTADOS/13_tables/tabla5_sitios_globales.csv` | global `G<n>` |
| `RESULTADOS/09_pocket_dynamics/opening_*.dat` | global `G<n>_OC<k>_<resA>-<resB>` |
| `CONTROL_CALIDAD/03_quality_control/hydration/hydration_G<n>_<brazo>.dat` | global `G<n>` |

Además, los **residuos** de esas tablas van en dos numeraciones: la de la
topología (la que entienden los PDB y PyMOL) y la **canónica** WT, obtenida por
alineamiento de secuencia (`pockets/canonical.py`; corrige Met0/tags). La
clasificación anatómica difusa contra los bolsillos de referencia A–F +
Nucleótido (`config/anatomies/KRAS_pockets.yaml`, editable) añade
`Match_Principal`, `Match_Secundario`, overlap de Szymkiewicz–Simpson y la
etiqueta `Conocido / Híbrido-Fusionado / Críptico Parcial / Nuevo / Ortostérico`.

---

## Auditar el consenso: la salida cruda de cada detector

El consenso es una opinión: agrupa, promedia, filtra y ordena. Para comprobarlo
hace falta ver a cada programa por su cuenta, y eso está en

```
RESULTADOS/08_pockets/per_detector/<brazo>/<método>/
    cavities.tsv               una fila por cavidad y frame, sin agrupar
    per_frame.dat              por frame: cuántas cavidades y qué volumen
    residue_participation.dat  por residuo, fracción de frames en que reviste
    native/                    ficheros del programa original (mapas .dx de
                               mdpocket, matriz cruda de PocketMiner, centros
                               como pseudoátomos para PyMOL)
    ver_en_pymol.pml           abre los mapas de mdpocket montados
    README.md                  qué significa cada número EN ESE método
```

Con una figura por detector (`figD1`–`figD4`) y una que los superpone (`figD5`).

**Lo único comparable entre métodos** es la fracción de frames en que cada
residuo reviste alguna cavidad: todos la definen igual. Los `score` no lo son —el
de mdpocket es una frecuencia de ocupación, el de PocketMiner una probabilidad de
red neuronal y el de la rejilla es el propio volumen—, y compararlos por su valor
produce conclusiones falsas. Cada `README.md` lo dice en su primera pantalla.

---

## Estructura

```
driver.py                  punto de entrada único, interactivo
bootstrap.sh               instalación en una máquina nueva
environment.yml            entorno de conda reproducible
config/
  template.yaml            plantilla comentada campo a campo
  5UQW_G12V.yaml           la instancia actual (la genera --wizard o se copia
                           de template.yaml; una por sistema)
  anatomies/               bolsillos de referencia por familia (KRAS A–F)
mdcryptic/
  config.py                carga y validación del YAML
  amberout.py              lector de md.out y gamd.log
  provenance.py            reconstrucción de la cadena e incoherencias
  preflight.py             verificación y estimación de coste
  traj.py                  lector propio de prmtop y NetCDF
  preprocess.py            concatenación, recortes y ejes de tiempo
  qc.py                    QC termodinámico, estructural y del sitio metálico
  gamd.py                  QC del boost y reponderación
  discard.py               ventana inicial: mide, propone, tú decides
  dynamics.py              PCA, DCCM, clustering
  convergence.py           las cuatro métricas de convergencia
  pockets/                 los cuatro detectores, el consenso, el
                           emparejamiento entre brazos y el volcado crudo
  pocket_dynamics.py       coordenadas de apertura derivadas
  figures.py               figuras, con rótulos en inglés
  style.py                 paleta, eje cronológico y helpers de dibujo
  render.py                renders de estructura con PyMOL
  reports.py               los cuatro informes
  interactive.py           ventanas de decisión en el terminal
  util.py                  logging, registro de hallazgos, envoltorio de cpptraj
wiki/                      la teoría: una página por métrica/algoritmo, con
                           fórmulas y códigos de hallazgo (vault de Obsidian)
notebooks/                 recorrido paso a paso
docs/                      referencia de QC; en archivo/, la campaña tutorial
tests/                     pytest (wizard, adaptador de Amby, bolsillos, layout)
external/PocketMiner/      copia podada del repo (solo src/ y models/)
results/<sistema>/
  RESULTADOS/              lo que se mira: bolsillos, figuras, informes,
                           tablas, representativos, dinámica, reponderación
  CONTROL_CALIDAD/         lo que respalda: procedencia, preprocesado, QC,
                           boost, convergencia
  scratch/                 temporales de los detectores
graphify.py                mapa consultable del proyecto (build / query)
migrate_layout.py          migra resultados antiguos al layout de dos cubos
PROJECT_MAP.md             el mapa generado (no editar a mano)
```

El layout vive en un único sitio (`mdcryptic/layout.py`); los módulos piden las
rutas con `cfg.stage_dir("08_pockets")`. Resultados anteriores a los dos cubos
se migran con `python migrate_layout.py` (reversible con `--revert`).

Cada script de `cpptraj` que se ejecuta queda guardado junto a su salida y se
puede relanzar tal cual con `cpptraj -i <fichero>`.

---

## Requisitos

Duro: `cpptraj` (viene con AmberTools), numpy, scipy, matplotlib, pyyaml.
El asistente (`--wizard`, `--import-amby`) usa además `ruamel.yaml` y `rich`;
el bot de Telegram (`--telegram`), `requests`. Todo está en `environment.yml`.

Opcionales, cada uno desactiva sólo lo suyo: `fpocket` (método `mdpocket`),
un entorno con TensorFlow y el repositorio de PocketMiner (método
`pocketminer`), `scikit-learn` (clustering de cavidades más rápido),
`pypandoc` + `weasyprint` (informes en `.docx` y `.pdf`).

`bootstrap.sh --check` te dice qué falta sin instalar nada.
