# PROJECT_MAP — MD_CRYPTIC_ANALYSIS

> Generado por `python graphify.py build`. **No editar a mano.**
> Para consultas puntuales: `python graphify.py query "<tema>"`.

## Etapas de análisis → módulos

| análisis | módulos |
|---|---|
| `provenance` | `mdcryptic/provenance.py`, `mdcryptic/amberout.py` |
| `thermodynamic_qc` | `mdcryptic/qc.py` |
| `structural_qc` | `mdcryptic/qc.py` |
| `metal_site` | `mdcryptic/qc.py` |
| `hydration` | `mdcryptic/qc.py` |
| `gamd_qc` | `mdcryptic/gamd.py` |
| `gamd_reweight` | `driver.py`, `mdcryptic/gamd.py` |
| `global_dynamics` | `mdcryptic/dynamics.py` |
| `clustering` | `mdcryptic/dynamics.py` |
| `convergence` | `mdcryptic/convergence.py` |
| `pocket_detection` | `mdcryptic/pockets/detect.py`, `mdcryptic/pockets/runner.py`, `mdcryptic/pockets/consensus.py`, `mdcryptic/pockets/crossarm.py`, `mdcryptic/pockets/export.py`, `mdcryptic/pockets/canonical.py`, `mdcryptic/pockets/anatomy.py` |
| `pocket_dynamics` | `mdcryptic/pocket_dynamics.py` |
| `representatives` | `mdcryptic/qc.py`, `mdcryptic/render.py` |
| `figures` | `mdcryptic/figures.py`, `mdcryptic/render.py` |
| `tables` | `driver.py` |
| `reports` | `mdcryptic/reports.py` |

## Carpetas de salida (por sistema en `results/<sys>/`)

| carpeta | cubo | la escriben |
|---|---|---|
| `01_provenance` | `CONTROL_CALIDAD` | `driver.py`, `mdcryptic/discard.py`, `mdcryptic/layout.py` |
| `02_preprocessing` | `CONTROL_CALIDAD` | `mdcryptic/layout.py`, `mdcryptic/preprocess.py` |
| `03_quality_control` | `CONTROL_CALIDAD` | `mdcryptic/figures.py`, `mdcryptic/layout.py`, `mdcryptic/qc.py` |
| `04_gamd_qc` | `CONTROL_CALIDAD` | `mdcryptic/gamd.py`, `mdcryptic/layout.py` |
| `07_convergence` | `CONTROL_CALIDAD` | `mdcryptic/convergence.py`, `mdcryptic/layout.py` |
| `05_global_dynamics` | `RESULTADOS` | `mdcryptic/dynamics.py`, `mdcryptic/layout.py` |
| `06_clustering` | `RESULTADOS` | `mdcryptic/dynamics.py`, `mdcryptic/layout.py` |
| `08_pockets` | `RESULTADOS` | `driver.py`, `mdcryptic/config.py`, `mdcryptic/layout.py`, `mdcryptic/pockets/consensus.py`, `mdcryptic/pockets/crossarm.py`, `mdcryptic/pockets/detect.py`, `mdcryptic/pockets/export.py`, `mdcryptic/visualization.py` |
| `09_pocket_dynamics` | `RESULTADOS` | `mdcryptic/layout.py`, `mdcryptic/pocket_dynamics.py` |
| `10_figures` | `RESULTADOS` | `driver.py`, `mdcryptic/figures.py`, `mdcryptic/graphify.py`, `mdcryptic/layout.py`, `mdcryptic/render.py` |
| `11_reweighting` | `RESULTADOS` | `driver.py`, `mdcryptic/layout.py` |
| `12_reports` | `RESULTADOS` | `driver.py`, `mdcryptic/layout.py`, `mdcryptic/reports.py`, `migrate_layout.py` |
| `13_tables` | `RESULTADOS` | `driver.py`, `mdcryptic/layout.py` |
| `14_representatives` | `RESULTADOS` | `driver.py`, `mdcryptic/layout.py`, `mdcryptic/qc.py`, `mdcryptic/render.py`, `mdcryptic/reports.py`, `mdcryptic/visualization.py` |

## Módulos

### `mdcryptic/__init__.py`
MD_CRYPTIC_ANALYSIS - analisis comparativo de dinamica y busqueda no sesgada de

### `mdcryptic/amberout.py`
Lector de ficheros md.out de pmemd/sander y de gamd.log.
- clases: `MdOut` (:43), `GamdLog` (:389)

### `mdcryptic/amby_adapter.py`
Adaptador para importar proyectos desde el driver Amby de forma automatizada.

### `mdcryptic/builder.py`

### `mdcryptic/config.py`
Carga, validacion y normalizacion del YAML de configuracion.
- clases: `ConfigError` (:29), `Segment` (:69), `Arm` (:94), `Config` (:118)
- escribe en: `08_pockets`

### `mdcryptic/convergence.py`
Convergencia: convertir "no ha convergido" en numeros con umbral.
- clases: `ConvergenceResult` (:132), `Convergence` (:146)
- escribe en: `07_convergence`

### `mdcryptic/discard.py`
Decision sobre que ventana inicial descartar de cada brazo.
- clases: `DiscardProposal` (:39), `DiscardDecider` (:55)
- escribe en: `01_provenance`

### `mdcryptic/dynamics.py`
Dinamica global: PCA, matriz de correlacion cruzada (DCCM) y clustering.
- clases: `PCAResult` (:45), `GlobalDynamics` (:68), `Clustering` (:397)
- escribe en: `05_global_dynamics`, `06_clustering`

### `mdcryptic/figures.py`
Figuras.
- clases: `Figures` (:34)
- escribe en: `03_quality_control`, `10_figures`

### `mdcryptic/gamd.py`
Control de calidad del boost de GaMD y reponderacion.
- clases: `BoostStats` (:82), `GamdQC` (:115), `PMF1D` (:334), `PMF2D` (:359), `Reweighter` (:376)
- escribe en: `04_gamd_qc`

### `mdcryptic/graphify.py`
graphify: el grafo del PROYECTO, para humanos y para agentes de IA.
- escribe en: `10_figures`

### `mdcryptic/interactive.py`
Ventanas de decision en el terminal usando Rich.
- clases: `Interaction` (:21), `ProgressReporter` (:233)

### `mdcryptic/layout.py`
Layout del arbol de resultados: UNICA fuente de verdad de donde vive cada etapa.
- escribe en: `01_provenance`, `02_preprocessing`, `03_quality_control`, `04_gamd_qc`, `05_global_dynamics`, `06_clustering`, `07_convergence`, `08_pockets`, `09_pocket_dynamics`, `10_figures`, `11_reweighting`, `12_reports`, `13_tables`, `14_representatives`

### `mdcryptic/pdb_parser.py`

### `mdcryptic/pocket_dynamics.py`
Dinamica de los bolsillos DETECTADOS.
- clases: `OpeningCoord` (:57), `SiteGeometry` (:68), `PocketDynamics` (:87)
- escribe en: `09_pocket_dynamics`

### `mdcryptic/pockets/__init__.py`
Deteccion de bolsillos cripticos sin sesgo previo.

### `mdcryptic/pockets/anatomy.py`
Anotacion anatomica DIFUSA de los bolsillos detectados.
- clases: `RefPocket` (:89), `Annotation` (:122)

### `mdcryptic/pockets/base.py`
Estructuras y utilidades comunes a los cuatro detectores.
- clases: `Cavity` (:13), `DetectionResult` (:38), `FrameSampler` (:56)

### `mdcryptic/pockets/canonical.py`
Numeracion canonica de residuos por alineamiento de secuencia.
- clases: `CanonicalMap` (:135)

### `mdcryptic/pockets/consensus.py`
Consenso entre detectores.
- clases: `Site` (:137), `Consensus` (:216)
- escribe en: `08_pockets`

### `mdcryptic/pockets/crossarm.py`
Identidad de los sitios ENTRE BRAZOS.
- clases: `GlobalSite` (:57), `CrossArm` (:164)
- escribe en: `08_pockets`

### `mdcryptic/pockets/detect.py`
Orquestador de alto nivel: corre los metodos elegidos sobre todos los brazos.
- clases: `PocketDetection` (:16)
- escribe en: `08_pockets`

### `mdcryptic/pockets/export.py`
Datos CRUDOS de cada detector, uno por uno, sin pasar por el consenso.
- clases: `DetectorExport` (:155)
- escribe en: `08_pockets`

### `mdcryptic/pockets/grid.py`
Detector geometrico de cavidades por rejilla de sondas.

### `mdcryptic/pockets/runner.py`
Orquestador de los detectores: prepara las submuestras, lanza cada metodo y

### `mdcryptic/pockets/voronoi.py`
Detector de huecos por teselacion de Delaunay.

### `mdcryptic/preflight.py`
Preflight: verificar TODO antes de gastar tiempo de calculo.
- clases: `Check` (:44), `CostEstimate` (:61), `Preflight` (:70)

### `mdcryptic/preprocess.py`
Concatenacion y preparacion de las trayectorias.
- clases: `ArmData` (:40), `Preprocessor` (:71)
- escribe en: `02_preprocessing`

### `mdcryptic/provenance.py`
Reconstruccion de la procedencia de las trayectorias y deteccion de
- clases: `SegmentInfo` (:39), `ArmInfo` (:62), `Provenance` (:110)

### `mdcryptic/qc.py`
Controles de calidad.
- clases: `ThermoQC` (:123), `StructuralQC` (:289), `MetalSiteQC` (:565), `HydrationQC` (:744), `Representatives` (:915)
- escribe en: `03_quality_control`, `14_representatives`

### `mdcryptic/render.py`
Renderizado estructural con PyMOL.
- clases: `PyMolRenderer` (:62)
- escribe en: `10_figures`, `14_representatives`

### `mdcryptic/reports.py`
Generacion de los informes.
- clases: `Reports` (:110)
- escribe en: `12_reports`, `14_representatives`

### `mdcryptic/state.py`
- clases: `PipelineState` (:30), `StateTracker` (:37)

### `mdcryptic/style.py`
Estilo comun de todas las figuras.
- clases: `ArmStyle` (:114), `Timeline` (:125)

### `mdcryptic/telegram_bot.py`
- clases: `TelegramInteraction` (:35)

### `mdcryptic/traj.py`
Lectura de topologias prmtop y trayectorias NetCDF de Amber, sin dependencias
- clases: `Topology` (:32)

### `mdcryptic/util.py`
Utilidades transversales: logging, ejecucion de procesos, envoltorio de cpptraj
- clases: `Log` (:129), `Finding` (:182), `Findings` (:208), `ToolError` (:312), `Cpptraj` (:357), `Timer` (:523)

### `mdcryptic/visualization.py`
Generacion de scripts interactivos de visualizacion para PyMOL (.pml) y ChimeraX (.cxc).
- escribe en: `08_pockets`, `14_representatives`

### `driver.py`
MD_CRYPTIC_ANALYSIS — driver.
- escribe en: `01_provenance`, `08_pockets`, `10_figures`, `11_reweighting`, `12_reports`, `13_tables`, `14_representatives`

### `migrate_layout.py`
Migra resultados existentes al layout de dos cubos (RESULTADOS / CONTROL_CALIDAD).
- escribe en: `12_reports`

### `graphify.py`
graphify — mapa consultable del proyecto, para humanos y agentes de IA.

## Documentación

- `wiki/00_Index.md` — ---
- `wiki/01_QC_Estructural_y_Fisico/Coordinacion_Metalica.md` — ---
- `wiki/01_QC_Estructural_y_Fisico/Hidratacion_y_Solvatacion.md` — ---
- `wiki/01_QC_Estructural_y_Fisico/QC_Termodinamico.md` — ---
- `wiki/01_QC_Estructural_y_Fisico/RMSD_y_Deriva.md` — ---
- `wiki/01_QC_Estructural_y_Fisico/RMSF_y_Fluctuacion.md` — ---
- `wiki/01_QC_Estructural_y_Fisico/Radio_de_Giro.md` — ---
- `wiki/02_GaMD_y_Reweighting/Anarmonicidad_y_Reweighting.md` — ---
- `wiki/02_GaMD_y_Reweighting/GaMD_Fundamentos_y_Boost.md` — ---
- `wiki/03_Dinamica_Global_y_Convergencia/Clustering_Conformacional.md` — ---
- `wiki/03_Dinamica_Global_y_Convergencia/DCCM_Covarianza_Cruzada.md` — ---
- `wiki/03_Dinamica_Global_y_Convergencia/Metricas_de_Convergencia.md` — ---
- `wiki/03_Dinamica_Global_y_Convergencia/PCA_Espacio_Conformacional.md` — ---
- `wiki/04_Bolsillos_Cripticos/Consenso_y_Persistencia.md` — ---
- `wiki/04_Bolsillos_Cripticos/Dinamica_de_Bolsillos.md` — ---
- `wiki/04_Bolsillos_Cripticos/Indice_de_Cripticidad.md` — ---
- `wiki/04_Bolsillos_Cripticos/Metodos_de_Deteccion.md` — ---
- `wiki/05_Metodologia_y_Herramientas/Estructura_del_Pipeline.md` — ---
- `wiki/05_Metodologia_y_Herramientas/Glosario_y_Taxonomia.md` — ---
- `wiki/05_Metodologia_y_Herramientas/Operacion_del_Driver.md` — ---
- `TUTORIAL.md` — TUTORIAL — `MD_CRYPTIC_ANALYSIS`
- `README.md` — `MD_CRYPTIC_ANALYSIS`
- `CHECKPOINT.md` — CHECKPOINT — estado del trabajo al pausar
