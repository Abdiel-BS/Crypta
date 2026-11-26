---
titulo: "MD_CRYPTIC_ANALYSIS · Wiki del Conocimiento"
tags: [home, index, moc, cryptic]
categoria: "Índice General"
---

# MD_CRYPTIC_ANALYSIS · Base de Conocimiento y Referencia Teórica

Bienvenido a la Wiki interactiva de **MD_CRYPTIC_ANALYSIS**. Esta base de conocimiento documenta los fundamentos físicos, algoritmos computacionales, fórmulas matemáticas y comandos que sustentan el pipeline.

> [!TIP]
> Si abres esta carpeta (`wiki/`) como un **Vault en Obsidian**, puedes presionar `Ctrl + G` (o `Cmd + G` en macOS) para visualizar el **Graph View interactivo** con todas las interconexiones entre métricas, algoritmos y controles de calidad.

```mermaid
graph LR
    QC["[[01_QC_Estructural_y_Fisico/RMSD_y_Deriva|Controles de Calidad]]"] --- Core["MD_CRYPTIC"]
    GaMD["[[02_GaMD_y_Reweighting/GaMD_Fundamentos_y_Boost|Dinámica GaMD]]"] --- Core
    Dyn["[[03_Dinamica_Global_y_Convergencia/PCA_Espacio_Conformacional|Dinámica Global]]"] --- Core
    Pockets["[[04_Bolsillos_Cripticos/Indice_de_Cripticidad|Bolsillos Crípticos]]"] --- Core
    Meta["[[05_Metodologia_y_Herramientas/Glosario_y_Taxonomia|Metodología]]"] --- Core
```

---

## 🗺️ Mapa de Contenidos (MOC)

### 1. [[01_QC_Estructural_y_Fisico/RMSD_y_Deriva|Controles de Calidad Físicos y Estructurales]]
* [[01_QC_Estructural_y_Fisico/RMSD_y_Deriva|RMSD y Deriva Conformacional]]: Definición, fórmula de drift $\langle \text{RMSD} \rangle_{2} - \langle \text{RMSD} \rangle_{1}$ y detección de plateau (`QCS-01`/`QCS-02`).
* [[01_QC_Estructural_y_Fisico/RMSF_y_Fluctuacion|RMSF y Flexibilidad Local]]: Identificación de regiones plásticas, bucles y compuertas.
* [[01_QC_Estructural_y_Fisico/Radio_de_Giro|Radio de Giro y Compactación]]: Detección de desplegamiento parcial o sobre-compactación (`QCS-04`).
* [[01_QC_Estructural_y_Fisico/QC_Termodinamico|QC Termodinámico]]: Estabilidad de $T$, $P$, volumen y densidad en NPT vs NVT (`ENS-01`).
* [[01_QC_Estructural_y_Fisico/Coordinacion_Metalica|Coordinación de Cationes]]: Detección agnóstica de primera esfera de $\text{Mg}^{2+}$, $\text{Zn}^{2+}$, $\text{Ca}^{2+}$ (`QCM-01`).
* [[01_QC_Estructural_y_Fisico/Hidratacion_y_Solvatacion|Hidratación de Cavidades]]: Evaluación de aguas residentes: por qué un hueco seco no es un bolsillo farmacable.

### 2. [[02_GaMD_y_Reweighting/GaMD_Fundamentos_y_Boost|Dinámica Molecular Acelerada (GaMD)]]
* [[02_GaMD_y_Reweighting/GaMD_Fundamentos_y_Boost|Fundamentos y Dual Boost]]: Reducción de barreras torsionales armónicas para muestreo acelerado.
* [[02_GaMD_y_Reweighting/Anarmonicidad_y_Reweighting|Anarmonicidad y Reweighting por Cumulantes]]: Recuperación rigurosa del PMF mediante expansión de segundo orden ($\gamma \le 0.10$).

### 3. [[03_Dinamica_Global_y_Convergencia/PCA_Espacio_Conformacional|Dinámica Global y Convergencia]]
* [[03_Dinamica_Global_y_Convergencia/PCA_Espacio_Conformacional|PCA y Dinámica Esencial]]: Matriz de covarianza $3N \times 3N$ y espacio esencial conjunto (`joint_pca`).
* [[03_Dinamica_Global_y_Convergencia/DCCM_Covarianza_Cruzada|DCCM y Covarianza Cruzada]]: Correlación dinámica entre residuos y anotación de regiones anatómicas (`Switch-I`, `Switch-II`).
* [[03_Dinamica_Global_y_Convergencia/Metricas_de_Convergencia|Métricas de Convergencia]]: Contenido cosenoidal de Hess ($c_k$), divergencia KL y cobertura de espacio.
* [[03_Dinamica_Global_y_Convergencia/Clustering_Conformacional|Clustering y Reparto Temporal]]: Agrupamiento jerárquico aglomerativo, muestreo `sieve` y equilibrio vs deriva conformacional.

### 4. [[04_Bolsillos_Cripticos/Indice_de_Cripticidad|Detección de Bolsillos Crípticos]]
* [[04_Bolsillos_Cripticos/Indice_de_Cripticidad|Índice de Cripticidad]]: Fórmula operativa: $0.6 \cdot \text{Openness} + 0.4 \cdot \min(\text{CV}_V, 1.0)$.
* [[04_Bolsillos_Cripticos/Metodos_de_Deteccion|Métodos de Detección Ciega]]: mdpocket, PocketMiner (GNN), Grid y Voronoi.
* [[04_Bolsillos_Cripticos/Consenso_y_Persistencia|Consenso y Residuos Core Lining]]: Fusión DBSCAN, filtro de similitud Jaccard y firma molecular del bolsillo.
* [[04_Bolsillos_Cripticos/Dinamica_de_Bolsillos|Dinámica de Apertura]]: Grados de libertad compuerta (*gatekeepers*), volumen instantáneo y SASA focal.

### 5. [[05_Metodologia_y_Herramientas/Glosario_y_Taxonomia|Referencia y Metodología]]
* [[05_Metodologia_y_Herramientas/Glosario_y_Taxonomia|Glosario y Taxonomía]]: Tabla maestra de términos, fórmulas, variables de Amber y unidades.
* [[05_Metodologia_y_Herramientas/Estructura_del_Pipeline|Estructura del Pipeline]]: Diagrama de flujo completo de las 18 etapas del cálculo.
* [[05_Metodologia_y_Herramientas/Operacion_del_Driver|Operación del Driver]]: CLI (`--wizard`, `--import-amby`, `--only`, `--telegram`), layout de dos cubos, `graphify` y dependencias.

---

> [!NOTE]
> La operativa del proyecto (puesta en marcha, retomar el trabajo) vive en la raíz:
> `README.md`, `CHECKPOINT.md` y `TUTORIAL.md`. La campaña del tutorial `kras_g12v`
> quedó archivada en `docs/archivo/`.
