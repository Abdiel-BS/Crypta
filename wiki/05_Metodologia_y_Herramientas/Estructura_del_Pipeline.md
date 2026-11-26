---
titulo: "Estructura del Pipeline y Fases de Ejecución"
tags: [pipeline, arquitectura, flujo, etapas]
categoria: "Referencia y Metodología"
relacionados: ["[[00_Index]]", "[[Glosario_y_Taxonomia]]"]
---

# Estructura del Pipeline y Fases de Ejecución

El pipeline `MD_CRYPTIC_ANALYSIS` se organiza en una arquitectura modular de 18 etapas encadenadas de forma secuencial y auditable:

```mermaid
graph TD
    subgraph Fase0 [0. Inicialización]
        P0[01_provenance: Validación de Topología y Trayectorias]
        P1[02_preflight: Estimación de Recursos y Costos]
    end

    subgraph Fase1 [1. Controles de Calidad Físicos]
        QC1[03_thermodynamic_qc: T, P, V, Densidad desde md.out]
        QC2[04_structural_qc: RMSD, RMSF, Rg, Puentes H]
        QC3[05_metal_site: Estabilidad de Cationes Mg/Zn/Ca]
        QC4[06_hydration: Residencia de Aguas en Cavidades]
    end

    subgraph Fase2 [2. Aceleración y Dinámica Global]
        G1[07_gamd_qc: Estacionariedad y Anarmonicidad]
        G2[08_gamd_reweight: PMF por Cumulantes de 2º Orden]
        D1[09_global_dynamics: PCA en Base Común y DCCM]
        D2[10_clustering: Agrupamiento Jerárquico Aglomerativo]
        D3[11_convergence: Hess Cosenoidal, KL y Cobertura]
    end

    subgraph Fase3 [3. Detección y Caracterización de Bolsillos]
        B1[12_pocket_detection: mdpocket, PocketMiner, Grid, Voronoi]
        B2[13_pocket_consensus: DBSCAN y Similitud Jaccard]
        B3[14_pocket_dynamics: Coordenadas de Apertura y SASA Focal]
        B4[15_representatives: Extracción de PDBs Representativos]
    end

    subgraph Fase4 [4. Síntesis y Entregables]
        R1[16_figures: Gráficos de Publicación a 300 DPI]
        R2[17_tables: Tablas CSV y Markdown]
        R3[18_reports: Informes Metodológicos MD, DOCX, PDF]
    end

    P0 --> P1 --> QC1 --> QC2 --> QC3 --> QC4 --> G1 --> G2 --> D1 --> D2 --> D3 --> B1 --> B2 --> B3 --> B4 --> R1 --> R2 --> R3
```
