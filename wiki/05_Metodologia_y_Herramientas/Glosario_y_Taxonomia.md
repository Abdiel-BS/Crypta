---
titulo: "Glosario de Términos y Taxonomía"
tags: [glosario, unidades, terminos, amber, cpptraj]
categoria: "Referencia y Metodología"
relacionados: ["[[00_Index]]", "[[Estructura_del_Pipeline]]"]
---

# Glosario de Términos y Taxonomía

| Término | Definición | Unidades / Rango | Contexto en Cryptic |
|---|---|---|---|
| **RMSD** | Desviación cuadrática media de posiciones atómicas | $\text{\AA}$ | [[RMSD_y_Deriva]] |
| **RMSF** | Fluctuación cuadrática media por átomo/residuo | $\text{\AA}$ | [[RMSF_y_Fluctuacion]] |
| **$R_g$** | Radio de giro (medida de empaquetamiento global) | $\text{\AA}$ | [[Radio_de_Giro]] |
| **Deriva (Drift)** | Diferencia de medias entre la 2da y 1ra mitad | $\text{\AA}$ | [[RMSD_y_Deriva]] |
| **Cripticidad** | Grado de apertura transitoria no constitutiva | $0.0 - 1.0$ | [[Indice_de_Cripticidad]] |
| **Persistencia ($p$)** | Fracción de frames en que un bolsillo existe | $0.0 - 1.0$ | [[Indice_de_Cripticidad]] |
| **Openness** | Parábola simétrica $4p(1-p)$, máxima en $0.5$ | $0.0 - 1.0$ | [[Indice_de_Cripticidad]] |
| **Core Lining** | Residuos detectados en $\ge 50\%$ de métodos | Lista de IDs | [[Consenso_y_Persistencia]] |
| **Boost ($\Delta V$)** | Potencial armónico añadido al Hamiltoniano | $\text{kcal/mol}$ | [[GaMD_Fundamentos_y_Boost]] |
| **Anarmonicidad ($\gamma$)** | Desviación de normalidad del boost | Adimensional ($\le 0.10$) | [[Anarmonicidad_y_Reweighting]] |
| **Contenido Cosenoidal ($c_k$)** | Coeficiente de similitud con difusión aleatoria | $0.0 - 1.0$ | [[Metricas_de_Convergencia]] |
| **DCCM** | Matriz de covarianza cruzada dinámica normalizada | $-1.0 \text{ a } +1.0$ | [[DCCM_Covarianza_Cruzada]] |
| **Stride** | Paso de muestreo de frames (1 = todos los frames) | Entero positivo | Preprocesado y QC |
| **Sieve** | Submuestreo estratificado para clustering | Entero positivo | [[Clustering_Conformacional]] |
| **pmemd** | Motor de dinámica molecular masivamente paralelo de Amber | Software | Ejecución de simulación |
| **cpptraj** | Herramienta de post-procesamiento de trayectorias | Software | Análisis numérico de coordenadas |
