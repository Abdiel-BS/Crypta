---
titulo: "PCA y Dinámica Esencial"
tags: [pca, modos_colectivos, covarianza, dinamica_esencial]
categoria: "Dinámica Global"
script_origen: "mdcryptic/dynamics.py"
comando_fuente: "cpptraj: matrix covar / diagmatrix"
relacionados: ["[[DCCM_Covarianza_Cruzada]]", "[[Metricas_de_Convergencia]]", "[[Clustering_Conformacional]]"]
---

# PCA y Dinámica Esencial

El **Análisis de Componentes Principales** (PCA) reduce la dimensionalidad del espacio conformacional $3N$-dimensional a los pocos modos colectivos de baja frecuencia que dominan los movimientos biológicamente relevantes de la proteína:

1. Se construye la matriz de covarianza de las coordenadas cartesianas de los átomos seleccionados (típicamente $C_\alpha$):
   $$C_{ij} = \langle (x_i - \langle x_i \rangle)(x_j - \langle x_j \rangle) \rangle$$
2. Se diagonaliza la matriz $C = V \Lambda V^T$ para obtener los **autovectores** (modos de vibración colectiva) y los **autovalores** $\lambda_k$ (la varianza explicada por cada modo).

---

## 1. Espacio Esencial Conjunto (`joint_pca`)

Un error metodológico frecuente en el análisis comparativo es calcular PCA de forma separada para cada brazo de simulación (ej. cMD vs GaMD, o WT vs Mutante) y proyectar los datos sobre ejes distintos. 
Para resolver esto, Cryptic computa un **PCA en base común**:
* Se combinan las trayectorias de todos los brazos en una única matriz de covarianza de referencia.
* Se derivan los modos colectivos universales.
* Se proyecta cada brazo individual sobre este mismo espacio ortogonal, permitiendo una comparación directa de las cuencas conformacionales exploradas.

```mermaid
graph TD
    cMD["Trayectoria cMD"] --> Merge["Espacio Común Concatenado"]
    GaMD["Trayectoria GaMD"] --> Merge
    Merge --> Covar["Matriz de Covarianza 3N x 3N"]
    Covar --> Diag["Diagonalización: Ejes PC1 y PC2"]
    Diag --> ProyCMD["Proyección cMD (Cuenca A)"]
    Diag --> ProyGAMD["Proyección GaMD (Exploración Críptica)"]
```
