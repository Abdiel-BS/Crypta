---
titulo: "Clustering Conformacional y Reparto Temporal"
tags: [clustering, conformaciones, representantes, pdb, cpptraj]
categoria: "Análisis de Poblaciones"
script_origen: "mdcryptic/clustering.py"
comando_fuente: "cpptraj: cluster hieragglo"
relacionados: ["[[PCA_Espacio_Conformacional]]", "[[Metricas_de_Convergencia]]"]
---

# Clustering Conformacional y Reparto Temporal

El agrupamiento conformacional organiza decenas de miles de instantáneas de la trayectoria en un conjunto reducido de familias estructurales discretas (*clusters*) basándose en la distancia métrica de RMSD entre frames:

1. **Algoritmo Jerárquico Aglomerativo (`hieragglo`):** Agrupa frames de abajo hacia arriba minimizando la varianza de RMSD intra-cluster hasta alcanzar una distancia de corte $\epsilon$ (típicamente $2.0\text{ \AA}$).
2. **Submuestreo Estratificado (`sieve`):** Para trayectorias de más de 50 000 frames, construir la matriz completa de distancias $N \times N$ exigiría decenas de gigabytes de memoria RAM ($O(N^2)$). El parámetro `sieve: 10` utiliza 1 de cada 10 frames para definir los centroides y luego asigna los frames restantes.

---

## 1. Reparto Temporal: Equilibrio vs Deriva

El gráfico de asignación de cluster a lo largo del tiempo es una de las pruebas visuales más potentes en dinámica molecular:

* **Ensamble en Equilibrio:** Los clusters aparecen como **franjas horizontales recurrentes y alternadas**. La proteína visita un estado conformacional, transiciona a otro, y **vuelve a visitar el primero** repetidas veces.
* **Deriva Irreversible:** Cada cluster ocupa un bloque temporal contiguo exclusivo (ej. Cluster 1 solo de 0 a 100 ns, Cluster 2 solo de 100 a 200 ns). La simulación no está en equilibrio; sus "poblaciones" no representan energías libres.

```mermaid
graph TD
    Frames["Matriz de RMSD entre Frames"] --> HierAgglo["Clustering Hieragglo (epsilon = 2.0 Å)"]
    HierAgglo --> Centroide["Extracción de Estructura Representativa (.pdb)"]
    HierAgglo --> Distribucion["Evaluación de Poblaciones y Reparto Temporal"]
```
