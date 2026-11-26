---
titulo: "Métodos de Detección Ciega de Cavidades"
tags: [fpocket, mdpocket, pocketminer, grid, voronoi, algoritmos]
categoria: "Detección de Bolsillos Crípticos"
script_origen: "mdcryptic/pockets/runner.py"
comando_fuente: "mdpocket, pocketminer, grid, voronoi"
relacionados: ["[[Indice_de_Cripticidad]]", "[[Consenso_y_Persistencia]]"]
---

# Métodos de Detección Ciega de Cavidades

Para evitar sesgos y falsos positivos, Cryptic no confía en un único algoritmo. Integra **cuatro detectores ortogonales** que operan sobre principios físicos y matemáticos completamente diferentes:

| Método | Principio Matemático / Físico | Fortaleza Principal | Costo Computacional |
|---|---|---|---|
| **mdpocket** (fpocket) | Voronoi Tessellation & Alpha-Spheres | El estándar de la literatura para ensambles de MD | Medio (~0.12 s/frame) |
| **PocketMiner** | Red Neuronal en Grafos (GNN en TensorFlow) | Predice probabilidad críptica por residuo antes de que abra | Alto (~0.60 s/frame, 1 hilo) |
| **grid** | Rejilla cúbica 3D con ray-casting de enterramiento | Determinista, sin supuestos geométricos de esferas | Medio-Alto (~2.0 s/frame paralelo) |
| **voronoi** | Teselación de Delaunay de espacios vacíos | Excelente para cavidades enterradas sin boca expuesta | Muy Rápido (~0.15 s/frame) |

---

## 1. mdpocket
Genera esferas alfa ($\alpha$-spheres) en contacto con 4 átomos de la proteína. Superpone las esferas de todos los frames muestreados en una rejilla de densidad volumétrica. Las regiones donde la densidad supera el `density_isovalue: 0.5` representan cavidades recurrentes en la dinámica.

## 2. PocketMiner (Muresan et al., Nat. Commun.)
Una red neuronal de convolución en grafos moleculares entrenada sobre miles de transiciones conformacionales. Para cada frame, evalúa la topología local de empaquetamiento y asigna a cada residuo una probabilidad de pertenecer a un bolsillo críptico inducible.

## 3. Grid Detector (Implementación Propia)
Coloca una rejilla regular (paso de $1.0\text{ \AA}$) alrededor de la proteína. Lanza rayos en 64 direcciones para evaluar el ángulo sólido de enterramiento y descarta puntos accesibles al solvente masivo.

## 4. Voronoi Detector (Implementación Propia)
Realiza una descomposición de Delaunay tridimensional sobre los centros atómicos. Los tetraedros vacíos cuyo radio circunscrito supera el radio de una sonda de agua ($1.4\text{ \AA}$) son agrupados en cavidades continuas.
