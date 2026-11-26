---
titulo: "Consenso entre Métodos y Residuos de Revestimiento"
tags: [consenso, jaccard, core_lining, dbscan]
categoria: "Detección de Bolsillos Crípticos"
script_origen: "mdcryptic/pockets/consensus.py"
comando_fuente: "Clase Consensus"
relacionados: ["[[Indice_de_Cripticidad]]", "[[Metodos_de_Deteccion]]", "[[Dinamica_de_Bolsillos]]"]
---

# Consenso entre Métodos y Residuos de Revestimiento

Ningún detector individual es infalible: mdpocket tiende a fragmentar cavidades poco profundas, PocketMiner predice a nivel de residuo pero no calcula volúmenes métricos, y los métodos de rejilla pueden incluir hendiduras superficiales. 

El módulo **Consenso** fusiona las detecciones de los cuatro métodos en un conjunto robusto de **Sitios Consenso**:

```mermaid
graph TD
    M1["mdpocket"] --> DBSCAN["Agrupamiento Espacial DBSCAN (distancia < 5.0 Å)"]
    M2["PocketMiner"] --> DBSCAN
    M3["Grid"] --> DBSCAN
    M4["Voronoi"] --> DBSCAN
    DBSCAN --> Sitios["Sitios Consenso Agrupados"]
    Sitios --> FiltroJaccard["Filtro de Similitud Jaccard de Residuos (> 0.30)"]
    FiltroJaccard --> CoreLining["Extracción de Residuos Core Lining (frecuencia ≥ 50%)"]
```

---

## 1. Emparejamiento por Centro y Similitud de Jaccard

Dos cavidades detectadas por métodos diferentes se fusionan en el mismo sitio consenso si:
1. La distancia entre sus centros de masa es menor a $5.0\text{ \AA}$ (`max_center_dist_A`).
2. El índice de similitud de **Jaccard** de sus residuos de revestimiento (*lining residues*) es mayor al 30%:
   $$J(A, B) = \frac{|A \cap B|}{|A \cup B|} \ge 0.30$$

---

## 2. Residuos de Revestimiento Core (*Core Lining*)

Para cada sitio consenso, se calcula la frecuencia con que cada residuo es identificado como pared del bolsillo por los métodos que lo detectaron:

$$\text{Core Lining} = \{ r \in \text{Residuos} \mid f_{\text{detección}}(r) \ge 0.50 \}$$

Estos residuos constituyen la **firma molecular del bolsillo**, utilizable para farmacóforos, cribado virtual (*virtual screening*) y mutagénesis dirigida.
