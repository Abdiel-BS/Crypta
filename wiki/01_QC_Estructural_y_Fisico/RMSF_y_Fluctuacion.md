---
titulo: "RMSF y Flexibilidad Residuo a Residuo"
tags: [qc, flexibilidad, rmsf, cpptraj]
categoria: "Control de Calidad Estructural"
script_origen: "mdcryptic/qc.py"
comando_fuente: "cpptraj: atomicfluct"
relacionados: ["[[RMSD_y_Deriva]]", "[[DCCM_Covarianza_Cruzada]]", "[[Indice_de_Cripticidad]]"]
---

# RMSF y Flexibilidad Residuo a Residuo

El **RMSF** (Root Mean Square Fluctuation) mide la movilidad de cada átomo o residuo alrededor de su posición media a lo largo de la trayectoria:

$$\text{RMSF}_i = \sqrt{\frac{1}{T}\sum_{t=1}^T \|\mathbf{r}_i(t) - \bar{\mathbf{r}}_i\|^2}$$

Donde $\bar{\mathbf{r}}_i$ es la posición promediada en el tiempo del átomo $i$, habiendo eliminado previamente las traslaciones y rotaciones globales del cuerpo rígido.

---

## 1. Utilidad en la Detección de Bolsillos Crípticos

* **Sitios Rígidos ($\text{RMSF} < 0.8\text{ \AA}$):** Núcleos hidrofóbicos y elementos de estructura secundaria fija ($\alpha$-hélices y hojas $\beta$).
* **Sitios Flexibles y Bucles ($\text{RMSF} > 1.5\text{ \AA}$):** Switches conformacionales (ej. Switch I y Switch II en KRAS), bucles de reconocimiento y compuertas (*gates*) que controlan el acceso a cavidades crípticas.

```mermaid
graph TD
    RMSF["Perfil de RMSF por Residuo"] --> Rigido["RMSF Bajo (< 0.8 Å): Estabilidad Estructural"]
    RMSF --> Flexible["RMSF Alto (> 1.5 Å): Regiones Plásticas / Switches"]
    Flexible --> Candidatos["Intersección con Detección de Cavidades: Potenciales Bolsillos Crípticos"]
```

---

## 2. Implementación Técnica

### Comando en cpptraj
```text
atomicfluct out rmsf_run.dat :1-169@CA byres
```
El modificador `byres` colapsa las fluctuaciones al carbono alfa representativo de cada aminoácido.

### Detección en Python (`mdcryptic/qc.py`)
El módulo extrae el residuo con máxima movilidad y calcula el RMSF promedio:
```python
rf = dat.get("rmsf")
max_idx = np.nanargmax(rf[:, 1])
findings.info("QCS-03", "RMSF por residuo calculado", evidence={
    "RMSF medio [A]": float(np.nanmean(rf[:, 1])),
    "RMSF maximo [A]": float(np.nanmax(rf[:, 1])),
    "residuo mas movil": int(rf[max_idx, 0])
})
```
