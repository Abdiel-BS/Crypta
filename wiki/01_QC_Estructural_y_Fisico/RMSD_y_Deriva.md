---
titulo: "RMSD y Deriva Conformacional"
tags: [qc, estructura, equilibrio, cpptraj]
categoria: "Control de Calidad Estructural"
script_origen: "mdcryptic/qc.py"
comando_fuente: "cpptraj: rms"
relacionados: ["[[RMSF_y_Fluctuacion]]", "[[Radio_de_Giro]]", "[[QC_Termodinamico]]"]
---

# RMSD y Deriva Conformacional

El **RMSD** (Root Mean Square Deviation) evalúa la distancia cuadrática media de los átomos de la proteína frente a una estructura de referencia (usualmente el primer frame o una estructura cristalográfica de partida):

$$\text{RMSD}(t) = \sqrt{\frac{1}{N}\sum_{i=1}^N \|\mathbf{r}_i(t) - \mathbf{r}_i^{\text{ref}}\|^2}$$

Donde $N$ es el número de átomos en la máscara analizada (típicamente $C_\alpha$ o *backbone*).

---

## 1. El Concepto Crítico: Deriva (Drift)

En dinámica molecular, un error común es reportar únicamente el $\text{RMSD}$ promedio ($\mu \pm \sigma$). Sin embargo, promediar sobre una trayectoria que aún no ha alcanzado el equilibrio genera números ficticios que mezclan dos estados conformacionales distintos.

### Fórmula de Deriva
El driver divide la ventana temporal válida de análisis en dos mitades temporales iguales ($h = N_{\text{frames}} / 2$) y calcula la diferencia de sus medias:

$$\text{Deriva} = \langle \text{RMSD} \rangle_{\text{2da mitad}} - \langle \text{RMSD} \rangle_{\text{1ra mitad}}$$

```mermaid
graph LR
    Inicio["Frame 0"] --> Mitad1["1ra Mitad: Promedio A"]
    Mitad1 --> Mitad2["2da Mitad: Promedio B"]
    Mitad2 --> Drift["Deriva = Promedio B - Promedio A"]
    Drift --> Decision{¿|Deriva| > 0.5 Å?}
    Decision -- Sí --> Alarma["Alarma QCS-01: Simulación no equilibrada"]
    Decision -- No --> Estable["QCS-02: Plateau alcanzado"]
```

### Interpretación Física
* **$\text{Deriva} \approx 0\text{ \AA}$ ($\text{QCS-02}$):** La trayectoria fluctúa alrededor de un pozo de potencial estable (*plateau* o meseta de equilibrio). Los promedios estadísticos son representativos.
* **$\text{Deriva} > +0.5\text{ \AA}$ ($\text{QCS-01}$):** La proteína continúa alejándose sistemáticamente de la estructura de partida. El sistema no ha equilibrado o está sufriendo una transición conformacional lenta.
* **$\text{Deriva} < -0.5\text{ \AA}$:** La proteína está relajándose hacia una conformación más cercana a la referencia que en su fase inicial.

---

## 2. Implementación en el Pipeline

### Comando cpptraj
Generado automáticamente en `StructuralQC._script()`:
```text
parm system_solute.prmtop [top]
trajin trajectory_solute.nc
reference reference.pdb [ref]
rms ToRef :1-169@CA ref [ref] out rmsd_run.dat
run
```

### Detección en Python (`mdcryptic/qc.py`)
```python
r = dat.get("rmsd")
ca = r[:, 2] # Columna de RMSD de carbonos alfa
h = ca.size // 2
drift = float(ca[h:].mean() - ca[:h].mean())

if abs(drift) > float(cfg["discard"]["thresholds"]["rmsd_drift_A"]):
    findings.warn("QCS-01", f"el RMSD sigue derivando ({drift:+.2f} A)")
else:
    findings.info("QCS-02", f"RMSD en plateau ({ca.mean():.2f} ± {ca.std():.2f} A)")
```

> [!WARNING]
> Si el preflight o el informe marca `QCS-01`, considera aplicar una ventana de descarte inicial (`discard`) en tu configuración para omitir el transitorio antes de calcular observables de ensamble.
