---
titulo: "Radio de Giro y Compactación"
tags: [qc, rgyr, compactacion, cpptraj]
categoria: "Control de Calidad Estructural"
script_origen: "mdcryptic/qc.py"
comando_fuente: "cpptraj: radgyr"
relacionados: ["[[RMSD_y_Deriva]]", "[[QC_Termodinamico]]"]
---

# Radio de Giro y Compactación

El **Radio de Giro** ($R_g$) cuantifica la distribución espacial de la masa de la proteína con respecto a su centro de masas:

$$R_g = \sqrt{\frac{1}{M}\sum_{i=1}^N m_i \|\mathbf{r}_i - \mathbf{r}_{\text{CM}}\|^2}$$

Donde $M = \sum m_i$ es la masa total y $\mathbf{r}_{\text{CM}}$ es el centro de masa.

---

## 1. Interpretación Física y Deriva

El radio de giro es el sensor más sensible de **desplegamiento parcial** o **colapso no fisiológico**:

* **$R_g$ Estable ($\text{QCS-05}$):** Fluctuación gaussiana alrededor de la media ($|\text{Deriva}| \le 0.5\text{ \AA}$). La proteína conserva su empaquetamiento globular.
* **Deriva Positiva de $R_g$ ($\text{QCS-04}$):** La proteína se está hinchando o desplegando parcialmente ($\Delta R_g > +0.5\text{ \AA}$).
* **Deriva Negativa de $R_g$:** El sistema sufre una sobrecompactación artificial (frecuente cuando se usan campos de fuerza antiguos o concentraciones salinas incorrectas).

```mermaid
graph LR
    Trayectoria["Trayectoria"] --> CalcCort["radgyr :1-169"]
    CalcCort --> AnalisisDrift["Deriva 2da Mitad - 1ra Mitad"]
    AnalisisDrift -->|Deriva > 0.5 Å| Exp["QCS-04: Expansión / Desplegamiento"]
    AnalisisDrift -->|Deriva < -0.5 Å| Comp["QCS-04: Sobre-compactación"]
    AnalisisDrift -->|Estable| Ok["QCS-05: Empaquetamiento Conservado"]
```

---

## 2. Implementación en cpptraj
```text
radgyr out rgyr_run.dat :1-169
```
