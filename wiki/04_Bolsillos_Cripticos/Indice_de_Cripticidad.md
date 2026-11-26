---
titulo: "Índice de Cripticidad: Definición y Fórmula"
tags: [bolsillos, cripticidad, persistencia, formula]
categoria: "Detección de Bolsillos Crípticos"
script_origen: "mdcryptic/pockets/consensus.py"
comando_fuente: "Propiedad Site.crypticity"
relacionados: ["[[Metodos_de_Deteccion]]", "[[Consenso_y_Persistencia]]", "[[Dinamica_de_Bolsillos]]"]
---

# Índice de Cripticidad: Definición y Fórmula

En el diseño de fármacos y la biofísica computacional, un **bolsillo críptico** es una cavidad que **no es visible en la estructura cristalográfica o apo de reposo**, sino que se forma y abre transitoriamente debido a fluctuaciones conformacionales de la proteína en solución.

---

## 1. La Definición Operativa

El driver `MD_CRYPTIC_ANALYSIS` traduce este concepto a una magnitud matemática rigurosa acotada estrictamente entre **0.0 y 1.0**:

* Si un bolsillo tiene persistencia $p = 1.0$ (está abierto el 100% del tiempo), **no es críptico**: es un bolsillo constitutivo ordinario.
* Si un bolsillo tiene persistencia $p = 0.0$ (nunca aparece en la trayectoria), **no es un sitio**.
* El máximo de comportamiento críptico ocurre cuando el bolsillo transiciona entre estar abierto y cerrado (persistencia intermedia).

```mermaid
graph TD
    p["Persistencia p (Fracción de Frames con Cavidad)"] --> Openness["Openness = 4 * p * (1 - p)"]
    V["Distribución de Volumen"] --> CV["Variabilidad Relativa: CV = sigma_V / mu_V"]
    Openness --> Indice["Cripticidad = 0.6 * Openness + 0.4 * min(CV, 1.0)"]
    CV --> Indice
    Indice --> Interpretacion{"Índice Final"}
    Interpretacion -->|> 0.6| Criptico["Bolsillo Altamente Críptico (Apertura Transitoria)"]
    Interpretacion -->|< 0.3| Constitutivo["Bolsillo Constitutivo o Artefacto de Ruido"]
```

---

## 2. La Fórmula Matemática Completa

Implementada en [`mdcryptic/pockets/consensus.py`](file:///home/abdiel/Escritorio/PAN_KRAS/AMBER/Sistemas_Tarro/MD_CRYPTIC_ANALYSIS/mdcryptic/pockets/consensus.py#L130-L144):

### Componente 1: Término de Apertura Transitoria (*Openness*)
$$\text{Openness} = 4 \cdot p \cdot (1 - p)$$
Esta función parabólica normalizada alcanza su máximo exacto en $p = 0.5$:
* Para $p = 0.5 \implies \text{Openness} = 4(0.5)(0.5) = 1.0$.
* Para $p = 1.0 \implies \text{Openness} = 4(1)(0) = 0.0$.
* Para $p = 0.0 \implies \text{Openness} = 4(0)(1) = 0.0$.

### Componente 2: Coeficiente de Variación de Volumen
Capta cavidades que pueden estar presentes frecuentemente pero sufren expansiones volumétricas drásticas:
$$\text{CV}_V = \frac{\sigma_V}{\mu_V}$$
Donde $\sigma_V$ es la desviación estándar del volumen y $\mu_V$ es el volumen medio en $\text{\AA}^3$.

### Índice Combinado Ponderado
$$\text{Cripticidad} = \text{clip}\left( 0.6 \cdot \text{Openness} + 0.4 \cdot \min(\text{CV}_V, 1.0), \; 0.0, \; 1.0 \right)$$

---

## 3. Código Fuente en Python
```python
@property
def crypticity(self) -> float:
    p = self.persistence
    openness = 4.0 * p * (1.0 - p)                 # máximo en p = 0.5
    var = (self.volume_sd / self.volume_mean) if self.volume_mean > 0 else 0.0
    return float(np.clip(0.6 * openness + 0.4 * min(var, 1.0), 0.0, 1.0))
```
