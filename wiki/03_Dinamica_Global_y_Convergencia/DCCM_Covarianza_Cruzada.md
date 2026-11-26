---
titulo: "DCCM: Mapas de Covarianza Cruzada Dinámica"
tags: [dccm, correlacion, alosterismo, switches]
categoria: "Dinámica Global"
script_origen: "mdcryptic/dynamics.py"
comando_fuente: "cpptraj: matrix correl"
relacionados: ["[[PCA_Espacio_Conformacional]]", "[[RMSF_y_Fluctuacion]]"]
---

# DCCM: Mapas de Covarianza Cruzada Dinámica

El mapa **DCCM** (Dynamic Cross-Correlation Matrix) cuantifica el grado de correlación entre los desplazamientos atómicos de todos los pares de residuos $i$ y $j$:

$$C_{ij} = \frac{\langle \Delta \mathbf{r}_i \cdot \Delta \mathbf{r}_j \rangle}{\sqrt{\langle \|\Delta \mathbf{r}_i\|^2 \rangle \langle \|\Delta \mathbf{r}_j\|^2 \rangle}}$$

Donde $\Delta \mathbf{r}_i = \mathbf{r}_i(t) - \langle \mathbf{r}_i \rangle$. Los valores oscilan estrictamente entre $-1$ y $+1$:
* **$C_{ij} \approx +1$ (Correlación Positiva):** Los residuos se mueven en la misma dirección y fase en el espacio tridimensional (bloques rígidos o dominios acoplados).
* **$C_{ij} \approx 0$ (Movimiento Desacoplado):** Fluctuaciones independientes o no coordinadas.
* **$C_{ij} \approx -1$ (Anticorrelación):** Los residuos se mueven en direcciones opuestas (movimientos de pinza, apertura/cierre de hendiduras o comunicación alostérica).

---

## 1. Integración con Regiones Anatómicas (`masks.regions`)

El pipeline mapea automáticamente las regiones funcionales definidas en el YAML (ej. `Switch-I`, `Switch-II`, `P-loop` en KRAS) en los bordes de la matriz gráfica. Esto permite responder de inmediato preguntas mecanicistas:
> *"¿El movimiento que abre el bolsillo críptico está correlacionado positivamente con la fluctuación del Switch I?"*

```mermaid
graph LR
    Residuos["Desplazamientos Atómicos"] --> Matriz["Matriz Cij (-1 a +1)"]
    Matriz --> Anotacion["Bordes Coloreados: Dominios Anatómicos"]
    Anotacion --> Alosterismo["Detección Visual de Acoplamiento Alostérico"]
```
