---
titulo: "Métricas de Convergencia del Muestreo"
tags: [convergencia, contenido_cosenoidal, kl_divergence, muestreo]
categoria: "Validación Estadística"
script_origen: "mdcryptic/convergence.py"
comando_fuente: "Algoritmos: Hess Cosine Content, Kullback-Leibler"
relacionados: ["[[PCA_Espacio_Conformacional]]", "[[Clustering_Conformacional]]"]
---

# Métricas de Convergencia del Muestreo

> *La convergencia en dinámica molecular no se asume: se demuestra cuantitativamente.*

El pipeline evalúa la convergencia conformacional cruzando cuatro métodos independientes. Para dar por convergida una trayectoria, **al menos dos de las cuatro métricas deben ser aceptables**.

---

## 1. Contenido Cosenoidal de Hess ($c_k$)

Para los primeros autovectores del PCA, el coeficiente de contenido cosenoidal compara la proyección temporal de la componente principal con una función coseno pura de período $T$:

$$c_k = \frac{2}{T} \frac{\left[ \int_0^T x(t) \cos\left(\frac{k \pi t}{T}\right) dt \right]^2}{\int_0^T x(t)^2 dt}$$

* **$c_k \approx 1.0$ (Falla de Convergencia):** La trayectoria a lo largo de este modo es indistinguible de una **deriva difusiva aleatoria** (movimiento browniano sin explorar un pozo de equilibrio).
* **$c_k \approx 0.0$ (Muestreo Convergido):** El sistema ha oscilado y transitado repetidamente múltiples veces dentro del pozo de potencial, muestreando un equilibrio real.

```mermaid
graph TD
    PC1["Proyección PC1(t)"] --> Integral["Ajuste de Fourier Cosenoidal"]
    Integral --> C1{"¿c_1?"}
    C1 -->|c_1 > 0.7| NoConv["Deriva Difusiva: Simulación Insuficiente"]
    C1 -->|c_1 < 0.3| Conv["Equilibrio Muestreado Correctamente"]
```

---

## 2. Divergencia de Kullback-Leibler (KL) entre Bloques
Se divide la simulación en bloques temporales y se computa la superposición de las funciones de densidad de probabilidad proyectadas en el espacio PC1-PC2:
$$D_{\text{KL}}(P \parallel Q) = \sum P(x) \log \frac{P(x)}{Q(x)}$$
Una divergencia KL decreciente hacia cero confirma que la distribución de probabilidad converge.
