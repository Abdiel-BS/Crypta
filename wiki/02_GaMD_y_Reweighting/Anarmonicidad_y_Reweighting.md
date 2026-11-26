---
titulo: "Anarmonicidad y Reweighting por Cumulantes"
tags: [gamd, reweighting, pmf, energia_libre, cumulantes]
categoria: "Dinámica Molecular Acelerada"
script_origen: "mdcryptic/gamd.py"
comando_fuente: "Algoritmo: Cumulant Expansion (Miao et al.)"
relacionados: ["[[GaMD_Fundamentos_y_Boost]]", "[[PCA_Espacio_Conformacional]]"]
---

# Anarmonicidad y Reweighting por Cumulantes

Debido a que la simulación acelerada muestrea un ensamble modificado $V^* = V + \Delta V$, es indispensable recuperar el perfil de energía libre original (Potencial de Fuerza Media, **PMF**) mediante un proceso de **reponderación** (*reweighting*).

---

## 1. La Trampa del Reweighting Exponencial Clásico

El reponderado estándar de Boltzmann utiliza el peso exponencial:
$$w_i = e^{\beta \Delta V_i}$$
En sistemas biológicos grandes solvatados, las fluctuaciones de $\Delta V$ abarcan decenas de $\text{kcal/mol}$. La exponencial magnifica el ruido estadístico de los pocos frames con boost extremo, provocando un colapso en el número efectivo de muestras (*energetic noise degradation*).

---

## 2. Aproximación por Expansión de Cumulantes de 2º Orden

GaMD resuelve este problema diseñando $\Delta V$ para que siga una distribución aproximadamente gaussiana. El PMF se recupera expandiendo la función generadora de momentos en cumulantes:

$$F(A) = F^*(A) - \frac{1}{\beta} \sum_{k=1}^\infty \frac{\beta^k}{k!} C_k(A)$$

Aproximando hasta segundo orden ($k = 2$):

$$F(A) \approx F^*(A) - \langle \Delta V \rangle_A - \frac{\beta}{2} \sigma_{\Delta V, A}^2$$

Donde $C_1 = \langle \Delta V \rangle$ es la media local del boost en el bin $A$, y $C_2 = \sigma^2$ es la varianza local.

```mermaid
graph LR
    DistribucionBoost["Distribución de Boost Delta V"] --> TestGauss{"¿Es Gaussiana?"}
    TestGauss -->|Anarmonicidad gamma < 0.1| OK["Cumulante de 2º Orden Fiable"]
    TestGauss -->|gamma > 0.1| Warn["Alarma: Error Sistemático en PMF"]
```

---

## 3. El Índice de Anarmonicidad ($\gamma$)

El pipeline evalúa si la distribución de $\Delta V$ cumple la condición gaussiana calculando el coeficiente de anarmonicidad:
$$\gamma = \frac{1}{6} \left| \frac{\mu_3}{\sigma^3} \right|$$
* **$\gamma < 0.10$:** La distribución es gaussiana y el PMF reponderado es físicamente riguroso.
* **$\gamma > 0.10$:** El driver emite una advertencia metodológica: el boost introdujo una asimetría que distorsiona el paisaje de energía libre.
