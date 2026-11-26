---
titulo: "GaMD: Fundamentos y Potencial de Boost"
tags: [gamd, boost, aceleracion, pmemd, amber]
categoria: "Dinámica Molecular Acelerada"
script_origen: "mdcryptic/gamd.py"
comando_fuente: "Amber: igamd=3"
relacionados: ["[[Anarmonicidad_y_Reweighting]]", "[[Indice_de_Cripticidad]]"]
---

# GaMD: Fundamentos y Potencial de Boost

La **Dinámica Molecular Acelerada Gaussiana** (GaMD, Miao et al.) es una técnica de muestreo mejorado no sesgada que añade un potencial de boost armónico $\Delta V(\mathbf{r})$ al potencial original del sistema $V(\mathbf{r})$ cuando este cae por debajo de un umbral de energía $E$:

$$V^*(\mathbf{r}) = V(\mathbf{r}) + \Delta V(\mathbf{r})$$

$$\Delta V(\mathbf{r}) = \begin{cases} 
\frac{1}{2} k (E - V(\mathbf{r}))^2, & V(\mathbf{r}) < E \\
0, & V(\mathbf{r}) \ge E 
\end{cases}$$

Donde $k$ es la constante de fuerza armónica y $E$ es el umbral de energía de corte.

---

## 1. Dual Boost (`igamd = 3`)

En sistemas de simulación de proteínas globulares como KRAS, se emplea habitualmente el modo **Dual Boost**:
1. Un boost aplicado al potencial de **diedros** ($V_D$).
2. Un boost aplicado al **potencial total** del sistema ($V_P$).

Esto permite que las barreras energéticas torsionales se reduzcan drásticamente, acelerando las transiciones conformacionales entre estados abiertos y cerrados de cavidades crípticas en órdenes de magnitud (microsegundos efectivos a partir de cientos de nanosegundos reales).

```mermaid
graph TD
    V0["Potencial Real V(r)"] --> Barrera["Barreras Altas: Muestreo Lento (cMD)"]
    V0 --> Boost["+ Delta V (GaMD): Aplana los Mínimos"]
    Boost --> Muestreo["Muestreo Rápido de Estados Crípticos Raros"]
    Muestreo --> Reweight["Reweighting por Cumulantes: Recuperación del PMF Original"]
```

---

## 2. Controles de Calidad de GaMD en el Pipeline

1. **Alineamiento 1:1 (`ALN-02`):** Cada frame en el archivo `.nc` debe tener exactamente una fila correspondiente en el archivo `gamd.log`.
2. **Estacionariedad de $\Delta V$:** El promedio $\langle \Delta V \rangle$ no debe mostrar deriva temporal en la fase de producción (`GMD-07`).
