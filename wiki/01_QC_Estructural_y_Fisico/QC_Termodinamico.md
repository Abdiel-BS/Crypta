---
titulo: "Control de Calidad Termodinámico"
tags: [qc, termodinamica, temperatura, densidad, pmemd]
categoria: "Control de Calidad Físico-Químico"
script_origen: "mdcryptic/qc.py"
comando_fuente: "Lectura directa de md.out / pmemd"
relacionados: ["[[RMSD_y_Deriva]]", "[[Radio_de_Giro]]"]
---

# Control de Calidad Termodinámico

Antes de analizar la estructura tridimensional, es mandatorio verificar que las leyes físicas y las condiciones del ensamble estadístico se cumplieron durante la integración numérica de `pmemd` en Amber.

---

## 1. Variables Críticas Monitoreadas

### Temperatura ($T$)
El termostato (Langevin o Berendsen) debe mantener la temperatura promedio a menos de $1\text{ K}$ de `temp0`:
$$\sigma_T \approx T \sqrt{\frac{2}{3N}}$$
Para un sistema solvatado típico de 30 000 átomos, fluctuaciones de $\sigma_T \approx 1.5 - 2.5\text{ K}$ son completamente normales y esperadas físicamente.

### Volumen y Densidad (Ensamble NPT)
En equilibrio, la densidad del agua pura a $300\text{ K}$ debe estabilizarse cerca de $\approx 1.00\text{ g/cm}^3$ (o la densidad propia del campo de fuerza como TIP3P / OPC).
* **Alarma Crítica:** Si el volumen muestra una deriva sostenida (la caja sigue encogiéndose tras cientos de nanosegundos), el barostato es inestable o la solvatación fue deficiente.

```mermaid
graph TD
    MdOut["Archivos md.out"] --> Parser["amberout.py"]
    Parser --> T["Temperatura: |T - temp0| < 1 K"]
    Parser --> P["Presión: Ruido grande normal, media ~ 1 bar"]
    Parser --> V["Densidad: Sin deriva en NPT"]
    Parser --> NaN["Detección de NaN (QCT-01)"]
```

---

## 2. Incoherencia de Ensamble (`ENS-01`)

Si un brazo de simulación (ej. cMD) se corrió en **NPT** y otro brazo (ej. GaMD) se corrió en **NVT**:
El driver emite la alerta `ENS-01`. Un sistema en NPT fluctúa su volumen; un sistema en NVT tiene volumen congelado. Si la caja en NVT se fijó antes de que la densidad alcanzara el equilibrio, ambos brazos no muestrean la misma distribución termodinámica.
