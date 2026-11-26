---
titulo: "Dinámica de Bolsillos: Apertura, Volumen y SASA"
tags: [volumen, dinamica_bolsillos, coordenadas_apertura, sasa_focal]
categoria: "Detección de Bolsillos Crípticos"
script_origen: "mdcryptic/pocket_dynamics.py"
comando_fuente: "Clase PocketDynamics"
relacionados: ["[[Indice_de_Cripticidad]]", "[[Consenso_y_Persistencia]]"]
---

# Dinámica de Bolsillos: Apertura, Volumen y SASA

Una vez identificados los sitios consenso, el módulo `PocketDynamics` rastrea la serie temporal continua de cada bolsillo a lo largo de todos los nanosegundos de simulación:

1. **Coordenada de Apertura Geométrica:** Se identifica automáticamente el par de residuos del *core lining* cuya distancia intramolecular experimenta la máxima correlación con el volumen de la cavidad. Esta distancia se sigue como el grado de libertad que actúa como **compuerta** (*gatekeeper distance*).
2. **Volumen Focal Instantáneo:** Evolución del volumen en $\text{\AA}^3$ a lo largo del tiempo.
3. **SASA Local de la Cavidad:** A diferencia del SASA global de la proteína (que se desactivó por ineficiente y redundante), el SASA focal mide la superficie accesible al solvente **restringida exclusivamente a los residuos del core lining**.

```mermaid
graph LR
    CoreLining["Residuos Core Lining"] --> DistGate["Par de Residuos Gatekeeper"]
    CoreLining --> SASAFocal["SASA Local del Bolsillo (Å²)"]
    CoreLining --> VolTemporal["Volumen Instantáneo (Å³)"]
    DistGate --> PerfilApertura["Detección de Estados Abierto vs Cerrado"]
```
