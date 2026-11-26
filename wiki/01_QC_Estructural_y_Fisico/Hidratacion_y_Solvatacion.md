---
titulo: "Hidratación y Residencia de Aguas en Cavidades"
tags: [qc, hidratacion, solvatacion, bolsillos, cpptraj]
categoria: "Control de Calidad y Farmacabilidad"
script_origen: "mdcryptic/qc.py"
comando_fuente: "cpptraj: watershell / closest"
relacionados: ["[[Indice_de_Cripticidad]]", "[[Dinamica_de_Bolsillos]]"]
---

# Hidratación y Residencia de Aguas en Cavidades

> *"Una cavidad que se abre pero no se hidrata no es un sitio de unión, es un hueco vacío."*

La distinción entre un bolsillo críptico farmacable (*druggable*) y una cavidad inerte radica en el comportamiento termodinámico del agua:
1. Para acomodar una molécula pequeña o fármaco, las moléculas de agua residentes deben ser **desplazables** hacia el solvente masivo (*bulk*).
2. Si un bolsillo no permite la entrada de moléculas de agua durante la dinámica, el costo estérico y dieléctrico de entrada para un ligando es energéticamente prohibitivo.

---

## 1. Métrica de Hidratación en el Consenso
Para cada bolsillo consenso identificado:
* Se define una esfera centrada en el centro de masas del bolsillo con radio igual a su radio de giro equivalente.
* Se contabiliza el número instantáneo de moléculas de agua ($\text{WAT}$) en cada frame.
* Se calcula el tiempo de residencia medio de las aguas en la cavidad.

```mermaid
graph TD
    Cavidad["Cavidad Abierta Detectada"] --> ConteoAguas["cpptraj: Aguas dentro del radio de corte"]
    ConteoAguas --> Seca["0 - 1 Aguas: Hueco Estérico Seco (Baja Farmacabilidad)"]
    ConteoAguas --> Hidratada["≥ 3 Aguas Residentes: Sitio Hidratado (Candidato Farmacable)"]
```
