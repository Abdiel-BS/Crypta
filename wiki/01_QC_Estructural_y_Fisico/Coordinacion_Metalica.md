---
titulo: "Coordinación de Cationes y Sitios Metálicos"
tags: [qc, metal, magnesio, coordinacion, cpptraj]
categoria: "Control de Calidad Estructural"
script_origen: "mdcryptic/qc.py"
comando_fuente: "cpptraj: distance, nativecontacts"
relacionados: ["[[Hidratacion_y_Solvatacion]]", "[[Indice_de_Cripticidad]]"]
---

# Coordinación de Cationes y Sitios Metálicos

Muchas dianas farmacológicas de interés terapéutico (incluyendo **KRAS**, GTPasas, quinasas y metaloproteasas) requieren cationes divalentes como $\text{Mg}^{2+}$, $\text{Zn}^{2+}$, o $\text{Ca}^{2+}$ para estabilizar el nucleótido (GDP/GTP) o el sitio activo.

---

## 1. La Estrategia Agnóstica de Cryptic

En lugar de fijar de antemano qué residuos coordinan el metal (lo cual sesgaría el análisis), `MetalSiteQC`:
1. Identifica en la estructura de referencia todos los heteroátomos donores ($O, N$) situados a menos de $2.8\text{ \AA}$ del catión.
2. Sigue la distancia de cada átomo candidato a lo largo de toda la trayectoria.
3. Determina en cuántos frames el número de coordinación de la **primera esfera** se conserva.

```mermaid
graph LR
    Metal["Cation (ej. Mg2+)"] --> Esfera1["Esfera 1: Oxígenos de Nucleótido + Residuos (Ser/Thr) + Aguas"]
    Esfera1 --> Seguimiento["cpptraj distance por frame"]
    Seguimiento --> Decision{¿Pérdida de Coordinación?}
    Decision -- Sí --> Alarma["QCM-01: Descoordinación / Expulsión del Catión"]
    Decision -- No --> Estable["Estabilidad del Sitio Activo Garantizada"]
```

---

## 2. Detección de Descoordinación (`QCM-01`)
Si el catión pierde contacto con sus ligandos o su esfera colapsa durante la aceleración en GaMD, cualquier cambio conformacional en los switches cercanos (como Switch I en KRAS) puede ser un **artefacto de desestabilización** y no una apertura críptica real.
