# docs/archivo — registros históricos

Documentos ligados al **primer sistema analizado** (`kras_g12v`, los datos del
tutorial en `Amber_Tutorial/`), congelados aquí cuando el proyecto pasó a
analizar los sistemas de producción de `Sistemas_Tarro/`. No describen el
pipeline actual; describen lo que se encontró con él la primera vez.

| documento | qué registra |
|---|---|
| `CHECKPOINT_2026-09-04_kras_g12v.md` | el estado final de aquella campaña: el error de numeración entre brazos que se encontró y corrigió (origen de las etiquetas `G<n>`), la salida cruda por detector, y las decisiones de umbral que siguen vigentes en el código |
| `PROVENANCE_KRAS_G12V.md` | la procedencia de aquellos datos: las dos topologías (12-6-4 vs 12-6), el parche del gamd.log, la cadena de simulación |
| `REINTERPRETACION_INFORMES_PREVIOS.md` | la relectura de los informes de `MD_POCKET_ANALYSIS` (31 ago) a la luz de los datos de GaMD reales |

La procedencia de cada sistema nuevo la genera el propio pipeline en
`results/<sistema>/CONTROL_CALIDAD/01_provenance/`; no hace falta escribirla a
mano como entonces.
