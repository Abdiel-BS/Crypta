---
titulo: "Operación del Driver y Herramientas del Proyecto"
tags: [driver, cli, wizard, telegram, layout, graphify, operacion]
categoria: "Referencia y Metodología"
relacionados: ["[[00_Index]]", "[[Estructura_del_Pipeline]]", "[[Glosario_y_Taxonomia]]"]
---

# Operación del Driver y Herramientas del Proyecto

Cómo se maneja el pipeline en el día a día. La teoría de cada etapa está en su
propia página ([[Estructura_del_Pipeline]] las encadena); esta página es el
manual de la cabina.

## El punto de entrada único: `driver.py`

| invocación | qué hace |
|---|---|
| `python driver.py --wizard` | asistente interactivo: detecta máscaras desde el PDB, clasifica brazos cMD/GaMD leyendo los `.in`, y escribe `config/<nombre>.yaml` conservando los comentarios de la plantilla |
| `python driver.py --import-amby <dir>` | importa un proyecto del driver **Amby**: lee su `project.yaml`, ensambla fragmentos con cpptraj y propone máscaras |
| `python driver.py -c <cfg> --preflight` | verifica entradas, herramientas y coste estimado **sin calcular nada** |
| `python driver.py -c <cfg>` | corre el pipeline completo (interactivo; `--yes` para no preguntar) |
| `--only A,B` / `--skip A,B` | correr/saltar etapas concretas (`--list-analyses` las lista). Pedir `figures`, `tables` o `reports` reactiva solas sus fuentes de datos, que se releen de caché |
| `--force` | recalcular desde cero en vez de releer lo cacheado |
| `--telegram` | las ventanas de decisión llegan por el bot de Telegram en vez del terminal |

Los informes de la etapa `reports` incluyen los **highlights ejecutivos**
(selección unificada en `pockets/anatomy.select_highlights`) y los **scripts de
visualización** `.pml`/`.cxc` (`mdcryptic/visualization.py`). No hay scripts
aparte para regenerarlos: `--only reports`.

## Las decisiones interactivas

El pipeline no decide solo lo que afecta al resultado: la ventana de descarte
inicial, los avisos de procedencia y los umbrales dudosos se presentan como
ventanas de decisión (módulo `interactive.py`). Con `--telegram`
(`telegram_bot.py`) las mismas preguntas llegan al móvil; el progreso se publica
en `results/<sistema>/status.json` (18 etapas, `state.py`). El token del bot
vive en `~/.config/mdcryptic/telegram.json` o en `$TELEGRAM_TOKEN` — **nunca en
el repositorio**.

## Dónde cae cada salida: los dos cubos

El layout vive SOLO en `mdcryptic/layout.py` (los módulos piden rutas con
`cfg.stage_dir("08_pockets")`):

* `results/<sys>/RESULTADOS/` — lo que se mira: `05_global_dynamics`,
  `06_clustering`, `08_pockets`, `09_pocket_dynamics`, `10_figures`,
  `11_reweighting`, `12_reports`, `13_tables`, `14_representatives`.
* `results/<sys>/CONTROL_CALIDAD/` — lo que respalda: `01_provenance`,
  `02_preprocessing`, `03_quality_control`, `04_gamd_qc`, `07_convergence`.

Resultados con el layout plano antiguo se migran con `python migrate_layout.py`
(reversible con `--revert`); `locate_stage()` tolera ambos layouts al leer.

## Orientarse en el código

```bash
python graphify.py query "consenso de bolsillos"   # ¿qué módulo? ¿qué etapa? ¿qué salida?
python graphify.py query 10_figures --json         # salida estructurada para agentes
python graphify.py build                           # regenera PROJECT_MAP.md
```

## Instalación y dependencias

* `./bootstrap.sh` instala lo que falte; `--check` solo diagnostica.
* `environment.yml` declara el entorno de análisis (`mdcryptic`). Los detectores
  con dependencias incompatibles van en envs aparte: `fpocket` (binario) y
  `pocketminer` (TensorFlow); el preflight los localiza solo.
* `external/PocketMiner/` es una **copia podada** del repo: solo `src/` y
  `models/` (ver `external/README.md`).

## Reproducibilidad y auditoría

* Cada script de cpptraj queda escrito junto a su salida (`*.cpptraj`) y se
  relanza tal cual: `cpptraj -i <fichero>`.
* Cada incidencia es un hallazgo con código estable (`QCS-01`, `HAM-04`,
  `PKT-06`…): ver [[Glosario_y_Taxonomia]] y `docs/QC_REFERENCE.md`.
* `tests/` corre con pytest sin datos de MD: cubre wizard, importador de Amby,
  parser de PDB, consenso/dedup, anatomía, layout y visualización.
