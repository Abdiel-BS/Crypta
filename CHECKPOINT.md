# CHECKPOINT — estado del trabajo al pausar

Fecha: **16 de octubre de 2026**.

## Dónde está el proyecto

La campaña del sistema tutorial (`kras_g12v`, datos de `Amber_Tutorial/`) está
**cerrada**: el pipeline completo quedó verificado el 4 sep (0 errores, 25
figuras, 4 informes, salida cruda por detector). Su checkpoint y su procedencia
están congelados en `docs/archivo/`.

Ahora el proyecto apunta a los **sistemas de producción** de `Sistemas_Tarro/`:

| sistema | config | estado |
|---|---|---|
| `5UQW_G12V` | `config/5UQW_G12V.yaml` (generado con `--wizard` el 16 oct) | **listo para correr** — 10 fragmentos cMD + GaMD, aún sin resultados |
| `4TQA_G13D` | se importó con `--import-amby` el 7–8 oct (ver `logs/amby_import.log`) | trayectoria cMD ensamblada en su `08_analysis/cryptic/input_traj/`; config por rehacer |
| `4L8G_G12C` · `4OBE_WT` · `4QL3_G12R` · `7F0W_G12D` | — | en cola |

`results/` está vacío en esta máquina: los resultados del tutorial no se
migraron, se regeneran si hacen falta.

## El siguiente paso

```bash
conda activate AmberTools26        # o el env mdcryptic de environment.yml
python driver.py -c config/5UQW_G12V.yaml --preflight   # verificar sin calcular
python driver.py -c config/5UQW_G12V.yaml               # correr
```

Con `--telegram` el driver pregunta por el bot en vez del terminal (token en
`~/.config/mdcryptic/telegram.json`, nunca en el repo).

## Depuración del 16 oct (esta sesión)

El proyecto se dejó como **versión final**: 911 MB → ~22 MB.

* **Arreglado**: `--import-amby` estaba roto desde el 8 oct — `merge_trajectories`
  se borró de `builder.py` pero `amby_adapter.py` seguía importándola. Ahora vive
  en `amby_adapter.py` (usa el envoltorio `Cpptraj`, deja el `.cpptraj` relanzable
  junto a la salida). Tests: 27/27 en verde.
* **Declarado**: `ruamel.yaml`, `rich` y `requests` faltaban en `environment.yml`
  (el wizard solo funcionaba con el python de base). `bootstrap.sh --check` ahora
  los comprueba.
* **Podado**:
  * `external/PocketMiner/.git` (339M) y `data/` (515M) — la inferencia solo usa
    `src/` + `models/`; ver `external/README.md`. Movidos (no borrados) a
    `../../Papelera/MD_CRYPTIC_depuracion_2026-10-16/` hasta que la vacíes.
  * Eliminados: scripts de parche de un solo uso ya aplicados (`fix.py`,
    `fix_interactive.py`, `update_stages.py`, `revert_qc_stride.py`),
    `debug_bot.py` (tenía un token de Telegram en claro — **conviene rotarlo en
    BotFather**), el instalador `pandoc-*.deb`, configs huérfanos
    (`test_out.yaml`, `Tutorial.yaml`) y cachés de Python/pytest.
  * `generate_all_highlights.py` y `generate_visualization_scripts.py`: redundantes
    — la etapa `reports` del driver genera los highlights (via
    `pockets/anatomy.select_highlights`) y los scripts de visualización (via
    `mdcryptic/visualization.py`). Para regenerarlos: `--only reports`.
* Los logs del wizard y del importador van ahora a `logs/`, no a la raíz.
* Documentación: `README.md` al día, wiki ampliada con
  `05_Metodologia_y_Herramientas/Operacion_del_Driver.md`, históricos en
  `docs/archivo/`, `PROJECT_MAP.md` regenerado.

## Decisiones heredadas que siguen abiertas

Del checkpoint anterior (detalle en `docs/archivo/CHECKPOINT_2026-09-04_kras_g12v.md` §7):

1. Umbral de emparejamiento entre brazos: `max_center_dist_A: 6.0`, `min_jaccard: 0.30`.
2. El corte del consenso admite un sitio si lo ven 2+ métodos **o** persistencia > 0.20
   (cola larga de sitios globales; subir `min_persistence` si molesta).
3. `max_sites: 8` en `pocket_dynamics` (la etapa cara; es reanudable).
4. La atribución al boost es **observación, no demostración** cuando los brazos no
   comparten Hamiltoniano/ensemble (`HAM-04`, `ENS-01`).
5. Las listas A–F de `config/anatomies/KRAS_pockets.yaml` siguen **por revisar**
   (anotación anatómica difusa).

## Si algo sale mal

* `python graphify.py query "<tema>"` localiza módulo, etapa y salida.
* Cada `.cpptraj` queda junto a su salida y se relanza tal cual.
* `--list-analyses` lista las etapas; `--only`/`--skip`/`--force` las controlan.
* Nada está en git todavía. Si se inicia un repo, `.gitignore` ya excluye
  `results/` y `logs/`.
