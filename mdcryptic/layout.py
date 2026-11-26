"""
Layout del arbol de resultados: UNICA fuente de verdad de donde vive cada etapa.

Problema que resuelve: antes cada modulo escribia `cfg.results_dir / "08_pockets"`
a mano, con el string repetido en ~40 sitios. Para reorganizar la salida habia
que tocar todos. Ahora todos piden la ruta aqui.

La salida se divide en DOS cubos, pensados para quien lee los resultados:

  RESULTADOS/        lo que se mira: bolsillos, figuras, informes, tablas,
                     estructuras representativas, dinamica, reponderacion.
  CONTROL_CALIDAD/   lo que respalda: procedencia, preprocesado, QC termo y
                     estructural, QC del boost, convergencia.

Dentro de cada cubo se CONSERVAN los nombres numerados historicos (01_..14_):
el numero sigue indicando el orden del pipeline y toda la documentacion y los
resultados antiguos siguen siendo reconocibles. Los huecos de numeracion dentro
de un cubo son intencionales.

En la raiz del sistema quedan solo `status.json` y `config_resolved.yaml`
(los necesita el driver antes de decidir nada) y `scratch/`.

Para migrar resultados antiguos al layout nuevo: `python migrate_layout.py`.
`locate_stage()` tolera el layout plano antiguo al LEER, de modo que los
scripts de inspeccion funcionan sobre resultados migrados o sin migrar.
"""
from __future__ import annotations

from pathlib import Path

RESULTS_BUCKET = "RESULTADOS"
QC_BUCKET = "CONTROL_CALIDAD"

# etapa -> cubo. La clasificacion es por QUIEN la consume: el lector de
# resultados o quien audita la calidad del calculo.
STAGE_BUCKET: dict[str, str] = {
    "01_provenance":       QC_BUCKET,
    "02_preprocessing":    QC_BUCKET,
    "03_quality_control":  QC_BUCKET,
    "04_gamd_qc":          QC_BUCKET,
    "07_convergence":      QC_BUCKET,
    "05_global_dynamics":  RESULTS_BUCKET,
    "06_clustering":       RESULTS_BUCKET,
    "08_pockets":          RESULTS_BUCKET,
    "09_pocket_dynamics":  RESULTS_BUCKET,
    "10_figures":          RESULTS_BUCKET,
    "11_reweighting":      RESULTS_BUCKET,
    "12_reports":          RESULTS_BUCKET,
    "13_tables":           RESULTS_BUCKET,
    "14_representatives":  RESULTS_BUCKET,
}

STAGES: tuple[str, ...] = tuple(STAGE_BUCKET)


def stage_dir(results_dir: Path, stage: str) -> Path:
    """Ruta CANONICA (layout nuevo) de una etapa. Para escribir, siempre esta."""
    try:
        return Path(results_dir) / STAGE_BUCKET[stage] / stage
    except KeyError:
        raise KeyError(
            f"etapa desconocida '{stage}'. Las validas: {', '.join(STAGES)}"
        ) from None


def locate_stage(results_dir: Path, stage: str) -> Path:
    """
    Ruta de una etapa para LEER: devuelve la del layout nuevo si existe, si no
    la del layout plano antiguo si existe, y si no existe ninguna, la nueva
    (que es donde se crearia). Uso: scripts que inspeccionan resultados que
    pueden ser anteriores a la migracion.
    """
    results_dir = Path(results_dir)
    new = stage_dir(results_dir, stage)
    if new.is_dir():
        return new
    old = results_dir / stage
    if old.is_dir():
        return old
    return new


def rel_between(stage_from: str, stage_to: str) -> str:
    """
    Prefijo relativo para enlazar `stage_to` desde un fichero que vive DENTRO
    de `stage_from` (ej. un .md de 12_reports que embebe una figura de
    10_figures -> '../10_figures'). Entre cubos sube dos niveles.
    """
    b_from, b_to = STAGE_BUCKET[stage_from], STAGE_BUCKET[stage_to]
    if b_from == b_to:
        return f"../{stage_to}"
    return f"../../{b_to}/{stage_to}"
