"""Layout de dos cubos y migracion reversible."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from mdcryptic.layout import (QC_BUCKET, RESULTS_BUCKET, STAGE_BUCKET,
                              locate_stage, rel_between, stage_dir)
import migrate_layout


def test_stage_dir_buckets():
    r = Path("/x")
    assert stage_dir(r, "03_quality_control") == r / QC_BUCKET / "03_quality_control"
    assert stage_dir(r, "10_figures") == r / RESULTS_BUCKET / "10_figures"


def test_rel_between():
    assert rel_between("12_reports", "10_figures") == "../10_figures"
    assert rel_between("12_reports", "03_quality_control") == \
        "../../CONTROL_CALIDAD/03_quality_control"


def test_locate_stage_tolerante(tmp_path):
    old = tmp_path / "08_pockets"
    old.mkdir()
    assert locate_stage(tmp_path, "08_pockets") == old        # layout antiguo
    new = stage_dir(tmp_path, "08_pockets")
    new.mkdir(parents=True)
    assert locate_stage(tmp_path, "08_pockets") == new        # el nuevo gana


def test_migracion_y_revert(tmp_path):
    sysd = tmp_path / "SYS"
    for st in STAGE_BUCKET:
        (sysd / st).mkdir(parents=True)
    (sysd / "12_reports" / "02_resultados.md").write_text(
        "![f](10_figures/fig03.png) y ![q](03_quality_control/h/figQC2.png)",
        encoding="utf-8")
    (sysd / "10_figures" / "fig03.png").write_bytes(b"x")
    (sysd / "view_highlights.pml").write_text("load 14_representatives/reference.pdb")

    assert migrate_layout.migrate(sysd, dry=False)
    md = (sysd / "RESULTADOS" / "12_reports" / "02_resultados.md").read_text()
    assert "](../10_figures/fig03.png)" in md
    assert "](../../CONTROL_CALIDAD/03_quality_control/h/figQC2.png)" in md
    assert (sysd / "RESULTADOS" / "view_highlights.pml").is_file()
    assert not (sysd / "10_figures").exists()
    # idempotente
    assert not migrate_layout.migrate(sysd, dry=False)

    assert migrate_layout.revert(sysd, dry=False)
    assert (sysd / "10_figures" / "fig03.png").is_file()
    md = (sysd / "12_reports" / "02_resultados.md").read_text()
    assert "](10_figures/fig03.png)" in md
    assert not (sysd / "RESULTADOS").exists()
