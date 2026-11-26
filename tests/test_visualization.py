"""Tests para el generador de visualizaciones PyMOL y ChimeraX."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from mdcryptic.visualization import get_context_ranges, detect_anatomy


def test_get_context_ranges():
    # Expansión de residuos continuos +-2
    core = [10, 11, 12]
    pymol_str, chimerax_str = get_context_ranges(core, window=2, max_res=168)
    assert pymol_str == "8-14"
    assert chimerax_str == "8-14"

    # Dos bloques disjuntos
    core2 = [10, 30]
    p_str, c_str = get_context_ranges(core2, window=2, max_res=168)
    assert p_str == "8-12+28-32"
    assert c_str == "8-12,28-32"


def test_detect_anatomy_wt():
    # Simula detección básica
    anat = detect_anatomy(Path("results/4OBE_WT"))
    assert anat["p_loop"] in ("10-17", "11-18")
    assert "mut_res" in anat
