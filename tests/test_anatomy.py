"""Anotacion difusa: clasificacion, overlap y seleccion de highlights."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from mdcryptic.pockets.anatomy import (RefPocket, annotate, overlap_coefficient,
                                       parse_residue_spec, select_highlights)

REFS = {
    "Nucleotido": RefPocket("Nucleotido", set(range(10, 19)) | set(range(28, 35)),
                            orthosteric=True),
    "E": RefPocket("E", set(range(127, 136))),
    "F": RefPocket("F", set(range(30, 41)) | set(range(52, 57))),
}


def test_overlap_coefficient():
    assert overlap_coefficient({1, 2, 3}, {2, 3, 4, 5, 6, 7}) == 2 / 3
    assert overlap_coefficient(set(), {1}) == 0.0


def test_parse_residue_spec():
    assert parse_residue_spec("10-12,95") == {10, 11, 12, 95}
    assert parse_residue_spec([1, 2]) == {1, 2}


def test_ortosterico():
    a = annotate(set(range(10, 18)), REFS)
    assert a.orthosteric and a.classification.startswith("Ortosterico")


def test_hibrido_fusion_e_f():
    core = set(range(127, 133)) | set(range(30, 37))
    a = annotate(core, REFS)
    assert a.classification.startswith("Hibrido/Fusionado")
    assert {a.match_principal, a.match_secundario} == {"E", "F"}


def test_parcial_y_nuevo():
    assert annotate({127, 128, 150, 151, 152, 153, 154, 155},
                    REFS).classification.startswith("Criptico Parcial")
    assert annotate({90, 91, 92, 93}, REFS).classification == "Nuevo"


def test_highlights_desatura_ortosterico():
    mk = lambda lbl, meths, ann: {"label": lbl, "methods": meths,
                                  "per_arm": {"cmd": {"persistence": 0.5}},
                                  "anatomy": ann}
    g1 = mk("G1", ["grid", "voronoi", "mdpocket"], {"orthosteric": True,
                                                    "classification": "Ortosterico (Nucleotido)"})
    g2 = mk("G2", ["grid", "voronoi", "mdpocket"], {"orthosteric": False,
                                                    "classification": "Nuevo"})
    g3 = mk("G3", ["grid"], None)
    top, ortho = select_highlights([g1, g2, g3])
    assert [s["label"] for s in top] == ["G2"]
    assert [s["label"] for s in ortho] == ["G1"]
