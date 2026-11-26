"""Mapa canonico por alineamiento: Met0, mutaciones puntuales, truncamientos."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from mdcryptic.pockets.canonical import (AA3TO1, KRAS_WT_SEQ,
                                         build_canonical_map)

INV = {v: k for k, v in AA3TO1.items()
       if k not in ("MSE", "SEC", "CYX", "HID", "HIE", "HIP", "ASH", "GLH",
                    "LYN", "CYM")}


def _res_names(seq: str, extra: dict | None = None) -> dict:
    d = {i + 1: INV[a] for i, a in enumerate(seq)}
    for k, v in (extra or {}).items():
        d[k] = v
    return d


def test_wt_exacto_offset_cero():
    m = build_canonical_map(_res_names(KRAS_WT_SEQ))
    assert m is not None and m.offset == 0 and m.identity == 1.0
    assert m.mapping[12] == 12 and not m.mismatches


def test_met0_desplaza_mas_mutacion_g12d():
    # Met0 extra + constructo 1-169 + G12D: el caso real que rompia los cruces
    seq = "M" + KRAS_WT_SEQ[:169]
    seq = seq[:12] + "D" + seq[13:]          # canonico 12 esta en idx 12 (tras Met0)
    n = len(seq)
    m = build_canonical_map(_res_names(seq, {n + 1: "GTP", n + 2: "MG"}))
    assert m is not None and m.offset == -1
    assert m.mapping[13] == 12               # topologia 13 == canonico 12
    assert m.mapping.get(1) is None          # Met0 no mapea
    assert [mm["resid_canon"] for mm in m.mismatches] == [12]
    assert m.canon_set([13, 61]) == {12, 60}
    assert m.fmt([1, 13]) == "1*,12"         # '*' = sin equivalente canonico


def test_caps_y_ligandos_fuera():
    rn = _res_names(KRAS_WT_SEQ)
    rn = {k + 1: v for k, v in rn.items()}
    rn[1] = "ACE"
    rn[len(KRAS_WT_SEQ) + 2] = "NME"
    m = build_canonical_map(rn)
    assert m is not None and m.offset == -1 and m.identity == 1.0


def test_secuencia_ajena_devuelve_none():
    assert build_canonical_map({i + 1: "GLY" for i in range(80)}) is None
