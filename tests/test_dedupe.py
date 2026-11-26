"""Dedup/fusion de sitios casi duplicados (Jaccard >= merge_jaccard)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from mdcryptic.pockets.consensus import Site, dedupe_sites, merge_two_sites


def _mk(sid, lining, meths=("grid",), ndet=10, vol=100.0):
    return Site(site_id=sid, arm="cmd", methods=list(meths), n_detections=ndet,
                n_frames_seen=5, n_frames_total=10, center=(0, 0, 0),
                center_sd=1.0, volume_mean=vol, volume_sd=10.0,
                volume_max=vol + 50, volume_p90=vol + 30,
                lining_freq={r: 0.9 for r in lining},
                per_method_persistence={m: 0.5 for m in meths},
                frames=[1, 2, 3])


def test_duplicado_exacto_se_fusiona():
    s1 = _mk(1, range(10, 20), ("grid", "voronoi"))
    s2 = _mk(2, range(10, 20), ("mdpocket",))
    s3 = _mk(3, range(50, 60))
    out, n = dedupe_sites([s1, s2, s3], 0.75)
    assert len(out) == 2 and n == 1
    fused = out[0]
    assert fused.methods == ["grid", "mdpocket", "voronoi"]
    assert fused.n_detections == 20


def test_vecinos_distintos_no_se_fusionan():
    s1 = _mk(1, range(10, 20))
    s2 = _mk(2, range(16, 26))        # J = 4/16 = 0.25 < 0.75
    out, n = dedupe_sites([s1, s2], 0.75)
    assert len(out) == 2 and n == 0


def test_merge_pondera_por_detecciones():
    a = _mk(1, range(10, 20), ndet=30, vol=100.0)
    b = _mk(2, range(10, 20), ndet=10, vol=200.0)
    m = merge_two_sites(a, b)
    assert abs(m.volume_mean - 125.0) < 1e-9     # (30*100 + 10*200)/40
    assert m.volume_max == 250.0
