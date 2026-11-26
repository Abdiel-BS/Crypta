"""
Detector geometrico de cavidades por rejilla de sondas.

Algoritmo, explicito a proposito para que cada parametro se pueda justificar:

  1. Se construye una rejilla cubica de paso `spacing` que envuelve a la
     proteina con un margen.
  2. Se marca como VACIO todo punto de rejilla que este a mas de
     (radio_vdW + probe_radius) de cualquier atomo. Son los puntos donde cabria
     el centro de una molecula de agua.
  3. De esos, se conservan solo los ENTERRADOS: se lanzan rayos en 26
     direcciones y se exige que al menos una fraccion `burial_min` de ellos
     choque con la proteina en menos de 12 A. Un punto en el seno del disolvente
     falla este criterio; uno dentro de un surco profundo lo pasa. Es lo que
     distingue una cavidad de la superficie exterior.
  4. Los puntos enterrados que se tocan forman una cavidad. Su volumen es el
     numero de puntos por el volumen del voxel.
  5. Los residuos de revestimiento son los que tienen algun atomo a menos de
     5 A de algun punto de la cavidad.

Ventaja frente a los otros metodos: no hay caja negra. Si una cavidad aparece o
desaparece, se puede saber exactamente por que cambiando un parametro. Es el
control de los otros dos detectores mas que un metodo de descubrimiento.
"""
from __future__ import annotations

import numpy as np

from .base import Cavity, cluster_points

# radios de van der Waals por elemento, en A (Bondi). El resto cae al valor
# por defecto del carbono, que es conservador para el proposito de buscar huecos.
VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
       "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "MG": 1.73, "ZN": 1.39,
       "NA": 2.27, "K": 2.75, "CA": 2.31, "FE": 2.00, "MN": 2.05}

# 26 direcciones: las de los vecinos de un cubo, normalizadas.
_DIRS = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1)
                  for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)], dtype=float)
_DIRS /= np.linalg.norm(_DIRS, axis=1, keepdims=True)


def vdw_radii(elements) -> np.ndarray:
    return np.array([VDW.get(str(e).upper().strip(), 1.70) for e in elements])


def detect_frame(coords: np.ndarray, radii: np.ndarray, res_index: np.ndarray,
                 spacing: float = 1.0, probe: float = 1.4,
                 min_volume: float = 50.0, burial_min: float = 0.55,
                 ray_len: float = 12.0, lining_cut: float = 5.0,
                 margin: float = 3.0, ray_tolerance: float = 0.6) -> list[dict]:
    """
    Cavidades de un frame. Devuelve dicts; el envoltorio los pasa a `Cavity`.

    Implementacion sobre la propia rejilla, no sobre consultas al arbol KD:

      1. Se marca en un array booleano 3D que celdas estan DENTRO de algun atomo
         (radio de vdW, sin sonda). Eso es la "materia".
      2. Una celda es VACIA si ningun atomo la alcanza con radio + sonda.
      3. El enterramiento se mide marchando por el array en 26 direcciones y
         mirando si el rayo choca con materia. Marchar por indices de un array
         es O(1) por paso; hacerlo con `tree.query` seria O(log N) por paso y
         son del orden de 10^7 pasos por frame, que es lo que convertia este
         detector en el cuello de botella de todo el pipeline.

    `ray_tolerance` engorda los radios SOLO para el test de choque del rayo. Sin
    ese margen los rayos se cuelan entre atomos vecinos por los huecos
    intersticiales del empaquetamiento, el enterramiento sale subestimado y las
    cavidades quedan recortadas a su nucleo mas profundo. Con 0.6 A los rayos
    ven la superficie molecular como una pared continua, que es lo que se quiere
    medir.
    """
    from scipy.spatial import cKDTree

    lo = coords.min(axis=0) - margin
    hi = coords.max(axis=0) + margin
    dims = np.maximum(2, np.ceil((hi - lo) / spacing).astype(int) + 1)
    nx, ny, nz = (int(v) for v in dims)

    # --- 1. materia: celdas cubiertas por algun atomo ---------------------
    occ = np.zeros((nx, ny, nz), dtype=bool)
    free = np.zeros((nx, ny, nz), dtype=bool)     # cubierta por radio + sonda
    rmax = float(radii.max())
    n_off = int(np.ceil((rmax + max(probe, ray_tolerance)) / spacing))
    off = np.arange(-n_off, n_off + 1) * spacing
    ox, oy, oz = np.meshgrid(off, off, off, indexing="ij")
    d2_off = ox ** 2 + oy ** 2 + oz ** 2
    base_idx = np.stack(np.meshgrid(np.arange(-n_off, n_off + 1),
                                    np.arange(-n_off, n_off + 1),
                                    np.arange(-n_off, n_off + 1),
                                    indexing="ij"), axis=-1).reshape(-1, 3)
    d2_flat = d2_off.ravel()

    cell = np.rint((coords - lo) / spacing).astype(int)
    for a in range(coords.shape[0]):
        r = radii[a]
        m_occ = d2_flat <= (r + ray_tolerance) ** 2
        m_free = d2_flat <= (r + probe) ** 2
        for mask, target in ((m_occ, occ), (m_free, free)):
            ij = base_idx[mask] + cell[a]
            ok = ((ij >= 0).all(axis=1)
                  & (ij[:, 0] < nx) & (ij[:, 1] < ny) & (ij[:, 2] < nz))
            ij = ij[ok]
            target[ij[:, 0], ij[:, 1], ij[:, 2]] = True

    empty = ~free
    if not empty.any():
        return []

    # --- 2. enterramiento por marcha de rayos sobre el array --------------
    cand_idx = np.argwhere(empty)
    n_steps = max(1, int(ray_len / spacing))
    hits = np.zeros(cand_idx.shape[0], dtype=np.int16)
    for d in _DIRS:
        blocked = np.zeros(cand_idx.shape[0], dtype=bool)
        step_vec = d * spacing
        for s_ in range(1, n_steps + 1):
            live = ~blocked
            if not live.any():
                break
            ij = np.rint(cand_idx[live] + step_vec * s_).astype(int)
            inside = ((ij >= 0).all(axis=1)
                      & (ij[:, 0] < nx) & (ij[:, 1] < ny) & (ij[:, 2] < nz))
            hit = np.zeros(ij.shape[0], dtype=bool)
            if inside.any():
                q = ij[inside]
                hit[inside] = occ[q[:, 0], q[:, 1], q[:, 2]]
            sel = np.flatnonzero(live)[hit]
            blocked[sel] = True
        hits += blocked
    buried_idx = cand_idx[(hits / _DIRS.shape[0]) >= burial_min]
    if buried_idx.shape[0] == 0:
        return []
    buried = lo + buried_idx * spacing

    # --- 3. agrupar en cavidades y describirlas ---------------------------
    labels = cluster_points(buried, eps=spacing * 1.8, min_pts=3)
    tree = cKDTree(coords)
    voxel = spacing ** 3
    out = []
    for lab in sorted(set(labels.tolist())):
        if lab < 0:
            continue
        sel = buried[labels == lab]
        vol = sel.shape[0] * voxel
        if vol < min_volume:
            continue
        center = sel.mean(axis=0)
        idx = tree.query_ball_point(sel, lining_cut)
        lining = sorted({int(res_index[a]) for lst in idx for a in lst})
        out.append({"center": tuple(float(x) for x in center), "volume": float(vol),
                    "lining": lining, "score": float(vol),
                    "extra": {"n_voxels": int(sel.shape[0]),
                              "burial_min": burial_min,
                              "spacing": spacing}})
    return out
