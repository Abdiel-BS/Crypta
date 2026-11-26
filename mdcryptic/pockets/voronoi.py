"""
Detector de huecos por teselacion de Delaunay.

Idea: se teselan los centros atomicos en tetraedros de Delaunay. El centro de la
esfera circunscrita a cada tetraedro es un vertice de Voronoi, y el radio de la
esfera vacia mas grande centrada ahi es (radio circunscrito - radio del atomo
mas cercano). Si esa esfera cabe una sonda de agua, ese punto es hueco.

Que aporta frente a la rejilla: no depende de que la cavidad tenga boca ni de un
criterio de enterramiento. Encuentra huecos completamente ENTERRADOS, que son
justamente los que los metodos basados en superficie accesible pierden. A cambio
es mas ruidoso en la superficie exterior, asi que se filtra por enterramiento
igual, pero con un criterio mas laxo.

Es esencialmente el nucleo geometrico de fpocket (alpha-spheres) implementado
aparte, lo que lo hace util como control independiente: si fpocket y esto
discrepan mucho en una cavidad, el problema esta en los parametros, no en la
estructura.
"""
from __future__ import annotations

import numpy as np

from .base import cluster_points
from .grid import VDW, vdw_radii


def detect_frame(coords: np.ndarray, radii: np.ndarray, res_index: np.ndarray,
                 min_sphere: float = 3.0, min_volume: float = 30.0,
                 max_sphere: float = 6.2, lining_cut: float = 5.0,
                 burial_cut: float = 8.0, burial_min: int = 60,
                 cluster_eps: float = 2.5) -> list[dict]:
    """
    Los valores por defecto de min_sphere y max_sphere (3.0 y 6.2 A) son los
    mismos que usa fpocket para sus alpha-spheres, calibrados sobre bases de
    datos de sitios de union: por debajo de 3 A la esfera cabe en cualquier
    hueco intersticial del empaquetamiento y por encima de 6.2 A ya esta en el
    seno del disolvente.

    burial_min (numero de atomos en un radio burial_cut) es el filtro que separa
    cavidad de superficie exterior. Con valores bajos el detector funde toda la
    superficie de la proteina en una unica "cavidad" de miles de A^3, que es el
    modo tipico de fallo de este metodo.
    """
    from scipy.spatial import Delaunay, cKDTree

    if coords.shape[0] < 5:
        return []
    tri = Delaunay(coords)
    simp = coords[tri.simplices]                      # (n_tet, 4, 3)

    # centro de la esfera circunscrita de cada tetraedro
    a = simp[:, 0, :]
    m = simp[:, 1:, :] - a[:, None, :]
    rhs = 0.5 * np.sum(m * m, axis=2)
    try:
        sol = np.linalg.solve(m, rhs[:, :, None])[:, :, 0]
    except np.linalg.LinAlgError:
        good = np.abs(np.linalg.det(m)) > 1e-8
        sol = np.zeros((simp.shape[0], 3))
        if good.any():
            sol[good] = np.linalg.solve(m[good], rhs[good][:, :, None])[:, :, 0]
    centers = a + sol

    tree = cKDTree(coords)
    dist, j = tree.query(centers, k=1)
    free = dist - radii[j]                            # radio de la esfera vacia
    keep = (free >= min_sphere) & (free <= max_sphere) & np.isfinite(free)
    pts, rad = centers[keep], free[keep]
    if pts.shape[0] == 0:
        return []

    # enterramiento laxo: numero de atomos en un radio dado
    counts = np.array([len(x) for x in tree.query_ball_point(pts, burial_cut)])
    sel = counts >= burial_min
    pts, rad = pts[sel], rad[sel]
    if pts.shape[0] == 0:
        return []

    labels = cluster_points(pts, eps=cluster_eps, min_pts=3)
    out = []
    for lab in sorted(set(labels.tolist())):
        if lab < 0:
            continue
        m_ = labels == lab
        p, r = pts[m_], rad[m_]
        # volumen: union de esferas aproximada por integracion Monte Carlo sobre
        # la caja envolvente. Sumar los volumenes por separado sobreestimaria
        # mucho, porque las esferas de una misma cavidad se solapan casi todas.
        lo, hi = (p - r[:, None]).min(axis=0), (p + r[:, None]).max(axis=0)
        box = float(np.prod(hi - lo))
        if box <= 0:
            continue
        rng = np.random.default_rng(0)
        n_mc = 4000
        q = rng.uniform(lo, hi, size=(n_mc, 3))
        inside = np.zeros(n_mc, dtype=bool)
        for c_, r_ in zip(p, r):
            inside |= np.sum((q - c_) ** 2, axis=1) <= r_ * r_
        vol = box * inside.mean()
        if vol < min_volume:
            continue
        center = p.mean(axis=0)
        idx = tree.query_ball_point(p, lining_cut)
        lining = sorted({int(res_index[x]) for lst in idx for x in lst})
        out.append({"center": tuple(float(x) for x in center), "volume": float(vol),
                    "lining": lining, "score": float(rad.max()),
                    "extra": {"n_spheres": int(p.shape[0]),
                              "max_sphere_radius": float(rad.max())}})
    return out
