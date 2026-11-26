"""Estructuras y utilidades comunes a los cuatro detectores."""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from pathlib import Path

import numpy as np

from ..util import Cpptraj, Log, ensure_dir


@dataclass
class Cavity:
    """
    Una cavidad detectada en un frame concreto.

    `lining` son los residuos que la revisten. Es SALIDA del detector, nunca
    entrada: es lo que permite decir despues si la cavidad coincide con algun
    conjunto de interes previo sin que ese conjunto haya influido en la
    deteccion.
    """
    method: str
    arm: str
    frame: int                      # indice dentro de la muestra, 0-indexado
    center: tuple[float, float, float]
    volume: float                   # A^3
    lining: list[int] = field(default_factory=list)
    score: float = 0.0              # significado propio de cada metodo
    extra: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        d = asdict(self)
        d["center"] = [float(x) for x in self.center]
        return d


@dataclass
class DetectionResult:
    """Todo lo que devuelve un detector sobre un brazo."""
    method: str
    arm: str
    n_frames: int
    frame_indices: np.ndarray        # indices en la trayectoria original
    cavities: list[Cavity] = field(default_factory=list)
    residue_scores: np.ndarray | None = None   # (n_frames, n_res), si el metodo lo da
    grid: dict | None = None                   # mapas de densidad, si los hay
    meta: dict = field(default_factory=dict)

    def per_frame(self) -> dict[int, list[Cavity]]:
        out: dict[int, list[Cavity]] = {}
        for c in self.cavities:
            out.setdefault(c.frame, []).append(c)
        return out


class FrameSampler:
    """
    Elige que frames van a cada detector.

    Toma `n` frames equiespaciados de la ventana valida. Equiespaciados y no
    aleatorios porque asi la muestra conserva la estructura temporal: se puede
    seguir viendo si una cavidad aparece solo en una epoca de la trayectoria, que
    es informacion que un muestreo aleatorio destruye.
    """

    def __init__(self, armdata: dict, log: Log):
        self.armdata = armdata
        self.log = log

    def indices(self, arm: str, n: int) -> np.ndarray:
        ad = self.armdata[arm]
        lo, hi = ad.discard_frames, ad.n_frames
        avail = hi - lo
        if avail <= 0:
            return np.array([], dtype=int)
        if n >= avail:
            return np.arange(lo, hi, dtype=int)
        return np.unique(np.linspace(lo, hi - 1, n).astype(int))

    def stride_for(self, arm: str, n: int) -> int:
        ad = self.armdata[arm]
        avail = max(1, ad.n_frames - ad.discard_frames)
        return max(1, avail // max(1, n))


def write_reference_pdb(cp: Cpptraj, top: Path, traj: Path, out: Path,
                        mask: str, frame: int = 1) -> Path:
    """Escribe un PDB de un frame concreto, que sirve de topologia a fpocket."""
    ensure_dir(out.parent)
    script = (f"parm {top}\n"
              f"trajin {traj} {frame} {frame}\n"
              f"strip !({mask})\n"
              f"trajout {out} pdb\n"
              f"go\nquit\n")
    cp.run_script(script, out.parent, f"refpdb_{out.stem}")
    return out


def write_subset_traj(cp: Cpptraj, top: Path, traj: Path, out: Path,
                      mask: str, indices: np.ndarray, name: str) -> tuple[Path, Path]:
    """
    Extrae una submuestra de frames a una trayectoria nueva, ya recortada a
    `mask`, y escribe TAMBIEN la topologia correspondiente a esos atomos.

    Escribir la topologia recortada no es opcional: la trayectoria de salida
    tiene solo los atomos de la mascara, asi que leerla con la topologia
    original falla con "number of atoms does not match". Se devuelven las dos
    rutas juntas para que sea imposible usar una sin la otra.

    Los indices se traducen a bloques `trajin inicio fin stride` cuando estan
    equiespaciados, para que el script quede legible como registro de lo que se
    hizo en vez de tener miles de lineas.
    """
    ensure_dir(out.parent)
    idx = np.asarray(indices, dtype=int) + 1          # cpptraj es 1-indexado
    lines = []
    if idx.size:
        d = np.diff(idx)
        step = int(d[0]) if d.size and np.all(d == d[0]) else 0
        if step:
            lines.append(f"trajin {traj} {idx[0]} {idx[-1]} {step}")
        else:
            for i in idx:
                lines.append(f"trajin {traj} {i} {i}")
    prefix = out.parent / f"{name}_sub"
    script = "\n".join(
        [f"# submuestra de {idx.size} frames para el detector '{name}'",
         f"parm {top}"]
        + lines
        + [f"strip !({mask}) outprefix {prefix}",
           f"trajout {out} netcdf", "go", "quit", ""])
    cp.run_script(script, out.parent, f"subset_{name}")
    # cpptraj nombra la topologia recortada como <prefix>.<nombre original>
    cands = sorted(out.parent.glob(f"{prefix.name}.*"))
    sub_top = next((p for p in cands if p.suffix != ".nc"), None)
    if sub_top is None:
        raise FileNotFoundError(
            f"cpptraj no escribio la topologia recortada esperada en {prefix}.*; "
            f"sin ella la submuestra no se puede leer")
    return out, sub_top


def write_frame_pdbs(cp: Cpptraj, top: Path, traj: Path, outdir: Path,
                     name: str) -> Path:
    """
    Escribe un PDB por frame en `outdir`, numerados frame_00001.pdb, ...

    cpptraj con `pdb multi` nombra los ficheros `<base>.<n>`, sin extension
    .pdb al final, y fpocket exige la extension. Se renombran despues.
    Reanudable: si ya hay PDB en el directorio no se rehace.
    """
    outdir = ensure_dir(outdir)
    if list(outdir.glob("*.pdb")):
        return outdir
    script = (f"# un PDB por frame para fpocket/mdpocket\n"
              f"parm {top}\n"
              f"trajin {traj}\n"
              f"trajout {outdir / 'f.pdb'} pdb multi\n"
              f"go\nquit\n")
    cp.run_script(script, outdir, f"framepdbs_{name}")
    raw = sorted(outdir.glob("f.pdb.*"),
                 key=lambda p: int(p.suffix.lstrip(".") or 0))
    for k, f in enumerate(raw, 1):
        f.rename(outdir / f"frame_{k:05d}.pdb")
    return outdir


def residues_within(coords: np.ndarray, res_index: np.ndarray, point: np.ndarray,
                    cutoff: float) -> list[int]:
    """Residuos con algun atomo a menos de `cutoff` de un punto."""
    d2 = np.sum((coords - point) ** 2, axis=1)
    return sorted(set(res_index[d2 <= cutoff * cutoff].tolist()))


def cluster_points(points: np.ndarray, eps: float, min_pts: int = 3):
    """
    Agrupa puntos en cavidades por densidad (DBSCAN si esta sklearn, si no una
    union-find sobre el grafo de vecinos a distancia eps, que da el mismo
    resultado para min_pts = 1 y es suficiente aqui).
    """
    if points.shape[0] == 0:
        return np.array([], dtype=int)
    try:
        from sklearn.cluster import DBSCAN
        return DBSCAN(eps=eps, min_samples=min_pts).fit_predict(points)
    except ImportError:
        pass
    from scipy.spatial import cKDTree
    tree = cKDTree(points)
    pairs = tree.query_pairs(eps, output_type="ndarray")
    parent = np.arange(points.shape[0])

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i, j in pairs:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj
    roots = np.array([find(i) for i in range(points.shape[0])])
    labels = np.unique(roots, return_inverse=True)[1]
    # descartar grupos por debajo de min_pts, como hace DBSCAN
    counts = np.bincount(labels)
    small = np.isin(labels, np.flatnonzero(counts < min_pts))
    labels[small] = -1
    return labels
