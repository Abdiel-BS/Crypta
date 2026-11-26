"""
Lectura de topologias prmtop y trayectorias NetCDF de Amber, sin dependencias
mas alla de numpy y scipy.

Por que no se usa pytraj para esto: pytraj enlaza contra la libreria de cpptraj
y en algunas combinaciones de version con numpy 2.x aborta el proceso entero con
`double free or corruption` al cargar una trayectoria. Un fallo asi no se puede
capturar desde Python -mata el interprete-, y en un pipeline largo eso significa
perder todo el trabajo hecho. Leer los dos formatos a mano son doscientas lineas
y elimina el problema, ademas de quitar una dependencia binaria a la hora de
llevar esto a otra maquina.

cpptraj se sigue usando para TODO lo que sabe hacer mejor que nosotros
(autoimage, alineamientos, SASA, clustering, PCA); aqui solo se leen coordenadas
crudas para los detectores de cavidades, que necesitan las posiciones en memoria.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# numero atomico -> simbolo, para los elementos que aparecen en biomoleculas
_Z2SYM = {1: "H", 6: "C", 7: "N", 8: "O", 9: "F", 11: "NA", 12: "MG", 15: "P",
          16: "S", 17: "CL", 19: "K", 20: "CA", 25: "MN", 26: "FE", 30: "ZN",
          35: "BR", 53: "I", 0: "EP"}


@dataclass
class Topology:
    """Lo minimo de un prmtop que necesitan los detectores."""
    path: Path
    n_atoms: int
    atom_names: np.ndarray          # (n_atoms,)
    elements: np.ndarray            # (n_atoms,) simbolo quimico
    res_index: np.ndarray           # (n_atoms,) numero de residuo, 1-indexado
    res_names: dict[int, str]       # numero de residuo -> nombre
    charges: np.ndarray | None = None
    masses: np.ndarray | None = None

    @property
    def n_residues(self) -> int:
        return len(self.res_names)

    def residue_list(self) -> list[tuple[int, str]]:
        return sorted(self.res_names.items())

    def mask_heavy(self) -> np.ndarray:
        return self.elements != "H"

    def select_residues(self, residues) -> np.ndarray:
        want = set(int(r) for r in residues)
        return np.isin(self.res_index, list(want))


def _read_flag_block(lines: list[str], flag: str):
    """Devuelve (formato, lista de tokens) de un %FLAG del prmtop."""
    try:
        i = next(k for k, l in enumerate(lines) if l.startswith("%FLAG") and
                 l.split()[1] == flag)
    except StopIteration:
        return None, []
    fmt = ""
    j = i + 1
    while j < len(lines) and lines[j].startswith("%"):
        if lines[j].startswith("%FORMAT"):
            fmt = lines[j]
        j += 1
    toks: list[str] = []
    # los campos son de ancho fijo, pero en la practica todos los prmtop que
    # escribe tleap/parmed separan con espacios los campos numericos. Para los
    # de texto (nombres de atomo, 20a4) hay que trocear por ancho, porque un
    # nombre puede contener espacios y dos nombres pueden ir pegados.
    m = re.search(r"%FORMAT\((\d+)([aAiIeEfF])([\d.]*)\)", fmt)
    width = None
    if m and m.group(2).lower() == "a":
        width = int(float(m.group(3) or 4))
    while j < len(lines) and not lines[j].startswith("%"):
        line = lines[j].rstrip("\n")
        if width:
            toks += [line[k:k + width] for k in range(0, len(line.rstrip()), width)]
        else:
            toks += line.split()
        j += 1
    return fmt, toks


def read_prmtop(path: str | Path) -> Topology:
    """Lee los bloques del prmtop que hacen falta. No interpreta parametros."""
    p = Path(path)
    lines = p.read_text(errors="replace").split("\n")

    _, names = _read_flag_block(lines, "ATOM_NAME")
    _, res_labels = _read_flag_block(lines, "RESIDUE_LABEL")
    _, res_ptr = _read_flag_block(lines, "RESIDUE_POINTER")
    _, znum = _read_flag_block(lines, "ATOMIC_NUMBER")
    _, chg = _read_flag_block(lines, "CHARGE")
    _, mass = _read_flag_block(lines, "MASS")

    atom_names = np.array([s.strip() for s in names])
    n = atom_names.size
    if n == 0:
        raise ValueError(f"{p}: no pude leer ATOM_NAME; no parece un prmtop de Amber")

    res_labels = [s.strip() for s in res_labels]
    ptr = np.array([int(x) for x in res_ptr], dtype=int)     # 1-indexado
    res_index = np.zeros(n, dtype=int)
    for k, start in enumerate(ptr):
        end = ptr[k + 1] - 1 if k + 1 < ptr.size else n
        res_index[start - 1:end] = k + 1
    res_names = {k + 1: res_labels[k] for k in range(len(res_labels))}

    if znum:
        elements = np.array([_Z2SYM.get(int(z), "C") for z in znum])
    else:
        # sin ATOMIC_NUMBER se deduce del nombre: primera letra alfabetica, con
        # las excepciones habituales de nombres de dos letras
        el = []
        for a in atom_names:
            s = a.lstrip("0123456789")
            two = s[:2].upper()
            el.append(two if two in ("CL", "BR", "NA", "MG", "ZN", "FE", "MN", "CA")
                      else (s[:1].upper() or "C"))
        elements = np.array(el)

    return Topology(
        path=p, n_atoms=n, atom_names=atom_names, elements=elements,
        res_index=res_index, res_names=res_names,
        charges=np.array([float(x) for x in chg]) if chg else None,
        masses=np.array([float(x) for x in mass]) if mass else None,
    )


def read_netcdf(path: str | Path, frames: slice | np.ndarray | None = None
                ) -> tuple[np.ndarray, np.ndarray | None]:
    """
    Lee coordenadas de una trayectoria NetCDF de Amber.

    Devuelve (coords[n_frames, n_atoms, 3], tiempo[n_frames] o None). Las
    coordenadas se copian a float64 porque el fichero las guarda como float32
    big-endian y trabajar sobre la vista mapeada da problemas de alineamiento en
    algunas operaciones de numpy.
    """
    from scipy.io import netcdf_file
    with netcdf_file(str(path), "r", mmap=False) as f:
        if "coordinates" not in f.variables:
            raise ValueError(f"{path}: no tiene variable 'coordinates'; "
                             f"no es una trayectoria NetCDF de Amber")
        c = f.variables["coordinates"]
        xyz = np.asarray(c[:], dtype=np.float64)
        t = None
        if "time" in f.variables:
            t = np.asarray(f.variables["time"][:], dtype=np.float64)
    if frames is not None:
        xyz = xyz[frames]
        if t is not None:
            t = t[frames]
    return xyz, t


def n_frames_netcdf(path: str | Path) -> int:
    from scipy.io import netcdf_file
    with netcdf_file(str(path), "r", mmap=False) as f:
        return int(f.variables["coordinates"].shape[0])


def load(top: str | Path, traj: str | Path, frames=None):
    """
    Carga topologia y coordenadas juntas, comprobando que casan.

    El error de "el .nc tiene N atomos y la topologia M" es el fallo mas comun
    al trabajar con trayectorias recortadas, asi que se detecta aqui con un
    mensaje que dice exactamente que no cuadra.
    """
    t = read_prmtop(top)
    xyz, time = read_netcdf(traj, frames)
    if xyz.shape[1] != t.n_atoms:
        raise ValueError(
            f"la trayectoria {Path(traj).name} tiene {xyz.shape[1]} atomos y la "
            f"topologia {Path(top).name} tiene {t.n_atoms}.\n"
            f"  Casi siempre significa que la trayectoria esta recortada (strip) y "
            f"se esta leyendo con la topologia sin recortar. Usa la topologia que "
            f"escribe `strip ... outprefix`.")
    return t, xyz, time


def write_pdb(top: Topology, xyz: np.ndarray, path: str | Path,
              subset: np.ndarray | None = None, model: int = 1):
    """PDB minimo de un frame. Suficiente para fpocket y para inspeccion visual."""
    idx = np.arange(top.n_atoms) if subset is None else np.flatnonzero(subset)
    lines = [f"MODEL     {model:4d}"]
    for serial, a in enumerate(idx, 1):
        x, y, z = xyz[a]
        nm = top.atom_names[a]
        name = f" {nm:<3s}" if len(nm) < 4 else nm[:4]
        lines.append(
            f"ATOM  {serial:5d} {name}{top.res_names.get(int(top.res_index[a]), 'UNK'):>4s} A"
            f"{int(top.res_index[a]):4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          "
            f"{top.elements[a]:>2s}")
    lines += ["ENDMDL", "END", ""]
    Path(path).write_text("\n".join(lines), encoding="utf-8")
    return Path(path)
