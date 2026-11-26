"""
Orquestador de los detectores: prepara las submuestras, lanza cada metodo y
recoge los resultados en una estructura comun.

Detalle de diseno que condiciona todo: los detectores reciben SOLO la proteina,
sin ligando ni metal, salvo que el config diga lo contrario. Es deliberado:

  - Con el ligando dentro, su sitio no se detecta como cavidad (esta ocupado) y
    se pierde el control positivo mas util que existe, que es comprobar que el
    detector encuentra el sitio de union conocido.
  - El objetivo es encontrar sitios DRUGABLES, o sea huecos que una molecula
    podria ocupar; el ligando actual no debe tapar la busqueda.
  - El sitio del nucleotido aparecera entonces como una cavidad grande y
    persistente. No es un falso positivo: es la validacion de que los umbrales
    estan bien puestos. Por eso el config trae `nucleotide_site` como target_set.
"""
from __future__ import annotations

import os
import shutil
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from ..interactive import ProgressReporter
from ..util import (Cpptraj, Findings, Log, Timer, ToolError, ensure_dir,
                    human_time, run, which, write_json)
from .base import (Cavity, DetectionResult, FrameSampler, write_reference_pdb,
                   write_subset_traj)


# --------------------------------------------------------------------------- #
#  lectura de coordenadas
# --------------------------------------------------------------------------- #

def load_frames(top: Path, traj: Path, mask: str = "*"):
    """
    Devuelve (coords[n_frames, n_atoms, 3], elements, res_index, res_names).

    Lee el prmtop y el NetCDF directamente (modulo mdcryptic.traj) en vez de
    usar pytraj. La razon esta documentada en ese modulo: pytraj puede abortar
    el proceso entero con un fallo nativo, que no se puede capturar desde
    Python y tiraria por tierra todo el trabajo hecho hasta ese punto.

    La trayectoria que llega aqui ya viene recortada a la seleccion por cpptraj,
    con su topologia correspondiente, asi que `mask` solo se admite como "*".
    """
    from ..traj import load as _load
    if mask not in ("*", "", None):
        raise ValueError(
            f"load_frames espera una trayectoria ya recortada y mask='*', pero "
            f"recibio mask={mask!r}. El recorte lo hace cpptraj en "
            f"write_subset_traj, que devuelve la topologia recortada junto con "
            f"la trayectoria.")
    t, xyz, _ = _load(top, traj)
    return xyz, t.elements, t.res_index, t.res_names


# --------------------------------------------------------------------------- #
#  detectores implementados en el propio paquete
# --------------------------------------------------------------------------- #

def _worker_grid(args):
    from .grid import detect_frame, vdw_radii
    i, xyz, elements, res_index, params = args
    radii = vdw_radii(elements)
    return i, detect_frame(np.asarray(xyz), radii, np.asarray(res_index), **params)


def _worker_voronoi(args):
    from .voronoi import detect_frame
    from .grid import vdw_radii
    i, xyz, elements, res_index, params = args
    radii = vdw_radii(elements)
    return i, detect_frame(np.asarray(xyz), radii, np.asarray(res_index), **params)


def run_internal_detector(method: str, coords, elements, res_index, params,
                          n_procs: int, arm: str, log: Log,
                          frame_indices: np.ndarray) -> DetectionResult:
    worker = {"grid": _worker_grid, "voronoi": _worker_voronoi}[method]
    tasks = [(i, coords[i], elements, res_index, params) for i in range(coords.shape[0])]
    cavities: list[Cavity] = []
    # 'fork' explicito: desde Python 3.14 el metodo por defecto en Linux pasa a
    # ser forkserver, que reimporta __main__ en cada proceso hijo. Eso rompe si
    # el driver se invoca de una forma en la que __main__ no es un fichero
    # importable, y ademas obliga a reenviar por pickle todo lo que ya esta en
    # memoria. Con fork los hijos heredan las coordenadas sin copiarlas.
    import multiprocessing as _mp
    try:
        ctx = _mp.get_context("fork")
    except ValueError:
        ctx = _mp.get_context()
    with ProgressReporter(len(tasks), f"{method}:{arm}") as prog:
        if n_procs > 1 and len(tasks) > 4:
            with ProcessPoolExecutor(max_workers=n_procs, mp_context=ctx) as ex:
                futs = [ex.submit(worker, t) for t in tasks]
                for fut in as_completed(futs):
                    i, cavs = fut.result()
                    for c in cavs:
                        cavities.append(Cavity(method=method, arm=arm, frame=i, **c))
                    prog.update()
        else:
            for t in tasks:
                i, cavs = worker(t)
                for c in cavs:
                    cavities.append(Cavity(method=method, arm=arm, frame=i, **c))
                prog.update()
    return DetectionResult(method=method, arm=arm, n_frames=coords.shape[0],
                           frame_indices=frame_indices, cavities=cavities,
                           meta={"params": params})


# --------------------------------------------------------------------------- #
#  mdpocket
# --------------------------------------------------------------------------- #

def run_mdpocket(binary: str, top_pdb: Path, traj: Path, workdir: Path, arm: str,
                 n_frames: int, frame_indices: np.ndarray, params: dict,
                 coords0: np.ndarray, res_index: np.ndarray,
                 log: Log, timeout: float = 14400,
                 pdb_dir: Path | None = None) -> DetectionResult:
    """
    Ejecuta mdpocket en modo exploracion sobre el ensemble.

    Se le pasa una LISTA DE PDB y no la trayectoria NetCDF, aunque mdpocket
    declare soportar netcdf: con este sistema su lector de netcdf aborta
    (`malloc(): corrupted top size` sin caja, violacion de segmento con caja) y
    deja los .dx vacios de cero bytes, o sea que falla de una forma que podria
    pasar por exito si solo se comprobara la existencia del fichero. El modo
    --pdb_list termina con codigo 0 y escribe los mapas completos. Cuesta un
    rodeo por disco que, para los pocos miles de frames que se muestrean, es
    despreciable frente a lo que tarda el propio detector.

    mdpocket no devuelve cavidades por frame: devuelve dos mapas de densidad en
    formato OpenDX sobre una rejilla comun a todo el ensemble.

      mdpout_freq.dx   frecuencia: en que fraccion de los frames hay cavidad en
                       cada punto. ESTA es la magnitud que define un bolsillo
                       criptico: un sitio que existe parte del tiempo.
      mdpout_dens.dx   densidad media de alpha-spheres.

    Se binariza el mapa de frecuencia al isovalor del config y se agrupan los
    puntos conexos: cada grupo es un sitio y su frecuencia media es su
    persistencia. La 'frame' de las cavidades resultantes se marca con -1 porque
    son propiedades del ensemble, no de un frame concreto.
    """
    workdir = ensure_dir(workdir)
    pdb_dir = pdb_dir or (workdir / "frames")
    files = sorted(Path(pdb_dir).glob("*.pdb"))
    if not files:
        raise ToolError(["mdpocket"], 1, "",
                        f"no hay PDB de entrada en {pdb_dir}")
    # RUTAS RELATIVAS, no absolutas. fpocket 4.x guarda cada nombre de fichero
    # en un buffer de tamano fijo y no comprueba la longitud: con rutas de mas
    # de ~100 caracteres corrompe el heap y aborta con
    # `malloc(): corrupted top size`, dejando los .dx en cero bytes. Con la
    # lista escrita en rutas relativas al directorio de trabajo, la longitud no
    # depende de lo profundo que este el proyecto en el sistema de ficheros.
    listf = workdir / "pdb_list.txt"
    rel = []
    for f in files:
        try:
            rel.append(str(f.resolve().relative_to(workdir.resolve())))
        except ValueError:
            rel.append(str(f))
    listf.write_text("\n".join(rel) + "\n", encoding="utf-8")
    longest = max((len(x) for x in rel), default=0)
    if longest > 90:
        log.warn(f"las rutas de los PDB miden hasta {longest} caracteres; fpocket "
                 f"puede desbordar su buffer por encima de ~100")

    cmd = [binary, "--pdb_list", "pdb_list.txt", "-o", "mdpout",
           "-m", str(params.get("min_alpha_sphere_radius", 3.0)),
           "-M", str(params.get("max_alpha_sphere_radius", 6.0))]
    log.detail(" ".join(cmd) + f"   (cwd={workdir}, {len(files)} PDB)")
    with Timer() as t:
        p = run(cmd, cwd=workdir, check=False, timeout=timeout)
    (workdir / "mdpocket_stdout.txt").write_text(p.stdout + p.stderr, encoding="utf-8")

    dx = _find_dx(workdir, "freq")
    # mdpocket puede caer al liberar memoria DESPUES de escribir los mapas. Se
    # acepta el resultado si el mapa existe y no esta vacio, y se deja constancia.
    if not dx or dx.stat().st_size == 0:
        raise ToolError(cmd, p.returncode or 1, p.stdout,
                        (p.stderr or "") + "\nmdpocket no dejo un mapa de frecuencia "
                                           "utilizable (mdpout_freq.dx ausente o vacio)")
    log.ok(f"mdpocket ({arm}) termino en {t}"
           + (f"  [codigo de salida {p.returncode}, pero los mapas estan completos]"
              if p.returncode != 0 else ""))

    iso = float(params.get("density_isovalue", 0.5))
    cavities: list[Cavity] = []
    pts, vals, spacing = read_dx(dx)
    grid_info = {"dx_file": str(dx), "isovalue": iso, "spacing": spacing,
                 "n_grid_points": int(vals.size),
                 "n_points_above_iso": int((vals >= iso).sum()),
                 "volume_above_iso_A3": float((vals >= iso).sum() * spacing ** 3),
                 "exit_code": p.returncode, "n_pdb": len(files)}
    sel = vals >= iso
    if sel.any():
        from .base import cluster_points
        from scipy.spatial import cKDTree
        p_sel, v_sel = pts[sel], vals[sel]
        labels = cluster_points(p_sel, eps=spacing * 1.8, min_pts=3)
        tree = cKDTree(coords0)
        voxel = spacing ** 3
        for lab in sorted(set(labels.tolist())):
            if lab < 0:
                continue
            m = labels == lab
            q, w = p_sel[m], v_sel[m]
            vol = float(q.shape[0] * voxel)
            if vol < 20.0:
                continue
            idx = tree.query_ball_point(q, 5.0)
            lining = sorted({int(res_index[a]) for lst in idx for a in lst})
            cavities.append(Cavity(
                method="mdpocket", arm=arm, frame=-1,
                center=tuple(float(x) for x in q.mean(axis=0)),
                volume=vol, lining=lining, score=float(w.mean()),
                extra={"mean_frequency": float(w.mean()),
                       "max_frequency": float(w.max()),
                       "n_voxels": int(q.shape[0]), "isovalue": iso,
                       "note": "propiedad del ensemble, no de un frame"}))
    return DetectionResult(method="mdpocket", arm=arm, n_frames=n_frames,
                           frame_indices=frame_indices, cavities=cavities,
                           grid=grid_info,
                           meta={"params": params, "workdir": str(workdir),
                                 "wall_seconds": t.elapsed})


def _find_dx(d: Path, kind: str) -> Path | None:
    cands = sorted(d.glob(f"*{kind}*.dx"))
    return cands[0] if cands else None


def read_dx(path: Path):
    """Lee un fichero OpenDX de rejilla regular. Devuelve (puntos, valores, paso)."""
    txt = Path(path).read_text(errors="replace").split("\n")
    shape = origin = None
    deltas = []
    data: list[float] = []
    for line in txt:
        s = line.strip()
        if s.startswith("object") and "gridpositions" in s:
            shape = tuple(int(x) for x in s.split()[-3:])
        elif s.startswith("origin"):
            origin = np.array([float(x) for x in s.split()[1:4]])
        elif s.startswith("delta"):
            deltas.append([float(x) for x in s.split()[1:4]])
        elif s and not s.startswith(("object", "attribute", "component", "#")):
            for tok in s.split():
                try:
                    data.append(float(tok))
                except ValueError:
                    pass
    if shape is None or origin is None or len(deltas) < 3:
        return np.zeros((0, 3)), np.zeros(0), 1.0
    d = np.array(deltas[:3])
    vals = np.asarray(data[:int(np.prod(shape))], dtype=float)
    nx, ny, nz = shape
    ii, jj, kk = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    pts = (origin
           + ii.ravel()[:, None] * d[0]
           + jj.ravel()[:, None] * d[1]
           + kk.ravel()[:, None] * d[2])
    spacing = float(np.linalg.norm(d[0]))
    return pts, vals, spacing


# --------------------------------------------------------------------------- #
#  PocketMiner
# --------------------------------------------------------------------------- #

_PM_SCRIPT = r'''
"""
Ejecuta PocketMiner sobre una lista de PDB de un frame cada uno.
Se lanza en el entorno de conda de PocketMiner, que tiene TensorFlow; por eso va
como script aparte y no como import.
"""
import sys, os, glob
import numpy as np

repo, pdb_dir, ckpt, out_npy = sys.argv[1:5]
batch = int(sys.argv[5]) if len(sys.argv) > 5 else 40
sys.path.insert(0, os.path.join(repo, "src"))

import mdtraj as md
from models import MQAModel

# Dos layouts de repositorio, misma red:
#   clasico (Mickdub/gvp rama pocket_pred): validate_performance_on_xtals, y
#       predict_on_xtals recibe el checkpoint y lo carga el solo.
#   ae-pocketminer (bowman-lab): las mismas funciones viven en xtal_predict,
#       el checkpoint se carga aparte (util.load_checkpoint) y predict_on_xtals
#       recibe el modelo ya cargado.
try:
    from validate_performance_on_xtals import process_strucs, predict_on_xtals
    LEGACY = True
except ImportError:
    from xtal_predict import process_strucs, predict_on_xtals
    from util import load_checkpoint
    LEGACY = False

files = sorted(glob.glob(os.path.join(pdb_dir, "*.pdb")))
if not files:
    raise SystemExit("no hay PDB en " + pdb_dir)

# use_attention=False reproduce el PocketMiner original, que es lo que esperan
# los pesos models/pocketminer.*; los pesos aepocketminer.* llevan atencion.
use_attention = "aepocketminer" in os.path.basename(ckpt).lower()
kwargs = {} if LEGACY else {"use_attention": use_attention}
model = MQAModel(node_features=(8, 50), edge_features=(1, 32),
                 hidden_dim=(16, 100), num_layers=4, dropout=0.1, **kwargs)
if not LEGACY:
    import tensorflow as tf
    load_checkpoint(model, tf.keras.optimizers.Adam(), ckpt)

allp = []
for i in range(0, len(files), batch):
    chunk = [md.load(f) for f in files[i:i + batch]]
    X, S, mask = process_strucs(chunk)
    p = predict_on_xtals(model, ckpt, X, S, mask) if LEGACY \
        else predict_on_xtals(model, X, S, mask)
    allp.append(np.asarray(p))
    print("lote %d/%d" % (i // batch + 1, (len(files) + batch - 1) // batch), flush=True)

np.save(out_npy, np.vstack(allp))
print("OK", len(files), "estructuras")
'''


def run_pocketminer(python_bin: str, repo: str, ckpt: str, workdir: Path,
                    cp: Cpptraj, top: Path, traj: Path, mask: str,
                    frame_indices: np.ndarray, arm: str, params: dict,
                    coords0: np.ndarray, res_index: np.ndarray, res_names: dict,
                    log: Log, timeout: float = 10800) -> DetectionResult:
    """
    Escribe un PDB por frame muestreado, lanza la red en su propio entorno y
    convierte las puntuaciones por residuo en "cavidades".

    PocketMiner no devuelve geometria, devuelve una probabilidad por residuo. Se
    convierte a sitios agrupando los residuos con puntuacion por encima del
    umbral que ademas estan CONTIGUOS EN EL ESPACIO (no en la secuencia): un
    bolsillo lo forman residuos vecinos en 3D, aunque esten lejos en la cadena.
    """
    from .base import write_frame_pdbs
    workdir = ensure_dir(workdir)
    # write_frame_pdbs se encarga del renombrado: cpptraj con `pdb multi` escribe
    # `f.pdb.1`, `f.pdb.2`, ... sin la extension al final, y tanto fpocket como
    # el glob de este script esperan ficheros que terminen en .pdb.
    pdb_dir = write_frame_pdbs(cp, top, traj, ensure_dir(workdir / "frames"),
                               f"pm_{arm}")

    files = sorted(Path(pdb_dir).glob("*.pdb"))
    if not files:
        raise ToolError(["pocketminer"], 1, "",
                        f"no se escribio ningun PDB en {pdb_dir}")
    out_npy = workdir / "residue_scores.npy"
    if not out_npy.is_file():
        runner = workdir / "run_pocketminer.py"
        runner.write_text(_PM_SCRIPT, encoding="utf-8")
        cmd = [python_bin, str(runner), repo, str(pdb_dir), ckpt, str(out_npy), "40"]
        log.detail(" ".join(cmd))
        with Timer() as t:
            # We must strip PYTHONPATH and PYTHONHOME from the environment so that
            # the pocketminer python (3.10) doesn't try to load the parent's (AmberTools26, 3.12) site-packages
            pm_env = os.environ.copy()
            pm_env.pop("PYTHONPATH", None)
            pm_env.pop("PYTHONHOME", None)
            pm_env["CUDA_VISIBLE_DEVICES"] = os.environ.get("CUDA_VISIBLE_DEVICES", "")
            pm_env["TF_CPP_MIN_LOG_LEVEL"] = "3"
            
            import subprocess
            p = subprocess.run(cmd, cwd=str(workdir), env=pm_env, 
                               capture_output=True, text=True, timeout=timeout)
        (workdir / "pocketminer_stdout.txt").write_text(p.stdout + p.stderr,
                                                        encoding="utf-8")
        if p.returncode != 0 or not out_npy.is_file():
            raise ToolError(cmd, p.returncode or 1, p.stdout, p.stderr)
        log.ok(f"PocketMiner ({arm}) termino en {t}")

    scores = np.load(out_npy)
    if scores.ndim == 1:
        scores = scores.reshape(1, -1)
    thr = float(params.get("score_threshold", 0.7))

    # residuos con puntuacion alta -> sitios por contiguidad espacial
    from .base import cluster_points
    cavities: list[Cavity] = []
    uniq_res = np.unique(res_index)
    ca_xyz = {}
    for r in uniq_res:
        sel = coords0[res_index == r]
        ca_xyz[int(r)] = sel.mean(axis=0)
    for fi in range(scores.shape[0]):
        hot = [int(uniq_res[k]) for k in range(min(scores.shape[1], uniq_res.size))
               if scores[fi, k] >= thr]
        if len(hot) < 3:
            continue
        pts = np.array([ca_xyz[r] for r in hot])
        labels = cluster_points(pts, eps=9.0, min_pts=3)
        for lab in sorted(set(labels.tolist())):
            if lab < 0:
                continue
            m = labels == lab
            grp = [hot[i] for i in np.flatnonzero(m)]
            sc = float(np.mean([scores[fi, list(uniq_res).index(r)] for r in grp]))
            cavities.append(Cavity(
                method="pocketminer", arm=arm, frame=fi,
                center=tuple(float(x) for x in pts[m].mean(axis=0)),
                volume=float(len(grp) * 25.0),   # proxy: no mide volumen
                lining=sorted(grp), score=sc,
                extra={"mean_residue_score": sc, "n_hot_residues": len(grp),
                       "threshold": thr,
                       "note": "el volumen es un proxy: la red no mide geometria"}))
    return DetectionResult(method="pocketminer", arm=arm, n_frames=scores.shape[0],
                           frame_indices=frame_indices, cavities=cavities,
                           residue_scores=scores,
                           meta={"params": params, "n_pdb": len(files),
                                 "checkpoint": ckpt})
