"""
Dinamica global: PCA, matriz de correlacion cruzada (DCCM) y clustering.

PCA conjunto
------------
La PCA se hace sobre el conjunto de TODOS los brazos apilados, no sobre cada uno
por separado. La razon es que dos PCA independientes producen dos bases de
vectores distintas, y proyectar un brazo sobre "su" PC1 y el otro sobre "su" PC1
compara dos ejes que no son el mismo: la superposicion resultante no significa
nada. Con una base comun, las proyecciones de los dos brazos viven en el mismo
espacio y la comparacion es legitima.

Se guarda tambien la PCA de cada brazo por separado, pero solo para medir cuanto
se parecen las bases (solapamiento de subespacios): si los modos dominantes de
los dos brazos son casi ortogonales, es que estan explorando movimientos
distintos, y eso es en si un resultado.

DCCM
----
C_ij = <dr_i . dr_j> / sqrt(<dr_i^2><dr_j^2>). Mide si dos residuos se mueven en
fase. Es sensible al alineamiento: sobre trayectorias mal alineadas la rotacion
global genera correlaciones espurias de largo alcance, por eso se calcula sobre
la version ya alineada por RMS.

Clustering
----------
Sirve para dos cosas distintas que conviene no confundir: extraer estructuras
representativas, y medir convergencia. Como medida de convergencia, lo
informativo no es cuantos clusters salen sino COMO se reparten en el tiempo: si
cada cluster ocupa un bloque temporal contiguo y no vuelve a visitarse, la
trayectoria no esta muestreando un equilibrio, esta derivando.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .config import Config
from .util import Cpptraj, Findings, Log, ensure_dir, table, write_json


@dataclass
class PCAResult:
    eigenvalues: np.ndarray
    projections: dict[str, np.ndarray]        # brazo -> (n_frames, n_modes)
    n_modes: int
    mask: str
    modes_file: Path | None = None

    total_variance: float = 0.0     # traza de la covarianza: la varianza TOTAL

    @property
    def explained(self) -> np.ndarray:
        """
        Fraccion de la varianza TOTAL que explica cada modo.

        El denominador es la traza de la matriz de covarianza, no la suma de los
        autovalores calculados: cpptraj diagonaliza solo los primeros `n_modes`,
        asi que dividir por su suma daria porcentajes inflados que suman 100 %
        aunque esos modos capturen la mitad del movimiento.
        """
        tot = self.total_variance or self.eigenvalues.sum()
        return self.eigenvalues / tot if tot else self.eigenvalues


class GlobalDynamics:
    def __init__(self, cfg: Config, findings: Findings, log: Log, cp: Cpptraj):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cp
        self.outdir = ensure_dir(cfg.stage_dir("05_global_dynamics"))
        self.pca: PCAResult | None = None
        self.dccm: dict[str, np.ndarray] = {}

    # ------------------------------------------------------------------ #

    def run_pca(self, armdata: dict) -> PCAResult | None:
        """
        PCA en una base comun, en DOS invocaciones de cpptraj.

        Por que dos y no una: dentro de un mismo script, `run` NO vacia la lista
        de acciones. Un segundo `run` vuelve a ejecutar todo lo anterior, asi que
        encadenar `clear trajin` + `projection` por brazo hace que las
        proyecciones se pisen unas a otras y solo el primer brazo salga bien.
        Ese era el motivo de que la figura de PCA saliera con datos de un unico
        brazo.

        Pasada 1  todos los brazos apilados -> matriz de covarianza ->
                  autovectores, que se guardan en modes.dat.
        Pasada 2  una invocacion por brazo: relee modes.dat y proyecta.

        El alineamiento de las dos pasadas se hace contra la MISMA referencia
        externa que uso el preprocesado, no contra la estructura promedio. Es
        equivalente para la PCA y tiene dos ventajas: la referencia se puede
        releer en una invocacion distinta -la estructura promedio de una mascara
        de Ca sale con 168 atomos y no casa con la topologia del soluto-, y el
        marco de referencia es el mismo que el del resto del analisis.
        """
        c = self.cfg
        mask = c["global_dynamics"]["pca_mask"]
        n_modes = int(c["global_dynamics"]["n_modes"])
        cov_stride = max(1, int(c["global_dynamics"].get("covariance_stride", 1)))
        keys = list(armdata)
        if not keys:
            return None
        ad0 = armdata[keys[0]]
        ref = c.get("preprocess", "reference")
        refparm = c.topologies[c.arms[keys[0]].topology]
        modes = self.outdir / "pca_modes.dat"

        def ref_block() -> list[str]:
            if not ref:
                return []
            return [f"parm {refparm} [refparm]",
                    f"reference {ref} parm [refparm] [ref]"]

        fit = f"rms ref [ref] {mask} mass" if ref else f"rms first {mask} mass"

        # ---------------- pasada 1: la base ------------------------------
        L = ["# --- PCA, pasada 1: base comun a todos los brazos ---------------",
             "# Todos los brazos se apilan en una sola matriz de covarianza, de",
             "# modo que las proyecciones se hacen sobre la MISMA base de modos y",
             "# son comparables. Dos PCA independientes no lo serian: cada una",
             "# definiria su propio PC1 y superponerlas no significaria nada.",
             f"parm {ad0.solute_top}"] + ref_block()
        for k in keys:
            ad = armdata[k]
            L.append(f"trajin {ad.solute_traj} {ad.discard_frames + 1} last "
                     f"{cov_stride}   # brazo {k}")
        L += ["", fit,
              f"matrix covar name COV {mask} "
              f"out {self.outdir / 'pca_covariance.dat'}",
              "run", "",
              f"runanalysis diagmatrix COV vecs {n_modes} name EVECS "
              f"out {self.outdir / 'pca_eigenvalues.dat'} "
              f"nmwiz nmwizvecs {n_modes} "
              f"nmwizfile {self.outdir / 'pca_modes.nmd'} nmwizmask {mask}",
              f"writedata {modes} EVECS",
              "quit", ""]
        try:
            self.cp.run_script("\n".join(L), self.outdir, "pca_basis")
        except Exception as e:                                   # noqa: BLE001
            self.f.warn("DYN-00", "la PCA conjunta fallo al construir la base",
                        detail=str(e)[:600])
            return None
        if not modes.is_file():
            self.f.warn("DYN-00", "la PCA no dejo el fichero de autovectores",
                        evidence={"esperado": str(modes)})
            return None

        # ---------------- pasada 2: una proyeccion por brazo --------------
        proj = {}
        for k in keys:
            ad = armdata[k]
            out = self.outdir / f"pca_proj_{k}.dat"
            P = [f"# --- PCA, pasada 2: proyeccion del brazo '{k}' --------------",
                 f"readdata {modes} name EVECS",
                 f"parm {ad.solute_top}"] + ref_block() + [
                 f"trajin {ad.solute_traj} {ad.discard_frames + 1} last 1",
                 fit,
                 f"projection PJ_{k} evecs EVECS {mask} beg 1 end {n_modes} "
                 f"out {out}",
                 "go", "quit", ""]
            try:
                self.cp.run_script("\n".join(P), self.outdir, f"pca_proj_{k}")
            except Exception as e:                               # noqa: BLE001
                self.f.warn("DYN-06", f"la proyeccion de PCA del brazo '{k}' fallo",
                            detail=str(e)[:400])
                continue
            if out.is_file():
                try:
                    a = np.loadtxt(out, comments="#")
                    proj[k] = a[:, 1:] if a.ndim == 2 else a.reshape(-1, 1)
                except (OSError, ValueError):
                    pass

        missing = [k for k in keys if k not in proj]
        if missing:
            self.f.warn(
                "DYN-07", f"faltan las proyecciones de PCA de: {', '.join(missing)}",
                detail=("Sin proyeccion, ese brazo no aparece en la figura de PCA ni "
                        "en las metricas de convergencia que dependen de ella."),
                evidence={"brazos con proyeccion": ", ".join(proj) or "ninguno"})
        for k, v in proj.items():
            n_exp = armdata[k].n_valid
            if abs(v.shape[0] - n_exp) > 1:
                self.f.warn(
                    "DYN-08", f"la proyeccion del brazo '{k}' tiene {v.shape[0]} filas "
                              f"y la ventana valida {n_exp} frames",
                    detail=("Un desajuste aqui desplaza el eje de tiempo de la figura de "
                            "PCA y de las metricas de convergencia."),
                    evidence={"filas de proyeccion": v.shape[0],
                              "frames validos": n_exp})

        ev = self._load_eigenvalues()
        self.pca = PCAResult(ev, proj, n_modes, mask, self.outdir / "pca_modes.nmd",
                             total_variance=self._covariance_trace())
        self._check_pca()
        return self.pca

    def _load_eigenvalues(self) -> np.ndarray:
        """
        Autovalores del fichero de modos que escribe `diagmatrix`.

        El formato de Amber no es una tabla de dos columnas: es una cabecera, las
        coordenadas promedio, y despues, por cada modo, una linea `****`, una
        linea con `<indice> <autovalor>` y el autovector. Se leen las lineas que
        siguen a cada marcador.
        """
        p = self.outdir / "pca_eigenvalues.dat"
        if not p.is_file():
            return np.array([])
        vals: list[float] = []
        lines = p.read_text(errors="replace").split("\n")
        for i, ln in enumerate(lines):
            if ln.strip().startswith("****") and i + 1 < len(lines):
                parts = lines[i + 1].split()
                if len(parts) >= 2:
                    try:
                        vals.append(float(parts[1]))
                    except ValueError:
                        pass
        if vals:
            return np.asarray(vals, dtype=float)
        # respaldo: tabla de dos columnas
        try:
            a = np.loadtxt(p, comments="#")
            return a[:, 1] if a.ndim == 2 else a
        except (OSError, ValueError):
            return np.array([])

    def _covariance_trace(self) -> float:
        """
        Traza de la matriz de covarianza = varianza total del sistema.

        Es el denominador correcto del porcentaje de varianza explicada. Se lee
        del fichero completo que escribe `matrix covar out`; si no esta, se
        devuelve 0 y `PCAResult.explained` cae a la suma de los autovalores
        calculados, avisando de ello en el pie de la figura.
        """
        p = self.outdir / "pca_covariance.dat"
        if not p.is_file():
            return 0.0
        try:
            rows = [ln.split() for ln in p.read_text(errors="replace").split("\n")
                    if ln.strip() and not ln.lstrip().startswith("#")]
            n = len(rows)
            tr = 0.0
            for i, r in enumerate(rows):
                if i < len(r):
                    tr += float(r[i])
            return tr if n else 0.0
        except (OSError, ValueError, IndexError):
            return 0.0

    def _check_pca(self):
        if self.pca is None or not self.pca.eigenvalues.size:
            return
        exp = self.pca.explained
        cum2 = float(exp[:2].sum()) if exp.size >= 2 else float(exp.sum())
        self.f.info(
            "DYN-01", f"PCA conjunta: PC1+PC2 explican el {100 * cum2:.1f}% de la varianza",
            detail=("Fraccion de la fluctuacion total que capturan los dos primeros modos. "
                    "Si es baja, el movimiento no se resume en un plano y las figuras de "
                    "PC1 frente a PC2 solo muestran una sombra del espacio conformacional."),
            evidence={f"PC{i + 1} [%]": round(100 * float(v), 1)
                      for i, v in enumerate(exp[:5])} |
                     {"mascara": self.pca.mask, "modos": self.pca.n_modes})
        if cum2 < 0.35:
            self.f.warn(
                "DYN-02", f"los dos primeros modos solo capturan el {100 * cum2:.0f}% "
                          f"de la varianza",
                detail=("El movimiento esta muy repartido entre modos. Cualquier mapa de "
                        "energia libre proyectado sobre PC1-PC2 esta integrando sobre "
                        "muchas direcciones relevantes, asi que dos estados que aparezcan "
                        "juntos en el plano pueden no serlo en realidad."),
                evidence={"PC1+PC2 [%]": round(100 * cum2, 1)})

        # solapamiento de las regiones exploradas por cada brazo en PC1-PC2
        if len(self.pca.projections) >= 2:
            ks = list(self.pca.projections)
            for a, b in zip(ks, ks[1:]):
                pa, pb = self.pca.projections[a][:, :2], self.pca.projections[b][:, :2]
                ov = _region_overlap_2d(pa, pb)
                self.f.info(
                    "DYN-03", f"solapamiento del espacio explorado por '{a}' y '{b}' "
                              f"en PC1-PC2: {100 * ov:.0f}%",
                    detail=("Fraccion de celdas del plano PC1-PC2 visitadas por ambos "
                            "brazos, respecto a la union de lo visitado. Un solapamiento "
                            "bajo significa que exploran regiones distintas: puede ser el "
                            "efecto buscado de la aceleracion, o simplemente que uno de los "
                            "dos deriva a otro sitio."),
                    evidence={"solapamiento (Jaccard de celdas) [%]": round(100 * ov, 1),
                              f"celdas solo en '{a}' [%]": round(
                                  100 * _only_frac(pa, pb), 1),
                              f"celdas solo en '{b}' [%]": round(
                                  100 * _only_frac(pb, pa), 1)})

    # ------------------------------------------------------------------ #

    def run_dccm(self, armdata: dict) -> dict[str, np.ndarray]:
        mask = self.cfg["global_dynamics"]["dccm_mask"]
        for key, ad in armdata.items():
            out = self.outdir / f"dccm_{key}.dat"
            L = [f"# --- DCCM, brazo '{key}' -------------------------------------",
                 f"parm {ad.solute_top} [top]",
                 f"trajin {ad.solute_traj} {ad.discard_frames + 1} last 1",
                 f"rms first {mask} mass",
                 f"matrix correl name C_{key} {mask} out {out}",
                 "go", "quit", ""]
            try:
                self.cp.run_script("\n".join(L), self.outdir, f"dccm_{key}")
            except Exception as e:                               # noqa: BLE001
                self.f.warn("DYN-04", f"brazo '{key}': el DCCM fallo", detail=str(e)[:400])
                continue
            if out.is_file():
                try:
                    m = np.loadtxt(out, comments="#")
                    n = int(round(np.sqrt(m.size)))
                    self.dccm[key] = m.reshape(n, n) if m.ndim == 1 else m
                    np.save(self.outdir / f"dccm_{key}.npy", self.dccm[key])
                except (OSError, ValueError):
                    pass
        self._check_dccm()
        return self.dccm

    def _check_dccm(self):
        for key, m in self.dccm.items():
            off = m[~np.eye(m.shape[0], dtype=bool)]
            self.f.info(
                "DYN-05", f"brazo '{key}': DCCM calculado ({m.shape[0]} residuos)",
                evidence={"correlacion media fuera de la diagonal": round(float(off.mean()), 4),
                          "fraccion |C| > 0.5 [%]": round(100 * float(np.mean(np.abs(off) > 0.5)), 2),
                          "correlacion minima": round(float(off.min()), 3)})

    # ------------------------------------------------------------------ #

    def group_correlations(self, target_sets: dict) -> dict:
        """
        Correlacion media dentro de cada target_set y entre pares de ellos.

        Es la version cuantitativa de "este grupo se mueve como un bloque":
        correlacion interna alta y correlacion cruzada baja con el resto.
        """
        res = {}
        for key, m in self.dccm.items():
            n = m.shape[0]
            per = {}
            for name, spec in (target_sets or {}).items():
                idx = np.array([r - 1 for r in spec.get("residues", [])
                                if 1 <= r <= n], dtype=int)
                if idx.size < 2:
                    continue
                sub = m[np.ix_(idx, idx)]
                internal = sub[~np.eye(idx.size, dtype=bool)]
                other = np.setdiff1d(np.arange(n), idx)
                cross = m[np.ix_(idx, other)] if other.size else np.array([np.nan])
                per[name] = {"n_res": int(idx.size),
                             "corr_interna": float(np.mean(internal)),
                             "corr_cruzada": float(np.nanmean(cross))}
            res[key] = per
        if res:
            write_json(self.outdir / "group_correlations.json", res)
        return res


def _grid_cells(p: np.ndarray, nbin: int = 30, rng=None) -> set:
    lo = rng[0] if rng else p.min(axis=0)
    hi = rng[1] if rng else p.max(axis=0)
    span = np.where(hi - lo > 0, hi - lo, 1.0)
    idx = np.clip(((p - lo) / span * nbin).astype(int), 0, nbin - 1)
    return set(map(tuple, idx))


def _region_overlap_2d(a: np.ndarray, b: np.ndarray, nbin: int = 30) -> float:
    both = np.vstack([a, b])
    rng = (both.min(axis=0), both.max(axis=0))
    ca, cb = _grid_cells(a, nbin, rng), _grid_cells(b, nbin, rng)
    u = ca | cb
    return len(ca & cb) / len(u) if u else 0.0


def _only_frac(a: np.ndarray, b: np.ndarray, nbin: int = 30) -> float:
    both = np.vstack([a, b])
    rng = (both.min(axis=0), both.max(axis=0))
    ca, cb = _grid_cells(a, nbin, rng), _grid_cells(b, nbin, rng)
    return len(ca - cb) / len(ca) if ca else 0.0


# --------------------------------------------------------------------------- #
#  clustering
# --------------------------------------------------------------------------- #

class Clustering:
    def __init__(self, cfg: Config, findings: Findings, log: Log, cp: Cpptraj):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cp
        self.outdir = ensure_dir(cfg.stage_dir("06_clustering"))
        self.results: dict[str, dict] = {}

    def run(self, armdata: dict) -> dict:
        c = self.cfg["clustering"]
        mask = c["mask"]
        method = c["method"]
        sieve = int(c["sieve"])
        for key, ad in armdata.items():
            d = ensure_dir(self.outdir / key)
            if method == "hieragglo":
                alg = f"hieragglo epsilon {c['epsilon']} averagelinkage"
            elif method == "dbscan":
                alg = f"dbscan epsilon {c['epsilon']} minpoints 25"
            else:
                alg = f"kmeans clusters {c['n_clusters'] or 5}"
            L = [f"# --- clustering, brazo '{key}' ------------------------------",
                 "# sieve N: se construyen los clusters con 1 de cada N frames y",
                 "# despues se asignan TODOS. Reduce la matriz de distancias, que",
                 "# crece con el cuadrado del numero de frames, sin perder la serie",
                 "# temporal completa de pertenencia.",
                 f"parm {ad.solute_top} [top]",
                 f"trajin {ad.solute_traj} {ad.discard_frames + 1} last 1",
                 f"rms first {mask} mass",
                 f"cluster C {alg} rms {mask} sieve {sieve} random "
                 f"out {d / 'cnumvtime.dat'} "
                 f"summary {d / 'summary.dat'} "
                 f"info {d / 'info.dat'} "
                 f"cpopvtime {d / 'popvtime.dat'} normframe "
                 f"repout {d / 'rep'} repfmt pdb "
                 f"singlerepout {d / 'singlerep.nc'} singlerepfmt netcdf",
                 "go", "quit", ""]
            try:
                self.cp.run_script("\n".join(L), d, f"cluster_{key}")
            except Exception as e:                               # noqa: BLE001
                self.f.warn("CLU-00", f"brazo '{key}': el clustering fallo",
                            detail=str(e)[:500])
                continue
            self.results[key] = self._analyse(key, ad, d)
        if self.results:
            write_json(self.outdir / "clustering_summary.json", self.results)
        return self.results

    def _analyse(self, key, ad, d: Path) -> dict:
        out = {"dir": str(d)}
        cn = d / "cnumvtime.dat"
        if not cn.is_file():
            return out
        try:
            arr = np.loadtxt(cn, comments="#")
        except (OSError, ValueError):
            return out
        lab = arr[:, 1].astype(int) if arr.ndim == 2 else arr.astype(int)
        uniq, counts = np.unique(lab[lab >= 0], return_counts=True)
        order = np.argsort(-counts)
        uniq, counts = uniq[order], counts[order]
        pop = counts / lab.size
        out["n_clusters"] = int(uniq.size)
        out["populations"] = {int(u): float(p) for u, p in zip(uniq, pop)}
        out["labels_file"] = str(cn)

        # --- reparto temporal: el diagnostico de convergencia --------------
        # Para cada cluster se mide que fraccion del tiempo total abarca entre su
        # primera y su ultima aparicion. Un cluster de equilibrio se visita a lo
        # largo de toda la trayectoria (spread ~ 1); un cluster que es solo un
        # bloque temporal tiene spread pequeno y no vuelve.
        spreads, contig = {}, {}
        n = lab.size
        for u in uniq:
            idx = np.flatnonzero(lab == u)
            spreads[int(u)] = float((idx[-1] - idx[0] + 1) / n)
            contig[int(u)] = float(idx.size / (idx[-1] - idx[0] + 1))
        out["time_spread"] = spreads
        out["contiguity"] = contig

        big = [u for u, p in zip(uniq, pop) if p >= self.cfg["clustering"]["min_cluster_frac"]]
        blocky = [u for u in big if contig[int(u)] > 0.85 and spreads[int(u)] < 0.6]
        ev = {"clusters": int(uniq.size),
              "poblacion del mayor [%]": round(100 * float(pop[0]), 1),
              "clusters con >= 2% de poblacion": len(big)}
        for u in uniq[:5]:
            ev[f"cluster {int(u)}: poblacion / dispersion temporal"] = (
                f"{100 * out['populations'][int(u)]:.1f}% / "
                f"{100 * spreads[int(u)]:.0f}% del tiempo")
        if blocky:
            self.f.warn(
                "CLU-01", f"brazo '{key}': {len(blocky)} cluster(s) son bloques temporales, "
                          f"no estados recurrentes",
                detail=(
                    "Un cluster cuyos frames son casi todos consecutivos y que no se vuelve "
                    "a visitar despues no representa un estado del equilibrio: representa un "
                    "tramo de la trayectoria. Cuando los clusters principales se reparten "
                    "asi, la trayectoria esta derivando por el espacio conformacional en vez "
                    "de muestrear repetidamente un conjunto de estados, y sus poblaciones no "
                    "son probabilidades de equilibrio."),
                evidence=ev | {"clusters en bloque": ", ".join(str(int(u)) for u in blocky)},
                source=str(cn),
                comment="Es el mismo diagnostico que dan el contenido cosenoidal de la PCA "
                        "y la cobertura acumulada.")
        else:
            self.f.info("CLU-02", f"brazo '{key}': {uniq.size} clusters, el mayor con "
                                  f"{100 * pop[0]:.0f}% de la poblacion", evidence=ev)
        return out
