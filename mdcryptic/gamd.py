"""
Control de calidad del boost de GaMD y reponderacion.

Por que hace falta reponderar
-----------------------------
GaMD no muestrea el potencial V(r) sino V(r) + dV(r). La trayectoria resultante
es una distribucion de Boltzmann de OTRO potencial, asi que un histograma crudo
de GaMD no es comparable con un histograma de cMD: las poblaciones estan
sesgadas justo alli donde el boost fue mayor. Reponderar consiste en devolver a
cada frame el peso exp(+beta*dV) que le quita el boost.

El problema del promedio exponencial directo es la varianza: exp(beta*dV) esta
dominado por la cola de dV, asi que unos pocos frames se llevan casi todo el
peso y el resultado es ruido. La solucion estandar (Miao et al. 2014) es
desarrollar el promedio en cumulantes y quedarse en segundo orden:

    <exp(beta*dV)>  ~  exp( beta*<dV> + beta^2*sigma^2/2 )

que solo es valida si la distribucion de dV es aproximadamente gaussiana. Eso
es lo que mide la ANARMONICIDAD gamma: la diferencia entre la entropia de una
gaussiana con la misma varianza y la entropia real de la distribucion.

    gamma = S_gauss - S_real  =  0.5*ln(2*pi*e*sigma^2) - S_real

gamma cerca de 0 significa "la distribucion de dV es practicamente gaussiana, el
cumulante de 2o orden es fiable". gamma grande significa que no lo es, y el PMF
reponderado hereda un error sistematico que ningun aumento de muestreo corrige.
Por eso el umbral de anarmonicidad es un control de calidad y no un detalle.

Que se comprueba, y por que cada cosa
-------------------------------------
  magnitud del boost      un boost de pocos kT no acelera nada apreciable; hay
                          que saberlo ANTES de atribuir a la aceleracion
                          cualquier diferencia con la cMD
  anarmonicidad           condiciona la validez del reweighting
  estacionariedad de dV   si <dV> deriva a lo largo de la produccion, los
                          parametros del boost no estaban fijos de verdad, o la
                          etapa de equilibrado del boost fue insuficiente
  frames con dV = 0       son frames en los que el potencial estaba por encima
                          del umbral E, o sea sin acelerar; su fraccion dice
                          cuanto del tiempo el boost estuvo realmente activo
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .config import Config
from .util import Findings, Log, ensure_dir, table, write_json

KB = 0.0019872041          # kcal/(mol*K)


# --------------------------------------------------------------------------- #
#  estadistica de dV
# --------------------------------------------------------------------------- #

def anharmonicity(x: np.ndarray, bins: int = 100) -> float:
    """
    Anarmonicidad gamma de una distribucion, en nats.

    gamma = S_gauss(sigma) - S_estimada(x), con S_estimada por histograma. Es
    cero para una gaussiana perfecta y crece con cualquier desviacion
    (asimetria, colas, multimodalidad). Se usa como criterio de validez del
    desarrollo en cumulantes de segundo orden.
    """
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if x.size < 10 or x.var() <= 0:
        return float("nan")
    h, edges = np.histogram(x, bins=bins, density=True)
    dx = edges[1] - edges[0]
    p = h[h > 0]
    s_est = -float(np.sum(p * np.log(p)) * dx)
    s_gauss = 0.5 * float(np.log(2.0 * np.pi * np.e * x.var()))
    return s_gauss - s_est


@dataclass
class BoostStats:
    """Estadistica del boost de un brazo GaMD, ya restringida a su ventana valida."""
    arm: str
    n: int
    kT: float
    mean_total: float
    sd_total: float
    mean_dih: float
    sd_dih: float
    mean_sum: float
    sd_sum: float
    max_sum: float
    mean_sum_kT: float
    gamma_total: float
    gamma_dih: float
    gamma_sum: float
    frac_zero: float
    block_means: list[float] = field(default_factory=list)
    block_sds: list[float] = field(default_factory=list)
    drift_frac: float = 0.0

    def as_row(self) -> list:
        return [self.arm, self.n,
                f"{self.mean_total:.3f} ± {self.sd_total:.3f}",
                f"{self.mean_dih:.3f} ± {self.sd_dih:.3f}",
                f"{self.mean_sum:.3f} ± {self.sd_sum:.3f}",
                f"{self.max_sum:.2f}",
                f"{self.mean_sum_kT:.2f}",
                f"{self.gamma_sum:.4f}",
                f"{100 * self.frac_zero:.1f}%",
                f"{100 * self.drift_frac:.1f}%"]


class GamdQC:
    """Estadistica y controles del boost."""

    HEADERS = ["brazo", "n", "dV_total [kcal/mol]", "dV_dih [kcal/mol]",
               "dV_suma [kcal/mol]", "max", "kT", "gamma", "dV=0", "deriva"]

    def __init__(self, cfg: Config, findings: Findings, log: Log):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.stats: dict[str, BoostStats] = {}
        self.outdir = ensure_dir(cfg.stage_dir("04_gamd_qc"))

    def run(self, armdata: dict) -> dict[str, BoostStats]:
        kT = self.cfg.kT
        n_blocks = int(self.cfg["convergence"]["n_blocks"])
        warn_gamma = float(self.cfg["reweight"]["anharmonicity_warn"])
        warn_drift = float(self.cfg["discard"]["thresholds"]["dv_drift_frac"])

        for key, ad in armdata.items():
            if ad.dV is None:
                continue
            sl = ad.valid_slice()
            dvt, dvd = ad.dV_total[sl], ad.dV_dih[sl]
            dv = dvt + dvd
            if dv.size < 10:
                self.f.warn("GQC-01", f"brazo '{key}': muy pocos frames con dV "
                                      f"({dv.size}) para hacer estadistica")
                continue

            blocks = np.array_split(dv, max(1, n_blocks))
            bm = [float(b.mean()) for b in blocks if b.size]
            bs = [float(b.std()) for b in blocks if b.size]
            drift = (max(bm) - min(bm)) / abs(np.mean(bm)) if bm and np.mean(bm) else 0.0

            st = BoostStats(
                arm=key, n=int(dv.size), kT=kT,
                mean_total=float(dvt.mean()), sd_total=float(dvt.std()),
                mean_dih=float(dvd.mean()), sd_dih=float(dvd.std()),
                mean_sum=float(dv.mean()), sd_sum=float(dv.std()),
                max_sum=float(dv.max()),
                mean_sum_kT=float(dv.mean() / kT),
                gamma_total=anharmonicity(dvt), gamma_dih=anharmonicity(dvd),
                gamma_sum=anharmonicity(dv),
                frac_zero=float(np.mean(dv <= 1e-9)),
                block_means=bm, block_sds=bs, drift_frac=float(drift),
            )
            self.stats[key] = st
            self._emit(st, warn_gamma, warn_drift, n_blocks)

        if self.stats:
            self._write()
        return self.stats

    # ------------------------------------------------------------------ #

    def _emit(self, st: BoostStats, warn_gamma: float, warn_drift: float, n_blocks: int):
        key = st.arm

        # --- magnitud ---------------------------------------------------
        ev = {
            "<dV_total> [kcal/mol]": round(st.mean_total, 3),
            "<dV_dihedral> [kcal/mol]": round(st.mean_dih, 3),
            "<dV_suma> [kcal/mol]": round(st.mean_sum, 3),
            "sd(dV_suma) [kcal/mol]": round(st.sd_sum, 3),
            "max(dV_suma) [kcal/mol]": round(st.max_sum, 2),
            "<dV_suma> en unidades de kT": round(st.mean_sum_kT, 2),
            "kT a esta temperatura [kcal/mol]": round(st.kT, 4),
            "frames": st.n,
        }
        if st.mean_sum_kT < 8.0:
            self.f.warn(
                "GQC-02", f"brazo '{key}': el boost es pequeno "
                          f"({st.mean_sum_kT:.1f} kT de media)",
                detail=(
                    "El boost medio determina cuanto se rebajan las barreras y por tanto "
                    "cuanta aceleracion se obtiene: un dV de unos pocos kT acelera los "
                    "cruces de barrera por un factor del orden de exp(dV/kT), o sea poco. "
                    "Con este boost, no encontrar en GaMD transiciones que la cMD no vio "
                    "no es evidencia de que no existan: puede ser simplemente que la "
                    "aceleracion no bastara.\n\n"
                    "El lado bueno es que un boost pequeno reponderaria con muy poca "
                    "varianza, asi que las poblaciones que si se muestrean salen bien "
                    "determinadas."),
                evidence=ev,
                source=f"gamd_{key}.log, columnas 7 y 8",
                comment="Para mas aceleracion: sigma0 mas alto, o boost selectivo (igamd 4-5).")
        else:
            self.f.info("GQC-03", f"brazo '{key}': boost de {st.mean_sum_kT:.1f} kT de media",
                        evidence=ev)

        # --- anarmonicidad -----------------------------------------------
        ev2 = {"gamma(dV_total)": round(st.gamma_total, 4),
               "gamma(dV_dihedral)": round(st.gamma_dih, 4),
               "gamma(dV_suma)": round(st.gamma_sum, 4),
               "umbral de aviso": warn_gamma}
        if not np.isfinite(st.gamma_sum):
            self.f.warn("GQC-04", f"brazo '{key}': no se pudo estimar la anarmonicidad",
                        evidence=ev2)
        elif st.gamma_sum > warn_gamma:
            self.f.warn(
                "GQC-05", f"brazo '{key}': la distribucion de dV es anarmonica "
                          f"(gamma = {st.gamma_sum:.3f})",
                detail=(
                    "El desarrollo en cumulantes de 2o orden supone que dV es "
                    "aproximadamente gaussiano. Con esta anarmonicidad el PMF reponderado "
                    "arrastra un error sistematico que NO se reduce simulando mas tiempo, "
                    "porque no es un error estadistico sino de la aproximacion.\n\n"
                    "Opciones: reponderar con el promedio exponencial exacto y aceptar mas "
                    "ruido (reweight.method: exp), o reducir el boost para que dV sea mas "
                    "estrecho, o restringir el PMF a la region donde dV si es gaussiano."),
                evidence=ev2,
                comment="Contrasta el PMF con cumulant2 y con exp: si difieren, no confies "
                        "en las profundidades absolutas.")
        else:
            self.f.info(
                "GQC-06", f"brazo '{key}': dV es aproximadamente gaussiano "
                          f"(gamma = {st.gamma_sum:.3f})",
                detail="El desarrollo en cumulantes de 2o orden es aplicable.",
                evidence=ev2)

        # --- estacionariedad ----------------------------------------------
        ev3 = {f"<dV> bloque {i + 1} [kcal/mol]": round(v, 3)
               for i, v in enumerate(st.block_means)}
        ev3["deriva relativa entre bloques [%]"] = round(100 * st.drift_frac, 1)
        ev3["umbral de aviso [%]"] = round(100 * warn_drift, 1)
        if st.drift_frac > warn_drift:
            self.f.warn(
                "GQC-07", f"brazo '{key}': <dV> deriva un {100 * st.drift_frac:.1f}% "
                          f"entre bloques",
                detail=(
                    f"Se partio la ventana valida en {n_blocks} bloques iguales y se comparo "
                    "el dV medio de cada uno. En una produccion con parametros de boost "
                    "fijos, <dV> deberia ser estacionario: la deriva indica o que el sistema "
                    "sigue relajando hacia una region del espacio de fases con otra energia "
                    "potencial tipica, o que la etapa de equilibrado del boost fue "
                    "insuficiente. En ambos casos el primer tramo no pertenece a la misma "
                    "distribucion que el resto y contamina cualquier promedio global."),
                evidence=ev3,
                comment="El paso de descarte de ventana te propondra cuanto quitar.")
        else:
            self.f.info("GQC-08", f"brazo '{key}': <dV> estacionario a lo largo de la "
                                  f"produccion", evidence=ev3)

        # --- fraccion sin boost --------------------------------------------
        if st.frac_zero > 0.05:
            self.f.info(
                "GQC-09", f"brazo '{key}': el {100 * st.frac_zero:.1f}% de los frames "
                          f"no llevan boost",
                detail=("GaMD solo acelera cuando la energia potencial esta por debajo del "
                        "umbral E; por encima, dV = 0. Una fraccion alta de frames sin boost "
                        "significa que el sistema pasa mucho tiempo en la region no "
                        "acelerada, lo que reduce la aceleracion efectiva por debajo de lo "
                        "que sugiere el <dV> promedio."),
                evidence={"frames con dV = 0 [%]": round(100 * st.frac_zero, 2)})

    def _write(self):
        rows = [st.as_row() for st in self.stats.values()]
        (self.outdir / "boost_statistics.txt").write_text(
            "Estadistica del boost de GaMD sobre la ventana valida de cada brazo\n"
            "gamma = anarmonicidad de la distribucion de dV (< 0.1 -> cumulante de 2o "
            "orden fiable)\n"
            "deriva = variacion relativa de <dV> entre bloques temporales\n\n"
            + table(rows, self.HEADERS, align="lrlllrrrrr") + "\n",
            encoding="utf-8")
        write_json(self.outdir / "boost_statistics.json",
                   {k: vars(v) for k, v in self.stats.items()})
        self.log.ok(f"estadistica del boost -> {self.outdir / 'boost_statistics.txt'}")

    def table_text(self) -> str:
        return table([st.as_row() for st in self.stats.values()], self.HEADERS,
                     align="lrlllrrrrr")


# --------------------------------------------------------------------------- #
#  reponderacion
# --------------------------------------------------------------------------- #

def _zero_min(a: np.ndarray) -> np.ndarray:
    """
    Desplaza un PMF para que su minimo sea 0, tolerando que sea todo NaN.

    Un PMF puede salir entero NaN cuando ningun bin llega al minimo de cuentas
    exigido: con pocos frames y muchos bins es lo normal. No es un error -es la
    respuesta correcta, "no hay estadistica"- asi que se propaga como NaN en vez
    de reventar.
    """
    if not np.isfinite(a).any():
        return a
    return a - np.nanmin(a)


def _log_weights(dV: np.ndarray, kT: float, method: str) -> np.ndarray:
    """
    log del peso de cada frame, sin normalizar.

    exp        peso exacto exp(dV/kT). Insesgado pero con varianza enorme: unos
               pocos frames de la cola dominan el estimador.
    cumulant2  no da un peso por frame sino una correccion por BIN, asi que
               aqui devuelve ceros y la correccion se aplica en pmf_1d/pmf_2d.
    maclaurin  desarrollo de Maclaurin del exponencial hasta orden 10; un
               compromiso entre exactitud y varianza.
    """
    b = 1.0 / kT
    if method == "exp":
        return b * dV
    if method == "maclaurin":
        order = 10
        x = b * dV
        acc = np.ones_like(x)
        term = np.ones_like(x)
        for k in range(1, order + 1):
            term = term * x / k
            acc = acc + term
        return np.log(np.clip(acc, 1e-300, None))
    return np.zeros_like(dV)


@dataclass
class PMF1D:
    name: str
    arm: str
    centers: np.ndarray
    pmf: np.ndarray                 # kcal/mol, minimo en 0
    pmf_raw: np.ndarray             # sin reponderar, para comparar
    counts: np.ndarray
    method: str
    unit: str = ""

    def save(self, path: Path):
        ensure_dir(path.parent)
        np.savetxt(
            path,
            np.column_stack([self.centers, self.pmf, self.pmf_raw, self.counts]),
            header=(f"{self.name} [{self.unit}]   PMF_reweighted[kcal/mol]   "
                    f"PMF_raw[kcal/mol]   counts\n"
                    f"# arm={self.arm}  reweighting={self.method}\n"
                    "# PMF_raw es el histograma SIN reponderar: en un brazo GaMD no es "
                    "una energia libre, se incluye solo para ver cuanto cambia el "
                    "reweighting"),
            fmt="%14.6g")


@dataclass
class PMF2D:
    name_x: str
    name_y: str
    arm: str
    xcenters: np.ndarray
    ycenters: np.ndarray
    pmf: np.ndarray
    counts: np.ndarray
    method: str

    def save(self, path: Path):
        ensure_dir(path.parent)
        np.savez(path, xcenters=self.xcenters, ycenters=self.ycenters,
                 pmf=self.pmf, counts=self.counts,
                 meta=np.array([self.arm, self.name_x, self.name_y, self.method]))


class Reweighter:
    """
    Reponderacion de observables de un brazo GaMD.

    Para un brazo cMD (dV = None) devuelve el PMF sin reponderar, que es
    directamente la energia libre. Asi el mismo codigo sirve para los dos tipos
    de brazo y las figuras comparativas no tienen ramas especiales.
    """

    def __init__(self, cfg: Config, findings: Findings, log: Log):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.kT = cfg.kT
        self.method = cfg["reweight"]["method"]
        self.min_counts = int(cfg["reweight"]["min_counts_per_bin"])
        self.ceiling = float(cfg["reweight"]["pmf_ceiling"])

    # ------------------------------------------------------------------ #

    def pmf_1d(self, x: np.ndarray, dV: np.ndarray | None, name: str, arm: str,
               bins: int | None = None, unit: str = "", rng: tuple | None = None) -> PMF1D:
        bins = bins or int(self.cfg["reweight"]["bins_1d"])
        x = np.asarray(x, dtype=float)
        good = np.isfinite(x)
        if dV is not None:
            dV = np.asarray(dV, dtype=float)[:x.size]
            good &= np.isfinite(dV)
            dV = dV[good]
        x = x[good]
        counts, edges = np.histogram(x, bins=bins, range=rng)
        centers = 0.5 * (edges[:-1] + edges[1:])

        # PMF sin reponderar
        with np.errstate(divide="ignore", invalid="ignore"):
            pmf_raw = -self.kT * np.log(np.where(counts > 0, counts, np.nan))
        pmf_raw = _zero_min(pmf_raw)

        if dV is None:
            pmf = pmf_raw.copy()
        elif self.method == "cumulant2":
            # Por bin: se corrige el PMF con los dos primeros cumulantes de dV
            # DENTRO de ese bin. Es la forma correcta: la distribucion de dV es
            # distinta en cada region del espacio de fases.
            idx = np.clip(np.digitize(x, edges) - 1, 0, bins - 1)
            corr = np.full(bins, np.nan)
            for b in range(bins):
                sel = dV[idx == b]
                if sel.size >= self.min_counts:
                    corr[b] = sel.mean() + (sel.var() / (2.0 * self.kT))
            pmf = _zero_min(pmf_raw - corr)
        else:
            lw = _log_weights(dV, self.kT, self.method)
            lw = lw - lw.max()                       # estabilidad numerica
            w = np.exp(lw)
            wsum, _ = np.histogram(x, bins=edges, weights=w)
            with np.errstate(divide="ignore", invalid="ignore"):
                pmf = -self.kT * np.log(np.where(wsum > 0, wsum, np.nan))
            pmf = _zero_min(pmf)

        # bins con poca estadistica: mejor un hueco que un numero inventado
        pmf = np.where(counts >= self.min_counts, pmf, np.nan)
        pmf = np.where(pmf <= self.ceiling, pmf, np.nan)
        return PMF1D(name, arm, centers, pmf, pmf_raw, counts,
                     self.method if dV is not None else "sin reponderar", unit)

    def pmf_2d(self, x: np.ndarray, y: np.ndarray, dV: np.ndarray | None,
               name_x: str, name_y: str, arm: str, bins: int | None = None) -> PMF2D:
        bins = bins or int(self.cfg["reweight"]["bins_2d"])
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)[:x.size]
        good = np.isfinite(x) & np.isfinite(y)
        if dV is not None:
            dV = np.asarray(dV, dtype=float)[:x.size]
            good &= np.isfinite(dV)
        xg, yg = x[good], y[good]
        counts, xe, ye = np.histogram2d(xg, yg, bins=bins)
        xc = 0.5 * (xe[:-1] + xe[1:])
        yc = 0.5 * (ye[:-1] + ye[1:])

        with np.errstate(divide="ignore", invalid="ignore"):
            pmf = -self.kT * np.log(np.where(counts > 0, counts, np.nan))

        if dV is not None:
            dVg = dV[good]
            if self.method == "cumulant2":
                ix = np.clip(np.digitize(xg, xe) - 1, 0, bins - 1)
                iy = np.clip(np.digitize(yg, ye) - 1, 0, bins - 1)
                corr = np.full((bins, bins), np.nan)
                flat = ix * bins + iy
                order = np.argsort(flat)
                fs, dvs = flat[order], dVg[order]
                bounds = np.searchsorted(fs, np.arange(bins * bins + 1))
                for k in range(bins * bins):
                    sel = dvs[bounds[k]:bounds[k + 1]]
                    if sel.size >= self.min_counts:
                        corr[k // bins, k % bins] = sel.mean() + sel.var() / (2.0 * self.kT)
                pmf = pmf - corr
            else:
                lw = _log_weights(dVg, self.kT, self.method)
                lw = lw - lw.max()
                w = np.exp(lw)
                wsum, _, _ = np.histogram2d(xg, yg, bins=[xe, ye], weights=w)
                with np.errstate(divide="ignore"):
                    pmf = -self.kT * np.log(np.where(wsum > 0, wsum, np.nan))

        pmf = pmf - np.nanmin(pmf)
        pmf = np.where(counts >= self.min_counts, pmf, np.nan)
        pmf = np.where(pmf <= self.ceiling, pmf, np.nan)
        return PMF2D(name_x, name_y, arm, xc, yc, pmf, counts,
                     self.method if dV is not None else "sin reponderar")

    def effective_sample_size(self, dV: np.ndarray) -> dict:
        """
        Tamano de muestra efectivo del reweighting exponencial.

        ESS = (sum w)^2 / sum w^2. Si ESS es una fraccion minuscula del numero
        de frames, el promedio exponencial esta dominado por unos pocos frames y
        no es utilizable: es el diagnostico cuantitativo de por que se usa el
        desarrollo en cumulantes en vez del promedio exacto.
        """
        dV = np.asarray(dV, dtype=float)
        dV = dV[np.isfinite(dV)]
        if dV.size == 0:
            return {}
        lw = dV / self.kT
        lw = lw - lw.max()
        w = np.exp(lw)
        ess = float(w.sum() ** 2 / np.sum(w ** 2))
        return {"n_frames": int(dV.size), "ESS_exponencial": round(ess, 1),
                "ESS/n [%]": round(100 * ess / dV.size, 3)}
