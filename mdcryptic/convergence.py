"""
Convergencia: convertir "no ha convergido" en numeros con umbral.

Cuatro metricas independientes, porque cada una falla de forma distinta y una
sola puede enganar:

1. RMSF POR BLOQUES. Se parte la ventana valida en N bloques iguales y se
   calcula el RMSF por residuo en cada uno. Si el muestreo ha convergido, los N
   perfiles son el mismo dentro del ruido. Lo que se reporta es la dispersion
   relativa entre bloques y que residuos la concentran: a menudo el sistema esta
   convergido en el nucleo y no en un lazo, y eso cambia que conclusiones se
   pueden sacar.

2. CONTENIDO COSENOIDAL de las proyecciones de PCA (Hess, 2000). Una difusion
   aleatoria en un potencial plano produce, al proyectarla sobre sus propios
   modos principales, proyecciones que se parecen a cosenos: PC_k(t) ~ cos(k*pi*t/T).
   El contenido cosenoidal mide ese parecido, entre 0 y 1. Un valor alto NO dice
   que el modo sea ruido: dice que ese modo es indistinguible de deriva difusiva
   con los datos disponibles, o sea que no hay evidencia de que sea un movimiento
   fisico muestreado. Es el control que mas a menudo desmonta una interpretacion
   de "movimiento colectivo funcional".

3. DIVERGENCIA DE KULLBACK-LEIBLER entre las dos mitades de la trayectoria, sobre
   la distribucion en PC1-PC2. Si las dos mitades muestrean la misma
   distribucion, KL ~ 0. Es una comparacion directa de "lo que vi al principio"
   contra "lo que vi al final", sin suponer nada sobre la forma de la
   distribucion.

4. COBERTURA CONFORMACIONAL ACUMULADA. Se discretiza el plano PC1-PC2 y se
   cuenta cuantas celdas nuevas aporta cada bloque temporal. En una trayectoria
   convergida la curva satura; si el ultimo bloque sigue aportando un porcentaje
   apreciable de espacio nuevo, es que queda espacio por explorar y cualquier
   poblacion medida es un limite inferior.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .config import Config
from .util import Cpptraj, Findings, Log, ensure_dir, table, write_json


def cosine_content(x: np.ndarray, k: int = 1) -> float:
    """
    Contenido cosenoidal del modo k de una proyeccion de PCA (Hess 2000).

        c_k = (2/T) * [ integral cos(k*pi*t/T) x(t) dt ]^2 / integral x(t)^2 dt

    Vale 1 para un coseno puro y tiende a 0 para una serie que explora un
    potencial con minimos. Se interpreta como "cuanto de este modo es
    indistinguible de difusion libre".
    """
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    n = x.size
    if n < 10:
        return float("nan")
    t = np.arange(n)
    c = np.cos(k * np.pi * t / (n - 1))
    num = (np.sum(c * x)) ** 2
    den = n * np.sum(x ** 2)
    if den <= 0:
        return float("nan")
    return float(2.0 * num / den)


def kl_divergence_2d(a: np.ndarray, b: np.ndarray, bins: int | None = None,
                     eps: float = 1e-9) -> float:
    """
    Divergencia de Jeffreys (KL simetrizada) entre dos muestras 2D.

    El numero de bins se elige para que haya del orden de 20 muestras por celda.
    Con celdas casi vacias la divergencia mide ruido de conteo, no diferencia de
    distribucion: con 2000 puntos en 625 celdas salen ~3 cuentas por celda y el
    resultado es del mismo orden para dos muestras identicas que para dos
    distintas, o sea inutil.
    """
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    n = min(a.shape[0], b.shape[0])
    if n < 100:
        return float("nan")
    if bins is None:
        bins = int(np.clip(np.sqrt(n / 20.0), 6, 40))
    both = np.vstack([a, b])
    rng = [[both[:, 0].min(), both[:, 0].max()],
           [both[:, 1].min(), both[:, 1].max()]]
    ha, _, _ = np.histogram2d(a[:, 0], a[:, 1], bins=bins, range=rng)
    hb, _, _ = np.histogram2d(b[:, 0], b[:, 1], bins=bins, range=rng)
    pa = (ha + eps) / (ha.sum() + eps * ha.size)
    pb = (hb + eps) / (hb.sum() + eps * hb.size)
    kl_ab = float(np.sum(pa * np.log(pa / pb)))
    kl_ba = float(np.sum(pb * np.log(pb / pa)))
    return 0.5 * (kl_ab + kl_ba)


def kl_halves_vs_null(proj2: np.ndarray, n_null: int = 20,
                      seed: int = 0) -> tuple[float, float, float]:
    """
    Compara la KL entre las dos MITADES TEMPORALES con la KL entre dos mitades
    ALEATORIAS de los mismos datos.

    La segunda es el suelo de ruido: si partir la muestra al azar ya da una KL
    parecida, la diferencia entre la primera y la segunda mitad no es
    significativa y no dice nada sobre convergencia. Se devuelve
    (KL_temporal, KL_nula_mediana, cociente).

    Sin esta referencia el umbral de KL seria arbitrario y dependeria del numero
    de frames y de bins.
    """
    p = np.asarray(proj2, dtype=float)
    n = p.shape[0]
    if n < 200:
        return float("nan"), float("nan"), float("nan")
    h = n // 2
    kl_time = kl_divergence_2d(p[:h], p[h:])
    rng = np.random.default_rng(seed)
    nulls = []
    for _ in range(n_null):
        idx = rng.permutation(n)
        nulls.append(kl_divergence_2d(p[idx[:h]], p[idx[h:]]))
    kl_null = float(np.nanmedian(nulls)) if nulls else float("nan")
    ratio = kl_time / kl_null if (kl_null and np.isfinite(kl_null) and kl_null > 0) \
        else float("nan")
    return kl_time, kl_null, ratio


@dataclass
class ConvergenceResult:
    arm: str
    n_blocks: int
    rmsf_block_cv: float
    rmsf_worst_residue: int
    rmsf_worst_cv: float
    cosine: dict[int, float]
    kl_halves: float
    kl_null: float
    kl_ratio: float
    coverage: list[float]
    new_last_block: float


class Convergence:
    def __init__(self, cfg: Config, findings: Findings, log: Log, cp: Cpptraj):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cp
        self.outdir = ensure_dir(cfg.stage_dir("07_convergence"))
        self.results: dict[str, ConvergenceResult] = {}

    # ------------------------------------------------------------------ #

    def run(self, armdata: dict, pca=None) -> dict[str, ConvergenceResult]:
        nb = int(self.cfg["convergence"]["n_blocks"])
        cos_warn = float(self.cfg["convergence"]["cosine_content_warn"])
        kl_warn = float(self.cfg["convergence"]["kl_warn"])

        for key, ad in armdata.items():
            rm_cv, worst_res, worst_cv = self._block_rmsf(key, ad, nb)
            cos, kl, cov, newlast = {}, float("nan"), [], float("nan")
            kl_null = kl_ratio = float("nan")
            if pca is not None and key in getattr(pca, "projections", {}):
                p = pca.projections[key]
                cos = {k: cosine_content(p[:, k - 1], k)
                       for k in range(1, min(4, p.shape[1] + 1))}
                kl, kl_null, kl_ratio = kl_halves_vs_null(p[:, :2])
                cov, newlast = self._coverage(p[:, :2], nb)
            else:
                kl_null = kl_ratio = float("nan")
            r = ConvergenceResult(key, nb, rm_cv, worst_res, worst_cv, cos, kl,
                                  kl_null, kl_ratio, cov, newlast)
            self.results[key] = r
            self._emit(r, cos_warn, kl_warn)

        if self.results:
            write_json(self.outdir / "convergence.json",
                       {k: vars(v) for k, v in self.results.items()})
            self._write_table()
        return self.results

    # ------------------------------------------------------------------ #

    def _block_rmsf(self, key, ad, nb: int):
        """RMSF por residuo en cada bloque temporal, via cpptraj."""
        mask = self.cfg.masks["ca"]
        d = ensure_dir(self.outdir / key)
        n = ad.n_valid
        if n < nb * 20:
            return float("nan"), -1, float("nan")
        edges = np.linspace(ad.discard_frames + 1, ad.n_frames, nb + 1).astype(int)
        L = [f"# --- RMSF por bloques, brazo '{key}' -------------------------",
             "# Si el muestreo ha convergido, los perfiles de RMSF de bloques",
             "# temporales distintos son el mismo dentro del ruido estadistico.",
             f"parm {ad.solute_top} [top]"]
        for b in range(nb):
            L += [f"clear trajin",
                  f"trajin {ad.solute_traj} {edges[b]} {edges[b + 1]} 1",
                  f"rms first {mask} mass",
                  f"atomicfluct rmsf_b{b + 1} out {d / f'rmsf_block{b + 1}.dat'} "
                  f"{mask} byres",
                  "run", ""]
        L += ["quit", ""]
        try:
            self.cp.run_script("\n".join(L), d, f"rmsf_blocks_{key}")
        except Exception as e:                                   # noqa: BLE001
            self.f.warn("CNV-00", f"brazo '{key}': el RMSF por bloques fallo",
                        detail=str(e)[:400])
            return float("nan"), -1, float("nan")

        prof = []
        for b in range(nb):
            p = d / f"rmsf_block{b + 1}.dat"
            if p.is_file():
                try:
                    a = np.loadtxt(p, comments="#")
                    prof.append(a[:, 1] if a.ndim == 2 else a)
                except (OSError, ValueError):
                    pass
        if len(prof) < 2:
            return float("nan"), -1, float("nan")
        m = np.vstack([p[:min(len(x) for x in prof)] for p in prof])
        np.savetxt(d / "rmsf_blocks_matrix.dat", m.T,
                   header="residuo x bloque (A)", fmt="%10.4f")
        mean = m.mean(axis=0)
        cv = np.where(mean > 1e-6, m.std(axis=0) / mean, np.nan)
        worst = int(np.nanargmax(cv)) + 1
        return float(np.nanmean(cv)), worst, float(np.nanmax(cv))

    def _coverage(self, proj2: np.ndarray, nb: int, nbin: int = 30):
        """Celdas nuevas del plano PC1-PC2 que aporta cada bloque temporal."""
        lo, hi = proj2.min(axis=0), proj2.max(axis=0)
        span = np.where(hi - lo > 0, hi - lo, 1.0)
        idx = np.clip(((proj2 - lo) / span * nbin).astype(int), 0, nbin - 1)
        cells = [tuple(r) for r in idx]
        blocks = np.array_split(np.arange(len(cells)), nb)
        seen: set = set()
        cov, new = [], []
        for b in blocks:
            before = len(seen)
            seen |= {cells[i] for i in b}
            cov.append(len(seen))
            new.append(len(seen) - before)
        total = len(seen) or 1
        return [c / total for c in cov], (new[-1] / total if new else float("nan"))

    # ------------------------------------------------------------------ #

    def _emit(self, r: ConvergenceResult, cos_warn: float, kl_warn: float):
        key = r.arm

        if np.isfinite(r.rmsf_block_cv):
            ev = {"CV medio del RMSF entre bloques [%]": round(100 * r.rmsf_block_cv, 1),
                  "residuo con mayor CV": r.rmsf_worst_residue,
                  "CV de ese residuo [%]": round(100 * r.rmsf_worst_cv, 1),
                  "bloques": r.n_blocks}
            if r.rmsf_block_cv > 0.25:
                self.f.warn(
                    "CNV-01", f"brazo '{key}': el perfil de RMSF cambia un "
                              f"{100 * r.rmsf_block_cv:.0f}% entre bloques",
                    detail=("El RMSF por residuo deberia ser el mismo en bloques temporales "
                            "distintos si el muestreo ha convergido. Una dispersion alta "
                            "significa que la flexibilidad medida depende de que trozo de "
                            "trayectoria se mire, asi que un RMSF promedio sobre todo no "
                            "describe un estado."),
                    evidence=ev,
                    comment="Mira si la dispersion se concentra en pocos residuos: el "
                            "nucleo puede estar convergido aunque un lazo no lo este.")
            else:
                self.f.info("CNV-02", f"brazo '{key}': perfil de RMSF reproducible entre "
                                      f"bloques (CV {100 * r.rmsf_block_cv:.0f}%)",
                            evidence=ev)

        if r.cosine:
            worst = max(r.cosine.values())
            ev = {f"contenido cosenoidal PC{k}": round(v, 3) for k, v in r.cosine.items()}
            ev["umbral de aviso"] = cos_warn
            if worst > cos_warn:
                bad = [k for k, v in r.cosine.items() if v > cos_warn]
                self.f.warn(
                    "CNV-03", f"brazo '{key}': los modos {bad} tienen contenido cosenoidal "
                              f"alto (max {worst:.2f})",
                    detail=("Una difusion aleatoria proyectada sobre sus propios modos "
                            "principales produce proyecciones parecidas a cosenos. Un "
                            "contenido cosenoidal alto significa que, con los datos "
                            "disponibles, ese modo es indistinguible de deriva difusiva: no "
                            "hay evidencia de que sea un movimiento colectivo real "
                            "muestreado.\n\n"
                            "Consecuencia practica: no interpretes ese modo como un "
                            "'movimiento funcional', y desconfia de cualquier mapa de "
                            "energia libre proyectado sobre el."),
                    evidence=ev,
                    comment="Es el control mas exigente de los cuatro; suele ser el primero "
                            "en fallar.")
            else:
                self.f.info("CNV-04", f"brazo '{key}': contenido cosenoidal bajo en los "
                                      f"modos principales (max {worst:.2f})", evidence=ev)

        if np.isfinite(r.kl_halves):
            ev = {"KL simetrizada entre las dos mitades temporales": round(r.kl_halves, 4),
                  "KL de referencia (mitades aleatorias)": round(r.kl_null, 4),
                  "cociente temporal/aleatoria": round(r.kl_ratio, 2)
                  if np.isfinite(r.kl_ratio) else None,
                  "umbral de aviso sobre el cociente": 1.0 + kl_warn}
            # Se compara el COCIENTE, no la KL cruda: la KL absoluta depende del
            # numero de frames y de bins, el cociente contra la particion
            # aleatoria de los mismos datos no.
            if np.isfinite(r.kl_ratio) and r.kl_ratio > 1.0 + kl_warn:
                self.f.warn(
                    "CNV-05", f"brazo '{key}': las dos mitades muestrean distribuciones "
                              f"distintas (KL {r.kl_ratio:.1f}x la de una particion aleatoria)",
                    detail=("Se comparo la distribucion en PC1-PC2 de la primera mitad "
                            "contra la de la segunda, y se contrasto con la KL que se "
                            "obtiene al partir los mismos datos AL AZAR, que es el suelo de "
                            "ruido. Un cociente muy por encima de 1 significa que la "
                            "trayectoria no se repite a si misma: la segunda mitad visita un "
                            "sitio que la primera no visitaba. Las poblaciones medidas sobre "
                            "el conjunto son entonces una mezcla de dos muestreos distintos."),
                    evidence=ev)
            else:
                self.f.info("CNV-06", f"brazo '{key}': las dos mitades son consistentes "
                                      f"(KL {r.kl_ratio:.1f}x la de una particion aleatoria)",
                            evidence=ev)

        if np.isfinite(r.new_last_block):
            ev = {"espacio nuevo en el ultimo bloque [%]": round(100 * r.new_last_block, 1),
                  "cobertura acumulada por bloque [%]":
                      ", ".join(f"{100 * c:.0f}" for c in r.coverage)}
            if r.new_last_block > 0.10:
                self.f.warn(
                    "CNV-07", f"brazo '{key}': el ultimo bloque aun aporta un "
                              f"{100 * r.new_last_block:.0f}% de espacio conformacional nuevo",
                    detail=("Se discretizo el plano PC1-PC2 en celdas y se conto cuantas "
                            "celdas nuevas aporta cada bloque temporal. En una trayectoria "
                            "convergida la curva satura y el ultimo bloque no aporta casi "
                            "nada. Que siga aportando significa que queda espacio por "
                            "explorar: toda poblacion medida es un limite inferior, y "
                            "cualquier estado no visto podria existir."),
                    evidence=ev,
                    comment="Es el argumento cuantitativo para pedir mas tiempo de "
                            "simulacion, si hace falta justificarlo.")
            else:
                self.f.info("CNV-08", f"brazo '{key}': la cobertura conformacional satura",
                            evidence=ev)

    def _write_table(self):
        rows = []
        for k, r in self.results.items():
            rows.append([
                k, r.n_blocks,
                f"{100 * r.rmsf_block_cv:.0f}%" if np.isfinite(r.rmsf_block_cv) else "-",
                ", ".join(f"{v:.2f}" for v in r.cosine.values()) or "-",
                f"{r.kl_ratio:.1f}x" if np.isfinite(r.kl_ratio) else "-",
                f"{100 * r.new_last_block:.0f}%" if np.isfinite(r.new_last_block) else "-",
            ])
        (self.outdir / "convergence_summary.txt").write_text(
            "Convergencia\n"
            "CV RMSF   dispersion relativa del perfil de RMSF entre bloques temporales\n"
            "cos PC1-3 contenido cosenoidal: alto = indistinguible de deriva difusiva\n"
            "KL        divergencia entre las dos mitades sobre PC1-PC2, en unidades de la\n"
            "          divergencia que da partir los mismos datos al azar (1.0 = ruido)\n"
            "nuevo     espacio conformacional nuevo aportado por el ultimo bloque\n\n"
            + table(rows, ["brazo", "bloques", "CV RMSF", "cos PC1-3", "KL", "nuevo"],
                    align="lrrlrr") + "\n",
            encoding="utf-8")
