"""
Controles de calidad.

Se separan en dos familias porque responden a preguntas distintas:

TERMODINAMICOS  se leen de los md.out y contestan "la simulacion estaba sana?".
                Temperatura estable en torno a temp0, presion con media cerca de
                1 bar (en NPT), volumen y densidad convergidos, energia total sin
                deriva. Son los que detectan una caja que se infla, un termostato
                que no acopla o una integracion que empieza a divergir. Se hacen
                ANTES de mirar cualquier estructura: si esto falla, lo demas no
                significa nada.

ESTRUCTURALES   se calculan de la trayectoria y contestan "la molecula estaba
                equilibrada, y donde se mueve?". RMSD frente a la referencia
                (equilibracion), RMSF por residuo (flexibilidad local), radio de
                giro (compacidad global), SASA (exposicion), puentes de hidrogeno
                (integridad de la estructura secundaria).

Y dos especificos que suelen decidir la interpretacion de un sitio de union:

SITIO DEL METAL  distancias del cation a sus ligandos y numero de coordinacion.
                 Un sitio metalico mal construido -por ejemplo sin las aguas
                 cristalograficas de la primera esfera- se delata como un
                 reordenamiento en los primeros ns, y ese transitorio hay que
                 descartarlo, no interpretarlo.

HIDRATACION      aguas dentro de una cavidad y en la capa de solvatacion. Una
                 cavidad que se "abre" pero no se hidrata no es un sitio de
                 union: es un hueco vacio, y la distincion importa.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .config import Config
from .util import Cpptraj, Findings, Log, ensure_dir, table, write_json


# --------------------------------------------------------------------------- #
#  termodinamico
# --------------------------------------------------------------------------- #

_ENERGY_TERMS = ("Etot", "EKtot", "EPtot", "BOND", "ANGLE", "DIHED", "1-4 NB",
                 "1-4 EEL", "VDWAALS", "EELEC", "VOLUME", "Density", "GAMD")


def parse_energy_series(mdout: Path, max_blocks: int = 500_000) -> dict[str, np.ndarray]:
    """
    Extrae las series temporales de energia de un md.out.

    pmemd intercala bloques de PROMEDIOS y de FLUCTUACIONES RMS cada
    `ene_avg_sampling` pasos, con el mismo formato que un bloque de energias
    normal. No son puntos temporales: si se cuelan, el bloque de fluctuaciones
    mete una "temperatura" de 2 K en la serie y arruina cualquier media o test
    de deriva. Se detectan por su encabezado y se descarta el bloque siguiente.

    Los nombres de los terminos se buscan anclados al principio de campo, porque
    varios son subcadena de otro: sin ancla, `BOND` casaria con `EHBOND` y
    devolveria ceros.
    """
    import re
    if not Path(mdout).is_file():
        return {}
    num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"
    keys = ["NSTEP", "TIME", "TEMP", "PRESS"] + list(_ENERGY_TERMS)
    series: dict[str, list[float]] = {k: [] for k in keys}

    head_re = re.compile(rf"NSTEP\s*=\s*(\d+)\s+TIME\(PS\)\s*=\s*({num})"
                         rf"\s+TEMP\(K\)\s*=\s*({num})\s+PRESS\s*=\s*({num})")
    # (?<![A-Z0-9-]) impide que BOND case dentro de EHBOND o EEL dentro de 1-4 EEL
    term_re = {t: re.compile(rf"(?<![A-Za-z0-9-]){re.escape(t)}\s*=\s*({num})")
               for t in _ENERGY_TERMS}

    cur: dict[str, float] | None = None
    skip_cur = False
    pending_skip = False
    n = 0

    def flush():
        nonlocal cur, n
        if cur and not skip_cur:
            for k in keys:
                series[k].append(cur.get(k, np.nan))
            n += 1
        cur = None

    with open(mdout, "r", errors="replace") as fh:
        for line in fh:
            if "A V E R A G E S" in line or "R M S  F L U C T U A T I O N S" in line:
                pending_skip = True
                continue
            m = head_re.search(line)
            if m:
                flush()
                if n >= max_blocks:
                    break
                skip_cur = pending_skip
                pending_skip = False
                cur = {"NSTEP": float(m.group(1)), "TIME": float(m.group(2)),
                       "TEMP": float(m.group(3)), "PRESS": float(m.group(4))}
                continue
            if cur is None:
                continue
            for t, rx in term_re.items():
                mm = rx.search(line)
                if mm:
                    cur[t] = float(mm.group(1).replace("D", "E").replace("d", "e"))
    flush()

    out = {}
    for k, v in series.items():
        a = np.asarray(v, dtype=float)
        if a.size and np.isfinite(a).any():
            out[k] = a
    return out


class ThermoQC:
    """QC termodinamico a partir de los md.out."""

    def __init__(self, cfg: Config, findings: Findings, log: Log):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.outdir = ensure_dir(cfg.stage_dir("03_quality_control") / "thermodynamic")
        self.series: dict[str, dict[str, np.ndarray]] = {}
        self.summary: dict[str, dict] = {}

    def run(self, provenance) -> dict:
        for key, ai in provenance.arms.items():
            merged: dict[str, list] = {}
            for s in ai.segments:
                if not (s.mdout and s.mdout.exists):
                    continue
                ser = parse_energy_series(s.mdout.path)
                for k, v in ser.items():
                    merged.setdefault(k, []).append(v)
            if not merged:
                continue
            ser = {k: np.concatenate(v) for k, v in merged.items()}
            self.series[key] = ser
            self.summary[key] = self._check(key, ai, ser)
            self._write(key, ser)
        if self.summary:
            write_json(self.outdir / "thermodynamic_summary.json", self.summary)
        return self.summary

    def _check(self, key, ai, ser) -> dict:
        out = {}
        temp0 = self.cfg.temperature

        def stat(name):
            v = ser.get(name)
            if v is None or not v.size:
                return None
            v = v[np.isfinite(v)]
            if v.size < 4:
                return None
            h = max(1, v.size // 2)
            first, second = v[:h], v[h:]
            drift = (float(second.mean() - first.mean())
                     if first.size and second.size else 0.0)
            return {"mean": float(v.mean()), "sd": float(v.std()),
                    "min": float(v.min()), "max": float(v.max()),
                    "drift": drift, "n": int(v.size)}

        for nm in ("TEMP", "PRESS", "VOLUME", "Density", "Etot", "EPtot", "GAMD"):
            s = stat(nm)
            if s:
                out[nm] = s

        # --- temperatura --------------------------------------------------
        T = out.get("TEMP")
        if T:
            dev = abs(T["mean"] - temp0)
            ev = {"temp0 pedida [K]": temp0,
                  "T media [K]": round(T["mean"], 2),
                  "sd(T) [K]": round(T["sd"], 2),
                  "desviacion de la media [K]": round(dev, 2),
                  "deriva 2a mitad - 1a mitad [K]": round(T["drift"], 3)}
            if dev > 2.0:
                self.f.warn(
                    "QCT-01", f"brazo '{key}': la temperatura media se aparta "
                              f"{dev:.1f} K de temp0",
                    detail=("Con un termostato de Langevin bien acoplado la media debe "
                            "quedar a menos de ~1 K de temp0. Una desviacion mayor apunta a "
                            "un acoplamiento insuficiente (gamma_ln bajo), a que el sistema "
                            "no habia equilibrado, o a que se esta promediando sobre un "
                            "transitorio."),
                    evidence=ev, source="TEMP(K) de los md.out")
            else:
                self.f.info("QCT-02", f"brazo '{key}': temperatura estable en "
                                      f"{T['mean']:.1f} ± {T['sd']:.1f} K", evidence=ev)

        # --- volumen y densidad (solo tiene sentido en NPT) ----------------
        if ai.ensemble == "NPT":
            V, D = out.get("VOLUME"), out.get("Density")
            if V and V["mean"]:
                rel = abs(V["drift"]) / V["mean"]
                ev = {"volumen medio [A^3]": round(V["mean"], 1),
                      "sd [A^3]": round(V["sd"], 1),
                      "deriva [A^3]": round(V["drift"], 1),
                      "deriva relativa [%]": round(100 * rel, 3)}
                if D:
                    ev["densidad media [g/cm^3]"] = round(D["mean"], 4)
                    ev["deriva de densidad [g/cm^3]"] = round(D["drift"], 5)
                if rel > 0.02:
                    self.f.warn(
                        "QCT-03", f"brazo '{key}': el volumen de la caja deriva un "
                                  f"{100 * rel:.1f}%",
                        detail=("En NPT equilibrado el volumen fluctua alrededor de una "
                                "media constante. Una deriva sostenida significa que la "
                                "caja se esta inflando o contrayendo: la densidad del "
                                "sistema no es la que se cree, y todas las propiedades que "
                                "dependen de la densidad del solvente estan afectadas. Es "
                                "tambien el sintoma clasico de un barostato inestable."),
                        evidence=ev, source="VOLUME de los md.out",
                        comment="Si el brazo alimenta a otro en NVT, comprueba que la caja "
                                "que se fijo corresponde al volumen convergido.")
                else:
                    self.f.info("QCT-04", f"brazo '{key}': caja convergida "
                                          f"({V['mean']:.0f} A^3"
                                          + (f", {D['mean']:.4f} g/cm^3" if D else "") + ")",
                                evidence=ev)
        else:
            V = out.get("VOLUME")
            if V and V["sd"] < 1e-6:
                self.f.info("QCT-05", f"brazo '{key}': volumen fijo (NVT) en "
                                      f"{V['mean']:.0f} A^3",
                            detail=("En NVT el volumen no fluctua por construccion. Lo que "
                                    "hay que comprobar es que el volumen al que se fijo la "
                                    "caja sea el volumen convergido del NPT previo."),
                            evidence={"volumen [A^3]": round(V["mean"], 1)})

        # --- energia total ------------------------------------------------
        E = out.get("Etot")
        if E and E["mean"]:
            rel = abs(E["drift"]) / abs(E["mean"])
            ev = {"Etot media [kcal/mol]": round(E["mean"], 1),
                  "sd [kcal/mol]": round(E["sd"], 1),
                  "deriva [kcal/mol]": round(E["drift"], 1),
                  "deriva relativa [%]": round(100 * rel, 4)}
            if rel > 0.005:
                self.f.warn(
                    "QCT-06", f"brazo '{key}': la energia total deriva un "
                              f"{100 * rel:.2f}%",
                    detail=("Con termostato la energia total no se conserva, pero si debe "
                            "ser estacionaria una vez equilibrado. Una deriva sistematica "
                            "indica que el sistema sigue relajando, o un problema de "
                            "integracion (paso de tiempo demasiado largo, SHAKE mal "
                            "convergido)."),
                    evidence=ev)
            else:
                self.f.info("QCT-07", f"brazo '{key}': energia total estacionaria", evidence=ev)

        # --- boost registrado en el md.out ---------------------------------
        G = out.get("GAMD")
        if G:
            self.f.info(
                "QCT-08", f"brazo '{key}': termino GAMD presente en el md.out "
                          f"(media {G['mean']:.2f} kcal/mol)",
                detail=("El md.out registra el boost como un termino energetico mas. Debe "
                        "ser consistente con el dV del gamd.log; si no lo es, uno de los "
                        "dos ficheros no corresponde a esta trayectoria."),
                evidence={"GAMD medio [kcal/mol]": round(G["mean"], 3),
                          "sd [kcal/mol]": round(G["sd"], 3)})
        return out

    def _write(self, key, ser):
        d = ensure_dir(self.outdir)
        names = [k for k in ("TIME", "TEMP", "PRESS", "VOLUME", "Density",
                             "Etot", "EKtot", "EPtot", "GAMD") if k in ser]
        n = min(ser[k].size for k in names)
        np.savetxt(d / f"thermo_{key}.dat",
                   np.column_stack([ser[k][:n] for k in names]),
                   header="  ".join(names), fmt="%14.6g")


# --------------------------------------------------------------------------- #
#  estructural
# --------------------------------------------------------------------------- #

@dataclass
class StructuralQC:
    """Genera y lee las observables geometricas basicas via cpptraj."""
    cfg: Config
    f: Findings
    log: Log
    cp: Cpptraj
    data: dict = field(default_factory=dict)

    def __post_init__(self):
        self.outdir = ensure_dir(self.cfg.stage_dir("03_quality_control") / "structural")

    def _script(self, key: str, ad) -> str:
        c, m = self.cfg, self.cfg.masks
        d = self.outdir
        hb_series = bool(c.get("structural_qc", "hbond_series", default=False))
        dssp_frames = bool(c.get("structural_qc", "dssp_per_frame", default=False))
        sasa_alg = str(c.get("structural_qc", "sasa_method", default="surf"))
        ref = c.get("preprocess", "reference")
        L = [f"# --- QC estructural, brazo '{key}' ------------------------------",
             f"parm {ad.solute_top} [top]"]
        if ref:
            # La topologia de la referencia hay que CARGARLA antes de citarla:
            # `reference X parm Y` exige que Y ya sea una topologia conocida por
            # cpptraj, no una ruta cualquiera. La referencia es el sistema
            # solvatado completo y la trayectoria es el soluto, asi que son dos
            # topologias distintas y las dos tienen que estar cargadas.
            L.append(f"parm {c.topologies[c.arms[key].topology]} [refparm]")
        L.append(f"trajin {ad.solute_traj}")
        if ref:
            L.append(f"reference {ref} parm [refparm] [ref]")
            rr = "ref [ref]"
        else:
            rr = "first"
        L += [
            "",
            "# RMSD: cuanto se ha alejado la estructura del punto de partida. Se dan",
            "# tres mascaras porque miden cosas distintas: el esqueleto mide el",
            "# plegamiento global, los CA lo mismo con menos ruido, y el ligando",
            "# mide si se ha movido dentro del sitio.",
            f"rms rmsd_bb {rr} {m['backbone']} out {d / f'rmsd_{key}.dat'} mass nofit",
            f"rms rmsd_ca {rr} {m['ca']} out {d / f'rmsd_{key}.dat'} mass nofit",
        ]
        if m.get("ligand"):
            L.append(f"rms rmsd_lig {rr} {m['ligand']} out {d / f'rmsd_{key}.dat'} nofit")
        L += [
            "",
            "# RMSF por residuo: flexibilidad local. `byres` promedia por residuo;",
            "# `bfactor` lo escala a factores B para poder pintarlo en la estructura.",
            f"atomicfluct rmsf_ca out {d / f'rmsf_{key}.dat'} {m['ca']} byres",
            f"atomicfluct rmsf_bb_bf out {d / f'rmsf_bfactor_{key}.dat'} "
            f"{m['backbone']} byres bfactor",
            "",
            "# Radio de giro: compacidad global. Una subida sostenida es desplegamiento.",
            f"radgyr rg {m['protein']} out {d / f'rgyr_{key}.dat'} mass",
            "",
            "# SASA: superficie accesible al solvente.",
            "#   surf     = LCPO, aproximacion analitica por pares. ~0.02 s/frame.",
            "#   molsurf  = superficie de Connolly exacta. ~0.17 s/frame, 8 veces",
            "#              mas lenta, para una diferencia de pocos A^2 que ninguna",
            "#              conclusion de este pipeline distingue. Por eso el",
            "#              defecto es surf: en una trayectoria de 47 000 frames la",
            "#              diferencia son 16 minutos frente a 2.2 horas.",
        ]
        if sasa_alg.lower() != "none":
            L.append(f"{sasa_alg} sasa {m['protein']} out {d / f'sasa_{key}.dat'}")
        L += [
            "",
            "# Puentes de hidrogeno del soluto: integridad de la estructura",
            "# secundaria. `avgout` da la ocupacion y la vida media de cada puente.",
            "# NO se pide `series` por defecto: guardar la serie temporal de cada",
            "# puente son miles de vectores de longitud n_frames, y en una",
            "# trayectoria de decenas de miles de frames domina el coste de toda",
            "# esta etapa sin que el pipeline use ese dato para nada.",
            f"hbond hb {m['protein']} out {d / f'hbond_count_{key}.dat'} "
            f"avgout {d / f'hbond_avg_{key}.dat'}"
            + (" series" if hb_series else ""),
            "",
            "# Estructura secundaria (DSSP). Por defecto solo el resumen por",
            "# residuo; el mapa por frame es una matriz n_residuos x n_frames que",
            "# para trayectorias largas pesa cientos de MB y tarda mas que todo lo",
            "# demas junto.",
            f"secstruct ss {m['protein']} sumout {d / f'dssp_sum_{key}.dat'}"
            + (f" out {d / f'dssp_{key}.gnu'}" if dssp_frames else ""),
            "go", "quit", ""]
        return "\n".join(L)

    def _regions_script(self, key: str, ad) -> str:
        """
        RMSD de cada region funcional y de cada target_set por separado.

        Va en un script propio y no dentro del QC general por dos razones: es
        barato -`rms` cuesta 0.04 s por cada 300 frames, frente a los minutos
        que cuesta la SASA- y depende de listas que se editan a menudo
        (regiones, conjuntos de interes). Separarlo permite anadir una region
        nueva y recalcular solo esto.

        Todos los RMSD se miden con `nofit` sobre la trayectoria YA alineada
        globalmente: asi el numero mide cuanto se deforma esa region respecto
        del resto de la proteina, no cuanto se ha movido la proteina entera.
        """
        c, m = self.cfg, self.cfg.masks
        d = self.outdir
        ref = c.get("preprocess", "reference")
        L = [f"# --- RMSD por region, brazo '{key}' -------------------------",
             f"parm {ad.solute_top} [top]"]
        if ref:
            L.append(f"parm {c.topologies[c.arms[key].topology]} [refparm]")
        L.append(f"trajin {ad.solute_traj}")
        if ref:
            L.append(f"reference {ref} parm [refparm] [ref]")
            rr = "ref [ref]"
        else:
            rr = "first"
        out = d / f"rmsd_regions_{key}.dat"
        L.append("")
        for name, mask in (m.get("regions") or {}).items():
            safe = name.replace("-", "").replace(" ", "")
            L.append(f"rms reg_{safe} {rr} ({mask})&@CA out {out} mass nofit")
        for name, spec in (c["target_sets"] or {}).items():
            res = spec.get("residues") or []
            if len(res) < 2:
                continue
            mk = ":" + ",".join(str(r) for r in res)
            L.append(f"rms set_{name[:14]} {rr} {mk}&@CA out {out} mass nofit")
        L += ["", "go", "quit", ""]
        return "\n".join(L)

    def run_regions(self, armdata: dict, force: bool = False) -> dict:
        """RMSD por region y por conjunto de interes. Reanudable e independiente."""
        out = {}
        for key, ad in armdata.items():
            p = self.outdir / f"rmsd_regions_{key}.dat"
            if not (p.is_file() and not force):
                self.log.step(f"brazo '{key}': RMSD por region")
                try:
                    self.cp.run_script(self._regions_script(key, ad), self.outdir,
                                       f"qc_regions_{key}")
                except Exception as e:                           # noqa: BLE001
                    self.f.warn("QCS-06", f"brazo '{key}': el RMSD por region fallo",
                                detail=str(e)[:400])
                    continue
            if p.is_file():
                try:
                    arr = np.loadtxt(p, comments="#")
                    with open(p) as fh:
                        hdr = fh.readline().lstrip("#").split()
                    out[key] = {hdr[j]: arr[:, j] for j in range(1, arr.shape[1])}
                    self.data.setdefault(key, {})["regions"] = out[key]
                except (OSError, ValueError, IndexError):
                    pass
        return out

    def run(self, armdata: dict, force: bool = False) -> dict:
        for key, ad in armdata.items():
            # Reanudable: si ya estan los .dat de este brazo no se recalculan.
            # Importa porque rehacer solo las figuras es una operacion frecuente
            # y el SASA de una trayectoria larga cuesta minutos.
            sasa_alg = str(self.cfg.get("structural_qc", "sasa_method", default="none")).lower()
            if sasa_alg == "none":
                done = (self.outdir / f"rmsd_{key}.dat").is_file() and \
                       (self.outdir / f"rmsf_{key}.dat").is_file()
            else:
                done = (self.outdir / f"rmsd_{key}.dat").is_file() and \
                       (self.outdir / f"rmsf_{key}.dat").is_file() and \
                       (self.outdir / f"sasa_{key}.dat").is_file()
            if done and not force:
                self.log.info(f"brazo '{key}': QC estructural ya existe, se relee")
                self.data[key] = self._load(key, ad)
                self._check(key, ad, self.data[key])
                continue
            self.log.step(f"brazo '{key}': QC estructural")
            try:
                self.cp.run_script(self._script(key, ad), self.outdir, f"qc_{key}")
            except Exception as e:                               # noqa: BLE001
                self.f.warn("QCS-00", f"brazo '{key}': el QC estructural fallo",
                            detail=str(e)[:600])
                continue
            self.data[key] = self._load(key, ad)
            self._check(key, ad, self.data[key])
        if self.data:
            write_json(self.outdir / "structural_summary.json",
                       {k: {kk: (vv.tolist() if isinstance(vv, np.ndarray) and vv.size < 500
                                 else (float(np.nanmean(vv)) if isinstance(vv, np.ndarray) else vv))
                            for kk, vv in v.items()} for k, v in self.data.items()})
        return self.data

    def _load(self, key, ad) -> dict:
        out: dict = {}
        d = self.outdir

        def load(name, path):
            p = d / path
            if not p.is_file():
                return
            try:
                arr = np.loadtxt(p, comments="#")
            except (OSError, ValueError):
                return
            out[name] = arr

        load("rmsd", f"rmsd_{key}.dat")
        load("rmsf", f"rmsf_{key}.dat")
        load("rgyr", f"rgyr_{key}.dat")
        load("sasa", f"sasa_{key}.dat")
        load("hbond", f"hbond_count_{key}.dat")
        out["t_ana_ns"] = ad.t_ana_ns
        return out

    def _check(self, key, ad, dat):
        sl = ad.valid_slice()

        # --- RMSD: equilibrio y plateau ----------------------------------
        r = dat.get("rmsd")
        if r is not None and r.ndim == 2 and r.shape[1] >= 2:
            ca = r[:, 2] if r.shape[1] > 2 else r[:, 1]
            v = ca[sl][np.isfinite(ca[sl])]
            if v.size > 20:
                h = v.size // 2
                drift = float(v[h:].mean() - v[:h].mean())
                ev = {"RMSD medio (CA) [A]": round(float(v.mean()), 3),
                      "sd [A]": round(float(v.std()), 3),
                      "maximo [A]": round(float(v.max()), 3),
                      "deriva 2a mitad - 1a mitad [A]": round(drift, 3)}
                thr = float(self.cfg["discard"]["thresholds"]["rmsd_drift_A"])
                if abs(drift) > thr:
                    self.f.warn(
                        "QCS-01", f"brazo '{key}': el RMSD sigue derivando "
                                  f"({drift:+.2f} A entre mitades)",
                        detail=("El RMSD frente a la referencia no ha alcanzado un plateau: "
                                "la estructura sigue alejandose del punto de partida. "
                                "Promediar sobre toda la trayectoria mezcla entonces dos "
                                "poblaciones distintas, y los promedios no describen "
                                "ninguna de las dos."),
                        evidence=ev, comment="El paso de descarte te propondra una ventana.")
                else:
                    self.f.info("QCS-02", f"brazo '{key}': RMSD en plateau "
                                          f"({v.mean():.2f} ± {v.std():.2f} A)", evidence=ev)

        # --- RMSF: comparacion entre regiones -----------------------------
        rf = dat.get("rmsf")
        if rf is not None and rf.ndim == 2:
            self.f.info(
                "QCS-03", f"brazo '{key}': RMSF por residuo calculado",
                evidence={"RMSF medio [A]": round(float(np.nanmean(rf[:, 1])), 3),
                          "RMSF maximo [A]": round(float(np.nanmax(rf[:, 1])), 3),
                          "residuo mas movil": int(rf[np.nanargmax(rf[:, 1]), 0])})

        # --- radio de giro -------------------------------------------------
        rg = dat.get("rgyr")
        if rg is not None and rg.ndim == 2:
            v = rg[sl, 1]
            v = v[np.isfinite(v)]
            if v.size > 20:
                h = v.size // 2
                drift = float(v[h:].mean() - v[:h].mean())
                ev = {"Rg medio [A]": round(float(v.mean()), 3),
                      "sd [A]": round(float(v.std()), 3),
                      "deriva [A]": round(drift, 3)}
                if abs(drift) > 0.5:
                    self.f.warn(
                        "QCS-04", f"brazo '{key}': el radio de giro deriva "
                                  f"{drift:+.2f} A",
                        detail=("Una subida sostenida del radio de giro es expansion o "
                                "desplegamiento parcial; una bajada es compactacion. En "
                                "cualquier caso, no es una fluctuacion alrededor de un "
                                "estado."),
                        evidence=ev)
                else:
                    self.f.info("QCS-05", f"brazo '{key}': Rg estable "
                                          f"({v.mean():.2f} ± {v.std():.2f} A)", evidence=ev)


# --------------------------------------------------------------------------- #
#  sitio del metal
# --------------------------------------------------------------------------- #

class MetalSiteQC:
    """
    Coordinacion del cation a lo largo del tiempo.

    Estrategia: en vez de fijar de antemano que residuos coordinan el metal -que
    seria justo el tipo de dato cableado que este pipeline evita-, se identifican
    los atomos candidatos por su distancia al metal en la estructura de
    referencia y se siguen esos. Asi el analisis vale para cualquier sistema con
    cualquier cation.
    """

    def __init__(self, cfg: Config, findings: Findings, log: Log, cp: Cpptraj):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cp
        self.outdir = ensure_dir(cfg.stage_dir("03_quality_control") / "metal_site")
        self.ligands: list[tuple[int, str, str, float]] = []
        self.data: dict = {}

    def find_first_shell(self, shell_A: float = 2.8) -> list:
        """
        Localiza los atomos a menos de `shell_A` del metal en el primer frame de
        la trayectoria del brazo baseline. Devuelve
        [(resid, resname, atomname, distancia), ...].
        """
        c = self.cfg
        m = c.masks
        if not m.get("metal"):
            return []
        key = c.baseline_arm
        top = c.topologies[c.arms[key].topology]
        seg = c.arms[key].segments[0]
        # Sintaxis de mascara por distancia de cpptraj: `(<mascara><@<d>)` son los
        # atomos a menos de d angstrom de esa mascara. Se excluye el propio metal
        # y los hidrogenos, que no coordinan.
        script = (
            f"# Primera esfera de coordinacion del metal en el frame inicial.\n"
            f"# Se DETECTA por distancia; no se parte de una lista de residuos.\n"
            f"# Asi el analisis vale para cualquier cation de cualquier sistema.\n"
            f"parm {top}\n"
            f"trajin {seg.traj} 1 1\n"
            f"mask ({m['metal']}<@{shell_A})&!({m['metal']})&!@H= maskout "
            f"{self.outdir / 'first_shell_mask.dat'}\n"
            f"go\nquit\n")
        try:
            self.cp.run_script(script, self.outdir, "first_shell")
        except Exception as e:                                   # noqa: BLE001
            self.f.warn("QCM-00", "no pude detectar la primera esfera del metal",
                        detail=str(e)[:400])
            return []
        p = self.outdir / "first_shell_mask.dat"
        out = []
        if p.is_file():
            # Columnas que escribe `maskout`:
            #   Frame  AtomNum  Atom  ResNum  Res  MolNum
            #     0       1      2      3      4     5
            for line in p.read_text().split("\n"):
                col = line.split()
                if len(col) >= 6 and col[0].isdigit():
                    try:
                        out.append((int(col[3]), col[4], col[2], 0.0))
                    except (ValueError, IndexError):
                        continue
            # un mismo residuo puede aportar varios atomos; se conservan todos,
            # porque una coordinacion bidentada es informacion, no ruido
            out = sorted(set(out))
        self.ligands = out
        if out:
            self.f.info(
                "QCM-01", f"primera esfera del metal: {len(out)} atomos a menos de "
                          f"{shell_A} A",
                detail=("Detectada por distancia en el frame inicial del brazo baseline. "
                        "Estos son los atomos que se siguen a lo largo de todas las "
                        "trayectorias, en vez de una lista de residuos fijada a mano."),
                evidence={"atomos": ", ".join(f"{rn}{ri}@{an}" for ri, rn, an, _ in out),
                          "radio usado [A]": shell_A})
        else:
            self.f.warn("QCM-02", "no encontre atomos en la primera esfera del metal",
                        detail=(f"Ningun atomo pesado a menos de {shell_A} A del metal en el "
                                "frame inicial. O la mascara del metal no apunta a un cation, "
                                "o el radio es demasiado corto para este metal."),
                        evidence={"mascara del metal": self.cfg.masks.get("metal"),
                                  "radio [A]": shell_A})
        return out

    def run(self, armdata: dict, shell_A: float = 2.8, force: bool = False) -> dict:
        m = self.cfg.masks
        if not m.get("metal"):
            self.log.info("no hay mascara de metal: se salta el QC del sitio metalico")
            return {}
        if not self.ligands:
            self.find_first_shell(shell_A)
        for key, ad in armdata.items():
            traj = ad.full_traj or ad.solute_traj
            top = ad.full_top if ad.full_traj else ad.solute_top
            L = [f"# --- sitio del metal, brazo '{key}' ------------------------",
                 f"parm {top} [t]", f"trajin {traj}", ""]
            out = self.outdir / f"metal_dist_{key}.dat"
            for ri, rn, an, _ in self.ligands:
                L.append(f"distance d_{rn}{ri}_{an} {m['metal']} :{ri}@{an} out {out}")
            L += ["",
                  "# Aguas en la primera y segunda esfera de solvatacion del cation.",
                  "# Es la magnitud que revela un sitio metalico mal construido: si se",
                  "# armo sin las aguas cristalograficas de la primera esfera, el numero",
                  "# de aguas arranca por debajo del esperado y sube al reordenarse."]
            if ad.full_traj:
                L.append(f"watershell {m['metal']} out "
                         f"{self.outdir / f'metal_hydration_{key}.dat'} "
                         f"lower {shell_A} upper {shell_A + 1.6} noimage "
                         f"{m['solvent'].split(',')[0]} WS_metal")
            L += ["go", "quit", ""]
            if out.is_file() and not force:
                self.log.info(f"brazo '{key}': sitio del metal ya existe, se relee")
            else:
                try:
                    self.cp.run_script("\n".join(L), self.outdir, f"metal_{key}")
                except Exception as e:                           # noqa: BLE001
                    self.f.warn("QCM-03", f"brazo '{key}': el QC del sitio metalico fallo",
                                detail=str(e)[:500])
                    continue
            self.data[key] = self._check(key, ad, out)
        return self.data

    def _check(self, key, ad, distfile: Path) -> dict:
        if not distfile.is_file():
            return {}
        try:
            arr = np.loadtxt(distfile, comments="#")
        except (OSError, ValueError):
            return {}
        with open(distfile) as fh:
            hdr = fh.readline().lstrip("#").split()
        if arr.ndim < 2:
            return {}
        res = {}
        broke = []
        for j in range(1, arr.shape[1]):
            name = hdr[j] if j < len(hdr) else f"col{j}"
            v = arr[:, j]
            v = v[np.isfinite(v)]
            if not v.size:
                continue
            res[name] = {"mean": float(v.mean()), "sd": float(v.std()),
                         "min": float(v.min()), "max": float(v.max())}
            # un enlace de coordinacion que se rompe: media corta pero maximo largo
            if v[:max(1, v.size // 20)].mean() < 2.6 and v.max() > 4.0:
                first_break = int(np.argmax(v > 4.0))
                broke.append((name, first_break,
                              float(ad.t_ana_ns[min(first_break, ad.t_ana_ns.size - 1)])
                              if ad.t_ana_ns.size else float("nan")))
        if broke:
            self.f.warn(
                "QCM-04", f"brazo '{key}': {len(broke)} contacto(s) de la primera esfera "
                          f"del metal se rompen durante la trayectoria",
                detail=(
                    "Un atomo que empieza coordinando el cation y se aleja mas de 4 A ya no "
                    "esta en la primera esfera. Si ocurre en los primeros ns, lo habitual es "
                    "que sea un artefacto de construccion: un sitio metalico armado sin las "
                    "aguas de la primera esfera del cristal deja huecos que se llenan con "
                    "residuos vecinos, y el sistema se reordena en cuanto empieza la "
                    "dinamica. Ese transitorio es equilibracion, no dinamica del sitio, y "
                    "hay que descartarlo antes de interpretar nada del sitio de union."),
                evidence={f"{n} se rompe en": f"frame {fr}, t = {t:.1f} ns"
                          for n, fr, t in broke},
                source=str(distfile),
                comment="Usa el instante mas tardio de estos como suelo de la ventana a "
                        "descartar.")
        else:
            self.f.info("QCM-05", f"brazo '{key}': la primera esfera del metal se mantiene",
                        evidence={n: f"{v['mean']:.2f} ± {v['sd']:.2f} A"
                                  for n, v in list(res.items())[:8]})
        return res


# --------------------------------------------------------------------------- #
#  hidratacion
# --------------------------------------------------------------------------- #

class HydrationQC:
    """
    Aguas en las cavidades detectadas y en la capa de solvatacion.

    Por que importa: **una cavidad que se abre pero no se hidrata no es un sitio
    de union, es un hueco vacio.** La distincion decide si un bolsillo criptico
    es drugable o es un artefacto de empaquetamiento, y no se puede ver en la
    geometria sola.

    Se mide sobre la version del sistema COMPLETO, que conserva el solvente
    explicito. Esa version esta estriada, asi que la resolucion temporal es menor
    que la del resto del analisis; para el agua eso no es un problema, porque se
    reorganiza en decenas de ps y muestrear mas fino no aporta informacion
    independiente.
    """

    def __init__(self, cfg, findings: Findings, log: Log, cp: Cpptraj):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cp
        self.outdir = ensure_dir(cfg.stage_dir("03_quality_control") / "hydration")
        self.data: dict = {}

    def run(self, armdata: dict, gsites: list | None = None,
            force: bool = False) -> dict:
        """
        `gsites` son sitios GLOBALES (`pockets/crossarm.GlobalSite`).

        Antes se recibia el consenso por brazo y los ficheros se llamaban
        `hydration_site<n>_<brazo>.dat` con el numero LOCAL del sitio en ese
        brazo. Como esa numeracion no es comparable entre brazos, la figura
        acababa superponiendo en un mismo panel la hidratacion de dos cavidades
        distintas. Ahora la mascara es la misma en todos los brazos -el
        revestimiento de consenso del sitio global- y el fichero lleva su
        etiqueta `G<n>`.
        """
        m = self.cfg.masks
        solvent_res = m["solvent"].split(",")[0].lstrip(":")     # p.ej. 'WAT'
        # `watershell` compara cada molecula de disolvente con cada atomo de la
        # mascara, en cada frame. Con miles de aguas y una decena de mascaras
        # sale caro muy deprisa, y es el unico analisis del pipeline que puede
        # dominar el tiempo total sin aportar nada nuevo: el agua se reorganiza
        # en decenas de ps, asi que muestrear mas fino no da informacion
        # independiente. De ahi el stride propio y el tope de sitios.
        stride = max(1, int(self.cfg.get("hydration", "stride", default=5)))
        max_sites = int(self.cfg.get("hydration", "max_sites", default=4))
        noimg = "noimage " if self.cfg.get("hydration", "noimage", default=True) else ""
        for key, ad in armdata.items():
            if not ad.full_traj:
                self.f.warn(
                    "QCH-01", f"brazo '{key}': sin trayectoria con solvente, no hay "
                              f"analisis de hidratacion",
                    detail=("La version del sistema completo no se genero o fallo. La "
                            "hidratacion necesita el solvente explicito; el resto del "
                            "analisis no se ve afectado."))
                continue
            first = max(1, ad.discard_frames // ad.full_stride + 1)
            out = self.outdir / f"hydration_{key}.dat"
            if out.is_file() and not force:
                self.log.info(f"brazo '{key}': hidratacion ya existe, se relee")
                self.data[key] = self._load(key, 0)
                continue
            L = [f"# --- hidratacion, brazo '{key}' -----------------------------",
                 f"# stride {stride} sobre la version del sistema completo, que ya",
                 f"# venia estriada {ad.full_stride}x -> 1 frame cada "
                 f"{ad.full_stride * stride * ad.dt_ps / ad.full_stride:.0f} ps",
                 f"parm {ad.full_top} [t]",
                 f"trajin {ad.full_traj} {first} last {stride}", ""]

            # capa de solvatacion de la proteina: control global
            L += ["# Capa de solvatacion de la proteina. Es el control global: si esto",
                  "# cambia mucho entre brazos, la comparacion de hidratacion local no",
                  "# significa nada.",
                  "#",
                  "# Sintaxis de watershell:",
                  "#   <soluto> [out <fichero>] [lower <d>] [upper <d>] [noimage]",
                  "#           [<mascara de disolvente>] [<nombre del conjunto>]",
                  "# Los dos ultimos son POSICIONALES, sin palabra clave. Escribir",
                  "# `solventmask :WAT` hace que cpptraj tome 'solventmask' como la",
                  "# mascara de disolvente -que no selecciona nada- y ':WAT' como el",
                  "# nombre del conjunto, y la salida sale vacia sin error claro.",
                  "# El nombre propio ademas evita que varias acciones colisionen.",
                  "#",
                  "# `noimage`: la trayectoria ya paso por autoimage, asi que las",
                  "# moleculas estan reunidas y las aguas proximas al soluto estan en",
                  "# la imagen correcta. Aplicar la convencion de imagen minima otra",
                  "# vez da EL MISMO recuento -comprobado- y cuesta diez veces mas,",
                  "# porque cpptraj no usa lista de vecinos y compara cada agua con",
                  "# cada atomo del soluto imagen a imagen.",
                  f"watershell {m['protein']} out {out} lower 3.4 upper 5.0 "
                  f"{noimg}:{solvent_res} WS_prot", ""]

            # aguas dentro de cada sitio GLOBAL: misma mascara en todos los
            # brazos, para que los paneles de la figura sean comparables
            n_sites = 0
            for g in (gsites or [])[:max_sites]:
                res = g.core_lining
                if len(res) < 3:
                    continue
                rmask = ":" + ",".join(str(r) for r in res)
                n_sites += 1
                L += [f"# sitio {g.label}: aguas a menos de 3.5 A de su revestimiento",
                      f"#   revestimiento de consenso: {','.join(str(r) for r in res)}",
                      f"#   visto en: {', '.join(g.arms)}",
                      f"watershell {rmask} out "
                      f"{self.outdir / f'hydration_{g.label}_{key}.dat'} "
                      f"lower 3.5 upper 5.0 {noimg}:{solvent_res} "
                      f"WS_{g.label}"]
            L += ["", "go", "quit", ""]
            try:
                self.cp.run_script("\n".join(L), self.outdir, f"hydration_{key}")
            except Exception as e:                               # noqa: BLE001
                self.f.warn("QCH-02", f"brazo '{key}': el analisis de hidratacion fallo",
                            detail=str(e)[:500])
                continue
            self.data[key] = self._load(key, n_sites)
        if self.data:
            write_json(self.outdir / "hydration_summary.json", self.data)
        return self.data

    def _load(self, key, n_sites) -> dict:
        out = {}
        p = self.outdir / f"hydration_{key}.dat"
        if p.is_file():
            try:
                a = np.loadtxt(p, comments="#")
                # columnas: Frame  solvente[lower]  solvente[upper]
                if a.ndim == 2 and a.shape[1] >= 2:
                    v = a[:, 1]
                    out["capa_proteina"] = {"mean": float(v.mean()), "sd": float(v.std())}
                    self.f.info(
                        "QCH-03", f"brazo '{key}': {v.mean():.0f} ± {v.std():.0f} aguas "
                                  f"en la primera capa de solvatacion",
                        detail=("Control global de hidratacion. Sirve para comprobar que "
                                "los brazos son comparables antes de mirar la hidratacion "
                                "de un sitio concreto."),
                        evidence={"aguas a < 3.4 A [media]": round(float(v.mean()), 1),
                                  "sd": round(float(v.std()), 1),
                                  "frames": int(v.size)})
            except (OSError, ValueError):
                pass
        for f_ in sorted(self.outdir.glob(f"hydration_G*_{key}.dat")):
            try:
                a = np.loadtxt(f_, comments="#")
            except (OSError, ValueError):
                continue
            if a.ndim != 2 or a.shape[1] < 2:
                continue
            v = a[:, 1]
            sid = f_.stem.split("_")[1]          # 'hydration_G3_cmd' -> 'G3'
            out[f"sitio_{sid}"] = {"mean": float(v.mean()), "sd": float(v.std()),
                                   "max": float(v.max()), "frac_dry": float((v < 1).mean())}
            if float((v < 1).mean()) > 0.5:
                self.f.info(
                    "QCH-04", f"brazo '{key}' sitio {sid}: seco en el "
                              f"{100*float((v<1).mean()):.0f}% de los frames",
                    detail=("Una cavidad que se abre pero no admite agua no es un sitio de "
                            "union: es un hueco de empaquetamiento. La hidratacion es lo "
                            "que separa un bolsillo criptico drugable de un artefacto "
                            "geometrico."),
                    evidence={"aguas medias": round(float(v.mean()), 2),
                              "maximo": int(v.max()),
                              "frames sin agua [%]": round(100*float((v<1).mean()), 1)})
        return out


# --------------------------------------------------------------------------- #
#  estructuras representativas
# --------------------------------------------------------------------------- #

class Representatives:
    """
    Extrae los PDB que hay que mirar a ojo.

    Tres familias, porque contestan preguntas distintas:
      - representante de cada cluster: "como es el estado tipico"
      - estructura de referencia: el punto de partida, para comparar
      - extremos: el frame con el sitio MAS abierto de cada coordenada de
        apertura. Es el que hay que ensenar si quieres argumentar que un
        bolsillo se abre, y el que se usaria para acoplamiento molecular.
    """

    def __init__(self, cfg, findings: Findings, log: Log, cp: Cpptraj):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cp
        self.outdir = ensure_dir(cfg.stage_dir("14_representatives"))
        self.written: list = []

    def run(self, armdata: dict, clustering: dict | None = None,
            pocket_series: dict | None = None) -> list:
        import shutil as _sh

        # 1. representantes de cluster, que cpptraj ya escribio
        for arm, info in (clustering or {}).items():
            d = Path(info.get("dir", ""))
            for p in sorted(d.glob("rep.c*.pdb")):
                dst = self.outdir / f"cluster_{arm}_{p.stem.split('.')[-1]}.pdb"
                _sh.copyfile(p, dst)
                self.written.append(dst)

        # 2. extremos de apertura
        #
        # Una coordenada por sitio, no las tres: las tres miden la misma
        # apertura desde angulos distintos, asi que sus frames extremos son casi
        # siempre el mismo o vecinos. Extraerlas todas multiplica por tres los
        # ficheros y las llamadas a cpptraj sin anadir estructuras distintas.
        seen_sites: set = set()
        for arm, series in (pocket_series or {}).items():
            ad = armdata[arm]
            for name, y in list(series.items()):
                if not name.endswith("__series") or "_CA" not in name:
                    continue
                # Tag por SITIO, no por familia. `name.split("_OC")[0]` daba
                # "MAN" para los tres pares manuales -MAN_OC1_..., MAN_OC2_...-,
                # asi que dos de los tres se descartaban en silencio como si
                # fueran el mismo sitio. Se corta solo el sufijo _OC<k> propio
                # de las coordenadas derivadas.
                m_ = re.match(r"^(G\d+)_OC\d+_", name)
                site_tag = (arm, m_.group(1) if m_ else name.replace("__series", ""))
                if site_tag in seen_sites:
                    continue
                seen_sites.add(site_tag)
                y = np.asarray(y)
                if y.size < 10:
                    continue
                base = name.replace("__series", "")
                for tag, idx in (("max_open", int(np.argmax(y))),
                                 ("min_open", int(np.argmin(y)))):
                    frame = ad.discard_frames + idx + 1
                    dst = self.outdir / f"{tag}_{arm}_{base}.pdb"
                    script = (f"# frame de {tag} para la coordenada {base}\n"
                              f"# valor = {float(y[idx]):.2f} A en el frame {frame}\n"
                              f"parm {ad.solute_top}\n"
                              f"trajin {ad.solute_traj} {frame} {frame}\n"
                              f"trajout {dst} pdb\n"
                              f"go\nquit\n")
                    try:
                        self.cp.run_script(script, self.outdir, f"rep_{tag}_{arm}_{base}")
                        self.written.append(dst)
                    except Exception:                            # noqa: BLE001
                        continue
        if self.written:
            self.f.info(
                "REP-01", f"{len(self.written)} estructuras representativas extraidas",
                detail=("Representantes de cada cluster y, por cada coordenada de apertura, "
                        "el frame mas abierto y el mas cerrado. El mas abierto es el que "
                        "usarias para acoplamiento molecular si quisieras explotar el "
                        "bolsillo."),
                evidence={"directorio": str(self.outdir),
                          "ficheros": len(self.written)})
            self.log.ok(f"representantes -> {self.outdir}")
        return self.written
