"""
Decision sobre que ventana inicial descartar de cada brazo.

Filosofia: el pipeline MIDE y PROPONE; quien ejecuta DECIDE. No se descarta nada
por su cuenta, y la decision queda escrita con su justificacion para que aparezca
en el informe.

Se buscan tres senales, y se propone descartar hasta la mas tardia de las tres:

  1. RMSD frente a la referencia. Se recorre en bloques y se busca el primer
     bloque a partir del cual la media deja de subir mas que el umbral. Antes de
     ese punto la estructura todavia se esta alejando del punto de partida.

  2. <dV> en los brazos GaMD. Con parametros de boost fijos, <dV> debe ser
     estacionario. Si deriva, o el boost no estaba equilibrado o el sistema
     todavia relaja hacia otra region de energia potencial.

  3. Rotura de contactos de la primera esfera del metal. Un sitio metalico
     construido sin las aguas de la primera esfera se reordena en los primeros
     nanosegundos. Ese reordenamiento es equilibracion, no dinamica, y es el
     unico de los tres que da una fecha exacta en vez de una tendencia.

Si ninguna senal se dispara no se pregunta nada: molestar con una decision que no
hace falta tomar es tan malo como tomarla en silencio.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .config import Config
from .interactive import Interaction
from .util import Findings, Log, table, write_json


@dataclass
class DiscardProposal:
    arm: str
    reasons: list[tuple[str, float, str]]     # (senal, ns propuestos, explicacion)
    proposed_ns: float
    total_ns: float
    evidence: dict

    @property
    def has_signal(self) -> bool:
        return bool(self.reasons)

    @property
    def frac(self) -> float:
        return self.proposed_ns / self.total_ns if self.total_ns else 0.0


class DiscardDecider:
    def __init__(self, cfg: Config, findings: Findings, log: Log, ia: Interaction):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.ia = ia
        self.decisions: dict[str, float] = {}

    # ------------------------------------------------------------------ #
    #  medir
    # ------------------------------------------------------------------ #

    def _first_stationary_block(self, y: np.ndarray, dt_ns: float,
                                block_ns: float, thr: float) -> float | None:
        """
        Primer instante a partir del cual la serie ya se parece a su valor final.

        Se parte la serie en bloques de `block_ns` y se compara la media de cada
        bloque con la media de la SEGUNDA MITAD de la serie, que se toma como el
        valor convergido. Se devuelve el inicio del primer bloque a partir del
        cual todos los bloques se quedan dentro de `thr` de ese valor.

        Se compara contra el valor final y no entre bloques consecutivos porque
        el criterio de "saltos consecutivos pequenos" es muy fragil al ruido: un
        unico salto grande cerca del final empuja el corte hasta el final de la
        trayectoria, y acaba proponiendo tirar el 90% de los datos por una
        fluctuacion. Comparar contra el valor convergido mide lo que de verdad
        importa, que es desde cuando la serie ya esta donde va a quedarse.
        """
        y = np.asarray(y, dtype=float)
        y = y[np.isfinite(y)]
        n_per = max(5, int(block_ns / dt_ns)) if dt_ns > 0 else 50
        nb = y.size // n_per
        if nb < 4:
            return None
        means = np.array([y[i * n_per:(i + 1) * n_per].mean() for i in range(nb)])
        target = float(y[y.size // 2:].mean())
        dev = np.abs(means - target)
        if dev[0] <= thr:                      # ya arranca convergido
            return 0.0
        for k in range(nb):
            if np.all(dev[k:] <= thr):
                # no tiene sentido proponer tirar casi todo: si el criterio
                # exige mas de la mitad de la trayectoria, la serie no converge
                # y lo que procede es decirlo, no recortar.
                if k >= nb // 2:
                    return None
                return k * n_per * dt_ns
        return None

    def analyse(self, armdata: dict, structural=None, metal=None) -> dict[str, DiscardProposal]:
        th = self.cfg["discard"]["thresholds"]
        block_ns = float(th["block_ns"])
        rmsd_thr = float(th["rmsd_drift_A"])
        dv_thr = float(th["dv_drift_frac"])
        props: dict[str, DiscardProposal] = {}

        for key, ad in armdata.items():
            reasons: list[tuple[str, float, str]] = []
            ev: dict = {"longitud del brazo [ns]": round(ad.length_ns, 1),
                        "ps por frame": ad.dt_ps}
            dt_ns = ad.dt_ps / 1000.0

            # --- 1. RMSD ---------------------------------------------------
            r = (structural or {}).get(key, {}).get("rmsd")
            if r is not None and getattr(r, "ndim", 0) == 2 and r.shape[1] >= 2:
                ca = r[:, 2] if r.shape[1] > 2 else r[:, 1]
                t = self._first_stationary_block(ca, dt_ns, block_ns, rmsd_thr)
                ev["RMSD medio [A]"] = round(float(np.nanmean(ca)), 3)
                if t is None and ca.size > 200:
                    ev["RMSD"] = ("NO converge: ningun tramo inicial explica la deriva. "
                                  "Recortar no arregla esto")
                if t and t > 0:
                    reasons.append((
                        "RMSD", t,
                        f"El RMSD frente a la referencia sigue subiendo mas de "
                        f"{rmsd_thr} A entre bloques de {block_ns:g} ns hasta t = "
                        f"{t:.1f} ns. Antes de ese punto la estructura aun se esta "
                        f"alejando del estado de partida, asi que esos frames no "
                        f"pertenecen a la misma distribucion que el resto."))
                    ev["RMSD se estabiliza en [ns]"] = round(t, 1)
                else:
                    ev["RMSD"] = "estacionario desde el principio"

            # --- 2. dV -----------------------------------------------------
            if ad.dV is not None and ad.dV.size > 50:
                dv = ad.dV
                m = float(np.mean(dv))
                t = self._first_stationary_block(dv, dt_ns, block_ns,
                                                 dv_thr * abs(m) if m else dv_thr)
                ev["<dV> [kcal/mol]"] = round(m, 3)
                if t is None and dv.size > 200:
                    ev["<dV>"] = ("NO converge: la deriva no se concentra al principio. "
                                  "Recortar la ventana inicial no lo arregla")
                if t and t > 0:
                    reasons.append((
                        "dV", t,
                        f"El boost medio deriva mas de un {100 * dv_thr:.0f}% entre "
                        f"bloques hasta t = {t:.1f} ns. Con parametros de boost fijos "
                        f"<dV> deberia ser estacionario; que no lo sea significa que el "
                        f"sistema todavia esta cambiando de region de energia potencial, "
                        f"o que la etapa de equilibrado del boost se quedo corta."))
                    ev["<dV> se estabiliza en [ns]"] = round(t, 1)
                else:
                    ev["<dV>"] = "estacionario desde el principio"

            # --- 3. sitio del metal ----------------------------------------
            mm = (metal or {}).get(key) or {}
            latest = 0.0
            broken = []
            for name, st in mm.items():
                if not isinstance(st, dict):
                    continue
                if st.get("mean", 0) and st.get("max", 0) > 4.0 and st["mean"] < 3.2:
                    broken.append(name)
            if broken:
                # la fecha exacta la aporta el QC del metal; aqui basta con avisar
                ev["contactos del metal que se rompen"] = ", ".join(broken[:6])
                reasons.append((
                    "sitio del metal", latest,
                    "Al menos un contacto de la primera esfera del cation se rompe "
                    "durante la trayectoria. Si ocurre pronto suele ser un artefacto de "
                    "construccion del sitio (por ejemplo, armado sin las aguas "
                    "cristalograficas de la primera esfera) que se deshace en cuanto "
                    "empieza la dinamica. Mira la figura del sitio del metal para leer "
                    "el instante exacto y ajustar la ventana a mano."))

            proposed = max([t for _, t, _ in reasons], default=0.0)
            props[key] = DiscardProposal(arm=key, reasons=reasons,
                                         proposed_ns=proposed,
                                         total_ns=ad.length_ns, evidence=ev)
        return props

    # ------------------------------------------------------------------ #
    #  decidir
    # ------------------------------------------------------------------ #

    def decide(self, armdata: dict, props: dict[str, DiscardProposal]) -> dict[str, float]:
        mode = self.cfg["discard"]["mode"]

        if mode == "none":
            for k in armdata:
                self.decisions[k] = 0.0
            self.f.info("DSC-01", "no se descarta ninguna ventana inicial",
                        detail="discard.mode = none en el config.")
            return self._apply(armdata)

        if mode == "fixed":
            fixed = self.cfg["discard"]["fixed_ns"] or {}
            for k in armdata:
                self.decisions[k] = float(fixed.get(k, 0.0))
            self.f.info("DSC-02", "ventanas descartadas fijadas en el config",
                        evidence={f"{k} [ns]": v for k, v in self.decisions.items()},
                        source=str(self.cfg.path))
            return self._apply(armdata)

        # --- interactivo -----------------------------------------------
        with_signal = {k: p for k, p in props.items() if p.has_signal}
        if not with_signal:
            for k in armdata:
                self.decisions[k] = 0.0
            self.f.info(
                "DSC-03", "ninguna senal de no-estacionariedad: no se descarta nada",
                detail=("Se comprobaron el RMSD frente a la referencia, la estacionariedad "
                        "del boost en los brazos GaMD y la integridad de la primera esfera "
                        "del cation. Ninguno se salio de su umbral, asi que no hay razon "
                        "para tirar frames y no se pregunta."),
                evidence={f"{k}": p.evidence for k, p in props.items()})
            self.log.ok("no hace falta descartar ventana en ningun brazo")
            return self._apply(armdata)

        self.ia.banner(
            "Ventana inicial a descartar",
            "Se detecto al menos un brazo cuyo comienzo no pertenece a la misma "
            "distribucion que el resto. Se propone una ventana a descartar por brazo; "
            "la decision es tuya y queda registrada en el informe.")

        for key, p in props.items():
            if not p.has_signal:
                self.decisions[key] = 0.0
                self.log.ok(f"brazo '{key}': sin senal, no se descarta nada")
                continue

            ev = dict(p.evidence)
            ev["propuesta [ns]"] = round(p.proposed_ns, 1)
            ev["equivale a [% del brazo]"] = round(100 * p.frac, 1)
            explanation = "\n\n".join(
                f"[{name}]  {why}" for name, _, why in p.reasons)
            choice = self.ia.problem(
                f"DSC:{key}", f"el brazo '{key}' no arranca estacionario",
                ev, explanation,
                [("aceptar la propuesta",
                  f"descartar los primeros {p.proposed_ns:.1f} ns "
                  f"({100 * p.frac:.0f}% del brazo). Es la opcion segura."),
                 ("escribir otra ventana",
                  "indicar a mano cuantos ns descartar, si prefieres otro criterio "
                  "o has visto algo en las figuras"),
                 ("no descartar nada",
                  "conservar el brazo entero. Los promedios mezclaran el transitorio "
                  "con el resto: valido si lo que te interesa es justamente el "
                  "transitorio")],
                default=0)
            if choice == "aceptar la propuesta":
                ns = p.proposed_ns
            elif choice == "no descartar nada":
                ns = 0.0
            else:
                ns = self.ia.ask_float(
                    f"ns a descartar del brazo '{key}'", p.proposed_ns, "ns",
                    lo=0.0, hi=max(0.0, p.total_ns * 0.9))
            self.decisions[key] = float(ns)

            self.f.info(
                "DSC-04", f"brazo '{key}': se descartan los primeros {ns:.1f} ns",
                detail=("Decision tomada en el paso interactivo de descarte. "
                        + ("Coincide con la propuesta automatica."
                           if abs(ns - p.proposed_ns) < 1e-6 else
                           f"La propuesta automatica era {p.proposed_ns:.1f} ns.")),
                evidence=ev | {"decidido [ns]": round(ns, 1),
                               "senales que se dispararon":
                                   ", ".join(n for n, _, _ in p.reasons)})
        return self._apply(armdata)

    def _apply(self, armdata: dict) -> dict[str, float]:
        rows = []
        for key, ad in armdata.items():
            ns = self.decisions.get(key, 0.0)
            ad.discard_frames = int(round(ns * 1000.0 / ad.dt_ps)) if ad.dt_ps else 0
            ad.discard_frames = min(ad.discard_frames, max(0, ad.n_frames - 10))
            rows.append([key, f"{ad.length_ns:.1f}", f"{ns:.1f}", ad.discard_frames,
                         ad.n_valid, f"{ad.n_valid * ad.dt_ps / 1000:.1f}"])
        txt = table(rows, ["brazo", "total [ns]", "descartado [ns]", "frames fuera",
                           "frames validos", "ventana valida [ns]"],
                    align="lrrrrr")
        self.log.info("")
        self.log.raw(txt)
        out = self.cfg.stage_dir("01_provenance") / "discard_decisions.json"
        write_json(out, {"mode": self.cfg["discard"]["mode"],
                         "decisions_ns": self.decisions,
                         "applied": {k: {"discard_frames": v.discard_frames,
                                         "n_valid": v.n_valid,
                                         "valid_ns": v.n_valid * v.dt_ps / 1000}
                                     for k, v in armdata.items()}})
        return self.decisions
