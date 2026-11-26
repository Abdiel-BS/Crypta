"""
Identidad de los sitios ENTRE BRAZOS.

El problema que resuelve
------------------------
El consenso (`consensus.py`) agrupa detecciones DENTRO de un brazo y numera los
sitios resultantes 1, 2, 3... por evidencia. Esa numeracion es INTERNA de cada
brazo: el `sitio 1` de la cMD y el `sitio 1` de la GaMD no tienen por que ser el
mismo bolsillo, y de hecho casi nunca lo son, porque el orden depende de cuantos
metodos vieron cada sitio en ese brazo concreto.

Cualquier cosa que cruce brazos usando el numero de sitio -una figura con un
panel por sitio, un fichero `hydration_site2_<brazo>.dat`, una coordenada de
apertura llamada `S2_OC1`- esta comparando bolsillos distintos y presentandolos
como el mismo. Ese es el error que este modulo elimina.

Que hace
--------
Empareja los sitios de todos los brazos en SITIOS GLOBALES, etiquetados `G1,
G2, ...`. Dos sitios de brazos distintos son el mismo sitio global si sus
centros estan cerca y sus revestimientos coinciden, con los mismos criterios
-y los mismos umbrales por defecto- que usa el consenso dentro de un brazo.

El emparejamiento es por LIDER CODICIOSO, igual que el consenso, y con una
restriccion adicional: **un sitio global contiene como mucho un sitio por
brazo**. Sin esa restriccion dos cavidades vecinas del mismo brazo acabarian
fundidas por transitividad, que es justamente el fallo del enlace simple.

Que se gana
-----------
1. Se puede decir "el bolsillo G7 tiene persistencia 12 % en cMD y 62 % en GaMD",
   que es la afirmacion que justifica todo el estudio, y que con la numeracion
   por brazo no se podia ni formular.
2. Las coordenadas de apertura se derivan UNA vez por sitio global y se miden
   IGUALES en todos los brazos, asi que sus series son superponibles.
3. La hidratacion, los renders y los representantes dejan de mezclar brazos.

Que NO se puede concluir de aqui
--------------------------------
Que un sitio aparezca en un brazo y no en otro puede deberse al muestreo, pero
tambien a que los brazos no comparten Hamiltoniano ni ensemble (avisos HAM-04 y
ENS-01). La comparacion entre brazos es una observacion, no una atribucion
causal al metodo de muestreo; se declara asi en las figuras y en el informe.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..util import Findings, Log, ensure_dir, table, write_json
from .anatomy import Annotation, annotate
from .consensus import Site, jaccard, merge_two_sites


@dataclass
class GlobalSite:
    """Un bolsillo seguido a traves de los brazos."""
    gid: int
    members: dict[str, Site] = field(default_factory=dict)   # brazo -> sitio
    center: tuple[float, float, float] = (0.0, 0.0, 0.0)
    lining_freq: dict[int, float] = field(default_factory=dict)
    # Orden canonico de brazos (el del config). Sin esto `arms` sale en el orden
    # en que cada brazo se fue emparejando, que depende de la evidencia y hace
    # que la misma lista aparezca barajada distinta en cada sitio.
    arm_order: list[str] = field(default_factory=list)
    # Anotacion anatomica difusa (anatomy.annotate) y revestimiento canonico.
    # Las rellena CrossArm tras el emparejamiento; None/[] si no hubo mapa.
    anatomy: Annotation | None = None
    core_lining_canon: list[int | None] = field(default_factory=list)
    merged_from: list[str] = field(default_factory=list)   # dedup: gids absorbidos

    # -------------------------------------------------------------- #

    @property
    def label(self) -> str:
        return f"G{self.gid}"

    @property
    def arms(self) -> list[str]:
        if self.arm_order:
            return [a for a in self.arm_order if a in self.members]
        return list(self.members)

    @property
    def n_arms(self) -> int:
        return len(self.members)

    @property
    def methods(self) -> list[str]:
        return sorted({m for s in self.members.values() for m in s.methods})

    @property
    def max_methods(self) -> int:
        return max((len(s.methods) for s in self.members.values()), default=0)

    @property
    def core_lining(self) -> list[int]:
        """
        Revestimiento de consenso: residuos que revisten el sitio en al menos la
        mitad de las detecciones, promediando los brazos con igual peso.

        Se promedian los brazos y no las detecciones porque el brazo GaMD tiene
        cinco veces mas frames que la cMD: pesar por deteccion haria que el
        revestimiento "de consenso" fuese en la practica el de la GaMD sola.
        """
        return sorted([r for r, v in self.lining_freq.items() if v >= 0.5])

    def persistence(self, arm: str) -> float:
        s = self.members.get(arm)
        return s.persistence if s else 0.0

    def volume(self, arm: str) -> float:
        s = self.members.get(arm)
        return s.volume_mean if s else 0.0

    def crypticity(self, arm: str) -> float:
        s = self.members.get(arm)
        return s.crypticity if s else 0.0

    def site_id(self, arm: str) -> int | None:
        s = self.members.get(arm)
        return s.site_id if s else None

    @property
    def overlaps(self) -> dict:
        """Solapamiento con los conjuntos de interes, del brazo mejor soportado."""
        if not self.members:
            return {}
        best = max(self.members.values(),
                   key=lambda s: (len(s.methods), s.persistence))
        return best.overlaps

    def as_dict(self) -> dict:
        return {
            "gid": self.gid, "label": self.label,
            "center": [round(float(x), 2) for x in self.center],
            "n_arms": self.n_arms, "arms": self.arms,
            "methods": self.methods,
            "persistence_kind": {a: s.persistence_kind
                                 for a, s in self.members.items()},
            "core_lining": self.core_lining,
            "lining_freq": {int(k): round(float(v), 3)
                            for k, v in sorted(self.lining_freq.items())},
            "per_arm": {
                a: {"site_id": s.site_id, "methods": s.methods,
                    "persistence_kind": s.persistence_kind,
                    "n_methods": len(s.methods),
                    "persistence": round(s.persistence, 4),
                    "volume_mean": round(s.volume_mean, 1),
                    "volume_sd": round(s.volume_sd, 1),
                    "volume_p90": round(s.volume_p90, 1),
                    "crypticity": round(s.crypticity, 3),
                    "core_lining": s.core_lining,
                    "center": [round(float(x), 2) for x in s.center]}
                for a, s in self.members.items()},
            "overlaps": self.overlaps,
            "core_lining_canon": self.core_lining_canon or None,
            "anatomy": self.anatomy.as_dict() if self.anatomy else None,
            "merged_from": self.merged_from or None,
        }


class CrossArm:
    """Empareja los sitios de todos los brazos y describe lo que cambia."""

    def __init__(self, cfg, findings: Findings, log: Log,
                 canon=None, refs: dict | None = None):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.canon = canon                 # CanonicalMap | None
        self.refs = refs or {}             # bolsillos de referencia (anatomy.py)
        self.outdir = ensure_dir(cfg.stage_dir("08_pockets") / "consensus")
        self.globals: list[GlobalSite] = []

    # ------------------------------------------------------------------ #

    def build(self, sites: dict[str, list[Site]]) -> list[GlobalSite]:
        cc = self.cfg["pockets"]["consensus"]
        xa = self.cfg.get("pockets", "cross_arm", default={}) or {}
        # Por defecto, los mismos umbrales que dentro de un brazo. Se permite
        # relajarlos porque entre brazos el centro de un mismo bolsillo se
        # desplaza mas: cambian el Hamiltoniano, el ensemble y el muestreo.
        dmax = float(xa.get("max_center_dist_A", cc["max_center_dist_A"]))
        jmin = float(xa.get("min_jaccard", cc["min_jaccard"]))
        d2max = dmax * dmax

        # Se recorren todos los sitios de todos los brazos ordenados por
        # evidencia, para que el representante de cada sitio global sea el sitio
        # mejor soportado y no un fragmento marginal de un brazo cualquiera.
        pool: list[tuple[str, Site]] = [(a, s) for a, sl in sites.items() for s in sl]
        pool.sort(key=lambda t: (-len(t[1].methods), -t[1].persistence,
                                 -t[1].volume_mean))

        gs: list[GlobalSite] = []
        centers: list[np.ndarray] = []
        counts: list[int] = []
        lin_sum: list[dict[int, float]] = []       # residuo -> suma de frecuencias

        for arm, s in pool:
            pt = np.asarray(s.center, dtype=float)
            core = set(s.core_lining)
            if not core:
                continue
            best, best_j = -1, 0.0
            for k, g in enumerate(gs):
                if arm in g.members:
                    # un sitio global tiene como mucho un sitio por brazo
                    continue
                if float(np.sum((centers[k] - pt) ** 2)) > d2max:
                    continue
                gcore = {r for r, v in lin_sum[k].items() if v / counts[k] >= 0.5}
                jj = jaccard(core, gcore) if gcore else 0.0
                if jj >= jmin and jj > best_j:
                    best, best_j = k, jj
            if best < 0:
                g = GlobalSite(gid=0, members={arm: s},
                               center=tuple(float(x) for x in pt))
                gs.append(g)
                centers.append(pt.copy())
                counts.append(1)
                lin_sum.append(dict(s.lining_freq))
            else:
                gs[best].members[arm] = s
                counts[best] += 1
                centers[best] += (pt - centers[best]) / counts[best]
                gs[best].center = tuple(float(x) for x in centers[best])
                for r, v in s.lining_freq.items():
                    lin_sum[best][r] = lin_sum[best].get(r, 0.0) + v

        order_arms = list(sites)
        for k, g in enumerate(gs):
            g.lining_freq = {r: v / counts[k] for r, v in sorted(lin_sum[k].items())}
            g.arm_order = order_arms

        # Dedup GLOBAL: dos G<n> con (casi) el mismo revestimiento son el mismo
        # bolsillo partido por el emparejamiento, no dos bolsillos. Se fusionan
        # ANTES de asignar etiquetas, para que G1..Gn salgan ya limpias.
        jmerge = float(cc.get("merge_jaccard", 0.75))
        gs, n_merges = self._dedupe(gs, jmerge)
        if n_merges:
            self.f.info(
                "PKT-08", f"{n_merges} fusion(es) de sitios globales casi-duplicados "
                          f"(Jaccard >= {jmerge})",
                detail=("Filas del ranking global con los mismos residuos se fusionaron "
                        "en un unico sitio de consenso: miembros unidos brazo a brazo, "
                        "frecuencias de revestimiento promediadas por brazo y "
                        "estadisticas recalculadas. Umbral: "
                        "pockets.consensus.merge_jaccard."))

        # Orden final: primero los que ven mas brazos, luego mas metodos, luego
        # los mas persistentes. Es el orden en que un lector querria leerlos.
        gs.sort(key=lambda g: (-g.n_arms, -g.max_methods,
                               -max((s.persistence for s in g.members.values()),
                                    default=0.0)))
        for i, g in enumerate(gs, 1):
            g.gid = i

        # Anotacion anatomica difusa, sobre numeracion CANONICA si hay mapa.
        th = self.cfg.get("anatomy", "thresholds", default=None)
        for g in gs:
            core = set(g.core_lining)
            if self.canon:
                g.core_lining_canon = self.canon.to_canon(g.core_lining)
                core = self.canon.canon_set(core)
            if self.refs:
                g.anatomy = annotate(core, self.refs, th)
        self.globals = gs
        self._emit(sites)
        self._write(sites)
        return gs

    def _dedupe(self, gs: list[GlobalSite], jthr: float) -> tuple[list[GlobalSite], int]:
        """Funde sitios globales con revestimiento casi identico (J >= jthr)."""
        n_merges = 0
        changed = True
        while changed:
            changed = False
            out: list[GlobalSite] = []
            for g in gs:
                core = set(g.core_lining)
                hit = next((k for k, h in enumerate(out)
                            if core and jaccard(core, set(h.core_lining)) >= jthr),
                           None)
                if hit is None:
                    out.append(g)
                    continue
                h = out[hit]
                # miembros: union brazo a brazo; si ambos tienen el brazo, se
                # fusionan los dos sitios locales (merge_two_sites)
                for arm, s in g.members.items():
                    h.members[arm] = (merge_two_sites(h.members[arm], s)
                                      if arm in h.members else s)
                # revestimiento de consenso: media por brazo con igual peso,
                # igual criterio que en build()
                lin: dict[int, float] = {}
                for s in h.members.values():
                    for r, v in s.lining_freq.items():
                        lin[r] = lin.get(r, 0.0) + v
                h.lining_freq = {r: v / len(h.members)
                                 for r, v in sorted(lin.items())}
                ctrs = np.array([s.center for s in h.members.values()])
                h.center = tuple(float(x) for x in ctrs.mean(axis=0))
                # en este punto aun no hay etiquetas G<n>: se registra el sitio
                # absorbido por sus ids locales (brazo:sitio)
                h.merged_from.append(
                    "+".join(f"{a}:s{s.site_id}" for a, s in g.members.items()))
                n_merges += 1
                changed = True
            gs = out
        return gs, n_merges

    # ------------------------------------------------------------------ #

    def top(self, n: int, min_arms: int = 1) -> list[GlobalSite]:
        """Los n sitios globales mas soportados, para las etapas caras."""
        return [g for g in self.globals if g.n_arms >= min_arms][:n]

    def by_label(self, label: str) -> GlobalSite | None:
        return next((g for g in self.globals if g.label == label), None)

    # ------------------------------------------------------------------ #

    def _arm_order(self, sites: dict) -> list[str]:
        return list(sites)

    def _emit(self, sites: dict):
        arms = self._arm_order(sites)
        if not self.globals:
            return
        shared = [g for g in self.globals if g.n_arms == len(arms)]
        self.f.info(
            "PKT-04", f"{len(self.globals)} sitios globales; {len(shared)} presentes "
                      f"en los {len(arms)} brazos",
            detail=("Un sitio global es el mismo bolsillo seguido a traves de los brazos: "
                    "se emparejan por centro y revestimiento con los mismos criterios que "
                    "el consenso dentro de un brazo. Hasta aqui la numeracion de sitios era "
                    "INTERNA de cada brazo -el sitio 1 de la cMD no es el sitio 1 de la "
                    "GaMD-, asi que ninguna comparacion entre brazos por numero de sitio "
                    "era valida. La etiqueta global G<n> si lo es."),
            evidence={g.label: (f"{g.n_arms}/{len(arms)} brazos | "
                                + " ".join(f"{a}:{100 * g.persistence(a):.0f}%"
                                           for a in arms if a in g.members))
                      for g in self.globals[:10]})

        # El resultado que justifica el estudio: que bolsillos ve mas la GaMD.
        base = self.cfg.baseline_arm
        gamd_arms = [a for a in arms if a in self.cfg.gamd_arms]
        if base in arms and gamd_arms:
            ga = gamd_arms[0]
            gains = []
            for g in self.globals:
                pb, pg = g.persistence(base), g.persistence(ga)
                if pg - pb >= 0.15 and pg >= 0.20:
                    gains.append((pg - pb, g, pb, pg))
            gains.sort(key=lambda t: -t[0])
            for dp, g, pb, pg in gains[:6]:
                self.f.info(
                    "PKT-06", f"sitio {g.label}: persistencia {100 * pb:.0f}% en "
                              f"'{base}' -> {100 * pg:.0f}% en '{ga}'",
                    detail=("El mismo bolsillo, emparejado por centro y revestimiento, se "
                            "abre en una fraccion mucho mayor de los frames del brazo "
                            "acelerado. Es lo que se esperaria de un sitio criptico cuyo "
                            "cuello de botella es una barrera energetica.\n"
                            "OJO con la atribucion: estos brazos tampoco comparten "
                            "Hamiltoniano ni ensemble (avisos HAM-04 y ENS-01), asi que la "
                            "diferencia no se puede asignar limpiamente al boost. Es una "
                            "observacion, no una relacion causal."),
                    evidence={
                        "residuos del nucleo": ", ".join(str(r) for r in g.core_lining),
                        f"persistencia {base} [%]": round(100 * pb, 1),
                        f"persistencia {ga} [%]": round(100 * pg, 1),
                        f"volumen medio {base} [A^3]": round(g.volume(base), 1),
                        f"volumen medio {ga} [A^3]": round(g.volume(ga), 1),
                        "metodos que lo ven": ", ".join(g.methods),
                        "sitio local por brazo": ", ".join(
                            f"{a}={g.site_id(a)}" for a in g.arms)})

            only_gamd = [g for g in self.globals
                         if ga in g.members and base not in g.members
                         and g.persistence(ga) >= 0.20 and g.max_methods >= 2]
            if only_gamd:
                self.f.info(
                    "PKT-07", f"{len(only_gamd)} sitio(s) que solo aparecen en '{ga}'",
                    detail=("Cavidades que ningun detector encuentra en el brazo de "
                            "referencia y que en el acelerado son persistentes y las ven "
                            "al menos dos metodos. Son las candidatas mas claras a "
                            "bolsillo criptico, y tambien las que mas hay que verificar: "
                            "un sitio que solo existe con boost puede ser una cavidad "
                            "real rara vez visitada o una distorsion del muestreo."),
                    evidence={g.label: (f"persistencia {100 * g.persistence(ga):.0f}% | "
                                        f"V = {g.volume(ga):.0f} A^3 | "
                                        f"{', '.join(g.methods)} | "
                                        f"res {','.join(str(r) for r in g.core_lining[:12])}")
                              for g in only_gamd[:8]})

    # ------------------------------------------------------------------ #

    def rows(self, sites: dict) -> tuple[list, list]:
        """Filas y cabecera de la tabla de sitios globales."""
        arms = self._arm_order(sites)
        head = ["global", "brazos", "metodos", "n"]
        for a in arms:
            head += [f"{a}:sitio", f"{a}:persist", f"{a}:V"]
        head += ["cript.max", "clasificacion", "solapa con",
                 "revestimiento de consenso"]
        rows = []
        for g in self.globals:
            best_ov = ""
            if g.overlaps:
                nm, ov = max(g.overlaps.items(), key=lambda kv: kv[1]["jaccard"])
                if ov["jaccard"] > 0.05:
                    best_ov = f"{nm} (J={ov['jaccard']})"
            r = [g.label, f"{g.n_arms}/{len(arms)}", ", ".join(g.methods),
                 g.max_methods]
            for a in arms:
                if a in g.members:
                    r += [g.site_id(a), f"{100 * g.persistence(a):.0f}%",
                          f"{g.volume(a):.0f}"]
                else:
                    r += ["-", "-", "-"]
            lin = (self.canon.fmt(g.core_lining[:14]) if self.canon
                   else ",".join(str(x) for x in g.core_lining[:14]))
            r += [f"{max((g.crypticity(a) for a in g.arms), default=0):.2f}",
                  g.anatomy.label if g.anatomy else "-",
                  best_ov,
                  lin + ("..." if len(g.core_lining) > 14 else "")]
            rows.append(r)
        return rows, head

    def table_text(self, sites: dict) -> str:
        rows, head = self.rows(sites)
        arms = self._arm_order(sites)
        align = "llll" + "rrr" * len(arms) + "rlll"
        return table(rows, head, align=align)

    def _write(self, sites: dict):
        write_json(self.outdir / "global_sites.json",
                   [g.as_dict() for g in self.globals])
        arms = self._arm_order(sites)
        (self.outdir / "global_sites.txt").write_text(
            "SITIOS GLOBALES: el mismo bolsillo seguido a traves de los brazos\n"
            "\n"
            "La columna '<brazo> sitio' da el numero LOCAL que ese bolsillo tiene\n"
            "dentro del consenso de ese brazo. Esos numeros no son comparables\n"
            "entre brazos; la etiqueta G<n> si lo es, y es la que usan las figuras,\n"
            "las coordenadas de apertura y el analisis de hidratacion.\n"
            "\n"
            "'-' significa que ningun detector encontro ese bolsillo en ese brazo,\n"
            "no que se midiera cero.\n"
            "\n"
            "Los brazos no comparten Hamiltoniano ni ensemble (HAM-04, ENS-01): una\n"
            "diferencia de persistencia entre brazos es una observacion, no una\n"
            "atribucion al metodo de muestreo.\n"
            "\n"
            + ("El revestimiento esta en numeracion CANONICA (alineamiento de la\n"
               "secuencia de la topologia contra la WT); un '*' marca resids sin\n"
               "equivalente canonico. 'clasificacion' es la anotacion anatomica\n"
               "difusa contra los bolsillos de referencia (A-F + Nucleotido):\n"
               "overlap de Szymkiewicz-Simpson; detalle en global_sites.json.\n\n"
               if self.canon else
               "AVISO: no hubo mapa canonico de residuos; el revestimiento esta en\n"
               "numeracion de la TOPOLOGIA.\n\n")
            + self.table_text(sites) + "\n",
            encoding="utf-8")
        self.log.ok(f"sitios globales ({len(self.globals)}) -> "
                    f"{self.outdir / 'global_sites.txt'}")
