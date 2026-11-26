"""
Consenso entre detectores.

Problema: cada metodo devuelve cavidades por frame, con centros que se mueven y
volumenes que fluctuan. Para hablar de "un bolsillo" hay que agrupar todas esas
detecciones en SITIOS persistentes, y despues preguntar cuantos metodos ven cada
sitio.

Como se agrupa
--------------
Dos detecciones son del mismo sitio si (a) sus centros estan a menos de
`max_center_dist_A` y (b) comparten al menos `min_jaccard` de sus residuos de
revestimiento. Se exigen las dos porque cada una falla por su lado: solo por
distancia, dos cavidades vecinas separadas por una pared se funden; solo por
residuos, dos bolsas en extremos opuestos de una helice larga pueden compartir
residuos sin ser el mismo sitio.

El agrupamiento es por LIDER CODICIOSO: cada deteccion se compara con el
representante de cada sitio ya abierto, y el representante se actualiza de forma
incremental. Se probo antes con enlace simple sobre el grafo de detecciones
compatibles y no vale: encadena. Con miles de detecciones repartidas por la
superficie siempre existe una cadena de vecinos compatibles que une dos
bolsillos opuestos, y todo acaba en un unico sitio gigante cuyo revestimiento
"presente en mas de la mitad de las detecciones" es el conjunto vacio. El
representante incremental conserva la propiedad que motivaba el enlace simple
-un bolsillo criptico se DESPLAZA al abrirse y debe seguir acumulando en el
mismo sitio- sin heredar el encadenamiento. El detalle esta en `_link`.

LA NUMERACION DE SITIOS ES INTERNA DE CADA BRAZO
------------------------------------------------
`sites_<brazo>.txt` numera 1, 2, 3... por evidencia DENTRO de ese brazo. El
sitio 1 de un brazo y el sitio 1 de otro no son el mismo bolsillo. Para comparar
brazos hay que pasar por `crossarm.py`, que empareja los sitios y les pone una
etiqueta global G<n>; es la unica etiqueta con la que se puede decir "este
bolsillo se abre mas en la GaMD que en la cMD".

Que se reporta de cada sitio
----------------------------
  persistencia   fraccion de los frames muestreados en los que aparece. Es la
                 magnitud que define lo criptico: un sitio con persistencia 1.0
                 esta siempre abierto (no es criptico, es un bolsillo normal);
                 uno con persistencia 0.05 aparece y desaparece.
  n_metodos      cuantos detectores independientes lo ven
  volumen        distribucion, no solo la media: un bolsillo criptico tiene una
                 distribucion ancha o bimodal
  revestimiento  residuos con su frecuencia de aparicion
  solapamiento   con cada target_set del config, medido a posteriori
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..util import Findings, Log, ensure_dir, table, write_json
from .base import Cavity, DetectionResult


def jaccard(a: set, b: set) -> float:
    if not a and not b:
        return 0.0
    return len(a & b) / len(a | b)


def merge_two_sites(a: "Site", b: "Site") -> "Site":
    """
    Fusion POST-HOC de dos sitios casi identicos (dedup por Jaccard alto).

    Es una fusion de resumenes, no de detecciones crudas: las frecuencias de
    revestimiento y el volumen se combinan pesando por numero de detecciones,
    los frames se unen, y la persistencia por metodo toma el maximo (los
    conjuntos de frames de dos casi-duplicados solapan casi del todo, asi que
    el maximo es la mejor cota disponible sin re-barrer las cavidades).
    """
    n = a.n_detections + b.n_detections
    wa, wb = a.n_detections / n, b.n_detections / n
    lin = {r: wa * a.lining_freq.get(r, 0.0) + wb * b.lining_freq.get(r, 0.0)
           for r in set(a.lining_freq) | set(b.lining_freq)}
    frames = sorted(set(a.frames) | set(b.frames))
    per_meth = {m: max(a.per_method_persistence.get(m, 0.0),
                       b.per_method_persistence.get(m, 0.0))
                for m in set(a.per_method_persistence) | set(b.per_method_persistence)}
    vmean = wa * a.volume_mean + wb * b.volume_mean
    # varianza combinada de la mezcla, no media de sd: conserva la anchura real
    var = (wa * (a.volume_sd ** 2 + a.volume_mean ** 2)
           + wb * (b.volume_sd ** 2 + b.volume_mean ** 2) - vmean ** 2)
    ctr = tuple(float(wa * x + wb * y) for x, y in zip(a.center, b.center))
    return Site(
        site_id=min(a.site_id, b.site_id), arm=a.arm,
        methods=sorted(set(a.methods) | set(b.methods)),
        n_detections=n,
        n_frames_seen=len(frames) if frames else max(a.n_frames_seen, b.n_frames_seen),
        n_frames_total=max(a.n_frames_total, b.n_frames_total),
        center=ctr, center_sd=max(a.center_sd, b.center_sd),
        volume_mean=float(vmean), volume_sd=float(np.sqrt(max(var, 0.0))),
        volume_max=max(a.volume_max, b.volume_max),
        volume_p90=max(a.volume_p90, b.volume_p90),
        lining_freq=dict(sorted(lin.items())),
        per_method_persistence=per_meth, frames=frames,
    )


def dedupe_sites(sites: list["Site"], jthr: float) -> tuple[list["Site"], int]:
    """
    Funde sitios cuyo revestimiento nuclear tiene Jaccard >= `jthr`.

    Resuelve el sintoma de "dos filas del ranking con exactamente los mismos
    residuos": detecciones del mismo bolsillo que el lider codicioso dejo en
    grupos separados (p. ej. porque el centro oscila mas que max_center_dist).
    Es deliberadamente POSTERIOR al agrupamiento geometrico: con jthr alto
    (0.75 por defecto) solo funde casi-duplicados, nunca vecinos.

    Devuelve (sitios, n_fusiones). Itera hasta estabilizar.
    """
    merged = list(sites)
    n_merges = 0
    changed = True
    while changed:
        changed = False
        out: list[Site] = []
        for s in merged:
            core = set(s.core_lining)
            hit = next((k for k, t in enumerate(out)
                        if core and jaccard(core, set(t.core_lining)) >= jthr), None)
            if hit is None:
                out.append(s)
            else:
                out[hit] = merge_two_sites(out[hit], s)
                n_merges += 1
                changed = True
        merged = out
    return merged, n_merges


@dataclass
class Site:
    """Un sitio persistente: la agrupacion de muchas detecciones."""
    site_id: int
    arm: str
    methods: list[str]
    n_detections: int
    n_frames_seen: int
    n_frames_total: int
    center: tuple[float, float, float]
    center_sd: float
    volume_mean: float
    volume_sd: float
    volume_max: float
    volume_p90: float
    lining_freq: dict[int, float]
    per_method_persistence: dict[str, float]
    overlaps: dict[str, dict] = field(default_factory=dict)
    frames: list[int] = field(default_factory=list)

    # Metodos que NO devuelven deteccion por frame: su "persistencia" es la
    # frecuencia media de un mapa acumulado sobre el ensemble. Mide lo mismo
    # conceptualmente, pero no es la misma magnitud y no se puede meter en el
    # mismo maximo sin decirlo.
    ENSEMBLE_METHODS = ("mdpocket",)

    @property
    def persistence(self) -> float:
        """
        Fraccion del tiempo en que el sitio existe.

        Se toma el MAXIMO de las persistencias por metodo y no la media: cada
        detector tiene su propia sensibilidad, y que uno no vea un sitio no
        significa que no este. La media castigaria a los sitios que solo detecta
        bien el metodo mas sensible, que son justamente los mas cripticos.

        El maximo se toma solo entre los metodos que detectan POR FRAME. La
        frecuencia del mapa de mdpocket se usa unicamente cuando no hay ningun
        metodo por frame que vea el sitio, y entonces `persistence_kind` lo
        declara: mezclar las dos magnitudes en un mismo maximo daria a un sitio
        visto solo por mdpocket una persistencia que parece medida en frames y
        no lo es.
        """
        pf = {m: v for m, v in self.per_method_persistence.items()
              if m not in self.ENSEMBLE_METHODS}
        if pf:
            return max(pf.values())
        if self.per_method_persistence:
            return max(self.per_method_persistence.values())
        return self.n_frames_seen / max(1, self.n_frames_total)

    @property
    def persistence_kind(self) -> str:
        """'por frame' o 'frecuencia de mapa'. Va al JSON y a la tabla."""
        pf = [m for m in self.per_method_persistence
              if m not in self.ENSEMBLE_METHODS]
        return "por frame" if pf else "frecuencia de mapa"

    @property
    def core_lining(self) -> list[int]:
        """Residuos presentes en al menos la mitad de las detecciones."""
        return sorted([r for r, f in self.lining_freq.items() if f >= 0.5])

    @property
    def crypticity(self) -> float:
        """
        Indice de criptidad, entre 0 y 1.

        Un sitio es tanto mas criptico cuanto MENOS constante es: si esta
        siempre presente no es criptico, y si no aparece nunca no es un sitio.
        El maximo esta en persistencia intermedia. Se combina con la variabilidad
        relativa del volumen, que capta el sitio que existe siempre pero se abre
        y se cierra.
        """
        p = self.persistence
        openness = 4.0 * p * (1.0 - p)                 # maximo en p = 0.5
        var = (self.volume_sd / self.volume_mean) if self.volume_mean > 0 else 0.0
        return float(np.clip(0.6 * openness + 0.4 * min(var, 1.0), 0.0, 1.0))


class Consensus:
    def __init__(self, cfg, findings: Findings, log: Log, canon=None):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.canon = canon        # CanonicalMap | None (ver pockets/canonical.py)
        self.outdir = ensure_dir(cfg.stage_dir("08_pockets") / "consensus")
        self.sites: dict[str, list[Site]] = {}

    # ------------------------------------------------------------------ #

    def build(self, results: dict[str, list[DetectionResult]]) -> dict[str, list[Site]]:
        """`results` es {brazo: [DetectionResult por metodo]}."""
        cc = self.cfg["pockets"]["consensus"]
        dmax = float(cc["max_center_dist_A"])
        jmin = float(cc["min_jaccard"])
        for arm, dets in results.items():
            cavs: list[Cavity] = []
            n_total = 0
            methods_present = []
            n_by_method: dict[str, int] = {}
            for d in dets:
                cavs.extend(d.cavities)
                n_total = max(n_total, d.n_frames)
                n_by_method[d.method] = d.n_frames
                if d.cavities:
                    methods_present.append(d.method)
            if not cavs:
                self.f.warn("PKT-00", f"brazo '{arm}': ningun detector encontro cavidades",
                            detail=("Ningun metodo devolvio cavidad alguna. O los umbrales "
                                    "son demasiado estrictos, o la seleccion de atomos que "
                                    "recibieron los detectores no es lo que se pensaba."))
                continue
            labels = self._link(cavs, dmax, jmin)
            self.sites[arm] = self._summarise(arm, cavs, labels, n_total,
                                              sorted(set(methods_present)),
                                              n_by_method)
        self._emit()
        self._write()
        return self.sites

    def _link(self, cavs: list[Cavity], dmax: float, jmin: float) -> np.ndarray:
        """
        Agrupa detecciones en sitios por LIDER CODICIOSO, no por enlace simple.

        El enlace simple encadena: con miles de detecciones repartidas por la
        superficie siempre existe una cadena de vecinos compatibles que conecta
        dos bolsillos opuestos, y todo acaba en un unico grupo gigante cuyo
        revestimiento "presente en mas de la mitad de las detecciones" es el
        conjunto vacio. Es exactamente lo que ocurre al pasar de una prueba de
        12 frames a una corrida de 47 000.

        El lider codicioso compara cada deteccion con el REPRESENTANTE de cada
        sitio ya abierto, no con cualquier miembro, asi que no hay cadenas. El
        representante se actualiza de forma incremental -centro como media
        movil, revestimiento como conjunto de residuos frecuentes-, de modo que
        un bolsillo que se DESPLAZA al abrirse sigue acumulando en el mismo
        sitio; esa era la propiedad que motivaba el enlace simple y se conserva.

        Las detecciones se recorren de mayor a menor volumen para que el
        representante de cada sitio sea una deteccion bien definida y no un
        fragmento marginal.
        """
        n = len(cavs)
        if n == 0:
            return np.array([], dtype=int)
        order = sorted(range(n), key=lambda i: -cavs[i].volume)
        centers: list[np.ndarray] = []      # centro acumulado de cada sitio
        counts: list[int] = []              # detecciones asignadas
        linings: list[dict] = []            # residuo -> veces visto
        labels = np.full(n, -1, dtype=int)
        d2max = dmax * dmax

        for idx in order:
            c = cavs[idx]
            pt = np.asarray(c.center, dtype=float)
            lin = set(c.lining)
            best, best_j = -1, 0.0
            for k, ctr in enumerate(centers):
                if float(np.sum((ctr - pt) ** 2)) > d2max:
                    continue
                # revestimiento representativo: residuos vistos en al menos la
                # mitad de las detecciones ya asignadas a ese sitio
                core = {r for r, v in linings[k].items() if v >= max(1, counts[k] // 2)}
                jj = jaccard(lin, core) if core else 0.0
                if jj >= jmin and jj > best_j:
                    best, best_j = k, jj
            if best < 0:
                centers.append(pt.copy())
                counts.append(1)
                linings.append({r: 1 for r in lin})
                labels[idx] = len(centers) - 1
            else:
                counts[best] += 1
                centers[best] += (pt - centers[best]) / counts[best]
                for r in lin:
                    linings[best][r] = linings[best].get(r, 0) + 1
                labels[idx] = best
        return labels

    def _summarise(self, arm: str, cavs: list[Cavity], labels: np.ndarray,
                   n_total: int, methods_present: list[str],
                   n_by_method: dict | None = None) -> list[Site]:
        n_by_method = n_by_method or {}
        cc = self.cfg["pockets"]["consensus"]
        min_methods = int(cc["min_methods"])
        min_persist = float(cc["min_persistence"])
        sites = []
        for lab in sorted(set(labels.tolist())):
            sel = [c for c, l in zip(cavs, labels) if l == lab]
            centers = np.array([c.center for c in sel])
            vols = np.array([c.volume for c in sel])
            frames = sorted({c.frame for c in sel if c.frame >= 0})
            meths = sorted({c.method for c in sel})
            lin_count: dict[int, int] = {}
            for c in sel:
                for r in set(c.lining):
                    lin_count[r] = lin_count.get(r, 0) + 1
            lin_freq = {r: v / len(sel) for r, v in sorted(lin_count.items())}
            # Persistencia POR METODO: cada detector muestrea su propio numero
            # de frames, asi que dividir todos por el maximo global daria
            # persistencias falsamente bajas a los que muestrearon menos.
            # mdpocket es un caso aparte: no devuelve deteccion por frame sino
            # un mapa de frecuencia sobre el ensemble, y su propia frecuencia
            # media ES la persistencia de ese sitio.
            per_meth = {}
            for m in meths:
                sub = [c for c in sel if c.method == m]
                if all(c.frame < 0 for c in sub):
                    per_meth[m] = float(np.mean([c.extra.get("mean_frequency", 0.0)
                                                 for c in sub]))
                else:
                    nm = n_by_method.get(m, n_total)
                    per_meth[m] = len({c.frame for c in sub if c.frame >= 0}) / max(1, nm)
            sites.append(Site(
                site_id=0, arm=arm, methods=meths, n_detections=len(sel),
                n_frames_seen=len(frames), n_frames_total=n_total,
                center=tuple(float(x) for x in centers.mean(axis=0)),
                center_sd=float(np.linalg.norm(centers.std(axis=0))),
                volume_mean=float(vols.mean()), volume_sd=float(vols.std()),
                volume_max=float(vols.max()), volume_p90=float(np.percentile(vols, 90)),
                lining_freq=lin_freq, per_method_persistence=per_meth,
                frames=frames,
            ))
        # dedup post-hoc: el lider codicioso puede dejar el mismo bolsillo en
        # dos grupos si su centro oscila; aqui se funden los casi-duplicados
        jmerge = float(cc.get("merge_jaccard", 0.75))
        sites, n_merges = dedupe_sites(sites, jmerge)
        if n_merges:
            self.f.info(
                "PKT-08", f"brazo '{arm}': {n_merges} fusion(es) de sitios "
                          f"casi-duplicados (Jaccard >= {jmerge})",
                detail=("Dos filas del ranking con (casi) los mismos residuos son el "
                        "mismo bolsillo partido por el agrupamiento geometrico, no dos "
                        "bolsillos. Se fusionan a posteriori y se recalculan frecuencias "
                        "de revestimiento, volumen y frames; el umbral es "
                        "pockets.consensus.merge_jaccard."))
        # ordenar por evidencia: primero los que ven mas metodos, luego persistencia
        sites.sort(key=lambda s: (-len(s.methods), -s.persistence, -s.volume_mean))
        for i, s in enumerate(sites, 1):
            s.site_id = i
        self._overlaps(sites)
        return [s for s in sites
                if len(s.methods) >= min_methods or s.persistence >= min_persist]

    def _overlaps(self, sites: list[Site]):
        """Solapamiento con cada target_set. A POSTERIORI, nunca como entrada."""
        for s in sites:
            core = set(s.core_lining)
            for name, spec in (self.cfg["target_sets"] or {}).items():
                tgt = set(spec.get("residues") or [])
                if not tgt:
                    continue
                inter = core & tgt
                s.overlaps[name] = {
                    "n_target": len(tgt), "n_core_lining": len(core),
                    "n_shared": len(inter),
                    "jaccard": round(jaccard(core, tgt), 3),
                    "frac_of_target": round(len(inter) / len(tgt), 3),
                    "shared_residues": sorted(inter),
                }

    # ------------------------------------------------------------------ #

    def _emit(self):
        cc = self.cfg["pockets"]["consensus"]
        for arm, sites in self.sites.items():
            if not sites:
                continue
            multi = [s for s in sites if len(s.methods) >= int(cc["min_methods"])]
            self.f.info(
                "PKT-01", f"brazo '{arm}': {len(sites)} sitios retenidos, "
                          f"{len(multi)} vistos por {cc['min_methods']}+ metodos",
                detail=("Un sitio es la agrupacion de todas las detecciones compatibles en "
                        "posicion y revestimiento. La confianza de un sitio la da el numero "
                        "de metodos independientes que lo ven, no su volumen."),
                evidence={f"sitio {s.site_id}":
                          f"{', '.join(s.methods)} | persistencia {100 * s.persistence:.0f}% | "
                          f"V = {s.volume_mean:.0f} ± {s.volume_sd:.0f} A^3 | "
                          f"{len(s.core_lining)} residuos"
                          for s in sites[:8]})

            for s in sites[:5]:
                if s.crypticity > 0.5 and len(s.methods) >= 2:
                    self.f.info(
                        "PKT-02", f"brazo '{arm}' sitio {s.site_id}: comportamiento criptico "
                                  f"(indice {s.crypticity:.2f})",
                        detail=("El sitio ni esta siempre presente ni ausente: aparece en una "
                                "fraccion intermedia de los frames y su volumen fluctua. Esa "
                                "es la definicion operativa de bolsillo criptico. Que lo vean "
                                f"{len(s.methods)} metodos independientes lo hace mas dificil "
                                "de atribuir a un artefacto de un algoritmo concreto."),
                        evidence={
                            "metodos que lo ven": ", ".join(s.methods),
                            "persistencia [%]": round(100 * s.persistence, 1),
                            "volumen medio [A^3]": round(s.volume_mean, 1),
                            "sd del volumen [A^3]": round(s.volume_sd, 1),
                            "volumen p90 [A^3]": round(s.volume_p90, 1),
                            "residuos del nucleo": ", ".join(str(r) for r in s.core_lining),
                            "centro [A]": ", ".join(f"{x:.1f}" for x in s.center)})

                for name, ov in s.overlaps.items():
                    if ov["jaccard"] >= 0.3:
                        self.f.info(
                            "PKT-03", f"brazo '{arm}' sitio {s.site_id} solapa con el "
                                      f"conjunto '{name}' (Jaccard {ov['jaccard']})",
                            detail=("Medido DESPUES de detectar: el conjunto no intervino en "
                                    "la deteccion. Un solapamiento alto significa que el "
                                    "detector, barriendo la proteina entera, encontro por su "
                                    "cuenta el sitio que ese conjunto describe."),
                            evidence=ov)

    def _write(self):
        for arm, sites in self.sites.items():
            write_json(self.outdir / f"sites_{arm}.json",
                       [dict(vars(s), persistence=s.persistence,
                             persistence_kind=s.persistence_kind,
                             core_lining=s.core_lining, crypticity=s.crypticity,
                             core_lining_canon=(self.canon.to_canon(s.core_lining)
                                                if self.canon else None))
                        for s in sites])
            rows = []
            for s in sites:
                lin = (self.canon.fmt(s.core_lining[:14]) if self.canon
                       else ",".join(str(r) for r in s.core_lining[:14]))
                rows.append([
                    s.site_id, ", ".join(s.methods), len(s.methods),
                    f"{100 * s.persistence:.0f}%",
                    f"{s.volume_mean:.0f} ± {s.volume_sd:.0f}",
                    f"{s.volume_p90:.0f}",
                    f"{s.crypticity:.2f}",
                    len(s.core_lining),
                    lin + ("..." if len(s.core_lining) > 14 else ""),
                ])
            (self.outdir / f"sites_{arm}.txt").write_text(
                f"Sitios detectados en el brazo '{arm}'\n"
                "\n"
                "AVISO: esta numeracion es INTERNA de este brazo. El 'sitio 1' de\n"
                "otro brazo no es el mismo bolsillo. Para comparar entre brazos usa\n"
                "global_sites.txt, que empareja los sitios y les da una etiqueta G<n>.\n"
                "\n"
                "persistencia = fraccion de frames muestreados en que aparece\n"
                "               (mdpocket no detecta por frame: cuando un sitio solo\n"
                "                lo ve el, su persistencia es la frecuencia media de\n"
                "                su mapa sobre el ensemble; el JSON lo declara en\n"
                "                persistence_kind)\n"
                "criptidad    = 0.6*4p(1-p) + 0.4*CV(volumen); alto = aparece y "
                "desaparece o cambia mucho de tamano\n"
                "revestimiento = residuos presentes en >= 50% de las detecciones"
                + ("\n                (numeracion CANONICA por alineamiento; un '*' marca\n"
                   "                 resids de topologia sin equivalente canonico)"
                   if self.canon else
                   "\n                (numeracion de la TOPOLOGIA: no hubo mapa canonico)")
                + "\n\n"
                + table(rows, ["sitio", "metodos", "n", "persist.", "V [A^3]",
                               "V p90", "criptidad", "n_res", "revestimiento"],
                        align="rlrrlrrrl") + "\n",
                encoding="utf-8")
        self.log.ok(f"consenso de sitios -> {self.outdir}")

    def table_text(self, arm: str) -> str:
        sites = self.sites.get(arm, [])
        rows = [[s.site_id, ", ".join(s.methods), f"{100 * s.persistence:.0f}%",
                 f"{s.volume_mean:.0f}", f"{s.crypticity:.2f}",
                 ",".join(str(r) for r in s.core_lining[:12])] for s in sites]
        return table(rows, ["sitio", "metodos", "persist.", "V [A^3]", "cript.",
                            "revestimiento"], align="rlrrrl")
