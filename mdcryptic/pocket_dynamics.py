"""
Dinamica de los bolsillos DETECTADOS.

La diferencia con el analisis anterior de este proyecto esta aqui: las
coordenadas de apertura no se escriben a mano, se DERIVAN de los residuos de
revestimiento de cada sitio que hayan encontrado los detectores.

Procedimiento, por sitio:

  1. Se toman los Ca de los residuos del nucleo del revestimiento (los presentes
     en al menos la mitad de las detecciones).
  2. Se descompone esa nube por SVD. El primer vector singular es la direccion de
     maxima extension de la cavidad; el signo de la proyeccion sobre el separa
     los residuos en dos PAREDES.
  3. Se buscan pares inter-pared que esten EN CONTACTO en la estructura de
     referencia (distancia minima entre atomos pesados por debajo del corte) y
     que ademas esten SEPARADOS EN SECUENCIA. Las dos condiciones importan:

       - en contacto: un par que ya esta lejos puede alejarse mas por simple
         deriva, asi que su distancia no distingue apertura de ruido;
       - separados en secuencia: dos residuos consecutivos estan a ~3.8 A de
         Ca a Ca SIEMPRE, porque los une el enlace peptidico. Su distancia no
         puede cambiar, asi que como coordenada de apertura no mide nada.
         Es el modo de fallo silencioso de este paso: la descomposicion por SVD
         puede colocarlos en paredes opuestas por el signo de su proyeccion, y
         sin este filtro entrarian como "coordenada de apertura" perfectamente
         plausible que en realidad es una constante.
  4. Se sigue la distancia de esos pares a lo largo de cada brazo, mas el radio
     de giro y la SASA del conjunto del revestimiento.

Asi la definicion de "apertura" la fija la geometria del sitio encontrado, no una
eleccion previa, y el mismo codigo funciona para cualquier sitio de cualquier
proteina.

UNA SOLA DEFINICION PARA TODOS LOS BRAZOS
-----------------------------------------
Las coordenadas se derivan de los SITIOS GLOBALES (`pockets/crossarm.py`) y de
la estructura de referencia comun, no del consenso de cada brazo por separado.
Es una diferencia de fondo, no de forma: la numeracion de sitios del consenso es
interna de cada brazo, asi que derivar por brazo daba a un mismo bolsillo un
nombre distinto en cada uno -y a bolsillos distintos el mismo nombre-, y sus
series no se podian superponer. Al derivarlas una vez y medirlas identicas en
todos los brazos, la comparacion cMD / GaMD de la figura de apertura es una
comparacion de la misma distancia entre los mismos dos residuos.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .util import Cpptraj, Findings, Log, ensure_dir, table, write_json


@dataclass
class OpeningCoord:
    name: str
    res_a: int
    res_b: int
    d_ca_ref: float
    d_min_ref: float
    wall_a: str
    wall_b: str


@dataclass
class SiteGeometry:
    """
    Geometria de apertura de un sitio GLOBAL.

    No lleva brazo: la geometria se decide una sola vez sobre la estructura de
    referencia comun y se mide igual en todos los brazos. `arms` solo registra
    en cuales de ellos algun detector encontro el sitio, que es informacion para
    interpretar la serie -no una restriccion sobre donde se mide-.
    """
    site_id: int
    label: str
    arms: list[str]
    residues: list[int]
    wall_a: list[int]
    wall_b: list[int]
    singular_values: list[float]
    coords: list[OpeningCoord] = field(default_factory=list)


class PocketDynamics:
    def __init__(self, cfg, findings: Findings, log: Log, cp: Cpptraj):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cp
        self.outdir = ensure_dir(cfg.stage_dir("09_pocket_dynamics"))
        # Una sola lista, no un diccionario por brazo: la definicion de las
        # coordenadas es global por construccion.
        self.geometry: list[SiteGeometry] = []
        self.series: dict[str, dict] = {}

    # ------------------------------------------------------------------ #

    def derive_coords(self, global_sites: list, ref_coords: np.ndarray,
                      res_index: np.ndarray, res_names: dict | None = None) -> list:
        """
        Deriva las coordenadas de apertura, UNA VEZ, de los sitios globales.

        `global_sites` son objetos `crossarm.GlobalSite`: cada uno es el mismo
        bolsillo emparejado a traves de los brazos, con un revestimiento de
        consenso. Las coordenadas que salen de aqui se miden identicas en todos
        los brazos, de modo que sus series son directamente superponibles.
        """
        n_pairs = int(self.cfg["pocket_dynamics"]["n_opening_pairs"])
        cut = float(self.cfg["pocket_dynamics"]["contact_cutoff_A"])
        minsep = int(self.cfg["pocket_dynamics"].get("min_sequence_separation", 4))
        max_sites = int(self.cfg["pocket_dynamics"].get("max_sites", 8))
        # Residuos SIN cadena lateral pesada: para ellos la mascara
        # `:N&!@H=,C,CA,N,O` no selecciona nada y cpptraj deja la columna sin
        # crear, con un `Warning: One or both masks have no atoms` que se pierde
        # entre otros doscientos. La consecuencia visible es que el fichero de
        # salida tiene una columna menos de las que su cabecera hace esperar.
        self.no_sidechain = {int(r) for r, nm in (res_names or {}).items()
                             if str(nm).strip().upper() in ("GLY", "NGLY", "CGLY")}
        geos: list[SiteGeometry] = []
        skipped: list[str] = []
        # Los sitios globales llegan ordenados por evidencia: primero los que se
        # ven en mas brazos, luego los que ven mas metodos. Seguir la dinamica de
        # los sesenta que devuelve el emparejamiento multiplica el coste sin
        # anadir informacion: la cola son sitios que un solo metodo ve en un 3%
        # de los frames de un solo brazo. El tope es configurable.
        for g in global_sites[:max_sites]:
            res = g.core_lining
            if len(res) < 4:
                skipped.append(f"{g.label}: solo {len(res)} residuos de nucleo")
                continue
            geo = self._geometry(g.gid, g.label, g.arms, res, ref_coords,
                                 res_index, n_pairs, cut, minsep)
            if geo is None:
                skipped.append(f"{g.label}: menos de 4 residuos en la referencia")
                continue
            if not geo.coords:
                skipped.append(f"{g.label}: ningun par inter-pared en contacto "
                               f"y separado {minsep}+ en secuencia")
            geos.append(geo)
        self.geometry = geos
        n_coords = sum(len(g.coords) for g in geos)
        if geos:
            self.f.info(
                "PDY-01", f"{n_coords} coordenadas de apertura derivadas para "
                          f"{len([g for g in geos if g.coords])} sitio(s) global(es)",
                detail=("Derivadas de la geometria de cada sitio detectado y de la "
                        "estructura de referencia comun, no fijadas de antemano. Cada par "
                        "une residuos de paredes opuestas que estan en contacto en la "
                        f"referencia y separados al menos {minsep} posiciones en secuencia, "
                        "de modo que un aumento de la distancia significa apertura y no "
                        "deriva ni conectividad de la cadena.\n"
                        "Se derivan UNA vez y se miden igual en todos los brazos: por eso "
                        "las series de la figura de apertura son comparables entre cMD y "
                        "GaMD."),
                evidence={g.label: (f"[{', '.join(g.arms)}]  "
                                    + " | ".join(f"{c.name} (d_min ref {c.d_min_ref:.1f} A)"
                                                 for c in g.coords)
                                    or "sin coordenada utilizable")
                          for g in geos})
        if skipped:
            self.f.info(
                "PDY-02", f"{len(skipped)} sitio(s) sin coordenada de apertura",
                detail=("Un sitio se queda sin coordenada cuando su revestimiento de "
                        "consenso tiene menos de cuatro residuos -no hay nube que "
                        "descomponer- o cuando la SVD no encuentra ningun par de paredes "
                        "opuestas que este en contacto en la referencia y a la vez "
                        "separado en secuencia. Lo segundo pasa en cavidades muy planas o "
                        "revestidas por un solo tramo de cadena, donde 'apertura' como "
                        "distancia entre dos residuos no esta bien definida. Se sigue "
                        "reportando el sitio; lo que no se reporta es una coordenada que "
                        "no medira lo que dice medir."),
                evidence={f"caso {i + 1}": t for i, t in enumerate(skipped[:10])})
        self._write_geometry()
        return self.geometry

    def _geometry(self, site_id, label, arms, res, ref_coords, res_index,
                  n_pairs, cut, minsep=4) -> SiteGeometry | None:
        # centroides de cada residuo del revestimiento
        cents, keep = [], []
        for r in res:
            sel = ref_coords[res_index == r]
            if sel.size:
                cents.append(sel.mean(axis=0))
                keep.append(r)
        if len(keep) < 4:
            return None
        P = np.array(cents)
        C = P - P.mean(axis=0)
        u, sv, vt = np.linalg.svd(C, full_matrices=False)
        proj = C @ vt[0]
        wa = [r for r, p in zip(keep, proj) if p < 0]
        wb = [r for r, p in zip(keep, proj) if p >= 0]
        g = SiteGeometry(site_id=site_id, label=label, arms=list(arms),
                         residues=keep, wall_a=wa, wall_b=wb,
                         singular_values=[float(x) for x in sv])
        if not wa or not wb:
            return g

        # pares inter-pared en contacto en la referencia
        cand = []
        for ra in wa:
            A = ref_coords[res_index == ra]
            for rb in wb:
                # dos residuos proximos en secuencia estan unidos por la cadena:
                # su distancia esta fijada por la geometria del enlace, no por
                # la apertura de la cavidad
                if abs(int(ra) - int(rb)) < minsep:
                    continue
                B = ref_coords[res_index == rb]
                if not A.size or not B.size:
                    continue
                dmin = float(np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2)
                                     .sum(-1).min()))
                dca = float(np.linalg.norm(A.mean(0) - B.mean(0)))
                if dmin <= cut:
                    cand.append((dmin, dca, ra, rb))
        cand.sort()
        for dmin, dca, ra, rb in cand[:n_pairs]:
            g.coords.append(OpeningCoord(
                name=f"{label}_OC{len(g.coords) + 1}_{ra}-{rb}",
                res_a=ra, res_b=rb, d_ca_ref=dca, d_min_ref=dmin,
                wall_a="A", wall_b="B"))
        return g

    # ------------------------------------------------------------------ #

    def measure(self, armdata: dict, force: bool = False) -> dict:
        """
        Sigue en CADA brazo el MISMO juego de coordenadas (mas las manuales).

        Que el juego sea el mismo es el punto: antes cada brazo media las suyas
        y la figura de apertura acababa con una fila por brazo en vez de una
        curva por brazo sobre la misma fila.

        Reanudable: si el fichero de un brazo ya contiene TODAS las coordenadas
        que toca medir, se relee en vez de recalcularlo. La comprobacion es por
        nombre de columna y no por existencia del fichero, porque un fichero de
        una corrida anterior puede tener las columnas de otro juego de sitios; en
        ese caso se recalcula. Es la etapa mas cara que queda despues de la
        deteccion -cpptraj recorre los 47 000 frames del brazo GaMD-, asi que
        rehacer solo las figuras no deberia costarla.
        """
        manual = self.cfg["pocket_dynamics"].get("manual_pairs") or {}
        geos = [g for g in self.geometry if g.coords]
        if not geos and not manual:
            self.f.warn(
                "PDY-03", "no hay ninguna coordenada de apertura que seguir",
                detail=("Ni los sitios detectados dieron un par de paredes en contacto ni "
                        "el config declara pares manuales. La etapa se salta entera: no "
                        "habra figura de apertura ni extremos de apertura, y el resto del "
                        "analisis sigue igual."))
            return {}
        # Mismo criterio que en el QC estructural: LCPO (`surf`) por defecto,
        # porque la superficie de Connolly cuesta ocho veces mas para una
        # diferencia que ninguna conclusion de aqui distingue.
        sasa_alg = "surf"
        expected = self._expected_columns(geos)
        for arm, ad in armdata.items():
            if not force and self._reusable(arm, expected, ad):
                self.log.info(f"brazo '{arm}': dinamica de bolsillos ya calculada, "
                              f"se relee")
                self.series[arm] = self._load(arm, ad)
                continue
            L = [f"# --- dinamica de bolsillos, brazo '{arm}' -------------------",
                 "# Las coordenadas son las MISMAS en todos los brazos: se derivaron",
                 "# una sola vez de los sitios globales sobre la estructura de",
                 "# referencia comun. Por eso estas series se pueden superponer.",
                 "#",
                 "# Por cada coordenada se dan TRES versiones, porque miden cosas",
                 "# distintas: Ca-Ca es robusta pero insensible a rotameros,",
                 "# centroide de cadena lateral es intermedia, y la distancia",
                 "# minima entre atomos pesados es la que de verdad dice si la",
                 "# cavidad esta abierta.",
                 f"parm {ad.solute_top} [top]",
                 f"trajin {ad.solute_traj} {ad.discard_frames + 1} last 1", ""]
            out = self.outdir / f"opening_{arm}.dat"
            for g in geos:
                for c in g.coords:
                    L.append(f"distance {c.name}_CA :{c.res_a}@CA :{c.res_b}@CA out {out}")
                    if self._has_sidechain(c):
                        L.append(f"distance {c.name}_SC :{c.res_a}&!@H=,C,CA,N,O "
                                 f":{c.res_b}&!@H=,C,CA,N,O out {out}")
                    else:
                        L.append(f"# sin variante _SC: {c.res_a} o {c.res_b} no tiene "
                                 f"cadena lateral pesada (glicina)")
                    L.append(f"nativecontacts :{c.res_a}&!@H= :{c.res_b}&!@H= "
                             f"mindist out {self.outdir / f'mindist_{arm}_{c.name}.dat'} "
                             f"name {c.name}_MIN")
                rmask = ":" + ",".join(str(r) for r in g.residues)
                L += ["",
                      f"# compacidad y exposicion del revestimiento del sitio {g.label}",
                      f"radgyr {g.label}_RG {rmask} out "
                      f"{self.outdir / f'site_rgyr_{arm}.dat'} mass",
                      f"{sasa_alg} {g.label}_SASA {rmask} out "
                      f"{self.outdir / f'site_sasa_{arm}.dat'}", ""]
            for nm, pair in manual.items():
                L += [f"distance MAN_{nm}_CA :{pair[0]}@CA :{pair[1]}@CA out "
                      f"{self.outdir / f'opening_manual_{arm}.dat'}"]
            L += ["", "go", "quit", ""]
            try:
                self.cp.run_script("\n".join(L), self.outdir, f"pocketdyn_{arm}")
            except Exception as e:                               # noqa: BLE001
                self.f.warn("PDY-00", f"brazo '{arm}': la dinamica de bolsillos fallo",
                            detail=str(e)[:600])
                continue
            self.series[arm] = self._load(arm, ad)
        if self.series:
            write_json(self.outdir / "pocket_dynamics_summary.json",
                       {a: {k: {kk: float(vv) for kk, vv in v.items()}
                            for k, v in d.items() if isinstance(v, dict)}
                        for a, d in self.series.items()})
            self._emit_comparison()
        return self.series

    def _emit_comparison(self):
        """
        Compara cada coordenada entre el brazo base y el acelerado.

        Es la lectura util de esta etapa: no "cuanto mide la distancia" sino
        "se abre mas con boost que sin el". Se reporta la cola alta (p95) y no
        la media porque la apertura de un bolsillo criptico es un suceso raro:
        la media la domina el estado cerrado en los dos brazos.
        """
        base = self.cfg.baseline_arm
        gamd = next((a for a in self.cfg.gamd_arms if a in self.series), None)
        if base not in self.series or gamd is None:
            return
        rows = []
        for name in sorted(self.series[base]):
            if not name.endswith("_CA") or name.startswith("MAN_"):
                continue
            b, g = self.series[base].get(name), self.series[gamd].get(name)
            if not isinstance(b, dict) or not isinstance(g, dict):
                continue
            rows.append((g["p95"] - b["p95"], name, b, g))
        rows.sort(key=lambda t: -t[0])
        opened = [r for r in rows if r[0] >= 0.5]
        if not opened:
            return
        self.f.info(
            "PDY-04", f"{len(opened)} de {len(rows)} coordenadas se abren mas en "
                      f"'{gamd}' que en '{base}'",
            detail=("Se compara el percentil 95 y no la media: la apertura de un bolsillo "
                    "criptico es un suceso raro, asi que la media la domina el estado "
                    "cerrado en los dos brazos y la diferencia se diluye. El p95 mide "
                    "hasta donde llega la cola abierta.\n"
                    "Los dos brazos no comparten Hamiltoniano ni ensemble (HAM-04, "
                    "ENS-01): la diferencia es una observacion, no una atribucion al "
                    "boost."),
            evidence={nm.replace("_CA", ""):
                      (f"p95 {b['p95']:.2f} -> {g['p95']:.2f} A "
                       f"(+{d:.2f}) | max {b['max']:.2f} -> {g['max']:.2f} A")
                      for d, nm, b, g in opened[:10]})

    def _has_sidechain(self, c: OpeningCoord) -> bool:
        ns = getattr(self, "no_sidechain", set())
        return int(c.res_a) not in ns and int(c.res_b) not in ns

    def _expected_columns(self, geos: list) -> list[str]:
        """
        Columnas que el fichero de un brazo DEBE traer.

        La variante `_SC` solo se espera si los dos residuos tienen cadena
        lateral pesada. Pedirla siempre hacia que la comprobacion de
        reanudacion fallara para siempre en cuanto un par tocara una glicina:
        el fichero estaba completo y bien, pero le faltaba una columna que
        cpptraj no podia producir, asi que se recalculaban los 47 000 frames
        del brazo GaMD en cada corrida.
        """
        cols = []
        for g in geos:
            for c in g.coords:
                cols.append(f"{c.name}_CA")
                if self._has_sidechain(c):
                    cols.append(f"{c.name}_SC")
        return cols

    def _reusable(self, arm: str, expected: list[str], ad) -> bool:
        """
        Cierto si el fichero del brazo esta COMPLETO: las columnas que tocan y
        todas las filas.

        Comprobar solo la cabecera no basta. Un fichero que se quedo a medias
        -la corrida murio, se agoto el disco, se interrumpio a mano mientras
        cpptraj escribia- conserva una cabecera perfectamente valida, asi que se
        daria por bueno y el analisis seguiria adelante con una serie truncada:
        medias, percentiles y PMF calculados sobre un trozo de la trayectoria
        sin que nada lo indique. Es peor que recalcular.
        """
        p = self.outdir / f"opening_{arm}.dat"
        if not p.is_file() or not expected:
            return False
        try:
            with open(p) as fh:
                hdr = set(fh.readline().lstrip("#").split())
                n_rows = sum(1 for _ in fh)
        except OSError:
            return False
        if not all(e in hdr for e in expected):
            return False
        n_expected = max(0, ad.n_frames - ad.discard_frames)
        if n_rows != n_expected:
            self.f.warn(
                "PDY-05", f"brazo '{arm}': el fichero de apertura esta incompleto, "
                          f"se recalcula",
                detail=("Tiene las columnas que tocan pero no todas las filas: "
                        f"{n_rows} de {n_expected}. Es el rastro de una corrida que "
                        "murio mientras cpptraj escribia. Se recalcula entero; no se "
                        "reutiliza un trozo, porque una serie truncada da medias y "
                        "percentiles sobre parte de la trayectoria sin que nada lo "
                        "indique."),
                evidence={"fichero": str(p), "filas": n_rows,
                          "filas esperadas": n_expected})
            return False
        return True

    def _load(self, arm, ad) -> dict:
        out: dict = {}
        for stem in (f"opening_{arm}.dat", f"site_rgyr_{arm}.dat",
                     f"site_sasa_{arm}.dat", f"opening_manual_{arm}.dat"):
            p = self.outdir / stem
            if not p.is_file():
                continue
            try:
                arr = np.loadtxt(p, comments="#")
            except (OSError, ValueError):
                continue
            with open(p) as fh:
                hdr = fh.readline().lstrip("#").split()
            if arr.ndim < 2:
                continue
            for j in range(1, arr.shape[1]):
                name = hdr[j] if j < len(hdr) else f"{stem}:{j}"
                v = arr[:, j]
                v = v[np.isfinite(v)]
                if v.size:
                    out[name] = {"mean": float(v.mean()), "sd": float(v.std()),
                                 "min": float(v.min()), "max": float(v.max()),
                                 "p95": float(np.percentile(v, 95))}
                    out[f"{name}__series"] = arr[:, j]
        return out

    def _write_geometry(self):
        rows = []
        for g in self.geometry:
            for c in g.coords:
                rows.append([g.label, ", ".join(g.arms), c.name, c.res_a, c.res_b,
                             f"{c.d_ca_ref:.2f}", f"{c.d_min_ref:.2f}"])
        if rows:
            (self.outdir / "opening_coordinates.txt").write_text(
                "Coordenadas de apertura DERIVADAS de la geometria de cada sitio global\n"
                "\n"
                "Se derivan UNA sola vez, de la estructura de referencia comun, y se\n"
                "miden IGUALES en todos los brazos: por eso las series se pueden\n"
                "superponer. La columna 'brazos' dice en cuales de ellos algun detector\n"
                "encontro el sitio, no donde se mide la coordenada -se mide en todos-.\n"
                "\n"
                "Cada par une residuos de paredes opuestas en contacto en la estructura\n"
                "de referencia y separados en secuencia.\n\n"
                + table(rows, ["sitio", "brazos", "coordenada", "res A", "res B",
                               "d_CA ref [A]", "d_min ref [A]"],
                        align="lllrrrr") + "\n",
                encoding="utf-8")
        write_json(self.outdir / "site_geometry.json",
                   [{"site_id": g.site_id, "label": g.label, "arms": g.arms,
                     "residues": g.residues, "wall_a": g.wall_a, "wall_b": g.wall_b,
                     "singular_values": g.singular_values,
                     "coords": [vars(c) for c in g.coords]}
                    for g in self.geometry])
