"""
Reconstruccion de la procedencia de las trayectorias y deteccion de
incoherencias entre brazos.

Que hace, en una frase: lee lo que pmemd DECLARO en cada md.out, reconstruye la
cadena temporal tramo a tramo, y compara los brazos entre si buscando todo lo
que impide una comparacion limpia.

Que NO hace: interpretar. Cada incoherencia se registra como un hallazgo con su
evidencia numerica y, como maximo, una linea de comentario. La decision de si
invalida el estudio, de si hay que rehacer una corrida o de como matizar una
conclusion es de quien lee, no del pipeline.

Los codigos de hallazgo son estables, para poder citarlos en un informe:

  PRV-nn   procedencia y cadena temporal
  HAM-nn   Hamiltoniano: topologia, campo de fuerza, parametros del potencial
  ENS-nn   ensemble y condiciones termodinamicas
  TRN-nn   tramos truncados o que no cerraron limpiamente
  ALN-nn   alineamiento entre frames de trayectoria y filas de gamd.log
  GMD-nn   sanidad de los parametros de GaMD
"""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from pathlib import Path

from .amberout import (MdOut, has_1264, parse_gamdlog, parse_mdout,
                       prmtop_natom, prmtop_stamp)
from .config import Arm, Config
from .util import Cpptraj, Findings, Log, table


# --------------------------------------------------------------------------- #
#  Estructuras
# --------------------------------------------------------------------------- #

@dataclass
class SegmentInfo:
    """Lo que se sabe de un tramo despues de leer sus ficheros."""
    arm: str
    index: int                       # 1-indexado dentro del brazo
    traj: Path
    exists: bool = False
    n_frames_file: int = 0
    keep_first: int = 1
    keep_last: int = 0
    n_frames_kept: int = 0
    n_rows_gamdlog: int = 0
    t0_ps: float | None = None       # tiempo del primer frame CONSERVADO
    t_last_ps: float | None = None   # tiempo del ultimo frame CONSERVADO
    dt_ps: float | None = None
    mdout: MdOut | None = None
    trimmed: bool = False

    @property
    def length_ns(self) -> float:
        return self.n_frames_kept * (self.dt_ps or 0.0) / 1000.0


@dataclass
class ArmInfo:
    """Lo que se sabe de un brazo completo."""
    key: str
    kind: str
    role: str
    label: str
    topology_key: str
    topology_path: Path
    topology_has_1264: bool | None
    topology_stamp: str
    topology_natom: int | None
    dt_ps: float
    segments: list[SegmentInfo] = field(default_factory=list)
    ensembles: list[str] = field(default_factory=list)
    temperatures: list[float] = field(default_factory=list)
    gaps_ps: list[tuple[float, float]] = field(default_factory=list)

    @property
    def n_frames(self) -> int:
        return sum(s.n_frames_kept for s in self.segments)

    @property
    def length_ns(self) -> float:
        return self.n_frames * self.dt_ps / 1000.0

    @property
    def t_start_ps(self) -> float | None:
        return self.segments[0].t0_ps if self.segments else None

    @property
    def t_end_ps(self) -> float | None:
        return self.segments[-1].t_last_ps if self.segments else None

    @property
    def ensemble(self) -> str:
        u = sorted(set(e for e in self.ensembles if e and e != "?"))
        return u[0] if len(u) == 1 else ("/".join(u) if u else "?")

    @property
    def temperature(self) -> float | None:
        u = sorted(set(self.temperatures))
        return u[0] if len(u) == 1 else (u[0] if u else None)


# --------------------------------------------------------------------------- #
#  Reconstructor
# --------------------------------------------------------------------------- #

class Provenance:
    """Lee, reconstruye y compara. Deja todo en `self.arms` y en `findings`."""

    def __init__(self, cfg: Config, findings: Findings, log: Log,
                 cpptraj: Cpptraj | None = None):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cpptraj = cpptraj
        self.arms: dict[str, ArmInfo] = {}
        self.qc_stages: list[dict] = []

    # ------------------------------------------------------------------ #
    #  1. leer
    # ------------------------------------------------------------------ #

    def read(self) -> dict[str, ArmInfo]:
        """Lee ficheros y rellena self.arms. No emite juicios todavia."""
        for key, arm in self.cfg.arms.items():
            self.arms[key] = self._read_arm(key, arm)
        self._read_qc_stages()
        return self.arms

    def _read_arm(self, key: str, arm: Arm) -> ArmInfo:
        top = self.cfg.topologies[arm.topology]
        ai = ArmInfo(
            key=key, kind=arm.kind, role=arm.role, label=arm.label,
            topology_key=arm.topology, topology_path=top,
            topology_has_1264=has_1264(top),
            topology_stamp=prmtop_stamp(top),
            topology_natom=prmtop_natom(top),
            dt_ps=arm.dt_ps,
        )
        for i, seg in enumerate(arm.segments, 1):
            si = SegmentInfo(arm=key, index=i, traj=seg.traj, dt_ps=arm.dt_ps)
            si.exists = seg.traj.is_file()

            if seg.mdout:
                si.mdout = parse_mdout(seg.mdout)
                if si.mdout.exists:
                    ai.ensembles.append(si.mdout.ensemble)
                    t = si.mdout.ctrl.get("temp0")
                    if t is not None:
                        ai.temperatures.append(float(t))
                    # el md.out sabe el intervalo entre frames mejor que el YAML
                    fi = si.mdout.frame_interval_ps
                    if fi:
                        si.dt_ps = fi

            if si.exists and self.cpptraj:
                try:
                    si.n_frames_file = self.cpptraj.n_frames(top, seg.traj)
                except Exception as e:                      # noqa: BLE001
                    self.log.warn(f"no pude contar frames de {seg.traj.name}: {e}")

            si.keep_first, si.keep_last = seg.kept_indices(si.n_frames_file)
            si.keep_last = min(si.keep_last, si.n_frames_file) if si.n_frames_file else si.keep_last
            si.n_frames_kept = max(0, si.keep_last - si.keep_first + 1)
            si.trimmed = (si.n_frames_file > 0
                          and si.n_frames_kept != si.n_frames_file)

            if seg.gamdlog:
                g = parse_gamdlog(seg.gamdlog)
                si.n_rows_gamdlog = g.n_rows

            # eje de tiempo: t0 declarado, o leido del md.out
            t0 = seg.t0_ps
            if t0 is None and si.mdout and si.mdout.first_time_ps is not None:
                t0 = si.mdout.first_time_ps
            if t0 is not None:
                si.t0_ps = t0 + (si.keep_first - 1) * (si.dt_ps or arm.dt_ps)
                if si.n_frames_kept:
                    si.t_last_ps = si.t0_ps + (si.n_frames_kept - 1) * (si.dt_ps or arm.dt_ps)

            # persistir de vuelta en el objeto de config, lo usa el concatenador
            seg.n_frames_file = si.n_frames_file
            seg.n_frames_kept = si.n_frames_kept
            seg.n_rows_gamdlog = si.n_rows_gamdlog

            ai.segments.append(si)

        arm.n_frames = ai.n_frames
        return ai

    def _read_qc_stages(self):
        """Etapas declaradas como qc_only: se leen pero no forman brazo."""
        for spec in self.cfg["qc_only_stages"]:
            d = Path(spec["path"]).expanduser()
            mdout = None
            for cand in ("md.out", "mdout", "out"):
                if (d / cand).is_file():
                    mdout = parse_mdout(d / cand)
                    break
            self.qc_stages.append({
                "path": str(d), "label": spec.get("label", d.name),
                "reason": spec.get("reason", ""), "mdout": mdout,
                "exists": d.is_dir(),
            })

    # ------------------------------------------------------------------ #
    #  2. comprobar
    # ------------------------------------------------------------------ #

    def check(self):
        """Emite todos los hallazgos. Idempotente sobre un registro limpio."""
        self._check_files()
        self._check_topologies()
        self._check_chain()
        self._check_truncation()
        self._check_alignment()
        self._check_ensembles()
        self._check_gamd_params()
        self._check_qc_stages()

    # --- ficheros ------------------------------------------------------
    def _check_files(self):
        for key, ai in self.arms.items():
            for s in ai.segments:
                if not s.exists:
                    self.f.error(
                        "PRV-01", f"falta la trayectoria del brazo '{key}' tramo {s.index}",
                        detail=(f"El config declara `{s.traj}` pero el fichero no existe. "
                                f"Sin el, el brazo '{key}' no se puede construir."),
                        evidence={"ruta declarada": str(s.traj)},
                        source=str(self.cfg.path),
                        comment="Corrige la ruta en el YAML, o quita el tramo del brazo.")
                elif s.n_frames_file == 0:
                    self.f.error(
                        "PRV-02", f"trayectoria vacia o ilegible: {s.traj.name}",
                        detail=("cpptraj no pudo leer ningun frame. Suele significar que "
                                "la topologia no corresponde a la trayectoria, o que el "
                                ".nc quedo truncado a mitad de escritura."),
                        evidence={"ruta": str(s.traj),
                                  "topologia usada": str(ai.topology_path)},
                        source="cpptraj -tl")
                if s.mdout is not None and not s.mdout.exists:
                    self.f.warn(
                        "PRV-03", f"falta el md.out del brazo '{key}' tramo {s.index}",
                        detail=("Sin md.out no se puede verificar que topologia y que "
                                "ensemble se usaron de verdad, ni detectar truncamientos. "
                                "El resto del analisis funciona, pero la procedencia queda "
                                "declarada por el YAML en vez de verificada."),
                        evidence={"ruta declarada": str(s.mdout.path)})

    # --- topologias ----------------------------------------------------
    def _check_topologies(self):
        # numero de atomos igual en todas: condicion para comparar atomo a atomo
        natoms = {k: ai.topology_natom for k, ai in self.arms.items()}
        uniq = sorted(set(v for v in natoms.values() if v))
        if len(uniq) > 1:
            self.f.error(
                "HAM-01", "los brazos usan topologias con distinto numero de atomos",
                detail=("Comparar trayectorias con topologias de distinto tamano exige un "
                        "remapeo atomo a atomo que este pipeline no hace en silencio. "
                        "El analisis se detiene aqui."),
                evidence={f"natom[{k}]": v for k, v in natoms.items()},
                source="bloque POINTERS de cada prmtop")
        elif uniq:
            self.f.info(
                "HAM-02", f"todas las topologias declaran {uniq[0]} atomos",
                detail=("Mismo numero y, por construccion de parmed/tleap, mismo orden de "
                        "atomos. Las trayectorias son comparables indice a indice sin "
                        "remapeo."),
                evidence={f"natom[{k}]": v for k, v in natoms.items()})

        # el md.out dice que prmtop se uso DE VERDAD, por su sello de fecha
        for key, ai in self.arms.items():
            for s in ai.segments:
                if not (s.mdout and s.mdout.exists and s.mdout.parm_datestamp):
                    continue
                if ai.topology_stamp and s.mdout.parm_datestamp != ai.topology_stamp:
                    self.f.error(
                        "HAM-03",
                        f"el brazo '{key}' tramo {s.index} se corrio con OTRA topologia",
                        detail=(
                            "pmemd copia al md.out el sello de fecha de la cabecera del "
                            "prmtop. Ese sello no coincide con el del fichero que declara "
                            "el config, asi que la trayectoria no se genero con esa "
                            "topologia. Es la unica forma fiable de comprobarlo: la ruta "
                            "que imprime pmemd viene cortada a 30 caracteres, asi que dos "
                            "variantes del mismo nombre son indistinguibles por la ruta."),
                        evidence={
                            "sello en el md.out": s.mdout.parm_datestamp,
                            "sello del prmtop del config": ai.topology_stamp,
                            "prmtop del config": str(ai.topology_path),
                            "pista de ruta en el md.out": s.mdout.parm_hint,
                        },
                        source=str(s.mdout.path),
                        comment="Apunta topologies en el YAML al prmtop que de verdad se uso.")

        # 12-6-4: el confundidor mas silencioso entre brazos
        by1264: dict[bool | None, list[str]] = {}
        for k, ai in self.arms.items():
            by1264.setdefault(ai.topology_has_1264, []).append(k)
        if len([v for v in by1264 if v is not None]) > 1:
            con = by1264.get(True, [])
            sin = by1264.get(False, [])
            self.f.warn(
                "HAM-04", "los brazos no comparten el modelo de Lennard-Jones de los iones",
                detail=(
                    "Unos brazos usan una topologia con el flag LENNARD_JONES_CCOEF "
                    "(parametros 12-6-4 de Li-Merz para los cationes) y otros no. Es un "
                    "cambio de Hamiltoniano, no de muestreo: afecta directamente a la "
                    "geometria de coordinacion de los cationes y a los residuos que los "
                    "ligan. Cualquier diferencia entre estos brazos en el entorno de un "
                    "cation queda confundida entre el efecto del metodo y el efecto del "
                    "campo de fuerza, y no se puede separar con estos datos."),
                evidence={
                    "brazos CON 12-6-4": ", ".join(con) or "ninguno",
                    "brazos SIN 12-6-4": ", ".join(sin) or "ninguno",
                    "flag buscado": "%FLAG LENNARD_JONES_CCOEF",
                },
                source="cabecera de cada prmtop",
                comment=("Las observables lejanas a los cationes siguen siendo comparables; "
                         "las del sitio del metal, no."))
        elif by1264:
            state = next(iter(by1264))
            self.f.info(
                "HAM-05",
                f"todos los brazos comparten el modelo de iones "
                f"({'12-6-4 Li-Merz' if state else 'LJ 12-6 ordinario'})",
                evidence={"flag LENNARD_JONES_CCOEF": bool(state)})

        # cut, ntc/ntf: parametros del potencial que deben coincidir
        for name, keys in (("radio de corte (cut)", ["cut"]),
                           ("restricciones SHAKE (ntc/ntf)", ["ntc", "ntf"])):
            vals: dict[str, tuple] = {}
            for k, ai in self.arms.items():
                for s in ai.segments:
                    if s.mdout and s.mdout.exists:
                        vals.setdefault(k, tuple(s.mdout.ctrl.get(x) for x in keys))
            if len(set(vals.values())) > 1:
                self.f.warn(
                    "HAM-06", f"los brazos no coinciden en {name}",
                    detail=("Es otro cambio de Hamiltoniano. Afecta a las energias "
                            "absolutas y, en el caso del corte, tambien a la estructura "
                            "del solvente."),
                    evidence={f"{'/'.join(keys)}[{k}]": str(v) for k, v in vals.items()},
                    source="bloque CONTROL DATA de cada md.out")

    # --- cadena temporal -----------------------------------------------
    def _check_chain(self):
        for key, ai in self.arms.items():
            for a, b in zip(ai.segments, ai.segments[1:]):
                if a.t_last_ps is None or b.t0_ps is None:
                    continue
                expected = a.t_last_ps + (b.dt_ps or ai.dt_ps)
                delta = b.t0_ps - expected
                if abs(delta) < 1e-6:
                    continue
                ai.gaps_ps.append((a.t_last_ps, b.t0_ps))
                kind = "hueco" if delta > 0 else "solapamiento"
                self.f.warn(
                    "PRV-04",
                    f"{kind} de {abs(delta):.1f} ps entre los tramos "
                    f"{a.index} y {b.index} del brazo '{key}'",
                    detail=(
                        f"El tramo {a.index} conserva frames hasta t = {a.t_last_ps:.1f} ps "
                        f"y el tramo {b.index} empieza en t = {b.t0_ps:.1f} ps, cuando la "
                        f"continuidad exigiria {expected:.1f} ps. "
                        + ("Un hueco aparece cuando un tramo muere despues de su ultimo "
                           ".rst: los frames posteriores al .rst no continuan la cadena "
                           "porque el tramo siguiente reinicio desde el .rst. "
                           if delta > 0 else
                           "Un solapamiento significa que dos tramos cubren el mismo "
                           "intervalo de tiempo, asi que esos frames estarian contados "
                           "dos veces en cualquier promedio o histograma. ")
                        + "Queda registrado en el eje de tiempo real que se escribe en "
                          "results/, no disimulado."),
                    evidence={
                        "t final del tramo previo [ps]": round(a.t_last_ps, 3),
                        "t inicial del siguiente [ps]": round(b.t0_ps, 3),
                        "t esperado por continuidad [ps]": round(expected, 3),
                        "desajuste [ps]": round(delta, 3),
                    },
                    source="TIME(PS) de los md.out y t0_ps del config",
                    comment=("Irrelevante si es de pocos ps frente a la longitud total; "
                             "revisalo si es comparable al tiempo de correlacion."
                             if delta > 0 else
                             "Un solapamiento SI sesga poblaciones: recorta uno de los dos "
                             "tramos con `keep`."))

            # continuidad entre brazos: informativa, no exigible
            if ai.t_start_ps is not None:
                self.f.info(
                    "PRV-05", f"brazo '{key}': {ai.length_ns:.1f} ns, "
                              f"t = {ai.t_start_ps:.0f} - {ai.t_end_ps:.0f} ps",
                    evidence={
                        "tramos": len(ai.segments),
                        "frames conservados": ai.n_frames,
                        "ps por frame": ai.dt_ps,
                        "ensemble": ai.ensemble,
                        "topologia": ai.topology_path.name,
                        "12-6-4": ai.topology_has_1264,
                    })

    # --- truncamiento ---------------------------------------------------
    def _check_truncation(self):
        for key, ai in self.arms.items():
            for s in ai.segments:
                o = s.mdout
                if not (o and o.exists):
                    continue
                if o.has_nan:
                    self.f.error(
                        "TRN-01", f"hay NaN en el md.out del brazo '{key}' tramo {s.index}",
                        detail=("Un NaN en las energias significa que la integracion "
                                "divergio. Los frames a partir de ese punto no son fisicos. "
                                "Hay combinaciones de pmemd que terminan con codigo de "
                                "salida 0 y dejan una trayectoria de basura, asi que el "
                                "codigo de salida no basta como control."),
                        evidence={"md.out": str(o.path)},
                        source=str(o.path),
                        comment="Este tramo no deberia entrar en ningun promedio.")
                if not o.truncated:
                    continue
                req, got = o.requested_steps, o.completed_steps
                frac = (got / req * 100.0) if (req and got) else float("nan")
                ns_got = (got * float(o.ctrl.get("dt", 0) or 0) / 1000.0) if got else 0.0
                ns_req = (req * float(o.ctrl.get("dt", 0) or 0) / 1000.0) if req else 0.0
                self.f.warn(
                    "TRN-02",
                    f"el brazo '{key}' tramo {s.index} no llego al final "
                    f"({ns_got:.1f} de {ns_req:.1f} ns)",
                    detail=(
                        "pmemd pidio `nstlim` pasos y el ultimo bloque de energias del "
                        "md.out esta antes de esa cifra, o el fichero no cierra con "
                        "`Total wall time`. Es el sintoma de un tramo que murio: se queda "
                        "el .rst del ultimo `ntwr`, y un driver que solo compruebe que el "
                        ".rst existe da la etapa por completa y sigue. "
                        + ("El md.out no registra ninguna linea de error, asi que la causa "
                           "fue externa al proceso (kill, OOM, corte de energia)."
                           if not o.error_lines else
                           "El md.out registra: " + " | ".join(o.error_lines[:3]))),
                    evidence={
                        "pasos pedidos (nstlim)": req,
                        "pasos alcanzados": got,
                        "fraccion completada [%]": (None if frac != frac else round(frac, 1)),
                        "cierra con Total wall time": o.finished_cleanly,
                        "ultimo TIME(PS)": o.last_time_ps,
                        "lineas de error": " | ".join(o.error_lines[:5]) or "ninguna",
                    },
                    source=str(o.path),
                    comment=("La trayectoria hasta el ultimo frame es valida; lo que falta "
                             "es longitud, no calidad."))

    # --- alineamiento frames / gamd.log ---------------------------------
    def _check_alignment(self):
        for key, ai in self.arms.items():
            if ai.kind != "gamd":
                continue
            for s in ai.segments:
                nf, ng = s.n_frames_file, s.n_rows_gamdlog
                if not nf or not ng:
                    continue
                if s.n_frames_kept == ng:
                    continue
                if nf != ng:
                    extra = nf - ng
                    self.f.warn(
                        "ALN-01",
                        f"brazo '{key}' tramo {s.index}: {nf} frames pero {ng} filas de gamd.log",
                        detail=(
                            "El reweighting de GaMD asigna a cada frame el dV de su fila de "
                            "gamd.log. Si los dos ficheros no tienen el mismo numero de "
                            "registros, la correspondencia se desplaza y todos los pesos a "
                            "partir del desajuste quedan mal asignados, sin que nada falle "
                            "de forma visible. La causa habitual es que el proceso murio con "
                            "el buffer del gamd.log por detras del .nc.\n\n"
                            f"Con `keep: [1, {ng}]` en este tramo la correspondencia vuelve "
                            f"a ser 1:1 y se descartan {extra} frames sin dV."),
                        evidence={
                            "frames en el .nc": nf,
                            "filas de datos en gamd.log": ng,
                            "frames sin dV": extra,
                            "frames conservados ahora (keep)": s.n_frames_kept,
                            "recorte sugerido": f"keep: [1, {ng}]",
                        },
                        source=f"{s.traj} / gamd.log",
                        comment="El driver te ofrece aplicar el recorte en el paso de recortes.")

            tot_f = sum(s.n_frames_kept for s in ai.segments)
            tot_g = sum(s.n_rows_gamdlog for s in ai.segments)
            if tot_f and tot_g and tot_f == tot_g:
                self.f.info(
                    "ALN-02", f"brazo '{key}': frames y filas de gamd.log alineados 1:1",
                    evidence={"frames conservados": tot_f, "filas de dV": tot_g})
            elif tot_f and tot_g:
                self.f.error(
                    "ALN-03",
                    f"brazo '{key}': {tot_f} frames conservados frente a {tot_g} filas de dV",
                    detail=("Tras aplicar los recortes del config sigue habiendo desajuste "
                            "global. El reweighting no puede ejecutarse con esta "
                            "correspondencia."),
                    evidence={"frames conservados": tot_f, "filas de dV": tot_g,
                              "diferencia": tot_f - tot_g},
                    comment="Ajusta `keep` tramo a tramo hasta que cuadren.")

    # --- ensembles ------------------------------------------------------
    def _check_ensembles(self):
        ens = {k: ai.ensemble for k, ai in self.arms.items()}
        if len(set(ens.values())) > 1:
            self.f.warn(
                "ENS-01", "los brazos no comparten ensemble termodinamico",
                detail=(
                    "Un brazo en NPT muestrea a presion constante con volumen fluctuante y "
                    "otro en NVT a volumen fijo. Para observables intensivas de la proteina "
                    "la diferencia es pequena si la densidad ya habia convergido antes de "
                    "fijar la caja, pero no es nula, y para cualquier magnitud que dependa "
                    "del volumen o de la presion los dos brazos no son la misma "
                    "distribucion de equilibrio."),
                evidence={f"ensemble[{k}]": v for k, v in ens.items()},
                source="ntb y ntp del bloque CONTROL DATA de cada md.out",
                comment="Comprueba en el QC termodinamico que la densidad del brazo NPT "
                        "coincide con la implicada por la caja del brazo NVT.")
        else:
            self.f.info("ENS-02", f"todos los brazos en {next(iter(ens.values()))}",
                        evidence=ens)

        temps = {k: ai.temperature for k, ai in self.arms.items()}
        uniq = sorted(set(v for v in temps.values() if v is not None))
        if len(uniq) > 1:
            self.f.error(
                "ENS-03", "los brazos no estan a la misma temperatura",
                detail=("Comparar poblaciones o energias libres entre temperaturas "
                        "distintas exige reponderar por temperatura, que este pipeline "
                        "no hace. Las poblaciones no son comparables."),
                evidence={f"temp0[{k}] [K]": v for k, v in temps.items()})
        if uniq and abs(uniq[0] - self.cfg.temperature) > 0.51:
            self.f.error(
                "ENS-04",
                f"system.temperature del config ({self.cfg.temperature} K) no coincide "
                f"con temp0 de las simulaciones ({uniq[0]} K)",
                detail=("system.temperature fija el kT que usa el reweighting de GaMD y la "
                        "conversion de poblaciones a energia libre. Si no es la temperatura "
                        "real de la simulacion, todos los PMF salen escalados por un factor "
                        "equivocado."),
                evidence={"config [K]": self.cfg.temperature,
                          "temp0 de los md.out [K]": ", ".join(str(u) for u in uniq),
                          "kT que se usaria [kcal/mol]": round(self.cfg.kT, 5)},
                source=str(self.cfg.path),
                comment="Corrige system.temperature en el YAML.")

        dts = {k: ai.dt_ps for k, ai in self.arms.items()}
        measured = {}
        for k, ai in self.arms.items():
            for s in ai.segments:
                if s.mdout and s.mdout.exists and s.mdout.frame_interval_ps:
                    measured[k] = s.mdout.frame_interval_ps
                    break
        for k, v in measured.items():
            if abs(v - dts[k]) > 1e-6:
                self.f.error(
                    "ENS-05", f"arms.{k}.dt_ps del config no coincide con ntwx*dt del md.out",
                    detail=("dt_ps define el eje de tiempo de todas las figuras y la "
                            "longitud declarada del brazo. Si esta mal, los tiempos que "
                            "salgan en el informe son falsos aunque los datos esten bien."),
                    evidence={"dt_ps en el config [ps]": dts[k],
                              "ntwx*dt del md.out [ps]": v},
                    source=str(self.cfg.path),
                    comment=f"Pon arms.{k}.dt_ps = {v} en el YAML.")

    # --- parametros de GaMD ---------------------------------------------
    def _check_gamd_params(self):
        for key, ai in self.arms.items():
            if ai.kind != "gamd":
                continue
            for s in ai.segments:
                o = s.mdout
                if not (o and o.exists):
                    continue

                if o.gamd_phase != "prod":
                    self.f.warn(
                        "GMD-01",
                        f"brazo '{key}' tramo {s.index} no es una etapa de produccion GaMD",
                        detail=(
                            f"pmemd declara ntcmd={o.ctrl.get('ntcmd')}, "
                            f"nteb={o.ctrl.get('nteb')}, o sea fase '{o.gamd_phase}'. "
                            "En la fase de estadistica el boost aun no se aplica, y en la "
                            "de equilibrado los parametros del boost siguen cambiando, asi "
                            "que la distribucion de dV no es estacionaria por construccion "
                            "y el reweighting no es valido sobre esos frames."),
                        evidence={"igamd": o.ctrl.get("igamd"), "ntcmd": o.ctrl.get("ntcmd"),
                                  "nteb": o.ctrl.get("nteb"), "fase deducida": o.gamd_phase},
                        source=str(o.path),
                        comment="Para reweighting usa solo tramos con ntcmd=0 y nteb=0.")

                if not o.has_boost:
                    self.f.error(
                        "GMD-02",
                        f"brazo '{key}' tramo {s.index}: el boost nunca se aplico",
                        detail=(
                            "El brazo esta declarado kind: gamd pero pmemd imprimio "
                            "parametros de boost nulos, asi que estos frames son MD "
                            "convencional. Ocurre cuando nstlim no supera ntcmd: la corrida "
                            "termina dentro de la ventana de estadistica y nunca entra en la "
                            "fase acelerada."),
                        evidence={"igamd": o.ctrl.get("igamd"),
                                  "kP": o.gamd_boost.get("kP"),
                                  "kD": o.gamd_boost.get("kD"),
                                  "nstlim": o.requested_steps,
                                  "ntcmd": o.ctrl.get("ntcmd")},
                        source=str(o.path),
                        comment="Declara este brazo como kind: cmd, que es lo que contiene.")

                ntave = o.ctrl.get("ntave")
                for nm in ("ntcmd", "nteb"):
                    v = o.ctrl.get(nm)
                    if v and ntave and int(v) % int(ntave) != 0:
                        self.f.warn(
                            "GMD-03",
                            f"brazo '{key}' tramo {s.index}: {nm} no es multiplo de ntave",
                            detail=("AMBER exige que ntcmd y nteb sean multiplos de ntave. "
                                    "Si no lo son, la ultima ventana de promediado queda "
                                    "incompleta y los estadisticos de V que alimentan el "
                                    "boost se calculan sobre menos muestras de las previstas."),
                            evidence={nm: v, "ntave": ntave, "resto": int(v) % int(ntave)},
                            source=str(o.path))

                # ntave frente al tamano del sistema
                if ntave and o.natom:
                    ratio = int(ntave) / o.natom
                    if ratio < 2.0:
                        self.f.warn(
                            "GMD-04",
                            f"brazo '{key}' tramo {s.index}: ventana de promediado corta "
                            f"(ntave = {ntave} = {ratio:.1f}x natom)",
                            detail=("La recomendacion de la referencia de GaMD es "
                                    "ntave ~ 4x el numero de atomos. Una ventana corta "
                                    "subestima sigmaV y por tanto sobreestima k0, con lo que "
                                    "el boost sale mas agresivo de lo previsto."),
                            evidence={"ntave": ntave, "natom": o.natom,
                                      "ntave/natom": round(ratio, 2),
                                      "recomendado": 4 * o.natom},
                            source=str(o.path))

                for nm, s0 in (("sigma0P", 6.0), ("sigma0D", 6.0)):
                    v = o.ctrl.get(nm)
                    if v is not None and abs(float(v) - s0) > 1e-6:
                        k0 = o.gamd_boost.get("k0P" if nm == "sigma0P" else "k0D")
                        sat = (k0 is not None and abs(k0 - 1.0) < 1e-6)
                        self.f.warn(
                            "GMD-05",
                            f"brazo '{key}' tramo {s.index}: {nm} = {v} "
                            f"(el valor por defecto de AMBER es {s0})",
                            detail=("sigma0 acota la desviacion estandar del boost. Subirlo "
                                    "aumenta la aceleracion pero acerca k0 a su tope de 1.0, "
                                    "y con k0 saturado el boost ya no se adapta al sistema."
                                    + (" Aqui k0 esta EN el tope." if sat else "")),
                            evidence={nm: v, "k0 resultante": k0, "k0 saturado en 1.0": sat},
                            source=str(o.path))

            # coherencia de los parametros de boost entre tramos de produccion
            prods = [s for s in ai.segments
                     if s.mdout and s.mdout.exists and s.mdout.gamd_phase == "prod"]
            keysb = ("EthreshP", "kP", "EthreshD", "kD")
            sets = {tuple(round(s.mdout.gamd_boost.get(x, float("nan")), 6) for x in keysb)
                    for s in prods}
            if len(sets) > 1:
                self.f.error(
                    "GMD-06",
                    f"brazo '{key}': los tramos de produccion no usan los mismos "
                    f"parametros de boost",
                    detail=("Concatenar tramos con boost distinto produce una trayectoria "
                            "que no corresponde a ningun potencial efectivo unico, asi que "
                            "el reweighting con un solo dV por frame deja de tener sentido "
                            "termodinamico. La produccion GaMD debe correr con parametros "
                            "fijos."),
                    evidence={f"tramo {s.index}": str(s.mdout.gamd_boost) for s in prods},
                    source="lineas 'GaMD ... potential boost' de cada md.out")
            elif sets:
                b = prods[0].mdout.gamd_boost
                self.f.info(
                    "GMD-07", f"brazo '{key}': parametros de boost fijos en toda la produccion",
                    evidence={k: v for k, v in b.items()},
                    source="lineas 'GaMD ... potential boost' de cada md.out")

    # --- etapas de solo QC -----------------------------------------------
    def _check_qc_stages(self):
        for st in self.qc_stages:
            o: MdOut | None = st["mdout"]
            if not st["exists"]:
                self.f.warn("PRV-06", f"etapa de QC declarada pero ausente: {st['label']}",
                            evidence={"ruta": st["path"]})
                continue
            if o is None or not o.exists:
                continue
            ev = {"ensemble": o.ensemble, "igamd": o.ctrl.get("igamd"),
                  "fase GaMD": o.gamd_phase,
                  "pasos": f"{o.completed_steps}/{o.requested_steps}",
                  "cierra limpio": o.finished_cleanly,
                  "t [ps]": f"{o.first_time_ps} -> {o.last_time_ps}"}
            if o.truncated:
                req = o.requested_steps or 0
                got = o.completed_steps or 0
                dt = float(o.ctrl.get("dt", 0) or 0)
                self.f.warn(
                    "TRN-03", f"la etapa {st['label']} tampoco llego al final "
                              f"({got * dt / 1000:.2f} de {req * dt / 1000:.2f} ns)",
                    detail=(st["reason"] + "\n\nAunque esta etapa no aporta frames al "
                            "analisis, su truncamiento si tiene consecuencia: lo que esa "
                            "etapa debia dejar preparado para la siguiente quedo a medias.")
                    if st["reason"] else "",
                    evidence=ev, source=str(o.path))
            else:
                self.f.info("PRV-07", f"etapa de QC {st['label']}: completa", evidence=ev)

    # ------------------------------------------------------------------ #
    #  3. presentar
    # ------------------------------------------------------------------ #

    def chain_table(self) -> str:
        """Tabla de la cadena temporal reconstruida, brazo por brazo."""
        rows = []
        for key, ai in self.arms.items():
            for s in ai.segments:
                o = s.mdout
                rows.append([
                    key, s.index, s.traj.name,
                    f"{s.n_frames_kept}" + (f"/{s.n_frames_file}" if s.trimmed else ""),
                    f"{s.t0_ps:.0f}" if s.t0_ps is not None else "?",
                    f"{s.t_last_ps:.0f}" if s.t_last_ps is not None else "?",
                    f"{s.length_ns:.1f}",
                    (o.ensemble if o and o.exists else "?"),
                    (o.gamd_phase if o and o.exists else "-"),
                    ("si" if o and o.exists and o.has_boost else "no"),
                    ("SI" if o and o.exists and o.truncated else ""),
                ])
        return table(rows,
                     ["brazo", "#", "trayectoria", "frames", "t0/ps", "tf/ps", "ns",
                      "ens", "fase", "boost", "trunc"],
                     align="lrlrrrrllll")

    def arm_table(self) -> str:
        rows = []
        for key, ai in self.arms.items():
            rows.append([
                key, ai.role, ai.kind, f"{ai.length_ns:.1f}", ai.n_frames,
                f"{ai.dt_ps:g}", ai.ensemble,
                f"{ai.temperature:g}" if ai.temperature else "?",
                ai.topology_path.name,
                {True: "si", False: "no", None: "?"}[ai.topology_has_1264],
            ])
        return table(rows,
                     ["brazo", "rol", "tipo", "ns", "frames", "ps/fr", "ens", "T/K",
                      "topologia", "12-6-4"],
                     align="lllrrrlrll")

    def to_dict(self) -> dict:
        def seg(s: SegmentInfo) -> dict:
            d = {k: v for k, v in asdict(s).items() if k != "mdout"}
            d["traj"] = str(s.traj)
            if s.mdout and s.mdout.exists:
                o = s.mdout
                d["mdout"] = {
                    "path": str(o.path), "engine": o.engine,
                    "amber_version": o.amber_version, "run_datetime": o.run_datetime,
                    "gpu": o.gpu, "working_dir": o.working_dir,
                    "parm_datestamp": o.parm_datestamp, "parm_hint": o.parm_hint,
                    "inpcrd_hint": o.inpcrd_hint, "natom": o.natom,
                    "box_type": o.box_type, "ensemble": o.ensemble,
                    "thermostat": o.thermostat, "ctrl": o.ctrl,
                    "gamd_phase": o.gamd_phase, "has_boost": o.has_boost,
                    "gamd_boost": o.gamd_boost, "gamd_read_restart": o.gamd_read_restart,
                    "first_step": o.first_step, "first_time_ps": o.first_time_ps,
                    "last_step": o.last_step, "last_time_ps": o.last_time_ps,
                    "start_time_ps": o.start_time_ps,
                    "requested_steps": o.requested_steps,
                    "completed_steps": o.completed_steps,
                    "truncated": o.truncated, "finished_cleanly": o.finished_cleanly,
                    "has_nan": o.has_nan, "error_lines": o.error_lines,
                    "mdin_text": o.mdin_text,
                }
            return d

        out = {"arms": {}, "qc_only_stages": []}
        for key, ai in self.arms.items():
            out["arms"][key] = {
                "kind": ai.kind, "role": ai.role, "label": ai.label,
                "topology_key": ai.topology_key,
                "topology_path": str(ai.topology_path),
                "topology_has_1264": ai.topology_has_1264,
                "topology_stamp": ai.topology_stamp,
                "topology_natom": ai.topology_natom,
                "dt_ps": ai.dt_ps, "n_frames": ai.n_frames,
                "length_ns": ai.length_ns, "ensemble": ai.ensemble,
                "temperature": ai.temperature,
                "t_start_ps": ai.t_start_ps, "t_end_ps": ai.t_end_ps,
                "gaps_ps": ai.gaps_ps,
                "segments": [seg(s) for s in ai.segments],
            }
        for st in self.qc_stages:
            o = st["mdout"]
            out["qc_only_stages"].append({
                "path": st["path"], "label": st["label"], "reason": st["reason"],
                "exists": st["exists"],
                "ensemble": o.ensemble if o and o.exists else None,
                "gamd_phase": o.gamd_phase if o and o.exists else None,
                "truncated": o.truncated if o and o.exists else None,
                "ctrl": o.ctrl if o and o.exists else {},
                "gamd_boost": o.gamd_boost if o and o.exists else {},
                "t_ps": [o.first_time_ps, o.last_time_ps] if o and o.exists else None,
            })
        return out
