"""
Lector de ficheros md.out de pmemd/sander y de gamd.log.

Lee lo que pmemd DECLARA que hizo, no lo que el .in pedia. Es la diferencia
importante: un .in dice la intencion, un md.out dice el hecho. Todo el modulo de
procedencia se apoya en esta distincion.

Del md.out se extrae:
  - el bloque `File Assignments`: que topologia y que coordenadas se usaron
    de verdad (las rutas vienen truncadas a 30 caracteres por pmemd, asi que se
    guardan como pista, no como identidad)
  - `| Version = ... Date = ... Time = ...`: el sello de version del prmtop.
    ESTO si identifica la topologia sin ambiguedad, porque tleap/parmed lo
    escriben con la fecha de creacion. Es como se distingue una topologia de su
    variante con 12-6-4 cuando el nombre viene cortado.
  - la seccion `2. CONTROL DATA FOR THE RUN`: el namelist tal como pmemd lo
    interpreto, con los defaults ya aplicados
  - primer y ultimo bloque NSTEP/TIME
  - si el fichero cierra con `Total wall time` (terminacion normal) o no
  - presencia de NaN
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# Palabras del namelist que nos interesan del bloque CONTROL DATA.
_CTRL_KEYS = (
    "imin", "irest", "ntx", "ntxo", "ntpr", "ntwx", "ntwr", "ntwv", "ntwe",
    "iwrap", "ioutfm", "nstlim", "dt", "nscm", "ntb", "ntp", "pres0", "taup",
    "ntt", "temp0", "tempi", "gamma_ln", "ig", "ntc", "ntf", "cut", "ntr",
    "igb", "ipol", "igamd", "iE", "irest_gamd", "ntcmd", "ntcmdprep",
    "nteb", "ntebprep", "ntave", "sigma0P", "sigma0D", "iEP", "iED",
)

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


@dataclass
class MdOut:
    """Lo que un md.out declara sobre su propia corrida."""
    path: Path
    exists: bool = False

    # motor
    engine: str = ""
    amber_version: str = ""
    run_datetime: str = ""
    working_dir: str = ""
    gpu: str = ""

    # ficheros (rutas TRUNCADAS por pmemd: sirven de pista, no de identidad)
    mdin_hint: str = ""
    inpcrd_hint: str = ""
    parm_hint: str = ""

    # identidad real de la topologia
    parm_version: str = ""
    parm_datestamp: str = ""          # "MM/DD/YY HH:MM:SS" tal como lo escribio tleap

    # recursos del sistema
    natom: int | None = None
    nres: int | None = None
    box_type: str = ""

    # namelist efectivo, tal como pmemd lo interpreto (defaults ya aplicados)
    ctrl: dict = field(default_factory=dict)
    # texto literal del .in, tal como quedo copiado en el md.out
    mdin_text: str = ""
    # tiempo que pmemd leyo del fichero de coordenadas de entrada
    start_time_ps: float | None = None

    # trayectoria energetica
    first_step: int | None = None
    first_time_ps: float | None = None
    last_step: int | None = None
    last_time_ps: float | None = None
    n_energy_blocks: int = 0

    # estado final
    finished_cleanly: bool = False
    has_nan: bool = False
    error_lines: list[str] = field(default_factory=list)

    # GaMD: lineas de parametros que imprime pmemd
    gamd_lines: list[str] = field(default_factory=list)
    gamd_boost: dict = field(default_factory=dict)   # EthreshP,kP,k0P,EthreshD,kD,k0D
    gamd_read_restart: dict = field(default_factory=dict)

    # ------------------------------------------------------------------ #

    @property
    def completed_steps(self) -> int | None:
        """Pasos efectivamente alcanzados en ESTE tramo."""
        if self.last_step is None:
            return None
        return int(self.last_step)

    @property
    def requested_steps(self) -> int | None:
        v = self.ctrl.get("nstlim")
        return int(v) if v is not None else None

    @property
    def truncated(self) -> bool:
        """True si el tramo no llego a nstlim o no cerro limpiamente."""
        req, got = self.requested_steps, self.completed_steps
        if req is None or got is None:
            return not self.finished_cleanly
        return (got < req) or (not self.finished_cleanly)

    @property
    def frame_interval_ps(self) -> float | None:
        ntwx, dt = self.ctrl.get("ntwx"), self.ctrl.get("dt")
        if not ntwx or not dt:
            return None
        return float(ntwx) * float(dt)

    @property
    def ensemble(self) -> str:
        """
        NVE / NVT / NPT, deducido de ntb, ntp y del termostato.

        Ojo: pmemd NO imprime `ntt` en el bloque CONTROL DATA; imprime el
        encabezado del termostato que eligio ("Langevin dynamics temperature
        regulation:"). Por eso `ntt` se recupera de ese encabezado y no del
        namelist. Deducirlo del .in seria menos fiable, porque el .in expresa
        la intencion y esto expresa el hecho.
        """
        ntb = self.ctrl.get("ntb")
        ntp = self.ctrl.get("ntp")
        ntt = self.ctrl.get("ntt")
        if ntb is None:
            return "?"
        if int(ntb) == 0:
            return "vacio/GB"
        if ntp is not None and int(ntp) > 0:
            return "NPT"
        return "NVT" if (ntt is not None and int(ntt) > 0) else "NVE"

    @property
    def thermostat(self) -> str:
        ntt = self.ctrl.get("ntt")
        names = {0: "ninguno", 1: "weak-coupling (Berendsen)", 2: "Andersen",
                 3: "Langevin", 9: "OIN", 10: "SINR", 11: "Bussi"}
        return names.get(int(ntt), str(ntt)) if ntt is not None else "?"

    @property
    def has_boost(self) -> bool:
        """
        True si en ESTE tramo se aplico boost de verdad.

        No basta con igamd>0: la etapa de estadistica corre con igamd=3 pero con
        nstlim = ntcmd, o sea que nunca sale de la fase de cMD y el boost no se
        aplica a ningun frame. Se distingue por si pmemd imprimio parametros de
        boost no nulos.
        """
        ig = self.ctrl.get("igamd")
        if not ig or int(ig) == 0:
            return False
        kP = self.gamd_boost.get("kP")
        kD = self.gamd_boost.get("kD")
        return bool((kP and abs(kP) > 0) or (kD and abs(kD) > 0))

    @property
    def igamd_label(self) -> str:
        """Que boost pidio el namelist."""
        ig = self.ctrl.get("igamd")
        return {None: "sin GaMD", 0: "sin GaMD", 1: "total", 2: "dihedral",
                3: "dual (total+dihedral)"}.get(int(ig) if ig is not None else None,
                                                f"igamd={ig}")

    @property
    def gamd_phase(self) -> str:
        """cmd | stats | equil | prod | n/a, deducido del namelist efectivo."""
        ig = self.ctrl.get("igamd")
        if not ig or int(ig) == 0:
            return "n/a"
        ntcmd = int(self.ctrl.get("ntcmd") or 0)
        nteb = int(self.ctrl.get("nteb") or 0)
        if ntcmd > 0 and nteb == 0:
            return "stats"
        if nteb > 0:
            return "equil"
        return "prod"


def _to_num(s: str):
    s = s.strip().replace("D", "E").replace("d", "e")
    try:
        v = float(s)
    except ValueError:
        return None
    return int(v) if v == int(v) and "." not in s and "e" not in s.lower() else v


def parse_mdout(path: str | Path, tail_bytes: int = 400_000) -> MdOut:
    """
    Parsea un md.out. Lee la cabecera completa y solo la cola del cuerpo, para
    no cargar en memoria ficheros de 8 MB cuando lo unico que hace falta del
    cuerpo es el ultimo bloque de energias.
    """
    p = Path(path)
    o = MdOut(path=p)
    if not p.is_file():
        return o
    o.exists = True
    size = p.stat().st_size

    with open(p, "r", errors="replace") as fh:
        head = fh.read(min(size, 120_000))
        if size > 120_000:
            fh.seek(max(0, size - tail_bytes))
            tail = fh.read()
        else:
            tail = head

    # --- motor y entorno ---------------------------------------------------
    m = re.search(r"Amber\s+(\d+)\s+(\w+)", head)
    if m:
        o.amber_version, o.engine = m.group(1), m.group(2)
    m = re.search(r"Executable path:\s*(.+)", head)
    if m:
        o.engine = m.group(1).strip() or o.engine
    m = re.search(r"Run on (\S+) at (\S+)", head)
    if m:
        o.run_datetime = f"{m.group(1)} {m.group(2)}"
    m = re.search(r"Working directory:\s*(.+)", head)
    if m:
        o.working_dir = m.group(1).strip()
    m = re.search(r"CUDA Device Name:\s*(.+)", head)
    if m:
        o.gpu = m.group(1).strip()

    # --- File Assignments (rutas truncadas a 30 chars por pmemd) -----------
    for key, attr in (("MDIN", "mdin_hint"), ("INPCRD", "inpcrd_hint"),
                      ("PARM", "parm_hint")):
        m = re.search(rf"^\|\s*{key}:\s*(.+?)\s*$", head, re.M)
        if m:
            setattr(o, attr, m.group(1).strip())

    # --- sello de version del prmtop: ESTO identifica la topologia ---------
    m = re.search(r"\|\s*Version\s*=\s*(\S+)\s*Date\s*=\s*(\S+)\s*Time\s*=\s*(\S+)", head)
    if m:
        o.parm_version = m.group(1)
        o.parm_datestamp = f"{m.group(2)} {m.group(3)}"

    # --- recursos ----------------------------------------------------------
    m = re.search(r"NATOM\s*=\s*(\d+)", head)
    if m:
        o.natom = int(m.group(1))
    m = re.search(r"NRES\s*=\s*(\d+)", head)
    if m:
        o.nres = int(m.group(1))
    m = re.search(r"BOX TYPE:\s*(.+)", head)
    if m:
        o.box_type = m.group(1).strip()

    # --- namelist efectivo -------------------------------------------------
    blk = head
    m = re.search(r"2\.\s+CONTROL\s+DATA.*?(?=\n-{20,}\n\s*3\.)", head, re.S)
    if m:
        blk = m.group(0)
    for k in _CTRL_KEYS:
        mm = re.search(rf"\b{re.escape(k)}\s*=\s*({_NUM})", blk)
        if mm:
            v = _to_num(mm.group(1))
            if v is not None:
                o.ctrl[k] = v

    # --- termostato: pmemd imprime el encabezado, no ntt -------------------
    for pat_h, ntt_val in (
        (r"Langevin dynamics temperature regulation", 3),
        (r"Berendsen dynamics temperature regulation", 1),
        (r"weak-coupling.*temperature regulation", 1),
        (r"Andersen.*temperature regulation", 2),
        (r"Optimized Isokinetic Nose-Hoover", 9),
        (r"Stochastic Isokinetic Nose-Hoover", 10),
        (r"Bussi.*temperature regulation", 11),
    ):
        if re.search(pat_h, head, re.I):
            o.ctrl.setdefault("ntt", ntt_val)
            break

    # --- tiempo leido del fichero de coordenadas de entrada ----------------
    m = re.search(rf"begin time read from input coords\s*=\s*({_NUM})", head)
    if m:
        o.start_time_ps = float(m.group(1))

    # --- copia literal del .in ---------------------------------------------
    m = re.search(r"Here is the input file:\s*\n(.*?)\n\s*\n\s*(?:Note:|\|)",
                  head, re.S)
    if m:
        o.mdin_text = m.group(1).rstrip()

    # --- bloque GaMD autoritativo (pmemd lo imprime aparte del namelist) ---
    # Formato:
    #   | Gaussian Accelerated Molecular Dynamics (GaMD)
    #   | igamd,iEP,iED       =          3         1         1
    #   | ntcmd,nteb,ntave    =          0         0    100000
    #   | ntcmdprep,ntebprep  =          0         0
    #   | sigma0P,sigma0D     =         6.0000        6.0000
    for names, pat_g in (
        (("igamd", "iEP", "iED"),
         rf"\|\s*igamd,iEP,iED\s*=\s*({_NUM})\s+({_NUM})\s+({_NUM})"),
        (("ntcmd", "nteb", "ntave"),
         rf"\|\s*ntcmd,nteb,ntave\s*=\s*({_NUM})\s+({_NUM})\s+({_NUM})"),
        (("ntcmdprep", "ntebprep"),
         rf"\|\s*ntcmdprep,ntebprep\s*=\s*({_NUM})\s+({_NUM})"),
        (("sigma0P", "sigma0D"),
         rf"\|\s*sigma0P,sigma0D\s*=\s*({_NUM})\s+({_NUM})"),
    ):
        mm = re.search(pat_g, head)
        if mm:
            for nm, val in zip(names, mm.groups()):
                v = _to_num(val)
                if v is not None:
                    o.ctrl[nm] = v

    # --- GaMD: lineas que imprime pmemd ------------------------------------
    for line in head.split("\n"):
        if "GaMD" in line and any(t in line for t in
                                  ("boost", "parameters", "Apply", "Run initial")):
            o.gamd_lines.append(line.rstrip())
    m = re.search(
        r"GaMD total potential boost:\s*EthreshP,kP,k0P\s*=\s*"
        rf"({_NUM})\s+({_NUM})\s+({_NUM})", head)
    if m:
        o.gamd_boost.update(EthreshP=float(m.group(1)), kP=float(m.group(2)),
                            k0P=float(m.group(3)))
    m = re.search(
        r"GaMD dihedral potential boost:\s*EthreshD,kD,k0D\s*=\s*"
        rf"({_NUM})\s+({_NUM})\s+({_NUM})", head)
    if m:
        o.gamd_boost.update(EthreshD=float(m.group(1)), kD=float(m.group(2)),
                            k0D=float(m.group(3)))
    m = re.search(
        r"Read GaMD restart parameters:\s*VmaxP,VminP,VavgP,sigmaVP\s*=\s*"
        rf"({_NUM})\s+({_NUM})\s+({_NUM})\s+({_NUM})", head)
    if m:
        o.gamd_read_restart.update(
            VmaxP=float(m.group(1)), VminP=float(m.group(2)),
            VavgP=float(m.group(3)), sigmaVP=float(m.group(4)))
    m = re.search(
        r"Read GaMD restart parameters:\s*VmaxD,VminD,VavgD,sigmaVD\s*=\s*"
        rf"({_NUM})\s+({_NUM})\s+({_NUM})\s+({_NUM})", head)
    if m:
        o.gamd_read_restart.update(
            VmaxD=float(m.group(1)), VminD=float(m.group(2)),
            VavgD=float(m.group(3)), sigmaVD=float(m.group(4)))

    # --- bloques NSTEP -----------------------------------------------------
    pat = re.compile(rf"NSTEP\s*=\s*(\d+)\s+TIME\(PS\)\s*=\s*({_NUM})")
    first = pat.search(head)
    if first:
        o.first_step = int(first.group(1))
        o.first_time_ps = float(first.group(2))
    hits = pat.findall(tail)
    if hits:
        # el ultimo bloque real es el de mayor NSTEP (los de RMS FLUCT repiten)
        steps = [(int(a), float(b)) for a, b in hits]
        o.last_step, o.last_time_ps = max(steps, key=lambda t: t[0])
    o.n_energy_blocks = len(pat.findall(head)) + (len(hits) if tail is not head else 0)

    # --- estado final ------------------------------------------------------
    o.finished_cleanly = "Total wall time" in tail
    o.has_nan = bool(re.search(r"\bNaN\b", tail)) or bool(re.search(r"\bNaN\b", head))
    for line in (head + "\n" + tail).split("\n"):
        ls = line.strip()
        if ls.startswith("ERROR") or ls.startswith("Error:") or "Calculation halted" in ls:
            if ls not in o.error_lines:
                o.error_lines.append(ls)

    return o


# --------------------------------------------------------------------------- #
#  gamd.log
# --------------------------------------------------------------------------- #

GAMD_COLS = ("ntwx", "total_nstep", "V_unboosted", "Vdih_unboosted",
             "force_weight_total", "force_weight_dih", "dV_total", "dV_dih")


@dataclass
class GamdLog:
    """Contenido de un gamd.log. Las columnas 7 y 8 son los dV en kcal/mol."""
    path: Path
    exists: bool = False
    n_rows: int = 0
    header: list[str] = field(default_factory=list)
    data: np.ndarray | None = None

    def col(self, name: str) -> np.ndarray:
        if self.data is None or not self.n_rows:
            return np.array([])
        return self.data[:, GAMD_COLS.index(name)]

    @property
    def dV_total(self) -> np.ndarray:
        return self.col("dV_total")

    @property
    def dV_dih(self) -> np.ndarray:
        return self.col("dV_dih")

    @property
    def dV(self) -> np.ndarray:
        """Boost total aplicado = dV_total + dV_dih. Es lo que entra al reweighting."""
        if self.data is None or not self.n_rows:
            return np.array([])
        return self.dV_total + self.dV_dih


def parse_gamdlog(path: str | Path) -> GamdLog:
    p = Path(path)
    g = GamdLog(path=p)
    if not p.is_file():
        return g
    g.exists = True
    rows, header = [], []
    with open(p, "r", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                header.append(s)
                continue
            parts = s.split()
            if len(parts) < 8:
                continue
            try:
                rows.append([float(x) for x in parts[:8]])
            except ValueError:
                continue
    g.header = header
    g.n_rows = len(rows)
    g.data = np.asarray(rows, dtype=float) if rows else None
    return g


def has_1264(prmtop: str | Path) -> bool | None:
    """
    True si la topologia lleva el flag LENNARD_JONES_CCOEF, o sea si tiene
    parametros 12-6-4 (Li-Merz) para los cationes. None si no se puede leer.
    """
    p = Path(prmtop)
    if not p.is_file():
        return None
    with open(p, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("%FLAG") and "LENNARD_JONES_CCOEF" in line:
                return True
    return False


def prmtop_stamp(prmtop: str | Path) -> str:
    """
    Devuelve el sello 'DATE = MM/DD/YY HH:MM:SS' de la cabecera del prmtop, que
    es lo que pmemd copia al md.out. Sirve para casar un md.out con el fichero
    de topologia exacto que uso, sin depender de la ruta truncada.
    """
    p = Path(prmtop)
    if not p.is_file():
        return ""
    with open(p, "r", errors="replace") as fh:
        first = fh.readline()
    m = re.search(r"DATE\s*=\s*(\S+)\s+(\S+)", first)
    return f"{m.group(1)} {m.group(2)}" if m else ""


def prmtop_natom(prmtop: str | Path) -> int | None:
    """Numero de atomos leido del bloque POINTERS del prmtop."""
    p = Path(prmtop)
    if not p.is_file():
        return None
    with open(p, "r", errors="replace") as fh:
        seen = False
        for line in fh:
            if line.startswith("%FLAG POINTERS"):
                seen = True
                continue
            if seen and line.startswith("%FORMAT"):
                continue
            if seen:
                parts = line.split()
                if parts and parts[0].lstrip("-").isdigit():
                    return int(parts[0])
                return None
    return None
