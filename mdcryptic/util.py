"""
Utilidades transversales: logging, ejecucion de procesos, envoltorio de cpptraj
y el registro de hallazgos.

El registro de hallazgos (Findings) es deliberadamente tonto: acumula HECHOS
detectados con su evidencia y su severidad, y los vuelca al final. No interpreta
ni decide. Cada hallazgo lleva un `comment` de una linea, que es lo maximo de
interpretacion que este pipeline se permite; el resto es dato crudo con su
procedencia para que lo juzgue quien lea.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import textwrap
import time
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Any, Iterable, Sequence

# --------------------------------------------------------------------------- #
#  Terminal
# --------------------------------------------------------------------------- #

_TTY = sys.stdout.isatty()


def _c(code: str) -> str:
    return code if _TTY else ""


BOLD = _c("\033[1m")
DIM = _c("\033[2m")
RED = _c("\033[31m")
YEL = _c("\033[33m")
GRN = _c("\033[32m")
BLU = _c("\033[34m")
CYA = _c("\033[36m")
OFF = _c("\033[0m")

TERM_W = shutil.get_terminal_size((96, 24)).columns
WRAP = min(TERM_W - 2, 96)


def rule(title: str = "", char: str = "─") -> str:
    """Linea horizontal con titulo opcional."""
    if title:
        try:
            from mdcryptic.state import tracker
            tracker.update(stage=title, progress="0%")
        except Exception:
            pass
    if not title:
        return char * WRAP
    left = char * 3
    right = char * max(0, WRAP - len(title) - 6)
    return f"{left} {BOLD}{title}{OFF} {right}"


def para(text: str, indent: str = "") -> str:
    """Reflowea un parrafo al ancho del terminal."""
    out = []
    for block in text.strip().split("\n\n"):
        out.append(
            textwrap.fill(
                " ".join(block.split()),
                width=WRAP,
                initial_indent=indent,
                subsequent_indent=indent,
            )
        )
    return "\n\n".join(out)


def table(rows: Sequence[Sequence[Any]], headers: Sequence[str] | None = None,
          align: str | None = None) -> str:
    """Tabla de texto monoespaciada. align es una cadena tipo 'lrr'."""
    rows = [[("" if c is None else str(c)) for c in r] for r in rows]
    if headers:
        allr = [list(headers)] + rows
    else:
        allr = rows
    if not allr:
        return ""
    ncol = max(len(r) for r in allr)
    for r in allr:
        r.extend([""] * (ncol - len(r)))
    w = [max(len(r[i]) for r in allr) for i in range(ncol)]
    align = (align or "l" * ncol).ljust(ncol, "l")

    def fmt(r, bold=False):
        cells = []
        for i, c in enumerate(r):
            cells.append(c.rjust(w[i]) if align[i] == "r" else c.ljust(w[i]))
        line = "  ".join(cells).rstrip()
        return f"{BOLD}{line}{OFF}" if bold else line

    out = []
    if headers:
        out.append(fmt(list(headers), bold=True))
        out.append("  ".join("-" * x for x in w))
    out.extend(fmt(r) for r in rows)
    return "\n".join(out)


def human_bytes(n: float) -> str:
    for u in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or u == "TB":
            return f"{n:.1f} {u}" if u != "B" else f"{int(n)} B"
        n /= 1024.0
    return f"{n:.1f} TB"


def human_time(seconds: float) -> str:
    if seconds < 90:
        return f"{seconds:.0f} s"
    if seconds < 5400:
        return f"{seconds / 60:.0f} min"
    return f"{seconds / 3600:.1f} h"


# --------------------------------------------------------------------------- #
#  Logging
# --------------------------------------------------------------------------- #

class Log:
    """Logger minimo con eco a fichero. Nivel unico, prefijos por tipo."""

    def __init__(self, path: Path | None = None, quiet: bool = False):
        self.path = Path(path) if path else None
        self.quiet = quiet
        self._fh = None
        if self.path:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self._fh = open(self.path, "a", buffering=1)
            self._fh.write(f"\n===== sesion {time.strftime('%Y-%m-%d %H:%M:%S')} =====\n")

    def _emit(self, prefix: str, msg: str, color: str = ""):
        plain = f"{prefix}{msg}"
        if self._fh:
            self._fh.write(plain + "\n")
        if not self.quiet:
            print(f"{color}{prefix}{OFF}{msg}", flush=True)

    def info(self, msg: str):
        self._emit("", msg)

    def step(self, msg: str):
        self._emit("==> ", msg, CYA + BOLD)

    def ok(self, msg: str):
        self._emit("  ok  ", msg, GRN)

    def warn(self, msg: str):
        self._emit("  AVISO  ", msg, YEL + BOLD)

    def err(self, msg: str):
        self._emit("  ERROR  ", msg, RED + BOLD)

    def detail(self, msg: str):
        for line in str(msg).rstrip().split("\n"):
            self._emit("        ", line, DIM)

    def raw(self, msg: str):
        if self._fh:
            self._fh.write(str(msg) + "\n")
        if not self.quiet:
            print(msg, flush=True)


# --------------------------------------------------------------------------- #
#  Hallazgos
# --------------------------------------------------------------------------- #

SEVERITIES = ("INFO", "WARN", "ERROR")


@dataclass
class Finding:
    """
    Un hecho detectado sobre los datos, con su evidencia.

    code      identificador estable (p.ej. 'HAM-01'), para poder citarlo
    severity  INFO | WARN | ERROR
    title     una linea, factual
    detail    parrafo describiendo QUE se midio y COMO
    evidence  dict de valores medidos, con sus unidades en la clave
    source    de donde salio el dato (fichero, comando)
    comment   una sola linea de interpretacion, opcional. Explicitamente
              separada del hecho para que se pueda ignorar.
    """
    code: str
    severity: str
    title: str
    detail: str = ""
    evidence: dict = field(default_factory=dict)
    source: str = ""
    comment: str = ""

    def __post_init__(self):
        if self.severity not in SEVERITIES:
            raise ValueError(f"severidad invalida: {self.severity}")


class Findings:
    """Registro acumulativo de hallazgos. Se serializa a JSON y a Markdown."""

    def __init__(self, log: Log | None = None):
        self._items: list[Finding] = []
        self.log = log

    def add(self, code: str, severity: str, title: str, detail: str = "",
            evidence: dict | None = None, source: str = "", comment: str = "") -> Finding:
        f = Finding(code, severity, title, detail, evidence or {}, source, comment)
        self._items.append(f)
        if self.log:
            # INFO en tono tenue: hay decenas por corrida y son contexto, no
            # alarma. WARN y ERROR a plena voz, en el momento en que ocurren.
            fn = {"INFO": self.log.detail, "WARN": self.log.warn, "ERROR": self.log.err}[severity]
            fn(f"[{code}] {title}")
        return f

    def info(self, code, title, **kw):
        return self.add(code, "INFO", title, **kw)

    def warn(self, code, title, **kw):
        return self.add(code, "WARN", title, **kw)

    def error(self, code, title, **kw):
        return self.add(code, "ERROR", title, **kw)

    def __len__(self):
        return len(self._items)

    def __iter__(self) -> Iterable[Finding]:
        return iter(self._items)

    def by_severity(self, sev: str) -> list[Finding]:
        return [f for f in self._items if f.severity == sev]

    @property
    def n_error(self) -> int:
        return len(self.by_severity("ERROR"))

    @property
    def n_warn(self) -> int:
        return len(self.by_severity("WARN"))

    def to_json(self, path: Path):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text(
            json.dumps([asdict(f) for f in self._items], indent=2, ensure_ascii=False),
            encoding="utf-8",
        )

    def to_markdown(self, path: Path | None = None, title: str = "Hallazgos") -> str:
        order = {"ERROR": 0, "WARN": 1, "INFO": 2}
        items = sorted(self._items, key=lambda f: (order[f.severity], f.code))
        out = [f"# {title}", ""]
        if not items:
            out.append("No se registro ningun hallazgo.")
        else:
            out += [
                f"{len(self.by_severity('ERROR'))} ERROR · "
                f"{len(self.by_severity('WARN'))} AVISO · "
                f"{len(self.by_severity('INFO'))} INFO",
                "",
                "| Codigo | Sev. | Hallazgo |",
                "|---|---|---|",
            ]
            for f in items:
                out.append(f"| `{f.code}` | {f.severity} | {f.title} |")
            out.append("")
            for f in items:
                out += ["---", "", f"## `{f.code}` · {f.severity} · {f.title}", ""]
                if f.detail:
                    out += [f.detail.strip(), ""]
                if f.evidence:
                    out += ["| Magnitud | Valor |", "|---|---|"]
                    for k, v in f.evidence.items():
                        out.append(f"| {k} | `{v}` |")
                    out.append("")
                if f.source:
                    out += [f"*Fuente:* `{f.source}`", ""]
                if f.comment:
                    out += [f"*Comentario:* {f.comment}", ""]
        text = "\n".join(out)
        if path:
            Path(path).parent.mkdir(parents=True, exist_ok=True)
            Path(path).write_text(text, encoding="utf-8")
        return text

    def terminal_summary(self) -> str:
        order = {"ERROR": 0, "WARN": 1, "INFO": 2}
        items = sorted(self._items, key=lambda f: (order[f.severity], f.code))
        if not items:
            return "Sin hallazgos."
        col = {"ERROR": RED + BOLD, "WARN": YEL + BOLD, "INFO": DIM}
        out = []
        for f in items:
            out.append(f"{col[f.severity]}{f.severity:<5}{OFF} {f.code:<8} {f.title}")
            if f.comment:
                out.append(f"{DIM}                  {f.comment}{OFF}")
        return "\n".join(out)


# --------------------------------------------------------------------------- #
#  Procesos
# --------------------------------------------------------------------------- #

class ToolError(RuntimeError):
    """Un binario externo fallo. Lleva la salida para poder explicar por que."""

    def __init__(self, cmd, returncode, stdout, stderr):
        self.cmd, self.returncode = cmd, returncode
        self.stdout, self.stderr = stdout, stderr
        tail = (stderr or stdout or "").strip().split("\n")[-25:]
        super().__init__(
            f"'{cmd[0]}' salio con codigo {returncode}.\n" + "\n".join(tail)
        )


def run(cmd: Sequence[str], cwd: Path | None = None, env: dict | None = None,
        timeout: float | None = None, check: bool = True,
        stdin_text: str | None = None) -> subprocess.CompletedProcess:
    """Ejecuta un comando capturando salida. Lanza ToolError con la cola del log."""
    cmd = [str(c) for c in cmd]
    e = dict(os.environ)
    if env:
        e.update({k: str(v) for k, v in env.items()})
    p = subprocess.run(
        cmd, cwd=str(cwd) if cwd else None, env=e, input=stdin_text,
        capture_output=True, text=True, timeout=timeout,
    )
    if check and p.returncode != 0:
        raise ToolError(cmd, p.returncode, p.stdout, p.stderr)
    return p


def which(name: str, extra_dirs: Sequence[str] = ()) -> str | None:
    """Busca un binario en el PATH y luego en directorios adicionales."""
    p = shutil.which(name)
    if p:
        return p
    for d in extra_dirs:
        cand = Path(d) / name
        if cand.is_file() and os.access(cand, os.X_OK):
            return str(cand)
    return None


# --------------------------------------------------------------------------- #
#  cpptraj
# --------------------------------------------------------------------------- #

class Cpptraj:
    """
    Envoltorio de cpptraj. Escribe el script de entrada a disco antes de
    ejecutarlo, siempre, para que quede como registro reproducible de lo que se
    hizo: cada .cpptraj de results/ se puede volver a lanzar a mano tal cual.
    """

    def __init__(self, binary: str | None = None, log: Log | None = None):
        self.binary = binary or which("cpptraj")
        if not self.binary:
            raise ToolError(["cpptraj"], 127, "", "cpptraj no esta en el PATH")
        self.log = log

    def version(self) -> str:
        p = run([self.binary, "--version"], check=False)
        return (p.stdout + p.stderr).strip().split("\n")[0]

    def run_script(self, script: str, workdir: Path, name: str,
                   timeout: float | None = None) -> str:
        workdir = Path(workdir)
        workdir.mkdir(parents=True, exist_ok=True)
        inp = workdir / f"{name}.cpptraj"
        inp.write_text(script, encoding="utf-8")
        logf = workdir / f"{name}.log"
        if self.log:
            self.log.detail(f"cpptraj -i {inp}")
        p = run([self.binary, "-i", str(inp)], cwd=workdir, check=False, timeout=timeout)
        out = p.stdout + p.stderr
        logf.write_text(out, encoding="utf-8")
        # cpptraj devuelve 0 aun con errores de accion; hay que mirar el texto.
        bad = [ln for ln in out.split("\n") if ln.startswith("Error:")]
        if p.returncode != 0 or bad:
            raise ToolError([self.binary, "-i", str(inp)], p.returncode or 1, p.stdout,
                            "\n".join(bad) or p.stderr)
        return out

    def n_frames(self, top: Path, traj: Path) -> int:
        p = run([self.binary, "-p", str(top), "-y", str(traj), "-tl"], check=False)
        for line in (p.stdout + p.stderr).split("\n"):
            if "Frames:" in line:
                return int(line.split("Frames:")[1].split()[0])
        raise ToolError([self.binary, "-tl"], 1, p.stdout,
                        f"no pude leer el numero de frames de {traj}")

    def mask_info(self, top: Path, mask: str) -> dict:
        """
        Cuantos atomos y que residuos selecciona una mascara en esta topologia.

        Se apoya en `resinfo`, que imprime una tabla con una fila por residuo
        seleccionado, y en el `Mask [...] corresponds to N atoms` que cpptraj
        emite al resolver la mascara. cpptraj no acepta `-i -`, asi que el
        script va a un fichero temporal.
        """
        import tempfile
        script = (f"parm {top}\n"
                  f"resinfo {mask}\n"
                  f"atominfo {mask}\n"
                  f"quit\n")
        with tempfile.TemporaryDirectory() as td:
            f = Path(td) / "maskinfo.cpptraj"
            f.write_text(script, encoding="utf-8")
            p = run([self.binary, "-i", str(f)], cwd=td, check=False)
        out = p.stdout + p.stderr
        if "Error:" in out and "selected" not in out:
            bad = [ln for ln in out.split("\n") if ln.startswith("Error:")]
            raise ToolError([self.binary], 1, out, "\n".join(bad))

        # resinfo imprime:  "#Res    Name First    Last Natom  Nres  MolNum"
        # y luego una fila por residuo. Se toma la primera columna (indice) y la
        # segunda (nombre).
        residues: list[tuple[int, str]] = []
        in_res = False
        for line in out.split("\n"):
            if line.lstrip().startswith("#Res"):
                in_res = True
                continue
            if in_res:
                parts = line.split()
                if len(parts) >= 2 and parts[0].isdigit():
                    residues.append((int(parts[0]), parts[1]))
                elif parts and not parts[0].isdigit():
                    in_res = False

        # atominfo imprime "N atoms selected." antes de su tabla.
        natoms = 0
        for line in out.split("\n"):
            ls = line.strip()
            if ls.endswith("atoms selected.") or ls.endswith("atom selected."):
                tok = ls.split()[0]
                if tok.isdigit():
                    natoms = max(natoms, int(tok))
        return {"mask": mask, "n_atoms": natoms,
                "n_residues": len(set(r[0] for r in residues)),
                "residues": sorted(set(residues))}


# --------------------------------------------------------------------------- #
#  Ficheros
# --------------------------------------------------------------------------- #

def ensure_dir(p: Path) -> Path:
    p = Path(p)
    p.mkdir(parents=True, exist_ok=True)
    return p


def write_json(path: Path, obj: Any):
    Path(path).parent.mkdir(parents=True, exist_ok=True)

    def default(o):
        try:
            import numpy as np
            if isinstance(o, np.ndarray):
                return o.tolist()
            if isinstance(o, (np.integer,)):
                return int(o)
            if isinstance(o, (np.floating,)):
                return float(o)
            if isinstance(o, (np.bool_,)):
                return bool(o)
        except ImportError:
            pass
        if isinstance(o, Path):
            return str(o)
        if isinstance(o, set):
            return sorted(o)
        raise TypeError(f"no serializable: {type(o)}")

    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False, default=default),
                          encoding="utf-8")


def read_json(path: Path) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def free_ram_gb() -> float:
    try:
        import psutil
        return psutil.virtual_memory().available / 1024 ** 3
    except ImportError:
        pass
    try:
        for line in Path("/proc/meminfo").read_text().split("\n"):
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float("nan")


def free_disk_gb(path: Path) -> float:
    st = os.statvfs(str(path))
    return st.f_bavail * st.f_frsize / 1024 ** 3


def total_ram_gb() -> float:
    try:
        for line in Path("/proc/meminfo").read_text().split("\n"):
            if line.startswith("MemTotal:"):
                return int(line.split()[1]) / 1024 ** 2
    except OSError:
        pass
    return float("nan")


class Timer:
    """Cronometro de contexto. `with Timer() as t: ...` -> t.elapsed."""

    def __enter__(self):
        self.t0 = time.perf_counter()
        return self

    def __exit__(self, *a):
        self.elapsed = time.perf_counter() - self.t0

    def __str__(self):
        return human_time(getattr(self, "elapsed", 0.0))
