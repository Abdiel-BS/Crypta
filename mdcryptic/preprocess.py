"""
Concatenacion y preparacion de las trayectorias.

De cada brazo se producen dos versiones, porque ningun compromiso unico sirve
para todo:

  SOLUTO   proteina + ligando + metal, sin aguas ni sal, con autoimage y
           alineado por RMS sobre la referencia. Todos los frames (o el stride
           que se pida). Es la base de RMSD, RMSF, PCA, DCCM, clustering,
           deteccion de cavidades y geometria de bolsillos. Pesa ~10 veces
           menos que el sistema completo, que es lo que hace viable tenerla
           entera en disco y recorrerla muchas veces.

  COMPLETO todo el sistema con aguas e iones, solo con autoimage, estriada. Es
           la base de la hidratacion y de la coordinacion del metal, que son
           justo los analisis que necesitan el solvente explicito. Se estria
           porque el agua se reorganiza en decenas de ps: muestrear cada 10 ps
           no aporta informacion independiente y multiplica el coste por diez.

Lo que este modulo NO hace en silencio:
  - no rellena huecos entre tramos: el eje de tiempo real los conserva
  - no promedia sobre frames solapados: si dos tramos se solapan, lo dice el
    modulo de procedencia y el recorte es una decision explicita
  - no descarta la ventana inicial por su cuenta: eso es el paso `discard`
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .amberout import parse_gamdlog
from .config import Arm, Config
from .util import (Cpptraj, Findings, Log, Timer, ensure_dir, human_bytes,
                   write_json)


@dataclass
class ArmData:
    """Rutas y ejes de tiempo de un brazo ya preprocesado."""
    key: str
    solute_traj: Path
    solute_top: Path
    full_traj: Path | None
    full_top: Path
    n_frames: int
    dt_ps: float
    t_sim_ps: np.ndarray = field(default_factory=lambda: np.array([]))
    t_ana_ns: np.ndarray = field(default_factory=lambda: np.array([]))
    seg_id: np.ndarray = field(default_factory=lambda: np.array([]))
    dV: np.ndarray | None = None            # kcal/mol, solo brazos GaMD
    dV_total: np.ndarray | None = None
    dV_dih: np.ndarray | None = None
    full_stride: int = 1
    discard_frames: int = 0                 # lo fija el paso `discard`

    @property
    def length_ns(self) -> float:
        return self.n_frames * self.dt_ps / 1000.0

    def valid_slice(self) -> slice:
        """La ventana valida: todo menos los frames descartados al inicio."""
        return slice(self.discard_frames, self.n_frames)

    @property
    def n_valid(self) -> int:
        return max(0, self.n_frames - self.discard_frames)


class Preprocessor:
    """Genera las trayectorias derivadas. Reanudable: no repite lo ya hecho."""

    def __init__(self, cfg: Config, findings: Findings, log: Log, cpptraj: Cpptraj):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cpptraj
        self.outdir = ensure_dir(cfg.stage_dir("02_preprocessing"))
        self.data: dict[str, ArmData] = {}
        self.solute_top: Path | None = None

    # ------------------------------------------------------------------ #
    #  scripts de cpptraj
    # ------------------------------------------------------------------ #

    def _trajin_lines(self, arm: Arm, stride: int = 1) -> list[str]:
        """
        Una linea `trajin` por tramo, con el rango de `keep` traducido a la
        sintaxis de cpptraj (`trajin fichero inicio fin offset`).
        """
        lines = []
        for seg in arm.segments:
            n = seg.n_frames_file or 0
            first, last = seg.kept_indices(n)
            if n:
                last = min(last, n)
            lines.append(f"trajin {seg.traj} {first} {last} {stride}")
        return lines

    def _solute_script(self, key: str, arm: Arm, out_traj: Path) -> str:
        c = self.cfg
        top = c.topologies[arm.topology]
        m = c.masks
        ref = c.get("preprocess", "reference")
        ref_mask = c["preprocess"]["reference_mask"]
        stride = int(c["preprocess"]["solute"]["stride"])
        L = [
            f"# --- SOLUTO, brazo '{key}' ---------------------------------------",
            f"# Generado por MD_CRYPTIC_ANALYSIS. Se puede relanzar tal cual:",
            f"#   cpptraj -i {out_traj.parent / (out_traj.stem + '_solute.cpptraj')}",
            f"parm {top} [sys]",
        ]
        L += self._trajin_lines(arm, stride)
        L.append("")
        L.append("# autoimage antes que nada: si una molecula esta partida por la")
        L.append("# frontera periodica, cualquier distancia que la cruce sale mal.")
        L.append(f"autoimage anchor {m['protein']}")
        if c["preprocess"]["pbc_check"]:
            L += ["",
                  "# Control de integridad PBC: distancias entre centros de masa.",
                  "# Un salto de imagen no corregido aparece como un salto discreto",
                  "# de decenas de A en estas series, no como una deriva suave."]
            pb = out_traj.parent / f"pbc_check_{key}.dat"
            if m.get("ligand"):
                L.append(f"distance d_prot_lig {m['protein']} {m['ligand']} out {pb}")
            if m.get("metal"):
                L.append(f"distance d_prot_metal {m['protein']} {m['metal']} out {pb}")
            if m.get("ligand") and m.get("metal"):
                L.append(f"distance d_lig_metal {m['ligand']} {m['metal']} out {pb}")
        L += ["", f"strip {m['solvent']} outprefix solute"]
        if ref:
            L += ["",
                  "# Alineamiento RMS contra una referencia externa comun a todos los",
                  "# brazos. Con una referencia comun, los RMSD de brazos que empiezan",
                  "# en instantes distintos son directamente comparables.",
                  f"reference {ref} parm {top} [ref]",
                  f"rms fit_ref ref [ref] {ref_mask} out "
                  f"{out_traj.parent / f'fit_rms_{key}.dat'} mass"]
        else:
            L += ["", f"rms fit_first first {ref_mask} out "
                      f"{out_traj.parent / f'fit_rms_{key}.dat'} mass"]
        L += ["",
              "# box nobox: la version soluto no tiene caja, y dejar una caja",
              "# heredada del sistema solvatado haria que cpptraj aplicara imagen",
              "# minima en analisis posteriores sobre un volumen que ya no existe.",
              "box nobox",
              f"trajout {out_traj} netcdf",
              "go", "quit", ""]
        return "\n".join(L)

    def _full_script(self, key: str, arm: Arm, out_traj: Path) -> str:
        c = self.cfg
        top = c.topologies[arm.topology]
        m = c.masks
        stride = int(c["preprocess"]["full"]["stride"])
        L = [f"# --- SISTEMA COMPLETO, brazo '{key}', stride {stride} ------------",
             f"parm {top} [sys]"]
        L += self._trajin_lines(arm, stride)
        L += ["",
              f"autoimage anchor {m['protein']}",
              f"trajout {out_traj} netcdf",
              "go", "quit", ""]
        return "\n".join(L)

    # ------------------------------------------------------------------ #
    #  ejes de tiempo
    # ------------------------------------------------------------------ #

    def _time_axes(self, key: str, arm: Arm, stride: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Construye tres vectores por frame de la trayectoria concatenada:

          t_sim_ps  tiempo de simulacion real de Amber. Conserva los huecos, asi
                    que puede no ser equiespaciado. Es el eje honesto.
          t_ana_ns  tiempo de analisis: indice * dt, desde 0. Equiespaciado por
                    construccion. Es el eje que permite superponer brazos que
                    empiezan en instantes distintos de la cadena.
          seg_id    de que tramo viene cada frame, para poder colorear por tramo
                    y localizar un artefacto.
        """
        ts, ta, sid = [], [], []
        for seg in arm.segments:
            n = seg.n_frames_file or 0
            first, last = seg.kept_indices(n)
            if n:
                last = min(last, n)
            idx = np.arange(first, last + 1, stride)
            if seg.t0_ps is None:
                base = np.nan
            else:
                base = seg.t0_ps
            # t0_ps es el tiempo del PRIMER frame del fichero (indice 1)
            ts.append(base + (idx - 1) * arm.dt_ps)
            sid.append(np.full(idx.size, arm.segments.index(seg) + 1))
        t_sim = np.concatenate(ts) if ts else np.array([])
        seg_id = np.concatenate(sid) if sid else np.array([])
        t_ana = np.arange(t_sim.size) * arm.dt_ps * stride / 1000.0
        return t_sim, t_ana, seg_id

    # ------------------------------------------------------------------ #
    #  gamd.log
    # ------------------------------------------------------------------ #

    def _concat_gamdlog(self, key: str, arm: Arm) -> tuple[np.ndarray, np.ndarray] | None:
        """
        Concatena los gamd.log de los tramos aplicando LOS MISMOS recortes que a
        la trayectoria, y escribe un gamd.log unico con la columna total_nstep
        renumerada de forma monotona.

        Es el punto donde un reweighting se rompe en silencio si no se cuida: el
        dV de la fila i tiene que ser el dV del frame i de la trayectoria
        concatenada, y eso solo se cumple si los recortes son identicos.
        """
        rows, header = [], None
        for seg in arm.segments:
            if not seg.gamdlog:
                continue
            g = parse_gamdlog(seg.gamdlog)
            if not g.exists or g.data is None:
                self.f.warn("PRE-01",
                            f"brazo '{key}': gamd.log ausente o vacio en {seg.gamdlog}",
                            detail=("Sin dV para este tramo no se puede reponderar el "
                                    "brazo completo."),
                            evidence={"ruta": str(seg.gamdlog)})
                return None
            header = header or g.header
            n = seg.n_frames_file or g.n_rows
            first, last = seg.kept_indices(n)
            last = min(last, g.n_rows)
            rows.append(g.data[first - 1:last, :])
        if not rows:
            return None
        data = np.vstack(rows)

        # renumerar la columna 2 (total_nstep) para que sea monotona
        out = data.copy()
        off = 0.0
        i0 = 0
        for blk in rows:
            n = blk.shape[0]
            out[i0:i0 + n, 1] = blk[:, 1] + off
            off = out[i0 + n - 1, 1]
            i0 += n

        path = self.outdir / key / f"gamd_{key}.log"
        ensure_dir(path.parent)
        with open(path, "w", encoding="utf-8") as fh:
            for h in (header or []):
                fh.write(h + "\n")
            for r in out:
                fh.write("%12d %12d %22.12f %22.12f %22.12f %22.12f %22.12f %22.12f\n"
                         % (int(r[0]), int(r[1]), r[2], r[3], r[4], r[5], r[6], r[7]))
        self.log.ok(f"gamd.log concatenado: {path.name}  ({out.shape[0]} filas)")
        return out[:, 6], out[:, 7]

    # ------------------------------------------------------------------ #
    #  ejecucion
    # ------------------------------------------------------------------ #

    def run(self, force: bool = False) -> dict[str, ArmData]:
        c = self.cfg
        st_sol = int(c["preprocess"]["solute"]["stride"])
        st_full = int(c["preprocess"]["full"]["stride"])
        need_full = c.enabled("hydration") or c.enabled("metal_site")

        for key, arm in c.arms.items():
            d = ensure_dir(self.outdir / key)
            sol = d / f"{key}_solute.nc"
            full = d / f"{key}_full_stride{st_full}.nc"

            # --- soluto ---------------------------------------------------
            if sol.is_file() and not force:
                self.log.info(f"brazo '{key}': soluto ya existe, se salta "
                              f"({human_bytes(sol.stat().st_size)})")
            else:
                self.log.step(f"brazo '{key}': generando version soluto")
                script = self._solute_script(key, arm, sol)
                with Timer() as t:
                    self.cp.run_script(script, d, f"{key}_solute")
                self.log.ok(f"{sol.name}  {human_bytes(sol.stat().st_size)}  en {t}")

            # el prmtop del soluto que escribe `strip outprefix solute`
            cand = list(d.glob("solute.*prmtop")) + list(d.glob("solute.*"))
            sol_top = next((p for p in cand if p.suffix != ".nc" and p.is_file()), None)
            if sol_top and self.solute_top is None:
                canonical = self.outdir / "solute.prmtop"
                if not canonical.is_file():
                    canonical.write_bytes(sol_top.read_bytes())
                self.solute_top = canonical
                self.f.info(
                    "PRE-02", "topologia de soluto derivada",
                    detail=("Se genero quitando el solvente de la topologia del brazo "
                            f"'{key}'. Todos los brazos comparten numero y orden de "
                            "atomos, asi que esta misma topologia lee la version soluto "
                            "de cualquiera de ellos."),
                    evidence={"topologia origen": str(c.topologies[arm.topology]),
                              "topologia de soluto": str(canonical),
                              "mascara de solvente": c.masks["solvent"]})

            n_sol = self.cp.n_frames(self.solute_top or c.topologies[arm.topology], sol)

            # --- sistema completo ------------------------------------------
            full_path = None
            if need_full:
                if full.is_file() and not force:
                    self.log.info(f"brazo '{key}': sistema completo ya existe, se salta")
                    full_path = full
                else:
                    self.log.step(f"brazo '{key}': generando sistema completo "
                                  f"(stride {st_full})")
                    try:
                        with Timer() as t:
                            self.cp.run_script(self._full_script(key, arm, full),
                                               d, f"{key}_full")
                        full_path = full
                        self.log.ok(f"{full.name}  {human_bytes(full.stat().st_size)}  en {t}")
                    except Exception as e:                       # noqa: BLE001
                        self.f.warn(
                            "PRE-03", f"brazo '{key}': no se pudo generar el sistema completo",
                            detail=("Los analisis que necesitan solvente explicito "
                                    "(hidratacion, coordinacion del metal) no se podran "
                                    "hacer sobre este brazo. El resto no se ve afectado."),
                            evidence={"error": str(e)[:400]})
            else:
                self.log.info(f"brazo '{key}': sistema completo no hace falta "
                              f"(hidratacion y sitio del metal desactivados)")

            # --- ejes de tiempo --------------------------------------------
            t_sim, t_ana, seg_id = self._time_axes(key, arm, st_sol)
            if t_sim.size != n_sol:
                self.f.warn(
                    "PRE-04",
                    f"brazo '{key}': el eje de tiempo tiene {t_sim.size} puntos y la "
                    f"trayectoria {n_sol} frames",
                    detail=("El eje de tiempo se construye de los recortes declarados en el "
                            "config; los frames los cuenta cpptraj sobre el fichero escrito. "
                            "Un desajuste significa que algun `keep` o algun t0_ps no "
                            "describe lo que hay en el .nc. Los tiempos de las figuras "
                            "podrian estar desplazados."),
                    evidence={"puntos del eje": t_sim.size, "frames del .nc": n_sol})
                k = min(t_sim.size, n_sol)
                t_sim, t_ana, seg_id = t_sim[:k], t_ana[:k], seg_id[:k]

            # --- dV ---------------------------------------------------------
            dVt = dVd = dV = None
            if arm.is_gamd:
                got = self._concat_gamdlog(key, arm)
                if got is not None:
                    dVt, dVd = got
                    if st_sol > 1:
                        dVt, dVd = dVt[::st_sol], dVd[::st_sol]
                    if dVt.size != n_sol:
                        self.f.error(
                            "PRE-05",
                            f"brazo '{key}': {dVt.size} valores de dV para {n_sol} frames",
                            detail=("Cada frame de la trayectoria necesita su dV para poder "
                                    "reponderar. Con este desajuste el reweighting asignaria "
                                    "pesos desplazados, sin que nada falle visiblemente. "
                                    "Se recorta al minimo comun y se registra."),
                            evidence={"valores de dV": dVt.size, "frames": n_sol,
                                      "diferencia": dVt.size - n_sol},
                            comment="Ajusta `keep` para que frames y filas de gamd.log cuadren.")
                        k = min(dVt.size, n_sol)
                        dVt, dVd = dVt[:k], dVd[:k]
                    dV = dVt + dVd

            ad = ArmData(
                key=key, solute_traj=sol,
                solute_top=self.solute_top or c.topologies[arm.topology],
                full_traj=full_path, full_top=c.topologies[arm.topology],
                n_frames=n_sol, dt_ps=arm.dt_ps * st_sol,
                t_sim_ps=t_sim, t_ana_ns=t_ana, seg_id=seg_id,
                dV=dV, dV_total=dVt, dV_dih=dVd, full_stride=st_full,
            )
            self.data[key] = ad
            self._write_axes(ad)

        self._check_pbc()
        return self.data

    # ------------------------------------------------------------------ #

    def _write_axes(self, ad: ArmData):
        d = ensure_dir(self.outdir / ad.key)
        cols = [ad.t_ana_ns, ad.t_sim_ps, ad.seg_id]
        names = "frame  t_analysis_ns  t_simulation_ps  segment"
        if ad.dV is not None:
            cols += [ad.dV_total, ad.dV_dih, ad.dV]
            names += "  dV_total_kcal  dV_dihedral_kcal  dV_sum_kcal"
        n = min(len(c) for c in cols)
        arr = np.column_stack([np.arange(1, n + 1)] + [c[:n] for c in cols])
        np.savetxt(d / f"time_axis_{ad.key}.dat", arr,
                   header=names + "\n"
                          "# t_analysis_ns: indice*dt desde 0, equiespaciado, para superponer brazos\n"
                          "# t_simulation_ps: tiempo real de Amber, CONSERVA los huecos entre tramos",
                   fmt="%12.6g")
        np.save(d / f"time_axis_{ad.key}.npy", arr)

    def _check_pbc(self):
        """
        Revisa las series de distancia entre centros de masa buscando saltos
        discretos, que es la firma de una imagen periodica sin corregir.
        """
        if not self.cfg["preprocess"]["pbc_check"]:
            return
        for key, ad in self.data.items():
            p = self.outdir / key / f"pbc_check_{key}.dat"
            if not p.is_file():
                continue
            try:
                arr = np.loadtxt(p, comments="#")
            except (OSError, ValueError):
                continue
            if arr.ndim < 2 or arr.shape[0] < 3:
                continue
            worst_name, worst_jump = "", 0.0
            with open(p) as fh:
                hdr = fh.readline().lstrip("#").split()
            for j in range(1, arr.shape[1]):
                jump = float(np.max(np.abs(np.diff(arr[:, j]))))
                if jump > worst_jump:
                    worst_jump = jump
                    worst_name = hdr[j] if j < len(hdr) else f"col{j}"
            # un salto de mas de 5 A entre frames consecutivos no es dinamica
            if worst_jump > 5.0:
                self.f.warn(
                    "PRE-06", f"brazo '{key}': posible salto de imagen periodica",
                    detail=("La distancia entre centros de masa de dos grupos que estan "
                            "unidos cambio de golpe entre dos frames consecutivos. Eso no "
                            "es dinamica: es que autoimage no reunio bien las moleculas en "
                            "algun frame, o que el ligando salio de la caja y volvio por el "
                            "otro lado. Cualquier distancia medida en esos frames es falsa."),
                    evidence={"serie": worst_name,
                              "salto maximo entre frames [A]": round(worst_jump, 2),
                              "fichero": str(p)},
                    comment="Prueba autoimage con otro anchor, o 'unwrap' antes de autoimage.")
            else:
                self.f.info(
                    "PRE-07", f"brazo '{key}': integridad PBC correcta",
                    evidence={"salto maximo entre frames [A]": round(worst_jump, 2),
                              "umbral usado [A]": 5.0})

    def to_dict(self) -> dict:
        return {
            k: {
                "solute_traj": str(v.solute_traj),
                "solute_top": str(v.solute_top),
                "full_traj": str(v.full_traj) if v.full_traj else None,
                "n_frames": v.n_frames, "dt_ps": v.dt_ps,
                "length_ns": v.length_ns,
                "t_sim_ps": [float(v.t_sim_ps[0]), float(v.t_sim_ps[-1])] if v.t_sim_ps.size else None,
                "has_dV": v.dV is not None,
                "discard_frames": v.discard_frames,
                "full_stride": v.full_stride,
            } for k, v in self.data.items()
        }
