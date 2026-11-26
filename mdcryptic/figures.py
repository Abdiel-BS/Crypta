"""
Figuras.

Estetica heredada de MD_POCKET_ANALYSIS y generalizada a N brazos. Las reglas
estan en `mdcryptic/style.py`; en resumen:

  * el color codifica el METODO (azul sin boost, rojo con boost), no el fichero
  * el eje de tiempo es CRONOLOGICO: los brazos van uno tras otro en el orden en
    que ocurrieron, con la frontera marcada
  * la leyenda nunca pisa los datos
  * cada panel lleva su letra y una frase que dice que se esta mirando

Los rotulos van en INGLES cientifico, para que la figura sea reutilizable en un
manuscrito; los titulos de panel y las notas al pie, en el idioma del informe.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
from matplotlib.gridspec import GridSpec                         # noqa: E402
from matplotlib.lines import Line2D                              # noqa: E402
from matplotlib.patches import Patch                             # noqa: E402

from . import style as S                                         # noqa: E402
from .util import Log, ensure_dir                                # noqa: E402


class Figures:
    """Genera todas las figuras. Cada metodo devuelve la ruta o None."""

    def __init__(self, cfg, log: Log, armdata: dict | None = None,
                 provenance=None):
        self.cfg = cfg
        self.log = log
        self.outdir = ensure_dir(cfg.stage_dir("10_figures"))
        self.dpi = int(cfg["figures"]["dpi"])
        self.formats = list(cfg["figures"]["formats"])
        self.made: dict[str, Path] = {}
        S.setup(self.dpi)
        self.tl = (S.Timeline(armdata, provenance, cfg) if armdata else None)
        self.prov = provenance

    # ------------------------------------------------------------------ #

    def save(self, fig, name: str, note: str = ""):
        if note:
            fig.text(.005, -.012, note, fontsize=7, color="#555555", va="top")
        for ext in self.formats:
            fig.savefig(self.outdir / f"{name}.{ext}")
        plt.close(fig)
        p = self.outdir / f"{name}.{self.formats[0]}"
        self.made[name] = p
        self.log.ok(f"figura {name}")
        return p

    def prune(self, keep_extra: list[str] | None = None) -> list[str]:
        """
        Borra las figuras de corridas anteriores que esta ya no produce.

        Sin esto el directorio acumula figuras de versiones distintas del
        pipeline con la MISMA numeracion: al renumerar, una corrida vieja dejaba
        `fig13_dccm.png` y la nueva escribia `fig13_pocketminer.png`, y el
        directorio acababa con dos "figura 13" con contenidos distintos. Quien
        abriera la carpeta no tenia forma de saber cual era la vigente.

        Solo se borra dentro de `10_figures/`, solo ficheros `fig*` con una
        extension declarada en el config, y solo los que esta corrida NO ha
        escrito. Los subdirectorios (`pymol/`) no se tocan.
        """
        keep = set(self.made) | set(keep_extra or [])
        removed = []
        for p in sorted(self.outdir.iterdir()):
            if not p.is_file() or not p.name.startswith("fig"):
                continue
            if p.suffix.lstrip(".") not in self.formats:
                continue
            if p.stem in keep:
                continue
            try:
                p.unlink()
                removed.append(p.name)
            except OSError:
                continue
        if removed:
            self.log.info(f"{len(removed)} figura(s) obsoleta(s) de corridas "
                          f"anteriores borradas de 10_figures/")
            self.log.detail(", ".join(sorted({r.rsplit('.', 1)[0]
                                              for r in removed})))
        return removed

    def color(self, arm: str) -> str:
        return self.tl.color(arm) if (self.tl and arm in self.tl) \
            else self.cfg.arm_color(arm)

    @property
    def _chrono_note(self) -> str:
        return ("Eje de presentacion: los brazos se dibujan consecutivos en el orden "
                "cronologico de la simulacion. La linea de trazos marca el cambio de "
                "brazo; NO garantiza continuidad fisica (ver el informe de hallazgos). "
                "El tiempo de simulacion real de cada frame esta en "
                "02_preprocessing/time_axis_<brazo>.dat")

    # ================================================================== #
    #  1. procedencia
    # ================================================================== #

    def fig_provenance(self, prov, name="fig01_provenance"):
        arms = prov.arms
        fig = plt.figure(figsize=(12.5, .95 * len(arms) + 3.4))
        gs = GridSpec(2, 1, figure=fig, height_ratios=[2.2, 1.0], hspace=.55)

        ax = fig.add_subplot(gs[0])
        yt, yl = [], []
        for i, (key, ai) in enumerate(arms.items()):
            y = len(arms) - i
            yt.append(y)
            yl.append(key)
            col = self.color(key)
            for s in ai.segments:
                if s.t0_ps is None or s.t_last_ps is None:
                    continue
                w = (s.t_last_ps - s.t0_ps) / 1000.0
                trunc = bool(s.mdout and s.mdout.exists and s.mdout.truncated)
                ax.barh(y, w, left=s.t0_ps / 1000.0, height=.46, color=col,
                        alpha=.9 if not trunc else .45, zorder=3,
                        edgecolor="black" if trunc else "none", lw=1.0,
                        hatch="//" if trunc else None)
                if w > 12:
                    ax.text((s.t0_ps / 1000.0) + w / 2, y, f"{s.index}",
                            ha="center", va="center", fontsize=7,
                            color="white", fontweight="bold", zorder=4)
                if trunc:
                    ax.text((s.t0_ps / 1000.0) + w / 2, y + .34, "truncado",
                            ha="center", fontsize=6.5, color="#a00000")
            for a, b in ai.gaps_ps:
                ax.plot([a / 1000.0, b / 1000.0], [y, y], color=S.C["ref"],
                        lw=2.6, zorder=5, solid_capstyle="butt")
            lab = (f"{ai.ensemble} · {ai.length_ns:.0f} ns · "
                   f"{'12-6-4' if ai.topology_has_1264 else 'LJ 12-6'}")
            ax.text(ai.t_end_ps / 1000.0 + 4, y, lab, va="center", fontsize=7.6,
                    color="#333333")
        # Huecos ENTRE brazos: son los grandes, los que el eje cronologico de
        # las demas figuras esconde. Se dibujan como una banda gris con su
        # duracion escrita encima, porque un salto de 200 ns entre dos brazos
        # cambia por completo lo que significa compararlos.
        ordered = sorted(
            [(k, ai) for k, ai in arms.items() if ai.t_start_ps is not None],
            key=lambda kv: kv[1].t_start_ps)
        for (ka, a), (kb, b) in zip(ordered, ordered[1:]):
            if a.t_end_ps is None or b.t_start_ps is None:
                continue
            g = (b.t_start_ps - a.t_end_ps) / 1000.0
            if g <= 1.0:
                continue
            ya = len(arms) - list(arms).index(ka)
            yb = len(arms) - list(arms).index(kb)
            ax.axvspan(a.t_end_ps / 1000.0, b.t_start_ps / 1000.0,
                       color=S.C["ref"], alpha=.10, lw=0, zorder=1)
            ym = (ya + yb) / 2
            ax.annotate("", xy=(b.t_start_ps / 1000.0, ym),
                        xytext=(a.t_end_ps / 1000.0, ym),
                        arrowprops=dict(arrowstyle="<->", color=S.C["ref"], lw=1.2),
                        zorder=6)
            ax.text((a.t_end_ps + b.t_start_ps) / 2000.0, ym + .10,
                    f"{g:.0f} ns fuera del analisis", ha="center", va="bottom",
                    fontsize=7.2, color=S.C["ref"], fontweight="bold", zorder=6)

        ax.set_yticks(yt)
        ax.set_yticklabels(yl, fontsize=8.5)
        ax.set_xlabel("Amber simulation time (ns)")
        S.panel_title(ax, "A", "Cadena de simulacion en tiempo real de Amber. "
                              "Los huecos rojos y los tramos rayados son lo que el "
                              "eje cronologico de las demas figuras no puede mostrar.")
        ax.set_ylim(.4, len(arms) + .8)
        ax.grid(axis="x")

        ax2 = fig.add_subplot(gs[1])
        if self.tl:
            for a in self.tl:
                ax2.barh(1, a.x1 - a.x0, left=a.x0, height=.4, color=a.color,
                         alpha=.9, zorder=3)
                ax2.text((a.x0 + a.x1) / 2, 1.32,
                         f"{a.key}\n{'GaMD' if a.kind == 'gamd' else 'cMD'}  "
                         f"{a.x1 - a.x0:.0f} ns",
                         ha="center", va="bottom", fontsize=7.5, color=a.color,
                         fontweight="bold")
                if a.x0 > 0:
                    ax2.axvline(a.x0, color="k", ls="--", lw=.9, zorder=4)
            ax2.set_xlim(0, self.tl.total)
        ax2.set_yticks([])
        ax2.set_ylim(.6, 2.0)
        ax2.set_xlabel("Analysis time (ns)  —  eje de presentacion de las figuras 2 a 6")
        S.panel_title(ax2, "B", "El mismo estudio en el eje que usan las demas figuras: "
                               "los brazos, consecutivos y sin los huecos.")
        ax2.grid(axis="x")

        h, l = ([Patch(color=S.C["cmd"]), Patch(color=S.C["gamd"]),
                 Patch(facecolor="white", edgecolor="k", hatch="//"),
                 Line2D([], [], color=S.C["ref"], lw=2.6),
                 Patch(color=S.C["ref"], alpha=.25)],
                ["sin boost (cMD)", "con boost (GaMD)",
                 "tramo truncado", "hueco dentro de un brazo",
                 "tiempo simulado que NO entra en el analisis"])
        S.fig_legend(fig, h, l, ncol=3)
        S.suptitle(fig, 1, "Procedencia de las trayectorias analizadas",
                   "Reconstruida de los md.out, no de los ficheros de entrada")
        return self.save(fig, name)

    # ================================================================== #
    #  2. QC termodinamico
    # ================================================================== #

    def fig_thermo(self, series: dict, name="fig02_thermodynamic_qc"):
        panels = [("TEMP", "Temperature (K)", "temperatura"),
                  ("PRESS", "Pressure (bar)", "presion"),
                  ("VOLUME", "Box volume (Å$^3$)", "volumen de la caja"),
                  ("Density", "Density (g cm$^{-3}$)", "densidad"),
                  ("EPtot", "Potential energy (kcal mol$^{-1}$)", "energia potencial"),
                  ("GAMD", "GaMD boost (kcal mol$^{-1}$)", "boost de GaMD")]
        avail = [p for p in panels if any(p[0] in s for s in series.values())]
        if not avail or not self.tl:
            return None
        n = len(avail)
        fig = plt.figure(figsize=(12.4, 1.75 * n + 1.6))
        gs = GridSpec(n, 2, figure=fig, width_ratios=[3.6, 1.0],
                      hspace=.30, wspace=.05)
        letters = "ABCDEFGH"
        for i, (kk, lab, es) in enumerate(avail):
            ax = fig.add_subplot(gs[i, 0])
            axh = fig.add_subplot(gs[i, 1])
            dist = {}
            for arm, s in series.items():
                if kk not in s or arm not in self.tl:
                    continue
                y = np.asarray(s[kk], dtype=float)
                t = self.tl.t(arm, y.size)
                S.trace(ax, t, y, self.color(arm))
                dist[arm] = y
            self.tl.decorate(ax, labels=(i == 0))
            ax.set_ylabel(lab)
            S.panel_title(ax, letters[i], es.capitalize(),
                          pad=(17 if i == 0 else 6))
            if i < n - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Analysis time (ns)")
            S.side_hist(axh, dist, {k: self.color(k) for k in dist})
            axh.set_ylim(ax.get_ylim())
        h, l = self.tl.kind_handles()
        S.fig_legend(fig, h, l, ncol=3)
        S.suptitle(fig, 2, "Control de calidad termodinamico",
                   "Leido de los md.out. Curva fina: dato por frame. "
                   "Curva gruesa: media movil. Derecha: distribucion sobre el brazo")
        return self.save(fig, name, self._chrono_note)

    # ================================================================== #
    #  3. RMSD global y por region
    # ================================================================== #

    def fig_rmsd(self, structural: dict, armdata: dict, name="fig03_rmsd"):
        if not self.tl:
            return None
        rows = []
        base = next(iter(structural.values()), {})
        r0 = base.get("rmsd")
        if r0 is not None and getattr(r0, "ndim", 0) == 2:
            cols = [("bb", 1, "Esqueleto  (C, CA, N)"),
                    ("ca", 2, "Carbonos alfa  (1-168)")]
            if r0.shape[1] > 3:
                cols.append(("lig", 3, "Ligando  (atomos pesados)"))
            for tag, j, lab in cols:
                d = {}
                for arm, sd in structural.items():
                    a = sd.get("rmsd")
                    if a is not None and getattr(a, "ndim", 0) == 2 and a.shape[1] > j:
                        d[arm] = a[:, j]
                if d:
                    rows.append((lab, d, S.C["grey"]))
        # regiones y conjuntos de interes
        reg_names: list[str] = []
        for sd in structural.values():
            for k in (sd.get("regions") or {}):
                if k not in reg_names:
                    reg_names.append(k)
        for rn in reg_names:
            d = {arm: sd["regions"][rn] for arm, sd in structural.items()
                 if (sd.get("regions") or {}).get(rn) is not None}
            if d:
                pretty = rn.replace("reg_", "").replace("set_", "")
                kind = "region funcional" if rn.startswith("reg_") else "conjunto de interes"
                rows.append((f"{pretty}   ({kind})", d, S.C["pocket"]))
        if not rows:
            return None

        n = len(rows)
        fig = plt.figure(figsize=(12.6, 1.62 * n + 1.8))
        gs = GridSpec(n, 3, figure=fig, width_ratios=[3.4, 1.0, .82],
                      hspace=.34, wspace=.08)
        letters = "ABCDEFGHIJKLMN"
        for i, (lab, d, col) in enumerate(rows):
            ax = fig.add_subplot(gs[i, 0])
            axh = fig.add_subplot(gs[i, 1])
            axp = fig.add_subplot(gs[i, 2])
            for arm, y in d.items():
                if arm not in self.tl:
                    continue
                S.trace(ax, self.tl.t(arm, len(y)), y, self.color(arm))
            self.tl.decorate(ax, labels=(i == 0))
            ax.set_ylabel("RMSD (Å)")
            S.panel_title(ax, letters[i % len(letters)], lab,
                          pad=(17 if i == 0 else 6))
            if i < n - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Analysis time (ns)")
            S.side_hist(axh, d, {k: self.color(k) for k in d})
            axh.set_ylim(ax.get_ylim())
            S.percentile_box(axp, d)
        h, l = self.tl.kind_handles()
        S.fig_legend(fig, h, l, ncol=3)
        S.suptitle(fig, 3, "RMSD respecto de la estructura de referencia",
                   "Medido con `nofit` sobre la trayectoria ya alineada globalmente: "
                   "mide la deformacion de cada region respecto del resto, no el "
                   "movimiento de la proteina entera")
        return self.save(fig, name, self._chrono_note)

    # ================================================================== #
    #  4. RMSF por residuo
    # ================================================================== #

    def fig_rmsf(self, structural: dict, name="fig04_rmsf"):
        prof = {}
        for arm, sd in structural.items():
            rf = sd.get("rmsf")
            if rf is not None and getattr(rf, "ndim", 0) == 2:
                prof[arm] = (rf[:, 0].astype(int), rf[:, 1])
        if not prof:
            return None
        tsets = self.cfg["target_sets"] or {}
        regions = self.cfg.masks.get("regions") or {}
        res = next(iter(prof.values()))[0]

        fig = plt.figure(figsize=(13.2, 9.6))
        gs = GridSpec(3, 3, figure=fig, height_ratios=[2.5, 2.0, 1.9],
                      hspace=.62, wspace=.28)

        # --- A: perfil por residuo -----------------------------------
        ax = fig.add_subplot(gs[0, :])
        S.shade_regions(ax, regions)
        for arm, (r, y) in prof.items():
            ax.plot(r, y, lw=1.15, color=self.color(arm),
                    label=f"{arm} ({'GaMD' if self.tl and self.tl[arm].kind == 'gamd' else 'cMD'})")
        ymax = max(y.max() for _, y in prof.values())
        S.headroom(ax, .30)
        marks = [(S.C["pocket"], "v", 6.0), (S.C["resil"], "^", 6.0),
                 (S.C["mut"], "o", 4.0), (S.C["metal"], "s", 4.0)]
        for (nm, spec), (col, mk, ms) in zip(tsets.items(), marks * 4):
            rr = [x for x in (spec.get("residues") or []) if 1 <= x <= res.max()]
            yy = [max(p[1][x - 1] for p in prof.values()) + ymax * .055 for x in rr]
            ax.plot(rr, yy, marker=mk, ls="", ms=ms, color=col, clip_on=False,
                    zorder=6, label=f"set: {nm}")
        ax.set_xlim(0, res.max() + 1)
        ax.set_xlabel("Residue number")
        ax.set_ylabel("C$\\alpha$ RMSF (Å)")
        S.panel_title(ax, "A", "Flexibilidad por residuo. Los marcadores sobre la curva "
                              "son los conjuntos de interes previo declarados en el config.")
        ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.5,
                  handlelength=1.4)

        # --- B: distribucion por grupo -------------------------------
        groups = []
        for nm, spec in tsets.items():
            rr = [x for x in (spec.get("residues") or []) if 1 <= x <= res.max()]
            if len(rr) >= 2:
                groups.append((nm[:16], rr, S.C["pocket"]))
        for nm, mask in regions.items():
            rr = _mask_residues(mask, int(res.max()))
            if len(rr) >= 2:
                groups.append((nm[:16], rr, S.C["sw1"]))
        allres = set(res.tolist())
        used = set().union(*[set(g[1]) for g in groups]) if groups else set()
        rest = sorted(allres - used)
        if rest:
            groups.append(("resto", rest, S.C["grey"]))

        ax2 = fig.add_subplot(gs[1, :])
        if groups:
            narm = len(prof)
            width = .8 / max(1, narm)
            for k, (nm, sel, col) in enumerate(groups):
                for a, (arm, (r, y)) in enumerate(prof.items()):
                    off = -0.4 + width * (a + .5)
                    v = np.array([y[s - 1] for s in sel if s - 1 < y.size])
                    if not v.size:
                        continue
                    bp = ax2.boxplot([v], positions=[k + off], widths=width * .8,
                                     patch_artist=True, showfliers=False,
                                     medianprops=dict(color="k", lw=1.1))
                    bp["boxes"][0].set(facecolor=self.color(arm), alpha=.50,
                                       edgecolor=self.color(arm))
                    rng = np.random.default_rng(k * 10 + a)
                    ax2.scatter(np.full(v.size, k + off) + rng.normal(0, width * .10, v.size),
                                v, s=6, color=col, zorder=4, lw=0, alpha=.85)
            ax2.set_xticks(np.arange(len(groups)))
            ax2.set_xticklabels([g[0] for g in groups], fontsize=7.8)
            ax2.set_ylabel("C$\\alpha$ RMSF (Å)")
            S.panel_title(ax2, "B", "Distribucion del RMSF por grupo. Cajas: un brazo cada "
                                    "una, en el orden de la leyenda. Puntos: residuos "
                                    "individuales.")
            ax2.legend(handles=[Patch(color=self.color(a), alpha=.6, label=a)
                                for a in prof],
                       loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.5)

        # --- C: diferencia entre brazos ------------------------------
        ax3 = fig.add_subplot(gs[2, :])
        keys = list(prof)
        if len(keys) >= 2:
            ref_arm = self.cfg.baseline_arm if self.cfg.baseline_arm in prof else keys[0]
            other = [k for k in keys if k != ref_arm]
            tgt = other[-1]
            r, ya = prof[ref_arm]
            _, yb = prof[tgt]
            n = min(ya.size, yb.size)
            delta = yb[:n] - ya[:n]
            cols = np.array([S.C["grey"]] * n, dtype=object)
            for (nm, spec), col in zip(tsets.items(),
                                       [S.C["pocket"], S.C["resil"], S.C["mut"],
                                        S.C["metal"]] * 4):
                for x in (spec.get("residues") or []):
                    if 1 <= x <= n:
                        cols[x - 1] = col
            ax3.bar(r[:n], delta, color=list(cols), width=.85, lw=0)
            ax3.axhline(0, color="k", lw=.7)
            S.shade_regions(ax3, regions, y_text=.02)
            ax3.set_xlim(0, res.max() + 1)
            ax3.set_xlabel("Residue number")
            ax3.set_ylabel(f"$\\Delta$RMSF (Å)")
            S.panel_title(ax3, "C", f"Cambio de movilidad: {tgt} menos {ref_arm}. "
                                    f"Barras coloreadas por conjunto de interes.")
            ax3.legend(handles=[Patch(color=c, label=nm)
                                for nm, c in zip(list(tsets)[:4],
                                                 [S.C["pocket"], S.C["resil"],
                                                  S.C["mut"], S.C["metal"]])]
                               + [Patch(color=S.C["grey"], label="resto")],
                       loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.5)
        S.suptitle(fig, 4, "Flexibilidad por residuo y por clase",
                   "RMSF sobre la ventana valida de cada brazo")
        return self.save(fig, name)

    # ================================================================== #
    #  5. compacidad y exposicion
    # ================================================================== #

    def fig_global(self, structural: dict, armdata: dict, name="fig05_rgyr_sasa"):
        if not self.tl:
            return None
        rows = [("rgyr", 1, "Radius of gyration (Å)", "Compacidad global"),
                ("sasa", 1, "SASA (Å$^2$)", "Superficie accesible al solvente")]
        rows = [r for r in rows
                if any(sd.get(r[0]) is not None for sd in structural.values())]
        if not rows:
            return None
        fig = plt.figure(figsize=(12.4, 2.0 * len(rows) + 1.6))
        gs = GridSpec(len(rows), 3, figure=fig, width_ratios=[3.4, 1.0, .82],
                      hspace=.32, wspace=.08)
        for i, (key, j, lab, title) in enumerate(rows):
            ax = fig.add_subplot(gs[i, 0])
            axh = fig.add_subplot(gs[i, 1])
            axp = fig.add_subplot(gs[i, 2])
            d = {}
            for arm, sd in structural.items():
                a = sd.get(key)
                if a is None or getattr(a, "ndim", 0) != 2 or arm not in self.tl:
                    continue
                y = a[:, j]
                S.trace(ax, self.tl.t(arm, y.size), y, self.color(arm))
                d[arm] = y
            self.tl.decorate(ax, labels=(i == 0))
            ax.set_ylabel(lab)
            S.panel_title(ax, "AB"[i], title, pad=(17 if i == 0 else 6))
            if i < len(rows) - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Analysis time (ns)")
            S.side_hist(axh, d, {k: self.color(k) for k in d})
            axh.set_ylim(ax.get_ylim())
            S.percentile_box(axp, d)
        h, l = self.tl.kind_handles()
        S.fig_legend(fig, h, l, ncol=3)
        S.suptitle(fig, 5, "Compacidad global y exposicion al solvente",
                   "Una subida sostenida del radio de giro es expansion o "
                   "desplegamiento parcial, no fluctuacion")
        return self.save(fig, name, self._chrono_note)

    # ================================================================== #
    #  6. boost de GaMD
    # ================================================================== #

    def fig_gamd(self, stats: dict, armdata: dict, name="fig06_gamd_boost"):
        arms = [k for k in stats if k in armdata]
        if not arms or not self.tl:
            return None
        fig = plt.figure(figsize=(12.6, 6.6))
        gs = GridSpec(2, 3, figure=fig, hspace=.46, wspace=.30,
                      height_ratios=[1.0, 1.0])

        # A: serie temporal del boost en el eje cronologico
        ax = fig.add_subplot(gs[0, :2])
        for arm in arms:
            ad = armdata[arm]
            sl = ad.valid_slice()
            dv = ad.dV[sl]
            t = self.tl.t(arm, dv.size, offset=ad.discard_frames)
            S.trace(ax, t, dv, self.color(arm), raw_alpha=.18)
        S.headroom(ax, .20)
        self.tl.decorate(ax, labels=True)
        ax.set_xlabel("Analysis time (ns)")
        ax.set_ylabel("$\\Delta V$ (kcal mol$^{-1}$)")
        kT = self.cfg.kT
        ax2 = ax.twinx()
        ax2.set_ylim(np.array(ax.get_ylim()) / kT)
        ax2.set_ylabel("$\\Delta V$ / $k_B T$")
        ax2.grid(False)
        S.panel_title(ax, "A", "Boost aplicado a lo largo del estudio. Los brazos sin "
                              "boost aparecen en cero: eso es lo que los hace cMD.")

        # B: distribucion frente a la gaussiana
        axb = fig.add_subplot(gs[0, 2])
        for arm in arms:
            ad = armdata[arm]
            dv = ad.dV[ad.valid_slice()]
            axb.hist(dv, bins=70, density=True, histtype="step", lw=1.5,
                     color=self.color(arm))
            x = np.linspace(dv.min(), dv.max(), 300)
            axb.plot(x, np.exp(-.5 * ((x - dv.mean()) / dv.std()) ** 2)
                     / (dv.std() * np.sqrt(2 * np.pi)), "--", lw=1.1,
                     color="k", alpha=.75)
        axb.set_xlabel("$\\Delta V$ (kcal mol$^{-1}$)")
        axb.set_ylabel("Probability density")
        S.panel_title(axb, "B", "Distribucion del boost")
        axb.text(.98, .70, "trazos: gaussiana de\nigual media y varianza",
                 transform=axb.transAxes, ha="right", fontsize=6.8, color="#555555")

        # C: estacionariedad por bloques
        axc = fig.add_subplot(gs[1, 0])
        for arm in arms:
            st = stats[arm]
            x = np.arange(1, len(st.block_means) + 1)
            axc.errorbar(x, st.block_means, yerr=st.block_sds, marker="o", ms=4,
                         capsize=3, color=self.color(arm), lw=1.3)
        axc.set_xlabel("Time block")
        axc.set_ylabel("$\\langle\\Delta V\\rangle$ (kcal mol$^{-1}$)")
        S.panel_title(axc, "C", "Estacionariedad")

        # D: anarmonicidad
        axd = fig.add_subplot(gs[1, 1])
        labels = ["total", "dihedral", "suma"]
        w = .8 / max(1, len(arms))
        for i, arm in enumerate(arms):
            st = stats[arm]
            axd.bar(np.arange(3) + i * w, [st.gamma_total, st.gamma_dih, st.gamma_sum],
                    w, color=self.color(arm))
        thr = float(self.cfg["reweight"]["anharmonicity_warn"])
        axd.axhline(thr, color=S.C["ref"], ls="--", lw=1.1)
        axd.text(2.45, thr, " umbral", color=S.C["ref"], fontsize=7,
                 va="bottom", ha="right")
        axd.set_xticks(np.arange(3) + .4 - w / 2)
        axd.set_xticklabels(labels)
        axd.set_ylabel("Anharmonicity $\\gamma$")
        S.panel_title(axd, "D", "Validez del cumulante")

        # E: tabla resumen
        axe = fig.add_subplot(gs[1, 2])
        axe.axis("off")
        rows = [[a, f"{stats[a].mean_sum:.2f}", f"{stats[a].mean_sum_kT:.1f}",
                 f"{stats[a].gamma_sum:.3f}", f"{100 * stats[a].frac_zero:.0f}%"]
                for a in arms]
        tb = axe.table(cellText=rows,
                       colLabels=["brazo", "⟨ΔV⟩", "$k_BT$", "$\\gamma$", "ΔV=0"],
                       loc="center", cellLoc="center")
        tb.auto_set_font_size(False)
        tb.set_fontsize(7.5)
        tb.scale(1, 1.5)
        S.panel_title(axe, "E", "Resumen")

        S.suptitle(fig, 6, "Control de calidad del boost de GaMD",
                   "El boost medio en unidades de $k_BT$ dice cuanta aceleracion se "
                   "obtuvo: los cruces de barrera se aceleran ~exp($\\Delta V/k_BT$)")
        return self.save(fig, name, self._chrono_note)

    # ================================================================== #
    #  7. PCA
    # ================================================================== #

    def fig_pca(self, pca, armdata: dict, name="fig07_pca"):
        if pca is None or not pca.projections or not self.tl:
            return None
        arms = list(pca.projections)
        na = len(arms)
        fig = plt.figure(figsize=(12.8, 7.4))
        gs = GridSpec(2, na + 1, figure=fig, hspace=.42, wspace=.30,
                      width_ratios=[1] * na + [.95])

        allp = np.vstack([pca.projections[a][:, :2] for a in arms])
        xl = (allp[:, 0].min(), allp[:, 0].max())
        yl = (allp[:, 1].min(), allp[:, 1].max())
        for i, arm in enumerate(arms):
            ax = fig.add_subplot(gs[0, i])
            p = pca.projections[arm]
            ax.hist2d(p[:, 0], p[:, 1], bins=70, range=[xl, yl], cmap="Blues",
                      cmin=1, norm=matplotlib.colors.LogNorm())
            ax.set_xlim(xl)
            ax.set_ylim(yl)
            ax.set_xlabel("PC1 (Å)")
            if i == 0:
                ax.set_ylabel("PC2 (Å)")
            else:
                ax.set_yticklabels([])
            kind = "GaMD" if self.tl[arm].kind == "gamd" else "cMD"
            S.panel_title(ax, "ABCDEF"[i], f"{arm}  ({kind})\n{p.shape[0]} frames")
            for sp in ax.spines.values():
                sp.set_edgecolor(self.color(arm))
                sp.set_linewidth(1.6)
            ax.spines["top"].set_visible(True)
            ax.spines["right"].set_visible(True)

        # espectro
        axs = fig.add_subplot(gs[0, na])
        exp = pca.explained * 100
        k = min(8, exp.size)
        axs.bar(np.arange(1, k + 1), exp[:k], color="#666666")
        axs.plot(np.arange(1, k + 1), np.cumsum(exp[:k]), "o-", color=S.C["gamd"],
                 ms=3.5, lw=1.1)
        axs.set_xlabel("Mode")
        axs.set_ylabel("Variance explained (%)")
        axs.set_xticks(np.arange(1, k + 1))
        note = ("de la varianza total" if getattr(pca, "total_variance", 0)
                else f"de los {pca.n_modes} modos calculados")
        S.panel_title(axs, "ABCDEF"[na], f"Espectro  ({note})\n"
                                         "barras: por modo; linea: acumulada")

        # PC1 en el eje cronologico
        axt = fig.add_subplot(gs[1, :])
        for arm in arms:
            p = pca.projections[arm]
            ad = armdata.get(arm)
            off = ad.discard_frames if ad else 0
            t = self.tl.t(arm, p.shape[0], offset=off)
            S.trace(axt, t, p[:, 0], self.color(arm), raw_alpha=.20)
        S.headroom(axt, .26)
        self.tl.decorate(axt, labels=True, label_y=1.005)
        axt.set_xlabel("Analysis time (ns)")
        axt.set_ylabel("PC1 (Å)")
        S.panel_title(axt, "ABCDEFG"[na + 1],
                      "PC1 a lo largo del estudio. Una deriva monotona -sin volver- "
                      "indica que el modo no se esta muestreando, solo recorriendo.")
        h, l = self.tl.kind_handles()
        S.fig_legend(fig, h, l, ncol=3)
        S.suptitle(fig, 7, "Espacio conformacional en una base comun",
                   "Todos los brazos proyectados sobre los MISMOS modos: dos PCA "
                   "independientes definirian cada una su propio PC1 y no serian "
                   "comparables")
        return self.save(fig, name, self._chrono_note)

    # ================================================================== #
    #  8. PMF
    # ================================================================== #

    def fig_pmf(self, pmfs: dict, name="fig08_pmf"):
        pmfs = {k: {a: p for a, p in v.items() if np.isfinite(p.pmf).any()}
                for k, v in (pmfs or {}).items()}
        keys = [k for k, v in pmfs.items() if v]
        if not keys:
            return None
        n = len(keys)
        ncol = 2
        nrow = (n + ncol - 1) // ncol
        fig, axes = plt.subplots(nrow, ncol, figsize=(12.0, 2.9 * nrow + .9),
                                 squeeze=False)
        for ax, k in zip(axes.ravel(), keys):
            for arm, p in pmfs[k].items():
                ax.plot(p.centers, p.pmf, lw=1.7, color=self.color(arm),
                        label=f"{arm}  ({p.method})")
                if p.method != "sin reponderar":
                    ax.plot(p.centers, p.pmf_raw, ":", lw=1.0,
                            color=self.color(arm), alpha=.8,
                            label=f"{arm}  (SIN reponderar)")
            u = next(iter(pmfs[k].values())).unit
            ax.set_xlabel(f"{k}" + (f"  ({u})" if u else ""))
            ax.set_ylabel("PMF (kcal mol$^{-1}$)")
            ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.2)
        for ax in axes.ravel()[n:]:
            ax.axis("off")
        S.suptitle(fig, 8, "Perfiles de energia libre",
                   "Los brazos con boost estan reponderados; la curva de puntos es su "
                   "histograma SIN reponderar, y la diferencia entre las dos es "
                   "exactamente el sesgo que introduce el boost")
        fig.tight_layout()
        return self.save(fig, name)

    def fig_pmf2d(self, pmf2d: dict, name="fig08b_pmf2d"):
        pmf2d = {k: v for k, v in (pmf2d or {}).items() if np.isfinite(v.pmf).any()}
        arms = list(pmf2d)
        if not arms:
            self.log.warn("fig08b_pmf2d: sin bins con estadistica suficiente; se omite")
            return None
        fig, axes = plt.subplots(1, len(arms), figsize=(4.3 * len(arms), 3.9),
                                 squeeze=False)
        vmax = max(np.nanmax(p.pmf) for p in pmf2d.values())
        for ax, arm in zip(axes.ravel(), arms):
            p = pmf2d[arm]
            im = ax.pcolormesh(p.xcenters, p.ycenters, p.pmf.T, cmap="viridis_r",
                               vmin=0, vmax=vmax, shading="auto")
            kind = "GaMD" if (self.tl and arm in self.tl
                              and self.tl[arm].kind == "gamd") else "cMD"
            ax.set_title(f"{arm}  ({kind})\n{p.method}", fontsize=9,
                         color=self.color(arm), fontweight="bold")
            ax.set_xlabel(p.name_x)
            ax.set_ylabel(p.name_y if ax is axes.ravel()[0] else "")
        fig.colorbar(im, ax=axes.ravel().tolist(),
                     label="PMF (kcal mol$^{-1}$)", shrink=.88)
        S.suptitle(fig, "8b", "Superficies de energia libre en el plano PC1-PC2",
                   "En blanco, los bins sin estadistica suficiente: un hueco es mas "
                   "honesto que un numero inventado")
        return self.save(fig, name)

    # ================================================================== #
    #  9. convergencia
    # ================================================================== #

    def fig_convergence(self, conv: dict, name="fig09_convergence"):
        if not conv:
            return None
        arms = list(conv)
        fig = plt.figure(figsize=(12.6, 3.5))
        gs = GridSpec(1, 4, figure=fig, wspace=.42)
        w = .8 / len(arms)

        ax = fig.add_subplot(gs[0])
        for i, arm in enumerate(arms):
            r = conv[arm]
            ks = sorted(r.cosine)
            if ks:
                ax.bar(np.array(ks) + i * w, [r.cosine[k] for k in ks], w,
                       color=self.color(arm), label=arm)
        ax.axhline(float(self.cfg["convergence"]["cosine_content_warn"]),
                   color=S.C["ref"], ls="--", lw=1.1)
        ax.set_xlabel("PCA mode")
        ax.set_ylabel("Cosine content")
        S.panel_title(ax, "A", "Caracter difusivo")

        ax2 = fig.add_subplot(gs[1])
        for arm in arms:
            r = conv[arm]
            ax2.plot(np.arange(1, len(r.coverage) + 1), 100 * np.array(r.coverage),
                     "o-", ms=4, color=self.color(arm))
        ax2.set_xlabel("Time block")
        ax2.set_ylabel("Cumulative coverage (%)")
        S.panel_title(ax2, "B", "Cobertura")

        ax3 = fig.add_subplot(gs[2])
        for i, arm in enumerate(arms):
            r = conv[arm]
            ax3.bar(i, r.kl_ratio if np.isfinite(r.kl_ratio) else 0, .62,
                    color=self.color(arm))
        ax3.axhline(1.0, color="#666666", ls=":", lw=1.0)
        ax3.set_xticks(range(len(arms)))
        ax3.set_xticklabels(arms, rotation=25, ha="right", fontsize=7.5)
        ax3.set_ylabel("KL(mitades) / KL(azar)")
        S.panel_title(ax3, "C", "Mitad contra mitad")

        ax4 = fig.add_subplot(gs[3])
        for i, arm in enumerate(arms):
            r = conv[arm]
            ax4.bar(i, 100 * r.rmsf_block_cv if np.isfinite(r.rmsf_block_cv) else 0,
                    .62, color=self.color(arm))
        ax4.set_xticks(range(len(arms)))
        ax4.set_xticklabels(arms, rotation=25, ha="right", fontsize=7.5)
        ax4.set_ylabel("CV del RMSF entre bloques (%)")
        S.panel_title(ax4, "D", "Reproducibilidad")

        S.fig_legend(fig, [Patch(color=self.color(a)) for a in arms], arms,
                     ncol=len(arms))
        S.suptitle(fig, 9, "Convergencia del muestreo",
                   "Cuatro metricas independientes. Un contenido cosenoidal alto no "
                   "dice que el modo sea ruido: dice que es indistinguible de deriva "
                   "difusiva con estos datos")
        return self.save(fig, name)

    # ================================================================== #
    #  10. clustering
    # ================================================================== #

    def fig_clusters(self, clustering: dict, armdata: dict, name="fig10_clusters"):
        arms = [a for a in (clustering or {}) if clustering[a].get("labels_file")]
        if not arms or not self.tl:
            return None
        fig = plt.figure(figsize=(12.4, 2.0 * len(arms) + 1.6))
        gs = GridSpec(len(arms), 2, figure=fig, width_ratios=[3.6, 1.0],
                      hspace=.40, wspace=.10)
        for i, arm in enumerate(arms):
            ax = fig.add_subplot(gs[i, 0])
            axp = fig.add_subplot(gs[i, 1])
            try:
                lab = np.loadtxt(clustering[arm]["labels_file"], comments="#")
            except (OSError, ValueError):
                continue
            l = lab[:, 1].astype(int) if lab.ndim == 2 else lab.astype(int)
            ad = armdata[arm]
            t = self.tl.t(arm, l.size, offset=ad.discard_frames)
            ax.scatter(t, l, s=1.6, c=l, cmap="tab20", alpha=.85, lw=0)
            a = self.tl[arm]
            ax.set_xlim(0, self.tl.total)
            ax.axvspan(a.x0, a.x1, color=a.color, alpha=.05, lw=0, zorder=0)
            for b in self.tl:
                if b.x0 > 0:
                    ax.axvline(b.x0, color="k", ls="--", lw=.7, zorder=1)
            ax.set_ylabel("cluster")
            kind = "GaMD" if a.kind == "gamd" else "cMD"
            S.panel_title(ax, "ABCDEF"[i], f"{arm}  ({kind})",
                          pad=(17 if i == 0 else 6))
            if i < len(arms) - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Analysis time (ns)")
            pop = clustering[arm].get("populations", {})
            sp = clustering[arm].get("time_spread", {})
            order = sorted(pop, key=lambda k: -pop[k])[:6]
            axp.axis("off")
            txt = f"{'cl':<4s}{'pobl':>7s}{'disp.t':>8s}\n"
            for c in order:
                txt += f"{c:<4d}{100*pop[c]:6.1f}%{100*sp.get(c,0):7.0f}%\n"
            axp.text(0, .5, txt, family="monospace", fontsize=7.4, va="center")
        S.suptitle(fig, 10, "Pertenencia a cluster a lo largo del tiempo",
                   "Franjas horizontales repartidas = estados recurrentes. Bloques "
                   "compactos que no se repiten = deriva conformacional, y entonces "
                   "las 'poblaciones' no son probabilidades de equilibrio")
        return self.save(fig, name, self._chrono_note)

    # ================================================================== #
    #  11-12. bolsillos
    # ================================================================== #

    def fig_sites(self, sites: dict, gsites: list | None = None,
                  name="fig11_pocket_sites"):
        """
        Los sitios detectados, con el AVISO de que su numeracion es por brazo.

        El panel A dibuja los sitios de todos los brazos, pero las etiquetas
        numericas son LOCALES de cada brazo: el 1 de la cMD no es el 1 de la
        GaMD. Por eso las anotaciones llevan el prefijo del brazo y por eso la
        comparacion entre brazos se hace en la figura 11b, con las etiquetas
        globales, y no aqui.
        """
        arms = [a for a, s in (sites or {}).items() if s]
        if not arms:
            return None
        fig = plt.figure(figsize=(13.0, 8.8))
        gs = GridSpec(2, 2, figure=fig, hspace=.52, wspace=.30,
                      height_ratios=[1.0, 1.15])

        # A: persistencia frente a volumen
        ax = fig.add_subplot(gs[0, 0])
        gid_of = {}
        for g in (gsites or []):
            for a, ss in g.members.items():
                gid_of[(a, ss.site_id)] = g.label
        for arm in arms:
            Sl = sites[arm]
            ax.scatter([100 * s.persistence for s in Sl], [s.volume_mean for s in Sl],
                       s=[26 + 32 * len(s.methods) for s in Sl],
                       color=self.color(arm), alpha=.72, edgecolor="white", lw=.7,
                       label=arm)
            for s in Sl[:5]:
                ax.annotate(gid_of.get((arm, s.site_id), f"{arm[:3]}{s.site_id}"),
                            (100 * s.persistence, s.volume_mean),
                            fontsize=6.5, ha="center", va="center")
        ax.set_xlabel("Persistence (% of sampled frames)")
        ax.set_ylabel("Mean volume (Å$^3$)")
        S.panel_title(ax, "A", "Sitios detectados en cada brazo\n"
                               "(tamano = numero de metodos; etiqueta = sitio global)")
        ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.5)

        # B: criptidad, ya por sitio GLOBAL, no por sitio de un brazo
        axb = fig.add_subplot(gs[0, 1])
        if gsites:
            G = gsites[:12]
            y = np.arange(len(G))
            crypt = [max((g.crypticity(a) for a in g.arms), default=0) for g in G]
            axb.barh(y, crypt,
                     color=[plt.cm.viridis(min(1.0, g.max_methods / 4)) for g in G])
            axb.set_yticks(y)
            axb.set_yticklabels(
                [f"{g.label} [{g.n_arms}br]: "
                 + ",".join(str(r) for r in g.core_lining[:5])
                 + ("…" if len(g.core_lining) > 5 else "") for g in G], fontsize=7)
            axb.invert_yaxis()
            axb.set_xlabel("Crypticity index (max sobre brazos)")
            S.panel_title(axb, "B", "Ranking de sitios GLOBALES\n"
                                    "(color = numero de metodos; [n br] = en cuantos "
                                    "brazos aparece)")
        else:
            axb.axis("off")

        # C: acuerdo entre metodos
        axc = fig.add_subplot(gs[1, 0])
        meths = sorted({m for a in arms for s in sites[a] for m in s.methods})
        M = np.zeros((len(meths), len(meths)))
        for a in arms:
            for s in sites[a]:
                for i, mi in enumerate(meths):
                    for j, mj in enumerate(meths):
                        if mi in s.methods and mj in s.methods:
                            M[i, j] += 1
        with np.errstate(invalid="ignore", divide="ignore"):
            Mn = M / np.maximum(np.diag(M)[:, None], 1)
        im = axc.imshow(Mn, cmap="YlGnBu", vmin=0, vmax=1)
        axc.set_xticks(range(len(meths)))
        axc.set_xticklabels(meths, rotation=30, ha="right", fontsize=7.5)
        axc.set_yticks(range(len(meths)))
        axc.set_yticklabels(meths, fontsize=7.5)
        for i in range(len(meths)):
            for j in range(len(meths)):
                axc.text(j, i, f"{Mn[i, j]:.2f}", ha="center", va="center",
                         fontsize=7, color="k" if Mn[i, j] < .6 else "w")
        axc.grid(False)
        fig.colorbar(im, ax=axc, shrink=.8, label="fraccion de sitios compartidos")
        S.panel_title(axc, "C", "Acuerdo entre detectores\n(fila: de los sitios que ve "
                               "ese metodo, que fraccion ve tambien el de la columna)")

        # D: solapamiento con los conjuntos de interes previo, por sitio global
        axd = fig.add_subplot(gs[1, 1])
        tsets = list(self.cfg["target_sets"] or {})
        if tsets and gsites:
            G = gsites[:10]
            Mat = np.array([[g.overlaps.get(t, {}).get("jaccard", 0) for t in tsets]
                            for g in G])
            im2 = axd.imshow(Mat, cmap="Greens", vmin=0, vmax=max(.4, Mat.max()),
                             aspect="auto")
            axd.set_xticks(range(len(tsets)))
            axd.set_xticklabels(tsets, rotation=22, ha="right", fontsize=7)
            axd.set_yticks(range(len(G)))
            axd.set_yticklabels([g.label for g in G], fontsize=7)
            for i in range(Mat.shape[0]):
                for j in range(Mat.shape[1]):
                    if Mat[i, j] > 0.02:
                        axd.text(j, i, f"{Mat[i, j]:.2f}", ha="center", va="center",
                                 fontsize=6.6,
                                 color="k" if Mat[i, j] < .25 else "w")
            axd.grid(False)
            fig.colorbar(im2, ax=axd, shrink=.85, label="Jaccard")
        else:
            axd.axis("off")
        S.panel_title(axd, "D", "Solapamiento con los conjuntos de interes previo\n"
                               "Medido DESPUES de detectar: no intervinieron en la busqueda")
        S.suptitle(fig, 11, "Bolsillos detectados sin sesgo previo",
                   "Ningun detector recibio residuos: los cuatro barrieron la proteina "
                   "completa y devolvieron el revestimiento como salida")
        return self.save(
            fig, name,
            "Los numeros de sitio del panel A son etiquetas GLOBALES (G<n>) cuando el "
            "sitio se pudo emparejar entre brazos; si no, llevan el prefijo del brazo. "
            "La numeracion interna del consenso de cada brazo NO es comparable entre "
            "brazos: ver 08_pockets/consensus/global_sites.txt")

    # ================================================================== #
    #  11b. el mismo bolsillo, brazo a brazo
    # ================================================================== #

    def fig_global_sites(self, gsites: list, sites: dict,
                         name="fig11b_global_sites", max_sites: int = 16):
        """
        La comparacion que justifica el estudio: el MISMO bolsillo en cada brazo.

        Hasta aqui todas las tablas de sitios eran por brazo, y sus numeraciones
        no eran comparables. Esta figura usa la etiqueta global: cada fila es un
        bolsillo emparejado por centro y revestimiento, y las barras dicen cuanto
        tiempo esta abierto en cada brazo. Un sitio cuya barra crece del brazo sin
        boost al brazo con boost es el resultado que se buscaba.
        """
        if not gsites:
            return None
        arms = list(sites)
        G = gsites[:max_sites]
        fig = plt.figure(figsize=(13.2, .40 * len(G) + 5.0))
        # top/bottom explicitos: con los valores por defecto una figura alta deja
        # un palmo en blanco entre el suptitulo y el primer panel, porque el 12 %
        # que matplotlib reserva arriba se mide en fraccion de figura y no en
        # pulgadas. `bbox_inches='tight'` recorta el margen exterior, no este.
        gs = GridSpec(2, 3, figure=fig, hspace=.42, wspace=.10,
                      top=.93, bottom=.055, left=.185, right=.975,
                      height_ratios=[len(G) * .40 + .5, 2.3])

        # A: persistencia por brazo, barras agrupadas
        ax = fig.add_subplot(gs[0, :2])
        h = .8 / max(1, len(arms))
        y = np.arange(len(G))
        for k, arm in enumerate(arms):
            vals = [100 * g.persistence(arm) for g in G]
            ax.barh(y + k * h - .4 + h / 2, vals, height=h * .92,
                    color=self.color(arm), label=arm, lw=0)
            for i, v in enumerate(vals):
                if v == 0:
                    ax.plot(0.6, y[i] + k * h - .4 + h / 2, marker="x", ms=3.6,
                            color=self.color(arm), clip_on=False)
        ax.set_yticks(y)
        ax.set_yticklabels(
            [f"{g.label}  ({g.max_methods}m)  "
             + ",".join(str(r) for r in g.core_lining[:8])
             + ("…" if len(g.core_lining) > 8 else "") for g in G], fontsize=7.2)
        ax.invert_yaxis()
        ax.set_xlabel("Persistence (% of sampled frames)")
        S.panel_title(ax, "A", "Cuanto tiempo esta abierto cada bolsillo, brazo a brazo\n"
                               "'x' en el cero = ningun detector lo encontro en ese brazo")

        # B: volumen medio por brazo
        #
        # Comparte el eje Y con el panel A -misma fila, mismo bolsillo-, asi que
        # se enlaza con `sharey` en vez de repetir los limites a mano: si un dia
        # cambia el orden de A, B lo sigue solo. Las etiquetas cortas G<n> se
        # repiten a la derecha porque el panel esta lejos de las de A y sin ellas
        # hay que contar filas para saber que punto es cual.
        # Se replica el eje Y a mano en vez de usar `sharey`: compartir el eje
        # comparte tambien el formateador de las etiquetas, asi que poner aqui
        # las cortas G<n> BORRABA las del panel A, que son las que llevan los
        # residuos del revestimiento -la informacion util de la fila-.
        axb = fig.add_subplot(gs[0, 2])
        for k, arm in enumerate(arms):
            vals = [g.volume(arm) if arm in g.members else np.nan for g in G]
            axb.plot(vals, y, "o", ms=4.6, color=self.color(arm), label=arm,
                     alpha=.85)
        for yy in y:
            axb.axhline(yy, color="#cccccc", lw=.4, zorder=0)
        axb.set_ylim(ax.get_ylim())
        axb.yaxis.tick_right()
        axb.set_yticks(y)
        axb.set_yticklabels([g.label for g in G], fontsize=6.8)
        axb.set_xlabel("Mean volume (Å$^3$)")
        S.panel_title(axb, "B", "Volumen medio")

        # C: el cambio entre el brazo base y el acelerado
        axc = fig.add_subplot(gs[1, :2])
        base = self.cfg.baseline_arm
        gamd = next((a for a in arms if a in self.cfg.gamd_arms), None)
        if base in arms and gamd:
            d = np.array([100 * (g.persistence(gamd) - g.persistence(base))
                          for g in G])
            order = np.argsort(-d)
            lbl = [G[i].label for i in order]
            cols = [S.C["gamd"] if d[i] > 0 else S.C["cmd"] for i in order]
            axc.bar(np.arange(len(G)), d[order], color=cols, lw=0)
            axc.axhline(0, color="k", lw=.8)
            axc.set_xticks(np.arange(len(G)))
            axc.set_xticklabels(lbl, rotation=60, ha="right", fontsize=7)
            axc.set_ylabel(f"Δ persistencia\n{gamd} − {base}  (puntos %)")
            S.panel_title(
                axc, "C",
                f"Que bolsillos se abren mas con boost\n"
                f"Rojo: mas abierto en '{gamd}'. Azul: mas abierto en '{base}'.")
        else:
            axc.axis("off")

        # D: aviso metodologico, escrito en la figura y no solo en el informe
        axd = fig.add_subplot(gs[1, 2])
        axd.axis("off")
        import textwrap
        msg = (
            "Como leer esta figura\n"
            "\n"
            "Cada fila es EL MISMO bolsillo en todos los brazos, emparejado por "
            "centro y revestimiento. La numeracion interna del consenso de cada "
            "brazo no sirve para esto: alli el 'sitio 1' de un brazo y el de otro "
            "son cavidades distintas.\n"
            "\n"
            "Una barra ausente ('x' en el cero) significa que NINGUN detector "
            "encontro ese bolsillo en ese brazo, no que se midiera cero.\n"
            "\n"
            "Cuidado con la atribucion: los brazos tampoco comparten Hamiltoniano "
            "ni ensemble (hallazgos HAM-04 y ENS-01). Una diferencia entre brazos "
            "es una OBSERVACION; no se puede asignar limpiamente al boost con "
            "estos datos.")
        axd.text(0, 1.0, "\n".join(textwrap.fill(l, 44) if l else ""
                                    for l in msg.split("\n")),
                 fontsize=7.6, va="top", transform=axd.transAxes,
                 color="#333333", linespacing=1.5)

        h = [Patch(color=self.color(a)) for a in arms]
        S.fig_legend(fig, h, list(arms), ncol=min(4, len(arms)), inches=.22)
        S.suptitle(fig, "11b", "El mismo bolsillo seguido a traves de los brazos",
                   "Etiquetas globales G<n>: es la unica numeracion comparable entre "
                   "brazos (08_pockets/consensus/global_sites.txt)")
        return self.save(fig, name)

    def fig_site_residues(self, gsites: list, sites: dict | None = None,
                          name="fig12_site_lining"):
        """Matriz sitio GLOBAL x residuo: quien reviste que, y con que frecuencia."""
        if not gsites:
            return None
        G = gsites[:14]
        allres = sorted({r for g in G for r in g.lining_freq})
        if not allres:
            return None
        M = np.zeros((len(G), len(allres)))
        for i, g in enumerate(G):
            for j, r in enumerate(allres):
                M[i, j] = g.lining_freq.get(r, 0.0)
        fig = plt.figure(figsize=(13.2, .42 * len(G) + 3.6))
        gs = GridSpec(2, 1, figure=fig, height_ratios=[len(G) * .42 + .4, 1.5],
                      hspace=.36)
        ax = fig.add_subplot(gs[0])
        im = ax.imshow(M, aspect="auto", cmap="magma_r", vmin=0, vmax=1,
                       extent=[min(allres) - .5, max(allres) + .5, len(G) - .5, -.5])
        ax.set_yticks(range(len(G)))
        ax.set_yticklabels([f"{g.label}  ({g.max_methods}m, {g.n_arms}br, "
                            f"{100 * max(g.persistence(a) for a in g.arms):.0f}%)"
                            for g in G], fontsize=7.5)
        ax.set_xlabel("Residue number")
        ax.grid(False)
        fig.colorbar(im, ax=ax, shrink=.8,
                     label="fraccion de detecciones en que el residuo reviste el sitio")
        S.panel_title(ax, "A", "Revestimiento de consenso de cada sitio global\n"
                               "(m = metodos que lo ven, br = brazos en que aparece)")

        axb = fig.add_subplot(gs[1])
        S.shade_regions(axb, self.cfg.masks.get("regions") or {})
        cover = M.max(axis=0)
        axb.bar(allres, cover, width=.9, color=S.C["site"], lw=0)
        tsets = self.cfg["target_sets"] or {}
        for (nm, spec), col in zip(tsets.items(),
                                   [S.C["pocket"], S.C["resil"], S.C["mut"],
                                    S.C["metal"]] * 4):
            rr = [x for x in (spec.get("residues") or []) if x in allres]
            axb.plot(rr, [-.06] * len(rr), "|", ms=6, color=col, clip_on=False,
                     label=nm)
        axb.set_xlim(0, max(allres) + 3)
        axb.set_ylim(-.10, 1.05)
        axb.set_xlabel("Residue number")
        axb.set_ylabel("max. frecuencia\nen cualquier sitio")
        S.panel_title(axb, "B", "Que residuos de la proteina participan en algun sitio "
                               "detectado. Marcas bajo el eje: conjuntos de interes previo.")
        axb.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.2)
        S.suptitle(fig, 12, "Revestimiento de los sitios detectados",
                   "El revestimiento es SALIDA del detector, no entrada. El de consenso "
                   "promedia los brazos con igual peso, no las detecciones")
        return self.save(fig, name)

    # ================================================================== #
    #  D1-D5. cada detector por separado, en sus propios terminos
    # ================================================================== #

    def fig_detector(self, method: str, results: dict, armdata: dict,
                     profiles: dict, per_frame: dict, n: int = 1,
                     name: str | None = None):
        """
        Lo que ve UN detector, sin consenso de por medio.

        Existe porque el consenso funde: agrupa, promedia y ordena, y con eso ya
        no se puede contestar "quien vio este sitio y quien no". Esta figura deja
        cada programa hablando en sus propios terminos, con sus propias unidades
        y con sus propias trampas escritas en el panel D, para poder auditar el
        consenso en vez de creerselo.
        """
        from .pockets.export import METHOD_DOC
        name = name or f"figD{n}_detector_{method}"
        dets = {a: next((d for d in ds if d.method == method), None)
                for a, ds in (results or {}).items()}
        dets = {a: d for a, d in dets.items() if d is not None and d.cavities}
        if not dets:
            return None
        arms = list(dets)
        has_frames = any(any(c.frame >= 0 for c in d.cavities) for d in dets.values())

        fig = plt.figure(figsize=(13.0, 9.6))
        gs = GridSpec(3, 2, figure=fig, hspace=.62, wspace=.24,
                      height_ratios=[1.0, 1.0, 1.15])

        # --- A: participacion por residuo ------------------------------ #
        ax = fig.add_subplot(gs[0, :])
        S.shade_regions(ax, self.cfg.masks.get("regions") or {})
        for arm in arms:
            pr = (profiles.get(arm) or {}).get(method)
            if pr is None or not np.any(pr):
                continue
            x = np.arange(1, pr.size)
            ax.plot(x, pr[1:], lw=1.2, color=self.color(arm), label=arm)
            ax.fill_between(x, 0, pr[1:], color=self.color(arm), alpha=.18, lw=0)
        # Las marcas de los conjuntos van bajo el eje, a una fraccion del rango
        # REAL de los datos. Con una constante (-0.03) un metodo cuyo perfil no
        # pase de 0.01 queda con los datos aplastados contra el cero y tres
        # cuartos del panel ocupados por las marcas.
        top = max((float(np.max((profiles.get(a) or {}).get(method, [0])))
                   for a in arms), default=0.0) or 1.0
        mark_y = -.09 * top
        tsets = self.cfg["target_sets"] or {}
        for (nm, spec), col in zip(tsets.items(),
                                   [S.C["pocket"], S.C["resil"], S.C["mut"],
                                    S.C["metal"]] * 4):
            rr = spec.get("residues") or []
            ax.plot(rr, [mark_y] * len(rr), "|", ms=6, color=col, clip_on=False,
                    label=f"set: {nm}")
        ax.set_xlabel("Residue number")
        ax.set_ylabel("participacion\n(ver panel D)")
        ax.set_ylim(-.14 * top, top * 1.12)
        S.headroom(ax, .10)
        how = ("frecuencia de ocupacion del mapa sobre el ensemble"
               if not has_frames else "fraccion de los frames muestreados")
        S.panel_title(ax, "A", f"Que residuos ve '{method}'  —  {how}\n"
                               f"Es la magnitud comparable con los otros detectores, "
                               f"aunque cada uno la calcule a su manera")
        ax.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.2)

        # --- B: distribucion de volumenes ------------------------------ #
        axb = fig.add_subplot(gs[1, 0])
        vols = {a: np.array([c.volume for c in d.cavities]) for a, d in dets.items()}
        lo = min(v.min() for v in vols.values())
        hi = max(v.max() for v in vols.values())
        edges = np.linspace(lo, max(hi, lo + 1.0), 45)
        for a, v in vols.items():
            axb.hist(v, bins=edges, color=self.color(a), alpha=.50, lw=0,
                     density=True, label=a)
        for a, v in vols.items():
            axb.axvline(np.median(v), color=self.color(a), ls="--", lw=1.0)
        axb.set_xlabel("Cavity volume (Å$^3$)")
        axb.set_ylabel("density")
        w_ = max(len(a) for a in vols) + 2
        txt = "\n".join(f"{a:<{w_}s}n={v.size:>6d}  med={np.median(v):6.0f}"
                         for a, v in vols.items())
        axb.text(.97, .97, txt, transform=axb.transAxes, ha="right", va="top",
                 fontsize=7.0, family="monospace")
        S.panel_title(axb, "B", "Volumen de cada deteccion\n(trazos: mediana; "
                                "n NO es comparable entre metodos)")

        # --- C: cuantas cavidades por frame ---------------------------- #
        axc = fig.add_subplot(gs[1, 1])
        if has_frames and self.tl:
            for arm in arms:
                pf = (per_frame.get(arm) or {}).get(method)
                if pf is None:
                    continue
                y = pf[0]
                ad = armdata.get(arm)
                if ad is None or arm not in self.tl:
                    continue
                t = np.linspace(self.tl[arm].x0, self.tl[arm].x1, y.size)
                S.trace(axc, t, y, self.color(arm), raw_alpha=.22)
            self.tl.decorate(axc, labels=True)
            axc.set_xlabel("Analysis time (ns)")
            axc.set_ylabel("cavidades por frame")
            S.panel_title(axc, "C", "Cuantas cavidades devuelve por frame", pad=17)
        else:
            axc.axis("off")
            axc.text(.5, .5,
                     f"'{method}' no detecta por frame:\nacumula sobre el ensemble "
                     "y devuelve\nun mapa de densidad.\n\nLa serie temporal no "
                     "existe para este\nmetodo, y dibujarla con ceros seria\n"
                     "inventarla.",
                     ha="center", va="center", fontsize=8.5, color="#555555")
            S.panel_title(axc, "C", "Serie temporal: no aplica")

        # --- D: el metodo en sus propios terminos ---------------------- #
        axd = fig.add_subplot(gs[2, :])
        axd.axis("off")
        doc = METHOD_DOC.get(method, {})
        blocks = [("Que es", doc.get("que_es", "")),
                  ("Que significa su score", doc.get("que_es_el_score", "")),
                  ("Como mirarlo en su forma nativa", doc.get("como_mirarlo", "")),
                  ("Trampas conocidas", doc.get("trampas", ""))]
        # El paso entre lineas se calcula de la ALTURA REAL del eje en pulgadas.
        # Con un paso fijo en fraccion de eje, un texto de trece lineas se sale
        # del panel por abajo en cuanto el metodo tiene un parrafo largo, y el
        # fallo solo se ve al abrir el PNG.
        import textwrap
        fs_h, fs_b, lead = 8.6, 7.6, 1.42
        h_in = max(axd.get_position().height * fig.get_size_inches()[1], 1e-6)
        step_h = (fs_h / 72.0) * lead / h_in
        step_b = (fs_b / 72.0) * lead / h_in
        wrapped = [(hd, "\n".join(textwrap.fill(ln, 150) for ln in bd.split("\n")))
                   for hd, bd in blocks if bd]
        n_lines = sum(w.count("\n") + 1 for _, w in wrapped)
        need = len(wrapped) * (step_h + .35 * step_b) + n_lines * step_b
        # Si aun asi no cabe, se encoge la letra en vez de desbordar.
        shrink = min(1.0, .98 / need) if need > 0 else 1.0
        y = 1.0
        for head, body in wrapped:
            axd.text(0, y, head, fontsize=fs_h * shrink, fontweight="bold",
                     va="top", transform=axd.transAxes, color="#222222")
            y -= step_h * shrink
            axd.text(0, y, body, fontsize=fs_b * shrink, va="top",
                     transform=axd.transAxes, color="#333333", linespacing=lead)
            y -= step_b * shrink * (body.count("\n") + 1 + .35)
        S.panel_title(axd, "D", "El metodo en sus propios terminos")

        S.suptitle(fig, f"D{n}", f"'{method}' por separado, sin pasar por el consenso",
                   "Salida cruda en 08_pockets/per_detector/" + f"<brazo>/{method}/")
        return self.save(fig, name)

    def fig_detector_agreement(self, profiles: dict, armdata: dict,
                               name="figD5_detector_agreement"):
        """
        Los cuatro perfiles por residuo superpuestos, un panel por brazo.

        Es la unica comparacion legitima entre detectores: la fraccion de frames
        en que cada residuo reviste alguna cavidad esta definida igual en los
        cuatro y cada uno la normaliza por su propia muestra. Superponer sus
        volumenes o sus scores no seria comparar, seria mezclar unidades.
        """
        arms = [a for a, d in (profiles or {}).items() if d]
        if not arms:
            return None
        meths = sorted({m for a in arms for m in profiles[a]})
        cmap = dict(zip(meths, [S.C["pocket"], S.C["mut"], S.C["resil"],
                                S.C["sw2"], S.C["grey"]]))
        fig = plt.figure(figsize=(13.0, 2.35 * len(arms) + 3.0))
        gs = GridSpec(len(arms) + 1, 1, figure=fig, hspace=.62,
                      height_ratios=[1.0] * len(arms) + [.85])
        for i, arm in enumerate(arms):
            ax = fig.add_subplot(gs[i])
            S.shade_regions(ax, self.cfg.masks.get("regions") or {})
            for m in meths:
                pr = profiles[arm].get(m)
                if pr is None or not np.any(pr):
                    continue
                ax.plot(np.arange(1, pr.size), pr[1:], lw=1.15, color=cmap[m],
                        label=m, alpha=.9)
            ax.set_ylabel("frac. frames")
            ax.set_ylim(0, None)
            S.headroom(ax, .10)
            kind = "GaMD" if (self.tl and arm in self.tl
                              and self.tl[arm].kind == "gamd") else "cMD"
            S.panel_title(ax, "ABCDE"[i], f"{arm}  ({kind})")
            if i < len(arms) - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Residue number")

        # cuantos metodos coinciden en cada residuo
        axc = fig.add_subplot(gs[-1])
        S.shade_regions(axc, self.cfg.masks.get("regions") or {})
        n_res = max((profiles[a][m].size for a in arms for m in profiles[a]),
                    default=1)
        agree = np.zeros(n_res)
        for a in arms:
            for m in meths:
                pr = profiles[a].get(m)
                if pr is None:
                    continue
                agree[:pr.size] += (pr >= 0.20).astype(float)
        agree /= max(1, len(arms))
        axc.bar(np.arange(1, n_res), agree[1:], width=.9, color=S.C["site"], lw=0)
        axc.set_ylim(0, len(meths) + .3)
        axc.set_yticks(range(len(meths) + 1))
        axc.set_xlabel("Residue number")
        axc.set_ylabel("metodos que\ncoinciden")
        S.panel_title(axc, "ABCDE"[len(arms)],
                      "Cuantos de los cuatro detectores ven ese residuo revistiendo "
                      "una cavidad en >= 20% de los frames, promediado sobre los brazos")
        h = [Line2D([], [], color=cmap[m], lw=2.0) for m in meths]
        S.fig_legend(fig, h, list(meths), ncol=min(4, len(meths)))
        S.suptitle(fig, "D5", "Los cuatro detectores sobre el mismo eje de residuos",
                   "Es la unica magnitud comparable entre metodos: todos definen igual "
                   "la fraccion de frames en que un residuo reviste una cavidad")
        return self.save(fig, name)

    def fig_pocketminer_map(self, scores: dict, armdata: dict,
                            name="fig13_pocketminer"):
        """Mapa residuo x tiempo de la probabilidad criptica, mas el perfil medio."""
        arms = [a for a, v in (scores or {}).items() if v is not None and v.size]
        if not arms:
            return None
        thr = float(self.cfg.get("pockets", "pocketminer", "score_threshold",
                                 default=0.7))
        fig = plt.figure(figsize=(12.8, 2.5 * len(arms) + 4.0))
        gs = GridSpec(len(arms) + 1, 1, figure=fig, hspace=.55,
                      height_ratios=[1.0] * len(arms) + [1.35])
        for i, arm in enumerate(arms):
            ax = fig.add_subplot(gs[i])
            s = scores[arm]
            im = ax.imshow(s.T, aspect="auto", cmap="magma", vmin=0, vmax=1,
                           origin="lower",
                           extent=[0, s.shape[0], .5, s.shape[1] + .5])
            ax.set_ylabel("Residue")
            ax.set_xlabel("Sampled snapshot")
            ax.grid(False)
            kind = "GaMD" if (self.tl and arm in self.tl
                              and self.tl[arm].kind == "gamd") else "cMD"
            S.panel_title(ax, "ABCDE"[i], f"{arm}  ({kind})   —   "
                                          f"{s.shape[0]} instantaneas")
            fig.colorbar(im, ax=ax, shrink=.9, label="cryptic-site probability")

        axp = fig.add_subplot(gs[-1])
        S.shade_regions(axp, self.cfg.masks.get("regions") or {})
        for arm in arms:
            s = scores[arm]
            m, sd = s.mean(axis=0), s.std(axis=0)
            x = np.arange(1, m.size + 1)
            axp.plot(x, m, lw=1.3, color=self.color(arm), label=arm)
            axp.fill_between(x, m - sd, m + sd, color=self.color(arm), alpha=.16, lw=0)
        axp.axhline(thr, color=S.C["ref"], ls="--", lw=1.1)
        axp.text(2, thr + .015, "umbral", color=S.C["ref"], fontsize=7)
        tsets = self.cfg["target_sets"] or {}
        for (nm, spec), col in zip(tsets.items(),
                                   [S.C["pocket"], S.C["resil"], S.C["mut"],
                                    S.C["metal"]] * 4):
            rr = spec.get("residues") or []
            axp.plot(rr, [-.035] * len(rr), "|", ms=6, color=col, clip_on=False,
                     label=f"set: {nm}")
        axp.set_ylim(-.06, 1.02)
        axp.set_xlabel("Residue number")
        axp.set_ylabel("Cryptic-site probability")
        S.panel_title(axp, "ABCDE"[len(arms)],
                      "Perfil medio por residuo. Banda: desviacion tipica entre "
                      "instantaneas, o sea cuanto cambia la prediccion con la "
                      "conformacion.")
        axp.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.2)
        S.suptitle(fig, 13, "PocketMiner aplicado a la dinamica, no al cristal",
                   "La red re-puntua la proteina COMPLETA en cada instantanea: no "
                   "hereda ningun sesgo de una prediccion previa")
        return self.save(fig, name)

    # ================================================================== #
    #  14. coordenadas de apertura
    # ================================================================== #

    def fig_opening(self, series: dict, armdata: dict, name="fig14_opening",
                    max_rows: int = 6):
        if not series or not self.tl:
            return None
        names = {k.replace("__series", "") for d in series.values()
                 for k in d if k.endswith("__series") and "_CA" in k}

        def _key(nm: str):
            """(rango del par dentro del sitio, sitio, par). Manuales al final."""
            m = re.match(r"^G(\d+)_OC(\d+)", nm)
            return (0, int(m.group(2)), int(m.group(1))) if m else (1, 0, 0)

        # Se ordena por el RANGO del par dentro de su sitio y no por el sitio:
        # asi las filas son la mejor coordenada de seis bolsillos DISTINTOS, y
        # no las tres coordenadas redundantes de dos bolsillos. Las tres de un
        # mismo sitio miden la misma apertura desde angulos distintos, asi que
        # apiladas ocupan sitio sin anadir informacion.
        names = sorted(names, key=lambda nm: (_key(nm), nm))[:max_rows]
        if not names:
            return None
        n = len(names)
        fig = plt.figure(figsize=(12.8, 1.72 * n + 1.8))
        gs = GridSpec(n, 3, figure=fig, width_ratios=[3.4, 1.0, .85],
                      hspace=.40, wspace=.08)
        for i, nm in enumerate(names):
            ax = fig.add_subplot(gs[i, 0])
            axh = fig.add_subplot(gs[i, 1])
            axp = fig.add_subplot(gs[i, 2])
            d = {}
            for arm, sd in series.items():
                y = sd.get(f"{nm}__series")
                if y is None or arm not in self.tl:
                    continue
                ad = armdata[arm]
                S.trace(ax, self.tl.t(arm, len(y), offset=ad.discard_frames), y,
                        self.color(arm))
                d[arm] = np.asarray(y)
            self.tl.decorate(ax, labels=(i == 0))
            ax.set_ylabel("d$_{C\\alpha}$ (Å)")
            S.panel_title(ax, "ABCDEF"[i % 6], nm.replace("_CA", ""),
                          pad=(17 if i == 0 else 6))
            if i < n - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Analysis time (ns)")
            S.side_hist(axh, d, {k: self.color(k) for k in d})
            axh.set_ylim(ax.get_ylim())
            S.percentile_box(axp, d)
        h, l = self.tl.kind_handles()
        S.fig_legend(fig, h, l, ncol=3)
        S.suptitle(fig, 14, "Coordenadas de apertura derivadas de los sitios detectados",
                   "La MISMA distancia entre los MISMOS dos residuos en todos los brazos: "
                   "se derivo una sola vez de los sitios globales, por eso las curvas son "
                   "superponibles")
        return self.save(
            fig, name,
            self._chrono_note + "\n"
            "Cada par une residuos de paredes opuestas EN CONTACTO en la estructura de "
            "referencia y separados en secuencia, de modo que un aumento de la distancia "
            "significa apertura y no deriva ni conectividad de la cadena. Las coordenadas "
            "G<n>_OC<k> vienen de los sitios globales; las MAN_* son los pares heredados "
            "del analisis anterior, conservados solo para poder cruzar resultados.")

    # ================================================================== #
    #  15. DCCM
    # ================================================================== #

    def fig_dccm(self, dccm: dict, name="fig15_dccm"):
        arms = list(dccm or {})
        if not arms:
            return None
        ncol = len(arms) + (1 if len(arms) >= 2 else 0)
        fig, axes = plt.subplots(1, ncol, figsize=(4.15 * ncol, 4.3), squeeze=False)
        axl = axes.ravel()
        regions = self.cfg.masks.get("regions") or {}
        for i, arm in enumerate(arms):
            ax = axl[i]
            m = dccm[arm]
            im = ax.imshow(m, cmap="RdBu_r", vmin=-1, vmax=1, origin="lower")
            kind = "GaMD" if (self.tl and arm in self.tl
                              and self.tl[arm].kind == "gamd") else "cMD"
            ax.set_title(f"{arm}  ({kind})", color=self.color(arm),
                         fontweight="bold", fontsize=9.5)
            ax.set_xlabel("Residue")
            if i == 0:
                ax.set_ylabel("Residue")
            ax.grid(False)
            for (nm, mask), col in zip(regions.items(), S.REGION_COLORS * 4):
                rr = _mask_residues(mask, m.shape[0])
                if rr:
                    ax.plot([min(rr), max(rr)], [-4, -4], lw=3, color=col,
                            clip_on=False, solid_capstyle="butt")
                    ax.plot([-4, -4], [min(rr), max(rr)], lw=3, color=col,
                            clip_on=False, solid_capstyle="butt")
        if len(arms) >= 2:
            ax = axl[len(arms)]
            a, b = arms[0], arms[-1]
            n = min(dccm[a].shape[0], dccm[b].shape[0])
            diff = dccm[b][:n, :n] - dccm[a][:n, :n]
            im2 = ax.imshow(diff, cmap="PuOr_r", vmin=-1, vmax=1, origin="lower")
            ax.set_title(f"{b}  −  {a}", fontweight="bold", fontsize=9.5)
            ax.set_xlabel("Residue")
            ax.grid(False)
            fig.colorbar(im2, ax=ax, shrink=.8, label="$\\Delta$ correlation")
        fig.colorbar(im, ax=axl[:len(arms)].tolist(), shrink=.8,
                     label="Cross-correlation")
        S.fig_legend(fig, [Line2D([], [], color=c, lw=3) for c in S.REGION_COLORS[:len(regions)]],
                     list(regions), ncol=min(4, max(1, len(regions))))
        S.suptitle(fig, 15, "Correlacion cruzada de las fluctuaciones",
                   "Las barras de color en los bordes marcan las regiones funcionales")
        return self.save(fig, name)

    # ================================================================== #
    #  QC-1: sitio del metal
    # ================================================================== #

    def fig_metal(self, metal: dict, armdata: dict, ligands=None,
                  name="figQC1_metal_site"):
        arms = [a for a, d in (metal or {}).items() if d]
        if not arms or not self.tl:
            return None
        outdir = self.cfg.stage_dir("03_quality_control") / "metal_site"
        series: dict[str, dict] = {}
        for arm in arms:
            p = outdir / f"metal_dist_{arm}.dat"
            if not p.is_file():
                continue
            try:
                arr = np.loadtxt(p, comments="#")
                with open(p) as fh:
                    hdr = fh.readline().lstrip("#").split()
            except (OSError, ValueError):
                continue
            if arr.ndim != 2:
                continue
            series[arm] = {hdr[j]: arr[:, j] for j in range(1, arr.shape[1])}
        if not series:
            return None
        contacts = sorted({c for d in series.values() for c in d})
        n = len(contacts)
        fig = plt.figure(figsize=(12.6, 1.35 * n + 2.4))
        gs = GridSpec(n + 1, 2, figure=fig, width_ratios=[3.6, 1.0],
                      hspace=.42, wspace=.08,
                      height_ratios=[1.0] * n + [1.45])
        for i, c in enumerate(contacts):
            ax = fig.add_subplot(gs[i, 0])
            axh = fig.add_subplot(gs[i, 1])
            d = {}
            for arm in series:
                y = series[arm].get(c)
                if y is None or arm not in self.tl:
                    continue
                S.trace(ax, self.tl.t(arm, y.size), y, self.color(arm), raw_alpha=.25)
                d[arm] = y
            ax.axhline(2.8, color=S.C["ok"], ls=":", lw=1.0)
            ax.axhline(4.0, color=S.C["ref"], ls=":", lw=1.0)
            self.tl.decorate(ax, labels=(i == 0))
            ax.set_ylabel("d (Å)", fontsize=8)
            broke = any(np.nanmax(v) > 4.0 and np.nanmin(v) < 2.8 for v in d.values())
            S.panel_title(ax, "ABCDEFGHIJ"[i % 10],
                          f"{c.replace('d_', '')}"
                          + ("   —   se rompe durante la trayectoria" if broke else ""),
                          fontsize=8.5, pad=(17 if i == 0 else 6))
            if i < n - 1:
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("Analysis time (ns)")
            S.side_hist(axh, d, {k: self.color(k) for k in d}, fontsize=6.6)
            axh.set_ylim(ax.get_ylim())

        axn = fig.add_subplot(gs[n, :])
        hyd = {}
        for arm in arms:
            p = outdir / f"metal_hydration_{arm}.dat"
            if p.is_file():
                try:
                    a = np.loadtxt(p, comments="#")
                    if a.ndim == 2 and a.shape[1] >= 2 and arm in self.tl:
                        ad = armdata[arm]
                        st = max(1, ad.full_stride)
                        t = self.tl.t(arm)[::st][:a.shape[0]]
                        axn.plot(t[:a.shape[0]], a[:len(t), 1], lw=1.2,
                                 color=self.color(arm), label=arm)
                        hyd[arm] = a[:, 1]
                except (OSError, ValueError):
                    pass
        self.tl.decorate(axn, labels=False)
        axn.set_xlabel("Analysis time (ns)")
        axn.set_ylabel("waters < 2.8 Å")
        S.panel_title(axn, "Z", "Aguas en la primera esfera del cation. Un sitio metalico "
                               "armado sin las aguas cristalograficas arranca por debajo "
                               "de su numero de coordinacion y sube al reordenarse.")
        if hyd:
            axn.legend(loc="upper left", bbox_to_anchor=(1.005, 1.0), fontsize=7.2)

        h, l = self.tl.kind_handles()
        h += [Line2D([], [], color=S.C["ok"], ls=":", lw=1.2),
              Line2D([], [], color=S.C["ref"], ls=":", lw=1.2)]
        l += ["2.8 Å: limite de la primera esfera", "4.0 Å: contacto roto"]
        S.fig_legend(fig, h, l, ncol=3)
        S.suptitle(fig, "QC-1", "Integridad del sitio metalico",
                   "Los atomos seguidos se DETECTARON por distancia en el primer frame; "
                   "no se partio de una lista de residuos")
        return self.save(
            fig, name,
            self._chrono_note + "\n"
            "AVISO (hallazgo HAM-04): unos brazos usan la topologia con "
            "LENNARD_JONES_CCOEF -parametros 12-6-4 de Li-Merz para los cationes- y "
            "otros no. Es un cambio de Hamiltoniano que afecta directamente a la "
            "geometria de coordinacion del cation, asi que las curvas de esta figura "
            "NO son comparables entre brazos: la diferencia entre el efecto del campo "
            "de fuerza y el del muestreo no se puede separar con estos datos. Cada "
            "curva es valida por si sola.")

    # ================================================================== #
    #  QC-2: hidratacion
    # ================================================================== #

    def fig_hydration(self, hydration: dict, armdata: dict, gsites: list | None = None,
                      name="figQC2_hydration"):
        arms = [a for a, d in (hydration or {}).items() if d]
        if not arms:
            return None
        outdir = self.cfg.stage_dir("03_quality_control") / "hydration"
        # Los ficheros llevan la etiqueta GLOBAL del sitio, no su numero dentro
        # del consenso de un brazo. Es la correccion que hace que este panel
        # compare el mismo bolsillo: con la numeracion por brazo, el panel
        # "sitio 2" superponia una cavidad de la cMD con otra distinta de la GaMD.
        site_files = sorted(outdir.glob("hydration_G*_*.dat"))
        labels = sorted({m.group(1) for f in site_files
                         if (m := re.match(r"hydration_(G\d+)_", f.name))},
                        key=lambda x: int(x[1:]))
        nrow = 1 + len(labels)
        fig = plt.figure(figsize=(12.4, 1.9 * nrow + 1.4))
        gs = GridSpec(nrow, 2, figure=fig, width_ratios=[3.4, 1.0],
                      hspace=.44, wspace=.10)

        ax = fig.add_subplot(gs[0, 0])
        axh = fig.add_subplot(gs[0, 1])
        d = {}
        for arm in arms:
            p = outdir / f"hydration_{arm}.dat"
            if not p.is_file() or arm not in self.tl:
                continue
            try:
                a = np.loadtxt(p, comments="#")
            except (OSError, ValueError):
                continue
            if a.ndim != 2 or a.shape[1] < 2:
                continue
            y = a[:, 1]
            t = np.linspace(self.tl[arm].x0, self.tl[arm].x1, y.size)
            S.trace(ax, t, y, self.color(arm), raw_alpha=.30)
            d[arm] = y
        self.tl.decorate(ax, labels=True)
        ax.set_ylabel("waters")
        S.panel_title(ax, "A", "Primera capa de solvatacion de la proteina — control global",
                      pad=17)
        S.side_hist(axh, d, {k: self.color(k) for k in d})
        axh.set_ylim(ax.get_ylim())

        for i, sid in enumerate(labels, start=1):
            axs = fig.add_subplot(gs[i, 0])
            axsh = fig.add_subplot(gs[i, 1])
            dd = {}
            for arm in arms:
                p = outdir / f"hydration_{sid}_{arm}.dat"
                if not p.is_file() or arm not in self.tl:
                    continue
                try:
                    a = np.loadtxt(p, comments="#")
                except (OSError, ValueError):
                    continue
                if a.ndim != 2 or a.shape[1] < 2:
                    continue
                y = a[:, 1]
                t = np.linspace(self.tl[arm].x0, self.tl[arm].x1, y.size)
                S.trace(axs, t, y, self.color(arm), raw_alpha=.30)
                dd[arm] = y
            self.tl.decorate(axs, labels=False)
            axs.set_ylabel("waters")
            dry = (np.mean(np.concatenate(list(dd.values())) < 1) * 100
                   if dd else float("nan"))
            gl = next((g for g in (gsites or []) if g.label == sid), None)
            res = (",".join(str(r) for r in gl.core_lining[:9]) if gl else "")
            S.panel_title(axs, "BCDEFG"[(i - 1) % 6],
                          f"Sitio {sid}   —   seco en el {dry:.0f}% de los frames"
                          + (f"   ({res})" if res else ""))
            if i == nrow - 1:
                axs.set_xlabel("Analysis time (ns)")
            else:
                axs.set_xticklabels([])
            S.side_hist(axsh, dd, {k: self.color(k) for k in dd})
            axsh.set_ylim(axs.get_ylim())

        h, l = self.tl.kind_handles()
        S.fig_legend(fig, h, l, ncol=3)
        S.suptitle(fig, "QC-2", "Hidratacion de la proteina y de los sitios detectados",
                   "Una cavidad que se abre pero NO se hidrata no es un sitio de union: "
                   "es un hueco de empaquetamiento")
        return self.save(fig, name, self._chrono_note)


# --------------------------------------------------------------------------- #

def _mask_residues(mask: str, nmax: int) -> list[int]:
    """Residuos de una mascara del tipo ':10-17,30-40'."""
    out: list[int] = []
    body = mask.split(":")[-1]
    for part in body.split(","):
        part = part.strip()
        m = re.match(r"^(\d+)\s*-\s*(\d+)$", part)
        if m:
            out += list(range(int(m.group(1)), int(m.group(2)) + 1))
        elif part.isdigit():
            out.append(int(part))
    return [r for r in out if 1 <= r <= nmax]
