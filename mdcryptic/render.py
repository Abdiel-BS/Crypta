"""
Renderizado estructural con PyMOL.

Produce las imagenes de estructura que una figura de series temporales no puede
dar: DONDE esta cada sitio detectado sobre la proteina, y como se ve el mas
abierto de sus frames.

Todo lo que se dibuja sale del analisis, no de una lista escrita a mano:

  * los sitios y sus residuos vienen del consenso entre detectores
  * las regiones funcionales y los conjuntos de interes, del config
  * las estructuras extremas, del paso de representantes

PyMOL se invoca como proceso aparte (`pymol -cq script.pml`) porque su modulo de
Python vive en su propio entorno y no se puede importar desde el entorno de
AmberTools. Si no hay PyMOL, el paso se salta con un aviso y el resto del
pipeline no se entera.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from .util import Findings, Log, ToolError, ensure_dir, run, which

# Paleta en hexadecimal para PyMOL (la misma que las figuras de matplotlib)
PML_COLORS = {
    "site":   ["0x2E8B57", "0xD98C00", "0x7B3F9E", "0x17A2B8",
               "0xE377C2", "0x8C564B", "0xBCBD22", "0x1F77B4"],
    "ligand": "0xD98C00",
    "metal":  "0x9467BD",
    "ref":    "0xE31A1C",
    "region": ["0x8C564B", "0x17A2B8", "0x555555", "0x6A51A3"],
}

_HEADER = """
# Generado por MD_CRYPTIC_ANALYSIS. Se puede relanzar tal cual:
#   pymol -cq {script}
load {pdb}, mol
remove hydrogens and not ({lig})
hide everything
bg_color white
set ray_opaque_background, 1
set orthoscopic, 1
set ray_shadows, 0
set antialias, 2
set two_sided_lighting, on
set backface_cull, off
set transparency_mode, 2
set surface_quality, 1
set cartoon_transparency, 0.35
set specular, 0.15
set ambient, 0.22
set direct, 0.55
set cartoon_side_chain_helper, on
set label_size, 16
set label_color, black
"""


class PyMolRenderer:
    """Renders de estructura. Devuelve rutas de PNG."""

    def __init__(self, cfg, findings: Findings, log: Log):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.outdir = ensure_dir(cfg.stage_dir("10_figures") / "pymol")
        self.repdir = ensure_dir(cfg.stage_dir("14_representatives"))
        self.binary = self._find_pymol()

    # ------------------------------------------------------------------ #

    def _find_pymol(self) -> str | None:
        """
        Busca un PyMOL que ADEMAS de existir, arranque.

        La version anterior devolvia el primero del PATH. En esta maquina eso es
        `/usr/bin/pymol`, un envoltorio de Debian que hace
        `python3 -c "import importlib.util; ..."` y despues `python3 -m
        pymol.__init__`: con el python del sistema en 3.12 el modulo `imp` ya no
        existe y el envoltorio muere, y con el python de conda por delante en el
        PATH ni siquiera encuentra el modulo. En los dos casos PyMOL sale con
        codigo 1 y el pipeline registraba `PML-02` cuatro veces sin producir una
        sola imagen, aunque en la misma maquina hubiera dos entornos de conda con
        un PyMOL perfectamente sano.

        Existir no es lo mismo que funcionar. Se prueba cada candidato con un
        script trivial y se devuelve el primero que arranca.
        """
        cands: list[str] = []
        declared = self.cfg.get("figures", "pymol_binary")
        if declared:
            cands.append(str(declared))
        found = which("pymol")
        if found:
            cands.append(found)
        for base in (Path.home() / "miniconda3" / "envs",
                     Path.home() / "anaconda3" / "envs"):
            if base.is_dir():
                cands += [str(p / "bin" / "pymol") for p in sorted(base.iterdir())]

        seen, tried = set(), []
        for c in cands:
            if c in seen or not Path(c).is_file():
                continue
            seen.add(c)
            if self._works(c):
                if tried:
                    self.log.detail(f"PyMOL: se descarta {', '.join(tried)} "
                                    f"(no arranca); se usa {c}")
                return c
            tried.append(c)
        if tried:
            self.f.warn(
                "PML-05", f"hay {len(tried)} PyMOL instalado(s) pero ninguno arranca",
                detail=("Los binarios existen y son ejecutables, pero fallan al "
                        "iniciarse. El caso tipico es el envoltorio de Debian "
                        "/usr/bin/pymol, que lanza `python3 -m pymol.__init__`: si el "
                        "python del sistema es 3.12 o mas nuevo el envoltorio usa el "
                        "modulo `imp`, que ya no existe, y si hay un entorno de conda "
                        "por delante en el PATH el modulo `pymol` ni se encuentra."),
                evidence={"probados": ", ".join(tried)},
                comment=("conda create -n pymol -c conda-forge pymol-open-source, y "
                         "despues declara la ruta en figures.pymol_binary"))
        return None

    @staticmethod
    def _works(binary: str) -> bool:
        """Arranca PyMOL con un script trivial. Existir no es funcionar."""
        try:
            r = run([binary, "-cqk", "-d", "print('MDCRYPTIC_PYMOL_OK')"],
                    check=False, timeout=120)
        except Exception:                                         # noqa: BLE001
            return False
        return r.returncode == 0 and "MDCRYPTIC_PYMOL_OK" in (r.stdout + r.stderr)

    def available(self) -> bool:
        return bool(self.binary)

    def _run(self, script: str, name: str, timeout: float = 900) -> bool:
        p = self.outdir / f"{name}.pml"
        p.write_text(script, encoding="utf-8")
        try:
            r = run([self.binary, "-cq", str(p)], cwd=self.outdir, check=False,
                    timeout=timeout)
        except Exception as e:                                    # noqa: BLE001
            self.f.warn("PML-01", f"PyMOL fallo en '{name}'", detail=str(e)[:400])
            return False
        (self.outdir / f"{name}.log").write_text(r.stdout + r.stderr, encoding="utf-8")
        if r.returncode != 0:
            self.f.warn("PML-02", f"PyMOL salio con codigo {r.returncode} en '{name}'",
                        detail=(r.stderr or r.stdout)[-500:])
            return False
        return True

    # ------------------------------------------------------------------ #

    def _selections(self, sites: list, n_sites: int) -> tuple[str, list]:
        """Bloque de selecciones de PyMOL derivado del analisis."""
        m = self.cfg.masks
        L = ["select prot, polymer"]
        lig = _pymol_sel(m.get("ligand"))
        met = _pymol_sel(m.get("metal"))
        if lig:
            L.append(f"select lig, {lig} and not polymer")
        if met:
            L.append(f"select met, {met} and not polymer")
        for i, (nm, mask) in enumerate((m.get("regions") or {}).items()):
            rr = _mask_resi(mask)
            if rr:
                L.append(f"select reg{i}, resi {rr}")
        for i, (nm, spec) in enumerate((self.cfg["target_sets"] or {}).items()):
            rr = "+".join(str(r) for r in (spec.get("residues") or []))
            if rr:
                L.append(f"select tset{i}, resi {rr}")
        used = []
        for i, s in enumerate(sites[:n_sites]):
            rr = "+".join(str(r) for r in s.core_lining)
            if rr:
                L.append(f"select {_tag(s)}, resi {rr}")
                used.append(s)
        return "\n".join(L), used

    # ------------------------------------------------------------------ #

    def render_overview(self, pdb: Path, sites: list, n_sites: int = 4,
                        prefix: str = "overview") -> list[Path]:
        """
        Cuatro vistas de la proteina: los sitios detectados, los conjuntos de
        interes previo, y dos detalles de superficie del sitio mejor soportado.
        """
        if not self.available() or not pdb.is_file():
            return []
        m = self.cfg.masks
        lig = _pymol_sel(m.get("ligand")) or "none"
        sel, used = self._selections(sites, n_sites)
        if not used:
            self.f.warn(
                "PML-04", "ningun sitio tiene revestimiento: no hay nada que dibujar",
                detail=("Los sitios que llegaron al render no tienen residuos de nucleo "
                        "-residuos presentes en al menos la mitad de sus detecciones-. "
                        "Es el sintoma de un agrupamiento degenerado: si un sitio absorbe "
                        "detecciones de toda la superficie, ningun residuo aparece en la "
                        "mitad de ellas y el revestimiento sale vacio."))
            return []
        head = _HEADER.format(script=self.outdir / f"{prefix}.pml", pdb=pdb, lig=lig)

        L = [head, sel, "",
             "show cartoon, prot",
             "color grey80, prot"]
        for i, (nm, mask) in enumerate((m.get("regions") or {}).items()):
            if _mask_resi(mask):
                L.append(f"color {PML_COLORS['region'][i % 4]}, reg{i}")
        if lig != "none":
            L += ["show sticks, lig", f"color {PML_COLORS['ligand']}, lig and elem C",
                  'util.cnc("lig and not elem C")']
        if _pymol_sel(m.get("metal")):
            L += ["show spheres, met", "set sphere_scale, 0.40, met",
                  f"color {PML_COLORS['metal']}, met"]
        for i, s in enumerate(used):
            c = PML_COLORS["site"][i % len(PML_COLORS["site"])]
            L += [f"show sticks, {_tag(s)} and sidechain",
                  f"color {c}, {_tag(s)} and elem C"]
        L += ["orient prot", "turn x, -20", "zoom prot, 3",
              f"png {self.outdir / (prefix + '_A.png')}, width=1500, height=1250, dpi=300, ray=1",
              ""]

        # B: los conjuntos de interes previo
        L += ["hide sticks"]
        for i, s in enumerate(used):
            L.append(f"color grey80, {_tag(s)}")
        for i, (nm, spec) in enumerate((self.cfg["target_sets"] or {}).items()):
            if spec.get("residues"):
                c = PML_COLORS["site"][i % len(PML_COLORS["site"])]
                L += [f"show sticks, tset{i} and sidechain",
                      f"color {c}, tset{i} and elem C"]
        L += [f"png {self.outdir / (prefix + '_B.png')}, width=1500, height=1250, dpi=300, ray=1",
              ""]

        # C y D: superficie del sitio mejor soportado, dos vistas
        top = used[0]
        L += ["hide everything", "show cartoon, prot", "color grey85, prot",
              "set cartoon_transparency, 0.55",
              f"show surface, {_tag(top)}",
              f"set transparency, 0.15, {_tag(top)}",
              f"color {PML_COLORS['site'][0]}, {_tag(top)}",
              f"show sticks, {_tag(top)} and sidechain"]
        if lig != "none":
            L += ["show sticks, lig", f"color {PML_COLORS['ligand']}, lig and elem C"]
        L += [f"orient {_tag(top)}", f"zoom {_tag(top)}, 5",
              f"png {self.outdir / (prefix + '_C.png')}, width=1500, height=1250, dpi=300, ray=1",
              "turn y, 115",
              f"png {self.outdir / (prefix + '_D.png')}, width=1500, height=1250, dpi=300, ray=1",
              ""]
        if not self._run("\n".join(L), prefix):
            return []
        return [self.outdir / f"{prefix}_{x}.png" for x in "ABCD"
                if (self.outdir / f"{prefix}_{x}.png").is_file()]

    # ------------------------------------------------------------------ #

    def render_site_extremes(self, sites: list, n_sites: int = 4) -> list[Path]:
        """
        Para cada sitio, el frame MAS ABIERTO junto al mas cerrado.

        Es la imagen que hace falta para argumentar que un bolsillo se abre, y la
        estructura que se llevaria a un acoplamiento molecular.
        """
        if not self.available():
            return []
        out = []
        m = self.cfg.masks
        lig = _pymol_sel(m.get("ligand")) or "none"
        base = self.cfg.baseline_arm
        for i, s in enumerate(sites[:n_sites]):
            tag = _tag(s)
            # Los representantes llevan el brazo en el nombre. El glob anterior
            # no lo miraba, asi que podia emparejar el frame mas abierto de un
            # brazo con el mas cerrado de otro y presentarlo como la apertura de
            # un mismo sitio. Se prioriza el brazo base y, si ahi no hay, se
            # acepta cualquiera pero SIEMPRE el mismo para abierto y cerrado.
            opened = closed = None
            arms_pref = [base] + [a for a in getattr(s, "arms", []) if a != base]
            for arm in arms_pref + [""]:
                pat_o = f"max_open_{arm}_{tag}_OC*.pdb" if arm else f"max_open_*_{tag}_OC*.pdb"
                pat_c = f"min_open_{arm}_{tag}_OC*.pdb" if arm else f"min_open_*_{tag}_OC*.pdb"
                oo, cc = sorted(self.repdir.glob(pat_o)), sorted(self.repdir.glob(pat_c))
                if oo:
                    opened, closed = oo[0], (cc[0] if cc else None)
                    break
            if opened is None:
                continue
            rr = "+".join(str(r) for r in s.core_lining)
            if not rr:
                continue
            c = PML_COLORS["site"][i % len(PML_COLORS["site"])]
            L = [_HEADER.format(script=self.outdir / f"{tag}.pml",
                                pdb=opened, lig=lig),
                 f"select site, resi {rr}",
                 "show cartoon, polymer", "color grey85, polymer",
                 "set cartoon_transparency, 0.55",
                 "show surface, site", "set transparency, 0.12, site",
                 f"color {c}, site",
                 "show sticks, site and sidechain"]
            if closed is not None:
                L += [f"load {closed}, closed",
                      "hide everything, closed",
                      f"select siteC, closed and resi {rr}",
                      "show cartoon, closed", "color grey60, closed",
                      "set cartoon_transparency, 0.75, closed",
                      "align closed, mol"]
            L += ["orient site", "zoom site, 4",
                  f"png {self.outdir / f'{tag}_open.png'}, "
                  f"width=1400, height=1200, dpi=300, ray=1"]
            if self._run("\n".join(L), tag):
                p = self.outdir / f"{tag}_open.png"
                if p.is_file():
                    out.append(p)
        return out

    # ------------------------------------------------------------------ #

    def compose(self, panels: list[Path], site_pngs: list[Path], sites: list,
                name: str = "fig16_structure"):
        """Compone los renders en una figura con leyenda y pies explicativos."""
        if not panels:
            return None
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.image as mpimg
        import matplotlib.pyplot as plt
        from matplotlib.patches import Patch
        from matplotlib.lines import Line2D
        from . import style as St

        St.setup(int(self.cfg["figures"]["dpi"]))

        def crop(path):
            im = mpimg.imread(path)
            g = im[..., :3].sum(-1) if im.ndim == 3 else im
            mask = g < g.max() - 0.02
            ys, xs = np.where(mask)
            if not len(ys):
                return im
            mg = 20
            return im[max(0, ys.min() - mg):ys.max() + mg,
                      max(0, xs.min() - mg):xs.max() + mg]

        used = sites[:4]
        titles = [
            "A  |  Sitios detectados por consenso, sobre la estructura de referencia.\n"
            "Cada color es un sitio; el revestimiento es SALIDA del detector.",
            "B  |  La misma vista con los conjuntos de interes previo declarados en\n"
            "el config. No intervinieron en la deteccion.",
            f"C  |  Superficie molecular del sitio {_tag(used[0])}, el mejor soportado.",
            "D  |  El mismo detalle girado 115 grados.",
        ]
        n = len(panels)
        rows = 2 if n > 2 else 1
        cols = 2 if n > 1 else 1
        fig, axes = plt.subplots(rows, cols, figsize=(6.7 * cols, 6.2 * rows),
                                 squeeze=False)
        for ax, p, t in zip(axes.ravel(), panels, titles):
            ax.imshow(crop(p))
            ax.axis("off")
            ax.set_title(t, loc="left", fontsize=9, fontweight="bold")
        for ax in axes.ravel()[n:]:
            ax.axis("off")

        leg = []
        for i, s in enumerate(used):
            nm_ = len(getattr(s, "methods", []) or [])
            pers = getattr(s, "persistence", None)
            if callable(pers):     # sitio GLOBAL: la persistencia depende del brazo
                arms_ = getattr(s, "arms", [])
                pv = max((pers(a) for a in arms_), default=0.0)
                nm_ = getattr(s, "max_methods", nm_)
                extra = f", {len(arms_)} brazos"
            else:
                pv, extra = float(pers or 0.0), ""
            leg.append(Patch(color=PML_COLORS["site"][i % 8].replace("0x", "#"),
                             label=f"{_tag(s)}  ({nm_} metodos, "
                                   f"{100 * pv:.0f}%{extra})"))
        m = self.cfg.masks
        for i, nm in enumerate((m.get("regions") or {})):
            leg.append(Patch(color=PML_COLORS["region"][i % 4].replace("0x", "#"),
                             label=nm))
        if _pymol_sel(m.get("ligand")):
            leg.append(Patch(color=PML_COLORS["ligand"].replace("0x", "#"),
                             label=f"ligando ({m['ligand']})"))
        if _pymol_sel(m.get("metal")):
            leg.append(Line2D([], [], marker="o", ls="", ms=9,
                              color=PML_COLORS["metal"].replace("0x", "#"),
                              label=f"metal ({m['metal']})"))
        fig.legend(handles=leg, ncol=min(4, max(1, len(leg))), loc="lower center",
                   bbox_to_anchor=(.5, -.02), fontsize=8.5, frameon=False)
        St.suptitle(fig, 16, "Localizacion estructural de los bolsillos detectados",
                    "Render de PyMOL sobre la estructura de referencia del estudio. "
                    "Etiquetas G<n>: sitios globales, comparables entre brazos",
                    y=1.0)
        outp = None
        for ext in self.cfg["figures"]["formats"]:
            outp = self.cfg.stage_dir("10_figures") / f"{name}.{ext}"
            fig.savefig(outp)
        plt.close(fig)
        self.log.ok(f"figura {name}")
        return outp


def _tag(site) -> str:
    """
    Nombre de seleccion de un sitio: su etiqueta GLOBAL si la tiene.

    Los sitios globales traen `label` ('G3'); los del consenso de un brazo solo
    traen `site_id`, y entonces se antepone el brazo para que la seleccion no se
    pueda confundir con la de otro brazo.
    """
    lab = getattr(site, "label", None)
    if lab:
        return str(lab)
    return f"site_{getattr(site, 'arm', 'x')}_{site.site_id}"


def _resname(mask: str | None) -> str | None:
    """Nombre de residuo de una mascara ':GDP' o ':169' -> None si es numerica."""
    if not mask:
        return None
    body = mask.lstrip(":").split(",")[0].strip()
    return None if body.replace("-", "").isdigit() else body


def _pymol_sel(mask: str | None) -> str | None:
    """
    Mascara de Amber -> seleccion de PyMOL, por NOMBRE o por NUMERO.

    Este config declara el ligando como `:169` y el metal como `:170`, es decir
    por numero de residuo. La version anterior solo sabia traducir mascaras por
    nombre (`:GDP`), asi que devolvia None y el ligando y el Mg2+ desaparecian
    de todos los renders sin decir nada: la figura ensenaba el bolsillo del
    nucleotido sin el nucleotido dentro.
    """
    if not mask:
        return None
    body = mask.lstrip(":").strip()
    if not body:
        return None
    parts = [x.strip() for x in body.split(",") if x.strip()]
    if all(x.replace("-", "").isdigit() for x in parts):
        return "resi " + "+".join(parts)
    return "resn " + "+".join(parts)


def _mask_resi(mask: str) -> str:
    """Convierte ':10-17,30-40' a la sintaxis de PyMOL '10-17+30-40'."""
    body = mask.split(":")[-1]
    return "+".join(p.strip() for p in body.split(",") if p.strip())
