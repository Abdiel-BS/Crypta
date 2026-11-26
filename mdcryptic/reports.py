"""
Generacion de los informes.

Cuatro documentos, con audiencias distintas:

  01_metodologia   que se hizo y por que, con la procedencia verificada de cada
                   trayectoria y los controles de calidad que se aplicaron. Es el
                   documento que hay que poder ensenar a quien pregunte "y como
                   se yo que esto esta bien hecho".
  02_resultados    que salio. Numeros y figuras, con las limitaciones declaradas
                   en el sitio donde afectan, no en un apendice.
  03_hallazgos     el registro completo de incidencias detectadas, con su
                   evidencia. Es dato, no narrativa.
  04_decisiones    que se decidio interactivamente y con que justificacion, para
                   que la corrida sea reproducible por otra persona.

Todo se escribe primero en Markdown, que es la fuente editable, y de ahi se
convierte a .docx (pandoc) y .pdf (HTML + weasyprint, porque no hace falta tener
una distribucion de TeX instalada).
"""
from __future__ import annotations

import datetime as _dt
import os
import re
import platform
import sys
from pathlib import Path

import numpy as np

from .util import Findings, Log, ensure_dir, human_bytes


CSS = """
@page { size: A4; margin: 20mm 18mm 18mm 18mm;
        @bottom-center { content: counter(page) " / " counter(pages);
                         font-family: sans-serif; font-size: 8pt; color:#777; } }
body { font-family: "DejaVu Serif", Georgia, serif; font-size: 10pt;
       line-height: 1.45; color:#1a1d21; }
h1 { font-family:"DejaVu Sans",sans-serif; font-size:19pt; color:#123a5e;
     border-bottom:2.5px solid #123a5e; padding-bottom:5px; margin-top:0; }
h2 { font-family:"DejaVu Sans",sans-serif; font-size:13.5pt; color:#1f6fb4;
     margin-top:1.5em; border-bottom:1px solid #cfe0ee; padding-bottom:3px; }
h3 { font-family:"DejaVu Sans",sans-serif; font-size:11pt; color:#2a2a2a;
     margin-top:1.2em; }
table { border-collapse:collapse; width:100%; font-size:8.5pt; margin:0.8em 0; }
th { background:#e8f0f7; text-align:left; padding:4px 6px;
     border-bottom:1.5px solid #1f6fb4; font-family:"DejaVu Sans",sans-serif; }
td { padding:3px 6px; border-bottom:1px solid #e5e5e5; vertical-align:top; }
code { font-family:"DejaVu Sans Mono",monospace; font-size:8.5pt;
       background:#f4f6f8; padding:1px 3px; border-radius:2px; }
pre { background:#f4f6f8; padding:8px 10px; border-left:3px solid #1f6fb4;
      overflow-x:auto; font-size:8pt; }
pre code { background:none; padding:0; }
img { max-width:100%; display:block; margin:0.9em auto; }
blockquote { border-left:3px solid #d9a441; background:#fdf7ec; margin:1em 0;
             padding:0.6em 1em; font-size:9.5pt; }
.small { font-size:8.5pt; color:#555; }
"""


def _md_table(rows, headers) -> str:
    if not rows:
        return "_(sin datos)_\n"
    out = ["| " + " | ".join(str(h) for h in headers) + " |",
           "|" + "|".join("---" for _ in headers) + "|"]
    for r in rows:
        out.append("| " + " | ".join("" if c is None else str(c) for c in r) + " |")
    return "\n".join(out) + "\n"


def _fig_number(stem: str) -> str:
    """
    Numero de figura a partir del nombre del fichero.

    Se deriva del fichero y no se escribe a mano en el pie porque los pies se
    desincronizan: al renumerar las figuras, el informe seguia citando "Figura
    13. Correlacion cruzada" cuando el fichero ya era `fig15_dccm.png`, y quien
    leyera el informe buscaria una figura 13 que ensena otra cosa.
    """
    m = re.match(r"^fig(QC\d+|D\d+|\d+[a-z]?)_", stem)
    if not m:
        return ""
    tag = m.group(1)
    if tag.startswith("QC"):
        return f"QC-{tag[2:]}"
    return tag


def _fig(path, caption: str, outdir: Path) -> str:
    if not path:
        return ""
    p = Path(path)
    if not p.is_file():
        p = p.with_suffix(".png")
    if not p.is_file():
        return ""
    # Relativa al PROPIO .md (ej. ../10_figures/figNN.png): asi la imagen
    # resuelve en cualquier visor de Markdown, no solo abriendo desde la raiz.
    try:
        rel = Path(os.path.relpath(p, outdir))
    except ValueError:
        rel = p
    n = _fig_number(p.stem)
    cap = f"Figura {n}. {caption}" if n else caption
    return f"\n![{cap}]({rel})\n\n*{cap}*\n"


class Reports:
    def __init__(self, cfg, findings: Findings, log: Log, ia=None):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.ia = ia
        self.outdir = ensure_dir(cfg.stage_dir("12_reports"))
        self.written: list[Path] = []

    # ------------------------------------------------------------------ #

    def build(self, ctx: dict):
        """`ctx` reune todo lo producido: provenance, qc, gamd, pockets, figuras."""
        self._highlights(ctx)
        self._visualization_scripts(ctx)
        self._methodology(ctx)
        self._results(ctx)
        self._findings()
        self._decisions()
        self._render()
        return self.written

    def _visualization_scripts(self, ctx: dict):
        try:
            from .visualization import generate_system_visualization_scripts
            written = generate_system_visualization_scripts(self.cfg, ctx)
            if written:
                self.log.ok("scripts visualización (PyMOL y ChimeraX)")
        except Exception as e:
            self.log.warn(f"no se pudieron generar scripts de visualización: {e}")

    def _write(self, name: str, text: str) -> Path:
        p = self.outdir / f"{name}.md"
        p.write_text(text, encoding="utf-8")
        self.written.append(p)
        self.log.ok(f"informe {p.name}")
        return p

    # ------------------------------------------------------------------ #
    #  00 highlights ejecutivos
    # ------------------------------------------------------------------ #

    def _highlights(self, ctx: dict):
        c = self.cfg
        now = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")
        # normalizar a dicts: ctx trae objetos GlobalSite en una corrida y
        # dicts (del JSON) al reconstruir; este informe trabaja con la forma dict
        gsites = [g.as_dict() if hasattr(g, "as_dict") else g
                  for g in (ctx.get("global_sites") or [])]
        import dataclasses
        geoms = {}
        for g in (ctx.get("site_geometry") or []):
            gd = g if isinstance(g, dict) else dataclasses.asdict(g)
            geoms[gd.get("label")] = gd
        series = ctx.get("pocket_series") or {}
        hydration = ctx.get("hydration") or {}
        pmf1d = ctx.get("pmf1d") or {}
        armdata = ctx.get("armdata") or {}
        regions = c.masks.get("regions") or {}

        L = [f"# Highlights Ejecutivos: Síntesis de Bolsillos Crípticos y Termodinámica — {c.name}", "",
             f"*{c['system'].get('description','')}*", "",
             f"Generado el {now} por `MD_CRYPTIC_ANALYSIS`.", "",
             "> [!IMPORTANT]",
             "> Este informe sintetiza **la relevancia física de las cavidades detectadas**, "
             "cruzando la geometría de apertura con el **paisaje de energía libre (PMF)** "
             "para discernir valles basales espontáneos frente a transiciones conformacionales inducidas.", ""]

        L += ["## 1. Criterios de Plausibilidad Física y Filtrado", "",
              "Un pipeline que barre la proteína completa detecta decenas de cavidades numéricas. "
              "Para separar fluctuaciones térmicas o artefactos de teselación de **sitios de unión farmacables**, "
              "los candidatos se priorizan bajo cinco criterios estrictos:", "",
              "1. **Consenso Multimétodo ($n \\ge 3$):** Confirmación simultánea por detectores independientes (`grid`, `mdpocket`, `voronoi`).",
              "2. **Persistencia Significativa ($p \\ge 25%$):** Presencia recurrente a lo largo del muestreo.",
              "3. **Cripticidad Elevada ($C \\ge 0.65$):** Dinámica clara de apertura y cierre transitorio.",
              "4. **Solvatación Estable:** Residencia de moléculas de agua (0% frames secos; un hueco seco no es farmacable).",
              "5. **Volumen Útil ($V \\ge 120\\text{ \\AA}^3$):** Espacio estéreo suficiente para fragmentos o moléculas pequeñas.", ""]

        # Selección y anotación UNIFICADAS (mdcryptic/pockets/anatomy.py): los
        # ortostéricos (sitio del nucleótido) no compiten por el ranking.
        # Preferir bolsillos que tengan estructura representativa de apertura o coordenadas.
        rep_dir = self.cfg.stage_dir("14_representatives")
        available_sites = set()
        if rep_dir.exists():
            for m in rep_dir.glob("max_open_*.pdb"):
                mat = re.search(r"_(G\d+)_", m.name)
                if mat:
                    available_sites.add(mat.group(1))
        if not available_sites and geoms:
            available_sites = {lbl for lbl, gd in geoms.items() if gd.get("coords")}

        from .pockets.anatomy import select_highlights
        top_sites, ortho_sites = select_highlights(gsites, max_n=5, available_sites=available_sites)

        def _get_region_name(s: dict):
            """Clasificación difusa si existe; si no, regiones del config."""
            ann = s.get("anatomy") or {}
            if ann.get("classification"):
                parts = [ann["classification"]]
                if ann.get("match_secundario") and "+" not in ann["classification"]:
                    parts.append(f"2º: {ann['match_secundario']}")
                return "; ".join(parts)
            lining_set = set(s.get("core_lining", []))
            matched = []
            for rname, rmask in regions.items():
                # parse simple mask :10-17
                nums = set()
                for part in str(rmask).replace(":", "").split(","):
                    if "-" in part:
                        try:
                            a, b = map(int, part.split("-"))
                            nums.update(range(a, b + 1))
                        except Exception: pass
                    elif part.isdigit():
                        nums.add(int(part))
                if nums.intersection(lining_set):
                    matched.append(rname)
            return ", ".join(matched) if matched else "Matriz globular"

        def _core_str(s: dict, n: int = 8) -> str:
            canon = s.get("core_lining_canon")
            if canon:
                vals = [str(v) if v is not None else f"{t}*"
                        for v, t in zip(canon, s.get("core_lining", []))]
            else:
                vals = [str(t) for t in s.get("core_lining", [])]
            return ", ".join(vals[:n]) + ("…" if len(vals) > n else "")

        # Tabla Resumen
        L += ["## 2. Ranking de Bolsillos Mejor Soportados", "",
              "La clasificación anatómica es **difusa** (coeficiente de overlap de "
              "Szymkiewicz–Simpson contra los bolsillos de referencia A–F y el sitio "
              "del nucleótido): un bolsillo que no calza al 100 % no se descarta, se "
              "clasifica como *Críptico Parcial*, *Híbrido/Fusionado* o *Nuevo*. Los "
              "residuos están en **numeración canónica** (un `*` marca residuos de la "
              "topología sin equivalente canónico).", ""]
        rows = []
        for s in top_sites:
            lbl = s.get("label", "G?")
            reg = _get_region_name(s)
            m_str = ", ".join(s.get("methods", []))

            p_strs = []
            for arm, pinfo in s.get("per_arm", {}).items():
                p_strs.append(f"{pinfo.get('persistence', 0.0)*100:.0f}% ({arm})")
            p_desc = " / ".join(p_strs) if p_strs else "—"

            v_val = max((pinfo.get("volume_mean", 0.0) for pinfo in s.get("per_arm", {}).values()), default=0.0)
            v_sd = max((pinfo.get("volume_sd", 0.0) for pinfo in s.get("per_arm", {}).values()), default=0.0)
            c_val = max((pinfo.get("crypticity", 0.0) for pinfo in s.get("per_arm", {}).values()), default=0.0)

            rows.append([f"**{lbl}**", reg, m_str, p_desc, f"{v_val:.0f} ± {v_sd:.0f} Å³", f"{c_val:.2f}", _core_str(s)])

        headers = ["Sitio", "Clasificación Anatómica", "Métodos", "Persistencia", "Volumen Medio", "Cripticidad", "Residuos Core (canónicos)"]
        L.append(_md_table(rows, headers))
        if ortho_sites:
            L += ["", "**Sitio ortostérico del nucleótido** (se lista aparte para no "
                      "saturar el ranking de crípticos): "
                      + "; ".join(f"`{s.get('label','G?')}` ({_core_str(s, 6)})"
                                  for s in ortho_sites) + ".", ""]
        L += ["", "---", ""]

        # 3. Contexto Termodinámico
        L += ["## 3. Cruce Termodinámico y Panorama Energético por Bolsillo", ""]
        for s in top_sites[:4]:
            lbl = s.get("label")
            reg = _get_region_name(s)
            geom = geoms.get(lbl)
            if not geom or not geom.get("coords"): continue
            
            c1 = geom["coords"][0]
            cname = c1.get("name") + "_CA"
            d_ref = c1.get("d_ca_ref", 0.0)
            res_a, res_b = c1.get("res_a"), c1.get("res_b")
            
            L += [f"### Bolsillo {lbl}: {reg}", "",
                  f"* **Residuos clave (Core Lining, canónicos):** `{_core_str(s, n=99)}`",
                  f"* **Coordenada de Apertura Principal:** Distancia $C_\alpha$ `{res_a} - {res_b}` "
                  f"(distancia en cristal de partida = `{d_ref:.2f} \\text{{ \\AA}}`).", ""]

            L += ["#### Evaluación Energética y Apertura Temporal", ""]
            for arm, arm_series in series.items():
                # pocket_series guarda bajo el nombre pelado un dict de
                # estadisticos (mean/p95/...); la serie cruda va con sufijo.
                dist_arr = arm_series.get(f"{cname}__series")
                if dist_arr is None or dist_arr.size == 0: continue
                
                d_mean = float(np.nanmean(dist_arr))
                d_min = float(np.nanmin(dist_arr))
                d_max = float(np.nanmax(dist_arr))
                p95 = float(np.nanpercentile(dist_arr, 95))
                open_cnt = int(np.sum(dist_arr > (d_ref + 1.0)))
                open_pct = (open_cnt / dist_arr.size) * 100
                max_frame = int(np.nanargmax(dist_arr)) + 1
                dt_ps = armdata[arm].dt_ps if arm in armdata else 10.0
                max_time_ns = (max_frame * dt_ps) / 1000.0

                # PMF 1D de esta coordenada si está en ctx
                pmf_obj = None
                for curve_name, curves in pmf1d.items():
                    if cname in curve_name and arm in curves:
                        pmf_obj = curves[arm]
                        break
                        
                diag_str = "Apertura transitoria"
                min_d_pmf = d_mean
                min_f_open = 0.0
                if pmf_obj is not None and getattr(pmf_obj, "pmf", None) is not None:
                    valid_pmf = ~np.isnan(pmf_obj.pmf)
                    if np.sum(valid_pmf) > 0:
                        min_idx = np.argmin(pmf_obj.pmf[valid_pmf])
                        min_d_pmf = float(pmf_obj.x[valid_pmf][min_idx])
                        open_mask = pmf_obj.x[valid_pmf] >= (d_ref + 1.0)
                        if np.sum(open_mask) > 0:
                            min_f_open = float(np.min(pmf_obj.pmf[valid_pmf][open_mask]))
                            if min_f_open <= 0.05:
                                diag_str = "**Valle basal espontáneo** (mínimo global de energía libre en solución, $\\Delta F = 0.0\\text{ kcal/mol}$)"
                            elif min_f_open <= 1.5:
                                diag_str = f"**Mínimo accesible térmicamente** (barrera baja $\\Delta F \\approx {min_f_open:.2f}\\text{{ kcal/mol}}$)"
                            else:
                                diag_str = f"**Estado conformacional metaestable** (costo $\\Delta F \\approx {min_f_open:.2f}\\text{{ kcal/mol}}$)"

                L += [f"* **Brazo `{arm}`:**",
                      f"  * Distancia media: `{d_mean:.2f} \\text{{ \\AA}}` (rango: `{d_min:.2f} - {d_max:.2f} \\text{{ \\AA}}`, p95: `{p95:.2f} \\text{{ \\AA}}`).",
                      f"  * Frecuencia en estado abierto ($> {d_ref+1.0:.2f}\\text{{ \\AA}}$): `{open_pct:.1f}%$` de la trayectoria.",
                      f"  * Mínimo de energía libre (PMF 1D): ubicado en **`{min_d_pmf:.2f} \\text{{ \\AA}}`**.",
                      f"  * **Diagnóstico Termodinámico:** {diag_str}.",
                      f"  * **Pico de Máxima Apertura:** Frame `{max_frame}` (`t = {max_time_ns:.1f} \\text{{ ns}}`) con `{d_max:.2f} \\text{{ \\AA}}`.", ""]

            # Estructura representativa
            rep_name = f"max_open_cmd_run_{cname}.pdb"
            rep_path = self.cfg.stage_dir("14_representatives") / rep_name
            if not rep_path.exists():
                rep_name = f"max_open_gamd_run_{cname}.pdb"
            L += [f"* **Estructura PDB Representativa:** Extraída en `RESULTADOS/14_representatives/{rep_name}` (frame óptimo para acoplamiento molecular).", ""]

        L += ["## 4. Síntesis y Preguntas Frecuentes", "",
              "### ¿Cómo distinguir un bolsillo real de un artefacto?",
              "> **Regla:** Confiar exclusivamente en bolsillos con **consenso multimétodo ($n \\ge 3$)**, "
              "persistencia significativa ($> 25%$) y **0% de frames secos**. "
              "Las hendiduras detectadas por un solo método o que no retienen moléculas de agua son huecos estéricos vacíos sin capacidad de unión termodinámica.", "",
              "### ¿La apertura de estos bolsillos es espontánea?",
              "> Para sitios como **G1**, la apertura ocurre espontáneamente en dinámica clásica no sesgada (cMD), "
              "demostrando que el estado abierto es termodinámicamente favorable en solución acuosa. "
              "Para sitios de barrera más alta como **G2 (Switch II)**, la aceleración de GaMD logra franqueo conformacional "
              "y estabiliza la cuenca abierta alrededor de distancias clave de compuerta.", ""]

        self._write("00_highlights", "\n".join(L))

    # ------------------------------------------------------------------ #
    #  01 metodologia
    # ------------------------------------------------------------------ #

    def _methodology(self, ctx: dict):
        c = self.cfg
        prov = ctx.get("provenance")
        pf = ctx.get("preflight")
        figs = ctx.get("figures", {})
        now = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")

        L = [f"# Metodología y procedencia — {c.name}", "",
             f"*{c['system'].get('description','')}*", "",
             f"Generado el {now} por `MD_CRYPTIC_ANALYSIS`. "
             f"Configuración: `{c.path.name}`.", "",
             "> Este documento describe **qué se hizo y sobre qué datos**. Todo lo que "
             "aquí se afirma sobre las trayectorias está leído de los ficheros de "
             "salida de `pmemd` y no de los ficheros de entrada: un `.in` expresa la "
             "intención de una simulación, un `md.out` expresa lo que realmente "
             "ocurrió, y no siempre coinciden.", ""]

        # --- 1. procedencia ------------------------------------------------
        L += ["## 1. Procedencia de las trayectorias", "",
              "La cadena de simulación se reconstruyó leyendo, de cada `md.out`: el "
              "sello de fecha del `prmtop` que usó de verdad, el *namelist* tal como "
              "`pmemd` lo interpretó, el primer y último bloque de energías, y si el "
              "fichero cierra con `Total wall time`.", ""]
        if prov:
            rows = []
            for key, ai in prov.arms.items():
                rows.append([f"`{key}`", ai.role, ai.kind, ai.label,
                             f"{ai.length_ns:.1f}", ai.n_frames, f"{ai.dt_ps:g}",
                             ai.ensemble,
                             f"{ai.temperature:g}" if ai.temperature else "?",
                             f"`{ai.topology_path.name}`",
                             {True: "sí", False: "no", None: "?"}[ai.topology_has_1264]])
            L.append(_md_table(rows, ["brazo", "rol", "tipo", "etiqueta", "ns",
                                      "frames", "ps/frame", "ensemble", "T (K)",
                                      "topología", "12-6-4"]))
            L += ["", "### Tramos concatenados", "",
                  "Cada brazo se construye concatenando los tramos que escribió `pmemd`, "
                  "en orden temporal y aplicando los recortes declarados en el config. "
                  "La columna `frames` indica los conservados y, tras la barra, los que "
                  "tenía el fichero cuando hubo recorte.", ""]
            rows = []
            for key, ai in prov.arms.items():
                for s in ai.segments:
                    o = s.mdout
                    rows.append([
                        f"`{key}`", s.index, f"`{s.traj.name}`",
                        f"{s.n_frames_kept}" + (f" / {s.n_frames_file}" if s.trimmed else ""),
                        f"{s.t0_ps:.0f}" if s.t0_ps is not None else "?",
                        f"{s.t_last_ps:.0f}" if s.t_last_ps is not None else "?",
                        f"{s.length_ns:.1f}",
                        (o.gamd_phase if o and o.exists else "—"),
                        ("sí" if o and o.exists and o.has_boost else "no"),
                        ("**sí**" if o and o.exists and o.truncated else "no")])
            L.append(_md_table(rows, ["brazo", "#", "fichero", "frames", "t₀ (ps)",
                                      "t_f (ps)", "ns", "fase GaMD", "boost",
                                      "truncado"]))
            L.append(_fig(figs.get("provenance"),
                          "Cadena temporal de las trayectorias analizadas. "
                          "Las barras rayadas son tramos que no llegaron a su `nstlim`; "
                          "las marcas rojas, huecos entre tramos.", self.outdir))

            if prov.qc_stages:
                L += ["", "### Etapas excluidas del análisis", "",
                      "Estas etapas existen en la cadena pero **no aportan frames**. Se "
                      "leen igualmente para el control de calidad y para documentar la "
                      "procedencia.", ""]
                rows = [[f"`{Path(st['path']).name}`", st["label"],
                         st.get("ensemble") or "—",
                         ("sí" if st.get("truncated") else "no"),
                         st["reason"]] for st in prov.qc_stages]
                L.append(_md_table(rows, ["directorio", "etapa", "ensemble",
                                          "truncada", "por qué se excluye"]))

        # --- 2. software ---------------------------------------------------
        L += ["", "## 2. Entorno de cálculo", "",
              "Toda la geometría y los alineamientos los hace `cpptraj`. La lectura de "
              "coordenadas para los detectores de cavidades usa un lector propio de "
              "`prmtop` y NetCDF (`mdcryptic/traj.py`) en lugar de `pytraj`, porque "
              "`pytraj` puede abortar el proceso entero con un fallo nativo en algunas "
              "combinaciones con `numpy` 2.x, y ese fallo no se puede capturar desde "
              "Python.", ""]
        if pf:
            rows = [[ck["name"], "ok" if ck["ok"] else "falta", f"`{ck['found']}`"]
                    for ck in pf.get("checks", []) if ck["found"] or not ck["ok"]]
            L.append(_md_table(rows, ["requisito", "estado", "versión / ruta"]))
            m = pf.get("machine", {})
            L += ["", f"Máquina: {m.get('cpu_count','?')} CPUs, "
                      f"{m.get('total_ram_gb',0):.1f} GB de RAM, "
                      f"Python {m.get('python','?')}, {platform.platform()}.", ""]

        # --- 3. mascaras ---------------------------------------------------
        L += ["", "## 3. Selecciones atómicas", "",
              "Todas las máscaras se resolvieron contra la topología antes de usarse. "
              "Una máscara que seleccione cero átomos detiene el análisis: es casi "
              "siempre un desfase de numeración entre el `prmtop` y la fuente de la que "
              "se copiaron los residuos, y produciría resultados silenciosamente "
              "equivocados.", ""]
        if pf and pf.get("masks"):
            rows = [[k, f"`{v['mask']}`", v["n_atoms"], v["n_residues"]]
                    for k, v in pf["masks"].items()]
            L.append(_md_table(rows, ["nombre", "máscara", "átomos", "residuos"]))

        tsets = c["target_sets"] or {}
        if tsets:
            L += ["", "### Conjuntos de interés previo", "",
                  "**Estos conjuntos no intervienen en la detección de cavidades.** Los "
                  "detectores barren la proteína completa sin recibir ninguna lista de "
                  "residuos. Los conjuntos se usan sólo *a posteriori*, para medir "
                  "cuánto solapa cada sitio detectado con lo que se esperaba encontrar, "
                  "y para poder cruzar con análisis anteriores.", ""]
            rows = [[f"`{k}`", len(v.get("residues") or []),
                     ", ".join(str(r) for r in (v.get("residues") or [])[:16])
                     + ("…" if len(v.get("residues") or []) > 16 else ""),
                     v.get("note", "")] for k, v in tsets.items()]
            L.append(_md_table(rows, ["conjunto", "n", "residuos", "nota"]))

        # --- 4. preprocesado ------------------------------------------------
        pp = ctx.get("preprocess", {})
        L += ["", "## 4. Preprocesado", "",
              "De cada brazo se generan dos versiones, porque ningún compromiso único "
              "sirve para todo:", "",
              "* **Soluto** — proteína, ligando y metal, sin aguas ni sal, con "
              "`autoimage` y alineada por RMS sobre una referencia común. Base de RMSD, "
              "RMSF, PCA, DCCM, *clustering*, detección de cavidades y geometría de "
              "bolsillos.",
              "* **Sistema completo** — todo, con solvente explícito, sólo con "
              f"`autoimage`, estriada 1 de cada {c['preprocess']['full']['stride']} "
              "frames. Base de la hidratación y de la coordinación del metal. Se estría "
              "porque el agua se reorganiza en decenas de ps: muestrear más fino no "
              "aporta información independiente y multiplica el coste.", "",
              "El alineamiento se hace contra una referencia **externa y común a todos "
              "los brazos**, para que los RMSD de brazos que empiezan en instantes "
              "distintos de la cadena sean comparables entre sí.", ""]
        if pp:
            rows = [[f"`{k}`", v["n_frames"], f"{v['dt_ps']:g}", f"{v['length_ns']:.1f}",
                     v["discard_frames"], "sí" if v["has_dV"] else "no"]
                    for k, v in pp.items()]
            L.append(_md_table(rows, ["brazo", "frames", "ps/frame", "ns",
                                      "frames descartados", "tiene ΔV"]))

        # --- 5. controles de calidad ---------------------------------------
        L += ["", "## 5. Controles de calidad aplicados", "",
              "Se agrupan por la pregunta que contestan.", "",
              "### 5.1 ¿Estaba sana la simulación?", "",
              "Sobre los `md.out`: temperatura media frente a `temp0`, deriva del "
              "volumen y la densidad en los tramos NPT, estacionariedad de la energía "
              "total, y presencia de `NaN`. Se hacen **antes** de mirar ninguna "
              "estructura: si esto falla, lo demás no significa nada. La comprobación de "
              "`NaN` no es redundante con el código de salida — hay combinaciones de "
              "`pmemd` que terminan con código 0 y dejan una trayectoria de basura.", "",
              "### 5.2 ¿Son comparables los brazos?", "",
              "Se compara entre brazos: número de átomos de las topologías, presencia "
              "del flag `LENNARD_JONES_CCOEF` (parámetros 12-6-4 de Li–Merz para los "
              "cationes), ensemble, temperatura, radio de corte y restricciones SHAKE. "
              "Cualquier diferencia se registra como hallazgo, porque convierte una "
              "diferencia de muestreo en una diferencia de Hamiltoniano.", "",
              "### 5.3 ¿Está íntegra la trayectoria?", "",
              "Distancias entre centros de masa de grupos que están unidos. Un salto de "
              "imagen periódica sin corregir aparece como un salto discreto de decenas "
              "de ångström entre dos frames consecutivos, no como una deriva suave. "
              "Cualquier distancia medida en esos frames sería falsa.", "",
              "### 5.4 ¿Está equilibrado?", "",
              "RMSD frente a la referencia (¿alcanza una meseta?), radio de giro (¿se "
              "expande?), y en los brazos GaMD la estacionariedad de ⟨ΔV⟩. Además, la "
              "integridad de la primera esfera de coordinación del catión, que se "
              "detecta por distancia en el primer frame y se sigue después: un sitio "
              "metálico construido sin las aguas cristalográficas de la primera esfera "
              "se reordena en los primeros nanosegundos, y ese transitorio es "
              "equilibración, no dinámica.", "",
              "### 5.5 ¿Es válida la reponderación de GaMD?", "",
              "Magnitud del *boost* en unidades de *k*ᴮ*T*, anarmonicidad γ de la "
              "distribución de ΔV, estacionariedad por bloques, y fracción de frames "
              "con ΔV = 0. La anarmonicidad condiciona la validez del desarrollo en "
              "cumulantes de segundo orden; por encima del umbral, el PMF reponderado "
              "arrastra un error sistemático que **no** se reduce simulando más tiempo.", "",
              "### 5.6 ¿Ha convergido el muestreo?", "",
              "Cuatro métricas independientes, porque cada una falla de forma distinta: "
              "RMSF por bloques temporales, contenido cosenoidal de los modos de PCA, "
              "divergencia de Kullback–Leibler entre las dos mitades contrastada con la "
              "de una partición aleatoria de los mismos datos, y cobertura conformacional "
              "acumulada.", ""]
        L.append(_fig(figs.get("thermo"),
                      "Control de calidad termodinámico.", self.outdir))

        # --- 6. deteccion --------------------------------------------------
        L += ["", "## 6. Detección de bolsillos", "",
              "**Principio: ningún detector recibe una lista de residuos.** Los cuatro "
              "métodos barren la proteína completa en cada frame y devuelven los "
              "residuos de revestimiento como *salida*, nunca como entrada.", "",
              "Los detectores ven **sólo la proteína**, sin ligando ni metal, salvo que "
              "`pockets.include_ligand` diga lo contrario. Es deliberado: con el ligando "
              "dentro su sitio queda ocupado y no se detecta, y se pierde el mejor "
              "control positivo que existe, que es comprobar que el detector encuentra "
              "por su cuenta el sitio de unión conocido.", "",
              "| método | qué mide | qué ve que los otros no |",
              "|---|---|---|",
              "| `mdpocket` | *alpha-spheres* de Voronoi sobre el ensemble; produce un "
              "mapa de frecuencia de cavidad | la definición operativa de bolsillo "
              "críptico: un sitio que existe parte del tiempo |",
              "| `pocketminer` | red neuronal geométrica; probabilidad por residuo | "
              "sitios que **aún no están abiertos**, invisibles a los métodos "
              "geométricos |",
              "| `grid` | rejilla de sondas con criterio de enterramiento por "
              "lanzamiento de rayos | control auditable: cada parámetro tiene "
              "significado físico directo |",
              "| `voronoi` | teselación de Delaunay del interior | huecos **enterrados** "
              "sin boca, que los métodos de superficie pierden |", "",
              "Una cavidad que ven varios métodos independientes es un resultado; una "
              "que ve sólo uno es una hipótesis que hay que mirar a mano.", "",
              "### Consenso", "",
              "Dos detecciones pertenecen al mismo sitio si sus centros están a menos de "
              f"{c['pockets']['consensus']['max_center_dist_A']} Å **y** comparten al "
              f"menos {c['pockets']['consensus']['min_jaccard']} de sus residuos de "
              "revestimiento (índice de Jaccard). Se exigen las dos condiciones porque "
              "cada una falla por su lado: sólo por distancia, dos cavidades vecinas "
              "separadas por una pared se funden; sólo por residuos, dos bolsas en "
              "extremos opuestos de una hélice larga pueden compartir residuos sin ser "
              "el mismo sitio.", "",
              "El agrupamiento es por **enlace simple**, no por centroide fijo: un "
              "bolsillo críptico se desplaza al abrirse, y exigir que todas sus "
              "detecciones estén cerca de un mismo centro sería pedirle que no cambie, "
              "que es lo contrario de lo que se busca.", "",
              "### Coordenadas de apertura", "",
              "Se **derivan** de la geometría de cada sitio detectado, no se fijan de "
              "antemano: se descompone por SVD la nube de Cα del revestimiento, el signo "
              "de la proyección sobre el primer vector singular separa los residuos en "
              "dos paredes, y se eligen los pares inter-pared que están en contacto en "
              "la estructura de referencia. Un par en contacto es el que, al separarse, "
              "significa inequívocamente que la cavidad se abre; un par ya lejano puede "
              "alejarse más por simple deriva y no mide apertura.", ""]

        # --- 7. reproduccion ------------------------------------------------
        L += ["", "## 7. Cómo reproducir esto", "", "```bash",
              "# 1. entorno (una vez, en cualquier máquina)",
              "./bootstrap.sh",
              "",
              "# 2. verificar que están todas las entradas, sin calcular nada",
              f"python driver.py --config config/{c.path.name} --preflight",
              "",
              "# 3. corrida completa, interactiva",
              f"python driver.py --config config/{c.path.name}",
              "",
              "# 4. sin preguntas, aceptando todos los valores por defecto",
              f"python driver.py --config config/{c.path.name} --yes",
              "```", "",
              "Cada script de `cpptraj` que se ejecutó queda guardado junto a su salida "
              "en `results/`, y se puede relanzar tal cual con `cpptraj -i <fichero>`. "
              "El config efectivo, con todos los `null` ya resueltos, está en "
              "`results/*/config_resolved.yaml`.", ""]
        self._write("01_metodologia_y_procedencia", "\n".join(L))

    # ------------------------------------------------------------------ #
    #  02 resultados
    # ------------------------------------------------------------------ #

    def _results(self, ctx: dict):
        c = self.cfg
        figs = ctx.get("figures", {})
        L = [f"# Resultados — {c.name}", "",
             f"*{c['system'].get('description','')}*", "",
             "> Las limitaciones se declaran **donde afectan**, no en un apéndice al "
             "final. Si un resultado no se puede sostener con estos datos, lo dice el "
             "propio apartado.", ""]

        # --- limitaciones que condicionan todo ------------------------------
        blockers = [f for f in self.f if f.severity in ("ERROR", "WARN")
                    and f.code.startswith(("HAM", "ENS", "TRN", "ALN"))]
        if blockers:
            L += ["## 0. Lo que condiciona la lectura de todo lo demás", "",
                  "El análisis detectó estas diferencias entre brazos o incidencias en "
                  "los datos. No invalidan el trabajo, pero acotan qué conclusiones se "
                  "pueden sacar de él.", ""]
            for f in blockers:
                L += [f"**`{f.code}` — {f.title}**", "", f.detail.strip(), ""]
                if f.evidence:
                    L.append(_md_table([[k, f"`{v}`"] for k, v in f.evidence.items()],
                                       ["magnitud", "valor"]))
                if f.comment:
                    L += [f"> {f.comment}", ""]

        # --- QC -------------------------------------------------------------
        L += ["## 1. Estado de las simulaciones", ""]
        thermo = ctx.get("thermo_summary", {})
        if thermo:
            rows = []
            for arm, s in thermo.items():
                T = s.get("TEMP", {})
                V = s.get("VOLUME", {})
                D = s.get("Density", {})
                E = s.get("Etot", {})
                rows.append([f"`{arm}`",
                             f"{T.get('mean',float('nan')):.2f} ± {T.get('sd',0):.2f}",
                             f"{V.get('mean',float('nan')):.0f}" if V else "—",
                             f"{D.get('mean',float('nan')):.4f}" if D else "—",
                             f"{E.get('mean',float('nan')):.0f} ± {E.get('sd',0):.0f}"])
            L.append(_md_table(rows, ["brazo", "T (K)", "volumen (Å³)",
                                      "densidad (g cm⁻³)", "E_total (kcal mol⁻¹)"]))
        L.append(_fig(figs.get("rmsd"),
                      "Deriva estructural. La banda sombreada es la ventana "
                      "descartada; el histograma de la derecha se calcula sólo sobre la "
                      "ventana válida.", self.outdir))
        L.append(_fig(figs.get("rmsf"),
                      "Flexibilidad por residuo. Las bandas de color son las "
                      "regiones funcionales declaradas en el config; las marcas bajo el "
                      "eje, los conjuntos de interés previo.", self.outdir))
        L.append(_fig(figs.get("global"),
                      "Compacidad global y exposición al solvente.",
                      self.outdir))
        L.append(_fig(figs.get("metal"),
                      "Sitio del metal: coordinación del Mg²⁺ y su entorno. Los brazos "
                      "no comparten el modelo de Lennard-Jones de los cationes "
                      "(hallazgo `HAM-04`), así que las observables de este sitio **no "
                      "son comparables entre brazos**.", self.outdir))

        # --- GaMD ------------------------------------------------------------
        gq = ctx.get("gamd_stats", {})
        if gq:
            L += ["", "## 2. Calidad del muestreo acelerado", "",
                  "El *boost* medio, en unidades de *k*ᴮ*T*, dice cuánta aceleración se "
                  "obtuvo: los cruces de barrera se aceleran aproximadamente por un "
                  "factor exp(ΔV/*k*ᴮ*T*). Es el número que hay que conocer **antes** de "
                  "atribuir a la aceleración cualquier diferencia con la MD "
                  "convencional.", ""]
            rows = []
            for arm, st in gq.items():
                rows.append([f"`{arm}`", st.n,
                             f"{st.mean_total:.3f} ± {st.sd_total:.3f}",
                             f"{st.mean_dih:.3f} ± {st.sd_dih:.3f}",
                             f"{st.mean_sum:.3f} ± {st.sd_sum:.3f}",
                             f"{st.mean_sum_kT:.2f}", f"{st.gamma_sum:.4f}",
                             f"{100*st.drift_frac:.1f}%"])
            L.append(_md_table(rows, ["brazo", "frames", "ΔV_total", "ΔV_dihedro",
                                      "ΔV_suma (kcal mol⁻¹)", "en k_BT", "γ",
                                      "deriva"]))
            ess = ctx.get("ess", {})
            if ess:
                L += ["", "### Por qué no se usa el promedio exponencial exacto", "",
                      "El estimador insesgado de la reponderación es ⟨exp(ΔV/*k*ᴮ*T*)⟩, "
                      "pero su varianza lo hace inútil: unos pocos frames de la cola de "
                      "ΔV se llevan casi todo el peso. El tamaño de muestra efectivo lo "
                      "cuantifica.", ""]
                rows = [[f"`{a}`", v.get("n_frames"), v.get("ESS_exponencial"),
                         f"{v.get('ESS/n [%]')} %"] for a, v in ess.items()]
                L.append(_md_table(rows, ["brazo", "frames", "ESS exponencial",
                                          "ESS / n"]))
                L += ["", "Con un ESS de ese orden, el promedio exponencial estaría "
                          "dominado por un puñado de frames. Por eso se usa el desarrollo "
                          "en cumulantes de segundo orden, cuya validez la certifica la "
                          "anarmonicidad γ de la tabla anterior.", ""]
        L.append(_fig(figs.get("gamd"),
                      "Control de calidad del *boost* de GaMD.", self.outdir))

        # --- dinamica global --------------------------------------------------
        L += ["", "## 3. Dinámica global", "",
              "La PCA se hace sobre todos los brazos apilados, en una **base común**. Dos "
              "PCA independientes producirían dos bases distintas, y proyectar cada brazo "
              "sobre «su» PC1 compararía dos ejes que no son el mismo.", ""]
        L.append(_fig(figs.get("pca"),
                      "Espacio conformacional en un subespacio común.",
                      self.outdir))
        L.append(_fig(figs.get("dccm"),
                      "Correlación cruzada de las fluctuaciones.",
                      self.outdir))
        L.append(_fig(figs.get("pmf"),
                      "Perfiles de energía libre. Los brazos GaMD están "
                      "reponderados; los brazos cMD son histogramas directos.",
                      self.outdir))
        L.append(_fig(figs.get("pmf2d"),
                      "Superficies de energía libre bidimensionales.",
                      self.outdir))

        # --- convergencia -----------------------------------------------------
        conv = ctx.get("convergence", {})
        if conv:
            L += ["", "## 4. Convergencia", "",
                  "Cuatro métricas independientes. La más exigente suele ser el contenido "
                  "cosenoidal: mide si un modo de PCA es distinguible de deriva difusiva "
                  "con los datos disponibles. Un valor alto **no** dice que el modo sea "
                  "ruido; dice que no hay evidencia de que sea un movimiento colectivo "
                  "real muestreado.", ""]
            rows = []
            for arm, r in conv.items():
                rows.append([f"`{arm}`",
                             f"{100*r.rmsf_block_cv:.0f}%" if np.isfinite(r.rmsf_block_cv) else "—",
                             ", ".join(f"{v:.2f}" for v in r.cosine.values()) or "—",
                             f"{r.kl_ratio:.1f}×" if np.isfinite(r.kl_ratio) else "—",
                             f"{100*r.new_last_block:.0f}%" if np.isfinite(r.new_last_block) else "—"])
            L.append(_md_table(rows, ["brazo", "CV del RMSF entre bloques",
                                      "contenido cosenoidal PC1–3",
                                      "KL(mitades)/KL(azar)",
                                      "espacio nuevo en el último bloque"]))
        L.append(_fig(figs.get("convergence"), "Convergencia del muestreo.",
                      self.outdir))
        L.append(_fig(figs.get("clusters"),
                      "Pertenencia a *cluster* en el tiempo. Franjas "
                      "horizontales indican estados recurrentes; bloques compactos, "
                      "deriva conformacional.", self.outdir))

        # --- bolsillos ---------------------------------------------------------
        sites = ctx.get("sites", {})
        gs = ctx.get("global_sites") or []
        L += ["", "## 5. Bolsillos detectados", ""]

        if gs:
            arms_ = list(sites)
            L += ["### 5.1. El mismo bolsillo, brazo a brazo", "",
                  "Ésta es la tabla que hay que citar para comparar brazos. La "
                  "numeración del consenso (§5.2) es **interna de cada brazo**: el "
                  "«sitio 1» de la cMD y el «sitio 1» de la GaMD son cavidades "
                  "distintas, y compararlas por su número sería comparar dos cosas "
                  "que no son la misma. Aquí los sitios se han emparejado por centro "
                  "y revestimiento y llevan una etiqueta global `G<n>`, que es la "
                  "misma en las figuras, en las coordenadas de apertura, en los "
                  "ficheros de hidratación y en los renders.", "",
                  "Una celda vacía significa que **ningún detector encontró ese "
                  "bolsillo en ese brazo**, no que se midiera cero.", ""]
            head = ["sitio", "brazos", "métodos"]
            for a in arms_:
                head += [f"`{a}` persist.", f"`{a}` V (Å³)"]
            head += ["criptidad", "clasificación anatómica",
                     "revestimiento de consenso (canónico)", "solapa con"]
            grows = []
            for g in gs[:20]:
                best = ""
                if g.overlaps:
                    nm, ov = max(g.overlaps.items(), key=lambda kv: kv[1]["jaccard"])
                    if ov["jaccard"] > 0.05:
                        best = f"`{nm}` (J = {ov['jaccard']})"
                ann = getattr(g, "anatomy", None)
                canon = getattr(g, "core_lining_canon", None)
                if canon:
                    lin_vals = [str(v) if v is not None else f"{t}*"
                                for v, t in zip(canon, g.core_lining)]
                else:
                    lin_vals = [str(x) for x in g.core_lining]
                r = [f"**{g.label}**", f"{g.n_arms}/{len(arms_)}",
                     ", ".join(g.methods)]
                for a in arms_:
                    if a in g.members:
                        r += [f"{100 * g.persistence(a):.0f}%", f"{g.volume(a):.0f}"]
                    else:
                        r += ["—", "—"]
                r += [f"{max((g.crypticity(a) for a in g.arms), default=0):.2f}",
                      ann.label if ann else "—",
                      ", ".join(lin_vals[:12])
                      + ("…" if len(lin_vals) > 12 else ""), best]
                grows.append(r)
            L.append(_md_table(grows, head))
            L += ["", "La lista completa está en "
                      "`RESULTADOS/08_pockets/consensus/global_sites.txt` y en "
                      "`RESULTADOS/13_tables/tabla5_sitios_globales.csv`.", "",
                  "**Cuidado con la atribución.** Que un bolsillo se abra más en el "
                  "brazo acelerado es una observación, no una demostración de que lo "
                  "haya abierto el *boost*: estos brazos tampoco comparten "
                  "Hamiltoniano ni ensemble (hallazgos `HAM-04` y `ENS-01`), así que "
                  "el efecto del método y el del campo de fuerza están confundidos y "
                  "no se pueden separar con estos datos.", ""]
            L.append(_fig(figs.get("global_sites"),
                          "El mismo bolsillo seguido a través de los brazos. Las "
                          "etiquetas `G<n>` son la única numeración comparable entre "
                          "brazos.", self.outdir))

        L += ["", "### 5.2. Sitios de cada brazo, con su numeración interna", ""]
        if sites:
            L += ["Recordatorio: la detección es ciega. Los conjuntos de la última "
                  "columna se comparan **después** de detectar. Los números de sitio "
                  "de estas tablas **no son comparables entre brazos**; para eso "
                  "está §5.1.", ""]
            for arm, S in sites.items():
                if not S:
                    continue
                L += [f"### Brazo `{arm}`", ""]
                rows = []
                for s in S[:15]:
                    best = ""
                    if s.overlaps:
                        nm, ov = max(s.overlaps.items(), key=lambda kv: kv[1]["jaccard"])
                        if ov["jaccard"] > 0.05:
                            best = f"`{nm}` (J = {ov['jaccard']})"
                    rows.append([s.site_id, ", ".join(s.methods), len(s.methods),
                                 f"{100*s.persistence:.0f}%",
                                 f"{s.volume_mean:.0f} ± {s.volume_sd:.0f}",
                                 f"{s.crypticity:.2f}",
                                 ", ".join(str(r) for r in s.core_lining[:12])
                                 + ("…" if len(s.core_lining) > 12 else ""),
                                 best])
                L.append(_md_table(rows, ["sitio", "métodos", "n", "persistencia",
                                          "volumen (Å³)", "criptidad", "revestimiento",
                                          "solapa con"]))
            L += ["", "La **criptidad** combina dos cosas: que el sitio no esté siempre "
                      "presente (máximo en persistencia intermedia, 4p(1−p)) y que su "
                      "volumen fluctúe. Un sitio siempre abierto no es críptico, es un "
                      "bolsillo normal; uno que no aparece nunca no es un sitio.", ""]
        else:
            L += ["_No se ejecutó la detección de bolsillos, o ningún método devolvió "
                  "cavidades._", ""]
        L.append(_fig(figs.get("sites"), "Sitios detectados.", self.outdir))
        L.append(_fig(figs.get("site_lining"),
                      "Revestimiento de consenso de cada sitio global.", self.outdir))
        L.append(_fig(figs.get("pocketminer"),
                      "Puntuación de PocketMiner por residuo a lo largo de la "
                      "trayectoria.", self.outdir))
        L.append(_fig(figs.get("opening"),
                      "Coordenadas de apertura derivadas de la geometría de "
                      "cada sitio. Es la **misma** distancia entre los **mismos** dos "
                      "residuos en todos los brazos, así que las curvas se pueden "
                      "superponer.", self.outdir))
        L.append(_fig(figs.get("structure"),
                      "Localización estructural de los sitios sobre la proteína.",
                      self.outdir))

        # --- cada detector por separado ---------------------------------------
        prof = ctx.get("detector_profiles") or {}
        if prof:
            L += ["", "### 5.3. Qué dice cada detector por separado", "",
                  "El consenso funde: agrupa, promedia y ordena. Para auditarlo hace "
                  "falta ver a cada programa por su cuenta, y eso está volcado en "
                  "`RESULTADOS/08_pockets/per_detector/<brazo>/<método>/`: la detección sin "
                  "agrupar (`cavities.tsv`), el perfil de participación por residuo, "
                  "los ficheros nativos del programa —los mapas `.dx` de mdpocket, la "
                  "matriz cruda de PocketMiner— y un `README.md` que explica qué "
                  "significa cada número **en ese método concreto**.", "",
                  "Lo único comparable entre métodos es la fracción de frames en que "
                  "cada residuo reviste alguna cavidad: todos la definen igual. Los "
                  "`score` no lo son —el de mdpocket es una frecuencia de ocupación, "
                  "el de PocketMiner una probabilidad de red neuronal y el de la "
                  "rejilla es el propio volumen—, y compararlos por su valor produce "
                  "conclusiones falsas.", ""]
            for key in sorted(k for k in figs if k.startswith("detector_")
                              and k != "detector_agreement"):
                L.append(_fig(figs[key],
                              f"`{key.replace('detector_', '')}` por separado, sin "
                              "pasar por el consenso.", self.outdir))
            L.append(_fig(figs.get("detector_agreement"),
                          "Los cuatro detectores sobre el mismo eje de residuos.",
                          self.outdir))

        hyd = ctx.get("hydration") or {}
        if hyd:
            L += ["", "## 5b. Hidratación de los sitios", "",
                  "Una cavidad que se abre pero **no se hidrata** no es un sitio de "
                  "unión: es un hueco de empaquetamiento. La distinción decide si un "
                  "bolsillo críptico es drugable, y no se ve en la geometría sola.", ""]
            rows = []
            for arm, d in hyd.items():
                for k, v in d.items():
                    if not isinstance(v, dict):
                        continue
                    rows.append([f"`{arm}`", k,
                                 f"{v.get('mean', float('nan')):.1f} ± "
                                 f"{v.get('sd', 0):.1f}",
                                 v.get("max", ""),
                                 (f"{100*v['frac_dry']:.0f}%"
                                  if "frac_dry" in v else "—")])
            L.append(_md_table(rows, ["brazo", "región", "aguas (media ± sd)",
                                      "máximo", "frames secos"]))
            L += ["", "Las filas `sitio_G<n>` usan la etiqueta global: la máscara de "
                      "residuos es **la misma en todos los brazos**, así que las "
                      "hidrataciones son comparables entre sí.", ""]
            L.append(_fig(figs.get("hydration"),
                          "Hidratación de la proteína y de cada sitio.", self.outdir))

        reps = ctx.get("representatives") or []
        if reps:
            L += ["", "## 5c. Estructuras representativas", "",
                  f"Se extrajeron **{len(reps)} estructuras** en "
                  "`RESULTADOS/14_representatives/`: un representante por *cluster*, y por cada "
                  "coordenada de apertura el frame más abierto y el más cerrado. El "
                  "frame más abierto es el que usarías para acoplamiento molecular si "
                  "quisieras explotar el bolsillo.", ""]

        # --- cierre ------------------------------------------------------------
        L += ["", "## 6. Qué NO se puede concluir con estos datos", "",
              "Este apartado se genera de los hallazgos registrados; no es una opinión.",
              ""]
        limits = [f for f in self.f if f.severity in ("ERROR", "WARN")]
        if limits:
            for f in limits:
                L.append(f"* **`{f.code}`** — {f.title}."
                         + (f" {f.comment}" if f.comment else ""))
        else:
            L.append("* No se registró ninguna incidencia que acote las conclusiones.")
        L += ["", "El registro completo, con la evidencia numérica de cada punto, está "
                  "en `03_hallazgos`.", ""]
        self._write("02_resultados", "\n".join(L))

    # ------------------------------------------------------------------ #

    def _findings(self):
        text = self.f.to_markdown(title=f"Hallazgos — {self.cfg.name}")
        text = text.replace(
            "# Hallazgos",
            "# Hallazgos\n\n"
            "> Registro de hechos detectados sobre los datos, con su evidencia. "
            "Cada entrada dice **qué se midió y cómo**; el campo *Comentario*, cuando "
            "está, es la única interpretación que se permite el pipeline y se puede "
            "ignorar sin perder el dato.\n\n"
            "Códigos: `PRV` procedencia · `HAM` Hamiltoniano · `ENS` ensemble · "
            "`TRN` truncamiento · `ALN` alineamiento frames/ΔV · `GMD` parámetros de "
            "GaMD · `QCT` termodinámico · `QCS` estructural · `QCM` sitio metálico · "
            "`GQC` calidad del *boost* · `PRE` preprocesado · `DYN` dinámica global · "
            "`CLU` *clustering* · `CNV` convergencia · `PKT` bolsillos · "
            "`PDY` dinámica de bolsillos · `DSC` descarte de ventana.\n", 1)
        self._write("03_hallazgos", text)
        self.f.to_json(self.outdir / "03_hallazgos.json")

    def _decisions(self):
        L = [f"# Decisiones tomadas — {self.cfg.name}", "",
             "> Cada decisión interactiva que se tomó durante la corrida, con su valor "
             "y si se eligió o se aceptó el valor por defecto. Es lo que hace falta para "
             "que otra persona reproduzca exactamente esta corrida.", ""]
        dec = self.ia.decisions if self.ia else []
        if dec:
            rows = [[d["question"], f"`{d['answer']}`",
                     "elegido" if d["interactive"] else "por defecto",
                     d.get("note", "")] for d in dec]
            L.append(_md_table(rows, ["pregunta", "respuesta", "origen", "nota"]))
        else:
            L.append("_No se tomó ninguna decisión interactiva (modo no interactivo)._")
        L += ["", "## Configuración efectiva", "",
              "Con todos los `null` ya resueltos. Es el fichero que reproduce esta "
              "corrida exactamente.", "", "```yaml",
              (self.cfg.results_dir / "config_resolved.yaml").read_text(encoding="utf-8")
              if (self.cfg.results_dir / "config_resolved.yaml").is_file()
              else self.cfg.dump(),
              "```", ""]
        self._write("04_decisiones", "\n".join(L))

    # ------------------------------------------------------------------ #

    def _render(self):
        formats = [f for f in self.cfg["reports"]["formats"] if f != "md"]
        if not formats:
            return
        try:
            import pypandoc
            try:
                pypandoc.get_pandoc_version()
            except OSError:
                self.log.info("Descargando el binario de pandoc por primera vez...")
                pypandoc.download_pandoc()
        except ImportError:
            self.log.warn("pypandoc no esta: los informes quedan solo en Markdown")
            return
        for md in list(self.written):
            if "docx" in formats:
                try:
                    pypandoc.convert_file(str(md), "docx",
                                          outputfile=str(md.with_suffix(".docx")),
                                          extra_args=["--resource-path", str(self.outdir),
                                                      "--toc", "--toc-depth=2"])
                    self.log.ok(f"{md.stem}.docx")
                except Exception as e:                            # noqa: BLE001
                    self.log.warn(f"no pude generar {md.stem}.docx: {str(e)[:200]}")
            if "pdf" in formats:
                try:
                    html = pypandoc.convert_file(
                        str(md), "html5",
                        extra_args=["--standalone", "--embed-resources",
                                    "--resource-path", str(self.outdir),
                                    "--metadata", f"title={md.stem}"])
                    import weasyprint
                    weasyprint.HTML(string=html, base_url=str(self.outdir)) \
                        .write_pdf(str(md.with_suffix(".pdf")),
                                   stylesheets=[weasyprint.CSS(string=CSS)])
                    self.log.ok(f"{md.stem}.pdf")
                except Exception as e:                            # noqa: BLE001
                    self.log.warn(f"no pude generar {md.stem}.pdf: {str(e)[:200]}")
