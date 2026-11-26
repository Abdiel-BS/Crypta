"""
Generacion de scripts interactivos de visualizacion para PyMOL (.pml) y ChimeraX (.cxc).

Produce scripts de alta fidelidad para inspeccionar las cavidades detectadas:
  - Estructuras alineadas (Referencia cristalina + Maxima Apertura cMD + Maxima Apertura GaMD).
  - Residuos core del bolsillo en sticks con color distintivo por sitio.
  - Superficie continua del bolsillo agregando contexto de secuencia (+-2 residuos contiguos).
  - Codigo de color estandarizado de superficies:
      * Gris (#A0A0A0 / gray70) : Cristal de Referencia (_surf_ref)
      * Azul (#1F77B4 / marine) : Max Open cMD (_surf_cmd)
      * Naranja (#FF7F0E / tv_orange) : Max Open GaMD (_surf_gamd)
  - Jerarquia plana de 1er nivel en PyMOL (grupos directos G1, G2...).
  - Comandos interactivos de inspeccion (view_G1_ref, view_G1_cmd, view_G1_gamd, view_G1_comp).
"""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

from .layout import locate_stage, stage_dir
from .pockets.anatomy import select_highlights

PYMOL_POCKET_COLORS = [
    "tv_orange",    # G1
    "marine",       # G2
    "forest",       # G3
    "warmpink",     # G4
    "deepteal",     # G5
    "yelloworange", # G6
    "cyan",         # G7
    "olive",        # G8
    "violet",       # G9
    "salmon",       # G10
    "limon",        # G11
    "slate",        # G12
]

CHIMERAX_POCKET_COLORS = [
    "#FF7F0E",      # G1: Bright Orange
    "#1F77B4",      # G2: Royal Sky Blue
    "#2CA02C",      # G3: Forest Emerald
    "#D62728",      # G4: Warm Crimson
    "#9467BD",      # G5: Purple Amethyst
    "#E377C2",      # G6: Gold / Rose
    "#17BECF",      # G7: Cyan
    "#BCBD22",      # G8: Chartreuse Olive
    "#8C564B",      # G9: Bronze Brown
    "#7F7F7F",      # G10: Medium Slate
    "#AEC7E8",      # G11: Soft Blue
    "#FFBB78",      # G12: Soft Orange
]


def get_region_name(site: Any) -> str:
    """Clasificacion anatomica difusa del sitio; heuristica solo como fallback."""
    if isinstance(site, dict):
        ann = site.get("anatomy") or {}
        if ann.get("classification"):
            parts = [ann["classification"]]
            if ann.get("match_secundario") and "+" not in ann["classification"]:
                parts.append(f"2º: {ann['match_secundario']}")
            return "; ".join(parts)
        lining = site.get("core_lining", [])
    elif hasattr(site, "core_lining"):
        lining = site.core_lining
    else:
        lining = site

    lining_set = set(lining)
    if {73, 74, 75, 76, 77, 78}.intersection(lining_set):
        return "Switch II / Helice a3"
    elif {22, 23, 26, 149, 152, 153}.intersection(lining_set):
        return "Bucle 2 / Helice a5"
    elif {108, 109, 110, 137, 138, 139}.intersection(lining_set):
        return "Surco a4 / a5"
    elif {131, 134, 135, 138, 139}.intersection(lining_set):
        return "Helice a4"
    elif {10, 12, 13, 14, 15, 16, 17, 18}.intersection(lining_set):
        return "P-loop / Sitio Activo"
    elif {30, 31, 32, 33, 34, 35, 36, 37, 38}.intersection(lining_set):
        return "Switch I"
    return "Region globular"


def inverse_canon_ranges(sys_dir: Path, pockets_dir: Path | None = None) -> dict[str, Any] | None:
    """
    Traduce rangos canonicos a numeracion de TOPOLOGIA usando canonical_map.json.
    Las selecciones de PyMOL/ChimeraX actuan sobre los PDB, que llevan la
    numeracion de topologia: aqui el mapa se usa en sentido inverso.
    """
    p_dir = pockets_dir or locate_stage(sys_dir, "08_pockets")
    cmap_path = p_dir / "consensus" / "canonical_map.json"
    if not cmap_path.exists():
        cmap_path = locate_stage(sys_dir, "08_pockets") / "consensus" / "canonical_map.json"
    if not cmap_path.exists():
        return None
    try:
        data = json.loads(cmap_path.read_text(encoding="utf-8"))
        inv = {int(c): int(t) for t, c in (data.get("mapping") or {}).items()}
    except Exception:
        return None
    if not inv:
        return None

    def rng(a: int, b: int) -> str:
        resids = sorted(inv[c] for c in range(a, b + 1) if c in inv)
        return f"{resids[0]}-{resids[-1]}" if resids else f"{a}-{b}"

    out: dict[str, Any] = {"p_loop": rng(10, 17), "sw1": rng(30, 40), "sw2": rng(58, 72)}
    mm = data.get("mismatches") or []
    if mm:
        m = mm[0]
        out["mut_res"] = int(m["resid_top"])
        out["mut_name"] = f"{m.get('aa_canon','')}{m.get('resid_canon','')}{m.get('aa_top','')}"
    return out


def detect_anatomy(sys_dir: Path, rep_dir: Path | None = None, pockets_dir: Path | None = None) -> dict[str, Any]:
    """Numeracion real y residuo mutado: mapa canonico si existe; si no, inspeccion de reference.pdb."""
    r_dir = rep_dir or locate_stage(sys_dir, "14_representatives")
    ref_pdb = r_dir / "reference.pdb"
    canon = inverse_canon_ranges(sys_dir, pockets_dir)
    has_tag = False
    mut_res = 12
    mut_name = "GLY"
    max_res = 168

    if ref_pdb.exists():
        with open(ref_pdb) as f:
            for line in f:
                if line.startswith("ATOM") and line[12:16].strip() == "CA":
                    rnum = int(line[22:26].strip())
                    rname = line[17:20].strip()
                    if rnum > max_res:
                        max_res = rnum
                    if rnum == 1 and rname == "GLY":
                        has_tag = True
                    if rnum in (12, 13, 14) and rname != "GLY":
                        mut_res = rnum
                        mut_name = rname

    if not has_tag:
        p_loop = "10-17"
        sw1 = "30-40"
        sw2 = "58-72"
        if sys_dir.name == "4OBE_WT":
            mut_res = 12
            mut_name = "GLY (WT)"
    else:
        p_loop = "11-18"
        sw1 = "31-41"
        sw2 = "59-73"
        if sys_dir.name == "4QL3_G12R":
            mut_res = 13
            mut_name = "ARG 13 (G12R)"
        elif sys_dir.name == "4TQA_G13D":
            mut_res = 14
            mut_name = "ASP 14 (G13D)"

    out: dict[str, Any] = {
        "p_loop": p_loop,
        "sw1": sw1,
        "sw2": sw2,
        "mut_res": mut_res,
        "mut_name": mut_name,
        "max_res": max_res,
    }
    if canon:
        out.update(canon)
    return out


def get_context_ranges(residues: list[int], window: int = 2, max_res: int = 169) -> tuple[str, str]:
    """
    Expande los residuos core agregando +-window residuos contiguos en la secuencia.
    Devuelve strings formateados para PyMOL (con +) y ChimeraX (con ,).
    """
    expanded = sorted(set(r + d for r in residues for d in range(-window, window + 1) if 1 <= r + d <= max_res))
    ranges: list[list[int]] = []
    for r in expanded:
        if not ranges or r > ranges[-1][1] + 1:
            ranges.append([r, r])
        else:
            ranges[-1][1] = r
    pymol_str = "+".join(f"{s}-{e}" if s != e else str(s) for s, e in ranges)
    chimerax_str = ",".join(f"{s}-{e}" if s != e else str(s) for s, e in ranges)
    return pymol_str, chimerax_str


def build_pymol_script(
    sys_name: str,
    sys_dir: Path,
    rep_dir: Path,
    target_sites: list[dict[str, Any]],
    is_highlights: bool = True,
    rel_prefix: str = "",
) -> str:
    anat = detect_anatomy(sys_dir, rep_dir=rep_dir)
    max_res = anat.get("max_res", 169)

    open_dict: dict[str, dict[str, tuple[str, str]]] = {}
    open_pdbs_list: list[tuple[str, str]] = []

    for s in target_sites:
        lbl = s.get("label", "")
        open_dict[lbl] = {}
        for m in sorted(rep_dir.glob(f"max_open_*_{lbl}_*.pdb")):
            is_cmd = "cmd" in m.name.lower()
            is_gamd = "gamd" in m.name.lower()
            if is_cmd and "cmd" not in open_dict[lbl]:
                obj_name = f"open_cmd_{lbl}"
                open_dict[lbl]["cmd"] = (obj_name, m.name)
                open_pdbs_list.append((obj_name, m.name))
            elif is_gamd and "gamd" not in open_dict[lbl]:
                obj_name = f"open_gamd_{lbl}"
                open_dict[lbl]["gamd"] = (obj_name, m.name)
                open_pdbs_list.append((obj_name, m.name))

    title_suffix = "Highlights" if is_highlights else "Todos los Bolsillos"

    lines = [
        "# ==============================================================================",
        f"# PyMOL Script: {title_suffix} con Superficies y Contexto Visual (KRAS {sys_name})",
        "# Generado por MD_CRYPTIC_ANALYSIS",
        "# ==============================================================================",
        "#",
        "# SUPERFICIES DE BOLSILLO (+-2 residuos contiguos de contexto para formar el valle):",
        "#   - Gris (gray70)     : Estructura de Referencia / Cristal (_surf_ref)",
        "#   - Azul (marine)     : Estado de Maxima Amplitud cMD (_surf_cmd)",
        "#   - Naranja (tv_orange): Estado de Maxima Amplitud GaMD (_surf_gamd)",
        "# ==============================================================================",
        "",
        "reinitialize",
        "bg_color white",
        "set ray_shadows, 0",
        "set depth_cue, 1",
        "set cartoon_fancy_helices, 1",
        "set cartoon_highlight_color, grey90",
        "set stick_radius, 0.22",
        "set sphere_scale, 0.40",
        "",
        "# --- 1. Cargar Estructura de Referencia ---",
        "python",
        "import os",
        "from pymol import cmd",
        "ref_candidates = [",
        "    'reference.pdb',",
        "    '14_representatives/reference.pdb',",
        "    'RESULTADOS/14_representatives/reference.pdb',",
        f"    '{rep_dir / 'reference.pdb'}'",
        "]",
        "for p in ref_candidates:",
        "    if os.path.exists(p):",
        "        cmd.load(p, 'reference')",
        "        break",
        "python end",
        "",
        "# --- 2. Cargar Conformaciones de Maxima Apertura ---",
        "python",
        "import os",
        "from pymol import cmd",
        f"open_list = {open_pdbs_list}",
        "for obj_name, fname in open_list:",
        f"    for base in ['.', '14_representatives', 'RESULTADOS/14_representatives', '{rep_dir}']:",
        "        fpath = os.path.join(base, fname)",
        "        if os.path.exists(fpath):",
        "            cmd.load(fpath, obj_name)",
        "            cmd.align(obj_name, 'reference')",
        "            cmd.disable(obj_name)  # Ocultas inicialmente para no saturar",
        "            break",
        "python end",
        "",
        "# --- 3. Estilo Base para Todas las Estructuras ---",
        "show cartoon, all",
        "color gray85, all",
        "",
        "# Anatomia KRAS (Switches y P-loop)",
        f"select P_loop, resi {anat['p_loop']}",
        f"select Switch_I, resi {anat['sw1']}",
        f"select Switch_II, resi {anat['sw2']}",
        f"select Mutated_Residue, resi {anat['mut_res']}",
        "",
        "color sand, P_loop",
        "color salmon, Switch_I",
        "color slate, Switch_II",
        "show sticks, Mutated_Residue",
        "color tv_red, Mutated_Residue",
        "",
        "# Ligando y Cofactor",
        "select Ligand_GDP, resn GDP or resn GTP or resn GSP",
        "select Metal_Ion, resn MG or resn ZN",
        "show sticks, Ligand_GDP and not (name H*)",
        "color cyan, Ligand_GDP",
        "show spheres, Metal_Ion",
        "color magenta, Metal_Ion",
        "",
        "# --- 4. Selecciones y Superficies de Bolsillo con Contexto Continuo ---",
    ]

    aliases = []

    for i, s in enumerate(target_sites):
        lbl = s.get("label", f"G{i+1}")
        reg = get_region_name(s)
        core_lining = s.get("core_lining", [])
        resi_str = "+".join(map(str, core_lining))
        p_context, _ = get_context_ranges(core_lining, window=2, max_res=max_res)
        color = PYMOL_POCKET_COLORS[i % len(PYMOL_POCKET_COLORS)]

        lines.append("")
        lines.append(f"# ==================== {lbl}: {reg} ====================")
        sel_lining = f"{lbl}_lining"
        sel_context = f"{lbl}_context"

        # Residuos Core en sticks
        lines.append(f"select {sel_lining}, resi {resi_str}")
        lines.append(f"color {color}, {sel_lining}")
        lines.append(f"show sticks, {sel_lining} and not (name c,n,o,H*)")

        # Residuos de contexto continuo (+-2 residuos para dar cuerpo a la cavidad)
        lines.append(f"select {sel_context}, resi {p_context}")

        site_objects = [sel_lining, sel_context]

        # 1. Superficie en Referencia (Cristal)
        s_ref = f"{lbl}_surf_ref"
        lines.append(f"create {s_ref}, {sel_context} and reference")
        lines.append(f"show surface, {s_ref}")
        lines.append(f"color gray70, {s_ref}")
        lines.append(f"set transparency, 0.45, {s_ref}")
        lines.append(f"disable {s_ref}")
        site_objects.append(s_ref)

        # 2. Superficie en cMD Max Open (si existe)
        has_cmd = "cmd" in open_dict.get(lbl, {})
        cmd_obj = ""
        s_cmd = ""
        if has_cmd:
            cmd_obj = open_dict[lbl]["cmd"][0]
            site_objects.append(cmd_obj)
            s_cmd = f"{lbl}_surf_cmd"
            lines.append(f"create {s_cmd}, {sel_context} and {cmd_obj}")
            lines.append(f"show surface, {s_cmd}")
            lines.append(f"color marine, {s_cmd}")
            lines.append(f"set transparency, 0.45, {s_cmd}")
            lines.append(f"disable {s_cmd}")
            site_objects.append(s_cmd)

        # 3. Superficie en GaMD Max Open (si existe)
        has_gamd = "gamd" in open_dict.get(lbl, {})
        gamd_obj = ""
        s_gamd = ""
        if has_gamd:
            gamd_obj = open_dict[lbl]["gamd"][0]
            site_objects.append(gamd_obj)
            s_gamd = f"{lbl}_surf_gamd"
            lines.append(f"create {s_gamd}, {sel_context} and {gamd_obj}")
            lines.append(f"show surface, {s_gamd}")
            lines.append(f"color tv_orange, {s_gamd}")
            lines.append(f"set transparency, 0.45, {s_gamd}")
            lines.append(f"disable {s_gamd}")
            site_objects.append(s_gamd)

        # Grupo directo de primer nivel para este bolsillo
        lines.append(f"group {lbl}, {' '.join(site_objects)}")

        # Aliases para alternar estados con una sola orden
        cmd_part = f"; enable {cmd_obj}; enable {s_cmd}" if has_cmd else ""
        gamd_part = f"; enable {gamd_obj}; enable {s_gamd}" if has_gamd else ""
        comp_surfs = f"enable {s_ref}" + (f"; enable {s_cmd}" if has_cmd else "") + (f"; enable {s_gamd}" if has_gamd else "")

        aliases.append((f"view_{lbl}_ref", f"disable open_*; disable *_surf_*; enable reference; enable {s_ref}; enable {sel_lining}; zoom {sel_context}"))
        if has_cmd:
            aliases.append((f"view_{lbl}_cmd", f"disable reference; disable open_*; disable *_surf_*; enable {cmd_obj}; enable {s_cmd}; enable {sel_lining}; zoom {sel_context}"))
        if has_gamd:
            aliases.append((f"view_{lbl}_gamd", f"disable reference; disable open_*; disable *_surf_*; enable {gamd_obj}; enable {s_gamd}; enable {sel_lining}; zoom {sel_context}"))
        aliases.append((f"view_{lbl}_comp", f"disable open_*; disable *_surf_*; enable reference; {comp_surfs}; enable {sel_lining}; zoom {sel_context}"))

    lines.append("")
    lines.append("# --- 5. Agrupaciones Principales en el Panel Lateral ---")
    lines.append("# Anatomia KRAS agrupada")
    lines.append("# Cada bolsillo (G1, G2...) queda en el primer nivel de jerarquia")
    lines.append("group Anatomia_KRAS, P_loop Switch_I Switch_II Mutated_Residue Ligand_GDP Metal_Ion")

    lines.append("")
    lines.append("# --- 6. Comandos Rapidos de Inspeccion (Escribe en la linea de comandos de PyMOL) ---")
    for a_name, a_cmd in aliases:
        lines.append(f"alias {a_name}, {a_cmd}")

    lines.append("alias view_reference, disable open_*; disable *_surf_*; enable reference; zoom reference")

    lines.append("")
    lines.append("# --- 7. Vista Inicial ---")
    if target_sites:
        top_lbl = target_sites[0].get("label", "G1")
        top_s_ref = f"{top_lbl}_surf_ref"
        top_context = f"{top_lbl}_context"
        lines.append("enable reference")
        lines.append(f"enable {top_s_ref}")
        lines.append(f"zoom {top_context}")
    else:
        lines.append("enable reference")
        lines.append("zoom reference")

    lines.append("")
    lines.append("print('══════════════════════════════════════════════════════════════════')")
    lines.append(f"print(' SISTEMA {sys_name} ({title_suffix.upper()}) CARGADO EN PYMOL')")
    lines.append("print('══════════════════════════════════════════════════════════════════')")
    lines.append("print(' Codigo de colores de superficies (con contexto continuo +-2 res):')")
    lines.append("print('   - Gris    : Cristal de partida / Referencia (_surf_ref)')")
    lines.append("print('   - Azul    : Maxima apertura cMD (_surf_cmd)')")
    lines.append("print('   - Naranja : Maxima apertura GaMD (_surf_gamd)')")
    lines.append("print(' Comandos interactivos disponibles:')")
    for a_name, _ in aliases[:8]:
        lines.append(f"print('   {a_name}')")
    lines.append("print('   view_reference (vuelve a la vista cristal completo)')")
    lines.append("print('══════════════════════════════════════════════════════════════════')")

    return "\n".join(lines) + "\n"


def build_chimerax_script(
    sys_name: str,
    sys_dir: Path,
    rep_dir: Path,
    target_sites: list[dict[str, Any]],
    is_highlights: bool = True,
    rel_prefix: str = "",
) -> str:
    anat = detect_anatomy(sys_dir, rep_dir=rep_dir)
    max_res = anat.get("max_res", 169)

    open_dict: dict[str, dict[str, tuple[str, str]]] = {}
    open_pdbs_list: list[tuple[str, str]] = []
    model_counter = 2  # #1 es reference

    for s in target_sites:
        lbl = s.get("label", "")
        open_dict[lbl] = {}
        for m in sorted(rep_dir.glob(f"max_open_*_{lbl}_*.pdb")):
            is_cmd = "cmd" in m.name.lower()
            is_gamd = "gamd" in m.name.lower()
            if is_cmd and "cmd" not in open_dict[lbl]:
                open_dict[lbl]["cmd"] = (f"#{model_counter}", m.name)
                open_pdbs_list.append((f"#{model_counter}", m.name))
                model_counter += 1
            elif is_gamd and "gamd" not in open_dict[lbl]:
                open_dict[lbl]["gamd"] = (f"#{model_counter}", m.name)
                open_pdbs_list.append((f"#{model_counter}", m.name))
                model_counter += 1

    title_suffix = "Highlights" if is_highlights else "Todos los Bolsillos"
    ref_rel = "reference.pdb" if rel_prefix == "" else f"{rel_prefix}/reference.pdb"

    lines = [
        "# ==============================================================================",
        f"# ChimeraX Script: {title_suffix} con Superficies y Contexto Visual (KRAS {sys_name})",
        "# Generado por MD_CRYPTIC_ANALYSIS",
        "# ==============================================================================",
        "#",
        "# SUPERFICIES DE BOLSILLO (+-2 residuos contiguos de contexto para formar el valle):",
        "#   - Gris (#A0A0A0) : Referencia / Cristal (#1)",
        "#   - Azul (#1F77B4) : Maxima Apertura cMD",
        "#   - Naranja (#FF7F0E): Maxima Apertura GaMD",
        "# ==============================================================================",
        "",
        "# 1. Configuracion de escena",
        "set bgColor white",
        "lighting soft",
        "",
        "# 2. Cargar estructura de referencia (#1)",
        f"open {ref_rel}",
        "",
        "# 3. Cargar conformaciones de maxima amplitud (#2..)",
    ]

    for mod_id, fname in open_pdbs_list:
        pdb_path = fname if rel_prefix == "" else f"{rel_prefix}/{fname}"
        lines.append(f"open {pdb_path}")

    if open_pdbs_list:
        lines.append("")
        lines.append("# Alinear todas las conformaciones abiertas a la referencia (#1)")
        lines.append("matchmaker #2.. to #1")
        lines.append("# Ocultar inicialmente modelos abiertos para alternar con comandos o panel")
        lines.append("hide #2.. models")

    lines.extend([
        "",
        "# 4. Estilo Base para las Estructuras",
        "hide all",
        "show cartoons",
        "color all #DCDCDC",
        "",
        "# Anatomia funcional KRAS",
        f"name P_loop :{anat['p_loop']}",
        f"name Switch_I :{anat['sw1']}",
        f"name Switch_II :{anat['sw2']}",
        f"name Mutated_Residue :{anat['mut_res']}",
        "",
        "color Switch_I #E7969C",
        "color Switch_II #7B68EE",
        "color P_loop #DEB887",
        "style Mutated_Residue & #1 sticks",
        "color Mutated_Residue #DC143C",
        "",
        "# Ligando y Metal si existen",
        "name Ligand :GDP,GTP,GSP",
        "name Metal :MG,ZN",
        "style Ligand & #1 sticks",
        "color Ligand #20B2AA",
        "style Metal & #1 spheres",
        "size Metal 0.5",
        "color Metal #FF00FF",
        "",
        "# 5. Definicion de Bolsillos y Superficies con Contexto Visual",
    ])

    aliases = []

    for i, s in enumerate(target_sites):
        lbl = s.get("label", f"G{i+1}")
        reg = get_region_name(s)
        core_lining = s.get("core_lining", [])
        resi_csv = ",".join(map(str, core_lining))
        _, c_context = get_context_ranges(core_lining, window=2, max_res=max_res)
        color = CHIMERAX_POCKET_COLORS[i % len(CHIMERAX_POCKET_COLORS)]

        name_lining = f"{lbl}_lining"
        name_context = f"{lbl}_context"

        lines.append("")
        lines.append(f"# --- {lbl}: {reg} ---")
        lines.append(f"name {name_lining} :{resi_csv}")
        lines.append(f"name {name_context} :{c_context}")
        lines.append(f"color {name_lining} {color}")
        lines.append(f"style {name_lining} & #1 sidechain sticks")

        # 1. Superficie Referencia (#1) sobre el contexto continuo
        lines.append(f"surface {name_context} & #1")
        lines.append(f"color {name_context} & #1 & surface #A0A0A0")

        has_cmd = "cmd" in open_dict.get(lbl, {})
        has_gamd = "gamd" in open_dict.get(lbl, {})

        # 2. Superficie cMD Max Open
        if has_cmd:
            cmd_mod = open_dict[lbl]["cmd"][0]
            lines.append(f"surface {name_context} & {cmd_mod}")
            lines.append(f"color {name_context} & {cmd_mod} & surface #1F77B4")

        # 3. Superficie GaMD Max Open
        if has_gamd:
            gamd_mod = open_dict[lbl]["gamd"][0]
            lines.append(f"surface {name_context} & {gamd_mod}")
            lines.append(f"color {name_context} & {gamd_mod} & surface #FF7F0E")

        lines.append(f"transparency {name_context} & surface 45")
        lines.append(f"hide {name_context} & surface")  # Se activan con los aliases

        # Aliases de inspeccion en ChimeraX
        aliases.append((f"view_{lbl}_ref", f"hide models; show #1 models; hide surface; show {name_context} & #1 & surface; view {name_context}"))
        if has_cmd:
            cmd_mod = open_dict[lbl]["cmd"][0]
            aliases.append((f"view_{lbl}_cmd", f"hide models; show {cmd_mod} models; hide surface; show {name_context} & {cmd_mod} & surface; view {name_context}"))
        if has_gamd:
            gamd_mod = open_dict[lbl]["gamd"][0]
            aliases.append((f"view_{lbl}_gamd", f"hide models; show {gamd_mod} models; hide surface; show {name_context} & {gamd_mod} & surface; view {name_context}"))
        aliases.append((f"view_{lbl}_comp", f"hide models; show #1 models; hide surface; show {name_context} & surface; view {name_context}"))

    lines.append("")
    lines.append("# 6. Aliases de Inspeccion para ChimeraX")
    for a_name, a_cmd in aliases:
        lines.append(f'alias {a_name} "{a_cmd}"')
    lines.append('alias view_reference "hide models; show #1 models; hide surface; view #1"')

    lines.append("")
    lines.append("# 7. Vista Inicial")
    if target_sites:
        top_lbl = target_sites[0].get("label", "G1")
        top_ctx = f"{top_lbl}_context"
        lines.append(f"show {top_ctx} & #1 & surface")
        lines.append(f"select {top_lbl}_lining")
        lines.append(f"view {top_ctx}")
    else:
        lines.append("view #1")

    return "\n".join(lines) + "\n"


def generate_system_visualization_scripts(cfg: Any, ctx: dict[str, Any] | None = None) -> list[Path]:
    """
    Genera los 4 scripts de visualizacion (.pml y .cxc) para un sistema.
    Escribe copias tanto en 14_representatives/ como en RESULTADOS/ y en la raiz del sistema
    para que se puedan ejecutar desde cualquiera de esas carpetas sin errores de ruta.
    """
    sys_name = getattr(cfg, "name", None) or cfg.results_dir.name
    sys_dir = cfg.results_dir
    rep_dir = cfg.stage_dir("14_representatives")
    rep_dir.mkdir(exist_ok=True, parents=True)
    pockets_dir = cfg.stage_dir("08_pockets")

    # Obtener global_sites (desde ctx o desde el JSON)
    all_sites = []
    if ctx and ctx.get("global_sites"):
        all_sites = [g.as_dict() if hasattr(g, "as_dict") else g for g in ctx["global_sites"]]
    if not all_sites:
        gs_path = pockets_dir / "consensus" / "global_sites.json"
        if not gs_path.exists():
            gs_path = locate_stage(sys_dir, "08_pockets") / "consensus" / "global_sites.json"
        if gs_path.exists():
            try:
                all_sites = json.loads(gs_path.read_text(encoding="utf-8"))
            except Exception:
                all_sites = []

    if not all_sites:
        return []

    # Preferir bolsillos con conformaciones de apertura representativas disponibles
    import re
    available_sites = set()
    for m in rep_dir.glob("max_open_*.pdb"):
        mat = re.search(r"_(G\d+)_", m.name)
        if mat:
            available_sites.add(mat.group(1))

    hl_sites, _ = select_highlights(all_sites, max_n=5, available_sites=available_sites)
    all_consensus = [s for s in all_sites if s.get("label") in [f"G{k}" for k in range(1, 9)]]
    if not all_consensus:
        all_consensus = all_sites[:8]

    views_dir = rep_dir.parent  # En layout nuevo es RESULTADOS/
    written: list[Path] = []

    # 1. Scripts para ejecutar dentro de 14_representatives/
    p1 = rep_dir / "view_highlights.pml"
    p1.write_text(build_pymol_script(sys_name, sys_dir, rep_dir, hl_sites, is_highlights=True, rel_prefix=""), encoding="utf-8")
    written.append(p1)

    p2 = rep_dir / "view_all_pockets.pml"
    p2.write_text(build_pymol_script(sys_name, sys_dir, rep_dir, all_consensus, is_highlights=False, rel_prefix=""), encoding="utf-8")
    written.append(p2)

    c1 = rep_dir / "view_highlights.cxc"
    c1.write_text(build_chimerax_script(sys_name, sys_dir, rep_dir, hl_sites, is_highlights=True, rel_prefix=""), encoding="utf-8")
    written.append(c1)

    c2 = rep_dir / "view_all_pockets.cxc"
    c2.write_text(build_chimerax_script(sys_name, sys_dir, rep_dir, all_consensus, is_highlights=False, rel_prefix=""), encoding="utf-8")
    written.append(c2)

    # 2. Scripts para ejecutar desde views_dir (RESULTADOS/)
    if views_dir != rep_dir:
        pv1 = views_dir / "view_highlights.pml"
        pv1.write_text(build_pymol_script(sys_name, sys_dir, rep_dir, hl_sites, is_highlights=True, rel_prefix="14_representatives"), encoding="utf-8")
        written.append(pv1)

        pv2 = views_dir / "view_all_pockets.pml"
        pv2.write_text(build_pymol_script(sys_name, sys_dir, rep_dir, all_consensus, is_highlights=False, rel_prefix="14_representatives"), encoding="utf-8")
        written.append(pv2)

        cv1 = views_dir / "view_highlights.cxc"
        cv1.write_text(build_chimerax_script(sys_name, sys_dir, rep_dir, hl_sites, is_highlights=True, rel_prefix="14_representatives"), encoding="utf-8")
        written.append(cv1)

        cv2 = views_dir / "view_all_pockets.cxc"
        cv2.write_text(build_chimerax_script(sys_name, sys_dir, rep_dir, all_consensus, is_highlights=False, rel_prefix="14_representatives"), encoding="utf-8")
        written.append(cv2)

    # 3. Scripts para ejecutar desde la raiz del sistema (results/<sys>/)
    if sys_dir != views_dir and sys_dir != rep_dir:
        root_prefix = f"{views_dir.name}/14_representatives" if views_dir.name != sys_dir.name else "14_representatives"
        pr1 = sys_dir / "view_highlights.pml"
        pr1.write_text(build_pymol_script(sys_name, sys_dir, rep_dir, hl_sites, is_highlights=True, rel_prefix=root_prefix), encoding="utf-8")
        written.append(pr1)

        pr2 = sys_dir / "view_all_pockets.pml"
        pr2.write_text(build_pymol_script(sys_name, sys_dir, rep_dir, all_consensus, is_highlights=False, rel_prefix=root_prefix), encoding="utf-8")
        written.append(pr2)

        cr1 = sys_dir / "view_highlights.cxc"
        cr1.write_text(build_chimerax_script(sys_name, sys_dir, rep_dir, hl_sites, is_highlights=True, rel_prefix=root_prefix), encoding="utf-8")
        written.append(cr1)

        cr2 = sys_dir / "view_all_pockets.cxc"
        cr2.write_text(build_chimerax_script(sys_name, sys_dir, rep_dir, all_consensus, is_highlights=False, rel_prefix=root_prefix), encoding="utf-8")
        written.append(cr2)

    return written
