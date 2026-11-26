"""
graphify: el grafo del PROYECTO, para humanos y para agentes de IA.

El problema que resuelve
------------------------
El driver son ~30 módulos, 16 etapas de pipeline, dos cubos de salida y una
wiki. Un agente (o un humano nuevo) que necesita saber "¿dónde se calcula el
consenso de bolsillos?" o "¿qué módulo escribe 10_figures?" tenía que grepear a
ciegas. graphify construye ese mapa UNA vez por análisis estático (AST, sin
importar los módulos ni ejecutar nada) y lo deja consultable:

    python graphify.py build              # escribe PROJECT_MAP.md + project_graph.json
    python graphify.py query "consenso"   # enruta una consulta al lugar correcto
    python graphify.py query 10_figures

Nodos: módulos (con su primera línea de docstring, clases y funciones),
etapas de análisis (analyses del config), carpetas de salida (layout) y
documentación (wiki/, docs/, TUTORIAL). Aristas: importa / produce / documenta.

El JSON es para agentes; el Markdown, para humanos. Ninguno se edita a mano:
se regeneran con `build`.
"""
from __future__ import annotations

import ast
import json
import re
import sys
import unicodedata
from pathlib import Path

from .layout import STAGE_BUCKET

# etapa de análisis -> módulos que la implementan (el dispatcher vive en
# driver.py; esta tabla es la parte que el AST no puede deducir solo)
ANALYSIS_MODULES = {
    "provenance":       ["mdcryptic/provenance.py", "mdcryptic/amberout.py"],
    "thermodynamic_qc": ["mdcryptic/qc.py"],
    "structural_qc":    ["mdcryptic/qc.py"],
    "metal_site":       ["mdcryptic/qc.py"],
    "hydration":        ["mdcryptic/qc.py"],
    "gamd_qc":          ["mdcryptic/gamd.py"],
    "gamd_reweight":    ["driver.py", "mdcryptic/gamd.py"],
    "global_dynamics":  ["mdcryptic/dynamics.py"],
    "clustering":       ["mdcryptic/dynamics.py"],
    "convergence":      ["mdcryptic/convergence.py"],
    "pocket_detection": ["mdcryptic/pockets/detect.py", "mdcryptic/pockets/runner.py",
                         "mdcryptic/pockets/consensus.py", "mdcryptic/pockets/crossarm.py",
                         "mdcryptic/pockets/export.py", "mdcryptic/pockets/canonical.py",
                         "mdcryptic/pockets/anatomy.py"],
    "pocket_dynamics":  ["mdcryptic/pocket_dynamics.py"],
    "representatives":  ["mdcryptic/qc.py", "mdcryptic/render.py"],
    "figures":          ["mdcryptic/figures.py", "mdcryptic/render.py"],
    "tables":           ["driver.py"],
    "reports":          ["mdcryptic/reports.py"],
}

# sinónimos ES/EN -> términos del grafo, para que la consulta enrute bien
ALIASES = {
    "bolsillo": "pocket pockets consensus crossarm detect anatomy canonical",
    "bolsillos": "pocket pockets consensus crossarm detect anatomy canonical",
    "criptico": "pocket crypticity consensus anatomy",
    "consenso": "consensus crossarm sites jaccard",
    "canonico": "canonical alignment resid numbering",
    "numeracion": "canonical alignment resid",
    "alineamiento": "canonical alignment",
    "anatomia": "anatomy reference_pockets annotate",
    "figura": "figures render",
    "figuras": "figures render",
    "informe": "reports highlights markdown",
    "informes": "reports highlights markdown",
    "tabla": "tables tabla csv",
    "tablas": "tables tabla csv",
    "boost": "gamd reweight",
    "reponderacion": "reweight gamd pmf",
    "pmf": "reweight gamd",
    "convergencia": "convergence",
    "agrupamiento": "clustering dynamics",
    "trayectoria": "traj preprocess netcdf prmtop",
    "topologia": "traj prmtop canonical",
    "procedencia": "provenance amberout",
    "calidad": "qc quality thermodynamic structural",
    "hidratacion": "hydration qc",
    "mascaras": "masks config pdb_parser",
    "telegram": "telegram_bot interactive",
    "asistente": "builder wizard",
    "salida": "layout results resultados control_calidad",
    "carpetas": "layout results stage",
    "migracion": "migrate_layout layout",
}


def _strip_accents(s: str) -> str:
    return "".join(c for c in unicodedata.normalize("NFD", s)
                   if unicodedata.category(c) != "Mn")


def _tokens(text: str) -> set[str]:
    return set(re.findall(r"[a-z0-9_]{2,}", _strip_accents(text.lower())))


def _first_doc_line(node) -> str:
    doc = ast.get_docstring(node) or ""
    for ln in doc.splitlines():
        ln = ln.strip()
        if ln:
            return ln
    return ""


def scan_module(path: Path, root: Path) -> dict:
    """Nodo de módulo: docstring, clases, funciones e imports internos (AST)."""
    rel = str(path.relative_to(root))
    try:
        tree = ast.parse(path.read_text(encoding="utf-8", errors="replace"))
    except SyntaxError as e:
        return {"path": rel, "doc": f"(error de sintaxis: {e})",
                "classes": [], "functions": [], "imports": [], "stages_written": []}
    classes, functions, imports = [], [], []
    for n in tree.body:
        if isinstance(n, ast.ClassDef):
            classes.append({"name": n.name, "line": n.lineno,
                            "doc": _first_doc_line(n)})
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            functions.append({"name": n.name, "line": n.lineno,
                              "doc": _first_doc_line(n)})
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom) and n.module and "mdcryptic" in (n.module or ""):
            imports.append(n.module)
        elif isinstance(n, ast.ImportFrom) and n.level >= 1:
            imports.append(f".{n.module or ''}")
        elif isinstance(n, ast.Import):
            imports += [a.name for a in n.names if "mdcryptic" in a.name]
    src = path.read_text(encoding="utf-8", errors="replace")
    stages = sorted({s for s in STAGE_BUCKET
                     if f'"{s}"' in src or f"'{s}'" in src})
    return {"path": rel, "doc": _first_doc_line(tree), "classes": classes,
            "functions": functions, "imports": sorted(set(imports)),
            "stages_written": stages}


def build_graph(root: Path) -> dict:
    """Construye el grafo completo del proyecto (solo lectura)."""
    root = Path(root)
    modules = {}
    for p in sorted(root.glob("mdcryptic/**/*.py")):
        if "__pycache__" in p.parts:
            continue
        modules[str(p.relative_to(root))] = scan_module(p, root)
    for name in ("driver.py", "migrate_layout.py", "graphify.py"):
        p = root / name
        if p.is_file():
            modules[name] = scan_module(p, root)

    stages_out = {s: {"bucket": b,
                      "written_by": sorted(m for m, info in modules.items()
                                           if s in info["stages_written"])}
                  for s, b in STAGE_BUCKET.items()}

    docs = {}
    for p in sorted(root.glob("wiki/**/*.md")) + [root / "TUTORIAL.md",
                                                  root / "README.md",
                                                  root / "CHECKPOINT.md"]:
        if p.is_file():
            try:
                head = p.read_text(encoding="utf-8", errors="replace")[:400]
            except OSError:
                continue
            title = next((ln.lstrip("# ").strip() for ln in head.splitlines()
                          if ln.strip()), p.stem)
            docs[str(p.relative_to(root))] = {"title": title}

    configs = {str(p.relative_to(root)): {}
               for p in sorted(root.glob("config/**/*.yaml"))}

    return {
        "generated_by": "graphify (python graphify.py build)",
        "root": str(root),
        "analyses": {k: {"modules": v} for k, v in ANALYSIS_MODULES.items()},
        "modules": modules,
        "output_stages": stages_out,
        "configs": configs,
        "docs": docs,
    }


# ------------------------------------------------------------------------- #
#  consulta
# ------------------------------------------------------------------------- #

def query(graph: dict, text: str, max_hits: int = 8) -> list[dict]:
    """Enruta una consulta: devuelve los nodos mas relevantes, con punteros."""
    q = _tokens(text)
    for t in list(q):
        if t in ALIASES:
            q |= _tokens(ALIASES[t])

    hits = []

    def score(name: str, blob: str) -> float:
        toks = _tokens(name) | _tokens(blob)
        inter = q & toks
        if not inter:
            return 0.0
        # nombre pesa más que el texto
        return sum(3.0 if t in _tokens(name) else 1.0 for t in inter)

    for mod, info in graph["modules"].items():
        blob = " ".join([info["doc"]]
                        + [c["name"] + " " + c["doc"] for c in info["classes"]]
                        + [f["name"] for f in info["functions"]]
                        + info["stages_written"])
        sc = score(mod, blob)
        if sc > 0:
            hits.append({"kind": "modulo", "name": mod, "score": sc,
                         "doc": info["doc"],
                         "clases": [f"{c['name']} ({mod}:{c['line']})"
                                    for c in info["classes"][:6]],
                         "escribe": info["stages_written"]})
    for st, info in graph["output_stages"].items():
        sc = score(st, info["bucket"] + " " + " ".join(info["written_by"]))
        if sc > 0:
            hits.append({"kind": "salida", "name": f"{info['bucket']}/{st}",
                         "score": sc, "escrito_por": info["written_by"]})
    for an, info in graph["analyses"].items():
        sc = score(an, " ".join(info["modules"]))
        if sc > 0:
            hits.append({"kind": "analisis", "name": an, "score": sc,
                         "modulos": info["modules"]})
    for doc, info in graph["docs"].items():
        sc = score(doc, info["title"])
        if sc > 0:
            hits.append({"kind": "doc", "name": doc, "score": sc,
                         "titulo": info["title"]})
    for cfgp in graph["configs"]:
        sc = score(cfgp, "")
        if sc > 0:
            hits.append({"kind": "config", "name": cfgp, "score": sc})

    hits.sort(key=lambda h: -h["score"])
    return hits[:max_hits]


def render_markdown(graph: dict) -> str:
    L = ["# PROJECT_MAP — MD_CRYPTIC_ANALYSIS", "",
         "> Generado por `python graphify.py build`. **No editar a mano.**",
         "> Para consultas puntuales: `python graphify.py query \"<tema>\"`.", "",
         "## Etapas de análisis → módulos", "",
         "| análisis | módulos |", "|---|---|"]
    for an, mods in ANALYSIS_MODULES.items():
        L.append(f"| `{an}` | {', '.join(f'`{m}`' for m in mods)} |")
    L += ["", "## Carpetas de salida (por sistema en `results/<sys>/`)", "",
          "| carpeta | cubo | la escriben |", "|---|---|---|"]
    for st, info in graph["output_stages"].items():
        L.append(f"| `{st}` | `{info['bucket']}` | "
                 f"{', '.join(f'`{m}`' for m in info['written_by']) or '—'} |")
    L += ["", "## Módulos", ""]
    for mod, info in graph["modules"].items():
        L.append(f"### `{mod}`")
        if info["doc"]:
            L.append(f"{info['doc']}")
        if info["classes"]:
            L.append("- clases: " + ", ".join(
                f"`{c['name']}` (:{c['line']})" for c in info["classes"]))
        if info["stages_written"]:
            L.append("- escribe en: " + ", ".join(f"`{s}`"
                                                  for s in info["stages_written"]))
        L.append("")
    L += ["## Documentación", ""]
    for doc, info in graph["docs"].items():
        L.append(f"- `{doc}` — {info['title']}")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(prog="graphify",
                                 description="Mapa consultable del proyecto.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build", help="escribe PROJECT_MAP.md y project_graph.json")
    qp = sub.add_parser("query", help="enruta una consulta al lugar correcto")
    qp.add_argument("text", nargs="+")
    qp.add_argument("--json", action="store_true", help="salida JSON (para agentes)")
    args = ap.parse_args(argv)

    root = Path(__file__).resolve().parent.parent
    graph = build_graph(root)

    if args.cmd == "build":
        (root / "project_graph.json").write_text(
            json.dumps(graph, indent=1, ensure_ascii=False), encoding="utf-8")
        (root / "PROJECT_MAP.md").write_text(render_markdown(graph),
                                             encoding="utf-8")
        print(f"OK -> {root / 'PROJECT_MAP.md'}\nOK -> {root / 'project_graph.json'}")
        return 0

    hits = query(graph, " ".join(args.text))
    if args.json:
        print(json.dumps(hits, indent=1, ensure_ascii=False))
        return 0
    if not hits:
        print("sin resultados; prueba otros términos (ej. 'bolsillos', 'figuras', "
              "'reweight', '10_figures')")
        return 1
    for h in hits:
        extra = {k: v for k, v in h.items() if k not in ("kind", "name", "score")}
        print(f"[{h['kind']}] {h['name']}")
        for k, v in extra.items():
            if v:
                print(f"    {k}: {v if isinstance(v, str) else ', '.join(map(str, v))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
