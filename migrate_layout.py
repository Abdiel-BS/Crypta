#!/usr/bin/env python3
"""
Migra resultados existentes al layout de dos cubos (RESULTADOS / CONTROL_CALIDAD).

    python migrate_layout.py                    # migra todos los sistemas en results/
    python migrate_layout.py 4OBE_WT 4L8G_G12C  # solo esos
    python migrate_layout.py --dry-run          # muestra qué haría, sin tocar nada
    python migrate_layout.py --revert 4OBE_WT   # deshace la migración de ese sistema

Qué hace, por sistema:
  1. Mueve cada carpeta de etapa numerada (01_..14_) a su cubo según
     mdcryptic/layout.py. `scratch/`, `status.json`, `config_resolved.yaml` y
     `findings.json` se quedan en la raíz del sistema.
  2. Mueve los view_*.pml/.cxc de la raíz a RESULTADOS/ (su prefijo relativo
     `14_representatives/` sigue resolviendo porque esa carpeta queda al lado).
  3. Reescribe los enlaces de imagen/texto `](NN_etapa/...)` de los .md de
     12_reports a rutas relativas al propio .md (p. ej. `../10_figures/...`).
  4. Escribe un manifiesto `migration_manifest.json` en la raíz del sistema,
     con el que `--revert` deshace movimientos y reescrituras.

Es idempotente: una etapa ya migrada se salta.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from mdcryptic.layout import STAGE_BUCKET, rel_between  # noqa: E402

MANIFEST = "migration_manifest.json"
VIEW_GLOB = ("view_highlights.pml", "view_all_pockets.pml",
             "view_highlights.cxc", "view_all_pockets.cxc")


def looks_like_system(d: Path) -> bool:
    """Un dir de sistema tiene al menos una etapa numerada (plana o en cubo)."""
    return any((d / s).is_dir() or (d / b / s).is_dir()
               for s, b in STAGE_BUCKET.items())


def rewrite_report_links(md: Path, dry: bool) -> list[list[str]]:
    """
    `](<etapa>/...)` -> ruta relativa al .md. Antes los enlaces eran relativos
    a la raíz del sistema y no resolvían al abrir el .md en un visor normal;
    esto también lo corrige. Devuelve los reemplazos hechos (para el revert).
    """
    text = md.read_text(encoding="utf-8", errors="replace")
    repl: list[list[str]] = []
    out = text
    for stage in STAGE_BUCKET:
        old = f"]({stage}/"
        new = f"]({rel_between('12_reports', stage)}/"
        if old in out:
            repl.append([old, new])
            out = out.replace(old, new)
    if repl and not dry:
        md.write_text(out, encoding="utf-8")
    return repl


def migrate(sys_dir: Path, dry: bool) -> bool:
    moves: list[list[str]] = []        # [origen, destino] relativos a sys_dir
    print(f"\n== {sys_dir.name} ==")

    for stage, bucket in STAGE_BUCKET.items():
        src, dst = sys_dir / stage, sys_dir / bucket / stage
        if not src.is_dir():
            continue
        if dst.exists():
            print(f"  [SKIP] {stage}: ya existe {bucket}/{stage}")
            continue
        print(f"  {stage}  ->  {bucket}/{stage}")
        if not dry:
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(src), str(dst))
        moves.append([stage, f"{bucket}/{stage}"])

    for name in VIEW_GLOB:
        src = sys_dir / name
        dst = sys_dir / "RESULTADOS" / name
        if src.is_file() and not dst.exists():
            print(f"  {name}  ->  RESULTADOS/{name}")
            if not dry:
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(src), str(dst))
            moves.append([name, f"RESULTADOS/{name}"])

    if not moves:
        print("  nada que migrar (¿ya migrado?)")
        return False

    # enlaces de los informes, en su ubicación NUEVA
    rewrites: dict[str, list[list[str]]] = {}
    reports_dir = sys_dir / STAGE_BUCKET["12_reports"] / "12_reports"
    if dry and not reports_dir.is_dir():
        reports_dir = sys_dir / "12_reports"
    if reports_dir.is_dir():
        for md in sorted(reports_dir.glob("*.md")):
            r = rewrite_report_links(md, dry)
            if r:
                print(f"  enlaces reescritos: {md.name} ({len(r)} patrones)")
                rewrites[str(md.relative_to(sys_dir))] = r

    if not dry:
        (sys_dir / MANIFEST).write_text(json.dumps({
            "migrated_at": datetime.now().isoformat(timespec="seconds"),
            "moves": moves, "link_rewrites": rewrites,
        }, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"  manifiesto -> {MANIFEST}")
    return True


def revert(sys_dir: Path, dry: bool) -> bool:
    mf = sys_dir / MANIFEST
    if not mf.is_file():
        print(f"== {sys_dir.name} == sin {MANIFEST}: nada que revertir")
        return False
    data = json.loads(mf.read_text(encoding="utf-8"))
    print(f"\n== revert {sys_dir.name} ==")
    # primero los enlaces (los .md aún están en su sitio migrado)
    for rel, repl in (data.get("link_rewrites") or {}).items():
        md = sys_dir / rel
        if md.is_file():
            text = md.read_text(encoding="utf-8", errors="replace")
            for old, new in repl:
                text = text.replace(new, old)
            if not dry:
                md.write_text(text, encoding="utf-8")
            print(f"  enlaces restaurados: {md.name}")
    for src_rel, dst_rel in reversed(data.get("moves") or []):
        src, dst = sys_dir / dst_rel, sys_dir / src_rel
        if not src.exists():
            print(f"  [SKIP] no existe {dst_rel}")
            continue
        print(f"  {dst_rel}  ->  {src_rel}")
        if not dry:
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(src), str(dst))
    if not dry:
        for b in ("RESULTADOS", "CONTROL_CALIDAD"):
            d = sys_dir / b
            if d.is_dir() and not any(d.iterdir()):
                d.rmdir()
        mf.unlink()
    return True


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("systems", nargs="*", help="sistemas concretos (por defecto, todos)")
    ap.add_argument("--results", default=str(HERE / "results"),
                    help="carpeta results/ (default: la del proyecto)")
    ap.add_argument("--dry-run", action="store_true", help="no tocar nada")
    ap.add_argument("--revert", action="store_true", help="deshacer la migración")
    args = ap.parse_args()

    base = Path(args.results)
    if args.systems:
        dirs = [base / s for s in args.systems]
    else:
        dirs = [d for d in sorted(base.iterdir())
                if d.is_dir() and (looks_like_system(d) or (d / MANIFEST).is_file())]
    if not dirs:
        print(f"no hay sistemas que procesar en {base}")
        return 1
    n = 0
    for d in dirs:
        if not d.is_dir():
            print(f"[AVISO] no existe {d}")
            continue
        n += (revert(d, args.dry_run) if args.revert else migrate(d, args.dry_run))
    print(f"\n{'(dry-run) ' if args.dry_run else ''}{n} sistema(s) procesado(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
