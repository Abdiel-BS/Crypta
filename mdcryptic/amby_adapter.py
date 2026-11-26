"""
Adaptador para importar proyectos desde el driver Amby de forma automatizada.
"""
from __future__ import annotations

import yaml
from pathlib import Path
from typing import Dict, Any

from mdcryptic.util import Cpptraj, Log, ToolError, which
from mdcryptic.interactive import Interaction


def merge_trajectories(segments: list, top_path: Path, merged_path: Path, log: Log):
    """
    Ensambla varios fragmentos .nc en una sola trayectoria con cpptraj.

    El guion queda escrito junto a la salida (`<nombre>.cpptraj`) y se puede
    relanzar a mano tal cual, como todos los cpptraj del proyecto.
    """
    merged_path = Path(merged_path)
    log.info(f"Ensamblando {len(segments)} segmentos en {merged_path}...")
    lines = [f"parm {top_path}"]
    lines += [f"trajin {s}" for s in segments]
    lines += [f"trajout {merged_path}", "run"]
    cp = Cpptraj(log=log)
    cp.run_script("\n".join(lines) + "\n", merged_path.parent, merged_path.stem)
    if not merged_path.is_file():
        raise ToolError(["cpptraj"], 1, "", f"cpptraj no produjo {merged_path}")
    log.ok(f"Trayectoria guardada exitosamente en: {merged_path}")


def _calculate_dt_ps(config_data: dict, kind: str) -> float:
    """Calcula el tiempo entre frames guardados en picosegundos."""
    try:
        block = config_data.get(kind, {})
        timestep_fs = float(block.get("timestep_fs", 2.0))
        ntwx = int(block.get("ntwx", 5000))
        return (timestep_fs * ntwx) / 1000.0
    except (TypeError, ValueError):
        return 10.0  # default seguro si hay algo mal formateado


def import_from_amby(amby_dir: Path, ia: Interaction, log: Log) -> dict:
    """
    Lee un proyecto de Amby y construye la configuración de Cryptic.
    Realiza el rearmado de las trayectorias silenciosamente.
    """
    if not which("cpptraj"):
        log.err("cpptraj no está en el PATH. Activa tu entorno de AmberTools antes de usar el importador.")
        raise SystemExit(1)
        
    amby_dir = amby_dir.resolve()
    yaml_path = amby_dir / "config" / "project.yaml"
    
    if not yaml_path.exists():
        log.err(f"No parece ser un proyecto Amby. No se encontró: {yaml_path}")
        raise SystemExit(1)
        
    with open(yaml_path, "r") as f:
        try:
            adata = yaml.safe_load(f)
        except yaml.YAMLError as e:
            log.err(f"Error parseando el project.yaml de Amby: {e}")
            raise SystemExit(1)
            
    # 1. Datos Generales
    name = adata.get("project", {}).get("name", "AMBY_SYSTEM")
    temp = adata.get("conditions", {}).get("temperature_K", 310.15)
    
    # 2. Topología
    rel_top = adata.get("system", {}).get("prmtop")
    if not rel_top:
        log.err("El project.yaml de Amby no define system.prmtop")
        raise SystemExit(1)
        
    top_path = amby_dir / rel_top
    if not top_path.exists():
        log.err(f"Topología de Amby no encontrada: {top_path}")
        raise SystemExit(1)
        
    # 3. Brazos (cMD / GaMD)
    system_data = adata.get("system", {})
    arms_config = {}
    
    # Carpeta de salida por defecto para las uniones
    out_dir = amby_dir / "08_analysis" / "cryptic" / "input_traj"
    out_dir.mkdir(parents=True, exist_ok=True)
    
    # cMD
    cmd_trajs = system_data.get("cmd_trajectories", [])
    if cmd_trajs:
        dt = _calculate_dt_ps(adata, "cmd")
        segments = [amby_dir / t for t in cmd_trajs]
        if len(segments) == 1:
            log.info(f"Importando brazo cMD (1 fragmento). Se omite el ensamblaje.")
            merged_path = segments[0]
        else:
            merged_path = out_dir / f"{name}_cmd_merged.nc"
            log.info(f"Importando brazo cMD ({len(segments)} fragmentos)...")
            merge_trajectories(segments, top_path, merged_path, log)
            
        arms_config["cmd_run"] = {
            "kind": "cmd",
            "role": "baseline",
            "topology": "main",
            "dt_ps": dt,
            "segments": [{
                "traj": str(merged_path.resolve()),
                "mdout": None,
                "gamdlog": None,
                "t0_ps": 0.0,
                "keep": "all"
            }]
        }
        
    # GaMD
    gamd_trajs = system_data.get("gamd_trajectories", [])
    if gamd_trajs:
        gamd_dt = _calculate_dt_ps(adata, "gamd")
        if gamd_dt == 10.0 and "ntwx" not in adata.get("gamd", {}):
             gamd_dt = _calculate_dt_ps(adata, "cmd")
             
        segments = [amby_dir / t for t in gamd_trajs]
        if len(segments) == 1:
            log.info(f"Importando brazo GaMD (1 fragmento). Se omite el ensamblaje.")
            merged_path = segments[0]
            candidate = segments[0].parent / "gamd.log"
            if candidate.exists():
                log.info("Auto-detectado gamd.log.")
                merged_gamdlog = str(candidate.resolve())
            else:
                gl = ia.ask_path("Ruta al archivo gamd.log (obligatorio para GaMD)", "", must_exist=True)
                merged_gamdlog = str(Path(gl).resolve()) if gl else None
        else:
            merged_path = out_dir / f"{name}_gamd_merged.nc"
            log.info(f"Importando brazo GaMD ({len(segments)} fragmentos)...")
            merge_trajectories(segments, top_path, merged_path, log)
            
            merged_gamdlog = None
            gamdlogs = []
            for seg in segments:
                candidate = seg.parent / "gamd.log"
                if candidate.exists():
                    gamdlogs.append(candidate)
            
            if len(gamdlogs) == len(segments):
                log.info(f"Auto-detectados {len(gamdlogs)} archivos gamd.log. Ensamblando...")
                merged_gamdlog = out_dir / f"{name}_gamd_merged.log"
                with open(merged_gamdlog, "w") as fout:
                    for i, lp in enumerate(gamdlogs):
                        with open(lp, "r") as fin:
                            for line in fin:
                                if line.startswith("#"):
                                    if i == 0:
                                        fout.write(line)
                                elif line.strip():
                                    fout.write(line)
                merged_gamdlog = str(Path(merged_gamdlog).resolve())
            else:
                gl = ia.ask_path("Ruta al archivo gamd.log unificado (obligatorio para GaMD)", "", must_exist=True)
                merged_gamdlog = str(Path(gl).resolve()) if gl else None
            
        arms_config["gamd_run"] = {
            "kind": "gamd",
            "role": "test",
            "topology": "main",
            "dt_ps": gamd_dt,
            "segments": [{
                "traj": str(merged_path.resolve()),
                "mdout": None,
                "gamdlog": merged_gamdlog,
                "t0_ps": 0.0,
                "keep": "all"
            }]
        }
        
    if not arms_config:
        log.err("El project.yaml no contiene cmd_trajectories ni gamd_trajectories.")
        raise SystemExit(1)
        
    # 4. Máscaras
    ia.banner("Máscaras de Análisis", "Cryptic necesita saber qué analizar.")
    
    # Auto-detect PDB in amby directory
    pdb_path = None
    possible_pdbs = [
        amby_dir / "03_tleap" / "run_001" / "system.pdb",
        amby_dir / "02_tleap" / "run_001" / "system.pdb",
        amby_dir / "00_raw" / f"{name}.pdb",
        amby_dir / "00_raw" / "system.pdb",
    ]
    for p in possible_pdbs:
        if p.exists():
            pdb_path = p
            break
            
    if not pdb_path:
        pdb_path_str = ia.ask_path("No encontré un PDB automático. ¿Tienes un archivo .pdb del sistema para auto-detectar las máscaras? (Enter para omitir)", "", must_exist=False)
        if pdb_path_str:
            pdb_path = Path(pdb_path_str)
            
    prot_mask, lig_mask = ":1-999", ""
    
    if pdb_path and pdb_path.exists():
        from mdcryptic.pdb_parser import parse_pdb_for_masks
        from rich.console import Console
        from rich.table import Table
        c = Console()
        
        c.print(f"  Analizando {pdb_path}...")
        parsed = parse_pdb_for_masks(pdb_path)
        
        t = Table(show_header=True, header_style="bold magenta")
        t.add_column("Componente")
        t.add_column("Detalles (Nombre/Residuos)")
        t.add_column("Máscara Propuesta")
        
        if parsed["protein"]:
            t.add_row("Proteína", parsed["protein"]["desc"], parsed["protein"]["mask"])
            prot_mask = parsed["protein"]["mask"]
            
        if parsed["metal"]:
            t.add_row(f"Metal(es) ({parsed['metal']['count']})", parsed["metal"]["desc"], parsed["metal"]["mask"])
            
        if parsed["ligand"]:
            t.add_row(f"Ligando(s) ({parsed['ligand']['count']})", parsed["ligand"]["desc"], parsed["ligand"]["mask"])
            lig_mask = parsed["ligand"]["mask"]
            
        if parsed["ignored"]:
            ign_str = ", ".join(f"{k} x{v}" for k, v in parsed["ignored"].items())
            t.add_row("[dim]Ignorado[/]", f"[dim]{ign_str}[/]", "[dim]N/A[/]")
            
        c.print(t)
        
        if not ia.confirm("¿Deseas usar estas máscaras auto-detectadas?", default=True):
            prot_mask = ia.ask_str("Máscara de la proteína", prot_mask)
            lig_mask = ia.ask_str("Máscara del ligando", lig_mask)
    else:
        prot_mask = ia.ask_str("Máscara de la proteína (ej. :1-168)", ":1-999")
        lig_mask = ia.ask_str("Máscara del ligando (ej. :169, o Enter para nulo)", "")
        
    cfg_dict = {
        "system": {
            "name": name,
            "description": f"Importado automáticamente desde Amby ({amby_dir.name})",
            "temperature": temp
        },
        "topologies": {
            "main": {
                "path": str(top_path),
                "note": "Topología Amby"
            }
        },
        "masks": {
            "protein": prot_mask,
            "ca": None,
            "backbone": None,
            "ligand": lig_mask if lig_mask else None,
            "metal": None,
            "solvent": ":WAT,Na+,Cl-,K+,Mg2+",
            "regions": {}
        },
        "preprocess": {
            "reference": None,
            "reference_mask": None,
            "solute": {"stride": 1},
            "full": {"stride": 10}
        },
        "target_sets": {},
        "arms": arms_config
    }
    
    return cfg_dict
