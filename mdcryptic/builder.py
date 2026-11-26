import os
import glob
import re
from pathlib import Path
from mdcryptic.interactive import Interaction
from mdcryptic.util import Log
from rich.console import Console
from rich.table import Table

def get_prmtop_natom(path: Path) -> int:
    try:
        with open(path, "r") as f:
            in_pointers = False
            for line in f:
                if line.startswith("%FLAG POINTERS"):
                    in_pointers = True
                    continue
                if in_pointers and not line.startswith("%FORMAT"):
                    return int(line.split()[0])
    except Exception:
        return 0
    return 0

def get_pdb_natom(path: Path) -> int:
    c = 0
    try:
        with open(path, "r") as f:
            for line in f:
                if line.startswith("ATOM") or line.startswith("HETATM"):
                    c += 1
    except Exception:
        pass
    return c

def parse_amber_in(path: Path) -> dict:
    res = {"igamd": 0, "dt": 0.002, "ntwx": 0, "temp0": 300.0}
    try:
        text = path.read_text(errors='ignore')
        # Buscamos variables
        m_igamd = re.search(r"igamd\s*=\s*([0-9]+)", text)
        m_dt = re.search(r"dt\s*=\s*([0-9.]+)", text)
        m_ntwx = re.search(r"ntwx\s*=\s*([0-9]+)", text)
        m_temp0 = re.search(r"temp0\s*=\s*([0-9.]+)", text)
        if m_igamd: res["igamd"] = int(m_igamd.group(1))
        if m_dt: res["dt"] = float(m_dt.group(1))
        if m_ntwx: res["ntwx"] = int(m_ntwx.group(1))
        if m_temp0: res["temp0"] = float(m_temp0.group(1))
    except Exception:
        pass
    return res

def run_wizard(ia: Interaction, log: Log, out_dir: Path | None = None) -> None:
    """
    Asistente interactivo. Escribe el YAML él mismo (con ruamel, para conservar
    los comentarios de template.yaml) y devuelve None: el driver no tiene que
    volver a serializarlo.

    `out_dir` existe para los tests; por defecto escribe en config/.
    """
    from mdcryptic.pdb_parser import parse_pdb_for_masks
    from ruamel.yaml import YAML
    console = Console()
    
    ia.banner("Asistente de Configuración (Auto-Detect)", 
              "Analizaremos tus archivos para construir el YAML robusto.")
              
    name = ia.ask_str("Identificador del sistema (sin espacios)", "MI_SISTEMA")
    desc = ia.ask_str("Descripción libre", f"Sistema {name} auto-generado")
    
    # 1. Topologia
    top_path = ia.ask_path("Ruta al archivo .prmtop", "", must_exist=True)
    top_p = Path(top_path)
    prmtop_atoms = get_prmtop_natom(top_p)
    
    # 2. PDB y Mascaras
    suggested_pdb = top_p.with_suffix(".pdb") if top_p.name else Path()
    def_pdb = ""
    
    if suggested_pdb.exists():
        def_pdb = str(suggested_pdb)
    else:
        # Buscar cualquier PDB adyacente que coincida en atomos
        cand_pdbs = list(top_p.parent.glob("*.pdb"))
        for cand in cand_pdbs:
            if get_pdb_natom(cand) == prmtop_atoms:
                def_pdb = str(cand)
                console.print(f"  [green]Autodetectado PDB compatible: {cand.name}[/green]")
                break
        if not def_pdb and cand_pdbs:
            def_pdb = str(cand_pdbs[0]) # Al menos proponer uno si no hay match
            
    pdb_path = ia.ask_path("Ruta al archivo .pdb (usado para autodetectar máscaras)", def_pdb, must_exist=False)
    
    pdb_p = Path(pdb_path)
    prot_mask, lig_mask, met_mask = ":1-999", None, None
    pdb_ok = False
    
    if pdb_p.is_file():
        pdb_atoms = get_pdb_natom(pdb_p)
        if prmtop_atoms > 0 and pdb_atoms != prmtop_atoms:
            console.print(f"  [yellow]¡ATENCIÓN! El PRMTOP tiene {prmtop_atoms} átomos pero el PDB tiene {pdb_atoms}. Las máscaras podrían fallar.[/yellow]")
            if not ia.confirm("¿Usar de todos modos?", default=False):
                pdb_p = None
            else:
                pdb_ok = True
        else:
            pdb_ok = True
            
    prot_desc = lig_desc = met_desc = ""
    if pdb_ok and pdb_p:
        parsed = parse_pdb_for_masks(pdb_p)
        if parsed["protein"]: 
            prot_mask = parsed["protein"]["mask"]
            prot_desc = parsed["protein"]["desc"]
        if parsed["ligand"]: 
            lig_mask = parsed["ligand"]["mask"]
            lig_desc = parsed["ligand"]["desc"]
        if parsed["metal"]: 
            met_mask = parsed["metal"]["mask"]
            met_desc = parsed["metal"]["desc"]
    else:
        console.print("  [dim]Omitiendo detección automática de máscaras.[/dim]")
        
    # 3. Trayectorias
    ia.banner("Rutas de las Trayectorias", "Escribe rutas usando comodines (*.nc) para cargar fragmentos.")
    
    arms_detected = {} # key -> list of dict
    
    while True:
        ans = ia.ask_str("Ruta a trayectoria(s) (ej. /ruta/prod_*.nc) (Enter para terminar)", "")
        if not ans:
            if not arms_detected:
                log.err("Se necesita al menos una trayectoria.")
                continue
            break
            
        matches = sorted(glob.glob(os.path.expanduser(ans)))
        if not matches:
            console.print("  [red]No se encontró ningún archivo.[/red]")
            continue
            
        console.print(f"  Encontrados {len(matches)} archivos. Analizando encabezados...")
        
        # Agrupamos por tipo (GaMD vs cMD)
        segments = []
        is_gamd = False
        dt_ps = 10.0
        temp0 = 310.15
        
        for m in matches:
            mp = Path(m)
            seg = {"traj": str(mp.resolve()), "mdout": None, "gamdlog": None, "t0_ps": 0.0, "keep": "all"}
            
            # Buscar .in y .out adjuntos
            for ext in [".in", ".mdin"]:
                cand = mp.with_suffix(ext)
                if cand.exists():
                    p_info = parse_amber_in(cand)
                    if p_info["igamd"] > 0: is_gamd = True
                    if p_info["ntwx"] > 0: dt_ps = p_info["dt"] * p_info["ntwx"]
                    temp0 = p_info["temp0"]
                    break
                    
            for ext in [".out", ".mdout"]:
                cand = mp.with_suffix(ext)
                if cand.exists():
                    seg["mdout"] = str(cand.resolve())
                    break
                    
            # gamd.log
            cand_log = mp.parent / "gamd.log"
            if cand_log.exists():
                seg["gamdlog"] = str(cand_log.resolve())
                
            segments.append(seg)
            
        kind = "gamd" if is_gamd else "cmd"
        arm_key = f"{kind}_run"
        
        if arm_key not in arms_detected:
            arms_detected[arm_key] = {"segments": [], "dt_ps": dt_ps, "temp0": temp0, "kind": kind}
        
        arms_detected[arm_key]["segments"].extend(segments)
        # Tomamos temp0 y dt_ps del ultimo analizado
        arms_detected[arm_key]["dt_ps"] = dt_ps
        arms_detected[arm_key]["temp0"] = temp0
        
        console.print(f"  [green]Añadido brazo {arm_key} ({len(segments)} frags) - dt_ps={dt_ps}, temp0={temp0}[/green]")

    # 4. Tabla resumen
    ia.banner("Resumen de Configuración", "Verifica los parámetros extraídos")
    t = Table(show_header=True, header_style="bold magenta")
    t.add_column("Parámetro")
    t.add_column("Valor Detectado")
    
    # temp0 global prom
    sys_temp = next(iter(arms_detected.values()))["temp0"]
    
    t.add_row("Sistema", name)
    t.add_row("Temperatura", f"{sys_temp} K")
    t.add_row("Máscara Proteína", f"{prot_mask} [dim]{prot_desc}[/dim]")
    t.add_row("Máscara Ligando", f"{lig_mask} [dim]{lig_desc}[/dim]" if lig_mask else "Ninguno")
    t.add_row("Máscara Metal", f"{met_mask} [dim]{met_desc}[/dim]" if met_mask else "Ninguno")
    
    for key, arm in arms_detected.items():
        t.add_row(f"Brazo: {key}", f"{len(arm['segments'])} fragmentos detectados")
        t.add_row(f"  dt_ps", f"{arm['dt_ps']} ps")
        
    console.print(t)
    
    if not ia.confirm("¿Toda esta configuración es correcta?", default=True):
        log.err("Por favor, vuelve a correr el wizard e introduce las rutas correctamente.")
        raise SystemExit(1)
        
    # 5. Fase 2: Anatomía de la Proteína (Regiones)
    anat_dir = Path(__file__).resolve().parent.parent / "config" / "anatomies"
    anat_dir.mkdir(parents=True, exist_ok=True)
    
    opts = [
        ("saltar", "No definir regiones por ahora (las puedes editar en el YAML después)"),
        ("libreria", "Elegir una anatomía conocida guardada previamente"),
        ("manual", "Definir regiones a mano y guardarlas como una nueva familia")
    ]
    ans_anat = ia.choose("¿Deseas configurar la anatomía de la proteína (Switches, dominios)?", opts, default=0)
    
    regions_dict = {}
    
    if ans_anat == "libreria":
        libs = sorted(glob.glob(str(anat_dir / "*.yaml")))
        if not libs:
            ia.note("No hay anatomías guardadas en la librería. Pasando a modo manual.")
            ans_anat = "manual"
        else:
            lib_opts = [(Path(p).stem, f"Cargar {Path(p).name}") for p in libs]
            chosen_lib = ia.choose("Selecciona la familia de proteínas:", lib_opts, default=0)
            from ruamel.yaml import YAML
            ryaml = YAML(typ='safe')
            try:
                with open(anat_dir / f"{chosen_lib}.yaml", "r") as flib:
                    regions_dict = ryaml.load(flib) or {}
                ia.note(f"Cargadas {len(regions_dict)} regiones de la librería {chosen_lib}.")
            except Exception as e:
                log.err(f"No se pudo cargar la librería: {e}")
                ans_anat = "manual"
                
    if ans_anat == "manual":
        family = ia.ask_str("Nombre de la familia de proteínas (ej. KRAS) para guardarla en la librería", "Mi_Familia")
        console.print("  [dim]Introduce los dominios uno a uno. Deja el nombre en blanco y presiona Enter para terminar.[/dim]")
        while True:
            reg_name = ia.ask_str("Nombre de la región (ej. Switch I) [Enter vacío para terminar]", "")
            if not reg_name.strip():
                break
            reg_res = ia.ask_str(f"Rango o lista de residuos para '{reg_name}' (ej. :30-40)", "").strip()
            if reg_res:
                if reg_res[0].isdigit():
                    reg_res = ":" + reg_res
                regions_dict[reg_name.strip()] = reg_res
        
        if regions_dict and family:
            import yaml as pyyaml
            out_lib = anat_dir / f"{family}.yaml"
            with open(out_lib, "w") as flib:
                pyyaml.dump(regions_dict, flib, sort_keys=False)
            ia.note(f"Anatomía guardada en la librería como {out_lib.name} para futuros usos.")

    # 6. Generar Fat YAML
    template_path = Path(__file__).resolve().parent.parent / "config" / "template.yaml"
    if not template_path.exists():
        log.err(f"No se encontró template en {template_path}")
        raise SystemExit(1)
        
    yaml = YAML()
    yaml.preserve_quotes = True
    with open(template_path, "r") as f:
        cfg = yaml.load(f)
        
    cfg["system"]["name"] = name
    cfg["system"]["description"] = desc
    cfg["system"]["temperature"] = sys_temp
    
    # Asegurar que referencias e hiperparámetros de paquetes locales queden limpios
    if "preprocess" in cfg:
        cfg["preprocess"]["reference"] = None
    if "pockets" in cfg and "pocketminer" in cfg["pockets"]:
        cfg["pockets"]["pocketminer"]["repo"] = "external/PocketMiner"
    if "structural_qc" in cfg:
        cfg["structural_qc"]["sasa_method"] = "none" 
    
    cfg["topologies"]["main"]["path"] = str(top_p.resolve())
    
    cfg["masks"]["protein"] = prot_mask
    if True:
        cfg["masks"]["regions"] = regions_dict
    if lig_mask: cfg["masks"]["ligand"] = lig_mask
    if met_mask: 
        cfg["masks"]["metal"] = met_mask
        if "metal_site" not in cfg:
            cfg["metal_site"] = {}
        cfg["metal_site"]["run_analysis"] = True
    else:
        # Remover clave lig/metal si existen en template como nulos
        if "ligand" in cfg["masks"] and not cfg["masks"]["ligand"]:
            del cfg["masks"]["ligand"]
        if "metal" in cfg["masks"] and not cfg["masks"]["metal"]:
            del cfg["masks"]["metal"]
            
    # Llenar brazos
    cfg["arms"] = {}
    for key, arm in arms_detected.items():
        role = "test" if arm["kind"] == "gamd" else "baseline"
        cfg["arms"][key] = {
            "kind": arm["kind"],
            "role": role,
            "topology": "main",
            "dt_ps": arm["dt_ps"],
            "segments": arm["segments"]
        }
        
    cfg_dir = out_dir or Path(__file__).resolve().parent.parent / "config"
    out_yaml = Path(cfg_dir) / f"{name}.yaml"
    out_yaml.parent.mkdir(parents=True, exist_ok=True)
    with open(out_yaml, "w") as f:
        yaml.dump(cfg, f)

    log.ok(f"Archivo de configuración enriquecido generado en: {out_yaml}")
    return None

