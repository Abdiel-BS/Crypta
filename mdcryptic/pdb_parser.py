import re
from pathlib import Path
from typing import Dict, List, Any

# Aminoácidos estándar (Amber suele usar variaciones como CYX, HIE, etc.)
STD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "GLY", "HIS", "ILE", 
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "CYX", "HID", "HIE", "HIP", "ASH", "GLH", "LYN", "ACE", "NME"
}

# Metales comunes en bolsillos funcionales
METALS = {"MG", "ZN", "CA", "MN", "FE", "CU", "NI", "CO"}

# Iones de solvatación y agua (serán ignorados por Cryptic)
SOLVENT = {"WAT", "HOH", "NA", "CL", "K", "F", "BR", "NA+", "CL-", "K+", "IOD", "CS", "RB"}

def parse_pdb_for_masks(pdb_path: Path) -> Dict[str, Any]:
    """
    Lee un PDB, agrupa los residuos contiguos y clasifica en Proteína, Ligando, Metal, y Solventes (ignorados).
    Retorna un diccionario con máscaras y descripciones para la UI.
    """
    residues = {} # res_num -> res_name
    
    with open(pdb_path, "r") as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                res_name = line[17:20].strip().upper()
                try:
                    res_num = int(line[22:26].strip())
                    if res_num not in residues:
                        residues[res_num] = res_name
                except ValueError:
                    pass
                    
    # Clasificar residuos
    protein_nums = []
    ligands = {}  # name -> list of nums
    metals = {}   # name -> list of nums
    ignored = {}  # name -> count
    
    for num in sorted(residues.keys()):
        name = residues[num]
        
        if name in STD_AA:
            protein_nums.append(num)
        elif name in SOLVENT:
            ignored[name] = ignored.get(name, 0) + 1
        elif name in METALS:
            metals[name] = metals.get(name, []) + [num]
        else:
            ligands[name] = ligands.get(name, []) + [num]
            
    result = {
        "protein": None,
        "ligand": None,
        "metal": None,
        "ignored": ignored
    }
    
    # Procesar Proteína
    if protein_nums:
        start = protein_nums[0]
        end = protein_nums[-1]
        start_name = residues[start]
        end_name = residues[end]
        count = len(protein_nums)
        mask = f":{start}-{end}" if start != end else f":{start}"
        desc = f"{start}-{end} ({start_name}-...-{end_name})"
        result["protein"] = {"mask": mask, "desc": desc, "count": count}
        
    # Procesar Ligandos (Agrupamos todos en una máscara separados por comas)
    if ligands:
        lig_mask_parts = []
        desc_parts = []
        count = 0
        for name, nums in ligands.items():
            str_nums = ",".join(map(str, nums))
            lig_mask_parts.append(f":{str_nums}")
            desc_parts.append(f"{str_nums} ({name})")
            count += len(nums)
        result["ligand"] = {
            "mask": ",".join(lig_mask_parts).replace(":,", ","), # fix if any
            "desc": " | ".join(desc_parts),
            "count": count
        }
        
    # Procesar Metales
    if metals:
        met_mask_parts = []
        desc_parts = []
        count = 0
        for name, nums in metals.items():
            str_nums = ",".join(map(str, nums))
            met_mask_parts.append(f":{str_nums}")
            desc_parts.append(f"{str_nums} ({name})")
            count += len(nums)
        result["metal"] = {
            "mask": ",".join(met_mask_parts).replace(":,", ","),
            "desc": " | ".join(desc_parts),
            "count": count
        }
        
    return result
