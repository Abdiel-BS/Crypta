from pathlib import Path
from mdcryptic.pdb_parser import parse_pdb_for_masks

def test_parse_pdb_for_masks(tmp_path):
    pdb = tmp_path / "test.pdb"
    content = """ATOM      1  N   MET     1       0.000   0.000   0.000
ATOM      2  CA  MET     1       0.000   0.000   0.000
ATOM      3  N   ALA     2       0.000   0.000   0.000
HETATM    4  MG  MG    170       0.000   0.000   0.000
HETATM    5  P   GDP   171       0.000   0.000   0.000
HETATM    6  O   WAT   172       0.000   0.000   0.000
HETATM    7  Na  NA+   173       0.000   0.000   0.000
"""
    pdb.write_text(content)
    
    parsed = parse_pdb_for_masks(pdb)
    
    assert parsed["protein"]["mask"] == ":1-2"
    assert parsed["protein"]["count"] == 2
    assert "MET-...-ALA" in parsed["protein"]["desc"]
    
    assert parsed["metal"]["mask"] == ":170"
    assert "MG" in parsed["metal"]["desc"]
    
    assert parsed["ligand"]["mask"] == ":171"
    assert "GDP" in parsed["ligand"]["desc"]
    
    assert parsed["ignored"]["WAT"] == 1
    assert parsed["ignored"]["NA+"] == 1
