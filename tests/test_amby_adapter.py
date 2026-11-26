import pytest
import yaml
from pathlib import Path
from mdcryptic.util import Log
from mdcryptic.amby_adapter import import_from_amby, _calculate_dt_ps

def test_calculate_dt_ps():
    cfg = {"cmd": {"timestep_fs": 2.0, "ntwx": 5000}}
    assert _calculate_dt_ps(cfg, "cmd") == 10.0
    cfg = {"cmd": {"timestep_fs": 2.0}}
    assert _calculate_dt_ps(cfg, "cmd") == 10.0
    cfg = {"gamd": {"timestep_fs": 4.0, "ntwx": 10000}}
    assert _calculate_dt_ps(cfg, "gamd") == 40.0

def test_import_from_amby(tmp_path, monkeypatch):
    amby_dir = tmp_path / "amby_project"
    config_dir = amby_dir / "config"
    config_dir.mkdir(parents=True)
    
    prmtop = amby_dir / "system.prmtop"
    prmtop.touch()
    t1 = amby_dir / "md1.nc"
    t1.touch()
    
    yaml_path = config_dir / "project.yaml"
    fake_project = {
        "project": {"name": "MY_AMBY_SYS"},
        "conditions": {"temperature_K": 298.15},
        "system": {
            "prmtop": "system.prmtop",
            "cmd_trajectories": ["md1.nc"]
        },
        "cmd": {
            "timestep_fs": 2.0,
            "ntwx": 2500
        }
    }
    with open(yaml_path, "w") as f:
        yaml.dump(fake_project, f)
        
    log = Log(tmp_path / "test.log")
    
    monkeypatch.setattr("mdcryptic.amby_adapter.which", lambda x: "/fake/cpptraj")
    
    def mock_merge(segments, t, out_path, l):
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.touch()
        
    monkeypatch.setattr("mdcryptic.amby_adapter.merge_trajectories", mock_merge)
    
    from mdcryptic.interactive import Interaction
    class MockIA(Interaction):
        def __init__(self, responses):
            super().__init__(assume_yes=False)
            self.responses = responses
            self.idx = 0
        def ask_str(self, *a, **kw):
            ans = self.responses[self.idx]
            self.idx += 1
            return ans
        def ask_path(self, *a, **kw):
            ans = self.responses[self.idx]
            self.idx += 1
            return ans
        def banner(self, *a, **kw): pass

    ia = MockIA(["", ":1-168", ":169"]) # pdb_path, protein, ligand
    cfg = import_from_amby(amby_dir, ia, log)
    
    assert cfg["system"]["name"] == "MY_AMBY_SYS"
    assert cfg["system"]["temperature"] == 298.15
    assert cfg["arms"]["cmd_run"]["dt_ps"] == 5.0
    assert len(cfg["arms"]["cmd_run"]["segments"]) == 1
    assert "md1.nc" in cfg["arms"]["cmd_run"]["segments"][0]["traj"]
    assert cfg["masks"]["protein"] == ":1-168"
    assert cfg["masks"]["ligand"] == ":169"
    
def test_import_from_amby_missing_dir(tmp_path, monkeypatch):
    log = Log(tmp_path / "test.log")
    
    from mdcryptic.interactive import Interaction
    ia = Interaction(assume_yes=True)
    
    import mdcryptic.amby_adapter
    monkeypatch.setattr("mdcryptic.amby_adapter.which", lambda x: "/fake/cpptraj")
    
    with pytest.raises(SystemExit):
        import_from_amby(tmp_path / "nonexistent", ia, log)
