"""
Tests del asistente de configuración (mdcryptic/builder.py).

El wizard actual no ensambla trayectorias: registra cada fragmento como un
segmento (el preprocesado concatena después). Escribe él mismo el YAML a
partir de config/template.yaml (ruamel conserva los comentarios) y devuelve
None; `out_dir` existe precisamente para que estos tests no escriban en
config/.
"""
import yaml
from pathlib import Path

from mdcryptic.builder import run_wizard, get_prmtop_natom, parse_amber_in
from mdcryptic.interactive import Interaction
from mdcryptic.util import Log


class MockInteraction(Interaction):
    def __init__(self, responses):
        super().__init__(assume_yes=False)
        self.responses = responses
        self.idx = 0

    def _get_ans(self):
        ans = self.responses[self.idx]
        self.idx += 1
        return ans

    def ask_str(self, question, default="", why=""):
        return self._get_ans()

    def ask_path(self, question, default="", must_exist=True, why=""):
        return self._get_ans()

    def confirm(self, question, default=True, why=""):
        return self._get_ans()

    def choose(self, question, options, default=0, why=""):
        return self._get_ans()

    def banner(self, title, body=""):
        pass

    def note(self, text):
        pass


def test_run_wizard_standard(tmp_path):
    log = Log(tmp_path / "test.log")

    top = tmp_path / "sys.prmtop"
    top.touch()
    seg1 = tmp_path / "prod_001.nc"
    seg1.touch()
    seg2 = tmp_path / "prod_002.nc"
    seg2.touch()

    out_dir = tmp_path / "config_out"

    # Orden de preguntas del wizard actual:
    #   nombre, descripción, ruta .prmtop, ruta .pdb (vacío = sin autodetección),
    #   glob de trayectorias, "" (fin del bucle), confirmación, anatomía.
    responses = [
        "TEST_SYS",
        "A test system",
        str(top),
        "",                              # sin PDB: máscaras por defecto
        str(tmp_path / "prod_*.nc"),
        "",                              # terminar el bucle de trayectorias
        True,                            # "¿Toda esta configuración es correcta?"
        "saltar",                        # anatomía: no definir regiones
    ]
    ia = MockInteraction(responses)

    assert run_wizard(ia, log, out_dir=out_dir) is None

    out_yaml = out_dir / "TEST_SYS.yaml"
    assert out_yaml.is_file()

    cfg = yaml.safe_load(out_yaml.read_text())
    assert cfg["system"]["name"] == "TEST_SYS"
    assert cfg["system"]["description"] == "A test system"
    assert cfg["topologies"]["main"]["path"] == str(top.resolve())
    assert "cmd_run" in cfg["arms"]
    arm = cfg["arms"]["cmd_run"]
    assert arm["kind"] == "cmd"
    assert arm["role"] == "baseline"
    # Sin .in/.out adyacentes los fragmentos quedan tal cual, sin ensamblar.
    trajs = [s["traj"] for s in arm["segments"]]
    assert trajs == [str(seg1.resolve()), str(seg2.resolve())]


def test_run_wizard_detects_gamd(tmp_path):
    log = Log(tmp_path / "test.log")

    top = tmp_path / "sys.prmtop"
    top.touch()
    seg = tmp_path / "prod_001.nc"
    seg.touch()
    # Un .in adyacente con igamd>0 debe clasificar el brazo como GaMD
    # y derivar dt_ps = dt * ntwx = 0.004 ps * 2500 = 10 ps.
    (tmp_path / "prod_001.in").write_text(
        "&cntrl\n  igamd = 3, dt = 0.004, ntwx = 2500, temp0 = 300.0\n/\n")

    out_dir = tmp_path / "config_out"
    responses = [
        "G_SYS", "gamd test", str(top), "",
        str(tmp_path / "prod_*.nc"), "",
        True, "saltar",
    ]
    run_wizard(MockInteraction(responses), log, out_dir=out_dir)

    cfg = yaml.safe_load((out_dir / "G_SYS.yaml").read_text())
    assert "gamd_run" in cfg["arms"]
    arm = cfg["arms"]["gamd_run"]
    assert arm["kind"] == "gamd"
    assert arm["role"] == "test"
    assert arm["dt_ps"] == 10.0
    assert cfg["system"]["temperature"] == 300.0


def test_parse_amber_in(tmp_path):
    f = tmp_path / "md.in"
    f.write_text("&cntrl\n igamd=11, dt=0.002, ntwx=5000, temp0=310.15\n/\n")
    res = parse_amber_in(f)
    assert res == {"igamd": 11, "dt": 0.002, "ntwx": 5000, "temp0": 310.15}


def test_get_prmtop_natom(tmp_path):
    f = tmp_path / "sys.prmtop"
    f.write_text("%FLAG POINTERS\n%FORMAT(10I8)\n    4821       0\n")
    assert get_prmtop_natom(f) == 4821
    assert get_prmtop_natom(tmp_path / "no_existe.prmtop") == 0
