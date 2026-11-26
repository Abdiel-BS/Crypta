"""
Preflight: verificar TODO antes de gastar tiempo de calculo.

El preflight esta organizado por analisis, no por tipo de recurso. La razon es
practica: cuando algo falta, lo que hace falta saber no es "falta el binario X"
sino "el analisis de cavidades no se puede hacer porque falta el binario X, y
estas son tus tres salidas". Asi que cada analisis declara sus requisitos, el
preflight los comprueba uno a uno, y cuando alguno falla se explica que analisis
queda afectado, por que ese requisito es necesario y como conseguirlo.

Al final se estima el coste (disco, RAM, tiempo de pared) y se compara con lo
que hay en la maquina y con el presupuesto de resources.max_wall_hours.
"""
from __future__ import annotations

import os
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

from .amberout import prmtop_natom
from .config import Config
from .util import (BOLD, DIM, GRN, OFF, RED, YEL, Cpptraj, Findings, Log,
                   free_disk_gb, free_ram_gb, human_bytes, human_time, para,
                   rule, table, total_ram_gb, which)

# Directorios donde buscar binarios ademas del PATH: los envs de conda del
# usuario son el caso habitual, porque fpocket y PocketMiner suelen vivir en
# envs propios para no chocar con AmberTools.
def _conda_bins() -> list[str]:
    out = []
    for base in (Path.home() / "miniconda3" / "envs",
                 Path.home() / "anaconda3" / "envs",
                 Path.home() / "mambaforge" / "envs",
                 Path.home() / "miniforge3" / "envs"):
        if base.is_dir():
            out += [str(p / "bin") for p in sorted(base.iterdir()) if (p / "bin").is_dir()]
    return out


@dataclass
class Check:
    """Un requisito comprobado."""
    name: str
    ok: bool
    found: str = ""
    detail: str = ""
    fix: str = ""
    fatal: bool = False          # si falla, no hay forma de seguir con su analisis
    blocks: list[str] = field(default_factory=list)   # analisis que dependen de el

    @property
    def mark(self) -> str:
        return f"{GRN}ok{OFF}" if self.ok else (f"{RED}FALTA{OFF}" if self.fatal
                                                else f"{YEL}aviso{OFF}")


@dataclass
class CostEstimate:
    """Estimacion de coste de una etapa."""
    stage: str
    seconds: float = 0.0
    disk_bytes: float = 0.0
    peak_ram_bytes: float = 0.0
    basis: str = ""              # de donde sale el numero, en una linea


class Preflight:
    """Comprueba requisitos y estima coste. No modifica nada."""

    def __init__(self, cfg: Config, findings: Findings, log: Log):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.checks: list[Check] = []
        self.costs: list[CostEstimate] = []
        self.tools: dict[str, str | None] = {}
        self.mask_info: dict[str, dict] = {}
        self.extra_bins = _conda_bins()
        self.cpptraj: Cpptraj | None = None

    # ------------------------------------------------------------------ #
    #  helpers
    # ------------------------------------------------------------------ #

    def _add(self, name, ok, found="", detail="", fix="", fatal=False, blocks=()):
        c = Check(name, ok, found, detail, fix, fatal, list(blocks))
        self.checks.append(c)
        return c

    def _pymod(self, mod: str) -> str | None:
        try:
            m = __import__(mod)
            return getattr(m, "__version__", "presente")
        except ImportError:
            return None

    # ------------------------------------------------------------------ #
    #  1. software
    # ------------------------------------------------------------------ #

    def check_software(self):
        # --- cpptraj: sin el no hay nada ---------------------------------
        cp = which("cpptraj", self.extra_bins)
        self.tools["cpptraj"] = cp
        if cp:
            try:
                self.cpptraj = Cpptraj(cp, self.log)
                ver = self.cpptraj.version()
            except Exception as e:                              # noqa: BLE001
                ver = f"error: {e}"
            self._add("cpptraj", True, f"{cp}  ({ver})")
        else:
            self._add(
                "cpptraj", False, fatal=True,
                blocks=["todo"],
                detail=("cpptraj lee las trayectorias, las concatena, las alinea y calcula "
                        "casi todas las observables geometricas. Sin el no hay analisis "
                        "posible."),
                fix=("activa el entorno de AmberTools antes de lanzar el driver:\n"
                     "  conda activate AmberTools25\n"
                     "o exporta su bin al PATH:\n"
                     "  export PATH=$AMBERHOME/bin:$PATH"))

        # --- modulos de python -------------------------------------------
        needed = {
            "numpy":      (["todo"], "algebra y estadistica de todo el pipeline"),
            "scipy":      (["global_dynamics", "convergence", "pocket_detection"],
                           "PCA, Voronoi, estadistica y tests"),
            "matplotlib": (["figures"], "generacion de figuras"),
            "yaml":       (["todo"], "lectura del config"),
        }
        optional = {
            "pytraj":  ([],
                        "NO se usa. El pipeline lee prmtop y NetCDF con su propio modulo "
                        "(mdcryptic.traj) porque pytraj aborta el proceso con un fallo "
                        "nativo en algunas combinaciones con numpy 2.x. Se comprueba solo "
                        "a titulo informativo"),
            "sklearn": (["clustering", "pocket_detection"],
                        "clustering de cavidades (DBSCAN) y metricas. Si falta, se usa una "
                        "implementacion propia en numpy"),
            "pandas":  (["tables"], "escritura de tablas. Si falta, se escribe CSV a mano"),
            "tqdm":    ([], "barras de progreso"),
            "pypandoc": (["reports"], "conversion de los informes a .docx"),
            "weasyprint": (["reports"], "conversion de los informes a .pdf"),
        }
        for mod, (blocks, why) in needed.items():
            v = self._pymod(mod)
            self.tools[f"py:{mod}"] = v
            if v:
                self._add(f"python: {mod}", True, v)
            else:
                self._add(f"python: {mod}", False, fatal=True, blocks=blocks,
                          detail=why,
                          fix=f"pip install {mod}   (dentro del env que ejecuta el driver)")
        for mod, (blocks, why) in optional.items():
            v = self._pymod(mod)
            self.tools[f"py:{mod}"] = v
            self._add(f"python: {mod}", bool(v), v or "", detail=why, blocks=blocks,
                      fix=f"pip install {mod}")

        # --- detectores de cavidades --------------------------------------
        methods = list(self.cfg["pockets"]["methods"])

        if "mdpocket" in methods:
            declared = self.cfg.get("pockets", "mdpocket", "binary")
            mp = str(declared) if declared and Path(declared).is_file() else \
                which("mdpocket", self.extra_bins)
            if mp:
                # absoluta SIEMPRE: los detectores corren con cwd en scratch/,
                # donde una ruta relativa del config deja de resolver
                mp = str(Path(mp).resolve())
            self.tools["mdpocket"] = mp
            self._add(
                "mdpocket (fpocket)", bool(mp), mp or "",
                blocks=["pocket_detection: mdpocket"],
                detail=("Detector de cavidades por alpha-spheres sobre la trayectoria "
                        "completa. Es el metodo de referencia para bolsillos cripticos: "
                        "barre toda la superficie sin recibir ningun residuo predefinido."),
                fix=("instalacion automatica:   ./bootstrap.sh   (crea el env 'fpocket4')\n"
                     "o a mano:                 conda create -n fpocket4 -c conda-forge fpocket\n"
                     "y luego pon la ruta en pockets.mdpocket.binary, o dejala en null "
                     "para que se busque sola en los envs de conda."))

        if "pocketminer" in methods:
            repo = self.cfg.get("pockets", "pocketminer", "repo")
            env = self.cfg.get("pockets", "pocketminer", "conda_env")
            if repo:
                # absoluta SIEMPRE (misma razon que el binario de mdpocket):
                # 'external/PocketMiner' del config solo resuelve desde la raiz
                repo = Path(repo)
                repo = str(repo if repo.is_absolute()
                           else (self.cfg.root / repo).resolve())
            repo_ok = bool(repo) and Path(repo).is_dir()
            # El repositorio util es el que trae el codigo (src/models.py,
            # src/validate_performance_on_xtals.py) y los pesos
            # (models/pocketminer.index). Un directorio de RESULTADOS de
            # PocketMiner tambien se llama a menudo "PocketMiner" y no sirve,
            # asi que se comprueban los dos por separado.
            src_ok = repo_ok and (Path(repo) / "src" / "models.py").is_file()
            model_ok = repo_ok and any(
                (Path(repo) / "models").glob("pocketminer*.index"))
            py = None
            for base in (Path.home() / "miniconda3" / "envs",
                         Path.home() / "anaconda3" / "envs"):
                cand = base / str(env) / "bin" / "python"
                if cand.is_file():
                    py = str(cand)
                    break
            self.tools["pocketminer_repo"] = str(repo) if repo_ok else None
            self.tools["pocketminer_python"] = py
            self._add(
                "PocketMiner: repositorio", repo_ok, str(repo or ""),
                blocks=["pocket_detection: pocketminer"],
                detail=("Red neuronal que puntua cada residuo por su probabilidad de "
                        "formar un bolsillo criptico. Se ejecuta sobre instantaneas de la "
                        "MD, asi que re-puntua la proteina COMPLETA en cada frame: no "
                        "hereda ningun sesgo de una prediccion previa."),
                fix=("instalacion automatica (repo + pesos + entorno):  ./bootstrap.sh\n"
                     "o a mano:\n"
                     "  git clone https://github.com/bowman-lab/ae-pocketminer external/PocketMiner\n"
                     "  (los pesos vienen dentro, en models/)\n"
                     "y apunta pockets.pocketminer.repo a esa ruta."))
            self._add(
                "PocketMiner: codigo (src/models.py)", bool(src_ok),
                str(Path(repo) / "src") if src_ok else "",
                blocks=["pocket_detection: pocketminer"],
                detail=("hace falta el codigo del repositorio, no un directorio de "
                        "resultados de una ejecucion previa"),
                fix="apunta pockets.pocketminer.repo al clon del repositorio de PocketMiner")
            ckpt = ""
            if model_ok:
                ckpt = str(sorted((Path(repo) / "models").glob("pocketminer*.index"))[0])[:-6]
            self._add(
                "PocketMiner: pesos del modelo", bool(model_ok), ckpt,
                blocks=["pocket_detection: pocketminer"],
                detail="checkpoint de TensorFlow models/pocketminer.{index,data-*}",
                fix=("los pesos vienen DENTRO del repositorio; si faltan, re-clona:\n"
                     "  git clone https://github.com/bowman-lab/ae-pocketminer external/PocketMiner\n"
                     "(ver external/README.md: la copia local esta podada, pero conserva models/)"))
            self.tools["pocketminer_ckpt"] = ckpt or None
            self._add(
                f"PocketMiner: env '{env}'", bool(py), py or "",
                blocks=["pocket_detection: pocketminer"],
                detail="necesita su propio entorno con TensorFlow, separado de AmberTools",
                fix=("instalacion automatica:  ./bootstrap.sh   (lo crea desde el yml del repo)\n"
                     f"o a mano:  conda env create -n {env} -f external/PocketMiner/environment.yml"))

            # Existir no es funcionar (la leccion de PyMOL): se arranca el
            # python del env, desde un cwd AJENO al proyecto, y se importa el
            # codigo de la red. Es lo mismo que hara el runner en scratch/, asi
            # que si esto pasa, la deteccion no puede morir por entorno o rutas.
            if py and src_ok and model_ok:
                import subprocess
                import tempfile
                pm_env = os.environ.copy()
                pm_env.pop("PYTHONPATH", None)
                pm_env.pop("PYTHONHOME", None)
                pm_env["TF_CPP_MIN_LOG_LEVEL"] = "3"
                try:
                    p = subprocess.run(
                        [py, "-c",
                         "import sys; sys.path.insert(0, sys.argv[1]); "
                         "import models, mdtraj\n"
                         # los dos layouts que entiende el runner (runner.py)
                         "try:\n"
                         "    import validate_performance_on_xtals\n"
                         "except ImportError:\n"
                         "    import xtal_predict, util\n"
                         "print('ok')",
                         str(Path(repo) / "src")],
                        capture_output=True, text=True, timeout=180,
                        cwd=tempfile.gettempdir(), env=pm_env)
                    smoke_ok = p.returncode == 0 and "ok" in p.stdout
                    smoke_msg = "" if smoke_ok else (p.stderr or p.stdout).strip()[-400:]
                except Exception as e:                           # noqa: BLE001
                    smoke_ok, smoke_msg = False, str(e)[:400]
                self._add(
                    "PocketMiner: prueba de humo (import)", smoke_ok,
                    "el env carga la red" if smoke_ok else smoke_msg,
                    blocks=["pocket_detection: pocketminer"],
                    detail=("se importo src/models.py con el python del env desde un "
                            "directorio ajeno, que es exactamente lo que hara el runner "
                            "en scratch/. Existir no es funcionar."),
                    fix=("el entorno esta roto o incompleto; recrealo:\n"
                         f"  conda env remove -n {env}\n"
                         f"  conda env create -n {env} -f external/PocketMiner/environment.yml\n"
                         "o deja que lo haga bootstrap:  ./bootstrap.sh"))

        for meth, mods in (("grid", ["numpy", "scipy"]),
                           ("voronoi", ["scipy"])):
            if meth in methods:
                missing = [m for m in mods if not self.tools.get(f"py:{m}")]
                self._add(f"detector '{meth}'", not missing,
                          "implementacion propia (sin binarios externos)",
                          blocks=[f"pocket_detection: {meth}"],
                          detail=("detector geometrico implementado en el propio paquete; "
                                  "solo necesita " + ", ".join(mods)),
                          fix="pip install " + " ".join(missing) if missing else "")

    # ------------------------------------------------------------------ #
    #  2. topologias, mascaras y referencias
    # ------------------------------------------------------------------ #

    def check_topologies(self):
        natoms = {}
        for key, path in self.cfg.topologies.items():
            if not path.is_file():
                self._add(f"topologia '{key}'", False, str(path), fatal=True,
                          blocks=["todo"],
                          detail=f"declarada en topologies.{key}.path",
                          fix="corrige la ruta en el YAML")
                continue
            n = prmtop_natom(path)
            natoms[key] = n
            self._add(f"topologia '{key}'", True,
                      f"{path.name}  ({n} atomos, {human_bytes(path.stat().st_size)})")
        uniq = set(v for v in natoms.values() if v)
        if len(uniq) > 1:
            self._add("topologias con el mismo numero de atomos", False, fatal=True,
                      blocks=["todo"],
                      detail=f"se declaran topologias de tamano distinto: {natoms}",
                      fix="usa topologias del mismo sistema, o separa los analisis")

    def check_masks(self):
        if not self.cpptraj:
            return
        top = self.cfg.topologies[self.cfg.arms[self.cfg.baseline_arm].topology]
        m = self.cfg.masks
        to_check: list[tuple[str, str]] = [
            ("masks.protein", m["protein"]),
            ("masks.ca", m["ca"]),
            ("masks.backbone", m["backbone"]),
        ]
        for opt in ("ligand", "metal"):
            if m.get(opt):
                to_check.append((f"masks.{opt}", m[opt]))
        for name, mk in (m.get("regions") or {}).items():
            to_check.append((f"masks.regions.{name}", mk))
        for name, mk in to_check:
            try:
                info = self.cpptraj.mask_info(top, mk)
            except Exception as e:                              # noqa: BLE001
                self._add(name, False, mk, detail=str(e), fatal=True, blocks=["todo"],
                          fix="revisa la sintaxis de la mascara")
                continue
            self.mask_info[name] = info
            n = info["n_atoms"]
            if n == 0:
                self._add(
                    name, False, mk, fatal=True, blocks=["todo"],
                    detail=("la mascara no selecciona ningun atomo en esta topologia. "
                            "Suele ser un desfase de numeracion (el prmtop no empieza en "
                            "el mismo residuo que la referencia cristalografica) o un "
                            "nombre de residuo que no existe."),
                    fix=(f"inspecciona la numeracion real con:\n"
                         f"  cpptraj -p {top} --resmask '*'\n"
                         f"y ajusta la mascara en el YAML"))
            else:
                self._add(name, True, f"{mk}  -> {n} atomos, {info['n_residues']} residuos")

    def check_target_sets(self):
        """Los target_sets no sesgan la deteccion, pero si estan mal numerados
        el solapamiento que se reporte a posteriori seria falso."""
        if not self.cpptraj:
            return
        top = self.cfg.topologies[self.cfg.arms[self.cfg.baseline_arm].topology]
        for name, spec in (self.cfg["target_sets"] or {}).items():
            res = spec.get("residues") or []
            if not res:
                continue
            mk = ":" + ",".join(str(r) for r in res)
            try:
                info = self.cpptraj.mask_info(top, mk)
            except Exception as e:                              # noqa: BLE001
                self._add(f"target_set '{name}'", False, mk, detail=str(e))
                continue
            got = info["n_residues"]
            ok = got == len(set(res))
            names = ", ".join(f"{n}{i}" for i, n in info["residues"][:8])
            self._add(
                f"target_set '{name}'", ok,
                f"{got}/{len(set(res))} residuos" + (f"  [{names}...]" if names else ""),
                detail=("El conjunto se resuelve contra la topologia para poder medir "
                        "despues cuanto solapa con las cavidades detectadas. NO se usa "
                        "para detectar."),
                fix=("comprueba la numeracion: si el prmtop tiene un offset respecto a la "
                     "fuente de la que copiaste los residuos, el solapamiento que se "
                     "reporte sera falso aunque la deteccion sea correcta")
                if not ok else "")

    def check_reference(self):
        ref = self.cfg.get("preprocess", "reference")
        if not ref:
            self._add("estructura de referencia", True,
                      "ninguna declarada -> se usara el primer frame del brazo baseline",
                      detail=("Todos los RMSD y el alineamiento se miden contra esta "
                              "referencia. Usar el primer frame es valido; usar el .rst de "
                              "equilibracion permite comparar brazos que empiezan en "
                              "momentos distintos contra el mismo origen."))
            return
        p = Path(ref).expanduser()
        self._add("estructura de referencia", p.is_file(), str(p),
                  detail="define el origen de todos los RMSD y el marco de alineamiento",
                  fix="corrige preprocess.reference, o ponlo en null para usar el primer frame")

    # ------------------------------------------------------------------ #
    #  3. coste
    # ------------------------------------------------------------------ #

    def estimate(self, provenance_arms: dict | None = None):
        """
        Estima disco, RAM y tiempo. Las constantes son medidas empiricas en un
        portatil de referencia; el objetivo no es precision sino orden de
        magnitud, para poder avisar antes de lanzar seis horas de calculo.
        """
        c = self.cfg
        arms = provenance_arms or {}

        n_solute_atoms = 0
        if self.cpptraj:
            top = c.topologies[c.arms[c.baseline_arm].topology]
            try:
                n_solute_atoms = self.cpptraj.mask_info(top, c.masks["solute"])["n_atoms"]
            except Exception:                                    # noqa: BLE001
                n_solute_atoms = 0
        if not n_solute_atoms:
            n_solute_atoms = self.mask_info.get("masks.protein", {}).get("n_atoms", 2000) * 1.1

        total_frames = sum(getattr(a, "n_frames", 0) or 0 for a in arms.values()) or \
            sum(sum(s.n_frames_kept or 0 for s in arm.segments) for arm in c.arms.values())
        total_frames = max(1, int(total_frames))

        # --- preprocesado ------------------------------------------------
        st_sol = max(1, int(c["preprocess"]["solute"]["stride"]))
        st_full = max(1, int(c["preprocess"]["full"]["stride"]))
        bytes_sol = total_frames / st_sol * n_solute_atoms * 3 * 4
        natom_full = self.mask_info.get("masks.protein", {}).get("n_atoms", 0)
        natom_total = prmtop_natom(c.topologies[c.arms[c.baseline_arm].topology]) or 23000
        bytes_full = total_frames / st_full * natom_total * 3 * 4
        # cpptraj procesa del orden de 1500 frames/s de sistema completo en un
        # nucleo, dominado por autoimage y por la E/S del netcdf.
        self.costs.append(CostEstimate(
            "preprocesado (soluto)", total_frames / 1200.0, bytes_sol, 400e6,
            f"{total_frames} frames, {int(n_solute_atoms)} atomos de soluto, stride {st_sol}"))
        self.costs.append(CostEstimate(
            "preprocesado (sistema completo)", total_frames / st_full / 700.0,
            bytes_full, 600e6,
            f"{total_frames // st_full} frames, {natom_total} atomos, stride {st_full}"))

        # --- QC y dinamica ------------------------------------------------
        if c.enabled("structural_qc"):
            sasa_alg = str(c.get('structural_qc', 'sasa_method', default='none')).lower()
            if sasa_alg == "none":
                self.costs.append(CostEstimate(
                    "QC estructural (RMSD/RMSF/Rg)", total_frames / 800.0, 30e6, 300e6,
                    "Sin SASA; ~800 frames/s"))
            else:
                self.costs.append(CostEstimate(
                    "QC estructural (RMSD/RMSF/Rg/SASA)", total_frames / 45.0, 30e6, 300e6,
                    f"SASA domina ({sasa_alg}); ~45 frames/s con surf, ~6 con molsurf"))
        if c.enabled("global_dynamics"):
            nca = self.mask_info.get("masks.ca", {}).get("n_atoms", 168)
            # la matriz de covarianza es 3N x 3N; la diagonalizacion es O((3N)^3)
            dim = 3 * nca
            self.costs.append(CostEstimate(
                "PCA + DCCM", total_frames / 1500.0 + (dim ** 3) / 2e9,
                20e6, dim * dim * 8 * 3,
                f"covarianza {dim}x{dim}, diagonalizacion cubica"))
        if c.enabled("clustering"):
            sieve = max(1, int(c["clustering"]["sieve"]))
            nsub = total_frames / sieve
            # el clustering jerarquico es O(n^2) en la matriz de distancias
            self.costs.append(CostEstimate(
                "clustering", (nsub ** 2) / 4e6, 50e6, (nsub ** 2) * 4,
                f"matriz de RMSD {int(nsub)}x{int(nsub)} (sieve {sieve})"))

        # --- deteccion de bolsillos: lo caro ------------------------------
        if c.enabled("pocket_detection"):
            nf = c["pockets"]["n_frames"]
            # Segundos por frame y por nucleo, medidos sobre una proteina de
            # ~170 residuos en un portatil. Escalan aproximadamente con el
            # numero de atomos, asi que se corrigen por tamano.
            per_frame = {
                "mdpocket":    0.12,   # fpocket sobre PDB, un solo hilo
                "pocketminer": 0.60,   # por lotes; domina la carga del modelo
                "grid":        2.00,   # rejilla + 26 rayos, lo mas caro
                "voronoi":     0.15,   # Delaunay, lo mas barato
            }
            size_factor = max(0.3, n_solute_atoms / 2700.0)
            nprocs = int(c["resources"]["n_procs"])
            for meth in c["pockets"]["methods"]:
                n = int(nf.get(meth, 1000))
                n_arms = len(c.arms)
                serial = per_frame[meth] * size_factor * n * n_arms
                # mdpocket es un binario de un solo hilo: se paraleliza por
                # bloques de frames. pocketminer va por lotes en GPU/CPU.
                par = nprocs if meth in ("mdpocket", "grid", "voronoi") else 1
                self.costs.append(CostEstimate(
                    f"deteccion: {meth}", serial / max(1, par),
                    n * n_arms * 2e5, 500e6,
                    f"{n} frames x {n_arms} brazos x "
                    f"{per_frame[meth] * size_factor:.2f} s/frame"
                    f"{f', {par} procesos' if par > 1 else ', un solo hilo'}"))

        if c.enabled("pocket_dynamics"):
            self.costs.append(CostEstimate(
                "dinamica de bolsillos", total_frames / 600.0, 40e6, 300e6,
                "distancias, Rg y SASA por cavidad detectada"))
        if c.enabled("gamd_reweight"):
            self.costs.append(CostEstimate(
                "reweighting GaMD", 5.0, 5e6, 200e6,
                "histogramas ponderados; el coste es despreciable"))
        if c.enabled("figures"):
            self.costs.append(CostEstimate("figuras", 90.0, 60e6, 400e6,
                                           "matplotlib, ~20 figuras a 300 dpi"))
        if c.enabled("reports"):
            self.costs.append(CostEstimate("informes", 60.0, 30e6, 300e6,
                                           "pandoc + weasyprint"))

    # ------------------------------------------------------------------ #
    #  4. presentacion
    # ------------------------------------------------------------------ #

    @property
    def fatal_failures(self) -> list[Check]:
        return [c for c in self.checks if not c.ok and c.fatal]

    @property
    def soft_failures(self) -> list[Check]:
        return [c for c in self.checks if not c.ok and not c.fatal]

    @property
    def total_seconds(self) -> float:
        return sum(c.seconds for c in self.costs)

    @property
    def total_disk(self) -> float:
        return sum(c.disk_bytes for c in self.costs)

    @property
    def peak_ram(self) -> float:
        return max((c.peak_ram_bytes for c in self.costs), default=0.0)

    def software_table(self) -> str:
        rows = [[c.name, ("ok" if c.ok else ("FALTA" if c.fatal else "aviso")), c.found]
                for c in self.checks]
        return table(rows, ["requisito", "estado", "encontrado"], align="lll")

    def cost_table(self) -> str:
        rows = []
        for c in sorted(self.costs, key=lambda x: -x.seconds):
            rows.append([c.stage, human_time(c.seconds), human_bytes(c.disk_bytes),
                         human_bytes(c.peak_ram_bytes), c.basis])
        rows.append(["TOTAL", human_time(self.total_seconds),
                     human_bytes(self.total_disk),
                     human_bytes(self.peak_ram) + " (pico)", ""])
        return table(rows, ["etapa", "tiempo", "disco", "RAM pico", "sobre que base"],
                     align="lrrrl")

    def resource_verdict(self) -> list[tuple[str, str, str]]:
        """
        Compara la estimacion con la maquina. Devuelve
        [(severidad, titulo, explicacion)].
        """
        out = []
        c = self.cfg
        budget_h = float(c["resources"]["max_wall_hours"])
        est_h = self.total_seconds / 3600.0
        if est_h > budget_h:
            out.append((
                "WARN",
                f"la estimacion ({est_h:.1f} h) supera tu presupuesto "
                f"({budget_h:.1f} h)",
                ("La etapa que domina es "
                 f"'{max(self.costs, key=lambda x: x.seconds).stage}'. "
                 "Para bajarla: reduce pockets.n_frames del metodo mas caro, "
                 "sube preprocess.full.stride, o quita metodos de deteccion. "
                 "El driver te deja hacerlo ahora mismo sin editar el YAML.")))
        else:
            out.append(("INFO", f"estimacion {est_h:.1f} h, dentro del presupuesto "
                                f"de {budget_h:.1f} h", ""))

        disk_free = free_disk_gb(c.results_dir.parent if c.results_dir.parent.exists()
                                 else Path.cwd())
        need_gb = self.total_disk / 1024 ** 3
        if need_gb > disk_free * 0.8:
            out.append((
                "WARN",
                f"el preprocesado necesita ~{need_gb:.1f} GB y solo hay "
                f"{disk_free:.1f} GB libres",
                ("La mayor parte es la version del sistema completo con aguas. "
                 "Subir preprocess.full.stride divide ese peso proporcionalmente y "
                 "solo cuesta resolucion temporal en los analisis de hidratacion y "
                 "coordinacion del metal.")))
        else:
            out.append(("INFO", f"disco: necesita ~{need_gb:.1f} GB, "
                                f"hay {disk_free:.1f} GB libres", ""))

        ram_free = free_ram_gb()
        ram_cap = float(c["resources"]["max_ram_gb"])
        need_ram = self.peak_ram / 1024 ** 3
        if need_ram > min(ram_free, ram_cap) * 0.8:
            out.append((
                "WARN",
                f"pico de RAM estimado {need_ram:.1f} GB frente a "
                f"{ram_free:.1f} GB disponibles",
                ("Las etapas que mas RAM piden son el clustering (matriz de RMSD "
                 "cuadratica en el numero de frames) y la PCA (matriz de covarianza). "
                 "Subir clustering.sieve reduce la primera cuadraticamente.")))
        else:
            out.append(("INFO", f"RAM: pico ~{need_ram:.1f} GB, "
                                f"{ram_free:.1f} GB disponibles de {total_ram_gb():.1f} GB "
                                f"totales", ""))
        return out

    def to_dict(self) -> dict:
        return {
            "tools": self.tools,
            "checks": [{"name": c.name, "ok": c.ok, "found": c.found,
                        "fatal": c.fatal, "blocks": c.blocks} for c in self.checks],
            "masks": self.mask_info,
            "costs": [{"stage": c.stage, "seconds": c.seconds,
                       "disk_bytes": c.disk_bytes, "peak_ram_bytes": c.peak_ram_bytes,
                       "basis": c.basis} for c in self.costs],
            "totals": {"seconds": self.total_seconds, "disk_bytes": self.total_disk,
                       "peak_ram_bytes": self.peak_ram},
            "machine": {"cpu_count": os.cpu_count(),
                        "total_ram_gb": total_ram_gb(),
                        "free_ram_gb": free_ram_gb(),
                        "python": sys.version.split()[0]},
        }
