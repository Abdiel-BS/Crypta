"""
Carga, validacion y normalizacion del YAML de configuracion.

Dos principios:

1. Fallar temprano y con explicacion. Una clave mal escrita, una ruta que no
   existe o una mascara que selecciona 0 atomos se detectan aqui, antes de
   gastar horas de calculo, y el mensaje dice que hay que arreglar y donde.

2. Ningun valor por defecto escondido en el codigo de analisis. Todos los `null`
   del YAML se resuelven aqui, una sola vez, y queda registrado a que se
   resolvieron en results/<name>/config_resolved.yaml. Asi el config efectivo
   siempre es inspeccionable.
"""
from __future__ import annotations

import copy
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from . import layout
from .util import Log, ensure_dir


class ConfigError(Exception):
    """Configuracion invalida. El mensaje va dirigido a quien edita el YAML."""


# --------------------------------------------------------------------------- #
#  Esquema
# --------------------------------------------------------------------------- #

REQUIRED = {
    "system": ["name", "temperature"],
    "topologies": [],
    "masks": ["protein"],
    "arms": [],
    "preprocess": [],
}

ANALYSIS_KEYS = [
    "provenance", "thermodynamic_qc", "structural_qc", "metal_site", "hydration",
    "gamd_qc", "gamd_reweight", "global_dynamics", "clustering", "convergence",
    "pocket_detection", "pocket_dynamics", "representatives", "figures",
    "tables", "reports",
]

# Dependencias entre analisis: clave -> analisis que necesita antes.
# El driver las usa para no ofrecerte una combinacion imposible.
ANALYSIS_DEPS = {
    "gamd_reweight":    ["gamd_qc"],
    "pocket_dynamics":  ["pocket_detection"],
    "convergence":      ["global_dynamics"],
    "representatives":  ["clustering"],
    "representatives":  ["clustering"],
    "figures":          [],
    "tables":           [],
    "reports":          [],
}

POCKET_METHODS = ("mdpocket", "pocketminer", "grid", "voronoi")


@dataclass
class Segment:
    """Un tramo de trayectoria continua, tal como lo escribio pmemd."""
    traj: Path
    mdout: Path | None
    gamdlog: Path | None
    t0_ps: float | None
    keep: Any = "all"           # "all" | (first, last) 1-indexado inclusivo
    # rellenados por preflight
    n_frames_file: int | None = None
    n_frames_kept: int | None = None
    n_rows_gamdlog: int | None = None

    @property
    def keep_range(self) -> tuple[int, int] | None:
        if self.keep == "all" or self.keep is None:
            return None
        return (int(self.keep[0]), int(self.keep[1]))

    def kept_indices(self, n_total: int) -> tuple[int, int]:
        """Devuelve (first, last) 1-indexado inclusivo efectivo."""
        r = self.keep_range
        return r if r else (1, n_total)


@dataclass
class Arm:
    """Un brazo del estudio comparativo: una trayectoria logica de N tramos."""
    key: str
    kind: str                    # cmd | gamd
    role: str                    # baseline | test | reference
    topology: str                # clave de topologies
    dt_ps: float
    label: str
    segments: list[Segment] = field(default_factory=list)
    # rellenados por preflight / discard
    n_frames: int | None = None
    discard_ns: float = 0.0

    @property
    def is_gamd(self) -> bool:
        return self.kind == "gamd"

    @property
    def length_ns(self) -> float | None:
        if self.n_frames is None:
            return None
        return self.n_frames * self.dt_ps / 1000.0


class Config:
    """
    Configuracion validada y normalizada.

    Acceso: `cfg["pockets"]["grid"]["spacing"]` para lo crudo, o los atributos
    de conveniencia (`cfg.arms`, `cfg.masks`, `cfg.results_dir`, ...).
    """

    def __init__(self, data: dict, path: Path | None = None, log: Log | None = None):
        self.path = Path(path) if path else None
        self.log = log
        self.raw = copy.deepcopy(data)
        self.d = copy.deepcopy(data)
        self.notes: list[str] = []       # que valores null se resolvieron y a que
        self._validate_structure()
        self._normalize()

    # ------------------------------------------------------------------ #
    #  acceso
    # ------------------------------------------------------------------ #

    def __getitem__(self, k):
        return self.d[k]

    def get(self, *keys, default=None):
        cur = self.d
        for k in keys:
            if not isinstance(cur, dict) or k not in cur or cur[k] is None:
                return default
            cur = cur[k]
        return cur

    # ------------------------------------------------------------------ #
    #  validacion
    # ------------------------------------------------------------------ #

    def _fail(self, msg: str, fix: str = ""):
        where = f" ({self.path})" if self.path else ""
        text = f"Configuracion invalida{where}:\n  {msg}"
        if fix:
            text += f"\n\n  Como arreglarlo: {fix}"
        raise ConfigError(text)

    def _validate_structure(self):
        d = self.d
        for sec, keys in REQUIRED.items():
            if sec not in d or d[sec] is None:
                self._fail(f"falta la seccion obligatoria '{sec}'.",
                           f"copia esa seccion de config/template.yaml")
            for k in keys:
                if k not in d[sec] or d[sec][k] is None:
                    self._fail(f"falta '{sec}.{k}'.")

        if not d["topologies"]:
            self._fail("'topologies' esta vacio: hace falta al menos una topologia.")
        for key, spec in d["topologies"].items():
            if not isinstance(spec, dict) or "path" not in spec:
                self._fail(f"topologies.{key} debe ser un dict con clave 'path'.")

        if not d["arms"]:
            self._fail("'arms' esta vacio: no hay nada que analizar.",
                       "declara al menos un brazo, con al menos un segmento")

        for key, a in d["arms"].items():
            for req in ("kind", "topology", "dt_ps", "segments"):
                if req not in a or a[req] is None:
                    self._fail(f"arms.{key}: falta '{req}'.")
            if a["kind"] not in ("cmd", "gamd"):
                self._fail(f"arms.{key}.kind = '{a['kind']}' no es valido.",
                           "usa 'cmd' o 'gamd'")
            if a["topology"] not in d["topologies"]:
                self._fail(
                    f"arms.{key}.topology = '{a['topology']}' no existe en 'topologies'.",
                    f"las topologias declaradas son: {', '.join(d['topologies'])}")
            if not a["segments"]:
                self._fail(f"arms.{key}.segments esta vacio.")
            for i, s in enumerate(a["segments"], 1):
                if "traj" not in s or not s["traj"]:
                    self._fail(f"arms.{key}.segments[{i}]: falta 'traj'.")
                keep = s.get("keep", "all")
                if keep not in (None, "all"):
                    if (not isinstance(keep, (list, tuple)) or len(keep) != 2
                            or int(keep[0]) < 1 or int(keep[1]) < int(keep[0])):
                        self._fail(
                            f"arms.{key}.segments[{i}].keep = {keep!r} no es valido.",
                            "usa 'all' o una lista [primero, ultimo] 1-indexada e inclusiva")
                if a["kind"] == "gamd" and not s.get("gamdlog"):
                    self._fail(
                        f"arms.{key} es kind: gamd pero segments[{i}] no declara 'gamdlog'.",
                        "sin gamd.log no hay dV, y sin dV no se puede reponderar. "
                        "Si ese tramo no tiene log, o lo declaras kind: cmd, o lo quitas")

        roles = [a.get("role") for a in d["arms"].values()]
        if "baseline" not in roles:
            self._fail("ningun brazo tiene role: baseline.",
                       "marca como baseline el brazo contra el que quieres comparar")

        methods = self.get("pockets", "methods", default=[])
        bad = [m for m in methods if m not in POCKET_METHODS]
        if bad:
            self._fail(f"pockets.methods contiene metodos desconocidos: {bad}.",
                       f"los validos son: {', '.join(POCKET_METHODS)}")

        rw = self.get("reweight", "method", default="cumulant2")
        if rw not in ("cumulant2", "exp", "maclaurin"):
            self._fail(f"reweight.method = '{rw}' no es valido.",
                       "usa cumulant2 (recomendado), exp o maclaurin")

        mode = self.get("discard", "mode", default="interactive")
        if mode not in ("interactive", "fixed", "none"):
            self._fail(f"discard.mode = '{mode}' no es valido.",
                       "usa interactive, fixed o none")

    # ------------------------------------------------------------------ #
    #  normalizacion
    # ------------------------------------------------------------------ #

    def _note(self, msg: str):
        self.notes.append(msg)

    def _normalize(self):
        d = self.d

        # --- secciones opcionales con sus defaults ------------------------
        d.setdefault("target_sets", {}) or d.__setitem__("target_sets", d["target_sets"] or {})
        d.setdefault("qc_only_stages", []) or d.__setitem__("qc_only_stages", d["qc_only_stages"] or [])
        for sec in ("analyses", "pockets", "pocket_dynamics", "clustering",
                    "global_dynamics", "reweight", "convergence", "resources",
                    "figures", "reports", "discard", "structural_qc",
                    "hydration", "anatomy"):
            if d.get(sec) is None:
                d[sec] = {}

        # --- analisis: todo true por defecto -----------------------------
        for k in ANALYSIS_KEYS:
            d["analyses"].setdefault(k, True)
        unknown = set(d["analyses"]) - set(ANALYSIS_KEYS)
        if unknown:
            self._fail(f"'analyses' tiene claves desconocidas: {sorted(unknown)}.",
                       f"las validas son: {', '.join(ANALYSIS_KEYS)}")

        # --- mascaras derivadas ------------------------------------------
        m = d["masks"]
        prot = m["protein"]
        if not m.get("ca"):
            m["ca"] = f"{prot}@CA"
            self._note(f"masks.ca no estaba: se derivo de masks.protein -> {m['ca']}")
        if not m.get("backbone"):
            m["backbone"] = f"{prot}@C,CA,N"
            self._note(f"masks.backbone no estaba: se derivo -> {m['backbone']}")
        m.setdefault("ligand", None)
        m.setdefault("metal", None)
        m.setdefault("solvent", ":WAT,Na+,Cl-")
        if m.get("regions") is None:
            m["regions"] = {}

        # mascara de soluto = todo menos el solvente
        m["solute"] = f"!({m['solvent']})"

        # --- mascaras que apuntan a masks.ca cuando son null -------------
        for sec, key in (("global_dynamics", "pca_mask"),
                         ("global_dynamics", "dccm_mask"),
                         ("clustering", "mask"),
                         ("preprocess", "reference_mask")):
            if not d.get(sec, {}).get(key):
                d.setdefault(sec, {})[key] = m["ca"]
                self._note(f"{sec}.{key} no estaba: se uso masks.ca -> {m['ca']}")

        # --- recursos -----------------------------------------------------
        r = d["resources"]
        if not r.get("n_procs"):
            r["n_procs"] = max(1, (os.cpu_count() or 2) - 1)
            self._note(f"resources.n_procs no estaba: se uso nproc-1 -> {r['n_procs']}")
        if not r.get("max_ram_gb"):
            from .util import total_ram_gb
            r["max_ram_gb"] = max(1.0, round(total_ram_gb() - 2.0, 1))
            self._note(f"resources.max_ram_gb no estaba: total-2GB -> {r['max_ram_gb']} GB")
        r.setdefault("max_wall_hours", 6.0)

        # --- pockets ------------------------------------------------------
        p = d["pockets"]
        p.setdefault("methods", list(POCKET_METHODS))
        p.setdefault("n_frames", {})
        defaults_nf = {"mdpocket": 2000, "pocketminer": 400, "grid": 1000, "voronoi": 1000}
        for k, v in defaults_nf.items():
            p["n_frames"].setdefault(k, v)
        p.setdefault("consensus", {})
        p["consensus"].setdefault("max_center_dist_A", 5.0)
        p["consensus"].setdefault("min_jaccard", 0.30)
        p["consensus"].setdefault("min_methods", 2)
        p["consensus"].setdefault("min_persistence", 0.20)
        # dedup post-hoc: dos sitios con Jaccard de revestimiento >= esto son
        # el mismo bolsillo y se fusionan (dentro de un brazo y entre G<n>)
        p["consensus"].setdefault("merge_jaccard", 0.75)

        # --- anatomia: numeracion canonica y referencias A-F ---------------
        an = d["anatomy"]
        an.setdefault("family", "KRAS")           # config/anatomies/<family>_pockets.yaml
        an.setdefault("canonical_numbering", True)
        an.setdefault("canonical_sequence", None)  # None -> WT de la familia (KRAS)
        an.setdefault("reference_file", None)      # override del YAML de referencias
        an.setdefault("thresholds", {})
        an["thresholds"].setdefault("strong", 0.70)
        an["thresholds"].setdefault("member", 0.40)
        an["thresholds"].setdefault("partial", 0.25)
        for meth in POCKET_METHODS:
            p.setdefault(meth, {})
        
        # Por defecto, usar external/PocketMiner
        p["pocketminer"].setdefault("repo", "external/PocketMiner")
        p["pocketminer"].setdefault("conda_env", "pocketminer")

        # --- otros defaults ------------------------------------------------
        d["reweight"].setdefault("method", "cumulant2")
        d["reweight"].setdefault("anharmonicity_warn", 0.10)
        d["reweight"].setdefault("bins_1d", 60)
        d["reweight"].setdefault("bins_2d", 50)
        d["reweight"].setdefault("min_counts_per_bin", 10)
        d["reweight"].setdefault("pmf_ceiling", 8.0)
        d["convergence"].setdefault("n_blocks", 5)
        d["convergence"].setdefault("cosine_content_warn", 0.50)
        d["convergence"].setdefault("kl_warn", 0.50)
        d["clustering"].setdefault("method", "hieragglo")
        d["clustering"].setdefault("epsilon", 2.0)
        d["clustering"].setdefault("sieve", 10)
        d["clustering"].setdefault("min_cluster_frac", 0.02)
        d["clustering"].setdefault("n_clusters", None)
        d["global_dynamics"].setdefault("n_modes", 10)
        d["global_dynamics"].setdefault("covariance_stride", 1)
        d["global_dynamics"].setdefault("joint_pca", True)
        d["pocket_dynamics"].setdefault("auto_opening_coords", True)
        d["pocket_dynamics"].setdefault("n_opening_pairs", 3)
        d["pocket_dynamics"].setdefault("contact_cutoff_A", 5.0)
        d["pocket_dynamics"].setdefault("min_sequence_separation", 4)
        d["pocket_dynamics"].setdefault("max_sites", 8)
        if d["pocket_dynamics"].get("manual_pairs") is None:
            d["pocket_dynamics"]["manual_pairs"] = {}
        d["figures"].setdefault("language", "en")
        d["figures"].setdefault("dpi", 300)
        d["figures"].setdefault("formats", ["png", "pdf"])
        d["figures"].setdefault("arm_colors", None)
        d["reports"].setdefault("report_language", "es")
        d["reports"].setdefault("formats", ["md", "docx", "pdf"])
        d["discard"].setdefault("mode", "interactive")
        if d["discard"].get("fixed_ns") is None:
            d["discard"]["fixed_ns"] = {}
        d["discard"].setdefault("thresholds", {})
        d["discard"]["thresholds"].setdefault("rmsd_drift_A", 0.30)
        d["discard"]["thresholds"].setdefault("dv_drift_frac", 0.10)
        d["discard"]["thresholds"].setdefault("block_ns", 10.0)
        d["preprocess"].setdefault("solute", {})
        d["preprocess"]["solute"].setdefault("stride", 1)
        d["preprocess"].setdefault("full", {})
        d["preprocess"]["full"].setdefault("stride", 10)
        d["preprocess"].setdefault("pbc_check", True)
        d["preprocess"].setdefault("reference", None)
        # Estas dos salidas son caras y casi nunca se usan; por eso van apagadas
        # por defecto y no al reves.
        d["hydration"].setdefault("stride", 5)
        d["hydration"].setdefault("max_sites", 4)
        d["hydration"].setdefault("noimage", True)
        d["structural_qc"].setdefault("sasa_method", "none")
        d["structural_qc"].setdefault("hbond_series", False)
        d["structural_qc"].setdefault("dssp_per_frame", False)

        # --- objetos ------------------------------------------------------
        self.topologies = {k: Path(v["path"]).expanduser()
                           for k, v in d["topologies"].items()}
        self.topology_notes = {k: v.get("note", "") for k, v in d["topologies"].items()}

        self.arms: dict[str, Arm] = {}
        for key, a in d["arms"].items():
            segs = [
                Segment(
                    traj=Path(s["traj"]).expanduser(),
                    mdout=Path(s["mdout"]).expanduser() if s.get("mdout") else None,
                    gamdlog=Path(s["gamdlog"]).expanduser() if s.get("gamdlog") else None,
                    t0_ps=(float(s["t0_ps"]) if s.get("t0_ps") is not None else None),
                    keep=s.get("keep", "all"),
                )
                for s in a["segments"]
            ]
            self.arms[key] = Arm(
                key=key, kind=a["kind"], role=a.get("role", "test"),
                topology=a["topology"], dt_ps=float(a["dt_ps"]),
                label=a.get("label") or key, segments=segs,
            )

        # --- scratch / results --------------------------------------------
        root = self.path.parent.parent if self.path else Path.cwd()
        self.root = root
        self.results_dir = root / "results" / d["system"]["name"]
        scratch = d["resources"].get("scratch")
        self.scratch_dir = Path(scratch).expanduser() if scratch else self.results_dir / "scratch"

    # ------------------------------------------------------------------ #
    #  conveniencia
    # ------------------------------------------------------------------ #

    def stage_dir(self, stage: str) -> Path:
        """
        Ruta canonica de una etapa de salida (ej. '08_pockets'). UNICA via
        legitima para construirla: el layout (cubos RESULTADOS/CONTROL_CALIDAD)
        vive en mdcryptic/layout.py y aqui no se hardcodea nada.
        """
        return layout.stage_dir(self.results_dir, stage)

    @property
    def name(self) -> str:
        return self.d["system"]["name"]

    @property
    def temperature(self) -> float:
        return float(self.d["system"]["temperature"])

    @property
    def kT(self) -> float:
        """kT en kcal/mol a la temperatura del sistema."""
        return 0.0019872041 * self.temperature

    @property
    def masks(self) -> dict:
        return self.d["masks"]

    @property
    def baseline_arm(self) -> str:
        for k, a in self.arms.items():
            if a.role == "baseline":
                return k
        return next(iter(self.arms))

    @property
    def gamd_arms(self) -> list[str]:
        return [k for k, a in self.arms.items() if a.is_gamd]

    def enabled(self, analysis: str) -> bool:
        return bool(self.d["analyses"].get(analysis, False))

    def disable(self, analysis: str):
        self.d["analyses"][analysis] = False

    def enable(self, analysis: str):
        self.d["analyses"][analysis] = True

    def resolve_analysis_deps(self) -> list[str]:
        """
        Apaga los analisis cuyas dependencias estan apagadas y devuelve la lista
        de los que se apagaron en cascada, para poder decirlo por pantalla.
        """
        turned_off = []
        changed = True
        while changed:
            changed = False
            for k, deps in ANALYSIS_DEPS.items():
                if self.enabled(k) and any(not self.enabled(dep) for dep in deps):
                    missing = [dep for dep in deps if not self.enabled(dep)]
                    self.disable(k)
                    turned_off.append(f"{k} (necesita {', '.join(missing)})")
                    changed = True
        return turned_off

    def arm_color(self, key: str) -> str:
        colors = self.d["figures"].get("arm_colors")
        if colors and key in colors:
            return colors[key]
        palette = ["#1f6fb4", "#c8541a", "#3c8a3f", "#8a3c8a", "#7a7a7a", "#b5a01f"]
        return palette[list(self.arms).index(key) % len(palette)]

    def dump(self, path: Path | None = None) -> str:
        """Vuelca el config EFECTIVO (con los null ya resueltos)."""
        text = yaml.safe_dump(self.d, sort_keys=False, allow_unicode=True,
                              default_flow_style=False)
        header = (
            "# Config EFECTIVO: los null del YAML original ya estan resueltos.\n"
            "# Generado automaticamente. No lo edites: edita el original.\n"
        )
        if self.notes:
            header += "#\n# Valores que se resolvieron solos:\n"
            header += "".join(f"#   - {n}\n" for n in self.notes)
        out = header + "\n" + text
        if path:
            ensure_dir(Path(path).parent)
            Path(path).write_text(out, encoding="utf-8")
        return out


def load(path: str | Path, log: Log | None = None) -> Config:
    """Carga un YAML de configuracion y lo valida."""
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise ConfigError(
            f"no existe el fichero de configuracion: {p}\n\n"
            f"  Como arreglarlo: copia config/template.yaml y editalo, o pasa "
            f"--config con la ruta correcta."
        )
    try:
        data = yaml.safe_load(p.read_text(encoding="utf-8"))
    except yaml.YAMLError as e:
        raise ConfigError(f"el YAML {p} no se puede leer:\n  {e}") from e
    if not isinstance(data, dict):
        raise ConfigError(f"{p} no contiene un mapa YAML en el nivel superior.")
    return Config(data, path=p, log=log)
