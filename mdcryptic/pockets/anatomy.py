"""
Anotacion anatomica DIFUSA de los bolsillos detectados.

El problema que resuelve
------------------------
Antes la "region anatomica" de un bolsillo salia de heuristicas hardcodeadas y
duplicadas en varios consumidores (reports, highlights, visualizacion), que
(a) usaban resids de topologia sin normalizar, (b) devolvian una sola etiqueta
aunque el bolsillo fuese una fusion de dos regiones, y (c) un bolsillo que no
coincidia con nada quedaba sin clasificar o fuera de los highlights. Este
modulo es ahora la UNICA fuente de esa anotacion: reports.py y
visualization.py la consumen de aqui.

Que hace
--------
Para cada bolsillo Gi (revestimiento en numeracion CANONICA, via
`canonical.py`) y cada bolsillo de referencia (A-F + Nucleotido, de
`config/anatomies/<familia>_pockets.yaml`):

  overlap   coeficiente de Szymkiewicz-Simpson |Gi ∩ Ref| / min(|Gi|,|Ref|),
            la metrica principal: es alta cuando el bolsillo detectado cubre
            la referencia O cuando es un subconjunto de ella, que es lo que
            significa "es ese sitio" aunque los tamanos difieran.
  jaccard   |∩|/|∪|, como control: solo es alta si ademas los tamanos casan.
  cov_ref   fraccion de la referencia cubierta por el bolsillo.
  cov_site  fraccion del bolsillo que cae dentro de la referencia.

Y clasifica SIN excluir nunca:

  Ortosterico        el mejor match es el sitio del nucleotido (overlap alto).
                     No se descarta, pero los highlights lo listan aparte para
                     que no sature el ranking de cripticos.
  Conocido (X)       overlap alto con una sola referencia.
  Hibrido/Fusionado  overlap relevante con DOS referencias (ej. fusion E+F, o
  (X+Y)              puente F<->Switch-II): el caso que los filtros estrictos
                     perdian.
  Criptico Parcial   overlap intermedio con una referencia: solapa, pero
  (X)                aporta residuos nuevos.
  Nuevo              no se parece lo bastante a ninguna referencia.

Los umbrales son configurables en `anatomy.thresholds` del YAML del sistema.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

import yaml

# umbrales por defecto del clasificador, sobre el coeficiente de overlap
TH_STRONG = 0.70      # "es ese sitio"
TH_MEMBER = 0.40      # "participa de ese sitio" (segundo match => hibrido)
TH_PARTIAL = 0.25     # "lo roza" => criptico parcial


def overlap_coefficient(a: set, b: set) -> float:
    """Szymkiewicz-Simpson: |A ∩ B| / min(|A|, |B|). 0 si alguno es vacio."""
    if not a or not b:
        return 0.0
    return len(a & b) / min(len(a), len(b))


def jaccard(a: set, b: set) -> float:
    if not a and not b:
        return 0.0
    return len(a & b) / len(a | b)


def parse_residue_spec(spec) -> set[int]:
    """Acepta lista de ints o string '10-18,28-34,95' (rangos inclusivos)."""
    if spec is None:
        return set()
    if isinstance(spec, (list, tuple, set)):
        return {int(x) for x in spec}
    out: set[int] = set()
    for tok in str(spec).replace(";", ",").split(","):
        tok = tok.strip()
        if not tok:
            continue
        if "-" in tok[1:]:   # permite negativos aunque no deberian existir
            a, b = tok.split("-", 1)
            out.update(range(int(a), int(b) + 1))
        else:
            out.add(int(tok))
    return out


@dataclass
class RefPocket:
    """Un bolsillo de referencia anatomico, en numeracion canonica."""
    name: str
    residues: set[int]
    note: str = ""
    orthosteric: bool = False


def load_reference_pockets(root: Path, family: str = "KRAS",
                           override: str | Path | None = None) -> dict[str, RefPocket]:
    """
    Carga `config/anatomies/<family>_pockets.yaml` (u `override`). Devuelve {}
    si no existe: la anotacion entonces clasifica todo como 'Sin referencia' y
    el resto del pipeline sigue intacto.
    """
    path = Path(override) if override else Path(root) / "config" / "anatomies" / f"{family}_pockets.yaml"
    if not path.is_file():
        return {}
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    refs = {}
    for name, spec in (data.get("reference_pockets") or {}).items():
        if not isinstance(spec, dict):
            spec = {"residues": spec}
        refs[str(name)] = RefPocket(
            name=str(name),
            residues=parse_residue_spec(spec.get("residues")),
            note=str(spec.get("note", "")),
            orthosteric=bool(spec.get("orthosteric", False)),
        )
    return {k: v for k, v in refs.items() if v.residues}


@dataclass
class Annotation:
    """Resultado de anotar UN bolsillo contra todas las referencias."""
    classification: str = "Sin referencia"
    match_principal: str = ""
    match_secundario: str = ""
    orthosteric: bool = False
    per_ref: dict[str, dict] = field(default_factory=dict)

    @property
    def label(self) -> str:
        """Etiqueta corta para tablas: 'Hibrido/Fusionado (A+F)'."""
        return self.classification

    def as_dict(self) -> dict:
        return {
            "classification": self.classification,
            "match_principal": self.match_principal,
            "match_secundario": self.match_secundario,
            "orthosteric": self.orthosteric,
            "per_ref": self.per_ref,
        }


def annotate(core_canon: Iterable[int], refs: dict[str, RefPocket],
             thresholds: dict | None = None) -> Annotation:
    """
    Anota un revestimiento (resids CANONICOS) contra las referencias.

    Nunca filtra: todo bolsillo recibe una clasificacion, incluida 'Nuevo'.
    """
    th = {"strong": TH_STRONG, "member": TH_MEMBER, "partial": TH_PARTIAL}
    th.update(thresholds or {})
    core = {int(r) for r in core_canon}
    if not refs or not core:
        return Annotation()

    per_ref = {}
    for name, ref in refs.items():
        inter = core & ref.residues
        per_ref[name] = {
            "overlap": round(overlap_coefficient(core, ref.residues), 3),
            "jaccard": round(jaccard(core, ref.residues), 3),
            "cov_ref": round(len(inter) / len(ref.residues), 3),
            "cov_site": round(len(inter) / len(core), 3),
            "shared": sorted(inter),
        }
    ranked = sorted(per_ref.items(), key=lambda kv: -kv[1]["overlap"])
    (n1, m1) = ranked[0]
    (n2, m2) = ranked[1] if len(ranked) > 1 else (None, {"overlap": 0.0})
    ov1, ov2 = m1["overlap"], m2["overlap"]

    ann = Annotation(per_ref=per_ref)
    if ov1 >= th["partial"]:
        ann.match_principal = n1
    if n2 and ov2 >= th["member"]:
        ann.match_secundario = n2

    ortho1 = refs[n1].orthosteric if n1 in refs else False
    if ov1 >= th["strong"] and ortho1 and ov2 < th["member"]:
        ann.classification, ann.orthosteric = f"Ortosterico ({n1})", True
    elif ov1 >= th["member"] and ov2 >= th["member"]:
        ann.classification = f"Hibrido/Fusionado ({n1}+{n2})"
        ann.orthosteric = ortho1 and ov1 >= th["strong"]
    elif ov1 >= th["strong"]:
        ann.classification = f"Conocido ({n1})"
    elif ov1 >= th["partial"]:
        ann.classification = f"Criptico Parcial ({n1})"
    else:
        ann.classification = "Nuevo"
    return ann


# ------------------------------------------------------------------------- #
#  seleccion de highlights, UNIFICADA
# ------------------------------------------------------------------------- #

def _get(site, key, default=None):
    """Accesor que funciona igual sobre GlobalSite y sobre su dict del JSON."""
    if isinstance(site, dict):
        return site.get(key, default)
    return getattr(site, key, default)


def _max_persistence(site) -> float:
    per_arm = _get(site, "per_arm") or {}
    if per_arm:   # forma dict (global_sites.json)
        return max((v.get("persistence", 0.0) for v in per_arm.values()),
                   default=0.0)
    members = _get(site, "members") or {}
    return max((s.persistence for s in members.values()), default=0.0)


def _n_methods(site) -> int:
    m = _get(site, "methods") or []
    return len(m)


def _is_orthosteric(site) -> bool:
    ann = _get(site, "anatomy")
    if ann is None:
        return False
    if isinstance(ann, Annotation):
        return ann.orthosteric
    return bool(ann.get("orthosteric", False))


def select_highlights(
    gsites: list,
    max_n: int = 5,
    top_pool: int = 8,
    available_sites: set | None = None,
) -> tuple[list, list]:
    """
    REGLA UNICA de seleccion de bolsillos destacados.

    Devuelve (destacados, ortostericos). Los clasificados como ortostericos
    (sitio del nucleotido) NO compiten por los puestos del ranking criptico.

    El pool de candidatos se limita a los bolsillos de consenso primarios
    (top_pool, típicamente G1-G8 analizados por pocket_dynamics y 14_representatives).
    Esto evita que hendiduras de bajo rango o de un solo brazo de la cola (ej. G23-G30)
    desplacen a los sitios de consenso reales. Si se especifican available_sites
    (con estructuras representativas de apertura), se les da prioridad.
    """
    ortho = [s for s in gsites if _is_orthosteric(s)]
    rest = [s for s in gsites if not _is_orthosteric(s)]
    pool = rest[:top_pool] if len(rest) > top_pool else rest

    if available_sites:
        in_avail = [s for s in pool if (s.get("label") if isinstance(s, dict) else s.label) in available_sites]
        if in_avail:
            pool = in_avail

    top = [s for s in pool if _n_methods(s) >= 3]
    if not top:
        top = [s for s in pool if _max_persistence(s) >= 0.25]
    if not top:
        top = pool
    return top[:max_n], ortho
