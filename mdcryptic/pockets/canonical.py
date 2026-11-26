"""
Numeracion canonica de residuos por alineamiento de secuencia.

El problema que resuelve
------------------------
La numeracion `resid` del prmtop es la de la TOPOLOGIA, no la de la proteina.
Un Met0 extra, un tag N-terminal o una construccion truncada desplazan todos
los numeros (+1 es lo tipico con Met0), y entonces el cruce de los
revestimientos detectados con las referencias anatomicas canonicas (P-loop
10-17, Switch-I 30-40, bolsillos A-F...) compara residuos equivocados sin que
nada avise. Antes esto se "parcheaba" con una heuristica a mano (detectar GLY
en resid 1 y sumar 1 a los rangos); eso solo cubria el caso +1 y solo en los
scripts de visualizacion.

Como lo resuelve
----------------
Se alinea la secuencia de aminoacidos de la topologia contra la secuencia
canonica WT (KRAS4B humana M1..M188 por defecto) con Needleman-Wunsch
SEMIGLOBAL (los huecos terminales no penalizan: un tag o un truncamiento no
deben costar nada). Del alineamiento sale el diccionario
`{resid_topologia: resid_canonico}` que usa todo el pipeline de bolsillos al
REPORTAR. Los JSON de deteccion conservan el resid crudo: la traduccion es una
capa de presentacion y anotacion, nunca reescribe la deteccion.

Las mutaciones puntuales (G12C, G13D...) quedan alineadas como mismatch y se
reportan: son una verificacion gratuita de que el mapeo es correcto (en un
sistema G12D el mismatch debe estar exactamente en el canonico 12).

Sin dependencias: el alineador es numpy puro (~40 lineas); no hace falta
Biopython ni MDAnalysis.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# KRAS4B humana (UniProt P01116-2), M1..M188. C185 es la cisteina de
# prenilacion. Si el sistema es otra proteina, declara la secuencia en
# anatomy.canonical_sequence del config.
KRAS_WT_SEQ = (
    "MTEYKLVVVGAGGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAG"
    "QEEYSAMRDQYMRTGEGFLCVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKCDL"
    "PSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFYTLVREIRKHKEKMSKDGKKKKKK"
    "SKTKCVIM"
)

# 3 letras -> 1 letra, con las variantes de protonacion/puente de Amber.
AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "ASH": "D",
    "CYS": "C", "CYX": "C", "CYM": "C", "GLN": "Q", "GLU": "E",
    "GLH": "E", "GLY": "G", "HIS": "H", "HID": "H", "HIE": "H",
    "HIP": "H", "ILE": "I", "LEU": "L", "LYS": "K", "LYN": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T",
    "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U",
}
# Caps y residuos no proteicos que NO entran al alineamiento.
NON_SEQUENCE = {"ACE", "NME", "NHE", "NH2"}


def protein_sequence(res_names: dict[int, str]) -> tuple[str, list[int]]:
    """
    Secuencia 1-letra de la topologia y, en paralelo, el resid de cada letra.

    Toma solo los residuos proteicos estandar (mas variantes de Amber) y
    PRESERVA el orden por resid; caps (ACE/NME) y no-proteina (GTP, Mg2+,
    aguas) quedan fuera y por tanto nunca reciben numero canonico.
    """
    seq, resids = [], []
    for rid, name in sorted(res_names.items()):
        nm = name.strip().upper()
        if nm in NON_SEQUENCE:
            continue
        aa = AA3TO1.get(nm)
        if aa is None:
            continue
        seq.append(aa)
        resids.append(int(rid))
    return "".join(seq), resids


def align_semiglobal(a: str, b: str, match: float = 2.0, mismatch: float = -1.0,
                     gap: float = -2.0) -> list[tuple[int, int]]:
    """
    Needleman-Wunsch con huecos terminales GRATIS (alineamiento semiglobal).

    Devuelve pares de indices 0-indexados (i de `a`, j de `b`) alineados
    residuo-a-residuo (sin pares para posiciones en hueco). Semiglobal y no
    global porque la diferencia esperada entre topologia y canonico son
    extensiones/truncamientos TERMINALES (tags, Met0, constructos 1-169):
    penalizarlos sesgaria el alineamiento interno.
    """
    n, m = len(a), len(b)
    if n == 0 or m == 0:
        return []
    av = np.frombuffer(a.encode("ascii"), dtype=np.uint8)
    bv = np.frombuffer(b.encode("ascii"), dtype=np.uint8)
    H = np.zeros((n + 1, m + 1), dtype=np.float32)   # huecos terminales a 0
    # relleno por filas; el bucle interior esta vectorizado sobre j via numpy
    for i in range(1, n + 1):
        sub = np.where(bv == av[i - 1], match, mismatch)
        diag = H[i - 1, :-1] + sub
        up = H[i - 1, 1:] + gap
        row = H[i].copy()
        # la dependencia izquierda obliga a un escaneo; n,m ~ 200: trivial
        prev = H[i, 0]
        for j in range(1, m + 1):
            best = max(diag[j - 1], up[j - 1], prev + gap)
            row[j] = best
            prev = best
        H[i] = row
    # el alineamiento termina en el mejor punto del borde (ultima fila/columna)
    last_row_j = int(np.argmax(H[n, :]))
    last_col_i = int(np.argmax(H[:, m]))
    if H[n, last_row_j] >= H[last_col_i, m]:
        i, j = n, last_row_j
    else:
        i, j = last_col_i, m
    pairs: list[tuple[int, int]] = []
    while i > 0 and j > 0:
        s = match if a[i - 1] == b[j - 1] else mismatch
        if abs(H[i, j] - (H[i - 1, j - 1] + s)) < 1e-6:
            pairs.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif abs(H[i, j] - (H[i - 1, j] + gap)) < 1e-6:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs


@dataclass
class CanonicalMap:
    """Mapa {resid_topologia -> resid_canonico} y su diagnostico."""
    mapping: dict[int, int]
    identity: float                               # identidad en lo alineado
    n_aligned: int
    offset: int | None                            # canonico - topologia, si es constante
    mismatches: list[dict] = field(default_factory=list)  # mutaciones vistas
    unmapped: list[int] = field(default_factory=list)     # resids sin canonico
    source: str = ""

    def to_canon(self, resids) -> list[int | None]:
        """Traduce una lista de resids de topologia; None si no mapea."""
        return [self.mapping.get(int(r)) for r in resids]

    def canon_set(self, resids) -> set[int]:
        """Version conjunto, descartando lo no mapeado (ligandos, tags...)."""
        return {self.mapping[int(r)] for r in resids if int(r) in self.mapping}

    def fmt(self, resids, sep: str = ",") -> str:
        """'12,13,60*' — un '*' marca resids de topologia sin canonico."""
        out = []
        for r in resids:
            c = self.mapping.get(int(r))
            out.append(str(c) if c is not None else f"{r}*")
        return sep.join(out)

    def as_dict(self) -> dict:
        return {
            "identity": round(self.identity, 4), "n_aligned": self.n_aligned,
            "offset": self.offset, "mismatches": self.mismatches,
            "unmapped": self.unmapped, "source": self.source,
            "mapping": {int(k): int(v) for k, v in sorted(self.mapping.items())},
        }


def build_canonical_map(res_names: dict[int, str],
                        canonical_seq: str = KRAS_WT_SEQ,
                        source: str = "") -> CanonicalMap | None:
    """
    Construye el mapa resid_topologia -> resid_canonico para una topologia.

    `res_names` es el dict {resid: nombre_3letras} de `traj.read_prmtop`.
    Devuelve None si la topologia no tiene proteina alineable o el alineamiento
    es tan malo (<60 % de identidad) que el mapa seria peor que nada: en ese
    caso el pipeline sigue reportando resids de topologia, declarandolo.
    """
    seq, resids = protein_sequence(res_names)
    if len(seq) < 20:
        return None
    pairs = align_semiglobal(seq, canonical_seq)
    if not pairs:
        return None
    n_match = sum(1 for i, j in pairs if seq[i] == canonical_seq[j])
    identity = n_match / len(pairs)
    if identity < 0.60:
        return None
    mapping = {resids[i]: j + 1 for i, j in pairs}        # canonico 1-indexado
    offsets = {j + 1 - resids[i] for i, j in pairs}
    mismatches = [
        {"resid_top": resids[i], "resid_canon": j + 1,
         "aa_top": seq[i], "aa_canon": canonical_seq[j]}
        for i, j in pairs if seq[i] != canonical_seq[j]
    ]
    unmapped = [r for r in resids if r not in mapping]
    return CanonicalMap(
        mapping=mapping, identity=identity, n_aligned=len(pairs),
        offset=(offsets.pop() if len(offsets) == 1 else None),
        mismatches=mismatches, unmapped=unmapped, source=source,
    )
