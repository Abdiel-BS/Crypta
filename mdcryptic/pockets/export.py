"""
Datos CRUDOS de cada detector, uno por uno, sin pasar por el consenso.

Por que existe este modulo
--------------------------
El consenso es una opinion: agrupa, promedia, filtra y ordena. Es lo que hay que
mirar para concluir, pero no para AUDITAR. Si un sitio aparece, la pregunta
siguiente es siempre "quien lo vio, cuantas veces, con que volumen, y que dicen
los que no lo vieron" — y eso el consenso ya no lo contesta, porque lo ha
fundido.

Aqui se deja cada detector a la vista, en su propio directorio, en formato de
texto plano que se abre con cualquier cosa:

    08_pockets/per_detector/<brazo>/<metodo>/
        cavities.tsv               una fila por cavidad detectada
        per_frame.dat              por frame: cuantas cavidades y que volumen
        residue_participation.dat  por residuo: en que fraccion de los frames
                                   muestreados reviste alguna cavidad
        native/                    los ficheros que produjo el programa original
        README.md                  que significa cada numero EN ESTE METODO
        ver_en_pymol.pml           (si el metodo produce mapas) listo para abrir

Lo que NO se hace aqui
----------------------
No se homogeneizan las escalas. El `score` de mdpocket, el de PocketMiner y el
de la rejilla propia son magnitudes distintas y NO se pueden comparar entre si
por su valor: solo por el orden que inducen dentro de un mismo metodo. Cada
README lo dice. Homogeneizarlos daria una tabla mas bonita y una conclusion
falsa.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np

from ..util import Findings, Log, ensure_dir


# --------------------------------------------------------------------------- #
#  que es cada metodo, en sus propios terminos
# --------------------------------------------------------------------------- #

METHOD_DOC = {
    "mdpocket": {
        "que_es": (
            "fpocket/mdpocket. Reparte esferas alfa (esferas que tocan cuatro atomos "
            "y no contienen ninguno) por toda la estructura y las agrupa en bolsillos. "
            "En modo `mdpocket` NO devuelve bolsillos por frame: acumula la ocupacion "
            "sobre todo el ensemble y devuelve un MAPA DE DENSIDAD en una rejilla."),
        "que_es_el_score": (
            "La frecuencia del mapa: fraccion del ensemble en que ese punto de la "
            "rejilla estaba dentro de un bolsillo. Va de 0 a 1 y es lo unico de este "
            "pipeline que ya es una probabilidad sin convertir."),
        "que_es_la_persistencia": (
            "Para este metodo la persistencia NO es 'en cuantos frames aparecio', "
            "porque no hay deteccion por frame. Es la frecuencia media del mapa en la "
            "region del sitio. Mide lo mismo conceptualmente pero se calcula de otra "
            "manera, y por eso el consenso la marca aparte."),
        "como_mirarlo": (
            "Los ficheros `.dx` de `native/` son mapas volumetricos: se abren en PyMOL "
            "o VMD como isosuperficie sobre la estructura de referencia. Es LA forma "
            "nativa de mirar mdpocket, y ensena cosas que ninguna tabla ensena: la "
            "forma del bolsillo y por donde se comunica con el disolvente.\n"
            "  mdpout_freq.dx  frecuencia de ocupacion (0-1). El que interesa.\n"
            "  mdpout_dens.dx  densidad de esferas alfa, sin normalizar.\n"
            "  mdpout_freq_iso_0_5.pdb  la isosuperficie 0.5 ya extraida como PDB.\n"
            "Ejecuta `pymol ver_en_pymol.pml` para abrirlo todo montado."),
        "trampas": (
            "El mapa esta en el marco de la estructura de REFERENCIA sobre la que se "
            "alineo la trayectoria: superponerlo a otro PDB sin alinear da un bolsillo "
            "flotando en el disolvente. Y una frecuencia alta en una zona no significa "
            "un bolsillo unico: dos cavidades vecinas pueden fundirse en el mapa."),
    },
    "pocketminer": {
        "que_es": (
            "Red neuronal geometrica (GVP) entrenada para predecir, residuo a residuo, "
            "la probabilidad de que ese residuo participe en un sitio CRIPTICO. No "
            "busca huecos: reconoce la firma estructural de un sitio que puede abrirse. "
            "Puede senalar residuos donde en ese instante no hay cavidad ninguna."),
        "que_es_el_score": (
            "Probabilidad por residuo, de 0 a 1, con el umbral del config. Es la salida "
            "directa de la red. NO es un volumen ni una ocupacion.\n"
            "La columna `volumen_A3` de este metodo es un PROXY, no una medida: la red "
            "no mira geometria, asi que se le asignan 25 A^3 por residuo del grupo solo "
            "para que la cavidad tenga un tamano con el que entrar en el consenso. "
            "Ignoralo; lo que dice PocketMiner esta en el score, no en ese numero."),
        "que_es_la_persistencia": (
            "Fraccion de las instantaneas muestreadas en que el grupo de residuos "
            "supero el umbral. Es una persistencia de la PREDICCION, no de una cavidad "
            "observada: puede ser alta en un sitio que nunca llego a abrirse."),
        "como_mirarlo": (
            "`native/residue_scores.npy` es la matriz (instantanea x residuo) completa, "
            "que es la salida cruda. `residue_scores.tsv` es la misma matriz en texto. "
            "`residue_scores_mean.dat` da media, desviacion y maximo por residuo.\n"
            "La lectura util no es el perfil medio -que aplana los sucesos raros- sino "
            "la DESVIACION por residuo: un residuo cuya probabilidad oscila mucho entre "
            "conformaciones es justamente el candidato criptico."),
        "trampas": (
            "Es el unico metodo que no mira huecos, asi que un desacuerdo suyo con los "
            "otros tres no es un error de nadie: contesta a otra pregunta. Y sus "
            "predicciones estan correlacionadas entre residuos vecinos, asi que 'trece "
            "residuos por encima del umbral' puede ser un solo sitio."),
    },
    "grid": {
        "que_es": (
            "Implementacion propia. Discretiza el espacio en una rejilla, marca los "
            "puntos que no estan ocupados por ningun atomo y que ademas estan "
            "ENTERRADOS -una fraccion minima de las 26 direcciones bloqueada por la "
            "proteina- y agrupa los puntos enterrados contiguos en cavidades."),
        "que_es_el_score": (
            "Es el propio volumen en A^3. No hay una puntuacion aparte: para este "
            "metodo, cavidad grande = cavidad importante, y esa es toda su opinion."),
        "que_es_la_persistencia": (
            "Fraccion de los frames muestreados en que aparecio una cavidad compatible. "
            "Es la definicion literal, y la mas facil de interpretar de los cuatro."),
        "como_mirarlo": (
            "`cavities.tsv` es todo lo que hay: una fila por cavidad y por frame, con "
            "centro, volumen y revestimiento. Para verlo en 3D, los centros se pueden "
            "cargar como pseudoatomos; `centros.pdb` en `native/` ya los trae."),
        "trampas": (
            "El resultado depende fuertemente de `burial_min` y de `ray_tolerance_A`: "
            "con el enterramiento demasiado laxo la superficie externa entera se "
            "convierte en una cavidad gigante. Si ves volumenes de miles de A^3, es "
            "eso y no un hallazgo."),
    },
    "voronoi": {
        "que_es": (
            "Implementacion propia con el mismo principio que fpocket pero calculo "
            "independiente: teselacion de Voronoi de los atomos, esferas vacias en los "
            "vertices, filtro por radio y por enterramiento, y agrupamiento de las "
            "esferas supervivientes."),
        "que_es_el_score": (
            "El volumen agregado de las esferas del grupo. Como en la rejilla, no hay "
            "puntuacion independiente del tamano."),
        "que_es_la_persistencia": (
            "Fraccion de los frames muestreados en que aparecio. Misma definicion que "
            "la rejilla."),
        "como_mirarlo": (
            "`cavities.tsv`, y `centros.pdb` en `native/` para cargar los centros en "
            "PyMOL. Su interes real es como CONTRASTE de la rejilla: los dos buscan "
            "huecos, pero uno discretiza el espacio y el otro no, asi que donde ambos "
            "coinciden el hueco no es un artefacto de discretizacion."),
        "trampas": (
            "`burial_cutoff_A` y `burial_min_atoms` son criticos por la misma razon que "
            "en la rejilla. Ademas la teselacion produce muchos vertices espurios en la "
            "superficie: el numero bruto de detecciones de este metodo siempre sale el "
            "mas alto de los cuatro y eso NO significa que vea mas bolsillos."),
    },
}


class DetectorExport:
    """Vuelca la salida de cada detector por separado, con su documentacion."""

    def __init__(self, cfg, findings: Findings, log: Log):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.outdir = ensure_dir(cfg.stage_dir("08_pockets") / "per_detector")
        self.profiles: dict[str, dict[str, np.ndarray]] = {}   # arm -> method -> perfil
        self.per_frame: dict[str, dict[str, np.ndarray]] = {}  # arm -> method -> (n, V)

    # ------------------------------------------------------------------ #

    def run(self, results: dict, armdata: dict, n_res: int) -> dict:
        for arm, dets in results.items():
            self.profiles[arm] = {}
            self.per_frame[arm] = {}
            for d in dets:
                try:
                    self._one(arm, d, armdata.get(arm), n_res)
                except Exception as e:                            # noqa: BLE001
                    self.f.warn("PKX-00", f"no se pudo volcar '{d.method}' de "
                                          f"'{arm}'", detail=str(e)[:400])
        self._index(results)
        self.f.info(
            "PKX-01", f"salida cruda de cada detector en 08_pockets/per_detector/",
            detail=("Un directorio por brazo y metodo, con la deteccion sin agrupar, el "
                    "perfil de participacion por residuo, los ficheros nativos del "
                    "programa y un README que explica que significa cada numero EN ESE "
                    "metodo. Sirve para auditar el consenso: si un sitio aparece, aqui se "
                    "ve quien lo vio y quien no.\n"
                    "Los `score` de metodos distintos NO son comparables entre si por su "
                    "valor; solo por el orden que inducen dentro de cada metodo."),
            evidence={"directorio": str(self.outdir),
                      "brazos x metodos": sum(len(v) for v in results.values())})
        return self.profiles

    # ------------------------------------------------------------------ #

    def _one(self, arm: str, d, ad, n_res: int):
        out = ensure_dir(self.outdir / arm / d.method)
        idx = np.asarray(d.frame_indices, dtype=int)
        t_sim = getattr(ad, "t_sim_ps", np.array([])) if ad is not None else np.array([])
        t_ana = getattr(ad, "t_ana_ns", np.array([])) if ad is not None else np.array([])

        def times(fr: int) -> tuple[float, float]:
            """Frame de la MUESTRA -> tiempo real de simulacion y de analisis."""
            if fr < 0 or fr >= idx.size:
                return float("nan"), float("nan")
            j = int(idx[fr])
            ps = float(t_sim[j]) if j < t_sim.size else float("nan")
            ns = float(t_ana[j]) if j < t_ana.size else float("nan")
            return ps, ns

        # ---- una fila por cavidad ------------------------------------- #
        L = [
            f"# Cavidades detectadas por '{d.method}' en el brazo '{arm}'.",
            f"# {len(d.cavities)} detecciones sobre {d.n_frames} frames muestreados.",
            "# SIN AGRUPAR: cada fila es una cavidad en un frame concreto, tal como la",
            "# devolvio el detector. El agrupamiento en sitios esta en ../../consensus/.",
            "#",
            "# frame_muestra : indice dentro de la muestra de este metodo (0-indexado).",
            "#                 Cada metodo muestrea su propio numero de frames, asi que",
            "#                 este indice NO es comparable entre metodos.",
            "# frame_traj    : indice en la trayectoria concatenada del brazo. ESTE si",
            "#                 es comparable entre metodos y con el resto del pipeline.",
            "# t_sim_ps      : tiempo real de simulacion de Amber, para cruzar con md.out.",
            "# t_ana_ns      : tiempo en el eje de analisis del brazo.",
            "# score         : significado PROPIO de este metodo, ver README.md.",
            "# revestimiento : residuos que revisten la cavidad. Es SALIDA del detector.",
            "#",
            "frame_muestra\tframe_traj\tt_sim_ps\tt_ana_ns\tcx\tcy\tcz\t"
            "volumen_A3\tscore\tn_residuos\trevestimiento",
        ]
        for c in d.cavities:
            ps, ns = times(c.frame)
            ftraj = int(idx[c.frame]) if 0 <= c.frame < idx.size else -1
            L.append(
                f"{c.frame}\t{ftraj}\t{ps:.1f}\t{ns:.4f}\t"
                f"{c.center[0]:.3f}\t{c.center[1]:.3f}\t{c.center[2]:.3f}\t"
                f"{c.volume:.2f}\t{c.score:.4f}\t{len(c.lining)}\t"
                + ",".join(str(r) for r in sorted(c.lining)))
        (out / "cavities.tsv").write_text("\n".join(L) + "\n", encoding="utf-8")

        # ---- resumen por frame ---------------------------------------- #
        # mdpocket no detecta por frame: su `frame` es -1 y este resumen no
        # aplica. Escribirlo con ceros seria inventar una serie temporal.
        per_frame = None
        if any(c.frame >= 0 for c in d.cavities):
            nn = np.zeros(d.n_frames)
            vt = np.zeros(d.n_frames)
            vm = np.zeros(d.n_frames)
            for c in d.cavities:
                if 0 <= c.frame < d.n_frames:
                    nn[c.frame] += 1
                    vt[c.frame] += c.volume
                    vm[c.frame] = max(vm[c.frame], c.volume)
            rows = ["# Resumen por frame muestreado.",
                    "# n_cavidades = cuantas cavidades devolvio el detector en ese frame.",
                    "# V_total     = suma de sus volumenes; V_max = la mayor de ellas.",
                    "# Un frame sin ninguna cavidad aparece con ceros, no se omite.",
                    "frame_muestra\tframe_traj\tt_sim_ps\tt_ana_ns\t"
                    "n_cavidades\tV_total_A3\tV_max_A3"]
            for i in range(d.n_frames):
                ps, ns = times(i)
                ftraj = int(idx[i]) if i < idx.size else -1
                rows.append(f"{i}\t{ftraj}\t{ps:.1f}\t{ns:.4f}\t"
                            f"{int(nn[i])}\t{vt[i]:.2f}\t{vm[i]:.2f}")
            (out / "per_frame.dat").write_text("\n".join(rows) + "\n", encoding="utf-8")
            per_frame = np.vstack([nn, vt, vm])
        self.per_frame[arm][d.method] = per_frame

        # ---- participacion por residuo -------------------------------- #
        # Fraccion del ensemble en que el residuo reviste ALGUNA cavidad. Es la
        # unica magnitud comparable entre metodos, pero NO se calcula igual en
        # todos, y ahi esta el detalle que hay que respetar:
        #
        #   - los detectores POR FRAME cuentan en cuantos frames distintos
        #     aparecio el residuo revistiendo algo, sobre su propia muestra;
        #   - mdpocket no tiene frames: sus cavidades traen `mean_frequency`,
        #     la fraccion del ensemble en que ese bolsillo estaba abierto, y esa
        #     ES su participacion.
        #
        # Contar frames para mdpocket daba 1/2000 para TODOS sus residuos -su
        # unico "frame" es el -1-, o sea un perfil plano en cero: el panel A de
        # su figura salia vacio y parecia que mdpocket no ve nada.
        prof = np.zeros(n_res + 1)
        per_frame_method = any(c.frame >= 0 for c in d.cavities)
        if per_frame_method:
            seen: dict[int, set] = {}
            for c in d.cavities:
                for r in set(c.lining):
                    if 1 <= r <= n_res:
                        seen.setdefault(r, set()).add(c.frame)
            denom = max(1, d.n_frames)
            for r, fr in seen.items():
                prof[r] = len(fr) / denom
            how = (f"fraccion de los {d.n_frames} frames muestreados por "
                   f"'{d.method}' en que el residuo reviste alguna cavidad")
        else:
            for c in d.cavities:
                f_ = float(c.extra.get("mean_frequency", 0.0))
                for r in set(c.lining):
                    if 1 <= r <= n_res:
                        prof[r] = max(prof[r], f_)
            how = (f"frecuencia de ocupacion del mapa de '{d.method}': la mayor, "
                   f"entre los bolsillos que reviste ese residuo. NO se cuenta "
                   f"por frames porque este metodo no detecta por frame")
        self.profiles[arm][d.method] = prof
        pl = ["# Participacion de cada residuo en las cavidades de este metodo.",
              f"# frac_frames = {how}.",
              "# Es la magnitud comparable entre metodos, pero no se calcula igual en",
              "# todos: los que detectan por frame cuentan frames y los que devuelven un",
              "# mapa sobre el ensemble usan su frecuencia. Ver README.md.",
              "residuo\tfrac_frames"]
        for r in range(1, n_res + 1):
            pl.append(f"{r}\t{prof[r]:.4f}")
        (out / "residue_participation.dat").write_text("\n".join(pl) + "\n",
                                                       encoding="utf-8")

        # ---- ficheros nativos ----------------------------------------- #
        nat = ensure_dir(out / "native")
        self._natives(arm, d, nat)
        if d.method in ("grid", "voronoi"):
            self._centers_pdb(d, nat / "centros.pdb")

        # ---- README del metodo ---------------------------------------- #
        (out / "README.md").write_text(self._readme(arm, d), encoding="utf-8")

    # ------------------------------------------------------------------ #

    def _natives(self, arm: str, d, nat: Path):
        """
        Copia a un sitio duradero los ficheros que produjo el programa original.

        Viven en `scratch/`, que es borrable por definicion: si el usuario limpia
        el scratch pierde justamente lo que le permitiria comprobar el resultado
        a mano. Se copian, no se enlazan, por eso mismo.
        """
        # scratch puede estar redirigido fuera de results (resources.scratch):
        # SIEMPRE via cfg.scratch_dir, nunca reconstruyendo la ruta a mano.
        src = self.cfg.scratch_dir / "pockets" / arm / d.method
        if d.method == "mdpocket":
            wanted = ["mdpout_freq.dx", "mdpout_dens.dx", "mdpout_freq_iso_0_5.pdb",
                      "mdpout_dens_iso_8.pdb", "mdpout_all_atom_pdensities.pdb"]
            ref = next(iter(src.glob("*_ref.pdb")), None) if src.is_dir() else None
            copied = []
            for w in wanted:
                p = src / w
                if p.is_file():
                    shutil.copyfile(p, nat / w)
                    copied.append(w)
            if ref is not None and ref.is_file():
                shutil.copyfile(ref, nat / "referencia.pdb")
            if copied:
                self._pymol_script(nat.parent / "ver_en_pymol.pml", copied,
                                   ref is not None)
        elif d.method == "pocketminer":
            base = self.cfg.stage_dir("08_pockets") / arm / "pocketminer"
            for w in ("residue_scores.npy", "residue_scores_mean.dat"):
                p = base / w
                if p.is_file():
                    shutil.copyfile(p, nat / w)
            if d.residue_scores is not None and d.residue_scores.size:
                s = np.asarray(d.residue_scores)
                hdr = ("# Matriz cruda de PocketMiner: una fila por instantanea "
                       "muestreada,\n# una columna por residuo. Valores 0-1.\n"
                       "# " + "\t".join(f"res{r}" for r in range(1, s.shape[1] + 1)))
                np.savetxt(nat / "residue_scores.tsv", s, fmt="%.4f",
                           delimiter="\t", header=hdr, comments="")

    def _centers_pdb(self, d, path: Path):
        """Centros de las cavidades como pseudoatomos, para cargarlos en PyMOL."""
        lines = ["REMARK  Centros de las cavidades detectadas, como pseudoatomos.",
                 "REMARK  El campo B lleva el volumen en A^3 y el numero de residuo",
                 "REMARK  lleva el frame de la muestra, para poder filtrar en PyMOL:",
                 "REMARK    spectrum b, blue_red, centros     # colorear por volumen",
                 "REMARK    select f0, centros and resi 0     # solo el primer frame"]
        for i, c in enumerate(d.cavities[:99999], 1):
            b = min(999.99, float(c.volume))
            resi = max(0, min(9999, int(c.frame)))
            lines.append(
                f"HETATM{i % 100000:5d}  C   CAV X{resi:4d}    "
                f"{c.center[0]:8.3f}{c.center[1]:8.3f}{c.center[2]:8.3f}"
                f"  1.00{b:6.2f}           C")
        lines.append("END")
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def _pymol_script(self, path: Path, copied: list[str], has_ref: bool):
        L = ["# Mapas de mdpocket sobre la estructura de referencia.",
             "#   pymol ver_en_pymol.pml",
             "#",
             "# El mapa esta en el marco de la referencia sobre la que se alineo la",
             "# trayectoria: no lo superpongas a otro PDB sin alinear antes.",
             ""]
        if has_ref:
            L += ["load native/referencia.pdb, ref",
                  "hide everything, ref", "show cartoon, ref",
                  "color grey80, ref", "set cartoon_transparency, 0.35", ""]
        if "mdpout_freq.dx" in copied:
            L += ["# Frecuencia de ocupacion (0-1). El isovalor es el umbral de",
                  "# 'cuanto tiempo tiene que estar abierto para que cuente'.",
                  "load native/mdpout_freq.dx, freq",
                  "isosurface s_freq_50, freq, 0.5",
                  "color marine, s_freq_50",
                  "set transparency, 0.25, s_freq_50",
                  "isosurface s_freq_20, freq, 0.2",
                  "color palecyan, s_freq_20",
                  "set transparency, 0.60, s_freq_20",
                  "# Sube el isovalor para quedarte solo con lo persistente:",
                  "#   isosurface s_freq_80, freq, 0.8", ""]
        if "mdpout_dens.dx" in copied:
            L += ["# Densidad de esferas alfa, SIN normalizar: no es una probabilidad.",
                  "load native/mdpout_dens.dx, dens",
                  "isosurface s_dens, dens, 8.0",
                  "color orange, s_dens",
                  "disable s_dens", ""]
        L += ["bg_color white", "set ray_opaque_background, 1", "orient", ""]
        path.write_text("\n".join(L), encoding="utf-8")

    # ------------------------------------------------------------------ #

    def _readme(self, arm: str, d) -> str:
        doc = METHOD_DOC.get(d.method, {})
        nfr = sum(1 for _ in {c.frame for c in d.cavities if c.frame >= 0})
        vols = np.array([c.volume for c in d.cavities]) if d.cavities else np.array([0.0])
        per_frame = "si" if any(c.frame >= 0 for c in d.cavities) else "no"
        return f"""# `{d.method}` sobre el brazo `{arm}`

Salida CRUDA, sin agrupar y sin filtrar. El agrupamiento en sitios y el
consenso entre metodos estan en `../../consensus/`; esto es lo que ese
consenso recibio como entrada.

## Que es este metodo

{doc.get('que_es', 'Sin documentar.')}

## Que significa su `score`

{doc.get('que_es_el_score', 'Sin documentar.')}

**No compares este `score` con el de otro metodo por su valor.** Son magnitudes
distintas. Solo es comparable el ORDEN que induce dentro de este mismo metodo.

## Que significa su persistencia

{doc.get('que_es_la_persistencia', 'Sin documentar.')}

## Como mirarlo en su forma nativa

{doc.get('como_mirarlo', 'Sin documentar.')}

## Trampas conocidas

{doc.get('trampas', 'Sin documentar.')}

## Lo que hay en este directorio

| fichero | que es |
|---|---|
| `cavities.tsv` | una fila por cavidad y frame, sin agrupar |
| `per_frame.dat` | por frame: cuantas cavidades, volumen total y maximo{' (no aplica a este metodo)' if per_frame == 'no' else ''} |
| `residue_participation.dat` | por residuo, fraccion de frames en que reviste alguna cavidad |
| `native/` | ficheros del programa original, copiados fuera de `scratch/` |

## Cifras de esta corrida

| magnitud | valor |
|---|---|
| frames muestreados | {d.n_frames} |
| detecciones totales | {len(d.cavities)} |
| deteccion por frame | {per_frame} |
| frames con al menos una cavidad | {nfr} |
| volumen: mediana / p90 / max (A^3) | {np.median(vols):.0f} / {np.percentile(vols, 90):.0f} / {vols.max():.0f}{' *(proxy, ver arriba)*' if d.method == 'pocketminer' else ''} |

Los frames muestreados salen de `pockets.n_frames.{d.method}` en el config: cada
metodo muestrea su propio numero, asi que **el numero bruto de detecciones no
es comparable entre metodos**. Lo comparable es la fraccion de frames.
"""

    # ------------------------------------------------------------------ #

    def _index(self, results: dict):
        rows = []
        for arm, dets in results.items():
            for d in dets:
                nfr = len({c.frame for c in d.cavities if c.frame >= 0})
                rows.append(
                    f"| `{arm}` | `{d.method}` | {d.n_frames} | {len(d.cavities)} | "
                    f"{nfr} | [ver](./{arm}/{d.method}/README.md) |")
        (self.outdir / "README.md").write_text(f"""# Salida cruda de cada detector

Un directorio por brazo y por metodo. Cada uno lleva su propio `README.md` que
explica **que significa cada numero en ese metodo concreto**, porque no
significan lo mismo: el `score` de mdpocket es una frecuencia de ocupacion, el
de PocketMiner una probabilidad de red neuronal y el de la rejilla es el propio
volumen.

Esto es lo que el consenso recibio como ENTRADA. Sirve para auditarlo: cuando
`../consensus/global_sites.txt` dice que un sitio lo ven tres metodos, aqui se
ve exactamente que detecto cada uno, en que frames y con que volumen — y que
dicen los que no lo vieron.

## Lo que hay

| brazo | metodo | frames muestreados | detecciones | frames con cavidad | |
|---|---|---|---|---|---|
{chr(10).join(rows)}

## Lo unico que es comparable entre metodos

`residue_participation.dat`: la fraccion de los frames muestreados en que cada
residuo reviste alguna cavidad. Todos los metodos la definen igual y cada uno la
normaliza por su propia muestra, asi que las cuatro curvas se pueden superponer
— es lo que hace la figura `figD5_detector_agreement`.

Todo lo demas (score, volumen absoluto, numero de detecciones) depende de la
implementacion y del numero de frames que muestreo cada metodo. Compararlo
directamente entre metodos produce conclusiones falsas.

## Figuras individuales

Una por metodo, en `../../10_figures/`:

| figura | que ensena |
|---|---|
| `figD1_detector_mdpocket` | lo que ve mdpocket, en sus propios terminos |
| `figD2_detector_pocketminer` | idem PocketMiner |
| `figD3_detector_grid` | idem la rejilla |
| `figD4_detector_voronoi` | idem Voronoi |
| `figD5_detector_agreement` | los cuatro perfiles por residuo superpuestos |
""", encoding="utf-8")
