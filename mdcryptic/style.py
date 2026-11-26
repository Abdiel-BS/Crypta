"""
Estilo comun de todas las figuras.

Hereda la estetica de MD_POCKET_ANALYSIS, que era mas legible que la primera
version de este pipeline, y la generaliza a un numero cualquiera de brazos.

Las tres decisiones que gobiernan todo:

1. EL COLOR CODIFICA EL METODO, NO EL FICHERO.  Azul = dinamica SIN boost,
   rojo = dinamica CON boost. Un brazo declarado `kind: gamd` cuyo `md.out`
   demuestre que el boost nunca se aplico se pinta de azul, porque eso es lo
   que contiene. Varios brazos del mismo tipo se distinguen por tono dentro de
   su familia y por la banda de fondo, no por colores arbitrarios.

2. EL EJE DE TIEMPO ES CRONOLOGICO.  Los brazos se colocan uno tras otro en el
   orden en que ocurrieron en la simulacion, separados por una linea de trazos.
   Asi se lee "primero 100 ns de cMD, despues la GaMD" en vez de tener las
   curvas superpuestas desde cero. La discontinuidad se marca explicitamente:
   es un eje de PRESENTACION, no una afirmacion de continuidad fisica.

3. LA LEYENDA NUNCA PISA LOS DATOS.  Va fuera del area de ejes -arriba de la
   figura o a la derecha del panel-, y siempre se deja espacio en el eje Y para
   las anotaciones. Es la razon de que las figuras de la primera version se
   leyeran peor.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors                              # noqa: E402
import matplotlib.pyplot as plt                                  # noqa: E402
import numpy as np                                               # noqa: E402


# --------------------------------------------------------------------------- #
#  paleta
# --------------------------------------------------------------------------- #

C = dict(
    cmd="#1f6fb4",        # dinamica convencional (sin boost)
    gamd="#c8471f",       # dinamica acelerada (con boost)
    pocket="#2e8b57",     # conjunto de interes principal
    resil="#7b3f9e",
    mut="#d98c00",
    site="#2e8b57",
    sw1="#8c564b",
    sw2="#17a2b8",
    ploop="#555555",
    grey="#8a8a8a",
    ref="#e31a1c",        # referencia / mutacion
    metal="#9467bd",
    ok="#2e8b57",
    warn="#d98c00",
    bad="#c8471f",
)

# tonos dentro de cada familia, para varios brazos del mismo tipo
_SHADES = {
    "cmd":  ["#1f6fb4", "#5a9bd4", "#0d4f86", "#8ec1e8"],
    "gamd": ["#c8471f", "#e0805c", "#8f2f11", "#f0a98d"],
}

REGION_COLORS = [C["sw1"], C["sw2"], C["ploop"], "#6a51a3", "#31a354", "#756bb1"]


def setup(dpi: int = 300):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.titlesize": 10, "axes.labelsize": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": .25, "grid.linewidth": .5,
        "legend.frameon": False, "legend.fontsize": 8,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "figure.dpi": 120, "savefig.dpi": dpi,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.06,
        "figure.facecolor": "white",
    })


def lighten(color: str, f: float = 0.5) -> str:
    """Aclara un color mezclandolo con blanco. f=0 devuelve el original."""
    r, g, b = mcolors.to_rgb(color)
    return mcolors.to_hex((r + (1 - r) * f, g + (1 - g) * f, b + (1 - b) * f))


# --------------------------------------------------------------------------- #
#  brazos: tipo efectivo y color
# --------------------------------------------------------------------------- #

def arm_kind(arm: str, provenance=None, cfg=None) -> str:
    """
    Tipo EFECTIVO de un brazo: 'gamd' si sus frames llevan boost, 'cmd' si no.

    Se decide por lo que declara el `md.out`, no por la etiqueta del config: un
    brazo puede estar declarado `kind: gamd` y contener MD convencional si la
    corrida murio dentro de la ventana `ntcmd` y el boost nunca se aplico. Lo
    que se pinta es lo que hay.
    """
    if provenance is not None and arm in getattr(provenance, "arms", {}):
        ai = provenance.arms[arm]
        boosted = [s.mdout.has_boost for s in ai.segments
                   if s.mdout is not None and s.mdout.exists]
        if boosted:
            return "gamd" if any(boosted) else "cmd"
        return ai.kind
    if cfg is not None and arm in cfg.arms:
        return cfg.arms[arm].kind
    return "cmd"


@dataclass
class ArmStyle:
    key: str
    kind: str                 # 'cmd' | 'gamd'
    color: str
    label: str                # etiqueta larga para leyendas
    short: str                # etiqueta corta para bandas
    x0: float = 0.0           # inicio en el eje de presentacion (ns)
    x1: float = 0.0           # fin
    t: np.ndarray = field(default_factory=lambda: np.array([]))


class Timeline:
    """
    Eje de presentacion cronologico.

    Coloca los brazos consecutivos en el orden en que ocurrieron -por el tiempo
    de simulacion real de su primer frame-, de modo que un estudio de 100 ns de
    cMD seguidos de 237 ns de GaMD se lea de izquierda a derecha como ocurrio.

    Es un eje de PRESENTACION. Entre dos brazos puede haber un salto real de
    cientos de ns, o un cambio de Hamiltoniano: por eso la frontera se dibuja
    con una linea de trazos y la figura lo declara al pie. El tiempo de
    simulacion real de cada brazo se conserva en `t_sim_ps` y se puede consultar
    en `02_preprocessing/time_axis_<brazo>.dat`.
    """

    GAP_NS = 0.0     # separacion visual entre brazos (0 = pegados, como Pocket)

    def __init__(self, armdata: dict, provenance=None, cfg=None):
        self.arms: dict[str, ArmStyle] = {}
        order = sorted(
            armdata,
            key=lambda k: (armdata[k].t_sim_ps[0]
                           if getattr(armdata[k], "t_sim_ps", np.array([])).size
                           else 0.0))
        counters = {"cmd": 0, "gamd": 0}
        x = 0.0
        for k in order:
            ad = armdata[k]
            kind = arm_kind(k, provenance, cfg)
            shade = _SHADES[kind][counters[kind] % len(_SHADES[kind])]
            counters[kind] += 1
            n = ad.n_frames
            dur = n * ad.dt_ps / 1000.0
            t = x + np.arange(n) * ad.dt_ps / 1000.0
            lab = (cfg.arms[k].label if (cfg is not None and k in cfg.arms
                                         and cfg.arms[k].label) else k)
            self.arms[k] = ArmStyle(
                key=k, kind=kind, color=shade,
                label=f"{k}  ·  {lab}",
                short=f"{k}\n{'GaMD' if kind == 'gamd' else 'cMD'}",
                x0=x, x1=x + dur, t=t)
            x += dur + self.GAP_NS
        self.total = x

    def __getitem__(self, k) -> ArmStyle:
        return self.arms[k]

    def __iter__(self):
        return iter(self.arms.values())

    def __contains__(self, k):
        return k in self.arms

    def t(self, arm: str, n: int | None = None, offset: int = 0) -> np.ndarray:
        """Eje de presentacion del brazo, opcionalmente recortado a n puntos."""
        a = self.arms[arm]
        tt = a.t[offset:]
        return tt[:n] if n is not None else tt

    def color(self, arm: str) -> str:
        return self.arms[arm].color

    # ------------------------------------------------------------------ #

    def decorate(self, ax, bands: bool = True, labels: bool = True,
                 label_y: float = 1.02, fontsize: float = 7.5):
        """Bandas de fondo, fronteras entre brazos y etiquetas por brazo."""
        for a in self:
            if bands:
                ax.axvspan(a.x0, a.x1, color=a.color, alpha=.055, lw=0, zorder=0)
            if a.x0 > 0:
                ax.axvline(a.x0, color="k", ls="--", lw=.8, zorder=1)
        if labels:
            # Un brazo estrecho no tiene sitio para su etiqueta centrada: se
            # escalona en altura y se le anade una guia, en vez de dejar que se
            # solape con la del brazo vecino.
            narrow = [a for a in self if (a.x1 - a.x0) < .10 * max(self.total, 1e-9)]
            level = 0
            for a in self:
                dy = 0.0
                if a in narrow:
                    # El escalonado empieza en 1, no en 0: con `level % 2` el
                    # PRIMER brazo estrecho se quedaba a la misma altura que su
                    # vecino ancho, que es justo el caso que hay que separar
                    # -un brazo de 4 ns pegado a uno de 100-. Solo se escalonaba
                    # a partir del segundo estrecho, si es que habia otro.
                    dy = 0.075 * (level % 2 + 1)
                    level += 1
                ax.text((a.x0 + a.x1) / 2, label_y + dy,
                        f"{a.key}  ({'GaMD' if a.kind == 'gamd' else 'cMD'})",
                        transform=ax.get_xaxis_transform(), ha="center",
                        va="bottom", fontsize=fontsize, color=a.color,
                        fontweight="bold", clip_on=False)
                if dy:
                    ax.plot([(a.x0 + a.x1) / 2] * 2, [label_y + dy, label_y],
                            transform=ax.get_xaxis_transform(), color=a.color,
                            lw=.7, clip_on=False)
        ax.set_xlim(0, self.total)

    def kind_handles(self):
        """Handles de leyenda por TIPO, no por brazo: dos entradas, no N."""
        from matplotlib.lines import Line2D
        h, l = [], []
        kinds = {a.kind for a in self}
        if "cmd" in kinds:
            h.append(Line2D([], [], color=C["cmd"], lw=2.2))
            l.append("dinamica convencional (sin boost)")
        if "gamd" in kinds:
            h.append(Line2D([], [], color=C["gamd"], lw=2.2))
            l.append("dinamica acelerada (GaMD, con boost)")
        h.append(Line2D([], [], color="k", ls="--", lw=.9))
        l.append("frontera entre brazos: NO hay continuidad fisica garantizada")
        return h, l


# --------------------------------------------------------------------------- #
#  utilidades de dibujo
# --------------------------------------------------------------------------- #

def smooth(y: np.ndarray, n_target: int = 200) -> tuple[np.ndarray, int]:
    """Media movil con ventana proporcional a la longitud de la serie."""
    y = np.asarray(y, dtype=float)
    w = max(1, y.size // max(1, n_target))
    if w <= 1:
        return y, 1
    return np.convolve(y, np.ones(w) / w, "valid"), w


def trace(ax, t, y, color, label=None, raw_alpha=.30, lw_raw=.35, lw=1.4):
    """
    Serie temporal al estilo de MD_POCKET_ANALYSIS: el dato crudo fino y
    transparente debajo, la media movil gruesa encima.

    Se dibujan los dos porque contestan cosas distintas: el crudo muestra la
    amplitud real de la fluctuacion, que una media movil esconde; la media
    muestra la tendencia, que el crudo ahoga en ruido.
    """
    y = np.asarray(y, dtype=float)
    n = min(len(t), y.size)
    t, y = np.asarray(t)[:n], y[:n]
    ax.plot(t, y, lw=lw_raw, color=color, alpha=raw_alpha, zorder=2)
    sm, w = smooth(y)
    if w > 1:
        ax.plot(t[w - 1:][:sm.size], sm, lw=lw, color=color, zorder=3, label=label)
    else:
        ax.plot(t, y, lw=lw, color=color, zorder=3, label=label)
    return y


def side_hist(ax, series: dict, colors: dict, bins: int = 60,
              stats_box: bool = True, fontsize: float = 7.2):
    """
    Histograma horizontal lateral, un color por brazo, con la caja de medias.

    Comparte los bins entre brazos: si cada uno usara los suyos, dos
    distribuciones distintas podrian parecer iguales.
    """
    vals = [np.asarray(v, dtype=float) for v in series.values() if len(v)]
    vals = [v[np.isfinite(v)] for v in vals]
    vals = [v for v in vals if v.size]
    if not vals:
        return
    lo = min(v.min() for v in vals)
    hi = max(v.max() for v in vals)
    if hi <= lo:
        hi = lo + 1e-6
    edges = np.linspace(lo, hi, bins)
    for k, v in series.items():
        v = np.asarray(v, dtype=float)
        v = v[np.isfinite(v)]
        if not v.size:
            continue
        ax.hist(v, bins=edges, orientation="horizontal", color=colors[k],
                alpha=.50, density=True, lw=0)
    ax.set_yticklabels([])
    ax.set_xticks([])
    ax.grid(False)
    if stats_box:
        txt = "\n".join(
            f"{k[:11]:<11s}{np.nanmean(v):6.2f}±{np.nanstd(v):.2f}"
            for k, v in series.items() if len(v))
        ax.text(.97, .985, txt, transform=ax.transAxes, ha="right", va="top",
                fontsize=fontsize, family="monospace")


def percentile_box(ax, series: dict, fontsize: float = 7.4):
    """Tabla monoespaciada de percentiles. Sustituye a una leyenda cargada."""
    ax.axis("off")
    txt = f"{'':<12s}{'p5':>6s}{'p50':>7s}{'p95':>7s}{'max':>7s}\n"
    for k, v in series.items():
        v = np.asarray(v, dtype=float)
        v = v[np.isfinite(v)]
        if not v.size:
            continue
        txt += (f"{k[:12]:<12s}{np.percentile(v, 5):6.2f}"
                f"{np.percentile(v, 50):7.2f}{np.percentile(v, 95):7.2f}"
                f"{v.max():7.2f}\n")
    ax.text(0, .5, txt, family="monospace", fontsize=fontsize, va="center")


def shade_regions(ax, regions: dict, y_text: float = .015, fontsize: float = 7.2,
                  alpha: float = .13):
    """Sombrea las regiones funcionales del config sobre un eje de residuos."""
    import re
    for (name, mask), col in zip(regions.items(), REGION_COLORS * 4):
        m = re.findall(r"(\d+)\s*-\s*(\d+)", mask)
        spans = [(int(a), int(b)) for a, b in m] or \
                [(int(x), int(x)) for x in re.findall(r"(\d+)", mask)]
        for i, (lo, hi) in enumerate(spans):
            ax.axvspan(lo - .5, hi + .5, color=col, alpha=alpha, lw=0, zorder=0)
            if i == 0:
                ax.text((lo + hi) / 2, y_text, name, ha="center", va="bottom",
                        fontsize=fontsize, color=col, fontweight="bold",
                        transform=ax.get_xaxis_transform(), zorder=1)


def panel_title(ax, letter: str, text: str, fontsize: float = 9.5,
                pad: float | None = None):
    """
    Titulo de panel. `pad` sube el titulo para dejar sitio a las etiquetas de
    brazo que `Timeline.decorate` dibuja justo encima del eje: sin ese hueco los
    dos textos se pisan, que es el defecto mas visible de la version anterior.
    """
    ax.set_title(f"{letter}  |  {text}", loc="left", fontweight="bold",
                 fontsize=fontsize, pad=(pad if pad is not None else 6.0))


def headroom(ax, frac: float = .18):
    """Deja espacio arriba para etiquetas y leyendas, para que no pisen datos."""
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + (hi - lo) * frac)


def _above(fig, inches: float) -> float:
    """
    Coordenada Y en unidades de figura que queda `inches` por encima del borde.

    Se calcula asi y no con un valor fijo porque las figuras de este pipeline
    van de 3 a 25 pulgadas de alto: un `y=1.05` deja un dedo de hueco en una
    figura baja y un palmo en una alta. Con una separacion constante en
    pulgadas, todas las figuras quedan igual de compactas arriba.
    """
    h = fig.get_size_inches()[1]
    return 1.0 + inches / max(h, 1e-6)


def fig_legend(fig, handles, labels, ncol: int = 3, inches: float = .28,
               fontsize: float = 8.5, y: float | None = None):
    """Leyenda de figura, SIEMPRE fuera del area de ejes."""
    fig.legend(handles, labels, loc="upper center", ncol=ncol,
               bbox_to_anchor=(.5, y if y is not None else _above(fig, inches)),
               fontsize=fontsize, frameon=False)


def suptitle(fig, n, text: str, sub: str = "", inches: float = .62,
             y: float | None = None):
    t = f"Figura {n}  |  {text}"
    if sub:
        t += f"\n{sub}"
    fig.suptitle(t, y=(y if y is not None else _above(fig, inches)),
                 fontsize=11.5, fontweight="bold")
