"""Shared style and helpers for all book figures.

Every figure is saved as an SVG whose text is kept as editable <text>
elements (svg.fonttype = 'none'), so labels can be changed in Inkscape,
Illustrator or any text editor. Re-run `python make_all.py` to regenerate.
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Circle
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, ".."))
REGISTRY = os.path.join(OUT, "figures.json")

plt.rcParams.update({
    "svg.fonttype": "none",          # keep text editable
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 10,
    "axes.labelsize": 10,
    "legend.fontsize": 9,
    "legend.frameon": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 100,
    "lines.linewidth": 1.8,
    "mathtext.fontset": "dejavusans",
})

# Colour-blind-friendly palette (Okabe–Ito)
C = {
    "blue": "#0072B2", "orange": "#E69F00", "green": "#009E73",
    "red": "#D55E00", "purple": "#CC79A7", "sky": "#56B4E9",
    "yellow": "#F0E442", "black": "#000000", "grey": "#7F7F7F",
}
CYCLE = [C["blue"], C["orange"], C["green"], C["red"], C["purple"], C["sky"]]
plt.rcParams["axes.prop_cycle"] = matplotlib.cycler(color=CYCLE)

_registry = []


def figure(w=5.0, h=3.2, **kw):
    return plt.subplots(figsize=(w, h), **kw)


def save(fig, name, chapter, anchor, caption):
    """Save `fig` as figures/<name>.svg (editable) and figures/<name>.png (300 dpi),
    and register it for insertion. Chapters reference the figure without an
    extension; each output format picks SVG or PNG (see _quarto.yml).

    chapter: chapter file name (e.g. '01-concepts-and-laws.qmd')
    anchor:  exact heading line after whose section the figure is inserted
    caption: figure caption (Markdown)
    """
    fig.tight_layout()
    path = os.path.join(OUT, f"{name}.svg")
    fig.savefig(path, format="svg", bbox_inches="tight")
    fig.savefig(os.path.join(OUT, f"{name}.png"), format="png", dpi=300, bbox_inches="tight",
                facecolor="white")
    plt.close(fig)
    _registry.append({"name": name, "chapter": chapter, "anchor": anchor,
                      "caption": caption})


def write_registry():
    existing = []
    if os.path.exists(REGISTRY):
        with open(REGISTRY) as f:
            existing = json.load(f)
    names = {r["name"] for r in _registry}
    merged = [r for r in existing if r["name"] not in names] + _registry
    with open(REGISTRY, "w") as f:
        json.dump(merged, f, indent=1, ensure_ascii=False)


# ---------- diagram helpers -------------------------------------------------

def blank(w=5.0, h=3.0, xlim=(0, 10), ylim=(0, 6)):
    fig, ax = plt.subplots(figsize=(w, h))
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig, ax


def box(ax, x, y, text, w=1.6, h=0.8, fc="#EAF2FB", ec=C["blue"], fs=10):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h,
                                boxstyle="round,pad=0.05", fc=fc, ec=ec, lw=1.4))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs)


def node(ax, x, y, text, r=0.45, fc="#EAF2FB", ec=C["blue"], fs=10):
    ax.add_patch(Circle((x, y), r, fc=fc, ec=ec, lw=1.4))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs)


def arrow(ax, p, q, text=None, color="black", rad=0.0, fs=9, off=(0, 0.25),
          lw=1.4, style="-|>", shrink=14):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=12,
                                 color=color, lw=lw,
                                 connectionstyle=f"arc3,rad={rad}",
                                 shrinkA=shrink, shrinkB=shrink))
    if text:
        mx, my = (p[0] + q[0]) / 2 + off[0], (p[1] + q[1]) / 2 + off[1]
        ax.text(mx, my, text, ha="center", va="center", fontsize=fs, color=color)


def smooth_landscape(xs, ys, n=400):
    """Smooth curve through key points (minima and maxima) with cosine blends."""
    x = np.linspace(xs[0], xs[-1], n)
    y = np.empty_like(x)
    for i in range(len(xs) - 1):
        m = (x >= xs[i]) & (x <= xs[i + 1])
        t = (x[m] - xs[i]) / (xs[i + 1] - xs[i])
        y[m] = ys[i] + (ys[i + 1] - ys[i]) * (1 - np.cos(np.pi * t)) / 2
    return x, y


def gillespie(x0, stoich, props, tmax, rng, max_steps=2_000_000):
    """Simple Gillespie direct method. props(x) -> array of propensities."""
    t, x = 0.0, np.array(x0, dtype=float)
    T, X = [0.0], [x.copy()]
    for _ in range(max_steps):
        a = props(x)
        a0 = a.sum()
        if a0 <= 0:
            break
        t += rng.exponential(1 / a0)
        if t > tmax:
            break
        j = np.searchsorted(np.cumsum(a), rng.uniform() * a0)
        x = x + stoich[j]
        T.append(t)
        X.append(x.copy())
    T.append(tmax)
    X.append(x.copy())
    return np.array(T), np.array(X)
