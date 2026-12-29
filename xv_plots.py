# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Drawing functions shared by the screen and by the exported figures."""
from __future__ import annotations

import re
from dataclasses import dataclass, field as _field, replace as _replace
from functools import lru_cache

import matplotlib
import numpy as np
from matplotlib import font_manager
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties
from matplotlib.markers import MarkerStyle
from matplotlib.path import Path
from matplotlib.textpath import TextPath
from matplotlib.patches import Rectangle
from matplotlib.transforms import Affine2D
from matplotlib.ticker import Locator, AutoMinorLocator, LogLocator, MaxNLocator, MultipleLocator, NullFormatter, NullLocator

from xv_colors import PALETTES, curve_colors
from xv_core import angle_of, q_of
from xv_model import density_profile

BLUE, RED, INK, GRAY, PALE = "#1F5FA8", "#C4401F", "#1E2329", "#7A828D", "#B9C2CC"

_installed = {f.name for f in font_manager.fontManager.ttflist}
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = [
    f for f in ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans") if f in _installed]
matplotlib.rcParams["mathtext.default"] = "regular"
matplotlib.rcParams["axes.unicode_minus"] = True
matplotlib.rcParams["svg.fonttype"] = "none"   # text stays editable
matplotlib.rcParams["pdf.fonttype"] = 42


@dataclass
class Axis:
    """User settings of one axis, None = automatic."""
    lo: float | None = None
    hi: float | None = None
    step: float | None = None
    minor: int | None = None   # minor ticks between two major ticks
    title: str = ""            # own text of the axis, "" = automatic
    major_dir: str = ""        # "in", "out", "none"; "" = automatic (in)
    minor_dir: str = ""

    def look(self):
        """Without the range: the part that is worth keeping for the next time"""
        return Axis(None, None, None, self.minor, self.title, self.major_dir, self.minor_dir)


# The symbols of Origin, with their numbers there (LabTalk: set -k). STROKES have no inside
SHAPES = {"s": 1, "o": 2, "^": 3, "v": 4, "D": 5, "<": 15, ">": 16, "h": 17, "*": 18, "p": 19}
STROKES = {"+": 6, "x": 7, "a": 8, "_": 9, "|": 10}
# what is inside a symbol (set -kf): filled, empty, a dot, +, ×, − or |, or one half filled
FILLS = {"solid": 0, "open": 1, "dot": 2, "+": 4, "x": 5, "-": 6, "|": 7, "top": 8, "right": 9, "bottom": 10, "left": 11}


@dataclass
class Mark:
    """How the curves of one kind of plot are drawn: the tab Lines and symbols of the window Graph properties"""
    plot: str = "line"         # "line", "scatter" or "both"
    symbol: str = "o"          # one of SHAPES or STROKES
    fill: str = "solid"        # one of FILLS
    each: bool = False         # the next symbol for every curve
    size: float = 4            # of the symbols, points
    edge: float = 0            # of the symbols, points. 0 = automatic
    every: int = 0             # 1 = a symbol at every point, 5 = at one of five points, 0 = automatic
    width: float = 0           # of the line, points. 0 = as in the Export window

    @property
    def rim(self):
        """Thickness of the edge in points. The automatic one grows with the symbol"""
        return self.edge or min(1.5, 0.3 + 0.16 * self.size)


# kind of plot: its usual look. "rcfit": the measured points of one rocking curve with its fit
MARKS = {"xrd": Mark(size=3), "xrr": Mark(size=3), "rc": Mark(size=3), "rcfit": Mark("scatter", size=2, every=1), "phi": Mark(size=3), "fft": Mark(size=3)}


@dataclass
class Style:
    """Defaults for exported figures."""
    width_mm: float = 80
    height_mm: float = 60
    label_pt: float = 18
    tick_pt: float = 12
    frame_lw: float = 2
    line_lw: float = 1.5
    dpi: int = 600
    fmt: str = "tiff"
    data_color: str = BLUE
    fit_color: str = RED
    axes: dict = _field(default_factory=dict)      # axis name: Axis
    marks: dict = _field(default_factory=dict)     # kind of plot: Mark, only those the user has changed
    small: float = 1          # symbols of the small plots on the screen, compared with their size in points
    frame: bool = False       # width_mm and height_mm are those of the frame of the axes, not of the whole figure

    def mark(self, kind, own=None):
        """own: the settings of one file, {field of Mark: value}"""
        return _replace(self.marks.get(kind) or MARKS[kind], **(own or {}))

    @property
    def size_in(self):
        return self.width_mm / 25.4, self.height_mm / 25.4


def replace_size(st, width_mm, height_mm):
    return _replace(st, width_mm=width_mm, height_mm=height_mm)


SCREEN = Style(label_pt=12, tick_pt=10, frame_lw=1.2, line_lw=1.3)
SCREEN_SMALL = Style(label_pt=9, tick_pt=8, frame_lw=1.0, line_lw=1.0, small=0.75)


@dataclass
class Marks:
    """The calculated pattern of a crystal structure"""
    name: str
    color: str
    lines: tuple                    # ((2θ, strength in %, hkl), ...)
    curve: tuple | None = None      # (2θ, intensity)


@dataclass
class View:
    """What to show for one kind of data."""
    scale: str = "log"         # "log", "lin", "sqrt", "q4" (XRR: intensity times q⁴)
    x: str = "angle"           # "angle", "q", "center" (rocking curves: distance from the center)
    norm: bool = True          # comparisons: every curve has height 1
    offset: float = 0          # comparisons: decades (log) or heights (linear) between the curves
    fit: bool = True
    labels: bool = True        # single scans: position at every peak
    tags: bool = False         # comparisons: position at every peak of every curve
    all_refs: bool = False     # reference lines also where the scan has no peak
    refs: tuple = ()           # [(text, d in Å), ...]
    phases: tuple = ()         # crystal structures to compare with: (Marks, ...)


AXIS = {"2T": "2θ (°)", "OM": "ω (°)", "PHI": "φ (°)", "CHI": "χ (°)"}
KIND = {"XRD": "xrd", "XRR": "xrr", "RC": "rc", "PHI": "phi"}


# --------------------------------------------------------------------------
# From results to plotted numbers
# --------------------------------------------------------------------------
def shown_x(r, view, x):
    if view.x == "q" and r.kind in ("XRD", "XRR"):
        return q_of(x, r.lam)
    if view.x == "center" and r.kind == "RC":
        c = r.params["center"]
        return x - (c if c == c else r.x[int(np.argmax(r.y))])
    return np.asarray(x, float)


def to_angle(r, view, x):
    """The angle of a place in the plot."""
    if view.x == "q" and r.kind in ("XRD", "XRR"):
        return 2 * np.degrees(np.arcsin(np.clip(x * r.lam / (4 * np.pi), -1, 1)))
    return x


class From(Locator):
    """Ticks of another locator, but only from a value on: below it are the lines of the crystal structures"""
    def __init__(self, base, low):
        self.base, self.low = base, low

    def set_axis(self, axis):
        super().set_axis(axis)
        self.base.set_axis(axis)

    def __call__(self):
        return [v for v in self.base() if v >= self.low]

    def tick_values(self, vmin, vmax):
        return [v for v in self.base.tick_values(vmin, vmax) if v >= self.low]


def curve_of(r):
    """The intensity that is drawn as the curve: smoothed, if smoothing is on"""
    return r.y if r.smooth is None else r.smooth


def times_q4(r, x, y):
    """Intensity × (q/qc)⁴ above the critical angle, unchanged below it"""
    q, tc = q_of(x, r.lam), r.params.get("tc", np.nan)
    qc = q_of(tc, r.lam) if tc == tc else q[len(q) // 20]
    return y * np.maximum(q / qc, 1) ** 4


def factor(r, view, i=0, compare=False):
    """(times, plus): how the intensity of curve number i is moved in a comparison"""
    y = curve_of(r)
    y = times_q4(r, r.x, y) if view.scale == "q4" and r.kind == "XRR" else y
    top = float(y.max()) if len(y) and y.max() > 0 else 1.0
    k = 1 / top if compare and view.norm else 1.0
    if not compare or not view.offset:
        return k, 0.0
    if view.scale == "sqrt":                     # the distance is counted in the drawn height, see shown_y
        return k, view.offset * i * np.sqrt(top * k)
    return (k, view.offset * i * top * k) if view.scale == "lin" else (k * 10 ** (view.offset * i), 0.0)


def shown_y(r, view, x, y, move=(1.0, 0.0)):
    if view.scale == "q4" and r.kind == "XRR":
        y = times_q4(r, x, y)
    if view.scale == "sqrt":
        y = np.asarray(y, float) * move[0]
        return (root(y) + move[1]) ** 2 if move[1] else y
    y = np.asarray(y, float) * move[0] + move[1]
    if view.scale != "lin":                      # zero counts sit just below the smallest value
        low = r.y * move[0] if r.smooth is not None else y
        low = low[low > 0].min() / (2 if r.smooth is None else 10) if (low > 0).any() else 1e-12
        y = np.maximum(y, low if view.scale == "log" and r.smooth is not None else y[y > 0].min() / 2 if (y > 0).any() else 1e-12)
    return y


def root(y):
    y = np.asarray(y, float)
    return np.sign(y) * np.sqrt(np.abs(y))


def stretch(ax, room, below=0.0):
    """More empty height above (and below) the curves: shares of the new height, right for every scale"""
    t = ax.yaxis.get_transform()
    lo, hi = t.transform(np.array(ax.get_ylim(), float))
    full = (hi - lo) / max(1 - room - below, 0.05)
    lo, hi = lo - below * full, lo - below * full + full
    ax.set_ylim(*t.inverted().transform(np.array([lo, hi])))


def y_label(results, view, compare):
    if view.scale == "q4" and results[0].kind == "XRR":
        return "I × q$^4$ (a.u.)"
    units = {r.unit for r in results}
    if compare and (view.norm or view.offset) or len(units) > 1 or not next(iter(units)):
        return "Intensity (a.u.)"
    return f"Intensity ({next(iter(units))})"


def x_label(results, view):
    r = results[0]
    if view.x == "q" and r.kind in ("XRD", "XRR"):
        return "q (Å$^{-1}$)"
    text = AXIS.get(r.axis, "Angle (°)") if len({x.axis for x in results}) == 1 else "Angle (°)"
    return "Δ" + text if view.x == "center" and r.kind == "RC" and text != "Angle (°)" else text


def plain(text):
    """Subscripts as math text, because not every font has the small digits. Typed text: H_{2}O and cm^{-1} work too"""
    text = re.sub(r"(?<!\\)([_^])\{([^{}$]+)\}", r"$\1{\2}$", text) if "$" not in text else text
    return re.sub(r"[₀-₉]+(?:\.[₀-₉]+)?", lambda m: "$_{" + "".join("." if c == "." else str(ord(c) - 0x2080) for c in m[0]) + "}$", text)


def flat(text):
    """Text without the signs for small letters: for tables, and to guess its width"""
    return re.sub(r"[_^]\{([^{}]*)\}", r"\1", text.replace("$", ""))


@lru_cache(maxsize=None)
def symbol(shape, fill="solid"):
    """The marker of matplotlib for a symbol of Origin"""
    if shape in STROKES:
        return MarkerStyle((8, 2, 0) if shape == "a" else shape)
    if FILLS[fill] < 2:
        return MarkerStyle(shape)
    if FILLS[fill] > 7:
        return MarkerStyle(shape, fill)
    edge = MarkerStyle(shape)
    edge = edge.get_path().transformed(edge.get_transform())
    corners = edge.to_polygons()[0]
    a, b = corners, np.roll(corners, -1, axis=0)
    middle = corners[:-1].mean(axis=0) if np.allclose(corners[0], corners[-1]) else corners.mean(axis=0)

    def rim(angle):
        """Where a line from the middle in this direction leaves the symbol"""
        d, e = np.array([np.cos(angle), np.sin(angle)]), b - a
        with np.errstate(all="ignore"):
            det = d[0] * -e[:, 1] + d[1] * e[:, 0]
            v = a - middle
            t, u = (-v[:, 0] * e[:, 1] + v[:, 1] * e[:, 0]) / det, (d[0] * v[:, 1] - d[1] * v[:, 0]) / det
        return middle + d * max(t[(u >= -1e-9) & (u <= 1 + 1e-9) & (t > 0) & np.isfinite(t)])
    if fill == "dot":
        inside = [Path.unit_circle().transformed(Affine2D().scale(0.02).translate(*middle))]
    else:
        inside = [Path([rim(np.radians(k + 180)), rim(np.radians(k))]) for k in {"+": (0, 90), "x": (45, 135), "-": (0,), "|": (90,)}[fill]]
    path = Path.make_compound_path(edge, *inside)
    return MarkerStyle(path, transform=Affine2D().scale(2 * np.abs(path.vertices).max()))        # matplotlib makes it 1 wide: back to its size


def next_symbol(shape, i):
    """The symbol of curve i, when every curve has its own and the first one has this shape"""
    row = list(SHAPES if shape in SHAPES else STROKES)
    return row[(row.index(shape) + i) % len(row)]


def _curve(ax, x, y, st, kind, look, i=0, lw=1.0, **more):
    """One measured curve as a line, as symbols, or both, as set in the window Graph properties.

    look: (color, line style) and perhaps the settings of this file alone. i: number of the curve. lw: width of the line compared with other plots."""
    color, ls, own = (*look, {})[:3]
    m = st.mark(kind, own)
    style = {"color": color, "ls": ls if m.plot != "scatter" else "", "lw": m.width * st.small or st.line_lw * lw}
    shape = fill = ""
    if m.plot != "line":
        shape, fill = next_symbol(m.symbol, i) if m.each and "symbol" not in (own or {}) else m.symbol, m.fill
        # automatic: every point, but on a line only so many that they do not touch, evenly spaced along the curve. As a part of the plot's diagonal
        n = m.every if m.every > 1 else None if m.every or m.plot == "scatter" else 0.035 + 0.006 * m.size
        inside = color if fill == "solid" or FILLS[fill] > 7 else "white"
        style |= {"marker": symbol(shape, fill), "ms": m.size * st.small, "mew": m.rim * st.small,
                  "mec": color, "mfc": inside, "markerfacecoloralt": "white", "markevery": n}
    line, = ax.plot(x, y, **style, **more)
    line.xv_symbol = shape, fill                          # for Origin
    ax.xv_kinds = {**getattr(ax, "xv_kinds", {}), kind: True}
    return line


# --------------------------------------------------------------------------
# Drawing
# --------------------------------------------------------------------------
def _finish(ax, st, kind, view, results, compare=False):
    n = 4 if st.label_pt > 14 else 6
    lo = min(v[0] for v in (ax.dataLim.intervalx,))
    hi = ax.dataLim.intervalx[1]
    hide = compare and view.offset > 0                       # the numbers mean nothing for moved curves
    ax.set_xlim(lo, hi)
    log = view.scale not in ("lin", "sqrt")
    if log:
        ax.set_yscale("log")
    elif view.scale == "sqrt":
        ax.set_yscale("function", functions=(root, lambda v: np.sign(v) * np.asarray(v, float) ** 2))
    _dress(ax, st, x_label(results, view), y_label(results, view, compare), nx=n, ny=n)
    ys = [np.asarray(l.get_ydata(), float) for l in ax.get_lines() if l.get_gid() == "data"]
    top, low = max(y.max() for y in ys), min(y.min() for y in ys)
    if log:
        ax.yaxis.set_major_locator(LogLocator(numticks=n + 1))
        ax.yaxis.set_minor_formatter(NullFormatter())
        _minor(ax, "y", st)
        low = max(low, top * 1e-12)
        ax.set_ylim(low / 1.5, top * (top / low) ** 0.05 * 1.3)
    else:
        ax.set_ylim(min(low, 0), top)
        stretch(ax, 0.07, 0.03)
    if hide:
        ax.tick_params(axis="y", which="both", labelleft=False)
        if not log:
            ax.set_yticks([])
    if kind == "PHI" and hi - lo > 200:
        ax.xaxis.set_major_locator(MultipleLocator(60 if hi - lo > 300 else 30))
        ax.xaxis.set_minor_locator(AutoMinorLocator(2))
        _minor(ax, "x", st)
    tail = {"q": "q", "center": "d"}.get(view.x, "a") if kind != "PHI" else "a"
    _apply(ax, "x", f"{KIND[kind]}_{tail}", "Å⁻¹" if tail == "q" else "°", st)
    _apply(ax, "y", f"{KIND[kind]}_{view.scale}", "", st)


def _minor(ax, which, st, direction="in"):
    ax.tick_params(axis=which, which="minor", direction=direction, width=st.frame_lw * 0.55, length=max(2, st.tick_pt * 0.2), color=INK)


def _headroom(ax, st, part):
    """Make the y range longer at the top. part: share of the height that becomes free"""
    a = st.axes.get(ax.fv_axes["y"][0])
    if a and a.hi is not None:
        return
    stretch(ax, part)


def _to_axes(ax, x, y):
    return ax.transLimits.transform(ax.transScale.transform((x, y)))


def _label_room(st, h_pt):
    """Share of the height that the labels of the peaks need"""
    return min(0.35, (_text_width("88.88", max(6.0, st.tick_pt * 0.8)) + 6) / h_pt)


def _peak_labels(ax, r, view, st, w_pt, h_pt, move=None, color=INK, used=None):
    """Position above every peak. Labels that would touch a higher one are left out."""
    fs = max(6.0, st.tick_pt * (0.8 if used is None else 0.7))
    if not hasattr(ax, "xv_top") and not hasattr(ax, "xv_room"):          # once, or the labels of the first curve would not fit any more
        _headroom(ax, st, _label_room(st, h_pt))
        ax.xv_room = True
    own = used is None
    used, k = [] if own else used, move or factor(r, view)
    y_all = shown_y(r, view, r.x, curve_of(r), k)
    tall = (_text_width("88.88", fs) + 5) / h_pt
    for p in sorted(r.peaks, key=lambda p: -p.height):
        x = float(shown_x(r, view, np.array([p.x]))[0])
        near = np.abs(r.x - p.x) <= max(p.fwhm / 2, 2 * np.median(np.diff(r.x)))
        y = y_all[near]
        if not len(y):
            continue
        u, v = _to_axes(ax, x, y.max())
        v = min(float(v), 1.0)
        side = fs * 1.2 / w_pt
        for n in (0,) if own else (0, -1, 1, -2, 2):                     # in comparisons a label may move a little to the side
            at = u + n * side
            if 0 <= at <= 1 and not any(abs(at - o) * w_pt < fs * 1.15 and (own or v < b + tall and b < v + tall) for o, b in used):
                break
        else:
            continue
        u = at
        used.append((u, v))
        there = ax.transData.inverted().transform(ax.transAxes.transform((min(max(u, 0.001), 0.999), min(v, 0.999))))
        ax.annotate(f"{p.x:.1f}" if r.kind == "PHI" else f"{p.x:.2f}", there, xycoords="data", xytext=(0, 3), textcoords="offset points",
                    rotation=90, ha="center", va="bottom", fontsize=fs, color=color, annotation_clip=True, zorder=20,
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.3, alpha=1 if own else 0.7))


def lines_of(results, view):
    """The reference lines to draw: those with a peak in one of the scans, or all of them"""
    if view.all_refs:
        return list(view.refs)
    found = {line for r in results for line in r.lines}
    return [line for line in view.refs if line in found]


def _reference(ax, results, view, st, w_pt, h_pt, more=0.0):
    """Dashed lines with their names at the top. more: extra room for the labels of the peaks"""
    r = results[0]
    fs = max(5.5, st.tick_pt * 0.65)
    lo, hi = ax.get_xlim()
    found = []
    for text, d in lines_of(results, view):
        a = angle_of(d, r.lam)
        if a == a:
            x = float(shown_x(r, view, np.array([a]))[0])
            if lo < x < hi:
                found.append((x, plain(text)))
    if not found:
        return
    longest = max(_text_width(t.replace("$_{", "").replace("}$", ""), fs) for _, t in found)
    ax.xv_top = min(0.4, (longest + 6) / h_pt)                    # no legend here
    _headroom(ax, st, min(0.6, ax.xv_top + more))
    last = -1.0
    for x, text in sorted(found):
        ax.axvline(x, color=GRAY, lw=st.line_lw * 0.6, ls=(0, (4, 3)), zorder=0, gid="ref")
        u = (x - lo) / (hi - lo)
        side = -1 if (u - last) * w_pt > 2 * fs or last < 0 else 1             # two close lines: one text on each side
        ax.annotate(text, (x, 0.999), xycoords=ax.get_xaxis_transform(), xytext=(side * 0.6 * fs, -4), textcoords="offset points", rotation=90,
                    ha="center", va="top", fontsize=fs, color=GRAY, annotation_clip=True)          # moves along when the plot is zoomed
        last = u


def _strip(ax, view, st, h_pt):
    """(share of the height for one structure, is the y range free to grow)"""
    fs = max(5.0, min(st.tick_pt * 0.7, 9))
    given = st.axes.get(ax.fv_axes["y"][0])
    return min(fs * 2.1 + 23, 0.45 * h_pt / len(view.phases)) / h_pt, not (given and (given.lo is not None or given.hi is not None))


def _height_above(ax, r, view, st, h_pt):
    """Height that stays for the curves above the crystal structures, so that their labels get enough room"""
    if r.kind != "XRD" or not view.phases:
        return h_pt
    each, free = _strip(ax, view, st, h_pt)
    return h_pt * (1 - len(view.phases) * each) if free else h_pt


def _phases(ax, r, view, st, w_pt, h_pt):
    """The lines of the crystal structures, in a strip of their own below the curves"""
    n = len(view.phases)
    fs = max(5.0, min(st.tick_pt * 0.7, 9))
    each, free = _strip(ax, view, st, h_pt)                                    # hkl over a stick
    old = ax.get_ylim()[0]
    ax.xv_low = n * each
    if free:
        stretch(ax, 0, n * each)
        for get, put in ((ax.yaxis.get_major_locator, ax.yaxis.set_major_locator), (ax.yaxis.get_minor_locator, ax.yaxis.set_minor_locator)):
            put(From(get(), old))
    ax.add_patch(Rectangle((0, 0), 1, n * each, transform=ax.transAxes, color="white", lw=0, zorder=6))
    both = ax.get_xaxis_transform()
    lo, hi = ax.get_xlim()
    for i, p in enumerate(view.phases):
        base = (n - 1 - i) * each
        ax.plot([0, 1], [base + each] * 2, transform=ax.transAxes, color=GRAY, lw=st.frame_lw * 0.4, zorder=7, gid="ref", label="_Border")
        marks = [(float(shown_x(r, view, np.array([a]))[0]), s, t) for a, s, t in p.lines]
        marks = [m for m in marks if lo <= m[0] <= hi]
        tall = max(each - (fs * 2.1 + 3) / h_pt, 0.3 * each)
        for x, s, _ in marks:
            ax.plot([x, x], [base, base + tall * max(s / 100, 0.05)], transform=both, color=p.color, lw=max(0.8, st.line_lw), zorder=8, solid_capstyle="butt", gid="ref",
                    label=f"_Peaks of {flat(plain(p.name))}")
        size = fs
        while size > 4 and _text_width(flat(p.name), size) > 0.6 * w_pt:
            size -= 0.5
        wide = (_text_width(flat(p.name), size) + 6) / w_pt
        us = [(m[0] - lo) / (hi - lo) for m in marks]
        side = min((0, 1), key=lambda k: sum((u < wide + fs / w_pt) if k == 0 else (u > 1 - wide - fs / w_pt) for u in us))
        ax.text(0.012 if side == 0 else 0.988, base + each - 2 / h_pt, plain(p.name), transform=ax.transAxes, fontsize=size, color=p.color, va="top",
                ha="left" if side == 0 else "right", zorder=10, gid=f"cif:{i}")
        used = []
        for x, s, t in sorted(marks, key=lambda m: -m[1]):
            u = (x - lo) / (hi - lo)
            if any(abs(u - o) * w_pt < fs * 1.05 for o in used) or not 0.004 < u < 0.996 or (u < wide if side == 0 else u > 1 - wide):
                continue
            used.append(u)
            ax.annotate(t, (x, base + tall * max(s / 100, 0.05)), xycoords=both, xytext=(0, 1.5), textcoords="offset points", rotation=90, ha="center", va="bottom",
                        fontsize=fs * 0.9, color=INK, annotation_clip=True, zorder=9)


def draw_scan(ax, r, st: Style, view: View, part="fit", size=None, own=None):
    """One measurement. part: "fit", "gauss" (rocking curve with a plain Gauss fit) or "fft" (thickness spectrum).
    own: line and symbol of this file alone, see Style.mark"""
    if part == "fft":
        draw_spectrum(ax, [("", r)], st, [(st.data_color, "-", own or {})])
        return
    if part == "depth":
        draw_depth(ax, r.model, st, size)
        return
    w_pt, h_pt = size or (400, 300)
    x, y = shown_x(r, view, r.x), shown_y(r, view, r.x, curve_of(r))
    dots = r.kind == "RC" and view.fit
    if r.smooth is not None:                       # the measured points stay visible
        ax.plot(x, shown_y(r, view, r.x, r.y), color=PALE, lw=st.line_lw * 0.7, gid="raw", zorder=1, label="_Measured")
    _curve(ax, x, y, st, "rcfit" if dots else KIND[r.kind], (st.data_color, "-", own or {}), gid="data", zorder=2)
    text = ""
    if view.fit and r.kind == "RC":
        curves = [r.gauss] if part == "gauss" and r.gauss else r.fits
        for i, (a, b) in enumerate(r.parts if part != "gauss" else (), 1):
            ax.plot(shown_x(r, view, a), shown_y(r, view, a, b), color=GRAY, lw=st.line_lw * 0.8, ls=(0, (4, 2)), zorder=3, label=f"_Peak {i}")
        for a, b in curves:
            ax.plot(shown_x(r, view, a), shown_y(r, view, a, b), color=st.fit_color, lw=st.line_lw, zorder=4)
        if part == "gauss" and r.gauss:
            w, q = r.params["gauss"], r.params["gauss_r2"]
            text = f"FWHM = {w:.4f}°\n{w * 3600:.1f} arcsec\nR² = {q:.4f}"
        elif r.peaks:
            text = "\n".join(f"FWHM = {p.fwhm:.4f}°\n{p.fwhm * 3600:.1f} arcsec" if len(r.peaks) == 1 else f"FWHM {i} = {p.fwhm:.4f}°"
                             for i, p in enumerate(r.peaks, 1)) + f"\nR² = {r.params['r2']:.4f}"
    elif view.fit and r.kind in ("XRD", "PHI"):
        for a, b in r.fits:
            b = shown_y(r, view, a, b)
            ok = (b >= y.min()) & (r.kind == "PHI") | (b >= y.min()) & np.any([np.abs(a - p.x) < 2.5 * p.fwhm for p in r.peaks], axis=0)
            ax.plot(shown_x(r, view, a[ok]), b[ok], color=st.fit_color, lw=st.line_lw * 0.8, zorder=3)
    _finish(ax, st, r.kind, view, [r])
    if view.fit and r.kind == "XRR":
        tc = r.params["tc"]
        if tc == tc:
            u = float(shown_x(r, view, np.array([tc]))[0])
            ax.axvline(u, color=GRAY, lw=st.line_lw * 0.6, ls=(0, (4, 3)), zorder=0, gid="ref")
            ax.text(u, 0.02, " 2θ$_c$", transform=ax.get_xaxis_transform(), fontsize=st.tick_pt * 0.85, color=GRAY, va="bottom", clip_on=True)
        if r.model:
            for a, b in r.fits:
                ax.plot(shown_x(r, view, a), shown_y(r, view, a, b), color=st.fit_color, lw=st.line_lw * 0.8, zorder=4)
        elif r.minima is not None and len(r.minima):
            q = np.hypot(r.minima, q_of(tc, r.lam))
            a = 2 * np.degrees(np.arcsin(q * r.lam / (4 * np.pi)))
            near = [r.y[np.abs(r.x - v) < 0.02].min() if (np.abs(r.x - v) < 0.02).any() else np.interp(v, r.x, r.y) for v in a]
            ax.plot(shown_x(r, view, a), np.maximum(shown_y(r, view, a, np.array(near)) * 0.75, ax.get_ylim()[0]), ls="", marker="^", ms=st.tick_pt * 0.45,
                    mew=0, color=st.fit_color, zorder=5, label="_Minima")[0].xv_symbol = "^", "solid"
        if r.model:
            text = "\n".join(f"{plain(pretty(v.material))}: {v.thickness.value:.1f} nm" for v in r.model.layers[:-1])
        elif r.thickness:
            text = "\n".join(f"t{i if len(r.thickness) > 1 else ''} = {t:.1f} nm" for i, t in enumerate(r.thickness, 1))
    if r.kind in ("XRD", "PHI"):
        labels, high = view.labels and bool(r.peaks), _height_above(ax, r, view, st, h_pt)
        if lines_of([r], view):
            _reference(ax, [r], view, st, w_pt, high, _label_room(st, high) if labels else 0)
        if labels:
            _peak_labels(ax, r, view, st, w_pt, high)
        if r.kind == "XRD" and view.phases:
            for p in view.phases:
                if p.curve is not None:
                    a, b = p.curve
                    ok = (a >= r.x[0]) & (a <= r.x[-1])
                    ax.plot(shown_x(r, view, a[ok]), shown_y(r, view, a[ok], b[ok]), color=p.color, lw=st.line_lw * 0.8, ls=(0, (4, 1.5)), zorder=4,
                            label=f"_Calculated: {flat(plain(p.name))}")
            _phases(ax, r, view, st, w_pt, h_pt)
    if text:
        note_inside(ax, text, w_pt, h_pt, st)


def note_inside(ax, text, w_pt, h_pt, st):
    """A few lines of text where they cover no curve."""
    lines = text.split("\n")
    count = _occupied([ax])
    for fs in np.arange(max(6.0, st.tick_pt * 0.9), 4.9, -0.5):
        w = (max(_text_width(t.replace("$", ""), fs) for t in lines) + 2) / w_pt
        h = len(lines) * 1.25 * fs / h_pt
        spot = _free_spot(count, w, h, 5 / w_pt, 5 / h_pt)
        if spot:
            break
    spot = spot or _free_spot(count, min(w, 0.9), min(h, 0.9), 0.02, 0.02, any_spot=True) or (0.03, 0.6)
    ax.text(spot[0], spot[1] + h, text, transform=ax.transAxes, fontsize=fs, color=INK, va="top", linespacing=1.15)


def draw_compare(ax, items, st: Style, view: View, looks=None, size=None):
    """Several measurements of one kind. items: [(legend text, result), ...]"""
    looks = looks or curve_colors(PALETTES["Default"], len(items))
    results = [r for _, r in items]
    for i, ((label, r), look) in enumerate(zip(items, looks)):
        _curve(ax, shown_x(r, view, r.x), shown_y(r, view, r.x, curve_of(r), factor(r, view, i, True)), st, KIND[r.kind], look, i, label=plain(label),
               gid="data", zorder=3 + len(items) - i)
    _finish(ax, st, results[0].kind, view, results, True)
    tags = view.tags and results[0].kind == "XRD" and any(r.peaks for r in results)
    size = size or (400, 300)
    above = size[0], _height_above(ax, results[0], view, st, size[1])
    if results[0].kind == "XRD" and lines_of(results, view):
        _reference(ax, results, view, st, *above, more=_label_room(st, above[1]) if tags else 0)
    if tags:
        used = []
        for i, (r, (color, *_)) in reversed(list(enumerate(zip(results, looks)))):
            _peak_labels(ax, r, view, st, *above, move=factor(r, view, i, True), color=color, used=used)
    if results[0].kind == "XRD" and view.phases:
        _phases(ax, results[0], view, st, *size)


def draw_spectrum(ax, items, st: Style, looks=None):
    """Strength of the fringe periods against thickness"""
    looks = looks or [(st.data_color, "-")] if len(items) == 1 else looks or curve_colors(PALETTES["Default"], len(items))
    end = 0
    for i, ((label, r), look) in enumerate(zip(items, looks)):
        if r.fft:
            t, s = r.fft
            _curve(ax, t, s, st, "fft", look, i, label=label, gid="data")
            end = max([end, *(3 * v for v in r.thickness[:1]), *(1.4 * v for v in r.thickness)])
            for v in r.thickness if len(items) == 1 else ():
                ax.axvline(v, color=st.fit_color, lw=st.line_lw * 0.7, ls=(0, (4, 3)), zorder=0, gid="ref")
    n = 4 if st.label_pt > 14 else 6
    _dress(ax, st, "Thickness (nm)", "Strength (a.u.)", nx=n, ny=n)
    if ax.get_lines():
        ax.set_xlim(0, min(end or 100, ax.dataLim.intervalx[1]))
    ax.set_ylim(0, 1.12)
    ax.set_yticks([])
    _apply(ax, "x", "fft_x", "nm", st)
    _apply(ax, "y", "fft_y", "", st)


LAYER_COLORS = ("#DCE9F7", "#FBE3DA", "#DDF1E8", "#F6E3EF", "#EFE9D2", "#E4E0F3", "#D9EEF5", "#F3DFDF")


def pretty(formula):
    """Al0.7Sc0.3N with small digits; names of substrates stay as they are"""
    return formula if " " in formula else re.sub(r"[\d.]+", lambda m: "".join("." if c == "." else chr(0x2080 + int(c)) for c in m[0]), formula)


def draw_depth(ax, model, st: Style, size=None):
    """Density against depth, with the layers as colored bands"""
    w_pt, h_pt = size or (400, 300)
    z, rho = density_profile(model)
    ax.plot(z, rho, color=st.data_color, lw=st.line_lw, gid="data", zorder=4)
    n = 4 if st.label_pt > 14 else 6
    _dress(ax, st, "Depth (nm)", "Density (g/cm$^3$)", nx=n, ny=n)
    ax.set_xlim(z[0], z[-1])
    ax.set_ylim(0, rho.max() * 1.3)
    top = 0.0
    fs = max(6.0, st.tick_pt * 0.8)
    for i, layer in enumerate(model.layers):
        last = i == len(model.layers) - 1
        end = z[-1] if last else top + layer.thickness.value
        ax.axvspan(top, end, color="#E3E6EA" if last else LAYER_COLORS[i % len(LAYER_COLORS)], lw=0, zorder=0, gid="band")
        text = plain(pretty(layer.material))
        room = (end - top) / (z[-1] - z[0]) * w_pt
        flat = _text_width(text.replace("$_{", "").replace("}$", ""), fs) + 4 < room
        if flat or room > fs:
            ax.text((max(top, z[0]) + end) / 2, 0.97, text, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=fs, color=INK,
                    rotation=0 if flat else 90, zorder=5)
        top = end
    _apply(ax, "x", "depth_x", "nm", st)
    _apply(ax, "y", "depth_y", "g/cm³", st)


def draw_phi(axes, items, st: Style, view: View, looks=None, size=None):
    """Phi scans of several layers, one panel each, the first one on top. axes: one per item; they share the x axis"""
    looks = looks or curve_colors(PALETTES["Default"], len(items))
    w_pt, h_pt = size or (400, 300 / len(items))
    lo, hi = min(r.x[0] for _, r in items), max(r.x[-1] for _, r in items)
    for i, (ax, (name, r), look) in enumerate(zip(axes, items, looks)):
        y = shown_y(r, view, r.x, curve_of(r))
        _curve(ax, r.x, y, st, "phi", look, i, gid="data", zorder=3)
        _finish(ax, st, "PHI", view, [r])
        top, low, log = y.max(), y.min(), ax.get_yscale() == "log"
        fs = max(6.0, st.tick_pt * 0.95)
        room = fs * 1.5 / h_pt + (_label_room(st, h_pt) if view.tags else 0)
        ax.set_ylim(min(low, 0) if not log else low, top)
        stretch(ax, min(0.7, room), 0.03)
        if st.axes.get("phi_a") is None or st.axes["phi_a"].lo is None and st.axes["phi_a"].hi is None:
            ax.set_xlim(lo, hi)
        ax.tick_params(axis="y", which="both", left=False, labelleft=False)
        ax.fv_axes = {"x": ax.fv_axes["x"], "y": ("phi_y", "")}
        if i < len(items) - 1:
            ax.tick_params(axis="x", which="both", length=0, labelbottom=False)
            ax.set_xlabel("")
            ax.xv_titles = {}
        ax.xv_titles = {**ax.xv_titles, "y": "Intensity (a.u.)"}
        ax.set_ylabel("")
        if view.tags and r.peaks:
            ax.xv_top = 0.0
            _peak_labels(ax, r, view, st, w_pt, h_pt)
            del ax.xv_top
        text = plain(name)
        while fs > 5 and _text_width(flat(text), fs) > 0.96 * w_pt:
            fs -= 0.5
        ax.text(0.02, 1 - 4 / h_pt, text, transform=ax.transAxes, fontsize=fs, color=INK, va="top", ha="left", zorder=30, gid=f"name:{i}")
    a = st.axes.get("phi_y")
    return plain(a.title) if a and a.title else "Intensity (a.u.)"


def phi_figure(items, st: Style, view: View, looks=None, fig=None) -> Figure:
    """Stacked phi scans. Without fig: a figure of the exact size of the style"""
    fig = fig or Figure(figsize=st.size_in)
    fig.set_layout_engine("none")                            # every panel has its place
    n = len(items)
    if st.frame:                                             # all panels together have the size of the style
        left, right, bottom, top = (v / 25.4 * 72 for v in ROOM)
        fig.set_size_inches((left + right) / 72 + st.size_in[0], (bottom + top) / 72 + st.size_in[1])
    w, h = (v * 72 for v in fig.get_size_inches())
    left = (st.label_pt * 1.35 + 6 + st.frame_lw) / w
    a = st.axes.get("phi_a")
    out = max(3, st.tick_pt * 0.35) if a and "out" in (a.major_dir, a.minor_dir) else 0
    bottom, top = (st.label_pt * 1.4 + st.tick_pt * 1.4 + 2 + out) / h, (st.frame_lw + 4) / h
    right = st.tick_pt * 1.05 / w
    if st.frame:
        left, right, bottom, top = ROOM[0] / 25.4 * 72 / w, ROOM[1] / 25.4 * 72 / w, ROOM[2] / 25.4 * 72 / h, ROOM[3] / 25.4 * 72 / h
    each = (1 - bottom - top) / n
    axes = []
    for i in range(n):
        axes.append(fig.add_axes([left, bottom + each * (n - 1 - i), 1 - left - right, each], sharex=axes[0] if axes else None))
    text = draw_phi(axes, items, st, view, looks, ((1 - left - right) * w, each * h))
    long = _text_width(text, st.label_pt) / h
    size = st.label_pt * min(1, 0.96 / long)
    half = min(long, 0.96) / 2
    fig.text((st.label_pt * 0.75 + 2) / w, min(max((1 + bottom - top) / 2, half + 0.01), 0.99 - half), text, rotation=90, ha="center", va="center",
             fontsize=size, color=INK, gid="axis:phi_y")
    return fig


def value_text(v, err):
    """12.34(5): the number in brackets is the uncertainty of the last digits"""
    if err != err or err <= 0:
        return f"{v:.4g}"
    digits = max(0, min(6, int(np.ceil(-np.log10(err)) + (0 if err * 10 ** np.ceil(-np.log10(err)) >= 1.95 else 1))))
    return f"{v:.{digits}f}({err * 10 ** digits:.0f})"


def layers_figure(model, width_mm=120, height_mm=95) -> Figure:
    """Drawing of the layer stack with all values. Thicknesses are not to scale."""
    fig = Figure(figsize=(width_mm / 25.4, height_mm / 25.4))
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96])
    n = len(model.layers)
    t = np.sqrt([max(v.thickness.value, 0.1) for v in model.layers[:-1]] or [1])
    tall = np.r_[0.75 + 0.9 * t / t.max(), 1.25][-n:] if n > 1 else np.array([1.25])
    x1, dx, dy = 7.6, 1.6, 0.8
    y = 0.0
    from matplotlib.colors import to_rgb
    for i, (layer, h) in enumerate(zip(model.layers, tall)):
        last = i == n - 1
        c = np.array(to_rgb("#D5DAE0" if last else LAYER_COLORS[i % len(LAYER_COLORS)]))
        if i == 0:
            ax.fill([0, x1, x1 + dx, dx], [y, y, y + dy, y + dy], color=np.minimum(1, c * 1.04), ec=INK, lw=0.8)
        ax.fill([0, x1, x1, 0], [y, y, y - h, y - h], color=c, ec=INK, lw=0.8)
        ax.fill([x1, x1 + dx, x1 + dx, x1], [y, y + dy, y + dy - h, y - h], color=c * 0.86, ec=INK, lw=0.8)
        rho, rough = value_text(layer.density.value, layer.density.err), value_text(layer.roughness.value, layer.roughness.err)
        first = f"{plain(pretty(layer.material))}" + (" (substrate)" if last else f":  {value_text(layer.thickness.value, layer.thickness.err)} nm")
        ax.text(0.2, y - h / 2 + 0.15, first, fontsize=10, color=INK, va="center", weight="bold")
        ax.text(0.2, y - h / 2 - 0.2, f"density {rho} g/cm³,  roughness {rough} nm", fontsize=8, color=INK, va="center")
        y -= h
    ax.set_xlim(-0.05, x1 + dx + 0.05)
    ax.set_ylim(y - 0.05, dy + 0.05)
    ax.set_axis_off()
    return fig


def fit_figure(r, st: Style) -> Figure:
    """Reflectivity with the fitted model on top, the residual below"""
    fig = Figure(figsize=st.size_in)
    w, h = (v * 72 for v in st.size_in)
    left, bottom = (st.label_pt * 1.3 + st.tick_pt * 2.4 + 6) / w, (st.label_pt * 1.4 + st.tick_pt * 1.4 + 2) / h
    wide, top = 1 - left - st.tick_pt * 0.9 / w, 1 - (st.frame_lw + 2) / h
    part = 0.26 * (top - bottom)
    a = fig.add_axes([left, bottom + part, wide, top - bottom - part])
    b = fig.add_axes([left, bottom, wide, part])
    view = View(fit=False)
    y, model = shown_y(r, view, r.x, r.y), r.fits[0][1]
    a.plot(r.x, y, color=st.data_color, lw=st.line_lw * 0.8, label="Measured", gid="data")
    a.plot(r.x, shown_y(r, view, r.x, model), color=st.fit_color, lw=st.line_lw * 0.8, label="Model", gid="data")
    _finish(a, st, "XRR", view, [r])
    a.tick_params(labelbottom=False)
    a.set_xlabel("")
    rest = residual(r)
    b.plot(r.x, rest, color=GRAY, lw=st.line_lw * 0.6, gid="data")
    b.axhline(0, color=INK, lw=st.line_lw * 0.5)
    _dress(b, st, x_label([r], view), "Δ log", nx=6, ny=3)
    m = r.model
    for ax in (a, b):
        ax.set_xlim(r.x[0], r.x[-1])
        for p, q in ((r.x[0], m.r_min), (m.r_max or r.x[-1], r.x[-1])):                   # not used in the fit
            if q > p:
                ax.axvspan(p, q, color=GRAY, alpha=0.13, lw=0, zorder=0)
    inside = rest[(r.x >= m.r_min) & (r.x <= (m.r_max or r.x[-1]))]
    lim = max(0.1, float(np.percentile(np.abs(inside), 99)) * 1.2) if len(inside) else 1
    b.set_ylim(-lim, lim)
    b.yaxis.label.set_fontsize(st.label_pt * 0.85)
    for ax, mid in ((a, None), (b, None)):
        ax.yaxis.set_label_coords(-(st.tick_pt * 2.4 + 4) / (wide * w), 0.5)
    legend_inside([a], wide * w, (top - bottom - part) * h, st)
    return fig


def residual(r):
    """log10(measured) - log10(model); a point without counts is taken as half a count"""
    y, up = np.asarray(r.y, float), r.y[r.y > 0]
    low = float(up.min()) / 2 if len(up) else 1e-12
    return np.log10(np.maximum(y, low)) - np.log10(np.maximum(r.fits[0][1], low))


# --------------------------------------------------------------------------
# Figures to export
# --------------------------------------------------------------------------
def _single(st, draw):
    """One panel of the exact size, with the legend inside if there is more than one curve. draw(ax, size in points)"""
    w, h = (v * 72 for v in st.size_in)
    if st.frame:
        fig = Figure(figsize=st.size_in)
        ax = fig.add_axes([0, 0, 1, 1])
        draw(ax, (w, h))
        if has_legend(ax):
            legend_inside([ax], w, h, st)
        _fixed_frames(fig, [ax], st)
        return fig
    size = None
    for _ in range(2):                           # the second time with the final size of the panel
        fig = Figure(figsize=st.size_in)
        ax = fig.add_axes([0, 0, 1, 1])
        draw(ax, size)
        _place([ax], w, h, st)
        box = ax.get_position()
        size = box.width * w, box.height * h
    if has_legend(ax):
        legend_inside([ax], *size, st)
        _place([ax], w, h, st)                   # tick labels can change when the range grew
    return fig


def scan_figure(r, st: Style, view: View, part="fit", own=None) -> Figure:
    return _single(st, lambda ax, size: draw_scan(ax, r, st, view, part, size, own))


def compare_figure(items, st: Style, view: View, looks=None) -> Figure:
    return _single(st, lambda ax, size: draw_compare(ax, items, st, view, looks, size))


def spectrum_figure(items, st: Style, looks=None) -> Figure:
    return _single(st, lambda ax, size: draw_spectrum(ax, items, st, looks))


def grid_figure(items, st: Style, views) -> Figure:
    """Up to three panels per row; every panel has the requested size. items: [(title, result, own settings), ...]"""
    n = len(items)
    cols = min(3, n)
    rows = -(-n // cols)
    w, h = st.size_in
    title_h = 0.22
    fig = Figure(figsize=(w * cols, (h + title_h) * rows))
    subs = fig.subfigures(rows, cols, squeeze=False)
    for k, (label, r, *own) in enumerate(items):
        sf = subs[k // cols][k % cols]
        sf.text(0.5, 1 - 0.02, shorten(label, int(w * 72 / 5.2)), ha="center", va="top", fontsize=9, color=INK)
        ax = sf.add_axes([0, 0, 1, 1])
        draw_scan(ax, r, st, views[r.kind], "fit", (w * 72, h * 72) if st.frame else (w * 50, h * 50), *own)
        if not st.frame:
            _place(sf.axes, w * 72, (h + title_h) * 72, st, title_h * 72)
    if st.frame:
        _fixed_frames(fig, fig.axes, st, cols, title_h * 72)
    return fig


# --------------------------------------------------------------------------
# Axes, legends and margins
# --------------------------------------------------------------------------
def _dress(ax, st: Style, xlabel, ylabel, ycolor=INK, nx=5, ny=5):
    for sp in ax.spines.values():
        sp.set_linewidth(st.frame_lw)
        sp.set_color(INK)
    ax.tick_params(labelsize=st.tick_pt, width=st.frame_lw * 0.75, length=max(3, st.tick_pt * 0.35),
                   direction="in", color=INK)
    ax.tick_params(axis="y", labelcolor=ycolor)
    ax.set_axisbelow(False)          # ticks stay visible on shaded areas
    if st.frame:
        ax.tick_params(which="both", pad=NUMBERS)
    ax.set_xlabel(xlabel, fontsize=st.label_pt, color=INK, labelpad=3 if st.frame else 2)
    ax.set_ylabel(ylabel, fontsize=st.label_pt, color=ycolor, labelpad=3 if st.frame else 2)
    ax.xaxis.set_major_locator(MaxNLocator(nx, steps=[1, 2, 2.5, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(ny, steps=[1, 2, 2.5, 5, 10]))


def _apply(ax, which, name, unit, st: Style):
    """Range, increment and minor ticks chosen by the user."""
    # remembered, so the axis window can show and read the current range and text
    ax.xv_titles = {**getattr(ax, "xv_titles", {}), which: ax.get_xlabel() if which == "x" else ax.get_ylabel()}
    ax.fv_axes = {**getattr(ax, "fv_axes", {}), which: (name, unit)}
    a = st.axes.get(name)
    if not a:
        return
    get, put = (ax.get_xlim, ax.set_xlim) if which == "x" else (ax.get_ylim, ax.set_ylim)
    lo, hi = get()
    lo = a.lo if a.lo is not None else lo
    hi = a.hi if a.hi is not None else hi
    log = (ax.get_xscale() if which == "x" else ax.get_yscale()) == "log"
    if lo < hi and not (log and lo <= 0):
        put(lo, hi)
    axis = ax.xaxis if which == "x" else ax.yaxis
    if a.title:
        (ax.set_xlabel if which == "x" else ax.set_ylabel)(plain(a.title))
    lo, hi = get()
    if not log and a.step and (hi - lo) / a.step <= 100:
        axis.set_major_locator(MultipleLocator(a.step))
    if not log and a.minor is not None:
        axis.set_minor_locator(AutoMinorLocator(a.minor + 1) if a.minor else NullLocator())
        _minor(ax, which, st)
    if a.major_dir:
        ax.tick_params(axis=which, which="major", **({"length": 0} if a.major_dir == "none" else {"direction": a.major_dir}))
    if a.minor_dir:
        if a.minor_dir != "none" and not log and isinstance(axis.get_minor_locator(), NullLocator) and a.minor is None:
            axis.set_minor_locator(AutoMinorLocator(2))             # asking for minor ticks turns them on
        _minor(ax, which, st, "in" if a.minor_dir == "none" else a.minor_dir)
        if a.minor_dir == "none":
            ax.tick_params(axis=which, which="minor", length=0)


def _text_width(text, size):
    return TextPath((0, 0), text or " ", size=size, prop=FontProperties()).get_extents().width


def _occupied(axes, nx=160, ny=120, texts=False):
    """Running count of the plot cells that a curve passes through. texts: also those under the labels"""
    grid = np.zeros((nx + 1, ny + 1))
    f = np.linspace(0, 1, 8)[:, None, None]
    for ax in axes:
        if hasattr(ax, "xv_top"):
            grid[1:, 1 + int((1 - ax.xv_top) * ny):] = 1
        if hasattr(ax, "xv_low"):                          # crystal structures
            grid[1:, :2 + int(ax.xv_low * ny)] = 1
        for line in ax.get_lines():
            if line.get_gid() == "ref":
                continue
            xy = np.column_stack([np.asarray(v, float) for v in line.get_data()])
            if len(xy) < 2:
                continue
            with np.errstate(all="ignore"):
                p = ax.transLimits.transform(ax.transScale.transform(xy)) * (nx, ny)
            p = (p[:-1] * (1 - f) + p[1:] * f).reshape(-1, 2)
            p = p[np.isfinite(p).all(axis=1)].astype(int)
            p = p[((p >= 0) & (p < (nx, ny))).all(axis=1)]
            grid[p[:, 0] + 1, p[:, 1] + 1] = 1
        if texts and ax.texts:
            size = ax.figure.bbox
            pen = RendererAgg(int(size.width) + 1, int(size.height) + 1, ax.figure.dpi)
            for t in ax.texts:
                if t.get_visible() and t.get_text().strip():
                    b = t.get_window_extent(pen).transformed(ax.transAxes.inverted())
                    if b.x1 > 0 and b.x0 < 1 and b.y1 > 0 and b.y0 < 1:
                        i0, i1, j0, j1 = (int(np.clip(v, 0, 1) * k) for v, k in ((b.x0, nx), (b.x1, nx), (b.y0, ny), (b.y1, ny)))
                        grid[i0 + 1:i1 + 2, j0 + 1:j1 + 2] = 1
    return grid.cumsum(0).cumsum(1), nx, ny


def _free_spot(count, w, h, mx, my, any_spot=False):
    """Lower left corner of an empty place of size w x h (plot fractions), nearest to a corner; or None.
    any_spot: when nothing is empty, take the place with the fewest curves."""
    grid, nx, ny = count
    if w + 2 * mx > 1 or h + 2 * my > 1:
        return None
    x, y = np.meshgrid(np.linspace(mx, 1 - w - mx, 40), np.linspace(my, 1 - h - my, 40), indexing="ij")

    def cell(v, n):
        return np.clip(v * n, 0, n).astype(int)
    i0, i1 = cell(x - mx * 0.7, nx), np.minimum(cell(x + w + mx * 0.7, nx) + 1, nx)
    j0, j1 = cell(y - my * 0.7, ny), np.minimum(cell(y + h + my * 0.7, ny) + 1, ny)
    hits = grid[i1, j1] - grid[i0, j1] - grid[i1, j0] + grid[i0, j0]
    if hits.min() > 0 and not any_spot:
        return None
    far = np.minimum(x, 1 - w - x) + np.minimum(y, 1 - h - y) - 0.001 * y     # equal corners: take the top one
    far[hits > hits.min()] = np.inf
    k = np.unravel_index(np.argmin(far), far.shape)
    return x[k], y[k]


def legend_inside(axes, w_pt, h_pt, st: Style):
    """Legend inside the plot without covering a curve.

    axes: a list with the axes. Takes the largest text that fits in an
    empty place; when there is none, the y range grows to make room above the curves.
    """
    handles, labels = axes[0].get_legend_handles_labels()
    n = len(labels)
    unit = max(_text_width(flat(t), 10) for t in labels) / 10       # width of the longest name at 1 pt
    big = max((v.get_markersize() for ax in axes for v in ax.get_lines() if v.get_marker() not in ("None", "", " ", None)), default=0)
    mx, my = (4 + max(1, big / 2)) / w_pt, (4 + max(1, big / 2)) / h_pt

    def size(fs, cols):
        return ((cols * (unit + 2.1) + (cols - 1) * 0.8 + 0.4) * fs / w_pt,
                (-(-n // cols) * 1.24 + 0.4) * fs / h_pt)

    top, spot = max(6.0, round(st.tick_pt * 0.85 * 2) / 2), None
    for texts in (True, False):                              # best also free of peak labels, otherwise at least free of curves
        count = _occupied(axes, texts=texts)
        for fs in np.arange(top, 5.9, -0.5):
            for cols in (1, 2, 3):
                if cols <= n:
                    spot = _free_spot(count, *size(fs, cols), mx, my)
                if spot:
                    break
            if spot:
                break
        if spot:
            break
    fixed = any(st.axes.get(ax.fv_axes["y"][0]) and st.axes[ax.fv_axes["y"][0]].hi is not None for ax in axes)
    if not spot and fixed:                                   # the user's range is not changed
        for fs in np.arange(6, 3.9, -0.5):
            for cols in (1, 2, 3):
                spot = spot or _free_spot(count, *size(fs, cols), mx, my, any_spot=True)
            if spot:
                cols = next(c for c in (1, 2, 3) if _free_spot(count, *size(fs, c), mx, my, any_spot=True))
                break
    if not spot:
        for fs in np.arange(min(top, 8), 3.9, -0.5):
            cols = max([c for c in range(1, min(n, 8) + 1) if size(fs, c)[0] + 2 * mx <= 1], default=1)
            if size(fs, cols)[1] <= 0.36:
                break
        w, h = size(fs, cols)
        room = min(0.6, h + 2.2 * my)
        for ax in axes:                                  # same factor for both, so the zeros stay level
            stretch(ax, 1 - (1 - room) / 0.95)                              # the curves end at 95 %
        spot = mx, 1 - h - my
    leg = axes[-1].legend(handles, labels, loc="lower left", bbox_to_anchor=spot, fontsize=fs, ncols=cols,
                          borderaxespad=0, borderpad=0.2, labelspacing=0.22, handlelength=1.5, handletextpad=0.5,
                          columnspacing=0.8, markerscale=min(1, 0.9 * fs / max(big, 1)), framealpha=0.75, facecolor="white", edgecolor="none", fancybox=False)
    leg.set_in_layout(False)
    return leg


def has_legend(ax):
    """A single unnamed curve needs no legend."""
    return len(ax.get_legend_handles_labels()[1]) > 1


def _tick_chars(ax):
    if not ax.yaxis.get_tick_params().get("labelleft", True):
        return 0
    ticks = [v for v in ax.get_yticks() if ax.get_ylim()[0] <= v <= ax.get_ylim()[1]]
    texts = ax.yaxis.get_major_formatter().format_ticks(ticks)
    return max((3.2 if "$" in t else len(t) for t in texts), default=3)      # "$" = power of ten


def _outward(ax, which):
    """Length of the ticks that point away from the plot, in points"""
    axis = ax.xaxis if which == "x" else ax.yaxis
    return max((t.get("length", 0) for t in (axis.get_tick_params("major"), axis.get_tick_params("minor")) if t.get("direction") == "out"), default=0)


def _place(axes, w_pt, h_pt, st: Style, top_pt=0.0):
    """Margins worked out from the text size, so panels line up and nothing is cut off."""
    def side(ax):
        return (st.label_pt * 1.3 + st.tick_pt * (0.56 * _tick_chars(ax) + 0.5) + 6) / w_pt
    out = {w: _outward(axes[0], w) for w in "xy"}
    left = side(axes[0]) + out["y"] / w_pt
    right = side(axes[1]) if len(axes) > 1 else (st.tick_pt * 0.9) / w_pt
    bottom = (st.label_pt * 1.4 + st.tick_pt * 1.4 + 2 + out["x"]) / h_pt
    top = (top_pt + st.frame_lw + 2) / h_pt
    for a in axes:
        a.set_position([left, bottom, max(0.05, 1 - left - right), max(0.05, 1 - bottom - top)])
        long = _text_width(a.get_ylabel(), st.label_pt) / h_pt             # a long y label stays inside the figure
        room = 1 - top_pt / h_pt - 0.02
        a.yaxis.label.set_fontsize(st.label_pt * min(1, room / max(long, 1e-9)))
        half, low, high = min(long, room) / 2, bottom, 1 - top
        y = min(max((low + high) / 2, half + 0.01), room - half + 0.01)
        a.yaxis.label.set_y((y - low) / max(high - low, 0.05))
        wide = _text_width(a.get_xlabel(), st.label_pt) / w_pt             # the same for a long x label
        a.xaxis.label.set_fontsize(st.label_pt * min(1, 0.98 / max(wide, 1e-9)))
        half, low, high = min(wide, 0.98) / 2, left, 1 - right
        x = min(max((low + high) / 2, half + 0.01), 0.99 - half)
        a.xaxis.label.set_x((x - low) / max(high - low, 0.05))


# Graphs in Origin: room around the frame in mm (left, right, bottom, top). With a frame of 80 x 60 mm this is a page of 4.092 x 3.252 inch
ROOM = 19.219, 4.718, 18.876, 3.725
NUMBERS = 4.7           # points from the frame to the numbers in Origin: 1.13 times the length of the ticks, also when they point inwards. Measured in Origin 2024


def _fixed_frames(fig, axes, st: Style, cols=1, top_pt=0.0):
    """Every panel gets a frame of exactly the size of the style; the figure becomes as large as this needs.
    The page is always the same: only long numbers or ticks that point outwards need more"""
    w, h = (v * 72 for v in st.size_in)
    left, right, bottom, top = (v / 25.4 * 72 for v in ROOM)
    left = max(left, *(NUMBERS + st.tick_pt * 0.556 * _tick_chars(ax) + 3 + st.label_pt * 0.94 + 3 + _outward(ax, "y") for ax in axes))
    bottom += max(_outward(ax, "x") for ax in axes)
    top += top_pt
    pw, ph = left + w + right, bottom + h + top                                  # one panel
    fig.set_size_inches(pw * cols / 72, ph * -(-len(axes) // cols) / 72)
    for ax in axes:
        ax.set_position([left / pw, bottom / ph, w / pw, h / ph])
        for label, room, at, low, size in ((ax.yaxis.label, ph - 6, bottom + h / 2, bottom, h), (ax.xaxis.label, pw - 6, left + w / 2, left, w)):
            long = _text_width(flat(label.get_text()), st.label_pt)            # a very long title gets smaller and moves, so that it stays on the page
            label.set_fontsize(st.label_pt * min(1, room / max(long, 1e-9)))
            half = min(long, room) / 2
            at = (min(max(at, half + 3), (ph if label is ax.yaxis.label else pw) - 3 - half) - low) / size
            (label.set_y if label is ax.yaxis.label else label.set_x)(at)


def shorten(text, n):
    return text if len(text) <= n else text[: n // 2 - 1] + "…" + text[-(n // 2 - 1):]
