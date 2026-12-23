# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Drawing functions shared by the screen and by the exported figures."""
from __future__ import annotations

import re
from dataclasses import dataclass, field as _field

import matplotlib
import numpy as np
from matplotlib import font_manager
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath
from matplotlib.ticker import AutoMinorLocator, LogLocator, MaxNLocator, MultipleLocator, NullFormatter

from xv_colors import PALETTES, curve_colors
from xv_core import angle_of, q_of
from xv_model import density_profile

BLUE, RED, INK, GRAY = "#1F5FA8", "#C4401F", "#1E2329", "#7A828D"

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
    minor: int = 0             # minor ticks between two major ticks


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

    @property
    def size_in(self):
        return self.width_mm / 25.4, self.height_mm / 25.4


SCREEN = Style(label_pt=12, tick_pt=10, frame_lw=1.2, line_lw=1.3)
SCREEN_SMALL = Style(label_pt=9, tick_pt=8, frame_lw=1.0, line_lw=1.0)


@dataclass
class View:
    """What to show for one kind of data."""
    scale: str = "log"         # "log", "lin", "q4" (XRR: intensity times q⁴)
    x: str = "angle"           # "angle", "q", "center" (rocking curves: distance from the center)
    norm: bool = True          # comparisons: every curve has height 1
    offset: float = 0          # comparisons: decades (log) or heights (linear) between the curves
    fit: bool = True
    labels: bool = True        # single scans: 2θ at every peak
    refs: tuple = ()           # [(text, d in Å), ...]


AXIS = {"2T": "2θ (°)", "OM": "ω (°)", "PHI": "φ (°)", "CHI": "χ (°)"}
KIND = {"XRD": "xrd", "XRR": "xrr", "RC": "rc"}


# --------------------------------------------------------------------------
# From results to plotted numbers
# --------------------------------------------------------------------------
def shown_x(r, view, x):
    if view.x == "q" and r.kind != "RC":
        return q_of(x, r.lam)
    if view.x == "center" and r.kind == "RC":
        c = r.params["center"]
        return x - (c if c == c else r.x[int(np.argmax(r.y))])
    return np.asarray(x, float)


def to_angle(r, view, x):
    """The angle of a place in the plot."""
    if view.x == "q" and r.kind != "RC":
        return 2 * np.degrees(np.arcsin(np.clip(x * r.lam / (4 * np.pi), -1, 1)))
    return x


def times_q4(r, x, y):
    """Intensity × (q/qc)⁴ above the critical angle, unchanged below it"""
    q, tc = q_of(x, r.lam), r.params.get("tc", np.nan)
    qc = q_of(tc, r.lam) if tc == tc else q[len(q) // 20]
    return y * np.maximum(q / qc, 1) ** 4


def factor(r, view, i=0, compare=False):
    """(times, plus): how the intensity of curve number i is moved in a comparison"""
    y = times_q4(r, r.x, r.y) if view.scale == "q4" and r.kind == "XRR" else r.y
    top = float(y.max()) if len(y) and y.max() > 0 else 1.0
    k = 1 / top if compare and view.norm else 1.0
    if not compare or not view.offset:
        return k, 0.0
    return (k, view.offset * i * top * k) if view.scale == "lin" else (k * 10 ** (view.offset * i), 0.0)


def shown_y(r, view, x, y, move=(1.0, 0.0)):
    if view.scale == "q4" and r.kind == "XRR":
        y = times_q4(r, x, y)
    y = np.asarray(y, float) * move[0] + move[1]
    if view.scale != "lin":                      # zero counts sit just below the smallest value
        up = y[y > 0]
        y = np.maximum(y, up.min() / 2 if len(up) else 1e-12)
    return y


def y_label(results, view, compare):
    if view.scale == "q4" and results[0].kind == "XRR":
        return "I × q$^4$ (a.u.)"
    units = {r.unit for r in results}
    if compare and (view.norm or view.offset) or len(units) > 1 or not next(iter(units)):
        return "Intensity (a.u.)"
    return f"Intensity ({next(iter(units))})"


def x_label(results, view):
    r = results[0]
    if view.x == "q" and r.kind != "RC":
        return "q (Å$^{-1}$)"
    text = AXIS.get(r.axis, "Angle (°)") if len({x.axis for x in results}) == 1 else "Angle (°)"
    return "Δ" + text if view.x == "center" and r.kind == "RC" and text != "Angle (°)" else text


def plain(text):
    """Subscripts as math text, because not every font has the small digits"""
    return re.sub(r"[₀-₉]+", lambda m: "$_{" + "".join(str(ord(c) - 0x2080) for c in m[0]) + "}$", text)


# --------------------------------------------------------------------------
# Drawing
# --------------------------------------------------------------------------
def _finish(ax, st, kind, view, results, compare=False):
    n = 4 if st.label_pt > 14 else 6
    lo = min(v[0] for v in (ax.dataLim.intervalx,))
    hi = ax.dataLim.intervalx[1]
    hide = compare and view.offset > 0                       # the numbers mean nothing for moved curves
    ax.set_xlim(lo, hi)
    log = view.scale != "lin"
    if log:
        ax.set_yscale("log")
    _dress(ax, st, x_label(results, view), y_label(results, view, compare), nx=n, ny=n)
    ys = [np.asarray(l.get_ydata(), float) for l in ax.get_lines() if l.get_gid() == "data"]
    top, low = max(y.max() for y in ys), min(y.min() for y in ys)
    if log:
        ax.yaxis.set_major_locator(LogLocator(numticks=n + 1))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.tick_params(axis="y", which="minor", direction="in", width=st.frame_lw * 0.5, length=max(2, st.tick_pt * 0.2))
        low = max(low, top * 1e-12)
        ax.set_ylim(low / 1.5, top * (top / low) ** 0.05 * 1.3)
    else:
        ax.set_ylim(min(low, 0) - 0.03 * (top - low), top + 0.08 * (top - low))
    if hide:
        ax.tick_params(axis="y", which="both", labelleft=False)
        if not log:
            ax.set_yticks([])
    tail = {"q": "q", "center": "d"}.get(view.x, "a")
    _apply(ax, "x", f"{KIND[kind]}_{tail}", "Å⁻¹" if tail == "q" and kind != "RC" else "°", st)
    _apply(ax, "y", f"{KIND[kind]}_{view.scale}", "", st)


def _headroom(ax, st, part):
    """Make the y range longer at the top. part: share of the height that becomes free"""
    a = st.axes.get(ax.fv_axes["y"][0])
    if a and a.hi is not None:
        return
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, lo * (hi / lo) ** (1 / (1 - part)) if ax.get_yscale() == "log" else lo + (hi - lo) / (1 - part))


def _to_axes(ax, x, y):
    return ax.transLimits.transform(ax.transScale.transform((x, y)))


def _label_room(st, h_pt):
    """Share of the height that the labels of the peaks need"""
    return min(0.35, (_text_width("88.88", max(6.0, st.tick_pt * 0.8)) + 6) / h_pt)


def _peak_labels(ax, r, view, st, w_pt, h_pt):
    """2θ above every peak. Labels that would touch a higher one are left out."""
    fs = max(6.0, st.tick_pt * 0.8)
    if not hasattr(ax, "xv_top"):
        _headroom(ax, st, _label_room(st, h_pt))
    used = []
    k = factor(r, view)
    for p in sorted(r.peaks, key=lambda p: -p.height):
        x = float(shown_x(r, view, np.array([p.x]))[0])
        near = np.abs(r.x - p.x) <= max(p.fwhm / 2, 2 * np.median(np.diff(r.x)))
        y = shown_y(r, view, r.x, r.y, k)[near]
        if not len(y):
            continue
        u, v = _to_axes(ax, x, y.max())
        if not 0 <= u <= 1 or any(abs(u - o) * w_pt < fs * 1.15 for o in used):
            continue
        used.append(u)
        ax.annotate(f"{p.x:.2f}", (u, min(v, 1)), xycoords="axes fraction", xytext=(0, 3), textcoords="offset points", rotation=90,
                    ha="center", va="bottom", fontsize=fs, color=INK, annotation_clip=False,
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.3))


def _reference(ax, r, view, st, w_pt, h_pt, more=0.0):
    """Dashed lines with their names at the top. more: extra room for the labels of the peaks"""
    fs = max(5.5, st.tick_pt * 0.65)
    lo, hi = ax.get_xlim()
    found = []
    for text, d in view.refs:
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
        ax.text(u + side * 0.6 * fs / w_pt, 1 - 4 / h_pt, text, transform=ax.transAxes, rotation=90, ha="center", va="top",
                fontsize=fs, color=GRAY)
        last = u


def draw_scan(ax, r, st: Style, view: View, part="fit", size=None):
    """One measurement. part: "fit", "gauss" (rocking curve with a plain Gauss fit) or "fft" (thickness spectrum)"""
    if part == "fft":
        draw_spectrum(ax, [("", r)], st)
        return
    if part == "depth":
        draw_depth(ax, r.model, st, size)
        return
    w_pt, h_pt = size or (400, 300)
    x, y = shown_x(r, view, r.x), shown_y(r, view, r.x, r.y)
    dots = r.kind == "RC" and view.fit
    ax.plot(x, y, color=st.data_color, gid="data", zorder=2,
            **(dict(ls="", marker="o", ms=max(1.2, st.line_lw * 1.6), mew=0) if dots else dict(lw=st.line_lw)))
    text = ""
    if view.fit and r.kind == "RC":
        curves = [r.gauss] if part == "gauss" and r.gauss else r.fits
        for a, b in (r.parts if part != "gauss" else ()):
            ax.plot(shown_x(r, view, a), shown_y(r, view, a, b), color=GRAY, lw=st.line_lw * 0.8, ls=(0, (4, 2)), zorder=3)
        for a, b in curves:
            ax.plot(shown_x(r, view, a), shown_y(r, view, a, b), color=st.fit_color, lw=st.line_lw, zorder=4)
        if part == "gauss" and r.gauss:
            w, q = r.params["gauss"], r.params["gauss_r2"]
            text = f"FWHM = {w:.4f}°\n{w * 3600:.1f} arcsec\nR² = {q:.4f}"
        elif r.peaks:
            text = "\n".join(f"FWHM = {p.fwhm:.4f}°\n{p.fwhm * 3600:.1f} arcsec" if len(r.peaks) == 1 else f"FWHM {i} = {p.fwhm:.4f}°"
                             for i, p in enumerate(r.peaks, 1)) + f"\nR² = {r.params['r2']:.4f}"
    elif view.fit and r.kind == "XRD":
        for a, b in r.fits:
            b = shown_y(r, view, a, b)
            ok = (b >= y.min()) & np.any([np.abs(a - p.x) < 2.5 * p.fwhm for p in r.peaks], axis=0)
            ax.plot(shown_x(r, view, a[ok]), b[ok], color=st.fit_color, lw=st.line_lw * 0.8, zorder=3)
    _finish(ax, st, r.kind, view, [r])
    if view.fit and r.kind == "XRR":
        tc = r.params["tc"]
        if tc == tc:
            u = float(shown_x(r, view, np.array([tc]))[0])
            ax.axvline(u, color=GRAY, lw=st.line_lw * 0.6, ls=(0, (4, 3)), zorder=0, gid="ref")
            ax.text(u, 0.02, " 2θ$_c$", transform=ax.get_xaxis_transform(), fontsize=st.tick_pt * 0.85, color=GRAY, va="bottom")
        if r.model:
            for a, b in r.fits:
                ax.plot(shown_x(r, view, a), shown_y(r, view, a, b), color=st.fit_color, lw=st.line_lw * 0.8, zorder=4)
        elif r.minima is not None and len(r.minima):
            q = np.hypot(r.minima, q_of(tc, r.lam))
            a = 2 * np.degrees(np.arcsin(q * r.lam / (4 * np.pi)))
            near = [r.y[np.abs(r.x - v) < 0.02].min() if (np.abs(r.x - v) < 0.02).any() else np.interp(v, r.x, r.y) for v in a]
            ax.plot(shown_x(r, view, a), np.maximum(shown_y(r, view, a, np.array(near)) * 0.75, ax.get_ylim()[0]), ls="", marker="^", ms=st.tick_pt * 0.45,
                    color=st.fit_color, zorder=5)
        if r.model:
            text = "\n".join(f"{plain(pretty(v.material))}: {v.thickness.value:.1f} nm" for v in r.model.layers[:-1])
        elif r.thickness:
            text = "\n".join(f"t{i if len(r.thickness) > 1 else ''} = {t:.1f} nm" for i, t in enumerate(r.thickness, 1))
    if r.kind == "XRD":
        labels = view.labels and bool(r.peaks)
        if view.refs:
            _reference(ax, r, view, st, w_pt, h_pt, _label_room(st, h_pt) if labels else 0)
        if labels:
            _peak_labels(ax, r, view, st, w_pt, h_pt)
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
    for i, ((label, r), (color, ls)) in enumerate(zip(items, looks)):
        ax.plot(shown_x(r, view, r.x), shown_y(r, view, r.x, r.y, factor(r, view, i, True)), color=color, ls=ls, lw=st.line_lw, label=label,
                gid="data", zorder=3 + len(items) - i)
    _finish(ax, st, results[0].kind, view, results, True)
    if results[0].kind == "XRD" and view.refs:
        _reference(ax, results[0], view, st, *(size or (400, 300)))


def draw_spectrum(ax, items, st: Style, looks=None):
    """Strength of the fringe periods against thickness"""
    looks = looks or [(st.data_color, "-")] if len(items) == 1 else looks or curve_colors(PALETTES["Default"], len(items))
    end = 0
    for (label, r), (color, ls) in zip(items, looks):
        if r.fft:
            t, s = r.fft
            ax.plot(t, s, color=color, ls=ls, lw=st.line_lw, label=label, gid="data")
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
        ax.axvspan(top, end, color="#E3E6EA" if last else LAYER_COLORS[i % len(LAYER_COLORS)], lw=0, zorder=0)
        text = plain(pretty(layer.material))
        room = (end - top) / (z[-1] - z[0]) * w_pt
        flat = _text_width(text.replace("$_{", "").replace("}$", ""), fs) + 4 < room
        if flat or room > fs:
            ax.text((max(top, z[0]) + end) / 2, 0.97, text, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=fs, color=INK,
                    rotation=0 if flat else 90, zorder=5)
        top = end
    _apply(ax, "x", "depth_x", "nm", st)
    _apply(ax, "y", "depth_y", "g/cm³", st)


# --------------------------------------------------------------------------
# Figures to export
# --------------------------------------------------------------------------
def _single(st, draw):
    """One panel of the exact size, with the legend inside if there is more than one curve. draw(ax, size in points)"""
    w, h = (v * 72 for v in st.size_in)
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


def scan_figure(r, st: Style, view: View, part="fit") -> Figure:
    return _single(st, lambda ax, size: draw_scan(ax, r, st, view, part, size))


def compare_figure(items, st: Style, view: View, looks=None) -> Figure:
    return _single(st, lambda ax, size: draw_compare(ax, items, st, view, looks, size))


def spectrum_figure(items, st: Style, looks=None) -> Figure:
    return _single(st, lambda ax, size: draw_spectrum(ax, items, st, looks))


def grid_figure(items, st: Style, views) -> Figure:
    """Up to three panels per row; every panel has the requested size."""
    n = len(items)
    cols = min(3, n)
    rows = -(-n // cols)
    w, h = st.size_in
    title_h = 0.22
    fig = Figure(figsize=(w * cols, (h + title_h) * rows))
    subs = fig.subfigures(rows, cols, squeeze=False)
    for k, (label, r) in enumerate(items):
        sf = subs[k // cols][k % cols]
        sf.text(0.5, 1 - 0.02, shorten(label, int(w * 72 / 5.2)), ha="center", va="top", fontsize=9, color=INK)
        ax = sf.add_axes([0, 0, 1, 1])
        draw_scan(ax, r, st, views[r.kind], "fit", (w * 50, h * 50))
        _place(sf.axes, w * 72, (h + title_h) * 72, st, title_h * 72)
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
    ax.set_xlabel(xlabel, fontsize=st.label_pt, color=INK, labelpad=2)
    ax.set_ylabel(ylabel, fontsize=st.label_pt, color=ycolor, labelpad=2)
    ax.xaxis.set_major_locator(MaxNLocator(nx, steps=[1, 2, 2.5, 5, 10]))
    ax.yaxis.set_major_locator(MaxNLocator(ny, steps=[1, 2, 2.5, 5, 10]))


def _apply(ax, which, name, unit, st: Style):
    """Range, increment and minor ticks chosen by the user."""
    # remembered, so the axis window can show and read the current range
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
    if log:
        return
    lo, hi = get()
    if a.step and (hi - lo) / (a.step) <= 100:
        axis.set_major_locator(MultipleLocator(a.step))
    if a.minor:
        axis.set_minor_locator(AutoMinorLocator(a.minor + 1))
        ax.tick_params(axis=which, which="minor", direction="in", width=st.frame_lw * 0.6,
                       length=max(2, st.tick_pt * 0.2), color=INK)


def _text_width(text, size):
    return TextPath((0, 0), text or " ", size=size, prop=FontProperties()).get_extents().width


def _occupied(axes, nx=160, ny=120):
    """Running count of the plot cells that a curve passes through."""
    grid = np.zeros((nx + 1, ny + 1))
    f = np.linspace(0, 1, 8)[:, None, None]
    for ax in axes:
        if hasattr(ax, "xv_top"):
            grid[1:, 1 + int((1 - ax.xv_top) * ny):] = 1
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
    unit = max(_text_width(t, 10) for t in labels) / 10       # width of the longest name at 1 pt
    mx, my = 5 / w_pt, 5 / h_pt

    def size(fs, cols):
        return ((cols * (unit + 2.1) + (cols - 1) * 0.8 + 0.4) * fs / w_pt,
                (-(-n // cols) * 1.24 + 0.4) * fs / h_pt)

    count, spot = _occupied(axes), None
    top = max(6.0, round(st.tick_pt * 0.85 * 2) / 2)
    for fs in np.arange(top, 5.9, -0.5):
        for cols in (1, 2, 3):
            if cols <= n:
                spot = _free_spot(count, *size(fs, cols), mx, my)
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
            lo, hi = ax.get_ylim()
            if ax.get_yscale() == "log":
                ax.set_ylim(lo, lo * (hi / lo) ** (0.95 / (1 - room)))
            else:
                ax.set_ylim(lo, lo + (hi - lo) * 0.95 / (1 - room))     # the curves end at 95 %
        spot = mx, 1 - h - my
    leg = axes[-1].legend(handles, labels, loc="lower left", bbox_to_anchor=spot, fontsize=fs, ncols=cols,
                          borderaxespad=0, borderpad=0.2, labelspacing=0.22, handlelength=1.5, handletextpad=0.5,
                          columnspacing=0.8, framealpha=0.75, facecolor="white", edgecolor="none", fancybox=False)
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


def _place(axes, w_pt, h_pt, st: Style, top_pt=0.0):
    """Margins worked out from the text size, so panels line up and nothing is cut off."""
    def side(ax):
        return (st.label_pt * 1.3 + st.tick_pt * (0.56 * _tick_chars(ax) + 0.5) + 6) / w_pt
    left = side(axes[0])
    right = side(axes[1]) if len(axes) > 1 else (st.tick_pt * 0.9) / w_pt
    bottom = (st.label_pt * 1.4 + st.tick_pt * 1.4 + 2) / h_pt
    top = (top_pt + st.frame_lw + 2) / h_pt
    for a in axes:
        a.set_position([left, bottom, max(0.05, 1 - left - right), max(0.05, 1 - bottom - top)])
        long = _text_width(a.get_ylabel(), st.label_pt) / h_pt             # a long y label stays inside the figure
        room = 1 - top_pt / h_pt - 0.02
        a.yaxis.label.set_fontsize(st.label_pt * min(1, room / max(long, 1e-9)))
        half, low, high = min(long, room) / 2, bottom, 1 - top
        y = min(max((low + high) / 2, half + 0.01), room - half + 0.01)
        a.yaxis.label.set_y((y - low) / max(high - low, 0.05))


def shorten(text, n):
    return text if len(text) <= n else text[: n // 2 - 1] + "…" + text[-(n // 2 - 1):]
