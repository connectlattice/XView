# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Describe a finished figure in plain numbers, so that xv_send.py can rebuild it in Origin."""
from __future__ import annotations

import re

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_hex, to_rgba

import xv_plots as pp


def rich(text):
    r"""Small letters the way Origin writes them: q$^4$ becomes q\+(4)"""
    text = pp.plain(text)
    text = re.sub(r"([_^])(?:\{([^{}]*)\}|(\w))", lambda m: ("\\-(" if m[1] == "_" else "\\+(") + (m[2] or m[3]) + ")", text) if "$" in text else text
    return text.replace("$", "")


def _values(v):
    """None where there is no number: a gap in the curve"""
    return [float(f"{x:.10g}") if np.isfinite(x) else None for x in np.asarray(v, float)]


def _color(c):
    """Origin has no see-through lines here: the color as it looks on white"""
    r, g, b, a = to_rgba(c)
    return to_hex([1 - a + a * v for v in (r, g, b)])


def _middle(t, ax, seen, size=0.0, turn=0.0):
    """Middle of a text or legend in the numbers of the axes. size, turn: of the letters. Origin takes the middle of the line, with
    the room above the letters, so its letters stand 0.06 of their size lower than here"""
    b, up, a = t.get_window_extent(seen), 0.06 * size * ax.figure.dpi / 72, np.radians(turn)
    x, y = ax.transData.inverted().transform(((b.x0 + b.x1) / 2 - up * np.sin(a), (b.y0 + b.y1) / 2 + up * np.cos(a)))
    return {"x": float(x), "y": float(y)} if np.isfinite((x, y)).all() else {"x": None, "y": None}


def _text(t, ax, seen, **more):
    return {"text": rich(t.get_text()), "size": float(t.get_fontsize()), "color": _color(t.get_color()), "rotate": float(t.get_rotation()),
            **_middle(t, ax, seen, t.get_fontsize(), t.get_rotation()), **more}


def _every(line, ax):
    """1: a symbol at every point, 5: at one of five points. Evenly spaced symbols become the same number of symbols"""
    n = line.get_markevery()
    if not isinstance(n, float):
        return n or 1
    p = line.get_transform().transform(np.column_stack(line.get_data()).astype(float))
    p = p[np.isfinite(p).all(axis=1)]
    a, b = ax.transAxes.transform([[0, 0], [1, 1]])
    symbols = np.hypot(*np.diff(p, axis=0).T).sum() / np.hypot(*(b - a)) / n
    return max(1, round(len(p) / max(1, symbols)))


def _curves(ax, name):
    """Every curve once. Lines that belong together (reference lines, peaks of one crystal) become one curve with gaps"""
    out, groups = [], {}
    back = ax.transData.inverted()
    clean = {w: pp.flat(getattr(ax, "xv_titles", {}).get(w) or "") for w in "xy"}
    head = {w: re.fullmatch(r"(.*?)(?: \(([^()]*)\))?", clean[w]).groups(default="") for w in "xy"}
    drawn = 0
    for line in sorted(ax.get_lines(), key=lambda v: v.get_zorder()):
        if not line.get_visible():
            continue
        x, y = np.asarray(line.get_xdata(), float), np.asarray(line.get_ydata(), float)
        if line.get_transform() != ax.transData:
            x, y = back.transform(line.get_transform().transform(np.column_stack([x, y]))).T
        if not len(x):
            continue
        label = str(line.get_label())
        auto = label.startswith("_")
        (symbol, inside), style, size = getattr(line, "xv_symbol", ("", "")), line.get_linestyle(), float(line.get_markersize())
        joined = style not in ("None", "", " ")
        c = {"color": _color(line.get_color()), "width": float(line.get_linewidth()), "line": joined, "style": style if style in ("-", ":", "-.") else "--",
             "symbol": symbol, "size": size, "inside": inside, "edge": min(100, round(200 * line.get_markeredgewidth() / size)), "every": _every(line, ax), "legend": "", "order": 0}
        if line.get_gid() == "ref":
            key = c["color"], c["width"], c["style"], label if re.match(r"_[A-Z]", label) else ""
            if key in groups:
                g = groups[key]
                g["x"] += [None, *_values(x)]
                g["y"] += [None, *_values(y)]
                continue
            groups[key] = c
            shown = label[1:] if re.match(r"_[A-Z]", label) else "Reference lines"
        elif line.get_gid() == "data":
            shown = name if auto else pp.flat(label)
        else:
            shown = "Fit" if auto and not re.match(r"_[A-Z]", label) else pp.flat(label.lstrip("_"))
        if not auto and pp.has_legend(ax):
            c["legend"], c["order"] = rich(label), drawn
        drawn += 1
        c |= {"name": shown, "x": _values(x), "y": _values(y), "xname": head["x"][0] or "X", "xunit": head["x"][1], "yname": head["y"][0] or "Y", "yunit": head["y"][1]}
        out.append(c)
    same = {n: [c for c in out if c["name"] == n and not c["legend"]] for n in ("Fit", "Reference lines")}
    for n, group in same.items():
        for i, c in enumerate(group if len(group) > 1 else (), 1):
            c["name"] = f"{n} {i}"
    edges = sorted({round(float(v), 6) for q in ax.patches if q.get_gid() == "band" for v in (q.get_x(), q.get_x() + q.get_width())})
    edges = [v for v in edges if ax.get_xlim()[0] < v < ax.get_xlim()[1]]
    if edges:                                            # colored layers: thin lines between them
        lo, hi = ax.get_ylim()
        out.append({"color": pp.GRAY, "width": 0.75, "line": True, "style": "--", "symbol": "", "size": 0.0, "inside": "", "edge": 0, "every": 1, "legend": "", "order": 0, "name": "Layer borders",
                    "x": [w for v in edges for w in (v, v, None)][:-1], "y": [w for _ in edges for w in (float(lo), float(hi), None)][:-1],
                    "xname": head["x"][0], "xunit": head["x"][1], "yname": head["y"][0], "yunit": head["y"][1]})
    if pp.has_legend(ax):                                # the order of the legend, not the one of drawing
        order = {rich(t): i for i, t in reversed(list(enumerate(ax.get_legend_handles_labels()[1])))}
        for c in out:
            c["order"] = order.get(c["legend"], 0)
    return out


def _axis(ax, which, seen):
    axis = ax.xaxis if which == "x" else ax.yaxis
    lo, hi = ax.get_xlim() if which == "x" else ax.get_ylim()
    kind = {"log": "log", "function": "sqrt"}.get(axis.get_scale(), "linear")
    big, small = axis.get_tick_params("major"), axis.get_tick_params("minor")
    side = "bottom" if which == "x" else "left"
    major = np.array([v for v in axis.get_majorticklocs() if lo <= v <= hi])
    minor = np.array([v for v in axis.get_minorticklocs() if lo <= v <= hi])
    scaled = np.log10(major) if kind == "log" and len(major) else major
    step = float(np.median(np.diff(scaled))) if len(major) > 1 else None
    between = 0
    if len(major) > 1 and len(minor):
        between = int(max(((minor > a * (1 + 1e-9) if a > 0 else minor > a + 1e-12) & (minor < b - abs(b) * 1e-9)).sum() for a, b in zip(major, major[1:])))
        if kind == "log":                                # Origin counts them in every decade, also where a number is left out
            between = min(between, 8)
    ticks = 0
    if len(major) and big.get(side, True) and big.get("length", 1) > 0:
        ticks += {"in": 1, "out": 2, "inout": 3}[big.get("direction", "in")]
    if between and small.get(side, True) and small.get("length", 1) > 0:
        ticks += {"in": 4, "out": 8, "inout": 12}[small.get("direction", "in")]
    label = axis.label
    frame = ax.spines[side]
    return {"from": float(lo), "to": float(hi), "scale": kind, "step": float(f"{step:.6g}") if step else None,
            "first": float(major[0]) if len(major) and getattr(ax, "xv_low", 0) and which == "y" else None,      # no ticks in the strip of the crystals
            "minor": between, "ticks": ticks, "numbers": bool(len(major) and big.get(f"label{side}", True)),
            "size": float(axis.get_ticklabels()[0].get_fontsize()) if axis.get_ticklabels() else 12.0,
            "frame": float(frame.get_linewidth()), "tick_width": float(big.get("width", frame.get_linewidth() * 0.75)), "tick_length": float(big.get("length", 4)),
            "title": _text(label, ax, seen) if label.get_text() and label.get_visible() else None}


def describe(fig, name, sheet, names, limits=None):
    """One graph page. names: what the measured curve of every panel is called. limits: ranges from the screen, [(x, y), ...] or None"""
    canvas = FigureCanvasAgg(fig)
    axes = [a for a in fig.axes if a.get_visible() and a.axison]
    for ax, lim in zip(axes, limits or ()):
        if lim:
            ax.set_xlim(lim[0])
            ax.set_ylim(lim[1])
    canvas.draw()
    seen = canvas.get_renderer()
    full = fig.bbox
    w, h = (float(v) * 25.4 for v in fig.get_size_inches())
    layers = []
    for ax, title in zip(axes, names):
        b = ax.get_window_extent(seen)
        inside = [t for t in ax.texts if t.get_visible() and t.get_text().strip()]
        texts = []
        for t in inside:
            c = t.get_window_extent(seen)
            u, v = ax.transAxes.inverted().transform(((c.x0 + c.x1) / 2, (c.y0 + c.y1) / 2))
            if -0.02 <= u <= 1.02 and -0.02 <= v <= 1.02:
                texts.append(_text(t, ax, seen, scales=hasattr(t, "xy")))                # labels at a place of the curve move with it
        if ax.get_title():
            texts.append(_text(ax.title, ax, seen))
        legend = ax.get_legend()
        if legend is not None:
            legend = {"size": float(legend.get_texts()[0].get_fontsize()), "color": pp.INK, "columns": int(getattr(legend, "_ncols", 1)), **_middle(legend, ax, seen)}
        layers.append({"box": [w * (b.x0 - full.x0) / full.width, h * (full.y1 - b.y1) / full.height, w * b.width / full.width, h * b.height / full.height],     # mm
                       "x": _axis(ax, "x", seen), "y": _axis(ax, "y", seen), "curves": _curves(ax, title), "texts": texts, "legend": legend})
    for f, own in ((fig, axes), *((s, [a for a in s.axes]) for s in fig.subfigs)):       # titles that belong to the whole page or to one panel of it
        for t in f.texts:
            if t.get_visible() and t.get_text().strip() and own and own[len(own) // 2] in axes:
                ax = own[len(own) // 2]
                layers[axes.index(ax)]["texts"].append(_text(t, ax, seen))
    return {"name": name, "sheet": sheet, "width": w, "height": h, "layers": layers}


def measured(columns):
    """Columns of xv_export.scan_columns for a sheet of the workbook"""
    return [[pp.flat(n), unit, pp.flat(note), _values(v), "X" if i == 0 else "Y"] for i, (n, unit, note, v) in enumerate(columns)]
