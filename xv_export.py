# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Data tables for Origin, pictures and PowerPoint slides."""
from __future__ import annotations

from io import BytesIO

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from PIL import Image

import xv_plots as pp
from xv_model import density_profile


# --------------------------------------------------------------------------
# Data. A column is (long name, unit, comment, values): the three header rows of Origin
# --------------------------------------------------------------------------
def scan_columns(name, r):
    """Measured data and fit of one measurement, at the measured angles"""
    x = pp.AXIS.get(r.axis, "Angle (°)").split(" (")[0]
    out = [(x, "°", name, r.x), ("Intensity", r.unit, name, r.y)]
    if r.smooth is not None:
        out.append(("Smoothed", r.unit, name, r.smooth))
    if r.kind in ("XRD", "PHI") and r.fits:
        y = np.full(len(r.x), np.nan)
        for a, b in r.fits:
            m = (r.x >= a[0] - 1e-9) & (r.x <= a[-1] + 1e-9)
            y[m] = np.interp(r.x[m], a, b)
        out.append(("Fit", r.unit, name, y))
    if r.kind == "RC" and r.fits:
        out.append(("Fit", r.unit, name, np.interp(r.x, *r.fits[0])))
        out += [(f"Peak {i}", r.unit, name, np.interp(r.x, *p)) for i, p in enumerate(r.parts, 1)]
        if r.gauss:
            out.append(("Gauss fit", r.unit, name, np.interp(r.x, *r.gauss)))
    if r.model:
        out.append(("Layer model", r.unit, name, r.fits[0][1]))
    return out


def origin_tables(groups, views):
    """groups: {kind: [(legend text, result), ...]}. Returns [(sheet name, columns), ...]"""
    out = []
    for kind, items in groups.items():
        if not items:
            continue
        v, sheet = views[kind], {"RC": "Rocking", "PHI": "Phi"}.get(kind, kind)
        out.append((sheet, [c for name, r in items for c in scan_columns(name, r)]))
        columns = []
        for i, (name, r) in enumerate(items):
            text, unit = pp.x_label([r], v).split(" (")[0], "1/Å" if v.x == "q" and kind in ("XRD", "XRR") else "°"
            columns += [(text, unit, name, pp.shown_x(r, v, r.x)),
                        ("Plotted intensity", "a.u.", name, pp.shown_y(r, v, r.x, pp.curve_of(r), pp.factor(r, v, i, True) if kind != "PHI" else (1.0, 0.0)))]
        out.append((f"{sheet}_as_plotted", columns))
        if kind == "XRR":
            columns = [c for name, r in items if r.fft for c in (("Thickness", "nm", name, r.fft[0]), ("Strength", "a.u.", name, r.fft[1]))]
            if columns:
                out.append(("XRR_thickness", columns))
            columns = [c for name, r in items if r.model for z, rho in [density_profile(r.model)]
                       for c in (("Depth", "nm", name, z), ("Density", "g/cm³", name, rho))]
            if columns:
                out.append(("XRR_depth", columns))
    return out


def _rows(columns):
    for k in range(3):
        yield [c[k] for c in columns]
    for i in range(max(len(c[3]) for c in columns)):
        yield [float(f"{c[3][i]:.10g}") if i < len(c[3]) and np.isfinite(c[3][i]) else None for c in columns]


def save_origin_xlsx(tables, path):
    from openpyxl import Workbook
    from openpyxl.utils import get_column_letter
    wb = Workbook(write_only=True)
    for name, columns in tables:
        ws = wb.create_sheet(name)
        for i in range(len(columns)):
            ws.column_dimensions[get_column_letter(i + 1)].width = 16
        for row in _rows(columns):
            ws.append(row)
    wb.save(path)


def save_origin_txt(columns, path):
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        for row in _rows(columns):
            f.write("\t".join("" if v is None else str(v) for v in row) + "\r\n")


def save_csv(columns, path):
    """One measurement with its fits"""
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        f.write(",".join(c[0] + (f" ({c[1]})" if c[1] else "") for c in columns) + "\r\n")
        for row in list(_rows(columns))[3:]:
            f.write(",".join("" if v is None else str(v) for v in row) + "\r\n")


def save_columns(path, heads, *columns):
    """Plain text with tabs and one line of names, for any program"""
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        f.write("\t".join(heads) + "\r\n")
        for row in zip(*columns):
            f.write("\t".join(f"{v:.7g}" for v in row) + "\r\n")


# --------------------------------------------------------------------------
# Pictures and slides
# --------------------------------------------------------------------------
class Picture:
    """A figure drawn once at the final resolution and saved in any number of formats."""
    def __init__(self, fig, dpi):
        self.fig, self.dpi, self.size = fig, dpi, tuple(fig.get_size_inches())
        self._pixels = None

    def pixels(self):
        if self._pixels is None:
            old = self.fig.dpi
            self.fig.set_dpi(self.dpi)
            canvas = FigureCanvasAgg(self.fig)
            canvas.draw()
            self._pixels = Image.fromarray(np.array(np.asarray(canvas.buffer_rgba())[..., :3]))   # plain RGB
            self.fig.set_dpi(old)
        return self._pixels

    def save(self, target, fmt):
        if fmt in ("pdf", "svg"):
            self.fig.savefig(target, format=fmt, facecolor="white")
            return
        opt = {"tiff": {"compression": "tiff_lzw"}, "jpg": {"quality": 95, "subsampling": 0}}.get(fmt, {})
        self.pixels().save(target, {"jpg": "JPEG"}.get(fmt, fmt.upper()), dpi=(self.dpi, self.dpi), **opt)


class Slides:
    """One PowerPoint file. Figures with the same title in a row share a slide."""
    def __init__(self):
        self.pages = []

    def add(self, title, picture):
        pic = BytesIO()
        picture.save(pic, "png")
        if not self.pages or self.pages[-1][0] != title:
            self.pages.append((title, []))
        self.pages[-1][1].append((pic, *picture.size))

    def save(self, path):
        from pptx import Presentation
        from pptx.dml.color import RGBColor
        from pptx.enum.text import MSO_ANCHOR
        from pptx.util import Inches, Pt
        prs = Presentation()
        prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
        layout = next(x for x in prs.slide_layouts if x.name == "Title Only")
        for title, pics in self.pages:
            slide = prs.slides.add_slide(layout)
            t = slide.shapes.title
            t.left, t.top, t.width, t.height = Inches(0.5), Inches(0.3), Inches(12.333), Inches(0.8)
            t.text_frame.text = title
            t.text_frame.vertical_anchor = MSO_ANCHOR.MIDDLE
            run = t.text_frame.paragraphs[0].runs[0].font
            run.size, run.bold, run.name, run.color.rgb = Pt(26), True, "Arial", RGBColor(0x1E, 0x23, 0x29)
            gap, W, H = 0.3, 12.333, 5.9
            k = min((W - gap * (len(pics) - 1)) / sum(w for _, w, _ in pics), H / max(h for *_, h in pics))
            x = (13.333 - k * sum(w for _, w, _ in pics) - gap * (len(pics) - 1)) / 2
            for pic, w, h in pics:
                pic.seek(0)
                shape = slide.shapes.add_picture(pic, Inches(x), Inches(1.2 + (H - k * h) / 2), Inches(k * w), Inches(k * h))
                shape.name = title
                x += k * w + gap
        prs.save(path)
