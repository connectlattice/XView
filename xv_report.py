# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Report of an XRR layer model: one page as HTML and PDF, pictures, and every curve as a text file."""
from __future__ import annotations

import base64
import datetime
import html
from io import BytesIO
from pathlib import Path

import numpy as np

import xv_plots as pp
from xv_export import Picture, save_columns
from xv_model import compare_fringes, Problem, density_profile, model_rows, save_models, to_json

STYLE = """
body { font-family: "Segoe UI", Arial, sans-serif; color: #1E2329; max-width: 760px; margin: 24px auto; padding: 0 16px; font-size: 14px; }
h1 { font-size: 24px; margin: 0; padding: 12px 16px; background: #1B7F45; color: white; }
h2 { font-size: 17px; margin: 24px 0 8px; border-bottom: 2px solid #1B7F45; padding-bottom: 3px; }
table { border-collapse: collapse; width: 100%; }
th { background: #EEF1F4; text-align: right; } td { text-align: right; }
th, td { padding: 5px 9px; border: 1px solid #D3D8DE; } th.l, td.l { text-align: left; }
.note { background: #FFF7E3; border: 1px solid #EBD9A6; padding: 6px 10px; margin: 6px 0; }
img { max-width: 100%; display: block; margin: 8px auto; } .small { color: #5B6470; font-size: 12px; }
"""


def curves(entry_scan, r, model, lam):
    """{file name: (heads, columns)} of everything the fit used and gave"""
    x = r.x
    calc = r.fits[0][1]
    pr = Problem(model, entry_scan.x, entry_scan.y, lam)
    scale = float(np.median(calc / np.maximum(pr.curve(x), 1e-300)))                   # counts or counts per second
    unit = r.unit or "a.u."
    z, rho = density_profile(model)
    out = {"Measured.txt": (["2theta (deg)", f"Intensity ({unit})"], (x, r.y)),
           "Calculated.txt": (["2theta (deg)", f"Intensity ({unit})"], (x, calc)),
           "Residual.txt": (["2theta (deg)", "log10(measured/calculated)"], (x, pp.residual(r))),
           "Background.txt": (["2theta (deg)", f"Intensity ({unit})"], (x, np.full(len(x), model.background.value * scale))),
           "Density_profile.txt": (["Depth (nm)", "Density (g/cm3)"], (z, rho))}
    if "fringes" in r.params:
        out["Fringes.txt"] = (["2theta (deg)", "log10(I*q^4) without the slow decrease"], r.params["fringes"])
    if r.fft:
        out["Thickness_spectrum.txt"] = (["Thickness (nm)", "Strength"], r.fft)
    return out


def facts(scan, r, model, lam):
    s, z = model.spill.value, model.zero
    return [("Measured file", scan.path.name), ("Wavelength", f"{lam:.6g} Å"), ("Range of the fit", f"{model.r_min:g}° to {model.r_max:g}° in 2θ"),
            ("Deviation of the fit", f"{model.chi:.2f} (about 1 or less is good)" if model.fitted else "not fitted"),
            ("Resolution (FWHM in 2θ)", f"{model.width.value:.3f}°"), ("Beam longer than the sample up to", f"{s:.3f}° in 2θ"), *([("Sample length, beam height", f"{model.length:g} mm, {model.beam:g} mm")] if model.beam and model.length else []),
            ("2θ shift", f"{z.value:+.4f}°" + ("" if z.fit else " (fixed)"))]


def table_text(model):
    out = []
    for row, layer in zip(model_rows(model), model.layers):
        def cell(v):
            return pp.value_text(v.value, v.err) + ("" if v.fit else " (fixed)")
        out.append([row[0], layer.material, "–" if row[0] == "Substrate" else cell(layer.thickness), cell(layer.density), cell(layer.roughness)])
    return out


HEADS = ("Layer", "Material", "Thickness (nm)", "Density (g/cm³)", "Roughness (nm)")


def pdf(path, title, info, rows, notes, pictures, foot):
    """One or two A4 pages, drawn with Matplotlib"""
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure
    import textwrap
    layers, fit, depth = pictures
    W, H = 8.27, 11.69

    def page():
        fig = Figure(figsize=(W, H))
        bar = fig.add_axes([0, 1 - 0.62 / H, 1, 0.62 / H])
        bar.set_facecolor("#1B7F45")
        bar.set_xticks([])
        bar.set_yticks([])
        for sp in bar.spines.values():
            sp.set_visible(False)
        bar.text(0.6 / W, 0.5, title, color="white", fontsize=15, weight="bold", va="center", parse_math=False)
        fig.text(0.6 / W, 0.35 / H, foot, fontsize=7.5, color="#5B6470")
        return fig

    def put(fig, pic, top, height):
        img = pic.pixels()
        w = height * img.width / img.height
        k = min(1, (W - 1.2) / w)
        ax = fig.add_axes([(W - w * k) / 2 / W, (top - height * k) / H, w * k / W, height * k / H])
        ax.imshow(np.asarray(img), interpolation="lanczos", aspect="auto")
        ax.set_axis_off()
    with PdfPages(path) as out:
        fig = page()
        y = H - 1.0
        for a, b in info:
            fig.text(0.6 / W, y / H, a, fontsize=9.5, color="#5B6470")
            fig.text(3.1 / W, y / H, b, fontsize=9.5, parse_math=False)
            y -= 0.215
        y -= 0.15
        high = 0.27 * (len(rows) + 1)
        ax = fig.add_axes([0.6 / W, (y - high) / H, (W - 1.2) / W, high / H])
        ax.set_axis_off()
        t = ax.table([list(r) for r in rows], colLabels=HEADS, loc="center", bbox=[0, 0, 1, 1], colWidths=[0.14, 0.24, 0.2, 0.22, 0.2])
        t.auto_set_font_size(False)
        t.set_fontsize(9)
        for (i, j), c in t.get_celld().items():
            c.set_edgecolor("#D3D8DE")
            c.get_text().set_horizontalalignment("left" if j < 2 else "right")
            if i == 0:
                c.set_facecolor("#EEF1F4")
                c.get_text().set_weight("bold")
        y -= high + 0.2
        for n in notes:
            for k, line in enumerate(textwrap.wrap(n, 112)):
                fig.text(0.6 / W, y / H, ("•  " if k == 0 else "    ") + line, fontsize=8.5, color="#4A3A0A", parse_math=False)
                y -= 0.17
        y -= 0.1
        if y - 0.6 < 3.6:
            out.savefig(fig)
            fig, y = page(), H - 0.9
        put(fig, layers, y, min(3.7, y - 0.7))
        out.savefig(fig)
        fig = page()
        put(fig, fit, H - 0.9, 5.2)
        put(fig, depth, H - 6.3, 4.4)
        out.savefig(fig)
        out.infodict()["Title"] = title


def save_report(folder, name, scan, r, lam, app="XView", colors=None):
    """Writes everything into the folder. Returns the files; the first one is the HTML page."""
    model = r.model
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    st = pp.Style(width_mm=170, height_mm=125, label_pt=13, tick_pt=11, frame_lw=1.3, line_lw=1.2, **(colors or {}))
    figs = {"Layers.png": pp.layers_figure(model), "Fit.png": pp.fit_figure(r, st),
            "Density_profile.png": pp.scan_figure(r, pp.replace_size(st, 170, 90), pp.View(), "depth")}
    pictures = {n: Picture(f, 200) for n, f in figs.items()}
    files = []

    def add(n, fn):
        fn(folder / n)
        files.append(folder / n)
    title = f"XRR report: {name}"
    when = datetime.date.today().isoformat()
    info, rows = [*facts(scan, r, model, lam), ("Date of the report", when)], table_text(model)
    other = compare_fringes(model, r.thickness, r.minima is None or len(r.minima) < 4)
    notes = [*model.notes, *([other] if other else [])]
    foot = f"Made with {app}. The number in brackets is the uncertainty of the last digits, {'from the spread of several fits with other ranges, 2θ zero and surface layer' if model.checked else 'from the counting noise only. The real one is larger'}."
    data = curves(scan, r, model, lam)

    def picture(n):
        b = BytesIO()
        pictures[n].save(b, "png")
        return f"<img alt='{n}' src='data:image/png;base64,{base64.b64encode(b.getvalue()).decode()}'>"
    e = html.escape
    body = [f"<h1>{e(title)}</h1>", "<h2>Measurement and fit</h2><table>", *(f"<tr><td class=l>{e(a)}</td><td class=l>{e(b)}</td></tr>" for a, b in info), "</table>",
            "<h2>Layers</h2><table><tr>" + "".join(f"<th{' class=l' if i < 2 else ''}>{e(h)}</th>" for i, h in enumerate(HEADS)) + "</tr>",
            *("<tr>" + "".join(f"<td{' class=l' if i < 2 else ''}>{e(v)}</td>" for i, v in enumerate(row)) + "</tr>" for row in rows), "</table>",
            *(f"<p class=note>{e(n)}</p>" for n in notes), picture("Layers.png"), "<p class=small>The thicknesses in the drawing are not to scale.</p>",
            "<h2>Measured and calculated curve</h2>", picture("Fit.png"),
            "<p class=small>Below: log₁₀ of measured / calculated. Gray areas were not used in the fit.</p>",
            "<h2>Density profile</h2>", picture("Density_profile.png"),
            "<h2>Files</h2><p>" + ", ".join(e(n) for n in [*data, "Layers.csv", "Model.json"]) + "</p>", f"<p class=small>{e(foot)}</p>"]
    add("XRR_report.html", lambda p: p.write_text(f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{e(title)}</title><style>{STYLE}</style></head>"
                                                  f"<body>{''.join(body)}</body></html>", encoding="utf-8"))
    add("XRR_report.pdf", lambda p: pdf(p, title, info, rows, notes, list(pictures.values()), foot))
    for n, pic in pictures.items():
        add(n, lambda p, pic=pic: pic.save(p, "png"))
    for n, (heads, columns) in data.items():
        add(n, lambda p, h=heads, c=columns: save_columns(p, h, *c))
    add("Layers.csv", lambda p: save_models([(name, model)], p))
    add("Model.json", lambda p: p.write_text(to_json(model), encoding="utf-8"))
    return files
