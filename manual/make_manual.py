# SPDX-License-Identifier: GPL-3.0-only
"""Makes ../XView_Manual.pdf from manual.html, with fresh pictures of made-up curves, and the pictures of the README.
Needs weasyprint and the font Inter. Run it on Linux:  python manual/make_manual.py"""
import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TMP = Path(tempfile.mkdtemp(prefix="xview_manual"))
(TMP / "screen.json").write_text(json.dumps({"screens": [{"name": "a", "x": 0, "y": 0, "width": 1920, "height": 1200, "logicalDpi": 96,
                                                          "logicalBaseDpi": 96, "dpr": 1}]}))
os.environ.update(QT_QPA_PLATFORM=f"offscreen:configfile={TMP / 'screen.json'}", QT_SCALE_FACTOR="2")
sys.path.insert(0, str(ROOT))
import app as A      # noqa: E402
import xv_synthetic      # noqa: E402
from PySide6.QtCore import QPoint, QRect, QSettings      # noqa: E402

IMG = HERE / "img"
shutil.rmtree(IMG, ignore_errors=True)
IMG.mkdir()
q = A.QApplication([])
q.setStyle("Fusion")
q.setPalette(A.light_palette())
q.setStyleSheet(A.QSS)
data = TMP / "Data"
data.mkdir()
files = {p.stem: p for p in xv_synthetic.write(data)}


def go():
    for _ in range(6):
        q.processEvents()


def window(names, w=1400, h=820):
    win = A.Main(QSettings(str(TMP / f"{len(list(TMP.iterdir()))}.ini"), QSettings.IniFormat))
    win.materials = ["ZnO", "MgO"]
    win.resize(w, h)
    win.show()
    old = win.show_title

    def title():
        old()
        win.strip.set_text(win.windowTitle().replace(str(data), r"C:\Data"))
    win.show_title = title
    if names:
        win.add_files([files[n] for n in names], remember=False)
        win.files.selectRow(0)
    title()
    return win


def save(name, widget, rect=None):
    go()
    (widget.grab(rect) if rect else widget.grab()).save(str(IMG / f"{name}.png"))


def right(name, win):
    """Tabs, plot and table"""
    win.fit.stop()
    win.refresh_plot()
    save(name, win.tabs.parentWidget())


def top(name, win):
    """Tabs and plot"""
    win.fit.stop()
    win.refresh_plot()
    save(name, win.tabs)


def part(name, win, widget):
    go()
    save(name, win, QRect(widget.mapTo(win, QPoint(-2, -2)), widget.size() + A.QSize(4, 4)))


def tab(win, key):
    win.tabs.setCurrentIndex([k for k, _ in A.TABS].index(key))
    go()


win = window([])
save("empty", win)
win.close()
A.start_screen().pixmap().save(str(IMG / "start.png"))

win = window(["XRD_A", "XRD_B", "XRD_C", "XRR_A", "RC_A", "RC_B", "Layer_A_phi", "Layer_B_phi", "Substrate_phi"])
save("main", win)
part("left_xrd", win, win.box)
tab(win, "XRD")
win.labels.setChecked(True)
right("xrd", win)
save("readme_xrd", win)
win.scale.setCurrentIndex(win.scale.findData("sqrt"))
top("sqrt", win)
win.scale.setCurrentIndex(win.scale.findData("log"))
win.open_axes()
d = win.axes_dialog
d.titles["xrd_a"].setText("2-Theta (deg)")
d.ticks["xrd_a"][0].setCurrentIndex(2)
d.ticks["xrd_log"][1].setCurrentIndex(3)
d.apply()
save("axes", d)
d.reset()
d.close()
d = A.ReferenceDialog(win)
d.show()
go()
d.list.scrollToItem(d.list.findItems("ZnO", A.Qt.MatchExactly)[0], A.QAbstractItemView.PositionAtTop)
save("reference", d)
d.close()
tab(win, "scan")
for name, cls in (("peaks", A.PeaksPanel), ("smooth", A.SmoothPanel), ("type", A.KindPanel), ("machine", A.MachinePanel)):
    win.panel(cls)
    p = win.panels[cls]
    if name == "peaks":
        p.lo.setValue(33.4)
        p.hi.setValue(35.4)
    if name == "smooth":
        p.method.setCurrentIndex(2)
        p.points.setValue(15)
        go()
        save(name, p)
        win.plots["scan"].fig.axes[0].set_xlim(30, 35)
        win.plots["scan"].canvas.draw()
        save("smoothed", win.tabs)
        p.method.setCurrentIndex(0)
        p.close()
        continue
    save(name, p)
    p.close()

i = next(i for i, e in enumerate(win.entries) if e.kind == "RC")
win.files.selectRow(i)
right("rocking", win)
win.open_rocking()
p = win.panels[A.RockingPanel]
p.resize(1240, 960)
p.compare()
save("rocking_fit", p)
p.close()

tab(win, "PHI")
part("left_phi", win, win.box)
for e, text in zip(win.active_kind("PHI"), ("Layer A", "Layer B", "Substrate")):
    e.legend_text = text
win.refresh_view()
right("phi", win)
save("readme_phi", win)
win.files.selectRow(0)
d = A.ExportDialog(win, win.active(), win.current())
d.folder.setText(r"C:\Data\Results")
d.show()
save("export", d)
d.close()
win.close()

win = window(["XRR_A", "XRR_B", "XRR_stack"])
right("xrr", win)
e = win.entries[2]
win.files.selectRow(2)
e.model = A.xm.new_model(["MgO", "ZnO", "Si (100)"], [32, 15])
A.xm.start_values(e.model, e.scan.x, e.scan.y, e.lam)
d = A.ModelDialog(win, e)
d.resize(1400, 1000)
d.show()
go()
d.keep_model()
d.start(refine=True)
while d.steps:
    d.work()
go()
save("model", d)
d.close()
folder = TMP / "report"
folder.mkdir()
win.write_report(e, folder, quiet=True)
made = next(folder.iterdir())
print(sorted(p.name for p in made.iterdir()))
for name in ("Layers.png", "Fit.png"):
    shutil.copy(made / name, IMG / f"report_{name.lower()}")
shutil.copy(made / "XRR_report.pdf", TMP / "report.pdf")
shown = [("Delete" if k == "Del" else k, t) for k, t in win.shortcuts()]
half = (len(shown) + 1) // 2
cell = lambda i: "<td><b>{}</b></td><td>{}</td>".format(*shown[i]) if i < len(shown) else "<td></td><td></td>"      # noqa: E731
keys = "".join(f"<tr>{cell(i)}{cell(i + half)}</tr>" for i in range(half))
win.close()

from PIL import Image      # noqa: E402
import weasyprint      # noqa: E402
for a, b in (("readme_xrd", "xrd"), ("model", "xrr"), ("readme_phi", "phi")):
    pic = Image.open(IMG / f"{a}.png").convert("RGB")
    pic.resize((1400, round(pic.height * 1400 / pic.width)), Image.LANCZOS).quantize(200).save(ROOT / "assets" / f"{b}.png", optimize=True)
text = (HERE / "manual.html").read_text(encoding="utf-8").replace("{{VERSION}}", A.VERSION).replace("{{KEYS}}", keys)
page = weasyprint.HTML(string=text, base_url=str(HERE) + "/").render(optimize_images=True)
page.write_pdf(ROOT / "XView_Manual.pdf", optimize_images=True, dpi=170)
print(len(page.pages), "pages")
if "--keep" not in sys.argv:
    shutil.rmtree(IMG)
shutil.rmtree(TMP, ignore_errors=True)
