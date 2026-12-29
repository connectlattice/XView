# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""XView (XRD, XRR, rocking curves, phi scans): desktop interface. Start with:  python app.py"""
from __future__ import annotations

import sys

if __name__ == "__main__" and len(sys.argv) == 3 and sys.argv[1] == "--origin":       # the helper that talks to Origin, see xv_send.py
    import xv_send
    sys.exit(xv_send.main(sys.argv[2]))

import html
import json
import math
import re
import shutil
import tempfile
import time
from copy import deepcopy
from dataclasses import asdict, replace
from pathlib import Path

from PySide6.QtCore import QPoint, QPointF, QProcess, QSettings, QSize, Qt, QTimer, QUrl, Signal
from PySide6.QtGui import (QAction, QActionGroup, QColor, QDesktopServices, QFont, QIcon, QImage, QKeySequence, QPainter, QPainterPath, QPalette,
                           QPen, QPixmap, QShortcut)
from PySide6.QtNetwork import QNetworkAccessManager, QNetworkProxyFactory, QNetworkReply, QNetworkRequest, QSslSocket
from PySide6.QtWidgets import (
    QAbstractItemView, QApplication, QButtonGroup, QCheckBox, QColorDialog, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox,
    QFileDialog, QFormLayout, QFrame, QGridLayout, QGroupBox, QHBoxLayout, QHeaderView, QInputDialog, QLabel, QLineEdit,
    QListWidget, QListWidgetItem, QMainWindow, QMenu, QMenuBar, QMessageBox, QProgressDialog, QProgressBar, QPushButton, QRadioButton, QScrollArea, QSizePolicy, QSpinBox, QSplitter,
    QTableWidget, QTableWidgetItem, QTabWidget, QTextBrowser, QSplashScreen, QToolButton, QVBoxLayout, QWidget)

APP = "XView"
VERSION = "1.6"
HERE = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parent))    # also right inside the .exe
STRIP = "#1B7F45"                      # green of the title strip
LOGO = HERE / "assets" / "xview_logo.png"


def start_screen():
    """Logo and version, shown while the rest of the program loads"""
    k = 2
    pic = QPixmap(440 * k, 250 * k)
    pic.fill(QColor("#FFFFFF"))
    q = QPainter(pic)
    q.setRenderHints(QPainter.Antialiasing | QPainter.SmoothPixmapTransform | QPainter.TextAntialiasing)
    q.fillRect(0, 0, 440 * k, 6 * k, QColor(STRIP))
    q.drawPixmap(34 * k, 62 * k, 120 * k, 120 * k, QPixmap(str(LOGO)))

    def text(y, size, words, color, bold=False):
        f = QFont()
        f.setPixelSize(size * k)
        f.setBold(bold)
        q.setFont(f)
        q.setPen(QColor(color))
        q.drawText(178 * k, y * k, words)
    text(106, 40, APP, "#1E2329", True)
    text(134, 16, f"Version {VERSION}", "#5B6470")
    text(162, 13, "XRD, XRR, rocking curves and phi scans", "#5B6470")
    text(224, 11, "Starting…", "#7A828D")
    q.setPen(QColor("#B9C0C9"))
    q.drawRect(0, 0, 440 * k - 1, 250 * k - 1)
    q.end()
    pic.setDevicePixelRatio(k)
    screen = QSplashScreen(pic)
    screen.show()
    return screen


SPLASH = None
if __name__ == "__main__" and "--selftest" not in sys.argv:
    _app = QApplication(sys.argv)
    SPLASH = start_screen()
    _app.processEvents()

import matplotlib                                                          # noqa: E402  (this takes a moment, so the start screen comes first)
matplotlib.use("QtAgg")
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure
from matplotlib.path import Path as Curve
import matplotlib.image

import numpy as np

import xv_colors as fc
import xv_export as fx
import xv_cif as xc
import xv_model as xm
import xv_origin as xo
import xv_phi as xp
import xv_plots as pp
import xv_report as xr
import xv_rocking as rc
import xv_zscan as xz
from xv_core import (CU_KA1, MATERIALS, OLD_NAMES, SHAPES, Options, Smoothing, angle_of, area_between, critical_angle, d_of, electron_density, mass_density, own_lines, parse_hkl, process,
                     q_of, reference_lines, save_table, spacing, table_columns, table_rows)
from xv_read import KINDS, SUPPORTED, WAVELENGTHS, DataError, load_file, tube_slit

COPYRIGHT = "Copyright (C) 2026 Shahbaz Afzal and the XView contributors"
WEBSITE = "https://connectlattice.net"
EMAIL = "shahbazafzal2216@gmail.com"
SOURCE = "https://github.com/connectlattice/XView"
MANUAL = "XView_Manual.pdf"
RELEASES = "https://api.github.com/repos/connectlattice/XView/releases?per_page=20"
TABS = (("scan", "Scan"), ("XRD", "XRD"), ("XRR", "XRR"), ("RC", "Rocking curve"), ("PHI", "Phi scan"), ("all", "All"))
NOUNS = {"XRD": "XRD scan", "XRR": "XRR curve", "RC": "rocking curve", "PHI": "phi scan"}
VIEW_KEYS = ("scale", "x", "norm", "offset", "fit", "labels", "tags")
FIRST_VIEWS = {"XRD": pp.View(offset=1.2), "XRR": pp.View(offset=1.2), "RC": pp.View(scale="lin"), "PHI": pp.View(scale="lin")}
_THREE = (("Linear scale", "lin"), ("Log scale", "log"), ("Square root scale", "sqrt"))
SCALES = {"XRD": _THREE, "XRR": (*_THREE, ("I × q⁴, log scale", "q4")), "RC": _THREE, "PHI": _THREE}
X_AXES = {"XRD": (("against 2θ", "angle"), ("against q", "q")), "XRR": (("against 2θ", "angle"), ("against q", "q")),
          "RC": (("against the angle", "angle"), ("centered at 0°", "center")), "PHI": (("against φ", "angle"),)}
# parts of notes that deserve a look at the note
WARN = ("not reliable", "points across", "do not agree", "additional peak", "No clear", "No peak", "Too few", "too short", "negative",
        "saturated", "uncertain", "approximate", "not moved", "not known", "does not show", "should have", "No second peak", "not evenly", "No good fit", "smoothed data", "give no FWHM")
AMBER, REDTXT, GREEN = QColor("#8A5A00"), QColor("#B3261E"), QColor("#1E6B3C")


def to_number(text):
    """'1256.64', '10,000' and '0,5' all work. Returns None if it is not a positive number."""
    s = str(text).strip().replace(" ", "")
    if re.fullmatch(r"\d{1,3}(,\d{3})+(\.\d+)?", s):
        s = s.replace(",", "")
    try:
        v = float(s.replace(",", "."))
    except ValueError:
        return None
    return v if 0 < v < float("inf") else None


def to_float(text):
    """Any number, '-4.5' or '1e-3' or '0,5'. None if it is not one."""
    try:
        v = float(str(text).strip().replace("−", "-").replace(",", "."))
    except ValueError:
        return None
    return v if abs(v) < float("inf") else None


def version_key(text):
    """'v1.10' gives (1, 10), so that 1.10 is newer than 1.9. None if it is not a version number."""
    m = re.fullmatch(r"v?(\d+(?:\.\d+)*)", str(text).strip())
    if not m:
        return None
    parts = [int(x) for x in m[1].split(".")]
    while len(parts) > 1 and parts[-1] == 0:      # 2.0 is the same as 2
        parts.pop()
    return tuple(parts)


def newest_release(releases):
    """Tag of the newest release on GitHub that has a Windows program to download. None if there is none."""
    tags = [r["tag_name"] for r in releases if not r.get("draft") and version_key(r["tag_name"])
            and any(a["name"].lower().endswith(".exe") for a in r.get("assets", []))]
    return max(tags, key=version_key, default=None)


def newer_version(releases):
    """(tag, address of the download) if a newer version is ready, otherwise None"""
    tag = newest_release(releases)
    if not tag or version_key(tag) <= version_key(VERSION):
        return None
    files = {a["name"]: a["browser_download_url"] for r in releases if r["tag_name"] == tag for a in r.get("assets") or () if a.get("state") == "uploaded"}
    safe = {n: u for n, u in files.items() if u.startswith(f"{SOURCE}/releases/download/")}
    setup = next((u for n, u in safe.items() if n.endswith("_Setup.exe")), None)
    if setup is None:                                     # GitHub needs some minutes to build the program after a release
        return None
    if not getattr(sys, "frozen", False):                 # started from the source
        return tag, f"{SOURCE}/releases/tag/{tag}"
    installed = (Path(sys.executable).parent / "unins000.exe").exists()
    return tag, setup if installed else next((u for n, u in safe.items() if n.endswith("_Portable.exe")), setup)


def show_number(v):
    return "" if v is None else f"{v:.10g}"


def strip_icon(colors, w=76, h=16):
    """The colors side by side in one small picture."""
    pic = QPixmap(w, h)
    pic.fill(QColor("#B9C0C9"))
    p = QPainter(pic)
    n = len(colors)
    for i, c in enumerate(colors):
        a, b = 1 + (w - 2) * i // n, 1 + (w - 2) * (i + 1) // n
        p.fillRect(a, 1, b - a, h - 2, QColor(c))
    p.end()
    icon = QIcon(pic)
    icon.addPixmap(pic, QIcon.Selected)   # keep the true color in a selected row
    return icon


def picture(draw, w, h=None):
    """An icon that is sharp on every screen. draw: function of a QPainter that works with w x h points"""
    icon, h = QIcon(), h or w
    for k in (1, 2, 3):
        pic = QPixmap(w * k, h * k)
        pic.setDevicePixelRatio(k)
        pic.fill(Qt.transparent)
        p = QPainter(pic)
        p.setRenderHint(QPainter.Antialiasing)
        draw(p)
        p.end()
        icon.addPixmap(pic)
    return icon


def paint_symbol(p, shape, fill, size, x, y, edge=1.2):
    """The same symbol as in the plots, with its middle at x, y"""
    m, ink = pp.symbol(shape, fill), QColor(pp.INK)
    p.setPen(QPen(ink, edge, Qt.SolidLine, Qt.FlatCap, Qt.MiterJoin))
    parts = [(m.get_path(), m.get_transform(), ink if fill == "solid" or pp.FILLS[fill] > 7 else Qt.white)]
    if m.get_alt_path() is not None:                         # the empty half
        parts.append((m.get_alt_path(), m.get_alt_transform(), Qt.white))
    for path, t, inside in parts:
        out = QPainterPath()
        for v, code in path.transformed(t).iter_segments(simplify=False):
            q = [QPointF(x + a * size, y - b * size) for a, b in zip(v[::2], v[1::2])]
            if code == Curve.CLOSEPOLY:
                out.closeSubpath()
            else:
                {Curve.MOVETO: out.moveTo, Curve.LINETO: out.lineTo, Curve.CURVE3: out.quadTo, Curve.CURVE4: out.cubicTo}[code](*q)
        p.setBrush(inside if shape in pp.SHAPES else Qt.NoBrush)
        p.drawPath(out)


def symbol_icon(shape, fill="solid", w=22):
    return picture(lambda p: paint_symbol(p, shape, fill, w * 0.62, w / 2, w / 2), w)


def type_icon(plot):
    """Line, scatter, or line + symbol"""
    def draw(p):
        spots = [QPointF(5, 17), QPointF(15, 11), QPointF(25, 5)]
        if plot != "scatter":
            p.setPen(QPen(QColor(pp.INK), 1.5))
            p.drawLine(QPointF(3, 18.2) if plot == "line" else spots[0], QPointF(27, 3.8) if plot == "line" else spots[2])
        if plot != "line":
            for q in spots:
                paint_symbol(p, "o", "solid", 5.5, q.x(), q.y(), 0.5)
    return picture(draw, 30, 22)


def graph_icon(mark=False):
    """A small graph with a gear, for the row of icons above the plot. mark: a dot, because an axis has a fixed range"""
    def draw(p):
        black = QColor("#000000")
        p.setPen(QPen(black, 2.2, Qt.SolidLine, Qt.SquareCap, Qt.MiterJoin))
        p.drawPolyline([QPointF(3.6, 3.2), QPointF(3.6, 20.2), QPointF(21, 20.2)])
        spots = [QPointF(7.4, 15.4), QPointF(11, 9), QPointF(15, 11), QPointF(19.4, 4)]
        p.setPen(QPen(black, 1.5))
        p.drawPolyline(spots)
        p.setPen(Qt.NoPen)
        p.setBrush(black)
        for q in spots:
            p.drawEllipse(q, 2, 2)
        x, y = 18, 17
        p.setBrush(QColor("#F7F8FA"))
        p.drawEllipse(QPointF(x, y), 6.6, 6.6)
        p.save()
        p.translate(x, y)
        p.setBrush(black)
        for _ in range(8):
            p.drawRect(-1, -6, 2, 3)
            p.rotate(45)
        p.drawEllipse(QPointF(0, 0), 4.3, 4.3)
        p.setBrush(QColor("#F7F8FA"))
        p.drawEllipse(QPointF(0, 0), 1.7, 1.7)
        p.restore()
        if mark:
            p.setBrush(QColor("#E07B00"))
            p.drawEllipse(QPointF(20.5, 3.5), 3.2, 3.2)
    return picture(draw, 24)


def read_marks(text):
    """{kind of plot: pp.Mark} from the saved settings. What does not fit is left out"""
    out = {}
    try:
        saved = dict(json.loads(text or "{}"))
    except (ValueError, TypeError):
        return out
    for kind, d in saved.items():
        try:
            m = replace(pp.MARKS[kind], **d)
            if (m.plot in ("line", "scatter", "both") and (m.symbol in pp.SHAPES or m.symbol in pp.STROKES) and m.fill in pp.FILLS
                    and 0.5 <= m.size <= 40 and 0 <= m.edge <= 10 and 0 <= m.width <= 10 and m.every == int(m.every) >= 0):
                out[kind] = m
        except (KeyError, TypeError, ValueError):
            pass
    return out


class SymbolPopup(QFrame):
    """The table of symbols as in Origin: a row for every shape, a column for what is inside"""
    def __init__(self, parent, now, pick):
        super().__init__(parent, Qt.Popup)
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.setObjectName("popup")
        g = QGridLayout(self)
        g.setContentsMargins(6, 6, 6, 6)
        g.setSpacing(1)
        self.cells = {}
        for r, shape in enumerate((*pp.SHAPES, None)):
            for c, (shape, fill) in enumerate([(shape, f) for f in pp.FILLS] if shape else [(x, "solid") for x in pp.STROKES]):
                b = self.cells[shape, fill] = QToolButton()
                b.setFixedSize(28, 28)
                b.setIconSize(QSize(22, 22))
                b.setIcon(symbol_icon(shape, fill))
                b.setAccessibleName(f"{shape} {fill}")
                b.setObjectName("chosen" if now == (shape, fill) else "cell")
                b.clicked.connect(lambda *_, x=(shape, fill): (self.close(), pick(*x)))
                g.addWidget(b, r, c)


class ColorPopup(QFrame):
    """Color menu: the current palette with lighter and darker shades, recent colors, any other color."""
    recent: list = []

    def __init__(self, parent, palette, pick, automatic=""):
        super().__init__(parent, Qt.Popup)
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.setObjectName("popup")
        self.pick = pick
        name, colors = palette
        colors = colors[:16]
        v = QVBoxLayout(self)
        v.setContentsMargins(10, 8, 10, 10)
        v.addWidget(QLabel(f"Palette: {name}"))
        g = QGridLayout()
        g.setSpacing(3)
        for i, c in enumerate(colors):
            g.addWidget(self.cell(c), 0, i)
            for r, s in enumerate(fc.shades(c), 2):
                g.addWidget(self.cell(s), r, i)
        g.setRowMinimumHeight(1, 5)
        g.setColumnStretch(len(colors), 1)
        v.addLayout(g)
        if ColorPopup.recent:
            v.addWidget(QLabel("Recent colors"))
            h = QHBoxLayout()
            h.setSpacing(3)
            for c in ColorPopup.recent:
                h.addWidget(self.cell(c))
            h.addStretch(1)
            v.addLayout(h)
        h = QHBoxLayout()
        b = QPushButton("More colors…")
        b.setToolTip("Any color, by hex code, or picked from the screen.")
        b.clicked.connect(self.more)
        h.addWidget(b)
        if automatic:
            b = QPushButton(automatic)
            b.clicked.connect(lambda: self.done(None))
            h.addWidget(b)
        h.addStretch(1)
        v.addLayout(h)

    def cell(self, c):
        b = QToolButton()
        b.setFixedSize(22, 22)
        b.setToolTip(c)
        b.setAccessibleName(c)
        b.setStyleSheet(f"QToolButton{{background:{c};border:1px solid #8D95A0;border-radius:0}}"
                        "QToolButton:hover,QToolButton:focus{border:2px solid #1E2329}")
        b.clicked.connect(lambda *_: self.done(c))
        return b

    def more(self):
        parent, pick = self.parentWidget(), self.pick
        self.close()
        c = QColorDialog.getColor(QColor(ColorPopup.recent[0] if ColorPopup.recent else "#1F5FA8"), parent, "Choose a color")
        if c.isValid():
            ColorPopup.use(c.name().upper(), pick)

    def done(self, c):
        pick = self.pick
        self.close()
        ColorPopup.use(c, pick)

    @staticmethod
    def use(c, pick):
        if c:
            ColorPopup.recent = [c, *(x for x in ColorPopup.recent if x != c)][:10]
        pick(c)


class ColorButton(QPushButton):
    """Shows one color; click to change it."""
    def __init__(self, win, field, text, tip):
        super().__init__(text)
        self.win, self.field, self.default = win, field, getattr(pp.Style(), field)
        self.color = win.settings.value(f"color/{field}", self.default)
        self.setToolTip(tip)
        self.setIconSize(QSize(16, 16))
        self.setIcon(strip_icon([self.color], 16))
        self.clicked.connect(self.menu)

    def menu(self):
        p = ColorPopup(self.win, self.win.palette_now(), self.set, "Default color")
        p.move(self.mapToGlobal(QPoint(0, self.height() + 2)))
        p.show()

    def set(self, c):
        self.color = c or self.default
        self.win.settings.setValue(f"color/{self.field}", self.color)
        self.setIcon(strip_icon([self.color], 16))
        self.win.refresh_plot()


class PaletteDialog(QDialog):
    """Make, change and delete the user's own palettes."""
    def __init__(self, win):
        super().__init__(win)
        self.setWindowTitle("My palettes")
        self.palettes = {k: list(v) for k, v in win.user_palettes.items()}
        self.last = None
        self.resize(560, 360)
        root = QHBoxLayout(self)
        lv = QVBoxLayout()
        self.list = QListWidget()
        self.list.setIconSize(QSize(76, 16))
        self.list.currentTextChanged.connect(self.show_one)
        lv.addWidget(self.list, 1)
        h = QHBoxLayout()
        for text, fn in (("New", self.new), ("Copy built-in…", self.copy_menu), ("Delete", self.delete)):
            b = QPushButton(text)
            b.setAutoDefault(False)
            b.clicked.connect(fn)
            h.addWidget(b)
        lv.addLayout(h)
        root.addLayout(lv, 1)
        rv = QVBoxLayout()
        rv.addWidget(QLabel("Name"))
        self.name = QLineEdit()
        self.name.editingFinished.connect(self.rename)
        rv.addWidget(self.name)
        rv.addWidget(QLabel("Colors (hex codes, in plotting order)"))
        self.codes = QLineEdit(placeholderText="#FF0000 #00A087 …")
        self.codes.textEdited.connect(self.codes_edited)
        rv.addWidget(self.codes)
        self.pic = QLabel()
        rv.addWidget(self.pic)
        h = QHBoxLayout()
        b = QPushButton("Add color…")
        b.setAutoDefault(False)
        b.clicked.connect(self.add)
        h.addWidget(b)
        b = QPushButton("Remove last")
        b.setAutoDefault(False)
        b.clicked.connect(lambda: self.set_colors(self.palettes.get(self.last, [])[:-1]))
        h.addWidget(b)
        h.addStretch(1)
        rv.addLayout(h)
        rv.addStretch(1)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.finish)
        bb.rejected.connect(self.reject)
        rv.addWidget(bb)
        root.addLayout(rv, 1)
        self.fill(win.palette_now()[0])

    def fill(self, select=None):
        self.list.blockSignals(True)
        self.list.clear()
        for k, v in self.palettes.items():
            self.list.addItem(k)
            self.list.item(self.list.count() - 1).setIcon(strip_icon(v or ["#FFFFFF"]))
        self.list.blockSignals(False)
        keys = list(self.palettes)
        if keys:
            self.list.setCurrentRow(keys.index(select) if select in keys else 0)
        self.show_one(self.list.currentItem().text() if keys else "")

    def show_one(self, name):
        self.last = name or None
        colors = self.palettes.get(name, [])
        for w in (self.name, self.codes):
            w.setEnabled(bool(name))
        self.name.setText(name)
        self.codes.setText(" ".join(colors))
        self.pic.setPixmap(strip_icon(colors or ["#FFFFFF"], 250, 26).pixmap(250, 26))

    def unique(self, base):
        n, k = base, 2
        while n in self.palettes or n in fc.PALETTES:
            n, k = f"{base} {k}", k + 1
        return n

    def new(self):
        n = self.unique("New palette")
        self.palettes[n] = ["#FF0000"]
        self.fill(n)
        self.name.setFocus()
        self.name.selectAll()

    def copy_menu(self):
        m = QMenu(self)
        for k, v in fc.PALETTES.items():
            m.addAction(strip_icon(v), k, lambda k=k: self.copy(k))
        m.exec(self.sender().mapToGlobal(QPoint(0, 0)))

    def copy(self, k):
        n = self.unique(f"{k} copy")
        self.palettes[n] = list(fc.PALETTES[k])
        self.fill(n)

    def delete(self):
        if self.last:
            del self.palettes[self.last]
            self.fill()

    def rename(self):
        new = self.name.text().strip()
        if self.last and new and new != self.last:
            if new in self.palettes or new in fc.PALETTES:
                self.name.setText(self.last)
                return
            self.palettes = {new if k == self.last else k: v for k, v in self.palettes.items()}
            self.fill(new)

    def set_colors(self, colors, keep_text=False):
        if not self.last or not colors:
            return
        self.palettes[self.last] = colors
        if not keep_text:
            self.codes.setText(" ".join(colors))
        self.pic.setPixmap(strip_icon(colors, 250, 26).pixmap(250, 26))
        self.list.currentItem().setIcon(strip_icon(colors))

    def codes_edited(self, text):
        self.set_colors(fc.parse_colors(text), keep_text=True)

    def add(self):
        if not self.last:
            self.new()
        c = QColorDialog.getColor(QColor("#1F5FA8"), self, "Add a color")
        if c.isValid():
            self.set_colors(self.palettes[self.last] + [c.name().upper()])

    def finish(self):
        self.rename()
        self.accept()


SAME_Y = ("lin", "log", "sqrt", "q4")


class AxesPage(QWidget):
    """Graph properties → Axes: text, range, increment and ticks of the axes in the visible plot"""
    NAMES = {f"{k}_{a}": name for k in ("xrd", "xrr", "rc", "phi") for a, name in (
        ("a", "Angle"), ("q", "q"), ("d", "Distance from the center"), ("log", "Intensity, log scale"),
        ("lin", "Intensity, linear scale"), ("sqrt", "Intensity, square root"), ("q4", "Intensity × q⁴"))} | {
        "phi_y": "Intensity", "fft_x": "Thickness", "fft_y": "Strength", "depth_x": "Depth", "depth_y": "Density"}

    def __init__(self, win):
        super().__init__()
        self.win, self.shown, self.rows, self.titles, self.ticks = win, None, {}, {}, {}
        v = QVBoxLayout(self)
        info = QLabel("Empty fields are automatic; the gray text is the current value. The settings apply to all measurements and to exported "
                      "figures. In a title, write H_{2}O for a subscript and cm^{-1} for a superscript.", wordWrap=True)
        v.addWidget(info)
        self.box = QWidget()
        self.grid = QGridLayout(self.box)
        self.grid.setContentsMargins(0, 4, 0, 4)
        v.addWidget(self.box)
        self.error = QLabel(wordWrap=True)
        self.error.setStyleSheet("color:#B3261E")
        v.addWidget(self.error)
        h = QHBoxLayout()
        for text, tip, fn in (("Use zoomed view", "Take the ranges from the plot after zooming or moving it.", self.from_view),
                              ("Reset these axes", "Make all axes in this window automatic.", self.reset)):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.setAutoDefault(False)
            b.clicked.connect(fn)
            h.addWidget(b)
        h.addStretch(1)
        v.addLayout(h)
        v.addStretch(1)

    def set_by_hand(self):
        """Has an axis of the visible plot a range, title or ticks that the user chose?"""
        return bool(self.win.axis.keys() & self.found().keys())

    def found(self):
        """{axis name: (unit, is log, low, high, step)} of the visible plot."""
        out = {}
        for ax in self.win.visible_plot().fig.axes:
            for which, (name, unit) in getattr(ax, "fv_axes", {}).items():
                lim = ax.get_xlim() if which == "x" else ax.get_ylim()
                ticks = ax.get_xticks() if which == "x" else ax.get_yticks()
                log = (ax.get_xscale() if which == "x" else ax.get_yscale()) == "log"
                step = ticks[1] - ticks[0] if len(ticks) > 1 and (which == "x" or ax.get_yscale() in ("linear", "log")) else 0
                out.setdefault(name, (unit, log, *lim, step, getattr(ax, "xv_titles", {}).get(which, "")))
        return out

    @staticmethod
    def simple(title):
        """Text of the plot without the signs for math"""
        return re.sub(r"\$([_^])\{([^}]*)\}\$", r"\1{\2}", re.sub(r"\$([_^])(\w)\$", r"\1{\2}", title))

    def sync(self):
        """Called after every redraw."""
        now = self.found()
        if (key := [(n, v[0]) for n, v in now.items()]) != self.shown:
            self.build(now)
            self.shown = key
        for n, (_, log, lo, hi, step, title) in now.items():
            if title or n != "phi_a":
                self.titles[n].setPlaceholderText(self.simple(title))
            if n == "phi_y":                              # every layer has its own height
                for w in self.rows[n][:4]:
                    w.setEnabled(False)
                continue
            for w, value in zip(self.rows[n][:3], (lo, hi, step)):
                w.setPlaceholderText("" if w is self.rows[n][2] and log else f"{value:.4g}" if value or w is not self.rows[n][2] else "")
            self.rows[n][2].setEnabled(not log)
            self.rows[n][3].setEnabled(not log)

    def build(self, now):
        while self.grid.count():
            w = self.grid.takeAt(0).widget()
            w.hide()
            w.deleteLater()
        self.rows, self.titles, self.ticks = {}, {}, {}
        for k, t in enumerate(("From", "To", "Increment", "Minor ticks between", "Title", "Major ticks", "Minor ticks"), 1):
            self.grid.addWidget(QLabel(t), k, 0)
        order = [n for n in self.NAMES if n in now]
        for r, n in enumerate(order, 1):
            unit, log = now[n][:2]
            a = self.win.axis.get(n, pp.Axis())
            self.grid.addWidget(QLabel(f"<b>{self.NAMES[n].replace(', ', ',<br>').replace(' from', '<br>from')}{f' ({unit})' if unit else ''}</b>"), 0, r)      # one column for every axis
            edits = []
            for c, v in enumerate((a.lo, a.hi, a.step), 1):
                w = QLineEdit("" if v is None else f"{v:.6g}")
                w.setMinimumWidth(80)
                w.editingFinished.connect(self.apply)
                self.grid.addWidget(w, c, r)
                edits.append(w)
            minor = QSpinBox(minimum=-1, maximum=9)
            minor.setSpecialValueText("Auto")
            minor.setValue(-1 if a.minor is None else a.minor)
            minor.valueChanged.connect(self.apply)
            self.grid.addWidget(minor, 4, r)
            self.rows[n] = (*edits, minor, log)
            w = self.titles[n] = QLineEdit(a.title)
            w.setMinimumWidth(80)
            w.editingFinished.connect(self.apply)
            self.grid.addWidget(w, 5, r)
            pair = []
            for c, v in ((6, a.major_dir), (7, a.minor_dir)):
                w = QComboBox()
                for text, key in (("Auto", ""), ("In", "in"), ("Out", "out"), ("None", "none")):
                    w.addItem(text, key)
                w.setCurrentIndex(max(0, w.findData(v)))
                w.currentIndexChanged.connect(self.apply)
                self.grid.addWidget(w, c, r)
                pair.append(w)
            self.ticks[n] = pair
        self.grid.setRowMinimumHeight(0, max(self.grid.itemAtPosition(0, c).widget().sizeHint().height() for c in range(1, len(order) + 1)) if order else 0)

    def apply(self, *_):
        new, problems, others = {}, [], {}
        for n, (lo, hi, step, minor, log) in self.rows.items():
            name, vals = self.NAMES[n], []
            for w, what in ((lo, "From"), (hi, "To"), (step, "Increment")):
                v = to_float(w.text()) if w.text().strip() else None
                if w.text().strip() and v is None:
                    problems.append(f"{name}: “{w.text()}” in {what} is not a number.")
                vals.append(v)
            a, b, s = vals
            low = a if a is not None else to_float(lo.placeholderText())
            high = b if b is not None else to_float(hi.placeholderText())
            if (a is not None or b is not None) and low is not None and high is not None and low >= high:
                problems.append(f"{name}: From must be smaller than To.")
                a = b = None
            if log and a is not None and a <= 0:
                problems.append(f"{name}: a log scale must start above 0.")
                a = None
            if s is not None and s <= 0:
                problems.append(f"{name}: the increment must be greater than 0.")
                s = None
            elif s and not log and None not in (low, high) and (high - low) / s > 100:
                problems.append(f"{name}: this increment would give more than 100 ticks, so it is not used.")
                s = None
            x = pp.Axis(a, b, s, None if minor.value() < 0 else minor.value(), self.titles[n].text().strip(), *(w.currentData() for w in self.ticks[n]))
            if x != pp.Axis():
                new[n] = x
            kind, _, tail = n.partition("_")
            if tail in SAME_Y:                            # text and ticks stay when the scale changes
                for t in SAME_Y:
                    if t != tail and f"{kind}_{t}" in self.NAMES and (t != "q4" or not x.title) and tail != "q4":
                        others[f"{kind}_{t}"] = x.look()
        self.error.setText("\n".join(problems))
        rest = {n: a for n, a in self.win.axis.items() if n not in self.rows}
        for n, x in others.items():
            old = rest.pop(n, pp.Axis())
            x = replace(x, lo=old.lo, hi=old.hi, step=old.step)
            if x != pp.Axis():
                rest[n] = x
        if {**rest, **new} != self.win.axis:
            self.win.axis = {**rest, **new}
            self.win.save_axes()
            self.win.refresh_plot()

    def from_view(self):
        for n, (_, _, lo, hi, *_) in self.found().items():
            if n == "phi_y":
                continue
            for w, v in zip(self.rows[n][:2], (lo, hi)):
                w.setText(f"{v:.4g}")
        self.apply()

    def reset(self):
        gone = {f"{n.partition('_')[0]}_{t}" for n in self.rows if n.partition("_")[2] in SAME_Y for t in SAME_Y} | set(self.rows)
        self.win.axis = {n: a for n, a in self.win.axis.items() if n not in gone}
        self.win.save_axes()
        self.shown = None
        self.error.clear()
        self.win.refresh_plot()


class PointBox(QDoubleSpinBox):
    """A size in points. 0 is automatic: the field then says how much that is, and the arrows go on from there"""
    usual = 0.0

    def automatic(self, points):
        self.usual = points
        self.setSpecialValueText(f"{'Automatic'} ({points:.3g} pt)")

    def stepEnabled(self):
        both = self.StepEnabledFlag.StepUpEnabled | self.StepEnabledFlag.StepDownEnabled
        return both if self.usual and not self.value() else super().stepEnabled()

    def stepBy(self, n):
        if self.usual:
            self.setValue(max(self.singleStep(), (self.value() or self.usual) + n * self.singleStep()))
        else:
            super().stepBy(n)


class GraphDialog(QDialog):
    """Graph properties: lines and symbols, colors, and axes of the visible plot. Changes show at once."""
    PLOTS = {"xrd": "XRD scan", "xrr": "XRR scan", "rcfit": "Rocking curve with fit", "rc": "Rocking curve", "phi": "Phi scan", "fft": "Thickness spectrum"}
    TYPES = (("line", "Line"), ("scatter", "Scatter"), ("both", "Line + Symbol"))
    EVERY = (0, 1, 2, 3, 5, 10, 20, 50, 100)

    def __init__(self, win):
        super().__init__(win)
        self.win, self.files, self.placed = win, [None], False
        self.setWindowTitle("Graph properties")
        v = QVBoxLayout(self)
        self.pages = QTabWidget()
        v.addWidget(self.pages)
        h = QHBoxLayout()
        note = QLabel("The settings also apply to exported figures and to Open in Origin.")
        note.setObjectName("hint")
        b = QPushButton("Close")
        b.setAutoDefault(False)
        b.clicked.connect(self.close)
        h.addWidget(note, 1)
        h.addWidget(b)
        v.addLayout(h)

        # ---- lines and symbols
        page = QWidget()
        f = self.form = QFormLayout(page)
        f.setContentsMargins(12, 12, 12, 8)
        f.setVerticalSpacing(9)
        f.setFieldGrowthPolicy(QFormLayout.FieldsStayAtSizeHint)
        self.kind, self.curve = QComboBox(), QComboBox()
        self.kind.setToolTip("This tab shows several kinds of plots. Each kind has its own settings.")
        self.curve.setToolTip("Change all curves together, or only the curve of one file.")
        for box in (self.kind, self.curve):
            box.setSizeAdjustPolicy(QComboBox.AdjustToContents)
            box.setMinimumWidth(200)
            box.currentIndexChanged.connect(lambda *_: self.sync())
        f.addRow("Plot", self.kind)
        f.addRow("Curve", self.curve)
        self.types, row, self.type_row = QButtonGroup(self), QHBoxLayout(), QWidget()
        row.setContentsMargins(0, 0, 0, 0)
        self.type_buttons = {}
        for key, name in self.TYPES:
            b = self.type_buttons[key] = QPushButton(type_icon(key), name)
            b.setIconSize(QSize(30, 22))
            b.setObjectName("type")
            b.setCheckable(True)
            b.setAutoDefault(False)
            b.clicked.connect(lambda *_, k=key: self.put(plot=k))
            self.types.addButton(b)
            row.addWidget(b)
        row.addStretch(1)
        self.type_row.setLayout(row)
        f.addRow("Type", self.type_row)
        self.fixed = QLabel("These settings are for the measured data. The fit stays a line.")
        self.fixed.setObjectName("hint")
        f.addRow("", self.fixed)
        self.symbol = QPushButton("  ▾")
        self.symbol.setIconSize(QSize(22, 22))
        self.symbol.setToolTip("Choose a symbol from the table.")
        self.symbol.setAutoDefault(False)
        self.symbol.clicked.connect(self.choose_symbol)
        self.each = QCheckBox("Another symbol for every curve")
        self.each.setToolTip("The first curve gets this symbol, the next curves get the next ones of the table.")
        self.each.clicked.connect(lambda on: self.put(each=on))
        row, w = QHBoxLayout(), QWidget()
        row.setContentsMargins(0, 0, 0, 0)
        for x in (self.symbol, self.each):
            row.addWidget(x)
        row.addStretch(1)
        w.setLayout(row)
        self.symbol_row = w

        def spin(field, lo, hi, step, tip=""):
            w = PointBox(decimals=1 if step == 0.5 else 2, minimum=lo, maximum=hi, singleStep=step, suffix=" pt")
            w.setKeyboardTracking(False)
            w.setFixedWidth(170)
            w.setToolTip(tip)
            w.valueChanged.connect(lambda x: self.put(**{field: x}))
            return w
        self.size_ = spin("size", 1, 30, 0.5)
        self.edge = spin("edge", 0, 5, 0.25, "Thickness of the line around the symbols.")
        self.width_ = spin("width", 0, 10, 0.25, "Automatic: as wide as “Lines: curves” in the Export window.")
        self.every = QComboBox()
        self.every.setMinimumWidth(170)
        for n in self.EVERY:
            self.every.addItem(("Automatic" if n == 0 else "All points" if n == 1 else f"1 of {n} points"), n)
        self.every.setToolTip("How many symbols are drawn. Automatic: all points in a scatter plot. On a line only so many that they do not touch.")
        self.every.activated.connect(lambda *_: self.put(every=self.every.currentData()))
        for name, w in (("Line width", self.width_), ("Symbol", self.symbol_row), ("Size", self.size_), ("Edge thickness", self.edge), ("Symbols at", self.every)):
            f.addRow(name, w)
        b = self.b_reset = QPushButton("Reset")
        b.setToolTip("Back to the usual look of this plot.")
        b.setAutoDefault(False)
        b.clicked.connect(self.reset)
        row = QHBoxLayout()
        row.addWidget(b)
        row.addStretch(1)
        f.addRow("", row)
        self.pages.addTab(page, "Lines and symbols")

        # ---- colors: the fields belong to the main window
        page = QWidget()
        c = self.colors = QFormLayout(page)
        c.setContentsMargins(12, 12, 12, 8)
        c.setVerticalSpacing(9)
        c.addRow("Palette", win.pal)
        c.addRow("", win.spread)
        c.addRow("", win.reverse)
        self.single = QWidget()
        row = QHBoxLayout(self.single)
        row.setContentsMargins(0, 0, 0, 0)
        for b in (win.c_data, win.c_fit):
            b.setAutoDefault(False)
            row.addWidget(b)
        row.addStretch(1)
        c.addRow("Color of", self.single)
        info = QLabel("To color one curve yourself, click its color in the file list.", wordWrap=True)
        info.setObjectName("hint")
        c.addRow("", info)
        b = QPushButton("All colors from palette")
        b.setToolTip("Forget the colors that were chosen in the file list.")
        b.setAutoDefault(False)
        b.clicked.connect(win.reset_colors)
        self.back = QWidget()
        row = QHBoxLayout(self.back)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(b)
        row.addStretch(1)
        c.addRow("", self.back)
        self.of_palette = win.pal, win.spread, win.reverse, info, self.back
        self.pages.addTab(page, "Colors")
        self.axes = AxesPage(win)
        self.pages.addTab(self.axes, "Axes")
        self.setMinimumWidth(560)

    def present(self, page=0, entry=None):
        """Beside the plot, on the file list, so that the plot stays visible"""
        self.axes.shown = None
        self.pages.setCurrentIndex(page)
        self.sync()
        if entry is not None:
            i = next((k for k, e in enumerate(self.files) if e is entry), 0)
            self.curve.setCurrentIndex(i)
        self.show()
        if not self.placed:
            self.placed = True
            self.adjustSize()
            at = self.win.tabs.mapToGlobal(QPoint(-self.width() - 14, 60))
            self.move(max(self.win.screen().availableGeometry().x(), at.x()), at.y())
        self.raise_()
        self.activateWindow()

    @staticmethod
    def relist(box, items, i):
        box.blockSignals(True)
        if [(box.itemText(k), box.itemData(k)) for k in range(box.count())] != items:
            box.clear()
            for name, key in items:
                box.addItem(name, key)
        box.setCurrentIndex(i)
        box.blockSignals(False)

    def sync(self):
        """Called after every redraw: shows the settings of the visible plot"""
        self.axes.sync()
        self.resize(self.size().expandedTo(self.minimumSizeHint()))              # room for more axes
        self.pages.setTabText(2, ("Axes (set)" if self.axes.set_by_hand() else "Axes"))
        win = self.win
        there = {k for ax in win.visible_plot().fig.axes for k in getattr(ax, "xv_kinds", ())}
        kinds = [k for k in self.PLOTS if k in there]
        self.pages.widget(0).setEnabled(bool(kinds))
        if not kinds:
            return
        old = self.kind.currentData()
        self.relist(self.kind, [(self.PLOTS[k], k) for k in kinds], kinds.index(old) if old in kinds else 0)
        self.form.setRowVisible(self.kind, len(kinds) > 1)
        kind, before = self.kind.currentData(), self.files[max(0, self.curve.currentIndex())] if self.files else None
        files = win.files_of(kind)
        self.files = [None, *files]
        names = ["All curves", *(pp.flat(e.legend) for e in files)]
        at = next((k for k, e in enumerate(self.files) if e is before), 0) if len(files) > 1 else 0
        self.relist(self.curve, [(n, i) for i, n in enumerate(names)], at)
        self.form.setRowVisible(self.curve, len(files) > 1)
        e = self.files[at] or (files[0] if len(files) == 1 else None)
        m = pp.Style(marks=win.marks).mark(kind, e.mark if e else None)
        self.form.setRowVisible(self.fixed, win.fit_visible(files))
        self.type_buttons[m.plot].setChecked(True)
        self.now = m.symbol, m.fill if m.symbol in pp.SHAPES else "solid"
        self.symbol.setIcon(symbol_icon(*self.now))
        self.each.setChecked(m.each)
        self.each.setVisible(at == 0 and (len(files) > 1))
        for w, x in ((self.size_, m.size), (self.edge, m.edge), (self.width_, m.width)):
            w.blockSignals(True)
            w.setValue(x)
            w.blockSignals(False)
        self.edge.automatic(replace(m, edge=0).rim)
        self.width_.automatic(float(win.settings.value("style/line_lw", pp.Style.line_lw)))
        self.relist(self.every, [(self.every.itemText(k), self.every.itemData(k)) for k in range(self.every.count())], max(0, self.every.findData(m.every)))
        for w in (self.symbol_row, self.size_, self.edge, self.every):              # only the fields that belong to this type
            self.form.setRowVisible(w, m.plot != "line")
        self.form.setRowVisible(self.width_, m.plot != "scatter")
        compare = TABS[win.tabs.currentIndex()][0] in KINDS
        for w in self.of_palette:
            self.colors.setRowVisible(w, compare)
        self.colors.setRowVisible(self.single, not compare)

    def choose_symbol(self):
        p = SymbolPopup(self, self.now, lambda shape, fill: self.put(symbol=shape, fill=fill))
        p.move(self.symbol.mapToGlobal(QPoint(0, self.symbol.height() + 2)))
        p.show()

    def put(self, **new):
        """These settings for all curves of this kind of plot, or for the chosen file alone"""
        kind, e = self.kind.currentData(), self.files[self.curve.currentIndex()]
        if e is None:
            self.win.marks[kind] = replace(self.win.marks.get(kind) or pp.MARKS[kind], **new)
            for x in self.files[1:]:
                x.mark = {k: v for k, v in x.mark.items() if k not in new}
        else:
            e.mark = {**e.mark, **new}
        self.win.marks_changed()

    def reset(self):
        kind, e = self.kind.currentData(), self.files[self.curve.currentIndex()]
        for x in self.files[1:] if e is None else [e]:
            x.mark = {}
        if e is None:
            self.win.marks.pop(kind, None)
        self.win.marks_changed()


class GuideDialog(QDialog):
    def __init__(self, win, title=f"{APP} user guide", files=("GUIDE.md",)):
        super().__init__(win)
        self.setWindowTitle(title)
        self.resize(820, 700)
        v = QVBoxLayout(self)
        self.view = QTextBrowser(openExternalLinks=True)
        texts = [(HERE / f).read_text(encoding="utf-8") for f in files if (HERE / f).exists()]
        if not texts:
            self.view.setPlainText(f"{files[0]} is missing from the program folder. See {SOURCE}")
        elif files[0].endswith(".md"):
            self.view.setMarkdown(texts[0])
        else:
            self.view.setPlainText(("\n\n" + "=" * 78 + "\n\n").join(texts))
        self.search = QLineEdit(placeholderText="Search, then press Enter for the next hit")
        self.search.returnPressed.connect(self.find)
        v.addWidget(self.search)
        v.addWidget(self.view, 1)

    def find(self):
        if not self.view.find(self.search.text()):
            self.view.moveCursor(self.view.textCursor().MoveOperation.Start)
            self.view.find(self.search.text())

    def go_to(self, heading):
        self.view.moveCursor(self.view.textCursor().MoveOperation.End)
        self.view.moveCursor(self.view.textCursor().MoveOperation.Start)
        block = self.view.document().begin()
        while block.isValid():
            if block.blockFormat().headingLevel() and block.text().strip() == heading:
                c = self.view.textCursor()
                c.setPosition(block.position())
                self.view.setTextCursor(c)
                bar = self.view.verticalScrollBar()
                bar.setValue(bar.value() + self.view.cursorRect().top() - 8)
                return
            block = block.next()


def color_title_bar(widget, background, text):
    """Color the window's own title bar. Works on Windows 11; returns False everywhere else."""
    if sys.platform != "win32" or sys.getwindowsversion().build < 22000:
        return False
    try:
        import ctypes
        from ctypes import wintypes
        fn = ctypes.windll.dwmapi.DwmSetWindowAttribute
        fn.argtypes = [wintypes.HWND, wintypes.DWORD, ctypes.c_void_p, wintypes.DWORD]
        fn.restype = ctypes.c_long
        ok = True
        for attribute, color in ((35, background), (36, text), (34, background)):    # caption, text, border
            c = QColor(color)
            value = wintypes.DWORD(c.red() | c.green() << 8 | c.blue() << 16)
            ok &= fn(int(widget.winId()), attribute, ctypes.byref(value), ctypes.sizeof(value)) == 0
        return ok
    except Exception:                       # only decoration: never stop the program for it
        return False


class TitleStrip(QFrame):
    """Green strip at the top of the window: logo, file name, folder and program name."""
    def __init__(self, icon):
        super().__init__()
        self.setObjectName("strip")
        h = QHBoxLayout(self)
        h.setContentsMargins(10, 4, 10, 4)
        h.setSpacing(8)
        pic = QLabel()
        pic.setPixmap(icon.pixmap(20, 20))
        self.label = QLabel()
        self.label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)      # long names never widen the window
        h.addWidget(pic)
        h.addWidget(self.label, 1)
        self.text = ""

    def set_text(self, text):
        self.text = text
        self.setToolTip(text)
        self.label.setText(self.label.fontMetrics().elidedText(text, Qt.ElideMiddle, max(50, self.width() - 50)))

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self.set_text(self.text)


class Toolbar(NavigationToolbar2QT):
    """Home, back, forward, move, zoom. Saving and axis settings have their own windows here."""
    toolitems = [t for t in NavigationToolbar2QT.toolitems if t[0] in ("Home", "Back", "Forward", "Pan", "Zoom")]
    properties = Signal()

    def __init__(self, *args, **options):
        super().__init__(*args, **options)
        for a, tip in zip(self.actions(), ("Show the whole plot again", "Previous view", "Next view", "Move the plot with the mouse", "Zoom into a rectangle")):
            a.setToolTip(tip)
        self.graph = QAction(self)
        self.graph.triggered.connect(self.properties)
        self.addAction(self.graph)
        self.show_state(False, False)

    def show_state(self, plot, fixed):
        """plot: is there one? fixed: an axis has a range, title or ticks that the user chose"""
        self.graph.setEnabled(plot)
        self.graph.setIcon(graph_icon(fixed))
        self.graph.setToolTip("Graph properties: lines, symbols, colors and axes" + ("\n" + "An axis of this plot was changed by you (orange dot)." if fixed else ""))


class Plot(QWidget):
    logo = None

    def __init__(self):
        super().__init__()
        self.fig = Figure(facecolor="white", dpi=100)
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.bar = Toolbar(self.canvas, self, coordinates=False)
        self.bar.setMinimumWidth(212)
        self.bar.setStyleSheet("QToolBar{border:0}")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.top = QHBoxLayout()
        self.top.addWidget(self.bar, 1)
        lay.addLayout(self.top)
        self.second = QHBoxLayout()
        lay.addLayout(self.second)
        self.field, self.over_text = None, False
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QScrollArea.NoFrame)
        self.scroll.setWidget(self.canvas)
        lay.addWidget(self.scroll, 1)

    # ---- text that can be changed by a double-click ----------------------
    def allow_edit(self, start):
        """start(what, key) gives the present text for the field and the function that takes the new one"""
        self.start_edit = start
        self.canvas.mpl_connect("button_press_event", self.edit_clicked)
        self.canvas.mpl_connect("motion_notify_event", self.show_hand)

    def text_at(self, event):
        """(what, key, text object) under the mouse: ("axis", "xrd_a", …) or ("name", number of the curve, …)"""
        if self.fig.canvas.widgetlock.locked() or self.bar.mode or event.x is None:
            return None
        found = []
        for ax in self.fig.axes:
            names = getattr(ax, "fv_axes", {})
            for which, t in (("x", ax.xaxis.label), ("y", ax.yaxis.label)):
                if which in names and t.get_text():
                    found.append(("axis", names[which][0], t))
            if ax.get_legend() is not None:
                found += [("name", i, t) for i, t in enumerate(ax.get_legend().get_texts())]
            found += [(*t.get_gid().split(":"), t) for t in ax.texts if ":" in (t.get_gid() or "")]
        found += [(*t.get_gid().split(":"), t) for t in self.fig.texts if ":" in (t.get_gid() or "")]
        for what, key, t in found:
            b = t.get_window_extent()
            if t.get_visible() and b.x0 - 4 <= event.x <= b.x1 + 4 and b.y0 - 4 <= event.y <= b.y1 + 4:
                return what, key, t
        return None

    def show_hand(self, event):
        hit = event.button is None and self.text_at(event)
        if bool(hit) != self.over_text:
            self.over_text = bool(hit)
            self.canvas.setCursor(Qt.IBeamCursor if hit else Qt.ArrowCursor)
            self.canvas.setToolTip("Double-click to change this text" if hit else "")

    def edit_clicked(self, event):
        hit = event.dblclick and event.button == 1 and self.text_at(event)
        if not hit:
            return
        what, key, t = hit
        text, done = self.start_edit(what, key)
        b, k = t.get_window_extent(), self.canvas.devicePixelRatioF() or 1
        w = self.field = QLineEdit(text, self.canvas)
        wide = int(max(200, w.fontMetrics().horizontalAdvance(text) + 50))
        x = int((b.x0 + b.x1) / 2 / k - wide / 2)
        y = int(self.canvas.height() - (b.y0 + b.y1) / 2 / k - 14)
        w.setGeometry(max(2, min(x, self.canvas.width() - wide - 2)), max(2, min(y, self.canvas.height() - 30)), wide, 28)
        w.setToolTip("Enter: take the text. Esc: leave it as it was. Empty: automatic text.\nH_{2}O gives a subscript, cm^{-1} a superscript.")
        w.setPlaceholderText("automatic")

        def finish(take):
            if self.field is not w:
                return
            self.field = None
            new = w.text().strip()
            w.hide()
            w.deleteLater()
            if take and new != text:
                QTimer.singleShot(0, lambda: done(new))
        w.returnPressed.connect(lambda: finish(True))
        w.editingFinished.connect(lambda: finish(True))
        esc = QShortcut(QKeySequence(Qt.Key_Escape), w, context=Qt.WidgetShortcut)
        esc.activated.connect(lambda: finish(False))
        w.show()
        w.selectAll()
        w.setFocus()

    def redraw(self, draw, message="", min_height=0, logo=False):
        self.fig.clear()
        self.fig.set_layout_engine("constrained" if draw and not message else "none")          # nothing to arrange without axes
        self.canvas.setMinimumHeight(min_height)
        if logo and LOGO.exists():
            if Plot.logo is None:
                Plot.logo = matplotlib.image.imread(LOGO)
            w, h = self.fig.get_size_inches()
            side = min(1.7, 0.3 * h, 0.4 * w)
            ax = self.fig.add_axes([0.5 - side / 2 / w, 0.56, side / w, side / h])
            ax.imshow(Plot.logo, interpolation="lanczos")
            ax.set_axis_off()
        if message:
            self.fig.text(0.5, 0.42 if logo else 0.5, message, ha="center", va="center", fontsize=12, color="#5B6470", wrap=True)
        else:
            draw(self.fig)
        self.bar.update()          # forget the zoom history of the previous plot
        self.canvas.draw_idle()


class ResultsTable(QTableWidget):
    """Ctrl+C copies the selection with headers, ready for Origin or Excel."""
    def keyPressEvent(self, e):
        if e.matches(QKeySequence.Copy):
            self.copy()
        else:
            super().keyPressEvent(e)

    def copy(self, everything=False):
        rows = list(range(self.rowCount())) if everything else sorted({i.row() for i in self.selectedIndexes()})
        cols = list(range(self.columnCount())) if everything else sorted({i.column() for i in self.selectedIndexes()})
        if not rows:
            return
        lines = ["\t".join(self.horizontalHeaderItem(c).text().replace("\n", " ") for c in cols)]
        lines += ["\t".join(self.item(r, c).text() for c in cols) for r in rows]
        QApplication.clipboard().setText("\n".join(lines).replace("−", "-"))


class Entry:
    """One row in the file list."""
    def __init__(self, scan):
        self.scan = scan
        self.label = scan.label
        self.color = None      # chosen by hand; None = from the palette
        self.mark = {}         # line and symbol of this file alone: {field of pp.Mark: value}
        self.legend_text = ""  # typed by hand; empty = automatic
        self.kind_set = None   # type chosen by hand
        self.lam_set = None    # wavelength chosen by hand, Å
        self.add, self.hide = [], []       # peaks added and removed by hand, 2θ
        self.model = None      # XRR layer model
        self.kept = []         # XRR models kept for comparison: [(name, model), ...]
        self.setup = None      # rocking curves: values fixed or limited by hand
        self.use = True
        self.result = None
        self.error = "Not calculated yet"
        self.done = None       # what the result was calculated with

    @property
    def kind(self):
        return self.kind_set or self.scan.kind

    @property
    def lam(self):
        return self.lam_set or self.scan.lam or CU_KA1

    @property
    def legend(self):
        return self.legend_text or self.label

    def run(self, options):
        # only the options that matter for this type, so that the other results stay as they are
        o = replace(options, smooth=options.smooth.get(self.kind), **({} if self.kind == "RC" else dict(rc_shape="", rc_peaks=0, rc_slope=False)),
                    **({} if self.kind == "XRR" else dict(r_min=0, r_max=0)), **({} if self.kind == "XRD" else dict(refs=(), ref_near=0, align=0, instrument=0)))
        now = repr((self.kind, self.lam, bool(self.lam_set), self.add, self.hide, self.setup, o)), self.model, deepcopy(self.model)
        if self.done and now[0] == self.done[0] and now[1] is self.done[1] and repr(now[2]) == repr(self.done[2]):
            return
        self.done = now
        self.result, self.error = None, ""
        try:
            self.result = process(self.scan, self.kind, self.lam, options, self.add, self.hide, self.setup)
            if not (self.lam_set or self.scan.lam) and self.kind not in ("RC", "PHI"):
                self.result.notes.append("The file does not give the wavelength. Cu Kα1 (1.540593 Å) is used.")
            if self.kind == "XRR" and self.model:
                self.add_model()
        except DataError as e:
            self.error = str(e)
        except Exception as e:  # keep the other files working
            self.error = f"Could not process this file ({type(e).__name__}: {e})"

    def add_model(self):
        """The curve of the layer model, in the unit of the result"""
        r = self.result
        try:
            y = xm.Problem(self.model, self.scan.x, self.scan.y, self.lam).curve(r.x)
        except ValueError as e:
            r.notes.append(str(e))
            return
        r.model, r.fits = self.model, [(r.x, y / self.scan.time if r.unit != self.scan.unit and self.scan.time else y)]
        r.notes = [n for n in r.notes if "fringe" not in n]
        r.notes += [f"Layer model: {n}" for n in self.model.notes]


class ModelDialog(QDialog):
    """XRR layer model: table of layers, fit, curve and density profile."""
    COLUMNS = ("Material", "Thickness\n(nm)", "Limits\n(nm)", "Density\n(g/cm³)", "Limits\n(g/cm³)", "Roughness\n(nm)", "Limits\n(nm)")

    def __init__(self, win, entry):
        super().__init__(win)
        self.setWindowTitle("XRR layer model")
        self.setWindowFlag(Qt.WindowMaximizeButtonHint)
        self.win, self.entry, self.model = win, None, None
        self.steps, self.queue, self.before, self.filling = None, [], None, False
        room = QApplication.primaryScreen().availableGeometry()
        self.resize(min(1400, room.width() - 40), min(960, room.height() - 60))
        left = QWidget()
        v = QVBoxLayout(left)
        v.setContentsMargins(0, 0, 4, 0)
        h = QHBoxLayout()
        self.which = QComboBox()
        self.which.setToolTip("A measurement without a model starts with the layers of the one shown before.")
        self.which.activated.connect(lambda *_: self.show_entry(self.which.currentData()))
        h.addWidget(QLabel("Measurement"))
        h.addWidget(self.which, 1)
        v.addLayout(h)

        box = QGroupBox("Layers, from the surface down to the substrate")
        g = QVBoxLayout(box)
        self.table = QTableWidget(0, len(self.COLUMNS))
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.verticalHeader().hide()
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        for c, w in enumerate((142, 84, 82, 78, 82, 82, 70)):
            self.table.setColumnWidth(c, w)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemChanged.connect(self.edited)
        self.table.setMinimumHeight(150)
        g.addWidget(self.table, 1)
        g.addWidget(QLabel("Ticked values are fitted between their limits. The roughness is that of the upper surface of the layer.", wordWrap=True))
        h = QHBoxLayout()
        for text, fn, tip in (("Add layer", self.add_layer, "New layer above the selected row"), ("Remove", self.remove_layer, ""),
                              ("Up", lambda: self.move_layer(-1), ""), ("Down", lambda: self.move_layer(1), "")):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(lambda *_, fn=fn: fn())
            h.addWidget(b)
        h.addStretch(1)
        g.addLayout(h)
        v.addWidget(box, 3)

        box = QGroupBox("Measurement and sample")
        g = QVBoxLayout(box)
        h = QHBoxLayout()
        self.setup = QComboBox()
        self.setup.setToolTip("Saved beam heights, for example one for every slit of your diffractometer")
        self.setup.activated.connect(self.setup_chosen)
        self.beam, self.length = (QDoubleSpinBox(decimals=k, minimum=0, maximum=top, singleStep=d, suffix=" mm") for k, top, d in ((3, 20, 0.01), (2, 300, 1)))
        for w, tip in ((self.beam, "Height of the X-ray beam at the sample: the slit on the tube side, or measured with a Z scan (Analysis → Z scan)"),
                       (self.length, "Length of the sample along the beam")):
            w.setSpecialValueText("not given")
            w.setKeyboardTracking(False)
            w.setToolTip(tip)
            w.valueChanged.connect(self.beam_typed)
        for t, w in (("Setup", self.setup), ("Beam height", self.beam), ("Sample length", self.length)):
            h.addWidget(QLabel(t))
            h.addWidget(w, 1 if w is self.setup else 0)
        g.addLayout(h)
        self.beam_note = QLabel(wordWrap=True)
        self.beam_note.setStyleSheet("color:#5B6470")
        g.addWidget(self.beam_note)
        self.more = QTableWidget(5, 3)
        self.more.setHorizontalHeaderLabels(["", "Value", "Limits"])
        self.more.verticalHeader().hide()
        self.more.setColumnWidth(0, 270)
        self.more.setColumnWidth(1, 120)
        self.more.horizontalHeader().setStretchLastSection(True)
        self.more.itemChanged.connect(self.edited)
        self.more.setMinimumHeight(226)
        g.addWidget(self.more)
        h = QHBoxLayout()
        self.r_min, self.r_max = (QDoubleSpinBox(decimals=3, minimum=0, maximum=30, singleStep=0.05, suffix=" °") for _ in range(2))
        for w in (self.r_min, self.r_max):
            w.setKeyboardTracking(False)
            w.valueChanged.connect(self.range_changed)
        h.addWidget(QLabel("Fit from 2θ"))
        h.addWidget(self.r_min)
        h.addWidget(QLabel("to"))
        h.addWidget(self.r_max)
        h.addStretch(1)
        g.addLayout(h)
        v.addWidget(box, 2)

        h = QHBoxLayout()
        self.b_fit = QPushButton("Fit")
        self.b_fit.setObjectName("primary")
        self.b_fit.setToolTip("Searches the whole range between the limits three times, then refines the best answer")
        self.b_fit.clicked.connect(lambda: self.stop() if self.steps else self.start())
        self.b_refine = QPushButton("Refine")
        self.b_refine.setToolTip("Only least squares from the present values. Fast, for values that are already close.")
        self.b_refine.clicked.connect(lambda: self.start(refine=True))
        self.b_check = QPushButton("Check model")
        self.b_check.setToolTip("Fits the curve again with other ranges, another zero of 2θ and a thin layer on the surface.\n"
                                "Shows how far the values can be trusted. The ± then holds this spread, not only the noise.")
        self.b_check.clicked.connect(lambda: self.start(check=True))
        self.b_undo = QPushButton("Undo")
        self.b_undo.setToolTip("Back to the values before the last fit")
        self.b_undo.clicked.connect(self.undo)
        self.b_all = QPushButton("Fit all ticked")
        self.b_all.setToolTip("Fit every ticked XRR curve in the file list with these layers and limits")
        self.b_all.clicked.connect(self.start_all)
        for b in (self.b_fit, self.b_refine, self.b_check, self.b_undo, self.b_all):
            h.addWidget(b)
        self.progress = QProgressBar(maximum=1000)
        self.progress.setTextVisible(False)
        self.progress.setMaximumHeight(12)
        h.addWidget(self.progress, 1)
        v.addLayout(h)
        self.note = QLabel(wordWrap=True, textInteractionFlags=Qt.TextSelectableByMouse)
        self.note.setObjectName("note")
        v.addWidget(self.note)
        h = QHBoxLayout()
        self.b_keep = QPushButton("Keep for comparison")
        self.b_keep.setToolTip("Keep the present values, then try others. The kept models stay in the plot as dashed curves.")
        self.b_keep.clicked.connect(self.keep_model)
        self.b_use = QPushButton("Use selected")
        self.b_use.setToolTip("Take the values of the selected kept model")
        self.b_use.clicked.connect(self.use_kept)
        self.b_drop = QPushButton("Forget selected")
        self.b_drop.clicked.connect(self.drop_kept)
        for b in (self.b_keep, self.b_use, self.b_drop):
            h.addWidget(b)
        h.addStretch(1)
        v.addLayout(h)
        self.kept = QTableWidget(0, 3)
        self.kept.setHorizontalHeaderLabels(["Kept model", "Deviation", "Layers: thickness, density, roughness"])
        self.kept.verticalHeader().hide()
        self.kept.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.kept.setSelectionMode(QAbstractItemView.SingleSelection)
        self.kept.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.kept.horizontalHeader().setStretchLastSection(True)
        self.kept.setColumnWidth(0, 160)
        self.kept.setColumnWidth(1, 80)
        self.kept.setFixedHeight(118)
        self.kept.itemChanged.connect(lambda *_: None if self.filling else self.show_plot())
        v.addWidget(self.kept)
        h = QHBoxLayout()
        self.b_report = QPushButton("Report…")
        self.b_report.setToolTip("Save a report with the layers, the fit, the residual and all curves as files")
        self.b_report.clicked.connect(self.report)
        h.addWidget(self.b_report)
        for text, fn, tip in (("Open model…", self.open_file, "Layers and limits saved before"), ("Save model…", self.save_file, ""),
                              ("Remove model", self.delete, "Take the model off this measurement")):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(lambda *_, fn=fn: fn())
            h.addWidget(b)
        h.addStretch(1)
        b = QPushButton("Close")
        b.clicked.connect(self.close)
        h.addWidget(b)
        v.addLayout(h)
        self.plot = Plot()
        sp = QSplitter()
        sp.addWidget(scrolled(left, 560))
        sp.addWidget(self.plot)
        sp.setSizes([660, 740])
        sp.setCollapsible(0, False)
        QVBoxLayout(self).addWidget(sp)
        self.timer = QTimer(self, interval=0)
        self.timer.timeout.connect(self.work)
        self.fill_setups()
        self.show_entry(entry)

    # ---- beam and sample --------------------------------------------------
    def fill_setups(self):
        old, self.filling = self.filling, True
        self.setup.clear()
        self.setup.addItem("(none)", None)
        for name, v in self.win.setups().items():
            self.setup.addItem(f"{name}: {v:g} mm", f"={name}")
        self.setup.insertSeparator(self.setup.count())
        self.setup.addItem("Save this beam height…", "save")
        self.setup.addItem("Delete the chosen setup", "delete")
        self.filling = old
        if self.model is not None:
            self.show_beam()

    def setup_chosen(self, *_):
        d = self.setup.currentData()
        if d and d[0] == "=":
            self.win.settings.setValue("setup", d[1:])
            self.beam.setValue(self.win.setups().get(d[1:], 0))
        elif d == "save":
            if self.model.beam <= 0:
                QMessageBox.information(self, APP, "Type the beam height first.")
            else:
                name, ok = QInputDialog.getText(self, "XRR setup", f"Name of the setup with a beam height of {self.model.beam:g} mm:")
                if ok and name.strip():
                    self.win.settings.setValue("setup", name.strip())
                    self.win.save_setup(name.strip(), self.model.beam)
        elif d == "delete" and (name := self.win.settings.value("setup", "")) in self.win.setups():
            self.win.settings.setValue("setup", "")
            self.win.save_setup(name, 0)
        elif d is None:
            self.win.settings.setValue("setup", "")
        self.show_beam()

    def beam_typed(self, *_):
        if self.filling:
            return
        xm.set_beam(self.model, self.beam.value(), self.length.value())
        self.changed()

    def show_beam(self):
        old, self.filling = self.filling, True
        m, name = self.model, self.win.settings.value("setup", "")
        self.beam.setValue(m.beam)
        self.length.setValue(m.length)
        fits = abs(self.win.setups().get(name, -1) - m.beam) < 1e-6
        self.setup.setCurrentIndex(max(0, self.setup.findData(f"={name}")) if fits else 0)
        slit, words = tube_slit(self.entry.scan.meta)
        if m.beam and m.length:
            words = (f"The beam is longer than the sample up to 2θ = {xz.spill_angle(m.beam, m.length):.3f}°. The fit may move this a little, because real beams have "
                     "soft edges.") + (f" {words}" if slit and abs(slit - m.beam) > 1e-3 else "")
        else:
            words = "Type both to fix how much of the beam misses the sample at small angles. " + words
        self.beam_note.setText(words)
        self.filling = old

    # ---- which measurement ----------------------------------------------
    def show_entry(self, entry):
        self.stop()
        old, self.entry = self.model, entry
        self.filling = True
        self.which.clear()
        for e in self.win.entries:
            if e.kind == "XRR":
                self.which.addItem(e.label + ("  (has a model)" if e.model else ""), e)
        self.which.setCurrentIndex(next((i for i in range(self.which.count()) if self.which.itemData(i) is entry), 0))
        self.filling = False
        self.before = None
        self.model = entry.model or self.first_model(entry, old)
        self.fill()

    def first_model(self, entry, old=None):
        """The layers used last, with range and intensity of this curve"""
        r = entry.result
        thick = r.thickness if r else []
        if old is None:
            try:
                old = xm.from_json(self.win.settings.value("xrr_model", "") or "")
            except ValueError:
                old = None
            if old:                                              # from another day: the beam may be the same, the sample is not
                xm.set_beam(old, self.win.setups().get(self.win.settings.value("setup", ""), 0), 0)
        model = deepcopy(old) if old else xm.new_model(["AlN", "Sapphire (0006)"], thick[:1] or [30.0])
        if not old:
            model.beam = self.win.setups().get(self.win.settings.value("setup", ""), 0)
        if len(model.layers) == 2 and thick:
            t = round(thick[0], 1)
            model.layers[0].thickness = xm.Value(t, round(0.6 * t, 1), round(1.4 * t, 1), model.layers[0].thickness.fit)
        return xm.start_values(model, entry.scan.x, entry.scan.y, entry.lam, r.params["tc"] if r else float("nan"))

    def keep(self):
        """The model now belongs to the measurement."""
        self.entry.model = self.model
        self.win.settings.setValue("xrr_model", xm.to_json(self.model))
        self.win.model_changed(self.entry)

    def delete(self):
        self.stop()
        if self.entry.model is None:
            return
        self.entry.model = None
        self.win.model_changed(self.entry)
        self.model = self.first_model(self.entry, self.model)
        self.fill()

    # ---- models kept for comparison ---------------------------------------
    KEPT_COLORS = ["#0E9F6E", "#8E44AD", "#D98E04", "#0B7285", "#B5179E"]

    def keep_model(self):
        used = {n for n, _ in self.entry.kept}
        name = next(n for n in map(chr, range(65, 91)) if n not in used or n == "Z")
        k = deepcopy(self.model)
        try:
            k.chi = k.chi if k.fitted else xm.Problem(k, self.entry.scan.x, self.entry.scan.y, self.entry.lam).deviation()
        except ValueError:
            return
        self.entry.kept.append((name, k))
        self.show_plot()

    def is_shown(self, name):
        for i in range(self.kept.rowCount()):
            if self.kept.item(i, 0).data(Qt.UserRole) == name:
                return self.kept.item(i, 0).checkState() == Qt.Checked
        return True

    def show_kept(self):
        """The table of kept models"""
        ticks = {n: self.is_shown(n) for n, _ in self.entry.kept}
        at, old, self.filling = self.kept.currentRow(), self.filling, True
        self.kept.setRowCount(len(self.entry.kept))
        for i, (n, k) in enumerate(self.entry.kept):
            it = QTableWidgetItem(f"Model {n}")
            it.setData(Qt.UserRole, n)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if ticks[n] else Qt.Unchecked)
            it.setForeground(QColor(self.KEPT_COLORS[i % len(self.KEPT_COLORS)]))
            self.kept.setItem(i, 0, it)
            self.kept.setItem(i, 1, QTableWidgetItem(f"{k.chi:.2f}"))
            text = " | ".join(f"{v.material}: " + (f"{v.thickness.value:.1f} nm, " if v is not k.layers[-1] else "") + f"{v.density.value:.2f} g/cm³, {v.roughness.value:.2f} nm"
                              for v in k.layers)
            it = QTableWidgetItem(text)
            it.setToolTip(text.replace(" | ", "\n"))
            self.kept.setItem(i, 2, it)
        self.kept.setCurrentCell(min(at, len(self.entry.kept) - 1), 0)
        self.kept.setVisible(bool(self.entry.kept))
        for b in (self.b_use, self.b_drop):
            b.setVisible(bool(self.entry.kept))
        self.filling = old

    def use_kept(self):
        i = self.kept.currentRow()
        if 0 <= i < len(self.entry.kept) and not self.steps:
            self.before = self.model
            self.model = deepcopy(self.entry.kept[i][1])
            self.keep()
            self.fill()

    def drop_kept(self):
        i = self.kept.currentRow()
        if 0 <= i < len(self.entry.kept):
            del self.entry.kept[i]
            self.show_plot()

    def report(self):
        self.keep()
        base = QFileDialog.getExistingDirectory(self, "Where to save the report", str(self.entry.scan.path.parent))
        if base:
            self.win.write_report(self.entry, Path(base))

    # ---- tables ----------------------------------------------------------
    @staticmethod
    def number(v):
        return f"{v:.4g}" if abs(v) >= 1e4 or 0 < abs(v) < 1e-3 else f"{round(v, 4):g}"

    def put(self, table, r, c, v, enabled=True):
        """Value with its tick, and the limits in the next column"""
        a, b = QTableWidgetItem(self.number(v.value) if enabled else ""), QTableWidgetItem(f"{self.number(v.lo)} – {self.number(v.hi)}" if enabled else "")
        if enabled:
            a.setFlags(a.flags() | Qt.ItemIsUserCheckable)
            a.setCheckState(Qt.Checked if v.fit else Qt.Unchecked)
            a.setToolTip(f"± {v.err:.2g} ({'spread of several fits' if self.model.checked else 'noise only; Check model gives the real spread'})" if v.err == v.err else "")
            b.setForeground(QColor("#1E2329" if v.fit else "#A0A6AE"))
            b.setToolTip("For example: 5 – 20")
        else:
            a.setFlags(Qt.ItemIsEnabled)
            b.setFlags(Qt.ItemIsEnabled)
        table.setItem(r, c, a)
        table.setItem(r, c + 1, b)

    def fill(self, select=None):
        self.filling = True
        n = len(self.model.layers)
        self.table.setRowCount(n)
        for i, layer in enumerate(self.model.layers):
            last = i == n - 1
            box = QComboBox(editable=True)
            box.setInsertPolicy(QComboBox.NoInsert)
            names = [*xm.SUBSTRATES, "SiC", "SrTiO3", "MgO"] if last else ["Al0.7Sc0.3N", *xm.DENSITIES]
            box.addItems(names + [layer.material] * (layer.material not in names))
            box.setCurrentText(layer.material)
            box.view().setMinimumWidth(160)
            box.setToolTip("Choose a material or type its formula, for example Al0.67Sc0.33N" + ("\nThis is the substrate." if last else ""))
            box.activated.connect(lambda *_, v=layer, box=box: self.material(v, box))
            box.lineEdit().editingFinished.connect(lambda v=layer, box=box: self.material(v, box))
            self.table.setCellWidget(i, 0, box)
            for c, v in ((1, layer.thickness), (3, layer.density), (5, layer.roughness)):
                self.put(self.table, i, c, v, not (last and c == 1))
        m = self.model
        for i, (name, v, tip) in enumerate((
                ("Intensity of total reflection", m.scale, ""), ("Background", m.background, ""),
                ("Beam longer than the sample up to 2θ (°)", m.spill, "At small angles the spot of the beam is longer than the sample, and a part misses it.\n"
                                                                     "sin θ = beam height / sample length. Type both above, and XView sets this value."),
                ("Resolution, FWHM in 2θ (°)", m.width, "Blurs deep minima"),
                ("2θ shift of the measurement (°)", m.zero, "Tick this if the critical angle of the curve and of the model do not fit together\n"
                                                           "although the substrate is right. Then keep the density of the substrate fixed."))):
            it = QTableWidgetItem(name)
            it.setFlags(Qt.ItemIsEnabled)
            it.setToolTip(tip)
            self.more.setItem(i, 0, it)
            self.put(self.more, i, 1, v)
        for w, v in ((self.r_min, m.r_min), (self.r_max, m.r_max)):
            w.setValue(v)
        if select is not None:
            self.table.selectRow(select)
        self.show_beam()
        self.filling = False
        self.show_plot()

    def changed(self, select=None):
        """The user changed the model."""
        self.model.fitted, self.model.checked, self.model.chi, self.model.notes = False, False, float("nan"), []
        for _, v in self.model.values():
            v.err = float("nan")
        self.keep()
        self.fill(select)

    def edited(self, item):
        if self.filling:
            return
        r, c = item.row(), item.column()
        if item.tableWidget() is self.table:
            layer = self.model.layers[r]
            v = (layer.thickness, layer.density, layer.roughness)[(c - 1) // 2]
            is_value = c % 2 == 1
        else:
            m = self.model
            v, is_value = (m.scale, m.background, m.spill, m.width, m.zero)[r], c == 1
        if is_value:
            v.fit = item.checkState() == Qt.Checked
            x = to_number(item.text())
            free = v is self.model.zero
            if x is not None and (x >= 0 or free) and self.number(v.value) != item.text().strip():
                v.value = x
                if not v.lo <= x <= v.hi:                       # the limits follow
                    v.lo, v.hi = (min(v.lo, x), max(v.hi, x)) if free else (0.6 * x, 1.4 * x)
        else:
            x = [to_number(t) for t in re.findall(r"-?\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?", re.sub(r"(?<=[\d\s])[-–](?=[\s\d])", " ", item.text()))]
            if len(x) == 2 and None not in x and x[0] < x[1]:
                v.lo, v.hi = x
                v.value = min(max(v.value, v.lo), v.hi)
        QTimer.singleShot(0, lambda: self.changed(self.table.currentRow() if self.table.currentRow() >= 0 else None))

    def material(self, layer, box):
        i, name = next((i for i, v in enumerate(self.model.layers) if v is layer), None), box.currentText().strip()
        if self.filling or i is None or layer.material == name:
            return
        try:
            rho = xm.bulk_density(name)
            xm.optics(name, self.entry.lam)
        except ValueError:
            box.setCurrentText(layer.material)
            self.note.setText(f"“{html.escape(name)}” is not a formula. Type it like Al0.67Sc0.33N or SiO2.")
            self.note.show()
            return
        layer.material = name
        if rho:
            layer.density = xm.Value(round(rho, 3), round(0.75 * rho, 3), round(1.1 * rho, 3), layer.density.fit)
        QTimer.singleShot(0, lambda: self.changed(i))

    def add_layer(self):
        i = max(0, self.table.currentRow())
        self.model.layers.insert(i, xm.new_layer("SiO2" if self.model.layers[i].material.startswith("Si (") else "TiN", 10.0))
        self.changed(i)

    def remove_layer(self):
        i = self.table.currentRow()
        if 0 <= i < len(self.model.layers) - 1:
            del self.model.layers[i]
            self.changed(min(i, len(self.model.layers) - 1))

    def move_layer(self, way):
        i, L = self.table.currentRow(), self.model.layers
        if 0 <= i < len(L) - 1 and 0 <= i + way < len(L) - 1:
            L[i], L[i + way] = L[i + way], L[i]
            self.changed(i + way)

    def range_changed(self):
        if not self.filling:
            self.model.r_min, self.model.r_max = self.r_min.value(), self.r_max.value()
            self.changed()

    # ---- fit -------------------------------------------------------------
    def checking(self):
        """The check as steps for work(). A model with a surface layer goes to the kept ones"""
        steps = xm.check(self.model, self.entry.scan.x, self.entry.scan.y, self.entry.lam)
        while True:
            try:
                yield next(steps), None
            except StopIteration as end:
                covered = end.value[1]
                break
        name = "with surface layer"
        self.entry.kept[:] = [k for k in self.entry.kept if k[0] != name] + ([(name, covered)] if covered else [])

    def start(self, refine=False, check=False):
        self.stop()
        self.before = deepcopy(self.model)
        try:
            self.problem = xm.Problem(self.model, self.entry.scan.x, self.entry.scan.y, self.entry.lam)
            self.steps = self.checking() if check else xm.fit(self.problem, refine=refine)
            next(self.steps)
        except (ValueError, StopIteration) as e:
            self.steps, self.queue = None, []
            if str(e):
                QMessageBox.information(self, APP, str(e))
            return
        for w in (self.table, self.more, self.r_min, self.r_max, self.which, self.b_refine, self.b_check, self.b_undo, self.b_all):
            w.setEnabled(False)
        self.b_fit.setText("Stop")
        self.drawn = time.monotonic()
        self.timer.start()

    def work(self):
        """A short piece of the fit, so that the window stays usable"""
        end = time.monotonic() + 0.08
        try:
            while time.monotonic() < end:
                done, best = next(self.steps)
        except StopIteration:
            self.steps = None
            self.finish()
            return
        self.progress.setValue(int(1000 * done))
        if best is not None and time.monotonic() - self.drawn > 0.7:
            self.problem.store(best)
            self.show_plot()
            self.drawn = time.monotonic()

    def finish(self):
        self.timer.stop()
        self.progress.setValue(0)
        for w in (self.table, self.more, self.r_min, self.r_max, self.which, self.b_refine, self.b_check, self.b_undo, self.b_all):
            w.setEnabled(True)
        self.b_fit.setText("Fit")
        self.keep()
        if self.queue:
            entry, model, rest = self.queue[0], self.model, self.queue[1:]
            self.entry, self.model = entry, self.first_model(entry, model)
            self.fill()
            self.start()                                 # empties the queue
            self.queue = rest if self.steps else []
            return
        self.fill()

    def stop(self):
        """Keep the best values found so far."""
        self.queue = []
        if self.steps:
            self.steps.close()
            self.steps = None
            self.finish()

    def start_all(self):
        rest = [e for e in self.win.entries if e.kind == "XRR" and e.use and e.result and e is not self.entry]
        self.start()
        self.queue = rest if self.steps else []

    def undo(self):
        if self.before:
            self.model, self.before = self.before, self.model
            self.keep()
            self.fill()

    # ---- files and plot --------------------------------------------------
    def save_file(self):
        base = self.entry.scan.path
        f, _ = QFileDialog.getSaveFileName(self, "Save model", str(base.with_name(f"{base.stem}_layers.json")), "XView layer model (*.json)")
        if f:
            Path(f).write_text(xm.to_json(self.model), encoding="utf-8")

    def open_file(self):
        f, _ = QFileDialog.getOpenFileName(self, "Open model", str(self.entry.scan.path.parent), "XView layer model (*.json)")
        if not f:
            return
        try:
            model = xm.from_json(Path(f).read_text(encoding="utf-8"))
        except (ValueError, OSError) as e:
            QMessageBox.warning(self, APP, str(e))
            return
        self.stop()
        r = self.entry.result
        self.model = xm.start_values(model, self.entry.scan.x, self.entry.scan.y, self.entry.lam, r.params["tc"] if r else float("nan"))
        self.changed()

    def show_plot(self):
        m, notes = self.model, list(self.model.notes)
        if m.fitted:
            notes.insert(0, f"Deviation of the fit: {m.chi:.2f} (about 1 or less is good).")
            if m.checked:
                notes.insert(1, "Values with the spread of several fits: " + "; ".join(
                    f"{v.material} {v.thickness.value:.2f} ± {max(v.thickness.err, 0.01):.2f} nm, {v.density.value:.2f} ± {max(v.density.err, 0.01):.2f} g/cm³" for v in m.layers[:-1]
                    if v.thickness.err == v.thickness.err and v.density.err == v.density.err) + ".")
            r = self.entry.result
            other = xm.compare_fringes(m, r.thickness, r.minima is None or len(r.minima) < 4) if r else ""
            notes += [other] if other else []
        self.b_report.setEnabled(not self.steps)
        self.b_undo.setEnabled(self.before is not None and not self.steps)
        try:
            pr = xm.Problem(m, self.entry.scan.x, self.entry.scan.y, self.entry.lam)
            y = pr.curve(self.entry.scan.x)
        except ValueError as e:
            self.plot.redraw(None, str(e))
            return
        if not m.fitted and not self.steps:
            notes.insert(0, f"Deviation of the values above: {pr.deviation():.2f}. Lower is better, about 1 or less is good. "
                            "Click Refine if the curves are close, otherwise Fit.")
        self.note.setText("<br>".join(map(html.escape, notes)))
        self.note.setVisible(bool(notes))
        self.show_kept()
        r = self.entry.result
        if r is None:
            self.plot.redraw(None, self.entry.error)
            return
        r = replace(r, y=self.entry.scan.y, unit=self.entry.scan.unit, model=m, smooth=None, fits=[(self.entry.scan.x, y)])
        shown = [(n, k, c) for (n, k), c in zip(self.entry.kept, self.KEPT_COLORS * 9) if self.is_shown(n)]

        def one(f):
            w, h = f.get_size_inches() * 72
            st = replace(pp.SCREEN, **{**self.win.colors(), "axes": {}})
            a, b = f.subplots(2, 1, height_ratios=(1.7, 1))
            pp.draw_scan(a, r, st, replace(self.win.view("XRR"), fit=True), "fit", (w - 70, h * 0.6 - 50))
            lo, hi = (float(pp.shown_x(r, self.win.view("XRR"), np.array([v]))[0]) for v in (m.r_min, m.r_max))
            left, right = a.get_xlim()
            for p, q in ((left, lo), (hi, right)):              # not used in the fit
                if q > p:
                    a.axvspan(p, q, color="#7A828D", alpha=0.13, lw=0, zorder=0)
            a.set_xlim(left, right)
            pp.draw_depth(b, m, st, (w - 70, h * 0.36 - 50))
            view = self.win.view("XRR")
            for name, k, color in shown:
                try:
                    c = xm.Problem(k, self.entry.scan.x, self.entry.scan.y, self.entry.lam).curve(self.entry.scan.x)
                except ValueError:
                    continue
                a.plot(pp.shown_x(r, view, r.x), pp.shown_y(r, view, r.x, c), color=color, lw=1.1, ls=(0, (5, 2)), zorder=5, label=f"Model {name}")
                b.plot(*xm.density_profile(k), color=color, lw=1.1, ls=(0, (5, 2)), zorder=5)
            if shown:
                a.legend(loc="lower left", bbox_to_anchor=(0.06, 0.02), fontsize=8, frameon=False)
        self.plot.redraw(one)

    def closeEvent(self, e):
        self.stop()
        super().closeEvent(e)


def scrolled(widget, width):
    """The widget with a scroll bar when the window is too low for it"""
    a = QScrollArea(widgetResizable=True, horizontalScrollBarPolicy=Qt.ScrollBarAlwaysOff)
    a.setFrameShape(QFrame.NoFrame)
    a.setWidget(widget)
    a.setMinimumWidth(width)
    return a


class Panel(QDialog):
    """A small window that stays open beside the main window; changes show at once."""
    def __init__(self, win, title, width=430):
        super().__init__(win)
        self.win, self.busy = win, False
        self.setWindowTitle(title)
        self.setMinimumWidth(width)
        self.body = QVBoxLayout(self)

    def group(self, title, rows):
        """rows: [(label, widget), ...]; a label of None gives the widget the whole width"""
        box = QGroupBox(title)
        g = QGridLayout(box)
        g.setColumnStretch(1, 1)
        for i, (name, w) in enumerate(rows):
            if name is None:
                g.addWidget(w, i, 0, 1, 2)
            else:
                g.addWidget(QLabel(name), i, 0)
                g.addWidget(w, i, 1)
        self.body.addWidget(box)
        return box

    def close_row(self, *buttons):
        self.body.addStretch(1)
        h = QHBoxLayout()
        for text, fn, tip in buttons:
            b = QPushButton(text, autoDefault=False)
            b.setToolTip(tip)
            b.clicked.connect(lambda *_, fn=fn: fn())
            h.addWidget(b)
        h.addStretch(1)
        b = QPushButton("Close", autoDefault=False)
        b.clicked.connect(self.close)
        h.addWidget(b)
        self.body.addLayout(h)

    def sync(self):
        """Called after every change in the main window"""

    def open(self):
        self.sync()
        self.show()
        self.raise_()


class Phase:
    """A crystal structure that the user compares with the XRD scans"""
    COLORS = ("#C2410C", "#6D28D9", "#0F766E", "#BE185D", "#854D0E", "#1D4ED8")

    def __init__(self, crystal, color):
        self.crystal, self.color, self.name = crystal, color, crystal.name
        self.use, self.curve = True, False
        self.film, self.plane = False, (0, 0, 1)
        self.stretch = 1.0                              # film: spacing of the planes / spacing in the CIF
        self.cell, self.sig, self.fitted = crystal.cell, None, ()
        self.cache = {}

    def lines(self, lam, lo, hi):
        """Calculated reflections between two angles"""
        key = lam, lo, hi, self.film, self.plane, self.stretch, self.cell
        if key not in self.cache:
            if len(self.cache) > 20:
                self.cache.clear()
            self.cache[key] = xc.film(self.crystal, lam, self.plane, lo, hi, self.stretch) if self.film else \
                xc.powder(replace(self.crystal, cell=self.cell), lam, lo, hi)
        return self.cache[key]


class CifPanel(Panel):
    """Compare XRD scans with crystal structures from the user's own CIF files"""
    def __init__(self, win):
        super().__init__(win, "Compare with CIF")
        self.setWindowFlag(Qt.WindowMaximizeButtonHint)
        room = QApplication.primaryScreen().availableGeometry()
        self.resize(min(800, room.width() - 40), min(860, room.height() - 60))
        self.body.addWidget(QLabel("Open your own CIF files. XView calculates their pattern and draws it below the XRD scans. It does not contain or keep any CIF files.",
                                   wordWrap=True))
        self.list = QTableWidget(0, 4)
        self.list.setHorizontalHeaderLabels(["Structure", "Color", "Space group", "a, b, c (Å), α, β, γ (°)"])
        self.list.verticalHeader().hide()
        self.list.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.list.setSelectionMode(QAbstractItemView.SingleSelection)
        self.list.setMinimumHeight(110)
        self.list.setMaximumHeight(150)
        for c, w in enumerate((190, 56, 110)):
            self.list.setColumnWidth(c, w)
        self.list.setIconSize(QSize(30, 14))
        self.list.horizontalHeader().setStretchLastSection(True)
        self.list.itemChanged.connect(self.list_edited)
        self.list.itemSelectionChanged.connect(lambda: self.busy or self.sync())
        self.list.cellClicked.connect(self.cell_clicked)
        self.body.addWidget(self.list)
        h = QHBoxLayout()
        self.recent = QMenu(self)
        self.recent.aboutToShow.connect(self.fill_recent)
        for text, fn, tip in (("Open CIF…", win.open_cif, "You can also drop CIF files on the main window"), ("Recent", None, "CIF files opened before"),
                              ("Remove", self.remove, "Take the selected structure off the list. The file is not touched.")):
            b = QPushButton(text, autoDefault=False)
            b.setToolTip(tip)
            if fn:
                b.clicked.connect(lambda *_, fn=fn: fn())
            else:
                b.setMenu(self.recent)
            h.addWidget(b)
        h.addStretch(1)
        h.addWidget(QLabel("Tick to show. Double-click a name to change it."))
        self.body.addLayout(h)
        # what kind of sample
        self.powder = QRadioButton("Powder or random grains: all reflections")
        self.film = QRadioButton("Film or single crystal: only planes parallel to the surface")
        self.plane = QLineEdit("001")
        self.plane.setMaximumWidth(90)
        self.plane.setToolTip("Surface orientation, for example 001, 111, 0001 or 1 1 -2 0")
        self.plane.editingFinished.connect(self.changed)
        self.curve = QCheckBox("Also draw the calculated curve over the scan (tab Scan)")
        self.width_ = QDoubleSpinBox(decimals=2, minimum=0.02, maximum=5, singleStep=0.05, value=0.2, suffix=" °")
        self.width_.setToolTip("Width (FWHM) of the peaks of the calculated curve")
        for w in (self.powder, self.film, self.curve):
            w.toggled.connect(self.changed)
        self.width_.valueChanged.connect(self.changed)
        self.sample = QGroupBox("Sample")
        g = QGridLayout(self.sample)
        g.addWidget(self.powder, 0, 0, 1, 3)
        g.addWidget(self.film, 1, 0)
        g.addWidget(QLabel("Surface"), 1, 1)
        g.addWidget(self.plane, 1, 2)
        g.addWidget(self.curve, 2, 0)
        g.addWidget(QLabel("Peak width"), 2, 1)
        g.addWidget(self.width_, 2, 2)
        g.setColumnStretch(0, 1)
        self.body.addWidget(self.sample)
        # lattice
        self.lattice = QGroupBox("Lattice")
        g = QGridLayout(self.lattice)
        self.abc, self.abc_label = [], []
        for i, n in enumerate("abc"):
            w = QDoubleSpinBox(decimals=4, minimum=0.5, maximum=200, singleStep=0.005, suffix=" Å")
            w.setKeyboardTracking(False)
            w.valueChanged.connect(lambda _, i=i: self.cell_typed(i))
            t = QLabel(n)
            g.addWidget(t, 0, 2 * i)
            g.addWidget(w, 0, 2 * i + 1)
            self.abc.append(w)
            self.abc_label.append(t)
        self.space = QDoubleSpinBox(decimals=3, minimum=-20, maximum=20, singleStep=0.05, suffix=" %")
        self.space.setKeyboardTracking(False)
        self.space.setToolTip("Distance of the planes parallel to the surface, compared with the CIF")
        self.space.valueChanged.connect(self.changed)
        self.space_label = QLabel("Plane spacing, change from the CIF")
        g.addWidget(self.space_label, 1, 0, 1, 4)
        g.addWidget(self.space, 1, 4, 1, 2)
        h = QHBoxLayout()
        self.near = QDoubleSpinBox(decimals=2, minimum=0.02, maximum=5, singleStep=0.1, value=0.7, suffix=" °")
        self.near.setKeyboardTracking(False)
        self.near.setToolTip("A measured peak belongs to a calculated one if they are not farther apart than this")
        self.near.valueChanged.connect(lambda *_: self.sync())
        h.addWidget(QLabel("Largest distance between a calculated and a measured peak"))
        h.addWidget(self.near)
        h.addStretch(1)
        for text, fn, tip in (("Fit to the peaks", self.fit, "Change the lattice so that the calculated peaks meet the measured ones"), ("Back to the CIF", self.reset, "")):
            b = QPushButton(text, autoDefault=False)
            b.setToolTip(tip)
            b.clicked.connect(lambda *_, fn=fn: fn())
            h.addWidget(b)
        g.addLayout(h, 2, 0, 1, 6)
        self.body.addWidget(self.lattice)
        self.out = QLabel(wordWrap=True, textInteractionFlags=Qt.TextSelectableByMouse)
        self.out.setObjectName("note")
        self.body.addWidget(self.out)
        self.table = ResultsTable(0, 7)
        self.table.setHorizontalHeaderLabels(["hkl", "d (Å)", "Calculated\n2θ (°)", "Strength\n(%)", "Measured\n2θ (°)", "Measured −\ncalculated (°)", "Measured\nstrength (%)"])
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setMinimumHeight(170)
        self.body.addWidget(self.table, 1)
        h = QHBoxLayout()
        b = QPushButton("Copy table", autoDefault=False)
        b.clicked.connect(lambda: self.table.copy(True))
        h.addWidget(b)
        h.addStretch(1)
        b = QPushButton("Close", autoDefault=False)
        b.clicked.connect(self.close)
        h.addWidget(b)
        self.body.addLayout(h)

    # ---- list ------------------------------------------------------------
    def fill_recent(self):
        self.recent.clear()
        for p in self.win.cif_files():
            a = self.recent.addAction(Path(p).name, lambda p=p: self.win.add_cifs([p]))
            a.setToolTip(p)
        if not self.recent.actions():
            self.recent.addAction("(none)").setEnabled(False)

    def current(self):
        r = self.list.currentRow()
        return self.win.phases[r] if 0 <= r < len(self.win.phases) else None

    def list_edited(self, item):
        if self.busy or item.column():
            return
        p = self.win.phases[item.row()]
        p.use, p.name = item.checkState() == Qt.Checked, item.text().strip() or p.crystal.name
        self.win.refresh_view()

    def cell_clicked(self, r, c):
        if c == 1:
            p = self.win.phases[r]

            def pick(color):
                p.color = color or Phase.COLORS[r % len(Phase.COLORS)]
                self.win.refresh_view()
            box = ColorPopup(self, self.win.palette_now(), pick, "Default color")
            box.move(self.list.viewport().mapToGlobal(self.list.visualItemRect(self.list.item(r, c)).bottomLeft()))
            box.show()

    def remove(self):
        if (p := self.current()) is not None:
            self.win.phases.remove(p)
            self.win.refresh_view()

    # ---- settings of one structure -----------------------------------------
    def changed(self, *_):
        p = self.current()
        if self.busy or p is None:
            return
        plane = xc.planes(self.plane.text())
        if plane is None:
            self.out.setText("The surface needs three whole numbers, for example 001 or 1 1 -2.")
            self.out.show()
            return
        if (plane, self.film.isChecked()) != (p.plane, p.film):
            p.stretch = 1.0 if plane != p.plane else p.stretch
        else:
            p.stretch = 1 + self.space.value() / 100
        p.film, p.plane, p.curve, p.width = self.film.isChecked(), plane, self.curve.isChecked(), self.width_.value()
        self.win.refresh_view()

    def cell_typed(self, i):
        p = self.current()
        if self.busy or p is None:
            return
        cell = list(p.cell)
        for g in xc.system(p.crystal.cell):
            if i in g:
                for k in g:
                    cell[k] = p.crystal.cell[k] * self.abc[i].value() / p.crystal.cell[i]
        p.cell, p.sig, p.fitted = tuple(cell), None, ()
        self.win.refresh_view()

    def reset(self):
        if (p := self.current()) is not None:
            p.cell, p.sig, p.fitted, p.stretch = p.crystal.cell, None, (), 1.0
            self.win.refresh_view()

    def fit(self):
        p, e = self.current(), self.win.xrd_entry()
        if p is None or e is None:
            return
        old = (p.cell, p.stretch)
        try:
            for _ in range(3):                                         # closer lines can find more peaks
                lines = [q for q in self.lines(p, e) if q.strength >= 1 or p.film]
                got = xc.pairs(lines, e.result.peaks, self.near.value())
                if not got:
                    raise DataError("No measured peak is close enough to a calculated one. Make the distance larger, or move the lattice by hand first.")
                if p.film:
                    r = [np.sin(np.radians(lines[i].two_theta / 2)) / np.sin(np.radians(q.x / 2)) for i, q in got.items()]
                    p.stretch *= float(np.mean(r))
                else:
                    p.cell, p.sig, p.fitted = xc.fit_cell(p.crystal, [(lines[i].hkl[0], q.x) for i, q in got.items()], e.lam)
        except DataError as err:
            p.cell, p.stretch = old
            QMessageBox.information(self, APP, str(err))
        self.win.refresh_view()

    @staticmethod
    def lines(p, e):
        return p.lines(e.lam, float(e.result.x[0]), float(e.result.x[-1]))

    # ---- show --------------------------------------------------------------
    def sync(self):
        self.busy = True
        at = max(self.list.currentRow(), 0)
        self.list.setRowCount(len(self.win.phases))
        for i, p in enumerate(self.win.phases):
            it = QTableWidgetItem(p.name)
            it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable | Qt.ItemIsEditable | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if p.use else Qt.Unchecked)
            it.setToolTip(str(p.crystal.path))
            self.list.setItem(i, 0, it)
            for c, t in ((1, ""), (2, p.crystal.group or "–"), (3, ", ".join(f"{v:.4g}" if k > 2 else f"{v:.4f}" for k, v in enumerate(p.crystal.cell)))):
                it = QTableWidgetItem(t)
                it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                if c == 1:
                    pic = QPixmap(30, 14)
                    pic.fill(QColor(p.color))
                    it.setIcon(QIcon(pic))
                    it.setToolTip("Click to change the color")
                self.list.setItem(i, c, it)
        if self.win.phases:
            self.list.setCurrentCell(min(at, len(self.win.phases) - 1), 0)
        p, e = self.current(), self.win.xrd_entry()
        for w in (self.sample, self.lattice):
            w.setEnabled(p is not None)
        self.table.setRowCount(0)
        notes = []
        if p is None:
            notes.append("No structure is open yet.")
        else:
            (self.film if p.film else self.powder).setChecked(True)
            self.plane.setText(xc.text_of(p.plane) if min(p.plane) >= 0 else " ".join(map(str, p.plane)))
            self.plane.setEnabled(p.film)
            self.curve.setChecked(p.curve)
            self.curve.setEnabled(not p.film)
            self.width_.setEnabled(p.curve and not p.film)
            for k, w in enumerate(self.abc):
                w.setValue(p.cell[k])
                w.setVisible(not p.film)
                self.abc_label[k].setVisible(not p.film)
            self.space.setValue(100 * (p.stretch - 1))
            self.space.setVisible(p.film)
            self.space_label.setVisible(p.film)
            notes += self.words(p) + p.crystal.notes
            if e is None:
                notes.append("Open an XRD scan to compare it.")
            else:
                notes += self.fill(p, e)
        self.out.setText("<br>".join(html.escape(t) for t in notes))
        self.out.setVisible(bool(notes))
        self.busy = False

    @staticmethod
    def words(p):
        """What the present lattice means"""
        old = p.crystal.cell
        if p.film:
            d = float(xc.spacing(old, p.plane)[0])
            text = f"Spacing of the ({xc.text_of(p.plane)}) planes: {d * p.stretch:.4f} Å (CIF {d:.4f} Å, change {100 * (p.stretch - 1):+.2f} %)."
            axis = [k for k in range(3) if p.plane[k]]
            if len(axis) == 1 and all(abs(old[3 + k] - 90) < 0.02 for k in range(3) if k != axis[0]):
                text += f" That is {'abc'[axis[0]]} = {old[axis[0]] * p.stretch:.4f} Å."
            return [text, "The heights of film peaks do not follow the CIF, because the grains are not random."]
        if p.cell == old:
            return []
        part = []
        for g in xc.system(old):
            k = g[0]
            sig = f" ± {p.sig[k]:.4f}" if p.sig and p.sig[k] == p.sig[k] else ""
            part.append(" = ".join("abc"[j] for j in g) + f" = {p.cell[k]:.4f}{sig} Å ({100 * (p.cell[k] / old[k] - 1):+.2f} %"
                        + (", not fitted: no peak depends on it" if p.fitted and k not in p.fitted else "") + ")")
        return ["; ".join(part) + ". The changes are compared with the CIF."]

    def fill(self, p, e):
        try:
            rows = self.win.compare_rows(p, e, self.near.value())
        except DataError as err:
            return [str(err)]
        self.table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            for c, t in enumerate(row):
                it = QTableWidgetItem(t)
                if c:
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(r, c, it)
        n = sum(row[4] != "–" for row in rows)
        return [f"{e.label}: {n} of {len(rows)} calculated peaks have a measured one." if rows else f"{e.label}: this structure has no peak in the range of the scan."]


class ZPanel(Panel):
    """Z scans: where to set Z, and the height of the beam"""
    def __init__(self, win):
        super().__init__(win, "Z scan", 620)
        self.resize(720, 640)
        self.scan, self.result = None, None
        self.body.addWidget(QLabel("First Z scan (the sample cuts the direct beam, the curve looks like stairs): XView marks the middle of the first fall and gives the beam height.\n"
                                   "Second Z scan (on a reflection, the curve is a hill): XView marks the top.", wordWrap=True))
        self.plot = Plot()
        self.plot.setMinimumHeight(300)
        self.body.addWidget(self.plot, 1)
        self.out = QLabel(wordWrap=True, textInteractionFlags=Qt.TextSelectableByMouse)
        self.out.setObjectName("note")
        self.body.addWidget(self.out)
        self.b_use = QPushButton("Save as XRR setup…", autoDefault=False)
        self.b_use.setToolTip("Keep this beam height under a name. The XRR layer model can then use it.")
        self.b_use.clicked.connect(self.save)
        h = QHBoxLayout()
        b = QPushButton("Open Z scan…", autoDefault=False)
        b.clicked.connect(self.choose)
        h.addWidget(b)
        h.addWidget(self.b_use)
        h.addStretch(1)
        b = QPushButton("Close", autoDefault=False)
        b.clicked.connect(self.close)
        h.addWidget(b)
        self.body.addLayout(h)
        self.show_scan(None)

    def choose(self):
        f, _ = QFileDialog.getOpenFileName(self, "Open a Z scan", self.win.settings.value("dir", ""), f"Measurement files ({' '.join('*' + s for s in SUPPORTED)});;All files (*)")
        if f:
            try:
                self.show_scan(load_file(Path(f))[0])
            except Exception as e:
                QMessageBox.warning(self, APP, f"{Path(f).name}: {e}")

    def show_scan(self, scan):
        self.scan, self.result = scan, None
        self.b_use.setEnabled(False)
        if scan is None:
            self.out.hide()
            self.plot.redraw(None, "Open a Z scan, or drop it on the main window.")
            return
        try:
            r = self.result = xz.analyze(scan.x, scan.y)
        except DataError as e:
            self.out.hide()
            self.plot.redraw(None, str(e))
            return
        lines = [f"<b>{html.escape(scan.label)}</b>"]
        if r.kind == "stairs":
            lines.append(f"Middle of the first fall: <b>Z = {r.z:.4f} mm</b>." + (" Set Z here." if r.height == r.height else ""))
            if r.height == r.height:
                lines += [f"Beam height: <b>{r.height:.3f} ± {r.err:.3f} mm</b>",
                          "This is right only if the surface was parallel to the beam (ω aligned). A tilted sample makes the beam look higher."]
                self.b_use.setEnabled(True)
        elif r.z == r.z:
            lines.append(f"Top of the hill: <b>Z = {r.z:.4f} mm</b>. Set Z here.")
        self.out.setText("<br>".join(lines + list(map(html.escape, r.notes))))
        self.out.show()

        def draw(fig):
            ax = fig.add_subplot()
            ax.plot(scan.x, scan.y, color=pp.SCREEN.data_color, marker="o", ms=2.5, lw=0.9, gid="data")
            pp._dress(ax, pp.SCREEN, "Z (mm)", f"Intensity ({scan.unit})" if scan.unit else "Intensity", nx=6)
            if r.fit:
                ax.plot(*r.fit, color=pp.SCREEN.fit_color, lw=1.2)
            if r.z == r.z:
                ax.axvspan(r.lo, r.hi, color="#FBE3DA", lw=0, zorder=0)
                ax.axvline(r.z, color=pp.INK, lw=1, ls=(0, (4, 3)))
        self.plot.redraw(draw)

    def save(self):
        name, ok = QInputDialog.getText(self, "XRR setup", f"Name of the setup with a beam height of {self.result.height:.3f} mm:", text="My diffractometer, slit …")
        if ok and name.strip():
            self.win.save_setup(name.strip(), round(self.result.height, 3))
            self.win.statusBar().showMessage(f"The setup “{name.strip()}” is saved. Choose it in the XRR layer model.", 8000)


class KindPanel(Panel):
    """Type and wavelength"""
    def __init__(self, win):
        super().__init__(win, "Type and wavelength", 470)
        self.body.addWidget(QLabel("XView finds both in most files. Change them here if they are wrong or missing.\n"
                                   "You can also right-click a file in the list.", wordWrap=True))
        self.group("Set for the measurements in the list", (("Type", win.kind_box), ("Wavelength", win.lam_box)))
        self.close_row(("Apply to all", lambda: win.apply_kind(True), ""), ("Apply to selected", lambda: win.apply_kind(False), ""),
                       ("Use file values", win.use_file_values, "Go back to the type and wavelength found in each file."))


class MachinePanel(Panel):
    """What depends on the diffractometer, not on the sample"""
    def __init__(self, win):
        super().__init__(win, "Diffractometer")
        self.group("These settings are kept for the next time", (("Instrument width", win.width_), (None, win.ka2), (None, win.cps)))
        self.close_row()


class PeaksPanel(Panel):
    """Peak search, background, area between two angles"""
    LEVELS = (("Low (10 × noise): only clear peaks", 10), ("Normal (5 × noise)", 5), ("High (3 × noise): weak peaks too", 3), ("Custom", 0))

    def __init__(self, win):
        super().__init__(win, "Peaks and baseline", 460)
        self.level = QComboBox()
        for text, v in self.LEVELS:
            self.level.addItem(text, v)
        self.level.setToolTip("How clearly a peak must stand out from the noise. Higher sensitivity finds weaker peaks,\nbut it can take noise for a peak.")
        self.level.currentIndexChanged.connect(self.level_chosen)
        self.group("Peak search (XRD and phi scans)", (("Peak sensitivity", self.level), ("Limit", win.limit), ("Peak shape", win.shape), (None, win.background)))
        self.lo, self.hi = (QDoubleSpinBox(decimals=3, minimum=-180, maximum=720, singleStep=0.05, suffix=" °") for _ in range(2))
        for w in (self.lo, self.hi):
            w.setKeyboardTracking(False)
            w.valueChanged.connect(self.measure)
        self.out = QLabel(wordWrap=True, textInteractionFlags=Qt.TextSelectableByMouse)
        b = QPushButton("Use the zoomed range", autoDefault=False)
        b.setToolTip("Zoom to the peak in the Scan tab first")
        b.clicked.connect(self.zoomed)
        self.group("Area between two angles, above a straight line",
                   (("From", self.lo), ("To", self.hi), (None, b), (None, self.out)))
        self.close_row(("Find peaks again", win.reset_peaks, "Undo the peaks you added or removed by double-clicking"))
        self.sync()

    def level_chosen(self):
        v = self.level.currentData()
        self.win.limit.setEnabled(not v)
        if v and not self.busy:
            self.win.limit.setValue(v)

    def sync(self):
        self.busy = True
        i = next((i for i, (_, v) in enumerate(self.LEVELS) if v == self.win.limit.value()), len(self.LEVELS) - 1)
        if self.level.currentData():
            self.level.setCurrentIndex(i)
        self.win.limit.setEnabled(not self.level.currentData())
        self.busy = False
        self.measure()

    def zoomed(self):
        e, plot = self.win.current(), self.win.plots["scan"]
        if e is None or not e.result or not plot.fig.axes or TABS[self.win.tabs.currentIndex()][0] != "scan":
            self.out.setText("Select a measurement and zoom to a peak in the Scan tab first.")
            return
        a, b = (float(pp.to_angle(e.result, self.win.views[e.kind], v)) for v in plot.fig.axes[0].get_xlim())
        self.lo.setValue(a)
        self.hi.setValue(b)

    def measure(self, *_):
        e = self.win.current()
        r = e.result if e is not None else None
        if r is None or self.lo.value() >= self.hi.value():
            self.out.setText("Give two angles on both sides of a peak.")
            return
        got = area_between(r.x, r.y, self.lo.value(), self.hi.value())
        if got is None:
            self.out.setText(f"{html.escape(e.label)} has too few points between these angles.")
            return
        area, top, center, height = got
        self.out.setText(f"<b>{html.escape(e.label)}</b><br>Area: {area:.5g} {r.unit}·°<br>Highest point at {top:.4f}°, {height:.5g} above the line<br>"
                         f"Center of gravity: {center:.4f}°")


class SmoothPanel(Panel):
    """Smoothing of one type of data"""
    METHODS = (("Off", ""), ("Moving average", "mean"), ("Savitzky–Golay (keeps the height of peaks best)", "sg"), ("Gauss", "gauss"))

    def __init__(self, win):
        super().__init__(win, "Smoothing", 470)
        self.kind = None
        self.what = QLabel(wordWrap=True)
        self.body.addWidget(self.what)
        self.method, self.points = QComboBox(), QSpinBox(minimum=3, maximum=501, singleStep=2, suffix=" points")
        for text, key in self.METHODS:
            self.method.addItem(text, key)
        self.points.setKeyboardTracking(False)
        self.points.setToolTip("Width of the window. More points: smoother, but details narrower than the window are lost.")
        self.use = QCheckBox("Calculate with the smoothed data too")
        self.use.setToolTip("Off (recommended): the smoothed curve is only drawn, and the fits use the measured points.\n"
                            "On: peaks can become lower and wider, so FWHM and crystallite size change.")
        self.group("Curve", (("Method", self.method), ("Strength", self.points), (None, self.use)))
        self.warn = QLabel(wordWrap=True)
        self.warn.setObjectName("note")
        self.body.addWidget(self.warn)
        self.method.currentIndexChanged.connect(self.changed)
        self.points.valueChanged.connect(self.changed)
        self.use.toggled.connect(self.changed)
        self.close_row()

    def sync(self):
        self.kind = self.win.table_kind()
        now = self.win.smooth.get(self.kind) or Smoothing()
        self.busy = True
        self.what.setText(f"For all measurements of the type <b>{KINDS[self.kind]}</b>. The measured points stay visible in pale gray in the Scan tab. "
                          "They are never changed.")
        self.method.setCurrentIndex(self.method.findData(now.method))
        self.points.setValue(now.points)
        self.use.setChecked(now.fit)
        self.points.setEnabled(bool(now.method))
        self.use.setEnabled(bool(now.method))
        self.busy = False
        text = "Widths and crystallite sizes from smoothed data can be wrong. Say in a publication that the data were smoothed." if now.fit and now.method else ""
        if self.kind == "XRR" and now.method:
            text = "Smoothing can wipe out narrow fringes of thick films. The layer model always uses the measured points."
        self.warn.setText(text)
        self.warn.setVisible(bool(text))

    def changed(self, *_):
        if self.busy:
            return
        self.win.smooth[self.kind] = Smoothing(self.method.currentData(), self.points.value(), self.use.isChecked())
        self.win.recalculate()


class RockingPanel(Panel):
    """Fit of a rocking curve: function, fixed values, limits, residual, comparison of functions"""
    def __init__(self, win):
        super().__init__(win, "Rocking curve fit")
        self.setWindowFlag(Qt.WindowMaximizeButtonHint)
        room = QApplication.primaryScreen().availableGeometry()
        self.resize(min(1240, room.width() - 40), min(860, room.height() - 60))
        self.entry = None
        left = QWidget()
        v = QVBoxLayout(left)
        v.setContentsMargins(0, 0, 6, 0)
        self.name = QLabel()
        v.addWidget(self.name)
        box = QGroupBox("Function (for all rocking curves)")
        g = QGridLayout(box)
        for i, (text, w) in enumerate((("Function", win.rc_shape), ("Peaks", win.rc_peaks))):
            g.addWidget(QLabel(text), i, 0)
            g.addWidget(w, i, 1)
        g.addWidget(win.rc_slope, 2, 0, 1, 2)
        g.setColumnStretch(1, 1)
        v.addWidget(box)
        box = QGroupBox("Values of this measurement")
        g = QVBoxLayout(box)
        self.table = QTableWidget(0, 4)
        self.table.setHorizontalHeaderLabels(["", "Value", "±", "Limits"])
        self.table.verticalHeader().hide()
        for c, w in enumerate((170, 110, 76)):
            self.table.setColumnWidth(c, w)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemChanged.connect(self.edited)
        g.addWidget(self.table)
        g.addWidget(QLabel("Ticked values are fitted. A value that you type is kept fixed; tick it to fit it again. Limits: for example 0.5 – 2", wordWrap=True))
        h = QHBoxLayout()
        for text, fn, tip in (("All automatic", self.reset, "Forget the fixed values and limits of this measurement"),
                              ("Use for all ticked", self.for_all, "The same fixed values and limits for every ticked rocking curve")):
            b = QPushButton(text, autoDefault=False)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            h.addWidget(b)
        h.addStretch(1)
        g.addLayout(h)
        v.addWidget(box, 3)
        box = QGroupBox("Which function suits best?")
        g = QVBoxLayout(box)
        self.ranks = ResultsTable(0, 5)
        self.ranks.setHorizontalHeaderLabels(["Function", "FWHM (°)", "R²", "Adjusted R²", "ΔBIC"])
        self.ranks.verticalHeader().hide()
        self.ranks.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.ranks.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.ranks.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.ranks.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.ranks.cellDoubleClicked.connect(lambda r, c: win.rc_shape.setCurrentIndex(win.rc_shape.findText(self.ranks.item(r, 0).text())))
        g.addWidget(self.ranks)
        self.hint = QLabel(wordWrap=True)
        g.addWidget(self.hint)
        b = QPushButton("Compare functions", autoDefault=False)
        b.setToolTip("Fit all functions to this measurement and rank them")
        b.clicked.connect(self.compare)
        h = QHBoxLayout()
        h.addWidget(b)
        h.addStretch(1)
        g.addLayout(h)
        v.addWidget(box, 3)
        self.plot = Plot()
        sp = QSplitter()
        self.table.setMinimumHeight(190)
        self.ranks.setMinimumHeight(190)
        sp.addWidget(scrolled(left, 480))
        sp.addWidget(self.plot)
        sp.setSizes([560, 660])
        sp.setCollapsible(0, False)
        self.body.addWidget(sp, 1)
        h = QHBoxLayout()
        h.addStretch(1)
        b = QPushButton("Close", autoDefault=False)
        b.clicked.connect(self.close)
        h.addWidget(b)
        self.body.addLayout(h)

    def sync(self):
        cur = self.win.current()
        e = cur if cur is not None and cur.kind == "RC" else self.entry if self.entry in self.win.entries and self.entry.kind == "RC" else \
            next((e for e in self.win.entries if e.kind == "RC"), None)
        if e is not self.entry:
            self.ranks.setRowCount(0)
            self.hint.setText("Every further value makes R² better. The BIC takes that into account: the function with ΔBIC = 0 is the best compromise.")
        self.entry = e
        f = e.result.params.get("fit") if e is not None and e.result else None
        self.busy = True
        self.name.setText(f"<b>{html.escape(e.label)}</b>" if e is not None else "")
        rows = [] if f is None else rc.names(f.shape, f.peaks, f.slope)
        self.table.setRowCount(len(rows))
        for i, (n, u) in enumerate(rows):
            it = QTableWidgetItem(n + (f" ({u})" if u else ""))
            it.setFlags(Qt.ItemIsEnabled)
            self.table.setItem(i, 0, it)
            it = QTableWidgetItem(f"{f.p[i]:.6g}")
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if f.free[i] else Qt.Unchecked)
            self.table.setItem(i, 1, it)
            it = QTableWidgetItem("fixed" if not f.free[i] else "at its limit" if f.err[i] != f.err[i] else f"{f.err[i]:.2g}")
            it.setFlags(Qt.ItemIsEnabled)
            self.table.setItem(i, 2, it)
            own = e.setup is not None and n in e.setup.values and e.setup.values[n][2] is not None
            it = QTableWidgetItem(f"{f.lo[i]:.4g} – {f.hi[i]:.4g}")
            it.setForeground(QColor("#1E2329" if own else "#A0A6AE"))
            self.table.setItem(i, 3, it)
        self.busy = False
        if f is None:
            self.plot.redraw(None, "Open a rocking curve first." if e is None else e.error or "No peak was found in this rocking curve.")
            return
        r = e.result

        def draw(fig):
            w, h = fig.get_size_inches() * 72
            a, b = fig.subplots(2, 1, height_ratios=(3, 1), sharex=True)
            st = replace(pp.SCREEN, **{**self.win.colors(), "axes": {}})
            pp.draw_scan(a, r, st, pp.View(scale=self.win.views["RC"].scale), "fit", (w - 70, h * 0.7 - 40))
            a.set_xlabel("")
            a.tick_params(labelbottom=False)
            b.plot(r.x, f.rest, color=pp.GRAY, lw=0.9, gid="data")
            b.axhline(0, color=pp.INK, lw=0.6)
            pp._dress(b, st, pp.x_label([r], pp.View()), "Residual", nx=6, ny=3)
        self.plot.redraw(draw)

    def edited(self, item):
        f = self.entry.result.params.get("fit") if self.entry is not None and self.entry.result else None
        if self.busy or f is None or item.column() not in (1, 3):
            return
        i = item.row()
        n = rc.names(f.shape, f.peaks, f.slope)[i][0]
        s = self.entry.setup
        if s is None or (s.shape, s.peaks, s.slope) != (f.shape, f.peaks, f.slope):
            s = rc.Setup(f.shape, f.peaks, f.slope)
        on, v, lo, hi = s.values.get(n, (True, None, None, None))
        cell = self.table.item(i, 1)
        if item.column() == 1:
            typed = to_float(cell.text())
            if typed is not None and cell.text().strip() != f"{f.p[i]:.6g}":
                on, v = False, typed
            else:
                on = cell.checkState() == Qt.Checked
                v = None if on else float(f.p[i])
        else:
            x = [to_float(t.replace(",", ".")) for t in re.findall(r"-?\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?", re.sub(r"(?<=[\d\s])[-–](?=[\s\d])", " ", item.text()))]
            lo, hi = x if len(x) == 2 and None not in x and x[0] < x[1] else (None, None)
        s.values[n] = (on, v, lo, hi)
        if s.values[n] == (True, None, None, None):
            del s.values[n]
        self.entry.setup = s if s.values else None
        QTimer.singleShot(0, self.win.recalculate)

    def reset(self):
        if self.entry is not None:
            self.entry.setup = None
            self.win.recalculate()

    def for_all(self):
        if self.entry is not None:
            for e in self.win.active_kind("RC"):
                e.setup = deepcopy(self.entry.setup)
            self.win.recalculate()

    def compare(self):
        f = self.entry.result.params.get("fit") if self.entry is not None and self.entry.result else None
        if f is None:
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            fits = rc.compare(f.x, f.y, [q[:3] for q in f.parts()], f.slope)
        finally:
            QApplication.restoreOverrideCursor()
        self.ranks.setRowCount(len(fits))
        for i, g in enumerate(fits):
            wide = max(g.result(), key=lambda q: q.area).fwhm
            for c, t in enumerate((rc.FUNCTIONS[g.shape][0], f"{wide:.4f}", f"{g.r2:.5f}", f"{g.adjusted:.5f}", f"{g.bic - fits[0].bic:.1f}")):
                it = QTableWidgetItem(t)
                if c:
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.ranks.setItem(i, c, it)
        near = [rc.FUNCTIONS[g.shape][0] for g in fits[1:] if g.bic - fits[0].bic < 6]
        self.hint.setText(f"{rc.FUNCTIONS[fits[0].shape][0]} suits this curve best" + (f"; {' and '.join(near)} {'is' if len(near) == 1 else 'are'} practically as good" if near else "")
                          + ". Double-click a row to use that function.")


class PhiBox(QWidget):
    """Order and names of the layers in the phi scan tab"""
    def __init__(self, win):
        super().__init__()
        self.win, self.busy = win, False
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0)
        v.addWidget(QLabel("Layers from top to bottom. Drag to change the order, double-click to change the name.", wordWrap=True))
        h = QHBoxLayout()
        self.list = QListWidget()
        self.list.setDragDropMode(QAbstractItemView.InternalMove)
        self.list.setFixedHeight(92)
        self.list.model().rowsMoved.connect(lambda *_: QTimer.singleShot(0, self.moved))
        self.list.itemDoubleClicked.connect(lambda *_: self.rename())
        h.addWidget(self.list, 1)
        side = QVBoxLayout()
        for text, fn in (("Up", lambda: self.shift(-1)), ("Down", lambda: self.shift(1)), ("Name…", self.rename)):
            b = QPushButton(text)
            b.clicked.connect(lambda *_, fn=fn: fn())
            side.addWidget(b)
        h.addLayout(side)
        v.addLayout(h)
        h = QHBoxLayout()
        h.addWidget(QLabel("Rotation compared with"))
        self.ref = QComboBox()
        self.ref.activated.connect(self.ref_chosen)
        h.addWidget(self.ref, 1)
        v.addLayout(h)

    def fill(self):
        group = self.win.active_kind("PHI")
        names = [n for n, _ in self.win.legend_items(group)]
        self.busy = True
        at = self.list.currentRow()
        self.list.clear()
        self.ref.clear()
        for e, n in zip(group, names):
            it = QListWidgetItem(n)
            it.setData(Qt.UserRole, self.win.entries.index(e))
            it.setToolTip(str(e.scan.path))
            self.list.addItem(it)
            self.ref.addItem(n, self.win.entries.index(e))
        self.list.setCurrentRow(min(at, self.list.count() - 1))
        if (r := self.win.phi_reference()) is not None:
            self.ref.setCurrentIndex(group.index(r))
        self.busy = False

    def entries(self):
        return [self.win.entries[self.list.item(i).data(Qt.UserRole)] for i in range(self.list.count())]

    def moved(self):
        self.win.phi_order = self.entries()
        self.win.refresh_view()

    def shift(self, way):
        i, order = self.list.currentRow(), self.entries()
        if 0 <= i and 0 <= i + way < len(order):
            order[i], order[i + way] = order[i + way], order[i]
            self.win.phi_order = order
            self.win.refresh_view()
            self.list.setCurrentRow(i + way)

    def rename(self):
        if self.list.currentItem() is not None:
            self.win.edit_legend(self.list.currentItem().data(Qt.UserRole))

    def ref_chosen(self):
        self.win.phi_ref = self.win.entries[self.ref.currentData()]
        self.win.refresh_view()


class ReferenceDialog(QDialog):
    """Lines of known materials for XRD plots."""
    def __init__(self, win):
        super().__init__(win)
        self.setWindowTitle("Reference lines")
        self.resize(430, 520)
        v = QVBoxLayout(self)
        v.addWidget(QLabel("The lines come from usual lattice constants at room temperature. Composition and strain move "
                           "the real peaks, for example in alloys. A name with a surface, such as Si (100), has only the planes "
                           "parallel to it.", wordWrap=True))
        self.list = QListWidget()
        for name, (system, cell, _) in MATERIALS.items():
            it = QListWidgetItem(name)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if name in win.materials else Qt.Unchecked)
            it.setToolTip(f"{system}, " + ", ".join(f"{n} = {x:g} {'°' if n == 'β' else 'Å'}" for n, x in zip(
                {1: "a", 2: "ac", 3: "abc", 4: "abcβ"}[len(cell)], cell)))
            self.list.addItem(it)
        v.addWidget(self.list, 1)
        v.addWidget(QLabel("Own lines: 2θ and name, separated by semicolons"))
        self.own = QLineEdit(win.own_lines, placeholderText="34.42 ZnO 002; 42.91 MgO 200")
        self.own.setToolTip("2θ for Cu Kα1 (1.540593 Å). With another wavelength, XView moves the lines to the right place.")
        v.addWidget(self.own)
        h = QHBoxLayout()
        self.near = QDoubleSpinBox(decimals=2, minimum=0.01, maximum=3, singleStep=0.05, suffix=" °")
        self.near.setValue(win.ref_near)
        self.near.setToolTip("A line is shown if the scan has a peak not farther away than this.\n"
                             "Larger for strained or alloyed films, smaller to tell close peaks apart, for example BFO and STO.")
        h.addWidget(QLabel("Largest distance between line and peak"))
        h.addWidget(self.near)
        h.addStretch(1)
        v.addLayout(h)
        self.all = QCheckBox("Show all lines, also where the scan has no peak")
        self.all.setChecked(win.ref_all)
        self.near.setEnabled(not win.ref_all)
        self.all.toggled.connect(lambda on: self.near.setEnabled(not on))
        v.addWidget(self.all)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        b = bb.addButton("Untick all", QDialogButtonBox.ResetRole)
        b.clicked.connect(lambda: [self.list.item(i).setCheckState(Qt.Unchecked) for i in range(self.list.count())])
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

    def chosen(self):
        items = [self.list.item(i) for i in range(self.list.count())]
        return [i.text() for i in items if i.checkState() == Qt.Checked]


class Calculator(QDialog):
    """Small calculations around XRD and XRR. Every field can be typed; the rest follows."""
    CELLS = {"cubic": "a", "hexagonal": "ac", "tetragonal": "ac"}

    def __init__(self, win, entry):
        super().__init__(win)
        self.setWindowTitle("Calculator")
        self.f = {}
        v = QVBoxLayout(self)
        lam = entry.lam if entry else CU_KA1
        for title, rows in (
                ("Bragg's law", (("lam", "Wavelength", "Å", f"{lam:.6g}"), ("tt", "2θ", "°", "36.05"), ("d", "d", "Å", ""), ("q", "q", "1/Å", ""))),
                ("Lattice constant from this d (or the other way round)",
                 (("hkl", "h k l", "", "0 0 2"), ("a", "a", "Å", ""), ("c", "c", "Å", ""))),
                ("Crystallite size (Scherrer, K = 0.9), at this 2θ", (("w", "FWHM", "°", "0.25"), ("size", "Size", "nm", ""))),
                ("XRR: thickness from two neighboring fringe minima",
                 (("m1", "First minimum, 2θ", "°", "1.20"), ("m2", "Second minimum, 2θ", "°", "1.42"), ("tc", "Critical angle, 2θc", "°", "0.52"),
                  ("t", "Thickness", "nm", ""))),
                ("XRR: density from this critical angle", (("comp", "Composition", "", "Al0.7Sc0.3N"), ("rho", "Density", "g/cm³", "")))):
            box = QGroupBox(title)
            g = QGridLayout(box)
            for r, (key, name, unit, value) in enumerate(rows):
                w = QLineEdit(value)
                w.setMinimumWidth(120)
                w.textEdited.connect(lambda _, k=key: self.changed(k))
                self.f[key] = w
                g.addWidget(QLabel(name), r, 0)
                g.addWidget(w, r, 1)
                g.addWidget(QLabel(unit), r, 2)
            if title.startswith("Lattice"):
                self.system = QComboBox()
                self.system.addItems(list(self.CELLS))
                self.system.setCurrentText("hexagonal")
                self.system.currentIndexChanged.connect(lambda *_: self.changed("hkl"))
                g.addWidget(QLabel("Crystal system"), len(rows), 0)
                g.addWidget(self.system, len(rows), 1)
            g.setColumnMinimumWidth(0, 190)
            g.setColumnMinimumWidth(2, 50)
            v.addWidget(box)
        self.note = QLabel(wordWrap=True)
        v.addWidget(self.note)
        bb = QDialogButtonBox(QDialogButtonBox.Close)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.changed("tt")

    def value(self, key):
        x = to_float(self.f[key].text())
        return x if x is not None and x > 0 else None

    def put(self, key, fn):
        try:
            x = fn()
            text = f"{x:.6g}" if x == x and abs(x) < 1e300 else ""
        except (TypeError, ZeroDivisionError, ValueError, KeyError):
            text = ""
        self.f[key].setText(text)

    def changed(self, key):
        lam, v = self.value("lam"), self.value
        if key == "d":
            self.put("tt", lambda: angle_of(v("d"), lam))
        elif key == "q":
            self.put("tt", lambda: angle_of(6.283185307179586 / v("q"), lam))
        self.note.setText("")
        try:
            hkl = parse_hkl(self.f["hkl"].text())
        except ValueError:
            hkl = None
        system = self.system.currentText()
        two = system != "cubic"
        self.f["c"].setEnabled(two)
        if key in ("a", "c") and hkl:                                     # lattice constants typed: d follows
            cell = (v("a"), v("c")) if two else (v("a"),)
            a_needed, c_needed = any(hkl[:2]) or not two, two and hkl[2]
            cell = tuple(x or 1.0 for x in cell)
            if (v("a") or not a_needed) and (v("c") or not c_needed):
                self.put("d", lambda: spacing(system, cell, hkl))
                self.put("tt", lambda: angle_of(v("d"), lam))
        if key not in ("d",):
            self.put("d", lambda: d_of(v("tt"), lam))
        if key != "q":
            self.put("q", lambda: 6.283185307179586 / v("d"))
        if key not in ("a", "c") and hkl:
            d = v("d")
            if not two:
                self.put("a", lambda: d / spacing("cubic", (1.0,), hkl))
                self.f["c"].setText("")
            elif not any(hkl[:2]):
                self.put("c", lambda: d * abs(hkl[2]))
                self.f["a"].setText("")
            elif not hkl[2]:
                self.put("a", lambda: d / spacing(system, (1.0, 1.0), hkl))
                self.f["c"].setText("")
            else:
                self.note.setText("One d gives a and c only for planes like 0 0 l and h k 0. For others, type a and c to get d.")
        if key == "size":
            self.put("w", lambda: math.degrees(0.09 * lam / (v("size") * math.cos(math.radians(v("tt") / 2)))))
        else:
            self.put("size", lambda: 0.09 * lam / (math.radians(v("w")) * math.cos(math.radians(v("tt") / 2))))

        def thickness():
            s = [math.sqrt(float(q_of(v(k), lam)) ** 2 - float(q_of(v("tc"), lam)) ** 2) for k in ("m1", "m2")]
            return 0.2 * math.pi / abs(s[1] - s[0])
        self.put("t", thickness)
        if key == "rho":
            self.put("tc", lambda: critical_angle(v("rho"), self.f["comp"].text(), lam))
            self.put("t", thickness)
        else:
            self.put("rho", lambda: mass_density(electron_density(v("tc"), lam), self.f["comp"].text()))


class HeaderDialog(QDialog):
    """Everything the diffractometer wrote in the header of one measurement."""
    def __init__(self, win, entry):
        super().__init__(win)
        self.setWindowTitle(f"File header: {entry.label}")
        self.resize(560, 620)
        v = QVBoxLayout(self)
        path = QLabel(str(entry.scan.path), wordWrap=True, textInteractionFlags=Qt.TextSelectableByMouse)
        v.addWidget(path)
        self.search = QLineEdit(placeholderText="Search")
        v.addWidget(self.search)
        meta = list(entry.scan.meta.items())
        self.t = ResultsTable(len(meta), 2)
        self.t.setHorizontalHeaderLabels(["Parameter", "Value"])
        self.t.verticalHeader().hide()
        self.t.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.t.setAlternatingRowColors(True)
        self.t.horizontalHeader().setStretchLastSection(True)
        for r, (k, x) in enumerate(meta):
            self.t.setItem(r, 0, QTableWidgetItem(k))
            self.t.setItem(r, 1, QTableWidgetItem(str(x)))
        self.t.resizeColumnToContents(0)
        v.addWidget(self.t, 1)
        if not meta:
            v.addWidget(QLabel("This file has no header."))
        self.search.textChanged.connect(self.filter)
        bb = QDialogButtonBox(QDialogButtonBox.Close)
        b = bb.addButton("Copy all", QDialogButtonBox.ActionRole)
        b.clicked.connect(lambda: self.t.copy(True))
        bb.rejected.connect(self.reject)
        v.addWidget(bb)

    def filter(self, text):
        for r in range(self.t.rowCount()):
            self.t.setRowHidden(r, not any(text.lower() in self.t.item(r, c).text().lower() for c in (0, 1)))


class ExportDialog(QDialog):
    def __init__(self, win, entries, current):
        super().__init__(win)
        self.setWindowTitle("Export")
        self.win, self.entries = win, entries
        self.current = current if current in entries else entries[0]
        self.groups = {k: win.active_kind(k) for k in KINDS}
        s = win.settings
        root = QHBoxLayout(self)
        left = QVBoxLayout()
        root.addLayout(left)

        parts = [f"{len(group)} {KINDS[k]}" for k, group in self.groups.items() if group]
        box = QGroupBox(f"What to save ({', '.join(parts)})")
        v = QVBoxLayout(box)
        v.setSpacing(2)
        self.checks = {}
        many = len(entries) > 1
        for key, text, on in (("origin_xlsx", "Measured and plotted data for Origin, Excel (.xlsx)", True),
                              ("origin_txt", "Measured and plotted data for Origin, text (.txt)", False),
                              ("results", "Results tables: peaks, thickness, FWHM (CSV)", True),
                              ("each", "Figures per measurement, as shown in the Scan tab", True),
                              ("compare", "Comparison figures: XRD, XRR, rocking curves, phi scans", any(len(g) > 1 for g in self.groups.values())),
                              ("grid", "All measurements in one figure, 3 per row", False),
                              ("csv", "Data and fits, one file per measurement (.csv)", False),
                              ("report", "XRR report for every layer model (PDF, HTML and all curves)", False)):
            c = QCheckBox(text)
            c.setChecked(on)
            if key == "grid" and not many or key == "report" and not any(e.result.model for e in entries):
                c.setEnabled(False)
            self.checks[key] = c
            v.addWidget(c)
        left.addWidget(box)

        box = QGroupBox("Figure format")
        f = QFormLayout(box)
        d = pp.Style()

        def spin(name, default, lo, hi, step, suffix):
            w = QDoubleSpinBox(decimals=1, minimum=lo, maximum=hi, singleStep=step, suffix=suffix)
            w.setValue(float(s.value(f"style/{name}", default)))
            w.valueChanged.connect(lambda *_: self.timer.start(200))
            return w
        self.width = spin("width_mm", d.width_mm, 30, 400, 5, " mm")
        self.height_ = spin("height_mm", d.height_mm, 30, 400, 5, " mm")
        self.label = spin("label_pt", d.label_pt, 4, 40, 1, " pt")
        self.tick = spin("tick_pt", d.tick_pt, 4, 40, 1, " pt")
        self.frame = spin("frame_lw", d.frame_lw, 0.5, 6, 0.5, " pt")
        self.line = spin("line_lw", d.line_lw, 0.5, 6, 0.5, " pt")
        self.symbols = spin("symbols", 100, 20, 400, 10, " %")
        self.symbols.setDecimals(0)
        self.symbols.setToolTip("100 %: the size that was set in Graph properties.")
        self.dpi = QSpinBox(minimum=72, maximum=1000, singleStep=100, suffix=" dpi")
        self.dpi.setValue(int(s.value("style/dpi", d.dpi)))
        saved = str(s.value("style/formats", d.fmt)).split(",")
        self.fmt = {}
        types = QWidget()
        tg = QGridLayout(types)
        tg.setContentsMargins(0, 0, 0, 0)
        for i, (name, key, tip) in enumerate((
                ("TIFF", "tiff", ""), ("JPG", "jpg", ""), ("PNG", "png", ""),
                ("PDF", "pdf", "Vector, can be edited"), ("SVG", "svg", "Vector, can be edited"),
                ("PowerPoint", "pptx", "One .pptx file with all figures"))):
            c = QCheckBox(name)
            c.setToolTip(tip)
            c.setChecked(key in saved)
            self.fmt[key] = c
            tg.addWidget(c, i // 3, i % 3)

        def pair(a, b):
            w = QWidget()
            h = QHBoxLayout(w)
            h.setContentsMargins(0, 0, 0, 0)
            h.addWidget(a)
            h.addWidget(b)
            return w
        for name, w in (("Width, height", pair(self.width, self.height_)),
                        ("Text: labels, numbers", pair(self.label, self.tick)),
                        ("Lines: frame, curves", pair(self.frame, self.line)),
                        ("Symbols", self.symbols), ("Resolution", self.dpi), ("File types", types)):
            f.addRow(name, w)
        b = QPushButton("Reset to defaults")
        b.clicked.connect(self.reset)
        f.addRow("", b)
        left.addWidget(box)

        box = QGroupBox("Save in")
        h = QHBoxLayout(box)
        self.folder = QLineEdit(str(self.current.scan.path.parent / "Results"))
        self.folder.setMinimumWidth(320)
        b = QPushButton("Browse…")
        b.clicked.connect(self.browse)
        h.addWidget(self.folder, 1)
        h.addWidget(b)
        left.addWidget(box)
        left.addStretch(1)
        bb = QDialogButtonBox(QDialogButtonBox.Cancel)
        ok = bb.addButton("Export", QDialogButtonBox.AcceptRole)
        ok.setDefault(True)
        ok.setObjectName("primary")
        bb.accepted.connect(self.go)
        bb.rejected.connect(self.reject)
        left.addWidget(bb)

        right = QGroupBox("Preview")
        rv = QVBoxLayout(right)
        self.which = QComboBox()
        self.which.addItem(pp.shorten(self.current.label, 60), "scan")
        for k, group in self.groups.items():
            if group:
                self.which.addItem(f"Comparison, {KINDS[k]}", k)
        self.which.setCurrentIndex(max(0, self.which.findData(TABS[win.tabs.currentIndex()][0])))
        self.which.currentIndexChanged.connect(lambda *_: self.preview())
        rv.addWidget(self.which)
        self.pic = QLabel(alignment=Qt.AlignCenter)
        self.pic.setMinimumSize(620, 420)
        self.pic.setStyleSheet("background:#E3E6EA")
        rv.addWidget(self.pic, 1)
        root.addWidget(right, 1)
        self.timer = QTimer(self, singleShot=True)
        self.timer.timeout.connect(self.preview)
        self.preview()

    def style_(self):
        return pp.Style(self.width.value(), self.height_.value(), self.label.value(), self.tick.value(),
                        self.frame.value(), self.line.value(), self.dpi.value(), small=self.symbols.value() / 100, **self.win.colors())

    def reset(self):
        d = pp.Style()
        for w, v in ((self.width, d.width_mm), (self.height_, d.height_mm), (self.label, d.label_pt),
                     (self.tick, d.tick_pt), (self.frame, d.frame_lw), (self.line, d.line_lw), (self.symbols, 100), (self.dpi, d.dpi)):
            w.setValue(v)
        for k, c in self.fmt.items():
            c.setChecked(k == d.fmt)

    def compare(self, kind, st):
        group = self.groups[kind]
        if kind == "PHI":
            return pp.phi_figure(self.win.legend_items(group), st, self.win.view(kind), self.win.looks(group))
        return pp.compare_figure(self.win.legend_items(group), st, self.win.view(kind), self.win.looks(group))

    def preview(self):
        st, key, e = self.style_(), self.which.currentData(), self.current
        figs = [pp.scan_figure(e.result, st, self.win.view(e.kind), p, e.mark) for p in self.win.parts(e.kind, e)] if key == "scan" else [self.compare(key, st)]
        # separate figures are shown next to each other with a gap, because they are separate files
        gap = 10
        w, h = figs[0].get_size_inches()
        dpi = min((600 - gap * (len(figs) - 1)) / (w * len(figs)), 400 / h)
        pics = []
        for fig in figs:
            canvas = FigureCanvasAgg(fig)
            fig.set_dpi(dpi)
            canvas.draw()
            buf = canvas.buffer_rgba()
            pics.append(QImage(bytes(buf), buf.shape[1], buf.shape[0], buf.shape[1] * 4,
                               QImage.Format_RGBA8888).copy())
        sheet = QPixmap(sum(p.width() for p in pics) + gap * (len(pics) - 1), pics[0].height())
        sheet.fill(Qt.transparent)
        painter, x0 = QPainter(sheet), 0
        for p in pics:
            painter.drawImage(x0, 0, p)
            x0 += p.width() + gap
        painter.end()
        self.pic.setPixmap(sheet)

    def browse(self):
        d = QFileDialog.getExistingDirectory(self, "Save in", str(Path(self.folder.text()).parent))
        if d:
            self.folder.setText(d)

    def go(self):
        st, win = self.style_(), self.win
        on = {k: c.isChecked() for k, c in self.checks.items()}
        formats = [k for k, c in self.fmt.items() if c.isChecked()]
        if not any(on.values()):
            QMessageBox.information(self, APP, "Tick at least one thing to save.")
            return
        if any(on[k] for k in ("each", "compare", "grid")) and not formats:
            QMessageBox.information(self, APP, "Tick at least one file type for the figures.")
            return
        out = Path(self.folder.text().strip())
        # unique, filesystem-safe names, also when two folders hold the same file name
        names, seen = [], set()
        for e in self.entries:
            base = re.sub(r'[<>:"/\\|?*]', "_", e.label)
            n, k = base, 2
            while n.lower() in seen:
                n, k = f"{base}_{k}", k + 1
            seen.add(n.lower())
            names.append(n)
        views = {k: win.view(k) for k in KINDS}
        short = {"XRD": "XRD", "XRR": "XRR", "RC": "Rocking_curves", "PHI": "Phi_scans"}

        jobs = []                    # ([file names], function)
        slides = fx.Slides() if "pptx" in formats else None

        def data(name, fn):
            jobs.append(([name], lambda: fn(out / name)))

        def figure(name, title, make):
            files = [f"{name}.{x}" for x in formats if x != "pptx"]

            def job():
                pic = fx.Picture(make(), st.dpi)
                for f in files:
                    pic.save(out / f, f.rsplit(".", 1)[1])
                if slides:
                    slides.add(title, pic)
            jobs.append((files, job))

        if on["origin_xlsx"] or on["origin_txt"]:
            tables = fx.origin_tables({k: win.legend_items(g) for k, g in self.groups.items()}, views)
            if on["origin_xlsx"]:
                data("Origin_data.xlsx", lambda p: fx.save_origin_xlsx(tables, p))
            if on["origin_txt"]:
                for sheet, columns in tables:
                    data(f"Origin_{sheet}.txt", lambda p, c=columns: fx.save_origin_txt(c, p))
        if on["results"]:
            for k, group in self.groups.items():
                if group:
                    data(f"{short[k]}_results.csv", lambda p, k=k, g=group: save_table(k, [(pp.flat(n), e.scan, e.result) for e, (n, _) in zip(g, win.legend_items(g))] if k == "PHI" else
                                                                                       [(e.label, e.scan, e.result) for e in g], p))
            if cif := [[p.name, e.label, *row] for p in win.phases if p.use for e in self.groups["XRD"] for row in win.compare_rows(p, e, 0.7)]:
                data("CIF_comparison.csv", lambda p: xc.save_comparison(cif, p))
            fitted = [(e.label, e.result.model) for e in self.groups["XRR"] if e.result.model]
            if turns := win.rotations():
                data("Phi_scans_rotation.csv", lambda p: xp.save_rotations(turns, p))
            if fitted:
                data("XRR_layer_models.csv", lambda p: xm.save_models(fitted, p))
        for n, e in zip(names, self.entries):
            if on["csv"]:
                data(f"{n}_data_and_fits.csv", lambda p, e=e: fx.save_csv(fx.scan_columns(e.label, e.result), p))
            if on["each"]:
                parts = win.parts(e.kind, e)
                for part in parts:
                    tail = {"gauss": "_gauss_fit", "fft": "_thickness", "depth": "_density_profile"}.get(part, "")
                    figure(f"{n}{tail}", e.legend, lambda e=e, part=part: pp.scan_figure(e.result, st, views[e.kind], part, e.mark))
            if on["report"] and e.result.model:
                jobs.append(([f"{n}_XRR_report"], lambda e=e: win.write_report(e, out, quiet=True)))
        if on["compare"]:
            for k, group in self.groups.items():
                if group:
                    figure(f"Compare_{short[k]}", f"Comparison, {KINDS[k]}", lambda k=k: self.compare(k, st))
        if on["grid"]:
            items = [(pp.shorten(e.legend, 44), e.result, e.mark) for e in self.entries]
            pages = [items[i:i + 12] for i in range(0, len(items), 12)]
            for i, page in enumerate(pages, 1):
                tail = f"_{i}" if len(pages) > 1 else ""
                figure(f"All{tail}", f"All measurements{tail.replace('_', ' ')}", lambda page=page: pp.grid_figure(page, st, views))
        if slides and any(on[k] for k in ("each", "compare", "grid")):
            data("Figures.pptx", slides.save)

        files = [f for fs, _ in jobs for f in fs]
        exist = [f for f in files if (out / f).exists()]
        if exist and QMessageBox.question(
                self, APP, f"{len(exist)} file(s) with the same name are already in this folder, "
                f"for example {exist[0]}.\n\nReplace them?") != QMessageBox.Yes:
            return
        prog = QProgressDialog("Saving…", "Stop", 0, len(jobs), self)
        prog.setWindowModality(Qt.WindowModal)
        prog.setMinimumDuration(400)
        done = 0
        try:
            out.mkdir(parents=True, exist_ok=True)
            for i, (fs, job) in enumerate(jobs):
                prog.setLabelText(f"Saving {fs[0]}" if fs else "Drawing figures for PowerPoint")
                prog.setValue(i)
                QApplication.processEvents()
                if prog.wasCanceled():
                    break
                job()
                done += len(fs)
        except MemoryError:
            prog.close()
            QMessageBox.warning(self, APP, f"Saved {done} of {len(files)} files, then ran out of memory.\n\n"
                                "Choose a lower resolution or tick fewer measurements.")
            return
        except (OSError, ValueError, ImportError) as err:
            prog.close()
            QMessageBox.warning(self, APP, f"Saved {done} of {len(files)} files, then stopped:\n\n{err}\n\n"
                                "If the file is open in Excel or another program, close it and try again.")
            return
        prog.setValue(len(jobs))
        for k in ("width_mm", "height_mm", "label_pt", "tick_pt", "frame_lw", "line_lw", "dpi"):
            self.win.settings.setValue(f"style/{k}", getattr(st, k))
        self.win.settings.setValue("style/symbols", self.symbols.value())
        self.win.settings.setValue("style/formats", ",".join(formats))
        self.win.exported(out, done)
        self.accept()



class Main(QMainWindow):
    def __init__(self, settings=None):
        super().__init__()
        self.net = None                       # connection for the update check, made when needed
        self.settings = settings or QSettings(APP, APP)
        self.entries: list[Entry] = []
        self.busy = False
        self.axis = {}              # axis name: pp.Axis, only the ones changed by the user
        self.marks = read_marks(self.settings.value("marks", ""))      # kind of plot: pp.Mark, only the ones changed by the user
        self.model_dialog = None
        try:
            self.user_palettes = json.loads(self.settings.value("palettes", "") or "{}")
            ColorPopup.recent = json.loads(self.settings.value("recent", "") or "[]")
            saved = json.loads(self.settings.value("views", "") or "{}")
            known = [n for m in json.loads(self.settings.value("materials", "") or "[]") for n in OLD_NAMES.get(m, (m,))]
            self.materials = [m for m in known if m in MATERIALS]
            for n, v in json.loads(self.settings.value("axes", "") or "{}").items():
                self.axis[n] = pp.Axis(None, None, None, *v)
        except (ValueError, TypeError, AttributeError):
            self.user_palettes, saved, self.materials = {}, {}, []
        self.own_lines = str(self.settings.value("own_lines", "") or "")
        self.ref_near = to_number(self.settings.value("ref_near", 0.3)) or 0.3
        self.ref_all = self.settings.value("ref_all", "false") in (True, "true")
        self.smooth = {}                                     # {kind: Smoothing}
        self.phi_order, self.phi_ref = [], None              # chosen by hand
        self.phases = []                                     # crystal structures from the user's CIF files
        self.panels = {}
        self.views = {}
        for kind, view in FIRST_VIEWS.items():
            known = {k: v for k, v in (saved.get(kind) or {}).items() if k in VIEW_KEYS and type(v) in (type(getattr(view, k)), int, float)}
            self.views[kind] = replace(view, **known)
        self.setWindowTitle(f"{APP} {VERSION}")
        self.setAcceptDrops(True)
        self.setWindowIcon(QIcon(str(HERE / "xview.ico")))
        room = QApplication.primaryScreen().availableGeometry()
        self.resize(min(1480, room.width() - 20), min(860, room.height() - 50))

        # ---- left: files, type and wavelength, options
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(10, 10, 6, 10)
        row = QHBoxLayout()
        b_open = QPushButton("Open files…")
        b_open.clicked.connect(self.open_dialog)
        self.b_remove = QPushButton("Remove")
        self.b_remove.setToolTip("Take the selected rows off the list. The files themselves are not touched.")
        self.b_remove.clicked.connect(self.remove)
        self.b_export = QPushButton("Export…")
        self.b_export.setObjectName("primary")
        self.b_export.clicked.connect(self.export)
        self.b_origin = QPushButton("Open in Origin")
        self.b_origin.setToolTip("Draw the visible plot in Origin, with its data in a workbook.\nNeeds Origin 2021 or later on this computer.")
        self.b_origin.clicked.connect(self.open_in_origin)
        self.origin = None                    # the helper while it works
        row.addWidget(b_open)
        row.addWidget(self.b_remove)
        row.addStretch(1)
        row.addWidget(self.b_origin)
        row.addWidget(self.b_export)
        lv.addLayout(row)

        self.files = QTableWidget(0, 6)
        self.files.setWordWrap(False)
        self.files.setHorizontalHeaderLabels(["Measurement", "Type", "Wavelength\n(Å)", "Range\n(°)", "Status", "Color"])
        self.files.verticalHeader().hide()
        self.files.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.files.setAlternatingRowColors(True)
        self.files.setTextElideMode(Qt.ElideMiddle)
        hh = self.files.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.Interactive)
        self.files.setColumnWidth(0, 190)
        for c in (1, 2, 3, 4):
            hh.setSectionResizeMode(c, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(5, QHeaderView.Fixed)
        self.files.setColumnWidth(5, 48)
        hh.moveSection(5, 1)            # shown next to the name
        self.files.setIconSize(QSize(28, 14))
        self.files.cellClicked.connect(lambda r, c: self.color_menu([r], r) if c == 5 else None)
        self.files.setContextMenuPolicy(Qt.CustomContextMenu)
        self.files.customContextMenuRequested.connect(self.row_menu)
        self.files.itemChanged.connect(self.cell_edited)
        self.files.itemSelectionChanged.connect(self.selection_changed)
        lv.addWidget(self.files, 1)

        self.kind_box = QComboBox()
        self.kind_box.addItem("Keep", "")
        for key, name in KINDS.items():
            self.kind_box.addItem(name, key)
        self.kind_box.setToolTip("XView finds the type from the scan axis, the angle range and the file name.\nChange it here if it is wrong.")
        self.lam_box = QComboBox(editable=True)
        self.lam_box.addItem("")
        for name, (a1, _) in WAVELENGTHS.items():
            self.lam_box.addItem(f"{name} Kα1  {a1:g}")
        self.lam_box.lineEdit().setPlaceholderText("Keep")
        self.lam_box.setToolTip("Choose an X-ray tube or type a wavelength in Å.")
        self.shape = QComboBox()
        for key, name in SHAPES.items():
            self.shape.addItem(name, key)
        self.shape.setToolTip("Shape of the fitted peaks. Rocking curves have their own functions.")
        self.limit = QDoubleSpinBox(decimals=0, minimum=2, maximum=1000, singleStep=1, suffix=" × noise")
        self.limit.setToolTip("A peak must stand out this much from the noise")
        self.rc_peaks = QComboBox()
        self.rc_peaks.addItem("One peak", 1)
        self.rc_peaks.addItem("Two peaks", 2)
        self.rc_peaks.setToolTip("Two peaks: for a narrow peak on a broad one. Both widths are given.")
        self.rc_shape = QComboBox()
        for key, (name, *_) in rc.FUNCTIONS.items():
            self.rc_shape.addItem(name, key)
        self.rc_shape.setCurrentIndex(max(0, self.rc_shape.findData(self.settings.value("rc_shape", "pv"))))
        self.rc_slope = QCheckBox("Sloping background instead of a constant one")
        self.align = QDoubleSpinBox(decimals=3, minimum=0, maximum=170, singleStep=0.01, suffix=" °")
        self.align.setSpecialValueText("Off")
        self.align.setToolTip("XRD: move every scan so that its peak near this 2θ sits exactly there,\nfor example a known substrate peak. 0 = off.")
        self.width_ = QDoubleSpinBox(decimals=3, minimum=0, maximum=2, singleStep=0.01, suffix=" °")
        self.width_.setSpecialValueText("Ignore")
        self.width_.setToolTip("XRD: peak width of the diffractometer itself, for example of a thick single crystal.\n"
                               "It is taken off in squares before the crystallite size is calculated.")
        self.r_min = QDoubleSpinBox(decimals=2, minimum=0, maximum=20, singleStep=0.1, suffix=" °")
        self.r_max = QDoubleSpinBox(decimals=2, minimum=0, maximum=20, singleStep=0.1, suffix=" °")
        for w, name in ((self.r_min, "start"), (self.r_max, "end")):
            w.setSpecialValueText("Auto")
            w.setToolTip(f"XRR: {name} of the 2θ range used for the thickness")
        pair = QWidget()
        h = QHBoxLayout(pair)
        h.setContentsMargins(0, 0, 0, 0)
        h.addWidget(self.r_min)
        h.addWidget(QLabel("to"))
        h.addWidget(self.r_max)
        self.limit.setValue(5)
        self.background = QCheckBox("Subtract background")
        self.background.setToolTip("XRD only")
        self.ka2 = QCheckBox("Kα2 in the beam")
        self.ka2.setToolTip("XRD without a monochromator: every peak is fitted together with its Kα2 partner of half the height.")
        self.cps = QCheckBox("Counts per second")
        self.cps.setToolTip("Divide the counts by the time per point, if the file gives it")
        self.width_.setValue(float(to_number(self.settings.value("instrument", 0)) or 0))
        for w, key in ((self.ka2, "ka2"), (self.cps, "cps")):
            w.setChecked(self.settings.value(key, "false") in (True, "true"))
        for w in (self.limit, self.align, self.width_, self.r_min, self.r_max):
            w.setKeyboardTracking(False)
            w.valueChanged.connect(self.recalculate)
        for w in (self.background, self.ka2, self.cps, self.rc_slope):
            w.toggled.connect(self.recalculate)
        for w in (self.shape, self.rc_peaks, self.rc_shape):
            w.currentIndexChanged.connect(self.recalculate)
        # the quick settings change with the type of data
        self.box = QGroupBox()
        g = QVBoxLayout(self.box)

        def line(*things):
            w = QWidget()
            h = QHBoxLayout(w)
            h.setContentsMargins(0, 0, 0, 0)
            for t in things:
                h.addWidget(QLabel(t) if isinstance(t, str) else t)
            h.addStretch(1)
            g.addWidget(w)
            return w

        def button(text, fn, tip=""):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(lambda *_: fn())
            return b
        self.phi_box = PhiBox(self)
        g.addWidget(self.phi_box)
        self.rc_now = QLabel()
        self.quick = {
            "XRD": [line("Align peak to", self.align), line(button("Peaks and baseline…", lambda: self.panel(PeaksPanel)), button("Smoothing…", lambda: self.panel(SmoothPanel)))],
            "XRR": [line("Thickness from 2θ", pair), line(button("Layer model…", self.open_model, "Fit thickness, density and roughness of every layer"),
                                                          button("Smoothing…", lambda: self.panel(SmoothPanel)))],
            "RC": [line(self.rc_now), line(button("Rocking curve fit…", self.open_rocking, "Function, fixed values, limits, comparison of functions"),
                                           button("Smoothing…", lambda: self.panel(SmoothPanel)))],
            "PHI": [self.phi_box, line(button("Peaks and baseline…", lambda: self.panel(PeaksPanel)), button("Smoothing…", lambda: self.panel(SmoothPanel)))]}
        self.hidden_on = QLabel(wordWrap=True)                        # settings that are not visible here but change the results
        self.hidden_on.setStyleSheet("color:#8A5A00")
        g.addWidget(self.hidden_on)
        lv.addWidget(self.box)

        # ---- right: plots over results
        self.show_xrr = QComboBox()
        for name, key in (("Curve and thickness spectrum", "fit|fft"), ("Curve only", "fit"), ("Thickness spectrum only", "fft"),
                          ("Curve and layer model", "fit|depth"), ("Density profile only", "depth")):
            self.show_xrr.addItem(name, key)
        self.show_rc = QComboBox()
        for name, key in (("Gauss fit and chosen shape, two plots", "gauss|fit"), ("Chosen shape only", "fit"), ("Gauss fit only", "gauss")):
            self.show_rc.addItem(name, key)
        self.scale = QComboBox()
        self.x_axis = QComboBox()
        self.x_axis.setToolTip("What the x axis shows")
        for w in (self.show_xrr, self.show_rc, self.scale, self.x_axis):
            w.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.norm = QCheckBox("Normalize")
        self.norm.setToolTip("Divide every curve by its highest value")
        self.offset = QDoubleSpinBox(decimals=2, minimum=0, maximum=20, singleStep=0.1)
        self.offset.setSpecialValueText("None")
        self.offset.setToolTip("Distance between the curves: decades on a log scale, full heights on a linear one")
        self.offset.setKeyboardTracking(False)
        self.offset_label = QLabel("Offset")
        self.fit_on = QCheckBox("Fit")
        self.fit_on.setToolTip("Show the fitted curves and the values from the fit")
        self.labels = QCheckBox("Peak labels")
        self.labels.setToolTip("Write the position at every peak")
        self.b_refs = QPushButton("Reference lines…")
        self.b_refs.setToolTip("Mark the peaks of known materials")
        self.b_refs.clicked.connect(self.edit_references)
        self.b_cif = QPushButton("CIF…")
        self.b_cif.setToolTip("Compare the scans with your own CIF files")
        self.b_cif.clicked.connect(lambda: self.panel(CifPanel))
        self.tabs = QTabWidget()
        self.plots = {}
        for key, name in TABS:
            self.plots[key] = Plot()
            self.tabs.addTab(self.plots[key], name)
        self.tabs.currentChanged.connect(self.tab_changed)
        self.fit = QTimer(self, singleShot=True, interval=150)
        self.fit.timeout.connect(lambda: TABS[self.tabs.currentIndex()][0] != "all" and self.refresh_plot())
        for key in ("scan", *KINDS):
            self.plots[key].canvas.mpl_connect("resize_event", lambda *_: self.fit.start())
        for key, plot in self.plots.items():
            if key != "all":
                plot.allow_edit(self.edit_text)
        self.plots["scan"].canvas.mpl_connect("button_press_event", self.plot_clicked)
        corner = QWidget()
        ch = QHBoxLayout(corner)
        ch.setContentsMargins(0, 2, 6, 2)
        row2 = QWidget()
        ch2 = QHBoxLayout(row2)
        ch2.setContentsMargins(0, 0, 6, 2)
        ch2.addStretch(1)
        self.b_model = QPushButton("Layer model…")
        self.b_model.setToolTip("Fit thickness, density and roughness of every layer")
        self.b_model.clicked.connect(self.open_model)
        for w in (self.b_model, self.show_xrr, self.show_rc, self.scale, self.x_axis):
            ch.addWidget(w)
        self.pal = QComboBox()
        self.pal.setIconSize(QSize(76, 16))
        self.pal.setFixedWidth(165)
        self.pal.view().setMinimumWidth(220)
        self.pal.setMaxVisibleItems(32)
        self.pal.setToolTip("Colors for the curves in this plot, in the order of the file list.\n"
                            "To color one curve yourself, click its color in the file list.")
        self.spread = QCheckBox("Spread")
        self.spread.setToolTip("On: space the colors evenly over the whole palette (good for a series, e.g. temperature).\n"
                               "Off: take the colors one after the other.")
        self.reverse = QCheckBox("Reverse")
        self.c_data = ColorButton(self, "data_color", "Data", "Color of the measured curve")
        self.c_fit = ColorButton(self, "fit_color", "Fit", "Color of the fit")
        for w in (self.norm, self.offset_label, self.offset, self.fit_on, self.labels, self.b_refs, self.b_cif):
            ch2.addWidget(w)
        self.fill_palettes(self.settings.value("palette", "Default"))
        self.spread.setChecked(self.settings.value("spread", "false") in (True, "true"))
        self.reverse.setChecked(self.settings.value("reverse", "false") in (True, "true"))
        self.pal.activated.connect(self.palette_chosen)
        for w in (self.spread, self.reverse):
            w.toggled.connect(self.colors_changed)
        self.controls, self.controls2 = corner, row2        # moved into the visible tab
        self.graph = GraphDialog(self)                      # takes the fields for the colors
        for p in self.plots.values():
            p.bar.properties.connect(self.open_graph)
        self.shown_view = self.shown_for = None
        for w in (self.scale, self.x_axis):
            w.currentIndexChanged.connect(self.view_changed)
        for w in (self.norm, self.fit_on, self.labels):
            w.toggled.connect(self.view_changed)
        self.offset.valueChanged.connect(self.view_changed)
        for w in (self.show_xrr, self.show_rc):
            w.currentIndexChanged.connect(self.refresh_plot)

        bottom = QWidget()
        bv = QVBoxLayout(bottom)
        bv.setContentsMargins(0, 4, 0, 0)
        self.note = QLabel(wordWrap=True, textInteractionFlags=Qt.TextSelectableByMouse)
        self.note.setObjectName("note")
        bv.addWidget(self.note)
        self.table = ResultsTable(0, 1)
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        bv.addWidget(self.table, 1)
        cr = QHBoxLayout()
        b = QPushButton("Copy table")
        b.setToolTip("Copy all results, ready to paste into Origin or Excel.")
        b.clicked.connect(lambda: (self.table.copy(True), self.statusBar().showMessage("Results copied", 4000)))
        cr.addStretch(1)
        cr.addWidget(b)
        bv.addLayout(cr)

        vs = QSplitter(Qt.Vertical)
        vs.addWidget(self.tabs)
        vs.addWidget(bottom)
        vs.setSizes([590, 240])
        vs.setCollapsible(0, False)
        hs = QSplitter()
        hs.addWidget(left)
        hs.addWidget(vs)
        hs.setSizes([588, 892])
        hs.setStretchFactor(1, 1)
        hs.setCollapsible(0, False)
        self.setCentralWidget(hs)
        act = QAction(self, shortcut=QKeySequence.Delete)
        act.setShortcutContext(Qt.WidgetShortcut)
        act.triggered.connect(self.remove)
        self.files.addAction(act)
        self.statusBar()
        self.build_menus()
        self.rebuild()

    # ---- menus ----------------------------------------------------------
    def build_menus(self):
        # the green strip sits above the menus
        bar = QMenuBar()
        self.strip = TitleStrip(self.windowIcon())
        top = QWidget()
        v = QVBoxLayout(top)
        v.setContentsMargins(0, 0, 0, 0)
        v.setSpacing(0)
        v.addWidget(self.strip)
        v.addWidget(bar)
        self.setMenuWidget(top)

        def add(menu, text, fn, key=None, tip=""):
            a = menu.addAction(text)
            a.triggered.connect(lambda *_: fn())
            if key:
                a.setShortcut(key)
            a.setStatusTip(tip)
            return a
        m = bar.addMenu("&File")
        self.a_export = add(m, "&Export…", self.export, QKeySequence.Save, "Figures, data for Origin, PowerPoint, results table")
        self.a_origin = add(m, "Open in &Origin", self.open_in_origin, "Ctrl+Shift+G", "The visible plot as a graph in Origin, with its data in a workbook")
        m.addSeparator()
        self.a_remove = add(m, "&Remove selected from list", self.remove, None, "The files themselves are not touched")
        self.a_clear = add(m, "Remove &all from list", self.remove_all, None, "The files themselves are not touched")
        m.addSeparator()
        add(m, "E&xit", self.close, QKeySequence.Quit)

        m = bar.addMenu("&Import")
        add(m, "&Files…", self.open_dialog, QKeySequence.Open, "XRD, XRR, rocking curve and phi scan files of any diffractometer")
        add(m, "F&older…", self.open_folder, "Ctrl+Shift+O", "All measurement files in one folder")
        add(m, "&Crystal structure (CIF)…", self.open_cif, "Ctrl+Shift+F", "Compare XRD scans with your own CIF files")
        self.m_recent = m.addMenu("&Recent files")
        self.m_recent.aboutToShow.connect(self.fill_recent)
        m = bar.addMenu("&Edit")
        self.a_copy = add(m, "Copy results &table", lambda: self.table.copy(True), "Ctrl+Shift+C", "Ready to paste into Origin or Excel")
        self.a_copyplot = add(m, "Copy &plot as picture", self.copy_plot, "Ctrl+Shift+P", "The visible plot, at 300 dpi")
        m.addSeparator()
        self.a_legend = add(m, "&Legend text…", lambda: self.edit_legend(self.selected()[0]))
        self.a_color = add(m, "&Color of selected…", lambda: self.color_menu(self.selected(), self.selected()[0]))
        add(m, "All colors from pale&tte", self.reset_colors)

        m = bar.addMenu("&View")
        group = QActionGroup(self)
        self.a_tabs = []
        for i in range(self.tabs.count()):
            a = add(m, self.tabs.tabText(i), lambda i=i: self.tabs.setCurrentIndex(i), f"Ctrl+{i + 1}")
            a.setCheckable(True)
            group.addAction(a)
            self.a_tabs.append(a)
        self.tabs.currentChanged.connect(lambda i: self.a_tabs[i].setChecked(True))
        self.a_tabs[self.tabs.currentIndex()].setChecked(True)
        m.addSeparator()
        self.a_graph = add(m, "&Graph properties…", self.open_graph, "Ctrl+G", "Line, scatter or line + symbol, the symbols and their size, colors and axes")
        self.a_axes = add(m, "&Axes…", self.open_axes, "Ctrl+Shift+A", "Titles, ranges and ticks")
        add(m, "All axes a&utomatic", self.reset_axes)
        add(m, "Reset &zoom", lambda: self.visible_plot().bar.home(), "Ctrl+0")
        add(m, "&Reference lines…", self.edit_references, "Ctrl+R", "Mark the peaks of known materials")

        m = bar.addMenu("&Analysis")
        add(m, "&Peaks and baseline…", lambda: self.panel(PeaksPanel), "Ctrl+B", "Peak sensitivity, peak shape, background, area of a peak")
        self.a_peaks = add(m, "Find peaks &automatically again", self.reset_peaks, None, "Undo the peaks you added or removed in the selected scan")
        m.addSeparator()
        self.a_rocking = add(m, "&Rocking curve fit…", self.open_rocking, "Ctrl+J", "Function, fixed values, limits, comparison of functions")
        self.a_model = add(m, "XRR &layer model…", self.open_model, "Ctrl+L", "Fit thickness, density and roughness of every layer")
        self.a_report = add(m, "XRR rep&ort…", self.save_report, "Ctrl+Shift+R", "Report of the fitted layer model with drawings and all curves")
        m.addSeparator()
        add(m, "&Compare with CIF…", lambda: self.panel(CifPanel), "Ctrl+F", "Calculated patterns of your own CIF files below the XRD scans")
        add(m, "&Z scan (beam height)…", lambda: self.panel(ZPanel), None, "Middle of the fall or top of the hill, and the beam height for XRR")
        m.addSeparator()
        add(m, "&Smoothing…", lambda: self.panel(SmoothPanel), "Ctrl+M", "Moving average, Savitzky-Golay or Gauss")

        m = bar.addMenu("&Tools")
        add(m, "&Calculator…", self.open_calculator, "Ctrl+K", "2θ, d and q, lattice constant, crystallite size, thickness, density")
        self.a_header = add(m, "File &header…", lambda: HeaderDialog(self, self.current()).exec(), "Ctrl+I",
                            "All settings and values the diffractometer wrote in the selected file")

        m = bar.addMenu("&Settings")
        add(m, "&Type and wavelength…", lambda: self.panel(KindPanel), "Ctrl+T", "If XView took a file for the wrong type, or the file has no wavelength")
        add(m, "&Diffractometer…", lambda: self.panel(MachinePanel), None, "Instrument width, Kα2, counts per second")
        add(m, "My &palettes…", self.edit_palettes)
        m.addSeparator()
        add(m, "&Reset all settings…", self.reset_settings)

        m = bar.addMenu("&Help")
        add(m, "User &manual (PDF)", self.open_manual, None, "Step by step, with pictures. For reading and printing")
        add(m, "&User guide", lambda: self.open_guide(), QKeySequence.HelpContents)
        add(m, "How the &values are calculated", lambda: self.open_guide("Calculations"))
        add(m, "Which &files can be opened", lambda: self.open_guide("Files"))
        add(m, "&Keyboard shortcuts", self.show_shortcuts)
        m.addSeparator()
        self.a_update = add(m, "&Check for updates…", self.check_updates)
        self.a_auto = add(m, "Check for updates at the &start", self.set_auto_update, None, "Once a day. Sends nothing about you or your measurements")
        self.a_auto.setCheckable(True)
        self.a_auto.setChecked(self.settings.value("auto_update", "true") in (True, "true"))
        add(m, "&Report a problem", lambda: QDesktopServices.openUrl(QUrl(f"{SOURCE}/issues")))
        self.a_origin_log = add(m, "Details of the last plot in &Origin…", self.show_origin_log, None, "What XView asked Origin to do. Useful when a plot looks wrong")
        self.a_origin_log.setEnabled(False)
        add(m, "&Licenses", self.show_licenses)
        add(m, f"&About {APP}", self.about)
        self.menus = bar

    def show_title(self):
        """File, folder and program name, in the window title and in the green strip."""
        cur = self.current()
        name = f"{APP} {VERSION} {'64' if sys.maxsize > 2 ** 32 else '32'}-bit"
        if cur is not None:
            name = f"{cur.scan.path.name} - {cur.scan.path.parent} - {name}"
        self.setWindowTitle(name)
        self.strip.set_text(name)

    def showEvent(self, e):
        super().showEvent(e)
        # Windows 11 can color the title bar itself, so a second strip is not needed there
        self.strip.setVisible(not color_title_bar(self, STRIP, "#FFFFFF"))

    def sync_menus(self):
        self.show_title()
        cur = self.current()
        for a in (self.a_remove, self.a_legend, self.a_color, self.a_header):
            a.setEnabled(cur is not None)
        self.a_peaks.setEnabled(cur is not None and bool(cur.add or cur.hide))
        self.a_model.setEnabled(any(e.kind == "XRR" for e in self.entries))
        self.a_rocking.setEnabled(any(e.kind == "RC" for e in self.entries))
        self.a_report.setEnabled(any(e.result and e.result.model for e in self.entries))
        self.a_export.setEnabled(self.b_export.isEnabled())
        self.a_origin.setEnabled(self.b_origin.isEnabled())
        self.a_clear.setEnabled(bool(self.entries))
        self.a_copy.setEnabled(self.table.rowCount() > 0)

    def open_folder(self):
        d = QFileDialog.getExistingDirectory(self, "Import a folder", self.settings.value("dir", ""))
        if d:
            files = sorted(p for p in Path(d).iterdir() if p.is_file() and p.suffix.lower() in SUPPORTED)
            if not files:
                QMessageBox.information(self, APP, "No measurement files were found in this folder.")
            self.add_files(files, folder=True)

    def recent_files(self):
        try:
            return [p for p in json.loads(self.settings.value("recent_files", "") or "[]") if isinstance(p, str)]
        except ValueError:
            return []

    def fill_recent(self):
        self.m_recent.clear()
        files = self.recent_files()
        for i, p in enumerate(files, 1):
            a = self.m_recent.addAction(f"&{i % 10}  {Path(p).name}")
            a.setStatusTip(p)
            a.setToolTip(p)
            a.setEnabled(Path(p).exists())
            a.triggered.connect(lambda *_, p=p: self.add_files([p]))
        if files:
            self.m_recent.addSeparator()
            self.m_recent.addAction("Clear this list").triggered.connect(lambda *_: self.settings.remove("recent_files"))
        else:
            self.m_recent.addAction("No recent files").setEnabled(False)

    def remove_all(self):
        self.entries = []
        self.rebuild()

    def copy_plot(self):
        pic = fx.Picture(self.visible_plot().fig, 300).pixels()
        img = QImage(pic.tobytes(), pic.width, pic.height, pic.width * 3, QImage.Format_RGB888).copy()
        self.visible_plot().canvas.draw_idle()
        QApplication.clipboard().setImage(img)
        self.statusBar().showMessage("Plot copied", 4000)

    def reset_axes(self):
        self.axis = {}
        self.save_axes()
        self.graph.axes.shown = None
        self.refresh_plot()

    def open_calculator(self):
        self.calculator = Calculator(self, self.current())
        self.calculator.show()

    def open_guide(self, heading=None):
        self.guide = GuideDialog(self)
        self.guide.show()
        if heading:
            QTimer.singleShot(0, lambda: self.guide.go_to(heading))

    def show_licenses(self):
        self.licenses = GuideDialog(self, "Licenses", ("LICENSE", "THIRD_PARTY_NOTICES.txt"))
        self.licenses.show()

    def shortcuts(self):
        out = []
        for m in self.menus.actions():
            for a in m.menu().actions():
                if not a.shortcut().isEmpty():
                    out.append((a.shortcut().toString(QKeySequence.NativeText), a.text().replace("&", "").rstrip("…")))
        return out + [("Delete", "Remove selected from list (when the list is active)"), ("Ctrl+C", "Copy selected cells of a table")]

    def show_shortcuts(self):
        rows = "".join(f"<tr><td style='padding:3px 18px 3px 0'><b>{k}</b></td><td>{t}</td></tr>" for k, t in self.shortcuts())
        box = QMessageBox(QMessageBox.NoIcon, "Keyboard shortcuts", f"<table>{rows}</table>", QMessageBox.Close, self)
        box.exec()

    def about_text(self):
        import PySide6
        return (f"<h2 style='margin-bottom:0'>{APP}</h2><p style='margin-top:2px'>Version {VERSION}</p>"
                "<p>Analysis and plotting of X-ray diffraction (XRD), X-ray reflectivity (XRR), rocking curves and phi scans, "
                "from the files of Rigaku, Bruker, Malvern Panalytical and other diffractometers.</p>"
                "<p>Developed by <b>Shahbaz Afzal</b>, PhD student in Professor Changjian LI’s group, Department of Materials Science "
                "and Engineering, Southern University of Science and Technology (SUSTech), Shenzhen, China</p>"
                f"<p>{COPYRIGHT}</p>"
                f"<p>Free software under the GNU GPL, version 3. It comes with no warranty. "
                f"<a href='{SOURCE}'>Source code</a></p>"
                f"<p style='color:#5B6470'>Python {sys.version.split()[0]}, Qt for Python {PySide6.__version__}, "
                f"Matplotlib {matplotlib.__version__}<br>Independent software, not a product of Rigaku, Bruker or Malvern Panalytical.</p>"
                f"<p>Website: <a href='{WEBSITE}'>{WEBSITE}</a><br>"
                f"Email: <a href='mailto:{EMAIL}?subject={APP}%20{VERSION}'>{EMAIL}</a></p>")

    def ask_github(self):
        """The list of releases. Sends nothing about the user"""
        if self.net is None:
            QNetworkProxyFactory.setUseSystemConfiguration(True)
            self.net = QNetworkAccessManager(self)
        request = QNetworkRequest(QUrl(RELEASES))
        request.setHeader(QNetworkRequest.UserAgentHeader, APP)
        request.setRawHeader(b"Accept", b"application/vnd.github+json")
        request.setTransferTimeout(20000)
        return self.net.get(request)

    def set_auto_update(self, *_):
        self.settings.setValue("auto_update", self.a_auto.isChecked())

    def look_for_update(self):
        """At the start, once a day: a window appears only if there is a newer version. Without internet nothing happens."""
        today = time.strftime("%Y-%m-%d")
        if not self.a_auto.isChecked() or self.settings.value("update_day", "") == today:
            return
        reply = self.ask_github()

        def done():
            reply.deleteLater()
            if reply.error() != QNetworkReply.NoError:
                return                                    # tried again at the next start
            try:
                new = newer_version(json.loads(bytes(reply.readAll())))
            except (ValueError, KeyError, TypeError, AttributeError):
                return
            self.settings.setValue("update_day", today)
            if new and new[0] != self.settings.value("update_skip", ""):
                self.offer_update(*new)
        reply.finished.connect(done)

    def offer_update(self, tag, url):
        box = QMessageBox(self)
        box.setWindowTitle(f"{APP} update")
        box.setIconPixmap(self.windowIcon().pixmap(48, 48))
        box.setText(f"<b>{APP} {tag.lstrip('v')} is available. Update now?</b>")
        box.setInformativeText(f"You have version {VERSION}. If you choose Yes, your browser downloads the new version. "
                               + ("Then close XView and open the downloaded file. It replaces the old version, and your settings are kept."
                                  if url.endswith("_Setup.exe") else "Your settings are kept."))
        box.setStandardButtons(QMessageBox.Yes | QMessageBox.No)
        box.setDefaultButton(QMessageBox.Yes)
        never = QCheckBox("Do not ask again for this version")
        box.setCheckBox(never)
        answer = box.exec()
        if answer == QMessageBox.Yes:
            QDesktopServices.openUrl(QUrl(url))
        elif never.isChecked():
            self.settings.setValue("update_skip", tag)

    def check_updates(self):
        """Help → Check for updates"""
        self.a_update.setEnabled(False)
        reply = self.ask_github()
        wait = QProgressDialog("Checking for updates…", "Cancel", 0, 0, self)
        wait.setWindowTitle(APP)
        wait.setWindowModality(Qt.WindowModal)
        wait.setMinimumDuration(400)
        wait.setValue(0)                        # starts the clock for showing it
        stopped = []
        wait.canceled.connect(lambda: (stopped.append(True), reply.abort()))
        reply.finished.connect(lambda: self.updates_checked(reply, wait, stopped))

    def updates_checked(self, reply, wait, stopped):
        self.a_update.setEnabled(True)
        wait.blockSignals(True)                 # closing it must not count as Cancel
        wait.close()
        wait.deleteLater()
        reply.deleteLater()
        if stopped:
            return
        page = f"{SOURCE}/releases"
        try:
            if reply.error() != QNetworkReply.NoError:
                raise ValueError(reply.errorString())
            data = json.loads(bytes(reply.readAll()))
            tag, new = newest_release(data), newer_version(data)
        except (ValueError, KeyError, TypeError, AttributeError):
            self.update_box("Could not check for updates.", "GitHub did not answer. Check your internet connection and try "
                            "again, or look at the releases page yourself.", "Open releases page", page)
            return
        if new:
            self.offer_update(*new)
        elif tag and version_key(tag) > version_key(VERSION):                  # published, but the files are still being built
            self.update_box(f"{APP} {tag.lstrip('v')} is available.", f"You have version {VERSION}. Download the new Setup file, "
                            f"close {APP} and run it. Your settings are kept.", "Open download page", f"{page}/tag/{tag}")
        else:
            self.update_box(f"{APP} is up to date.", f"You have version {VERSION}.")

    def update_box(self, title, text, button=None, url=None):
        box = QMessageBox(self)
        box.setWindowTitle("Check for updates")
        box.setIconPixmap(self.windowIcon().pixmap(48, 48))
        box.setText(f"<b>{title}</b>")
        box.setInformativeText(text)
        go = box.addButton(button, QMessageBox.AcceptRole) if button else None
        box.addButton(QMessageBox.Close)
        box.exec()
        if go is not None and box.clickedButton() is go:
            QDesktopServices.openUrl(QUrl(url))

    def about(self):
        box = QMessageBox(self)
        box.setWindowTitle(f"About {APP}")
        box.setIconPixmap(self.windowIcon().pixmap(72, 72))
        box.setTextFormat(Qt.RichText)
        box.setText(self.about_text())
        box.setStandardButtons(QMessageBox.Close)
        box.exec()

    def open_manual(self):
        """Opens a copy, because the files of the portable program are deleted when it closes."""
        copy = Path(tempfile.gettempdir()) / f"{APP}_{VERSION}_Manual.pdf"
        try:
            shutil.copyfile(HERE / MANUAL, copy)
        except OSError:                       # still open in the PDF reader from the last time
            pass
        if not copy.exists() or not QDesktopServices.openUrl(QUrl.fromLocalFile(str(copy))):
            QMessageBox.information(self, APP, "The manual could not be opened. Is a PDF reader installed?\n\nThe same topics are in Help → User guide.")

    def panel(self, cls):
        """Open one of the small windows"""
        if cls not in self.panels:
            self.panels[cls] = cls(self)
        self.panels[cls].open()

    def open_rocking(self):
        if not any(e.kind == "RC" for e in self.entries):
            QMessageBox.information(self, APP, "Open a rocking curve first.")
            return
        cur = self.current()
        if cur is None or cur.kind != "RC":
            self.files.selectRow(next(i for i, e in enumerate(self.entries) if e.kind == "RC"))
        self.panel(RockingPanel)

    def save_axes(self):
        """Titles and ticks are kept for the next time, ranges are not"""
        keep = {n: [a.minor, a.title, a.major_dir, a.minor_dir] for n, a in self.axis.items() if a.look() != pp.Axis()}
        self.settings.setValue("axes", json.dumps(keep))

    def reset_settings(self):
        if QMessageBox.question(self, APP, "Reset colors, axes, plot and figure settings, reference lines, labels, XRR setups and the recent file list to the "
                                "defaults, and delete your own palettes?\n\nThe open measurements stay. "
                                "This cannot be undone.") != QMessageBox.Yes:
            return
        self.settings.clear()
        self.user_palettes, self.axis, ColorPopup.recent, self.materials, self.own_lines, self.marks = {}, {}, [], [], "", {}
        self.ref_near, self.ref_all, self.smooth = 0.3, False, {}
        self.phases = []
        self.busy = True
        for w, v in ((self.width_, 0), (self.align, 0), (self.limit, 5), (self.r_min, 0), (self.r_max, 0)):
            w.setValue(v)
        for w in (self.ka2, self.cps, self.background, self.rc_slope):
            w.setChecked(False)
        for w, v in ((self.shape, "pv"), (self.rc_shape, "pv"), (self.rc_peaks, 1)):
            w.setCurrentIndex(w.findData(v))
        self.busy = False
        self.views, self.shown_view = {k: replace(v) for k, v in FIRST_VIEWS.items()}, None
        for b in (self.c_data, self.c_fit):
            b.set(None)
        self.fill_palettes("Default")
        self.spread.setChecked(False)
        self.reverse.setChecked(False)
        for e in self.entries:
            e.mark = {}
        self.reset_colors()
        self.recalculate()

    # ---- colors ---------------------------------------------------------
    def palette_now(self):
        name = self.pal.currentData() or "Default"
        return name, self.user_palettes.get(name) or fc.PALETTES.get(name) or fc.PALETTES["Default"]

    def fill_palettes(self, select):
        self.pal.clear()
        for k, v in fc.PALETTES.items():
            self.pal.addItem(strip_icon(v), k, k)
        if self.user_palettes:
            self.pal.insertSeparator(self.pal.count())
        for k, v in self.user_palettes.items():
            self.pal.addItem(strip_icon(v), k, k)
        self.pal.insertSeparator(self.pal.count())
        self.pal.addItem("My palettes…", None)
        self.pal.setCurrentIndex(max(0, self.pal.findData(select)))
        self.pal_last = self.pal.currentData()

    def palette_chosen(self, *_):
        name = self.pal.currentData()
        if name is None:                      # "My palettes…"
            self.pal.setCurrentIndex(max(0, self.pal.findData(self.pal_last)))
            if not self.edit_palettes(False):
                return
        if self.pal.currentData() != self.pal_last or name is None:
            self.pal_last = self.pal.currentData()
            self.spread.blockSignals(True)
            self.spread.setChecked(self.pal_last in fc.GRADIENTS)
            self.spread.blockSignals(False)
        self.colors_changed()

    def edit_palettes(self, apply=True):
        d = PaletteDialog(self)
        if d.exec() != QDialog.Accepted:
            return False
        self.user_palettes = d.palettes
        self.settings.setValue("palettes", json.dumps(d.palettes))
        last = self.pal_last
        self.fill_palettes(d.last if d.last else last)
        if apply:                             # from the menu
            self.spread.setChecked(self.pal_last in fc.GRADIENTS)
            self.colors_changed()
        return True

    def colors_changed(self, *_):
        self.settings.setValue("palette", self.pal_last)
        self.settings.setValue("spread", self.spread.isChecked())
        self.settings.setValue("reverse", self.reverse.isChecked())
        self.refresh_view()

    def colors(self):
        """Colors and axis settings, as arguments for pp.Style."""
        return {b.field: b.color for b in (self.c_data, self.c_fit)} | {"axes": self.axis, "marks": self.marks}

    def visible_plot(self):
        return list(self.plots.values())[self.tabs.currentIndex()]

    def open_graph(self, entry=None):
        """The window Graph properties. entry: show the settings of this file"""
        self.graph.present(0, entry if isinstance(entry, Entry) else None)

    def open_axes(self):
        self.graph.present(2)

    def files_of(self, kind):
        """The files in the visible plot that are drawn as this kind of plot, see pp.MARKS"""
        key, cur = TABS[self.tabs.currentIndex()][0], self.current()
        files = self.active_kind(key) if key in KINDS else self.active() if key == "all" else [cur] if cur and cur.result else []
        return [e for e in files if pp.KIND[e.kind] == {"rcfit": "rc", "fft": "xrr"}.get(kind, kind)]

    def fit_visible(self, files):
        """Is there a fitted curve beside the data?"""
        key = TABS[self.tabs.currentIndex()][0]
        return key not in KINDS and any(self.view(e.kind).fit and (e.result.model if e.kind == "XRR" else e.result.fits) for e in files)

    def marks_changed(self):
        """Lines and symbols: keep them for the next start and draw again"""
        usual = {k: asdict(pp.MARKS[k]) for k in self.marks}
        self.marks = {k: m for k, m in self.marks.items() if m != pp.MARKS[k]}
        self.settings.setValue("marks", json.dumps({k: {f: v for f, v in asdict(m).items() if v != usual[k][f]} for k, m in self.marks.items()}))
        self.refresh_plot()

    def looks(self, group):
        """(color, line style, line and symbol of this file alone) of every curve in the comparison"""
        auto = fc.curve_colors(self.palette_now()[1], len(group), self.spread.isChecked(), self.reverse.isChecked())
        return [(*((e.color, "-") if e.color else a), e.mark) for e, a in zip(group, auto)]

    @staticmethod
    def auto_names(group):
        """Names of the curves in a comparison. A beginning that all of them share is left out."""
        names = [e.label for e in group]
        if group and group[0].kind == "PHI":
            return [pp.shorten(e.result.params["name"], 60) for e in group]
        if len(group) > 1:
            k = min(map(len, names))
            while k and (len({n[:k] for n in names}) > 1 or names[0][k - 1] not in "_- ."):
                k -= 1
            if all(len(n) > k for n in names):
                names = [n[k:] for n in names]
        return [pp.shorten(n, 44) for n in names]

    @staticmethod
    def legend_items(group):
        """[(legend text, result), ...] of the comparison"""
        return [(e.legend_text or n, e.result) for e, n in zip(group, Main.auto_names(group))]

    def edit_text(self, what, key):
        """A text in the plot was double-clicked: (present text, function that takes the new one)"""
        if what == "cif":
            p = [p for p in self.phases if p.use][int(key)]

            def rename(t):
                p.name = t or p.crystal.name
                self.refresh_view()
            return p.name, rename
        if what == "axis":
            a, now = self.axis.get(key), ""
            for ax in self.visible_plot().fig.axes:
                for which, (name, _) in getattr(ax, "fv_axes", {}).items():
                    if name == key:
                        now = now or getattr(ax, "xv_titles", {}).get(which, "")
            now = AxesPage.simple(now)
            return (a.title if a and a.title else now), lambda t: self.set_axis_title(key, "" if t == now else t)
        tab = TABS[self.tabs.currentIndex()][0]
        e = self.current() if int(key) < 0 else self.active_kind(tab)[int(key)]
        auto = e.label if int(key) < 0 else self.auto_names(self.active_kind(tab))[int(key)]
        return e.legend_text or auto, lambda t: self.set_label(e, "" if t == auto else t)

    def set_axis_title(self, name, text):
        """Title of an axis; it stays when the scale of the y axis changes"""
        kind, _, tail = name.partition("_")
        for n in [f"{kind}_{t}" for t in SAME_Y if t != "q4"] if tail in SAME_Y and tail != "q4" else [name]:
            a = replace(self.axis.get(n, pp.Axis()), title=text)
            self.axis.pop(n, None)
            if a != pp.Axis():
                self.axis[n] = a
        self.save_axes()
        self.graph.axes.shown = None
        self.refresh_plot()

    # ---- labels are remembered by file --------------------------------------
    def saved_labels(self):
        try:
            d = json.loads(self.settings.value("labels", "") or "{}")
            return d if isinstance(d, dict) else {}
        except ValueError:
            return {}

    def set_label(self, e, text):
        e.legend_text = text
        d, key = self.saved_labels(), f"{e.scan.path}|{e.scan.label}"
        d.pop(key, None)
        if text:
            d[key] = text
        self.settings.setValue("labels", json.dumps(dict(list(d.items())[-1000:])))
        self.refresh_view()

    # ---- crystal structures ---------------------------------------------------
    def cif_files(self):
        try:
            return [p for p in json.loads(self.settings.value("cif_files", "") or "[]") if isinstance(p, str)]
        except ValueError:
            return []

    def open_cif(self):
        files, _ = QFileDialog.getOpenFileNames(self, "Open crystal structures", self.settings.value("cif_dir", "") or self.settings.value("dir", ""),
                                                "Crystal structures (*.cif);;All files (*)")
        self.add_cifs(files)

    def add_cifs(self, files, remember=True):
        failed = []
        for f in files:
            try:
                found = xc.load_cif(f)
            except DataError as e:
                failed.append(str(e))
                continue
            except Exception as e:
                failed.append(f"{Path(f).name}: could not be read ({type(e).__name__}: {e})")
                continue
            for c in found[:12]:
                used = {p.color for p in self.phases}
                self.phases.append(Phase(c, next((k for k in Phase.COLORS if k not in used), Phase.COLORS[len(self.phases) % len(Phase.COLORS)])))
            if remember:
                self.settings.setValue("cif_dir", str(Path(f).parent))
                self.settings.setValue("cif_files", json.dumps(([str(f)] + [x for x in self.cif_files() if x != str(f)])[:10]))
        if failed:
            QMessageBox.warning(self, APP, "\n\n".join(failed[:8]))
        if len(failed) < len(files):
            self.refresh_view()
            self.panel(CifPanel)
            self.panels[CifPanel].list.setCurrentCell(len(self.phases) - 1, 0)

    def xrd_entry(self):
        """The scan that the structures are compared with"""
        cur = self.current()
        return cur if cur is not None and cur.kind == "XRD" and cur.result else next(iter(self.active_kind("XRD")), None)

    def phase_marks(self):
        """The structures to draw, with their lines in the range of the XRD scans"""
        shown = [e for e in self.entries if e.kind == "XRD" and e.result]
        first = self.xrd_entry()
        if first is None or not any(p.use for p in self.phases):
            return ()
        lo, hi = min(float(e.result.x[0]) for e in shown), max(float(e.result.x[-1]) for e in shown)
        out = []
        for p in self.phases:
            if not p.use:
                continue
            try:
                lines = p.lines(first.lam, lo, hi)
            except DataError:
                lines = []
            curve, r = None, first.result
            if p.curve and not p.film and lines:
                x = np.arange(r.x[0], r.x[-1], min(0.01, getattr(p, "width", 0.2) / 10))
                y = xc.curve(lines, x, getattr(p, "width", 0.2))
                inside = [q for q in lines if r.x[0] <= q.two_theta <= r.x[-1]]
                got = xc.pairs(inside, r.peaks, 0.7)               # as high as the measured peak of the strongest line that has one
                floor, high = float(np.percentile(r.y, 10)), float(r.y.max())
                if got:
                    i = max(got, key=lambda i: inside[i].strength)
                    high = got[i].height * max(q.strength for q in inside) / inside[i].strength
                curve = x, floor + high * y
            keep = [q for q in lines if q.strength >= 1 or p.film]
            out.append(pp.Marks(p.name, p.color, tuple((q.two_theta, 100.0 if p.film else q.strength, xc.text_of(q.hkl[0])) for q in keep), curve))
        return tuple(out)

    def compare_rows(self, p, e, near):
        """Rows of the comparison table of one structure and one scan"""
        lines = [q for q in p.lines(e.lam, float(e.result.x[0]), float(e.result.x[-1])) if q.strength >= 0.5 or p.film]
        got = xc.pairs(lines, e.result.peaks, near)
        top = max((q.height for q in got.values()), default=1)
        rows = []
        for i, q in enumerate(lines):
            m = got.get(i)
            rows.append([", ".join(map(xc.text_of, q.hkl[:3])), f"{q.d:.4f}", f"{q.two_theta:.3f}", "–" if p.film else f"{q.strength:.1f}",
                         *((f"{m.x:.3f}", f"{m.x - q.two_theta:+.3f}", f"{100 * m.height / top:.1f}") if m else ("–", "–", "–"))])
        return rows

    # ---- XRR setups ---------------------------------------------------------
    def setups(self):
        """{name: beam height in mm}"""
        try:
            d = json.loads(self.settings.value("setups", "") or "{}")
            return {str(k): float(v) for k, v in d.items()}
        except (ValueError, TypeError, AttributeError):
            return {}

    def save_setup(self, name, height):
        d = self.setups()
        d.pop(name, None)
        if height:
            d[name] = height
        self.settings.setValue("setups", json.dumps(d))
        if self.model_dialog is not None:
            self.model_dialog.fill_setups()

    def edit_legend(self, row):
        e = self.entries[row]
        phi = e.kind == "PHI" and e.result
        text, ok = QInputDialog.getText(self, "Name of the layer" if phi else "Legend text",
                                        f"{'Name' if phi else 'Legend text'} for {e.label}\n(leave empty for automatic):",
                                        text=e.legend_text or (e.result.params["name"] if phi else ""))
        if ok:
            self.set_label(e, text.strip())

    def color_menu(self, rows, at):
        def pick(c):
            for r in rows:
                self.entries[r].color = c
            self.settings.setValue("recent", json.dumps(ColorPopup.recent))
            self.refresh_view()
        p = ColorPopup(self, self.palette_now(), pick, "From palette")
        rect = self.files.visualItemRect(self.files.item(at, 5))
        p.move(self.files.viewport().mapToGlobal(rect.bottomLeft() + QPoint(0, 2)))
        p.show()

    def row_menu(self, pos):
        rows = self.selected()
        if not rows:
            return
        m = QMenu(self)
        m.addAction("Set color…", lambda: self.color_menu(rows, rows[0]))
        m.addAction("Line and symbol…", lambda: self.open_graph(self.entries[rows[0]]))
        m.addAction("Legend text…", lambda: self.edit_legend(rows[0]))
        m.addAction("Set all colors from palette", self.reset_colors)
        m.addSeparator()
        sub = m.addMenu("Type")
        kinds = {self.entries[r].kind_set for r in rows}
        for name, key in (("As found in the file", None), *((n, k) for k, n in KINDS.items())):
            a = sub.addAction(name, lambda key=key: self.set_kind(rows, key))
            a.setCheckable(True)
            a.setChecked(kinds == {key})
        m.addAction("Wavelength…", lambda: self.set_wavelength(rows))
        m.addSeparator()
        m.addAction("Remove", self.remove)
        m.exec(self.files.viewport().mapToGlobal(pos))

    def reset_colors(self):
        for e in self.entries:
            e.color = None
        self.refresh_view()

    # ---- files ----------------------------------------------------------
    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        paths = []
        for u in e.mimeData().urls():
            p = Path(u.toLocalFile())
            paths += sorted(q for q in p.iterdir() if q.suffix.lower() in SUPPORTED) if p.is_dir() else [p]
        self.add_files(paths)

    def open_dialog(self):
        pats = " ".join("*" + s for s in SUPPORTED)
        files, _ = QFileDialog.getOpenFileNames(self, "Open measurement files", self.settings.value("dir", ""),
                                                f"Measurement files ({pats});;All files (*)")
        self.add_files(files)

    def add_files(self, paths, folder=False, remember=True):
        cifs = [p for p in paths if Path(p).suffix.lower() == ".cif"]
        if cifs:
            paths = [p for p in paths if p not in cifs]
            self.add_cifs(cifs, remember)
            if not paths:
                return
        failed, first_new, z_scan = [], len(self.entries), None
        names = self.saved_labels()
        have = {e.scan.path for e in self.entries}
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            for p in map(Path, paths):
                p = p.resolve()
                if p in have:
                    continue
                try:
                    scans = load_file(p)
                    z_scan = next((s for s in scans if s.kind == "Z"), z_scan)
                    for e in [Entry(s) for s in scans if s.kind != "Z"]:
                        e.legend_text = names.get(f"{e.scan.path}|{e.scan.label}", "")
                        self.entries.append(e)
                except DataError as e:
                    failed.append(f"{p.name}: {e}")
                    continue
                except Exception as e:
                    failed.append(f"{p.name}: could not be read ({type(e).__name__}: {e})")
                    continue
                have.add(p)
                if remember:
                    self.settings.setValue("dir", str(p.parent))
                    recent = [str(p)] + [x for x in self.recent_files() if x != str(p)]
                    self.settings.setValue("recent_files", json.dumps(recent[:10]))
        finally:
            QApplication.restoreOverrideCursor()
        if z_scan is not None:
            self.panel(ZPanel)
            self.panels[ZPanel].show_scan(z_scan)
        new = self.entries[first_new:]
        self.rebuild(select=first_new if new else None)
        if failed and folder:                 # other text files in a folder are normal
            n = len({e.scan.path for e in new})
            self.statusBar().showMessage(f"{n} measurement file(s) imported, {len(failed)} other file(s) skipped", 10000)
        elif failed:
            QMessageBox.warning(self, APP, f"{len(failed)} file(s) could not be opened:\n\n" + "\n\n".join(failed[:12]))

    def selected(self):
        return sorted({i.row() for i in self.files.selectedIndexes()})

    def current(self):
        rows = self.selected()
        return self.entries[rows[0]] if rows and rows[0] < len(self.entries) else None

    def remove(self):
        rows = set(self.selected())
        if rows:
            self.entries = [e for i, e in enumerate(self.entries) if i not in rows]
            self.rebuild(select=min(min(rows), len(self.entries) - 1))

    # ---- XRR layer model -------------------------------------------------
    def open_model(self):
        cur = self.current()
        e = cur if cur is not None and cur.kind == "XRR" else next((e for e in self.entries if e.kind == "XRR"), None)
        if e is None:
            QMessageBox.information(self, APP, "Open an XRR curve first.")
            return
        if self.model_dialog is not None:
            self.model_dialog.close()
        self.model_dialog = ModelDialog(self, e)
        self.model_dialog.show()

    def model_changed(self, entry):
        """The dialog changed the layer model of this measurement."""
        had = self.show_xrr.currentData()
        want = "fit|depth" if entry.model and had == "fit|fft" else "fit|fft" if not entry.model and "depth" in had else had
        self.busy = True
        self.show_xrr.setCurrentIndex(self.show_xrr.findData(want))
        self.busy = False
        entry.run(self.options())
        self.refresh_view()

    def save_report(self):
        cur = self.current()
        ready = [e for e in self.entries if e.result and e.result.model]
        e = cur if cur in ready else ready[0] if ready else None
        if e is None:
            QMessageBox.information(self, APP, "Fit a layer model first (Analysis → XRR layer model).")
            return
        base = QFileDialog.getExistingDirectory(self, f"Where to save the report of {e.label}", str(e.scan.path.parent))
        if base:
            self.write_report(e, Path(base))

    def write_report(self, e, base, quiet=False):
        """One folder with the report and all curves"""
        name = re.sub(r'[<>:"/\\|?*]', "_", e.label)
        folder, k = base / f"{name}_XRR_report", 2
        while folder.exists() and not quiet:
            folder, k = base / f"{name}_XRR_report_{k}", k + 1
        r = replace(e.result, x=e.scan.x, y=e.scan.y, unit=e.scan.unit, smooth=None,
                    fits=[(e.scan.x, xm.Problem(e.model, e.scan.x, e.scan.y, e.lam).curve(e.scan.x))])
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            files = xr.save_report(folder, e.legend, e.scan, r, e.lam, f"{APP} {VERSION}", {k: v for k, v in self.colors().items() if k != "axes"})
        except OSError as err:
            QApplication.restoreOverrideCursor()
            if quiet:
                raise
            QMessageBox.warning(self, APP, f"The report could not be saved:\n{err}")
            return []
        QApplication.restoreOverrideCursor()
        if not quiet:
            self.exported(folder, len(files), f"The report is saved:\n{folder}\n\nOpen XRR_report.pdf or XRR_report.html first. The other files are its pictures and curves.")
        return files

    # ---- type, wavelength, peaks ----------------------------------------
    def set_kind(self, rows, kind):
        for r in rows:
            self.entries[r].kind_set = kind
        self.recalculate()
        self.selection_changed()

    def set_wavelength(self, rows):
        text, ok = QInputDialog.getText(self, "Wavelength", "Wavelength in Å (leave empty for the value in the file):",
                                        text=show_number(round(self.entries[rows[0]].lam, 6)))
        v = to_number(text) if text.strip() else None
        if ok and (v is None and not text.strip() or v is not None and 0.1 <= v <= 5):
            for r in rows:
                self.entries[r].lam_set = v
            self.recalculate()
        elif ok:
            QMessageBox.information(self, APP, "The wavelength must be a number in Å, for example 1.540593.")

    def apply_kind(self, everything):
        kind = self.kind_box.currentData()
        text = self.lam_box.currentText().strip()
        lam = None
        if text:
            m = re.search(r"(\d+(?:[.,]\d+)?)\s*(?:Å|A)?$", text)
            lam = to_number(m[1]) if m else None
            if lam is None or not 0.1 <= lam <= 5:
                QMessageBox.information(self, APP, "The wavelength must be a number in Å, for example 1.540593.")
                return
        if not kind and lam is None:
            QMessageBox.information(self, APP, "Choose a type, a wavelength, or both first.")
            return
        for i in range(len(self.entries)) if everything else self.selected():
            e = self.entries[i]
            e.kind_set = kind or e.kind_set
            e.lam_set = lam or e.lam_set
        self.recalculate()
        self.selection_changed()

    def use_file_values(self):
        for e in self.entries:
            e.kind_set = e.lam_set = None
        self.recalculate()
        self.selection_changed()

    def cell_edited(self, item):
        if self.busy:
            return
        e, c = self.entries[item.row()], item.column()
        if c == 0:
            e.use = item.checkState() == Qt.Checked
            self.refresh_view()
        elif c == 2:
            v = to_number(item.text())
            if v is None or not 0.1 <= v <= 5:
                self.statusBar().showMessage("Enter a wavelength in Å, for example 1.540593.", 5000)
            else:
                e.lam_set = v
            self.recalculate()

    def plot_clicked(self, event):
        """Double-click in an XRD scan: add the peak there, or remove the one that is already found."""
        e = self.current()
        if not event.dblclick or event.inaxes is None or self.visible_plot().bar.mode or e is None or not e.result or e.kind != "XRD":
            return
        r = e.result
        x = float(pp.to_angle(r, self.views["XRD"], event.xdata))
        lo, hi = (float(pp.to_angle(r, self.views["XRD"], v)) for v in event.inaxes.get_xlim())
        near = [p for p in r.peaks if abs(p.x - x) < max(0.7 * p.fwhm, 0.012 * (hi - lo))]
        shift = r.params.get("shift", 0)
        if near:
            p = min(near, key=lambda p: abs(p.x - x))
            e.add = [a for a in e.add if abs(a - p.x) > max(p.fwhm, 0.1)]
            e.hide.append(p.x)
            self.statusBar().showMessage(f"Peak at {p.x:.3f}° removed. Double-click there again to bring it back.", 6000)
        else:
            m = abs(r.x - x) < 0.01 * (hi - lo)              # the highest point near the click
            if m.any():
                x = float(r.x[m][r.y[m].argmax()])
            e.hide = [h for h in e.hide if abs(h - x) > max(0.02 * (hi - lo), 0.15)]
            e.add.append(x)
            self.statusBar().showMessage(f"Peak added at {x:.3f}°" + (" (after the alignment)" if shift else ""), 6000)
        self.recalculate()

    def reset_peaks(self):
        if (e := self.current()) is not None:
            e.add, e.hide = [], []
            self.recalculate()

    def edit_references(self):
        d = ReferenceDialog(self)
        if d.exec() == QDialog.Accepted:
            self.materials, self.own_lines = d.chosen(), d.own.text().strip()
            self.settings.setValue("materials", json.dumps(self.materials))
            self.settings.setValue("own_lines", self.own_lines)
            self.ref_near, self.ref_all = d.near.value(), d.all.isChecked()
            self.settings.setValue("ref_near", self.ref_near)
            self.settings.setValue("ref_all", self.ref_all)
            self.recalculate()

    def references(self):
        return tuple(reference_lines(self.materials) + own_lines(self.own_lines))

    # ---- calculate and show ---------------------------------------------
    def options(self):
        return Options(shape=self.shape.currentData(), background=self.background.isChecked(), limit=self.limit.value(),
                       ka2=self.ka2.isChecked(), instrument=self.width_.value(), align=self.align.value(), cps=self.cps.isChecked(),
                       refs=self.references(), ref_near=self.ref_near, r_min=self.r_min.value(), r_max=self.r_max.value(), rc_peaks=self.rc_peaks.currentData(),
                       rc_shape=self.rc_shape.currentData(), rc_slope=self.rc_slope.isChecked(), smooth=dict(self.smooth))

    def rebuild(self, select=None):
        self.busy = True
        self.files.setRowCount(len(self.entries))
        for i, e in enumerate(self.entries):
            it = QTableWidgetItem(e.label)
            it.setFlags(Qt.ItemIsSelectable | Qt.ItemIsEnabled | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Checked if e.use else Qt.Unchecked)
            it.setToolTip(str(e.scan.path))
            self.files.setItem(i, 0, it)
            for c in (1, 2, 3, 4, 5):
                self.files.setItem(i, c, QTableWidgetItem())
            it = self.files.item(i, 5)
            it.setFlags(Qt.ItemIsSelectable | Qt.ItemIsEnabled)
            it.setToolTip("Color when several measurements are plotted together. Click to change.")
        if select is not None and self.entries:
            self.files.selectRow(max(0, select))
            self.tabs.setCurrentIndex(self.tab_for(self.current()))
        self.busy = False
        self.recalculate()

    def recalculate(self, *_):
        if self.busy:
            return
        opt = self.options()
        for key, v in (("instrument", opt.instrument), ("ka2", opt.ka2), ("cps", opt.cps), ("rc_shape", opt.rc_shape)):
            self.settings.setValue(key, v)
        self.busy = True
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            for i, e in enumerate(self.entries):
                e.run(opt)
                fixed = Qt.ItemIsSelectable | Qt.ItemIsEnabled
                it = self.files.item(i, 1)
                it.setFlags(fixed)
                it.setText({"RC": "Rocking", "PHI": "Phi"}.get(e.kind, e.kind) + {"PHI": " φ", "CHI": " χ"}.get(e.scan.axis if e.kind == "RC" else "", ""))
                it.setToolTip("Chosen by you" if e.kind_set else "Found from the scan axis, the angle range and the file name")
                it = self.files.item(i, 2)
                it.setText(show_number(round(e.lam, 6)))
                it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                known = bool(e.lam_set or e.scan.lam)
                it.setForeground(QColor("#1E2329" if known else "#7A828D"))
                it.setToolTip("Chosen by you" if e.lam_set else "From the file" if known else "Not in the file: Cu Kα1 is assumed. Double-click to change.")
                it = self.files.item(i, 3)
                it.setFlags(fixed)
                it.setText(f"{e.scan.x[0]:.4g}–{e.scan.x[-1]:.4g}")
                it = self.files.item(i, 4)
                it.setFlags(fixed)
                warn = e.result and any(k in n for n in e.result.notes for k in WARN)
                text, color = (("Check note", AMBER) if warn else ("OK", GREEN)) if e.result else ("Error", REDTXT)
                it.setText(text)
                it.setForeground(color)
                it.setToolTip("\n".join(e.result.notes) if e.result else e.error)
        finally:
            QApplication.restoreOverrideCursor()
            self.busy = False
        self.refresh_view()

    def active_kind(self, kind):
        """Ticked measurements of one kind that could be calculated"""
        group = [e for e in self.entries if e.use and e.result and e.kind == kind]
        if kind == "PHI":                      # films usually have wider peaks than the substrate, so they come first
            wide = {id(e): e.result.params["width"] if e.result.peaks else 1e9 for e in group}
            group.sort(key=lambda e: -wide[id(e)])
            if self.phi_order:
                place = {id(e): i for i, e in enumerate(self.phi_order)}
                group.sort(key=lambda e: place.get(id(e), len(place)))
        return group

    def phi_reference(self):
        """The layer that the others are compared with: chosen by hand, or the lowest one"""
        group = self.active_kind("PHI")
        return self.phi_ref if self.phi_ref in group else group[-1] if group else None

    def rotations(self):
        """[(layer, reference, angle, uncertainty), ...]"""
        group, ref = self.active_kind("PHI"), self.phi_reference()
        names = {id(e): pp.flat(n) for e, (n, _) in zip(group, self.legend_items(group))}
        out = []
        for e in group:
            if e is not ref and (v := xp.rotation(e.result, ref.result)):
                out.append((names[id(e)], names[id(ref)], *v))
        return out

    def active(self):
        return [e for e in self.entries if e.use and e.result]

    def tab_for(self, entry):
        """The tab that can show this entry: the visible one if possible."""
        tab = TABS[self.tabs.currentIndex()][0]
        keys = [k for k, _ in TABS]
        return keys.index(entry.kind) if tab in KINDS and entry is not None else keys.index(tab)

    def selection_changed(self):
        """Every kind of data has its own comparison tab: show the one that fits the selected row."""
        if self.busy:
            return
        cur = self.current()
        if cur is not None and self.tab_for(cur) != self.tabs.currentIndex():
            self.busy = True
            self.tabs.setCurrentIndex(self.tab_for(cur))
            self.busy = False
        self.refresh_view()

    def table_kind(self):
        """The kind of data in the results table"""
        tab, cur = TABS[self.tabs.currentIndex()][0], self.current()
        return tab if tab in KINDS else cur.kind if cur else next((e.kind for e in self.active()), "XRD")

    def refresh_view(self):
        if self.busy:
            return
        cur = self.current()
        self.b_export.setEnabled(bool(self.active()))
        self.b_remove.setEnabled(cur is not None)
        self.busy = True
        used = {id(e): c for kind in KINDS for group in [self.active_kind(kind)] for e, (c, *_) in zip(group, self.looks(group))}
        for i, e in enumerate(self.entries):
            c = used.get(id(e)) or e.color
            self.files.item(i, 5).setIcon(strip_icon([c], 28, 14) if c else QIcon())
        self.busy = False
        self.fill_table()
        self.show_note()
        self.sync_menus()
        self.show_quick()
        self.refresh_plot()
        for p in self.panels.values():
            if p.isVisible():
                p.sync()

    def show_note(self):
        cur = self.current()
        notes = [] if cur is None else (cur.result.notes if cur.result else [cur.error])
        text = f"<b>{html.escape(cur.label)}</b>: " + "<br>".join(map(html.escape, notes)) if notes else ""
        if TABS[self.tabs.currentIndex()][0] == "PHI" and (turns := self.rotations()):
            text = "<b>In-plane rotation</b>: " + "<br>".join(f"{html.escape(a)} is turned by {v:.2f}°" + (f" ± {max(e, 0.01):.2f}°" if e == e else "")
                                                              + f" compared with {html.escape(b)}" for a, b, v, e in turns) + ("<br>" + text if text else "")
        self.note.setVisible(bool(text))
        self.note.setText(text)

    def show_quick(self):
        """The settings on the left for the type of data on the screen"""
        tab, kind = TABS[self.tabs.currentIndex()][0], self.table_kind()
        self.box.setVisible(tab != "all")
        self.box.setTitle(KINDS[kind])
        for w in {id(w): w for rows in self.quick.values() for w in rows}.values():
            w.setVisible(w in self.quick[kind])
        two = self.rc_peaks.currentData() == 2
        self.rc_now.setText(f"Function: <b>{self.rc_shape.currentText()}</b>, {'two peaks' if two else 'one peak'}")
        if kind == "PHI":
            self.phi_box.fill()
        on = []
        if self.cps.isChecked():
            on.append("counts per second")
        if kind == "XRD":
            on += ["Kα2 in the beam"] * self.ka2.isChecked() + ["background subtracted"] * self.background.isChecked()
            on += [f"instrument width {self.width_.value():g}°"] * (self.width_.value() > 0)
        if kind in ("XRD", "PHI") and self.limit.value() != 5:
            on.append(f"peak limit {self.limit.value():g} × noise")
        how = self.smooth.get(kind)
        if how and how.method:
            on.append(f"smoothed over {how.points} points" + (", also for the calculation" if how.fit else ""))
        self.hidden_on.setVisible(bool(on))
        self.hidden_on.setText("On: " + ", ".join(on))

    def fill_table(self):
        """Peaks of the selected XRD scan (or of all ticked ones in the XRD tab); one row per measurement for XRR and rocking curves"""
        def text(v, key):
            if isinstance(v, str):
                return v or "–"
            if v is None or v != v:
                return "–"
            digits = {"x": ".4f", "center": ".4f", "d": ".5f", "fwhm": ".4f", "direct": ".4f", "gauss": ".4f", "tc": ".3f", "arcsec": ".1f",
                      "r2": ".5f", "gauss_r2": ".5f", "eta": ".0f", "gap": ".3f", "share": ".1f"}.get(key, ".4g")
            return format(v, digits).replace("-", "−")
        kind, cur = self.table_kind(), self.current()
        group = self.active_kind(kind)
        if kind in ("XRD", "PHI") and TABS[self.tabs.currentIndex()][0] == "scan":
            group = [cur] if cur is not None and cur.result else []
        if TABS[self.tabs.currentIndex()][0] == "scan" and kind == "XRR" and cur is not None and cur.result and cur.result.model:
            self.fill_layers(cur.result.model)
            return
        cols = table_columns(kind)
        unit = {"height": next((e.result.unit for e in group), ""), "area": ""}
        heads = ["Measurement"] + [a + (f"\n({u or unit.get(k)})" if u or unit.get(k) else "") for k, a, u in cols]
        rows = [(e, [text(v, k) for v, (k, *_) in zip(row, cols)]) for e in group for row in table_rows(e.result)]
        self.table.clear()
        self.table.setColumnCount(len(heads))
        self.table.setHorizontalHeaderLabels(heads)
        self.table.setRowCount(len(rows))
        names = {id(e): pp.flat(n) for e, (n, _) in zip(group, self.legend_items(group))} if kind == "PHI" else {}
        for r, (e, row) in enumerate(rows):
            for c, t in enumerate([names.get(id(e), e.label)] + row):
                it = QTableWidgetItem(t)
                if c and cols[c - 1][0] not in ("ref", "func"):
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                if e is cur and len(group) > 1:
                    f = it.font()
                    f.setBold(True)
                    it.setFont(f)
                self.table.setItem(r, c, it)

    def fill_layers(self, model):
        """The layers of the model, in the Scan tab"""
        rows = xm.model_rows(model)
        self.table.clear()
        self.table.setColumnCount(len(xm.MODEL_HEADS))
        self.table.setHorizontalHeaderLabels([h.replace(" (", "\n(") for h in xm.MODEL_HEADS])
        self.table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            for c, v in enumerate(row):
                it = QTableWidgetItem(v if isinstance(v, str) else "–" if v is None else "fixed" if v != v and c in (3, 5, 7) and model.fitted else "–" if v != v
                                      else f"{v:.2g}" if c in (3, 5, 7) else f"{v:.3f}")
                if c > 1:
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.table.setItem(r, c, it)

    def tab_changed(self, *_):
        if not self.busy:
            self.fill_table()
            self.show_note()
            self.show_quick()
            self.sync_menus()
            self.refresh_plot()

    # ---- plot settings of each kind of data -----------------------------
    def view_changed(self, *_):
        kind = self.shown_view
        if kind is None:
            return
        old, scale = self.views[kind], self.scale.currentData()
        which = "tags" if TABS[self.tabs.currentIndex()][0] in KINDS else "labels"
        self.views[kind] = replace(old, scale=scale, x=self.x_axis.currentData(), norm=self.norm.isChecked(),
                                   offset=self.offset.value(), fit=self.fit_on.isChecked(), **{which: self.labels.isChecked()})
        self.settings.setValue("views", json.dumps({k: {n: getattr(v, n) for n in VIEW_KEYS} for k, v in self.views.items()}))
        self.refresh_plot()

    def show_view(self, kind):
        """Put the settings of this kind of data into the controls."""
        tab = TABS[self.tabs.currentIndex()][0] in KINDS
        if (kind, tab) == self.shown_for and self.shown_view:
            return
        self.shown_for = kind, tab
        self.shown_view = None                    # the changes below are not made by the user
        v = self.views[kind]
        for box, items, value in ((self.scale, SCALES[kind], v.scale), (self.x_axis, X_AXES[kind], v.x)):
            box.clear()
            for name, key in items:
                box.addItem(name, key)
            box.setCurrentIndex(max(0, box.findData(value)))
        self.norm.setChecked(v.norm)
        self.offset.setValue(v.offset)
        self.fit_on.setChecked(v.fit)
        self.labels.setChecked(v.tags if tab else v.labels)
        self.shown_view = kind

    def view(self, kind):
        return replace(self.views[kind], refs=self.references() if kind == "XRD" else (), all_refs=self.ref_all, phases=self.phase_marks() if kind == "XRD" else ())

    def parts(self, kind, entry=None):
        """The plots of one measurement: "fit", "gauss", "fft" """
        if kind == "XRR":
            parts = self.show_xrr.currentData().split("|")
            if entry is not None and entry.result and not entry.result.model:           # no layer model yet
                parts = [p for p in parts if p != "depth"] or ["fit"]
            return parts
        if kind == "RC":
            return ["fit"] if self.rc_peaks.currentData() == 2 or self.rc_shape.currentData() == "g" else self.show_rc.currentData().split("|")
        return ["fit"]

    def part_title(self, part, two):
        return {"gauss": "Gauss fit", "fit": f"{self.rc_shape.currentText()} fit", "fft": "Thickness", "depth": "Density"}[part] if two else ""

    def refresh_plot(self, *_):
        if self.busy:
            return
        key = TABS[self.tabs.currentIndex()][0]
        cur = self.current()
        kind = key if key in KINDS else cur.kind if cur else "XRD"
        self.show_view(kind)
        scan, compare = key == "scan", key in KINDS
        self.show_xrr.setVisible(scan and kind == "XRR")
        self.b_model.setVisible(kind == "XRR" and key != "all")
        self.show_rc.setVisible(scan and kind == "RC" and self.rc_peaks.currentData() == 1 and self.rc_shape.currentData() != "g")
        self.scale.setVisible(key != "all")
        self.x_axis.setVisible(key != "all" and kind != "PHI")
        for w in (self.norm, self.offset, self.offset_label):
            w.setVisible(compare and kind != "PHI")
        self.fit_on.setVisible(scan)
        self.labels.setVisible(key != "all" and kind in ("XRD", "PHI"))
        self.b_refs.setVisible(kind == "XRD" and key != "all")
        self.b_cif.setVisible(kind == "XRD" and key != "all")
        n = sum(p.use for p in self.phases)
        self.b_cif.setText(f"CIF ({n})…" if n else "CIF…")
        self.b_refs.setText("Reference lines (set)…" if self.references() else "Reference lines…")
        self.plots[key].top.addWidget(self.controls)
        self.plots[key].second.addWidget(self.controls2)
        self.controls.show()
        self.controls2.show()
        plot, good = self.plots[key], self.active()
        style = self.colors()
        if not self.entries:
            plot.redraw(None, "Open or drop files here: XRD, XRR, rocking curves or phi scans of any diffractometer\n\n"
                        ".raw   .ras   .rasx   .brml   .xrdml   .uxd   .asc   .txt   .xy   .csv   .xlsx", logo=True)
        elif scan and cur is None:
            plot.redraw(None, "Select a measurement in the list.")
        elif scan:
            def one(f):
                w, h = f.get_size_inches() * 72
                f.suptitle(pp.plain(cur.legend), fontsize=11, color=pp.INK, gid="name:-1")
                parts, st = self.parts(kind, cur), replace(pp.SCREEN, **style)
                for i, part in enumerate(parts, 1):
                    ax = f.add_subplot(1, len(parts), i)
                    pp.draw_scan(ax, cur.result, st, self.view(kind), part, (w / len(parts) - 70, h - 75), cur.mark)
                    if len(parts) > 1 and kind == "RC":
                        ax.set_title(self.part_title(part, True), fontsize=10, color=pp.INK)
            plot.redraw(one, "" if cur.result else cur.error)
        elif not good:
            plot.redraw(None, "No finished measurements are ticked.\nCheck the Status column.")
        elif compare:
            group = self.active_kind(key)

            def many(f):
                w, h = f.get_size_inches() * 72
                st = replace(pp.SCREEN, **style)
                if key == "PHI":
                    pp.phi_figure(self.legend_items(group), st, self.view(key), self.looks(group), f)
                    return
                ax = f.add_subplot()
                pp.draw_compare(ax, self.legend_items(group), st, self.view(key), self.looks(group), (w - 70, h - 55))
                if pp.has_legend(ax):
                    pp.legend_inside([ax], w - 70, h - 55, st)
                else:
                    f.suptitle(pp.plain(group[0].legend), fontsize=11, color=pp.INK, gid="name:0")
            plot.redraw(many, "" if group else f"No {NOUNS[key]} is ticked.\nIf XView took a file for another type, "
                        "right-click the file and choose its type.")
        else:
            cols = min(3, len(good))
            rows = -(-len(good) // cols)

            def grid(f):
                w, h = f.get_size_inches() * 72
                axs = f.subplots(rows, cols, squeeze=False).ravel()
                for ax, e in zip(axs, good):
                    pp.draw_scan(ax, e.result, replace(pp.SCREEN_SMALL, **{**style, "axes": {}}), replace(self.view(e.kind), phases=()), "fit", (w / cols - 60, h / rows - 60), e.mark)
                    ax.set_title(pp.plain(pp.shorten(e.legend, 40)), fontsize=9, color=pp.INK)
                for ax in axs[len(good):]:
                    ax.set_axis_off()
            plot.redraw(grid, min_height=230 * rows)
        for ax in plot.fig.axes:
            ax.xv_home = ax.get_xlim(), ax.get_ylim()                 # to notice a zoom
        self.b_origin.setEnabled(self.origin is None and any(ax.axison and ax.lines for ax in plot.fig.axes))
        self.a_origin.setEnabled(self.b_origin.isEnabled())
        there = any(getattr(a, "fv_axes", None) for a in plot.fig.axes)
        plot.bar.show_state(there, key != "all" and self.graph.axes.set_by_hand())
        for a in (self.a_graph, self.a_axes):
            a.setEnabled(there)
        if self.graph.isVisible():
            self.graph.sync()

    # ---- export ---------------------------------------------------------
    def export(self):
        if self.active():
            ExportDialog(self, self.active(), self.current()).exec()

    def origin_style(self):
        """Every graph opens in Origin with the same format: frame of the axes 80 x 60 mm, names 18 pt, numbers 12 pt, frame 2 pt"""
        return pp.Style(frame=True, **self.colors())

    def origin_job(self):
        """The visible plot in plain numbers, in the range that is visible now"""
        key, st, plot = TABS[self.tabs.currentIndex()][0], self.origin_style(), self.visible_plot()
        on = [ax for ax in plot.fig.axes if ax.axison]
        zoom = [None if (ax.get_xlim(), ax.get_ylim()) == getattr(ax, "xv_home", None) else (ax.get_xlim(), ax.get_ylim()) for ax in on]
        pages = []
        if key == "scan":
            entries = [self.current()]
            e, parts = entries[0], self.parts(entries[0].kind, entries[0])
            for i, part in enumerate(parts):
                tail = {"gauss": "Gauss fit", "fft": "Thickness", "depth": "Density"}.get(part, "Plot")
                pages.append(xo.describe(pp.scan_figure(e.result, st, self.view(e.kind), part, e.mark), pp.flat(e.legend), tail, [pp.flat(e.legend)], zoom[i:i + 1]))
            name = pp.flat(e.legend)
        elif key in KINDS:
            entries = self.active_kind(key)
            items, looks = self.legend_items(entries), self.looks(entries)
            fig = pp.phi_figure(items, st, self.view(key), looks) if key == "PHI" else pp.compare_figure(items, st, self.view(key), looks)
            name = f"{KINDS[key]}: comparison" if len(entries) > 1 else pp.flat(items[0][0])
            pages.append(xo.describe(fig, name, "Plot", [pp.flat(n) for n, _ in items], zoom))
        else:
            entries, name = self.active(), "All measurements"
            st = replace(st, axes={})
            views = {k: replace(self.view(k), phases=()) for k in KINDS}
            for i in range(0, len(entries), 12):
                page = entries[i:i + 12]
                fig = pp.grid_figure([(e.legend, e.result, e.mark) for e in page], st, views)
                pages.append(xo.describe(fig, name, f"Plot {i // 12 + 1}", [pp.flat(e.legend) for e in page], zoom[i:i + 12]))
        sheets = [{"name": f"Measured {i}" if len(entries) > 1 else "Measured", "columns": xo.measured(fx.scan_columns(e.label, e.result))} for i, e in enumerate(entries, 1)]
        return {"name": f"{APP}: {name}", "pages": pages, "sheets": sheets}

    def show_origin_log(self):
        box = QDialog(self)
        box.setWindowTitle("Last plot in Origin")
        v, t = QVBoxLayout(box), QTextBrowser()
        t.setPlainText(self.origin_log)
        v.addWidget(t)
        b = QPushButton("Copy")
        b.clicked.connect(lambda: QApplication.clipboard().setText(self.origin_log))
        v.addWidget(b, 0, Qt.AlignRight)
        box.resize(760, 460)
        box.exec()

    def open_in_origin(self):
        """Starts a helper that draws the visible plot in Origin. XView can be used in the meantime"""
        if self.origin is not None or not self.b_origin.isEnabled():
            return
        folder = tempfile.mkdtemp(prefix="XView_Origin_")
        job = Path(folder) / "plot.json"
        try:
            QApplication.setOverrideCursor(Qt.WaitCursor)
            job.write_text(json.dumps(self.origin_job()), encoding="utf-8")
        except OSError as err:
            shutil.rmtree(folder, ignore_errors=True)
            QMessageBox.warning(self, APP, f"The plot could not be prepared for Origin:\n\n{err}")
            return
        finally:
            QApplication.restoreOverrideCursor()
        p = self.origin = QProcess(self)
        p.setProgram(sys.executable)
        p.setArguments([*([] if getattr(sys, "frozen", False) else [str(HERE / "app.py")]), "--origin", str(job)])
        p.finished.connect(lambda *_: self.origin_done(job))
        p.errorOccurred.connect(lambda err: err == QProcess.FailedToStart and self.origin_done(job))
        self.b_origin.setEnabled(False)
        self.a_origin.setEnabled(False)
        self.b_origin.setText("Opening…")
        self.statusBar().showMessage("Opening the plot in Origin. If Origin was closed, this can take half a minute…")
        p.start()

    def origin_done(self, job):
        if self.origin is None:
            return
        self.origin.deleteLater()
        self.origin = None
        self.b_origin.setText("Open in Origin")
        self.b_origin.setEnabled(any(ax.axison and ax.lines for ax in self.visible_plot().fig.axes))
        self.a_origin.setEnabled(self.b_origin.isEnabled())
        self.statusBar().clearMessage()
        try:
            out = json.loads(job.with_suffix(".result").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            out = {"ok": False, "error": "The connection to Origin ended before the plot was finished.", "failed": [], "log": "", "graphs": []}
        shutil.rmtree(job.parent, ignore_errors=True)
        failed = "".join(f"\nnot taken: {f}" for f in out["failed"])
        self.origin_log = f"{APP} {VERSION}\n{out['log']}{failed}"
        self.a_origin_log.setEnabled(bool(out["log"]))
        if out["ok"] and not out["failed"]:
            self.statusBar().showMessage(f"Opened in Origin: {', '.join(out['graphs'])}", 15000)
            return
        if out["ok"]:
            text = f"The plot is open in Origin ({', '.join(out['graphs'])}), but Origin did not take {len(out['failed'])} of the settings. Something may look different."
        else:
            text = out["error"]
        box = QMessageBox(QMessageBox.Information if out["ok"] else QMessageBox.Warning, APP, text, parent=self)
        if out["log"]:
            box.setDetailedText(self.origin_log)
        box.exec()

    def exported(self, folder, n, text=None, parent=None):
        self.statusBar().showMessage(f"Saved {n} files in {folder}", 15000)
        box = QMessageBox(QMessageBox.Information, APP, text or f"Saved {n} files in:\n{folder}", parent=parent or self)
        b = box.addButton("Open folder", QMessageBox.ActionRole)
        box.addButton(QMessageBox.Close)
        box.exec()
        if box.clickedButton() is b:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))


QSS = """
* { font-size: 10pt; }
QGroupBox { font-weight: 600; border: 1px solid #D3D8DE; border-radius: 6px; margin-top: 10px; padding-top: 8px; }
QGroupBox::title { subcontrol-origin: margin; left: 10px; padding: 0 4px; }
QPushButton { padding: 5px 12px; border: 1px solid #B9C0C9; border-radius: 5px; background: #FFFFFF; }
QPushButton:hover { background: #EEF3F9; }
QPushButton:focus { border-color: #1F5FA8; }
QPushButton:disabled { color: #8D95A0; background: #F1F3F5; }
QPushButton#primary { background: #1F5FA8; color: white; border-color: #1F5FA8; font-weight: 600; }
QPushButton#primary:hover { background: #184E8C; }
QPushButton#primary:disabled { background: #AFC2D8; border-color: #AFC2D8; }
QHeaderView::section { background: #EEF1F4; border: 0; border-right: 1px solid #D3D8DE;
                       border-bottom: 1px solid #D3D8DE; padding: 4px 6px; font-weight: 600; }
QFrame#strip { background: #1B7F45; }
QFrame#strip QLabel { color: #FFFFFF; font-weight: 600; }
QMenuBar { background: #FFFFFF; border-bottom: 1px solid #D3D8DE; }
QMenuBar::item { padding: 5px 11px; background: transparent; }
QMenuBar::item:selected { background: #E3ECF7; }
QMenu { background: #FFFFFF; border: 1px solid #B9C0C9; padding: 4px 0; }
QMenu::item { padding: 5px 30px 5px 26px; }
QMenu::item:selected { background: #CFE0F3; }
QMenu::item:disabled { color: #8D95A0; }
QMenu::separator { height: 1px; background: #E4E7EB; margin: 4px 8px; }
QTableWidget { border: 1px solid #D3D8DE; gridline-color: #E4E7EB; }
QFrame#popup { background: #FFFFFF; border: 1px solid #8D95A0; }
QPushButton#type { padding: 5px 12px 5px 8px; }
QPushButton#type:checked { border: 2px solid #1B7F45; background: #F1F8F3; color: #14532D; }
QToolButton#cell { border: 1px solid transparent; background: #FFFFFF; }
QToolButton#cell:hover, QToolButton#cell:focus { border-color: #1B7F45; background: #E6F2EA; }
QToolButton#chosen { border: 2px solid #1B7F45; background: #E6F2EA; }
QLabel#hint { color: #5B6470; padding-bottom: 3px; }
QLabel#note { background: #FFF7E3; border: 1px solid #EBD9A6; border-radius: 5px; padding: 6px 8px; color: #4A3A0A; }
"""


def light_palette():
    p = QPalette()
    for role, c in ((QPalette.Window, "#F7F8FA"), (QPalette.Base, "#FFFFFF"), (QPalette.AlternateBase, "#F6F8FA"),
                    (QPalette.Text, "#1E2329"), (QPalette.WindowText, "#1E2329"), (QPalette.ButtonText, "#1E2329"),
                    (QPalette.Button, "#FFFFFF"), (QPalette.Highlight, "#CFE0F3"), (QPalette.HighlightedText, "#1E2329"),
                    (QPalette.ToolTipBase, "#FFFFFF"), (QPalette.ToolTipText, "#1E2329"),
                    (QPalette.PlaceholderText, "#7A828D")):
        p.setColor(role, QColor(c))
    return p


def self_test(folder=None):
    """XView --selftest: does the program start with all its parts? XView --selftest FOLDER: also every kind of file, window and output, with the
    scans that tests/made_up.py writes into that folder. The program itself contains no scans. Exit code 0 = all fine."""
    import os
    os.environ["QT_QPA_PLATFORM"] = "offscreen"
    app = QApplication(sys.argv[:1])
    with tempfile.TemporaryDirectory() as d:
        out = Path(d) / "out"

        def fail(*args):
            raise RuntimeError(args[-1])     # no window to click on during a test
        QMessageBox.warning = QMessageBox.information = QMessageBox.question = fail
        win = Main(QSettings(str(Path(d) / "test.ini"), QSettings.IniFormat))
        win.materials = ["ZnO", "MgO"]
        win.show()
        app.processEvents()
        assert QSslSocket.supportsSsl(), "no secure connection for the update check"
        for name in ("GUIDE.md", "LICENSE", "THIRD_PARTY_NOTICES.txt", "xview.ico", "xv_scattering.npz", "xv_form_factors.npz", MANUAL, "assets/xview_logo.png"):
            assert (HERE / name).exists(), f"{name} is missing"
        assert not start_screen().pixmap().isNull()
        for cls in (KindPanel, MachinePanel, PeaksPanel, SmoothPanel, CifPanel, ZPanel):
            win.panel(cls)
        import xv_send
        if sys.platform == "win32":
            import originpro
            assert originpro.oext and callable(xv_send.installed) and xv_send.installed() in (True, False), "package for Origin"
        if folder is None:
            if sys.stdout:
                print(f"{APP} {VERSION}: started with all its parts")
            return
        win.add_files(sorted(p for p in Path(folder).glob("*.txt") if not p.name.startswith("Zscan")), remember=False)
        assert win.entries[0].scan.path.name in win.windowTitle()
        kinds = {e.kind for e in win.entries if e.result}
        assert kinds == set(KINDS), f"kinds: {kinds}"
        assert [round(v) for *_, v, _ in win.rotations()] == [45, 0], "in-plane rotation"
        e = next(e for e in win.entries if e.kind == "XRR")
        e.model = xm.new_model(["ZnO", "Si (100)"], [23.5])
        xm.start_values(e.model, e.scan.x, e.scan.y, e.lam)
        dialog = ModelDialog(win, e)
        dialog.keep_model()
        dialog.start(refine=True)
        while dialog.steps:
            dialog.work()
        assert e.result.model.fitted and abs(e.model.layers[0].thickness.value - 24) < 0.5, "layer model"
        dialog.close()
        win.open_rocking()
        win.panels[RockingPanel].compare()
        assert win.panels[RockingPanel].ranks.rowCount() == len(rc.FUNCTIONS)
        win.add_files([Path(folder) / "cubic.cif"], remember=False)
        assert any(row[0].startswith("200") and row[4] != "–" for row in win.compare_rows(win.phases[0], win.active_kind("XRD")[0], 0.5)), "CIF"
        win.panels[CifPanel].fit()
        win.add_files([Path(folder) / "Zscan_1.txt"], remember=False)
        assert abs(win.panels[ZPanel].result.height - 0.1) < 0.005, "Z scan"
        win.smooth["XRD"] = Smoothing("sg", 9)
        win.recalculate()
        win.open_axes()
        for i in range(win.tabs.count()):
            win.tabs.setCurrentIndex(i)
            app.processEvents()
        for p in (*win.panels.values(), win.graph):
            p.close()
        box = ExportDialog(win, win.active(), win.current())
        for c in (*box.checks.values(), *box.fmt.values()):
            c.setChecked(True)
        box.dpi.setValue(100)
        box.folder.setText(str(out))
        win.exported = lambda *_: None
        box.go()
        files = [f for f in out.rglob("*") if f.is_file()]
        assert len(files) > 80 and all(f.stat().st_size for f in files), f"only {len(files)} files saved"
        assert {f.suffix for f in files} == {".xlsx", ".txt", ".csv", ".tiff", ".jpg", ".png", ".pdf", ".svg", ".pptx", ".html", ".json"}
        assert len(load_file(Path(folder) / "table.xlsx")[0].x) == 60
        if sys.stdout:                      # None in a windowed .exe
            print(f"{APP} {VERSION}: self test passed, {len(files)} files")


def main():
    if "--selftest" in sys.argv:
        try:
            i = sys.argv.index("--selftest")
            self_test(*sys.argv[i + 1:i + 2])
        except Exception:                   # a windowed .exe has no console, so keep the reason in a file
            import traceback
            Path("xview_selftest.log").write_text(traceback.format_exc(), encoding="utf-8")
            sys.exit(1)
        sys.exit(0)
    app = QApplication.instance() or QApplication(sys.argv)
    app.setApplicationName(APP)
    app.setStyle("Fusion")
    app.setPalette(light_palette())
    app.setStyleSheet(QSS)
    win = Main()
    win.show()
    QTimer.singleShot(3000, win.look_for_update)              # after the window is ready, so that it never delays the start
    if SPLASH is not None:
        SPLASH.finish(win)
    if len(sys.argv) > 1:
        win.add_files(sys.argv[1:])
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
