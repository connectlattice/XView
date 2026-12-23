# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""XView (XRD, XRR, rocking curves): desktop interface. Start with:  python app.py"""
from __future__ import annotations

import html
import json
import math
import re
import sys
import time
from copy import deepcopy
from dataclasses import replace
from pathlib import Path

from PySide6.QtCore import QPoint, QSettings, QSize, Qt, QTimer, QUrl
from PySide6.QtGui import (QAction, QActionGroup, QColor, QDesktopServices, QIcon, QImage, QKeySequence, QPainter, QPalette,
                           QPixmap)
from PySide6.QtNetwork import QNetworkAccessManager, QNetworkProxyFactory, QNetworkReply, QNetworkRequest, QSslSocket
from PySide6.QtWidgets import (
    QAbstractItemView, QApplication, QCheckBox, QColorDialog, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox,
    QFileDialog, QFormLayout, QFrame, QGridLayout, QGroupBox, QHBoxLayout, QHeaderView, QInputDialog, QLabel, QLineEdit,
    QListWidget, QListWidgetItem, QMainWindow, QMenu, QMenuBar, QMessageBox, QProgressDialog, QProgressBar, QPushButton, QScrollArea, QSizePolicy, QSpinBox, QSplitter,
    QTableWidget, QTableWidgetItem, QTabWidget, QTextBrowser, QToolButton, QVBoxLayout, QWidget)

import matplotlib
matplotlib.use("QtAgg")
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.figure import Figure

import numpy as np

import xv_colors as fc
import xv_export as fx
import xv_model as xm
import xv_plots as pp
from xv_core import (CU_KA1, MATERIALS, SHAPES, Options, angle_of, critical_angle, d_of, electron_density, mass_density, own_lines, parse_hkl, process,
                     q_of, reference_lines, save_table, spacing, table_columns, table_rows)
from xv_read import KINDS, SUPPORTED, WAVELENGTHS, DataError, load_file

APP = "XView"
VERSION = "1.1"
COPYRIGHT = "Copyright (C) 2026 Shahbaz Afzal and the XView contributors"
WEBSITE = "https://connectlattice.net"
EMAIL = "shahbazafzal2216@gmail.com"
SOURCE = "https://github.com/connectlattice/XView"
RELEASES = "https://api.github.com/repos/connectlattice/XView/releases?per_page=20"
HERE = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parent))    # also right inside the .exe
STRIP = "#1B7F45"                      # green of the title strip
TABS = (("scan", "Scan"), ("XRD", "XRD"), ("XRR", "XRR"), ("RC", "Rocking curve"), ("all", "All"))
NOUNS = {"XRD": "XRD scan", "XRR": "XRR curve", "RC": "rocking curve"}
VIEW_KEYS = ("scale", "x", "norm", "offset", "fit", "labels")
FIRST_VIEWS = {"XRD": pp.View(offset=1.2), "XRR": pp.View(offset=1.2), "RC": pp.View(scale="lin")}
SCALES = {"XRD": (("Log scale", "log"), ("Linear scale", "lin")),
          "XRR": (("Log scale", "log"), ("Linear scale", "lin"), ("I × q⁴, log scale", "q4")),
          "RC": (("Linear scale", "lin"), ("Log scale", "log"))}
X_AXES = {"XRD": (("against 2θ", "angle"), ("against q", "q")), "XRR": (("against 2θ", "angle"), ("against q", "q")),
          "RC": (("against the angle", "angle"), ("centered at 0°", "center"))}
# parts of notes that deserve a look at the note
WARN = ("not reliable", "points across", "do not agree", "additional peak", "No clear", "No peak", "Too few", "too short", "negative",
        "saturated", "uncertain", "approximate", "not moved", "not known", "does not show", "should have", "No second peak")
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


class AxesDialog(QDialog):
    """Range, increment and minor ticks of the axes in the visible plot. Changes show at once."""
    NAMES = {f"{k}_{a}": name for k in ("xrd", "xrr", "rc") for a, name in (
        ("a", "Angle"), ("q", "q"), ("d", "Distance from the center"), ("log", "Intensity, log scale"),
        ("lin", "Intensity, linear scale"), ("q4", "Intensity × q⁴"))} | {
        "fft_x": "Thickness", "fft_y": "Strength", "depth_x": "Depth", "depth_y": "Density"}

    def __init__(self, win):
        super().__init__(win)
        self.win, self.shown, self.rows = win, None, {}
        self.setWindowTitle("Axes")
        v = QVBoxLayout(self)
        info = QLabel("Empty fields are automatic; the gray number is the current value. "
                      "The settings apply to all measurements and to exported figures.", wordWrap=True)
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
        b = QPushButton("Close")
        b.setAutoDefault(False)
        b.clicked.connect(self.close)
        h.addWidget(b)
        v.addLayout(h)
        v.addStretch(1)
        self.setMinimumWidth(560)

    def found(self):
        """{axis name: (unit, is log, low, high, step)} of the visible plot."""
        out = {}
        for ax in self.win.visible_plot().fig.axes:
            for which, (name, unit) in getattr(ax, "fv_axes", {}).items():
                lim = ax.get_xlim() if which == "x" else ax.get_ylim()
                ticks = ax.get_xticks() if which == "x" else ax.get_yticks()
                log = (ax.get_xscale() if which == "x" else ax.get_yscale()) == "log"
                step = ticks[1] - ticks[0] if len(ticks) > 1 else 0
                out.setdefault(name, (unit, log, *lim, step))
        return out

    def sync(self):
        """Called after every redraw."""
        now = self.found()
        if (key := [(n, v[0]) for n, v in now.items()]) != self.shown:
            self.build(now)
            self.shown = key
        for n, (_, log, lo, hi, step) in now.items():
            for w, value in zip(self.rows[n][:3], (lo, hi, step)):
                w.setPlaceholderText("" if w is self.rows[n][2] and log else f"{value:.4g}")
            self.rows[n][2].setEnabled(not log)
            self.rows[n][3].setEnabled(not log)

    def build(self, now):
        while self.grid.count():
            w = self.grid.takeAt(0).widget()
            w.hide()
            w.deleteLater()
        self.rows = {}
        for c, t in enumerate(("Axis", "From", "To", "Increment", "Minor ticks")):
            self.grid.addWidget(QLabel(f"<b>{t}</b>"), 0, c)
        order = [n for n in self.NAMES if n in now]
        for r, n in enumerate(order, 1):
            unit, log = now[n][:2]
            a = self.win.axis.get(n, pp.Axis())
            self.grid.addWidget(QLabel(self.NAMES[n] + (f" ({unit})" if unit else "")), r, 0)
            edits = []
            for c, v in enumerate((a.lo, a.hi, a.step), 1):
                w = QLineEdit("" if v is None else f"{v:.6g}")
                w.setMinimumWidth(80)
                w.editingFinished.connect(self.apply)
                self.grid.addWidget(w, r, c)
                edits.append(w)
            minor = QSpinBox(minimum=0, maximum=9)
            minor.setValue(a.minor)
            minor.valueChanged.connect(self.apply)
            self.grid.addWidget(minor, r, 4)
            self.rows[n] = (*edits, minor, log)

    def apply(self, *_):
        new, problems = {}, []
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
            x = pp.Axis(a, b, s, minor.value())
            if x != pp.Axis():
                new[n] = x
        self.error.setText("\n".join(problems))
        rest = {n: a for n, a in self.win.axis.items() if n not in self.rows}
        if {**rest, **new} != self.win.axis:
            self.win.axis = {**rest, **new}
            self.win.refresh_plot()

    def from_view(self):
        for n, (_, _, lo, hi, _) in self.found().items():
            for w, v in zip(self.rows[n][:2], (lo, hi)):
                w.setText(f"{v:.4g}")
        self.apply()

    def reset(self):
        self.win.axis = {n: a for n, a in self.win.axis.items() if n not in self.rows}
        self.shown = None
        self.error.clear()
        self.win.refresh_plot()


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


class Plot(QWidget):
    def __init__(self):
        super().__init__()
        self.fig = Figure(layout="constrained", facecolor="white", dpi=100)
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.bar = Toolbar(self.canvas, self, coordinates=False)
        self.bar.setMinimumWidth(190)
        self.bar.setStyleSheet("QToolBar{border:0}")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.top = QHBoxLayout()
        self.top.addWidget(self.bar, 1)
        lay.addLayout(self.top)
        self.second = QHBoxLayout()
        lay.addLayout(self.second)
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setFrameShape(QScrollArea.NoFrame)
        self.scroll.setWidget(self.canvas)
        lay.addWidget(self.scroll, 1)

    def redraw(self, draw, message="", min_height=0):
        self.fig.clear()
        self.canvas.setMinimumHeight(min_height)
        if message:
            self.fig.text(0.5, 0.5, message, ha="center", va="center", fontsize=12, color="#5B6470", wrap=True)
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


def demo_files():
    order = ("XRD", "XRR", "RC")
    return [f for kind in order for f in sorted((HERE / "demo").glob(f"demo_synthetic_{kind}_*"))]


class Entry:
    """One row in the file list."""
    def __init__(self, scan):
        self.scan = scan
        self.label = scan.label
        self.color = None      # chosen by hand; None = from the palette
        self.legend_text = ""  # typed by hand; empty = automatic
        self.kind_set = None   # type chosen by hand
        self.lam_set = None    # wavelength chosen by hand, Å
        self.add, self.hide = [], []       # peaks added and removed by hand, 2θ
        self.model = None      # XRR layer model
        self.use = True
        self.result = None
        self.error = "Not calculated yet"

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
        self.result, self.error = None, ""
        try:
            self.result = process(self.scan, self.kind, self.lam, options, self.add, self.hide)
            if not (self.lam_set or self.scan.lam) and self.kind != "RC":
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
        self.resize(min(1380, room.width() - 40), min(800, room.height() - 60))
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
        self.more = QTableWidget(5, 3)
        self.more.setHorizontalHeaderLabels(["", "Value", "Limits"])
        self.more.verticalHeader().hide()
        self.more.setColumnWidth(0, 270)
        self.more.setColumnWidth(1, 120)
        self.more.horizontalHeader().setStretchLastSection(True)
        self.more.itemChanged.connect(self.edited)
        self.more.setMinimumHeight(216)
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
        self.b_undo = QPushButton("Undo")
        self.b_undo.setToolTip("Back to the values before the last fit")
        self.b_undo.clicked.connect(self.undo)
        self.b_all = QPushButton("Fit all ticked")
        self.b_all.setToolTip("Fit every ticked XRR curve in the file list with these layers and limits")
        self.b_all.clicked.connect(self.start_all)
        for b in (self.b_fit, self.b_refine, self.b_undo, self.b_all):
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
        sp.addWidget(left)
        sp.addWidget(self.plot)
        sp.setSizes([640, 740])
        sp.setCollapsible(0, False)
        QVBoxLayout(self).addWidget(sp)
        self.timer = QTimer(self, interval=0)
        self.timer.timeout.connect(self.work)
        self.show_entry(entry)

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
        model = deepcopy(old) if old else xm.new_model(["AlN", "Sapphire (0006)"], thick[:1] or [30.0])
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
            a.setToolTip(f"± {v.err:.2g}" if v.err == v.err else "")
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
                ("Beam wider than the sample below 2θ (°)", m.spill, "At small angles part of the beam misses the sample, so the intensity rises first.\n"
                                                                    "sin θ = beam height / sample length"),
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
        self.filling = False
        self.show_plot()

    def changed(self, select=None):
        """The user changed the model."""
        self.model.fitted, self.model.chi, self.model.notes = False, float("nan"), []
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
    def start(self, refine=False):
        self.stop()
        self.before = deepcopy(self.model)
        try:
            self.problem = xm.Problem(self.model, self.entry.scan.x, self.entry.scan.y, self.entry.lam)
            self.steps = xm.fit(self.problem, refine=refine)
            next(self.steps)
        except (ValueError, StopIteration) as e:
            self.steps, self.queue = None, []
            if str(e):
                QMessageBox.information(self, APP, str(e))
            return
        for w in (self.table, self.more, self.r_min, self.r_max, self.which, self.b_refine, self.b_undo, self.b_all):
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
        if time.monotonic() - self.drawn > 0.7:
            self.problem.store(best)
            self.show_plot()
            self.drawn = time.monotonic()

    def finish(self):
        self.timer.stop()
        self.progress.setValue(0)
        for w in (self.table, self.more, self.r_min, self.r_max, self.which, self.b_refine, self.b_undo, self.b_all):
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
        elif not self.steps:
            notes.insert(0, "Check the layers and their limits, then click Fit.")
        self.note.setText("<br>".join(map(html.escape, notes)))
        self.note.setVisible(bool(notes))
        self.b_undo.setEnabled(self.before is not None and not self.steps)
        try:
            y = xm.Problem(m, self.entry.scan.x, self.entry.scan.y, self.entry.lam).curve(self.entry.scan.x)
        except ValueError as e:
            self.plot.redraw(None, str(e))
            return
        r = self.entry.result
        if r is None:
            self.plot.redraw(None, self.entry.error)
            return
        r = replace(r, y=self.entry.scan.y, unit=self.entry.scan.unit, model=m, fits=[(self.entry.scan.x, y)])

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
        self.plot.redraw(one)

    def closeEvent(self, e):
        self.stop()
        super().closeEvent(e)


class ReferenceDialog(QDialog):
    """Lines of known materials for XRD plots."""
    def __init__(self, win):
        super().__init__(win)
        self.setWindowTitle("Reference lines")
        self.resize(430, 520)
        v = QVBoxLayout(self)
        v.addWidget(QLabel("The lines come from usual lattice constants at room temperature. Composition and strain move "
                           "the real peaks, for example those of AlScN away from AlN.", wordWrap=True))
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
        self.own = QLineEdit(win.own_lines, placeholderText="35.90 AlScN 002; 41.68 Al₂O₃ 006")
        self.own.setToolTip("2θ for Cu Kα1 (1.540593 Å). With another wavelength, XView moves the lines to the right place.")
        v.addWidget(self.own)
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
                              ("compare", "Comparison figures: XRD, XRR, rocking curves", any(len(g) > 1 for g in self.groups.values())),
                              ("grid", "All measurements in one figure, 3 per row", False),
                              ("csv", "Data and fits, one file per measurement (.csv)", False)):
            c = QCheckBox(text)
            c.setChecked(on)
            if key == "grid" and not many:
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
                        ("Resolution", self.dpi), ("File types", types)):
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
                        self.frame.value(), self.line.value(), self.dpi.value(), **self.win.colors())

    def reset(self):
        d = pp.Style()
        for w, v in ((self.width, d.width_mm), (self.height_, d.height_mm), (self.label, d.label_pt),
                     (self.tick, d.tick_pt), (self.frame, d.frame_lw), (self.line, d.line_lw), (self.dpi, d.dpi)):
            w.setValue(v)
        for k, c in self.fmt.items():
            c.setChecked(k == d.fmt)

    def compare(self, kind, st):
        group = self.groups[kind]
        return pp.compare_figure(self.win.legend_items(group), st, self.win.view(kind), self.win.looks(group))

    def preview(self):
        st, key, e = self.style_(), self.which.currentData(), self.current
        figs = [pp.scan_figure(e.result, st, self.win.view(e.kind), p) for p in self.win.parts(e.kind, e)] if key == "scan" else [self.compare(key, st)]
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
        short = {"XRD": "XRD", "XRR": "XRR", "RC": "Rocking_curves"}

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
                    data(f"{short[k]}_results.csv", lambda p, k=k, g=group: save_table(k, [(e.scan, e.result) for e in g], p))
            fitted = [(e.label, e.result.model) for e in self.groups["XRR"] if e.result.model]
            if fitted:
                data("XRR_layer_models.csv", lambda p: xm.save_models(fitted, p))
        for n, e in zip(names, self.entries):
            if on["csv"]:
                data(f"{n}_data_and_fits.csv", lambda p, e=e: fx.save_csv(fx.scan_columns(e.label, e.result), p))
            if on["each"]:
                parts = win.parts(e.kind, e)
                for part in parts:
                    tail = {"gauss": "_gauss_fit", "fft": "_thickness", "depth": "_density_profile"}.get(part, "")
                    figure(f"{n}{tail}", e.legend, lambda e=e, part=part: pp.scan_figure(e.result, st, views[e.kind], part))
        if on["compare"]:
            for k, group in self.groups.items():
                if group:
                    figure(f"Compare_{short[k]}", f"Comparison, {KINDS[k]}", lambda k=k: self.compare(k, st))
        if on["grid"]:
            items = [(pp.shorten(e.legend, 44), e.result) for e in self.entries]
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
        self.axes_dialog = self.model_dialog = None
        try:
            self.user_palettes = json.loads(self.settings.value("palettes", "") or "{}")
            ColorPopup.recent = json.loads(self.settings.value("recent", "") or "[]")
            saved = json.loads(self.settings.value("views", "") or "{}")
            self.materials = [m for m in json.loads(self.settings.value("materials", "") or "[]") if m in MATERIALS]
        except ValueError:
            self.user_palettes, saved, self.materials = {}, {}, []
        self.own_lines = str(self.settings.value("own_lines", "") or "")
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
        row.addWidget(b_open)
        row.addWidget(self.b_remove)
        row.addStretch(1)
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

        box = QGroupBox("Set type and wavelength")
        g = QGridLayout(box)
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
        g.addWidget(QLabel("Type"), 0, 0)
        g.addWidget(self.kind_box, 0, 1)
        g.addWidget(QLabel("Wavelength"), 0, 2)
        g.addWidget(self.lam_box, 0, 3)
        g.setColumnStretch(1, 1)
        g.setColumnStretch(3, 1)
        h = QHBoxLayout()
        for text, fn, tip in (("Apply to all", lambda: self.apply_kind(True), ""),
                              ("Apply to selected", lambda: self.apply_kind(False), ""),
                              ("Use file values", self.use_file_values, "Go back to the type and wavelength found in each file.")):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            h.addWidget(b)
        g.addLayout(h, 1, 0, 1, 4)
        lv.addWidget(box)

        box = QGroupBox("Analysis")
        g = QGridLayout(box)
        self.shape = QComboBox()
        for key, name in SHAPES.items():
            self.shape.addItem(name, key)
        self.shape.setToolTip("Shape of the fitted peaks (XRD and rocking curves)")
        self.limit = QDoubleSpinBox(decimals=0, minimum=2, maximum=1000, singleStep=1, suffix=" × noise")
        self.limit.setToolTip("XRD: a peak must stand out this much from the noise. Lower it to find weaker peaks.")
        self.rc_peaks = QComboBox()
        self.rc_peaks.addItem("One peak", 1)
        self.rc_peaks.addItem("Two peaks", 2)
        self.rc_peaks.setToolTip("Two peaks: for a narrow peak on a broad one. Both widths are given.")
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
        for i, (name, w) in enumerate((("Peak shape", self.shape), ("Rocking curve", self.rc_peaks), ("Smallest peak", self.limit),
                                       ("Align peak to", self.align), ("Instrument width", self.width_), ("XRR range", pair))):
            g.addWidget(QLabel(name), i // 2, 2 * (i % 2))
            g.addWidget(w, i // 2, 2 * (i % 2) + 1)
        g.setColumnStretch(1, 1)
        g.setColumnStretch(3, 1)
        self.background = QCheckBox("Subtract background")
        self.background.setToolTip("XRD only")
        self.ka2 = QCheckBox("Kα2 in the beam")
        self.ka2.setToolTip("XRD without a monochromator: every peak is fitted together with its Kα2 partner of half the height.")
        self.cps = QCheckBox("Counts per second")
        self.cps.setToolTip("Divide the counts by the time per point, if the file gives it")
        h = QHBoxLayout()
        for w in (self.background, self.ka2, self.cps):
            h.addWidget(w)
            w.toggled.connect(self.recalculate)
        h.addStretch(1)
        g.addLayout(h, 3, 0, 1, 4)
        for w in (self.limit, self.align, self.width_, self.r_min, self.r_max):
            w.setKeyboardTracking(False)
            w.valueChanged.connect(self.recalculate)
        for w in (self.shape, self.rc_peaks):
            w.currentIndexChanged.connect(self.recalculate)
        lv.addWidget(box)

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
        self.labels.setToolTip("Write 2θ at every peak")
        self.b_refs = QPushButton("Reference lines…")
        self.b_refs.setToolTip("Mark the peaks of known materials")
        self.b_refs.clicked.connect(self.edit_references)
        self.tabs = QTabWidget()
        self.plots = {}
        for key, name in TABS:
            self.plots[key] = Plot()
            self.tabs.addTab(self.plots[key], name)
        self.tabs.currentChanged.connect(self.tab_changed)
        self.fit = QTimer(self, singleShot=True, interval=150)
        self.fit.timeout.connect(lambda: self.tabs.currentIndex() < 4 and self.refresh_plot())
        for key in ("scan", *KINDS):
            self.plots[key].canvas.mpl_connect("resize_event", lambda *_: self.fit.start())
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
        self.b_axes = QPushButton("Axes…")
        self.b_axes.setToolTip("Range, increment and minor ticks of the x and y axes")
        self.b_axes.clicked.connect(self.open_axes)
        for w in (self.b_model, self.show_xrr, self.show_rc, self.scale, self.x_axis, self.b_axes):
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
        self.pal_label = QLabel("Colors")
        self.c_data = ColorButton(self, "data_color", "Data", "Color of the measured curve")
        self.c_fit = ColorButton(self, "fit_color", "Fit", "Color of the fit")
        for w in (self.norm, self.offset_label, self.offset, self.fit_on, self.labels, self.b_refs,
                  self.pal_label, self.pal, self.spread, self.reverse, self.c_data, self.c_fit):
            ch2.addWidget(w)
        self.fill_palettes(self.settings.value("palette", "Default"))
        self.spread.setChecked(self.settings.value("spread", "false") in (True, "true"))
        self.reverse.setChecked(self.settings.value("reverse", "false") in (True, "true"))
        self.pal.activated.connect(self.palette_chosen)
        for w in (self.spread, self.reverse):
            w.toggled.connect(self.colors_changed)
        self.controls, self.controls2 = corner, row2        # moved into the visible tab
        self.shown_view = None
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
        m.addSeparator()
        self.a_remove = add(m, "&Remove selected from list", self.remove, None, "The files themselves are not touched")
        self.a_clear = add(m, "Remove &all from list", self.remove_all, None, "The files themselves are not touched")
        m.addSeparator()
        add(m, "E&xit", self.close, QKeySequence.Quit)

        m = bar.addMenu("&Import")
        add(m, "&Files…", self.open_dialog, QKeySequence.Open, "XRD, XRR and rocking curve files of any diffractometer")
        add(m, "F&older…", self.open_folder, "Ctrl+Shift+O", "All measurement files in one folder")
        self.m_recent = m.addMenu("&Recent files")
        self.m_recent.aboutToShow.connect(self.fill_recent)
        if (HERE / "demo").is_dir():
            m.addSeparator()
            add(m, "&Demo data (synthetic)", lambda: self.add_files(demo_files(), remember=False))

        m = bar.addMenu("&Edit")
        self.a_copy = add(m, "Copy results &table", lambda: self.table.copy(True), "Ctrl+Shift+C", "Ready to paste into Origin or Excel")
        self.a_copyplot = add(m, "Copy &plot as picture", self.copy_plot, "Ctrl+Shift+P", "The visible plot, at 300 dpi")
        m.addSeparator()
        self.a_legend = add(m, "&Legend text…", lambda: self.edit_legend(self.selected()[0]))
        self.a_color = add(m, "&Color of selected…", lambda: self.color_menu(self.selected(), self.selected()[0]))
        add(m, "All colors from pale&tte", self.reset_colors)
        m.addSeparator()
        self.a_peaks = add(m, "Find peaks &automatically again", self.reset_peaks, None, "Undo the peaks you added or removed in the selected scan")
        add(m, "Use type and wavelength from &files", self.use_file_values)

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
        self.a_axes = add(m, "&Axes…", self.open_axes, "Ctrl+Shift+A", "Range, increment and minor ticks")
        add(m, "All axes a&utomatic", self.reset_axes)
        add(m, "Reset &zoom", lambda: self.visible_plot().bar.home(), "Ctrl+0")
        add(m, "&Reference lines…", self.edit_references, "Ctrl+R", "Mark the peaks of known materials")

        m = bar.addMenu("&Tools")
        add(m, "&Calculator…", self.open_calculator, "Ctrl+K", "2θ, d and q, lattice constant, crystallite size, thickness, density")
        self.a_model = add(m, "XRR &layer model…", self.open_model, "Ctrl+L", "Fit thickness, density and roughness of every layer")
        self.a_header = add(m, "File &header…", lambda: HeaderDialog(self, self.current()).exec(), "Ctrl+I",
                            "All settings and values the diffractometer wrote in the selected file")
        add(m, "My &palettes…", self.edit_palettes)
        m.addSeparator()
        add(m, "&Reset all settings…", self.reset_settings)

        m = bar.addMenu("&Help")
        add(m, "&User guide", lambda: self.open_guide(), QKeySequence.HelpContents)
        add(m, "How the &values are calculated", lambda: self.open_guide("Calculations"))
        add(m, "Which &files can be opened", lambda: self.open_guide("Files"))
        add(m, "&Keyboard shortcuts", self.show_shortcuts)
        m.addSeparator()
        self.a_update = add(m, "&Check for updates…", self.check_updates)
        add(m, "&Report a problem", lambda: QDesktopServices.openUrl(QUrl(f"{SOURCE}/issues")))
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
        self.a_export.setEnabled(self.b_export.isEnabled())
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
        if self.axes_dialog is not None:
            self.axes_dialog.shown = None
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
                "<p>Analysis and plotting of X-ray diffraction (XRD), X-ray reflectivity (XRR) and rocking curves, "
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

    def check_updates(self):
        """Asks GitHub for the newest version. Runs only when the user asks for it, and sends nothing about the user."""
        if self.net is None:
            QNetworkProxyFactory.setUseSystemConfiguration(True)
            self.net = QNetworkAccessManager(self)
        request = QNetworkRequest(QUrl(RELEASES))
        request.setHeader(QNetworkRequest.UserAgentHeader, APP)
        request.setRawHeader(b"Accept", b"application/vnd.github+json")
        request.setTransferTimeout(20000)
        self.a_update.setEnabled(False)
        reply = self.net.get(request)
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
            tag = newest_release(json.loads(bytes(reply.readAll())))
        except (ValueError, KeyError, TypeError, AttributeError):
            self.update_box("Could not check for updates.", "GitHub did not answer. Check your internet connection and try "
                            "again, or look at the releases page yourself.", "Open releases page", page)
            return
        if tag and version_key(tag) > version_key(VERSION):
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

    def reset_settings(self):
        if QMessageBox.question(self, APP, "Reset colors, axes, plot and figure settings, reference lines and the recent file list to the "
                                "defaults, and delete your own palettes?\n\nThe open measurements stay. "
                                "This cannot be undone.") != QMessageBox.Yes:
            return
        self.settings.clear()
        self.user_palettes, self.axis, ColorPopup.recent, self.materials, self.own_lines = {}, {}, [], [], ""
        self.views, self.shown_view = {k: replace(v) for k, v in FIRST_VIEWS.items()}, None
        for b in (self.c_data, self.c_fit):
            b.set(None)
        self.fill_palettes("Default")
        self.spread.setChecked(False)
        self.reverse.setChecked(False)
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
        return {b.field: b.color for b in (self.c_data, self.c_fit)} | {"axes": self.axis}

    def visible_plot(self):
        return list(self.plots.values())[self.tabs.currentIndex()]

    def open_axes(self):
        if self.axes_dialog is None:
            self.axes_dialog = AxesDialog(self)
        self.axes_dialog.shown = None
        self.axes_dialog.sync()
        self.axes_dialog.show()
        self.axes_dialog.raise_()

    def looks(self, group):
        """(color, line style) of every curve in the comparison"""
        auto = fc.curve_colors(self.palette_now()[1], len(group), self.spread.isChecked(), self.reverse.isChecked())
        return [(e.color, "-") if e.color else a for e, a in zip(group, auto)]

    @staticmethod
    def legend_items(group):
        """[(legend text, result), ...] of the comparison. A beginning that all names share is left out."""
        names = [e.label for e in group]
        if len(group) > 1:
            k = min(map(len, names))
            while k and (len({n[:k] for n in names}) > 1 or names[0][k - 1] not in "_- ."):
                k -= 1
            if all(len(n) > k for n in names):
                names = [n[k:] for n in names]
        return [(e.legend_text or pp.shorten(n, 44), e.result) for e, n in zip(group, names)]

    def edit_legend(self, row):
        e = self.entries[row]
        text, ok = QInputDialog.getText(self, "Legend text", f"Legend text for {e.label}\n(leave empty for automatic):",
                                        text=e.legend_text)
        if ok:
            e.legend_text = text.strip()
            self.refresh_view()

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
        m.addAction("Legend text…", lambda: self.edit_legend(rows[0]))
        m.addAction("Set all colors from palette", self.reset_colors)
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
        failed, first_new = [], len(self.entries)
        have = {e.scan.path for e in self.entries}
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            for p in map(Path, paths):
                p = p.resolve()
                if p in have:
                    continue
                try:
                    self.entries += [Entry(s) for s in load_file(p)]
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

    # ---- type, wavelength, peaks ----------------------------------------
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
            self.recalculate()

    def references(self):
        return tuple(reference_lines(self.materials) + own_lines(self.own_lines))

    # ---- calculate and show ---------------------------------------------
    def options(self):
        return Options(shape=self.shape.currentData(), background=self.background.isChecked(), limit=self.limit.value(),
                       ka2=self.ka2.isChecked(), instrument=self.width_.value(), align=self.align.value(), cps=self.cps.isChecked(),
                       refs=self.references(), r_min=self.r_min.value(), r_max=self.r_max.value(), rc_peaks=self.rc_peaks.currentData())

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
        opt = self.options()
        self.busy = True
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            for i, e in enumerate(self.entries):
                e.run(opt)
                fixed = Qt.ItemIsSelectable | Qt.ItemIsEnabled
                it = self.files.item(i, 1)
                it.setFlags(fixed)
                it.setText({"RC": "Rocking"}.get(e.kind, e.kind) + {"PHI": " φ", "CHI": " χ"}.get(e.scan.axis if e.kind == "RC" else "", ""))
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
        return [e for e in self.entries if e.use and e.result and e.kind == kind]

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
        used = {id(e): c for kind in KINDS for group in [self.active_kind(kind)] for e, (c, _) in zip(group, self.looks(group))}
        for i, e in enumerate(self.entries):
            c = used.get(id(e)) or e.color
            self.files.item(i, 5).setIcon(strip_icon([c], 28, 14) if c else QIcon())
        self.busy = False
        self.fill_table()
        notes = [] if cur is None else (cur.result.notes if cur.result else [cur.error])
        self.note.setVisible(bool(notes))
        self.sync_menus()
        self.note.setText("" if cur is None else f"<b>{html.escape(cur.label)}</b>: " + "<br>".join(map(html.escape, notes)))
        self.refresh_plot()

    def fill_table(self):
        """Peaks of the selected XRD scan (or of all ticked ones in the XRD tab); one row per measurement for XRR and rocking curves"""
        def text(v, key):
            if isinstance(v, str):
                return v or "–"
            if v is None or v != v:
                return "–"
            digits = {"x": ".4f", "center": ".4f", "d": ".5f", "fwhm": ".4f", "direct": ".4f", "gauss": ".4f", "tc": ".3f", "arcsec": ".1f",
                      "r2": ".5f", "gauss_r2": ".5f", "eta": ".0f"}.get(key, ".4g")
            return format(v, digits).replace("-", "−")
        kind, cur = self.table_kind(), self.current()
        group = self.active_kind(kind)
        if kind == "XRD" and TABS[self.tabs.currentIndex()][0] == "scan":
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
        for r, (e, row) in enumerate(rows):
            for c, t in enumerate([e.label] + row):
                it = QTableWidgetItem(t)
                if c and cols[c - 1][0] != "ref":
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
            self.sync_menus()
            self.refresh_plot()

    # ---- plot settings of each kind of data -----------------------------
    def view_changed(self, *_):
        kind = self.shown_view
        if kind is None:
            return
        old, scale = self.views[kind], self.scale.currentData()
        self.views[kind] = replace(old, scale=scale, x=self.x_axis.currentData(), norm=self.norm.isChecked(),
                                   offset=self.offset.value(), fit=self.fit_on.isChecked(), labels=self.labels.isChecked())
        self.settings.setValue("views", json.dumps({k: {n: getattr(v, n) for n in VIEW_KEYS} for k, v in self.views.items()}))
        self.refresh_plot()

    def show_view(self, kind):
        """Put the settings of this kind of data into the controls."""
        if kind == self.shown_view:
            return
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
        self.labels.setChecked(v.labels)
        self.shown_view = kind

    def view(self, kind):
        return replace(self.views[kind], refs=self.references() if kind == "XRD" else ())

    def parts(self, kind, entry=None):
        """The plots of one measurement: "fit", "gauss", "fft" """
        if kind == "XRR":
            parts = self.show_xrr.currentData().split("|")
            if entry is not None and entry.result and not entry.result.model:           # no layer model yet
                parts = [p for p in parts if p != "depth"] or ["fit"]
            return parts
        if kind == "RC":
            return ["fit"] if self.rc_peaks.currentData() == 2 else self.show_rc.currentData().split("|")
        return ["fit"]

    def part_title(self, part, two):
        return {"gauss": "Gauss fit", "fit": f"{SHAPES[self.shape.currentData()]} fit", "fft": "Thickness", "depth": "Density"}[part] if two else ""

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
        self.show_rc.setVisible(scan and kind == "RC" and self.rc_peaks.currentData() == 1)
        for w in (self.scale, self.x_axis):
            w.setVisible(key != "all")
        for w in (self.norm, self.offset, self.offset_label, self.pal_label, self.pal, self.spread, self.reverse):
            w.setVisible(compare)
        self.fit_on.setVisible(scan)
        self.labels.setVisible(scan and kind == "XRD")
        self.b_refs.setVisible(kind == "XRD" and key != "all")
        self.b_refs.setText("Reference lines (set)…" if self.references() else "Reference lines…")
        for w in (self.c_data, self.c_fit):
            w.setVisible(not compare)
        self.plots[key].top.addWidget(self.controls)
        self.plots[key].second.addWidget(self.controls2)
        self.controls.show()
        self.controls2.show()
        plot, good = self.plots[key], self.active()
        style = self.colors()
        if not self.entries:
            plot.redraw(None, "Open XRD, XRR or rocking curve files of any diffractometer, or drop them here.\n\n"
                        ".raw   .ras   .rasx   .brml   .xrdml   .uxd   .asc   .txt   .xy   .csv   .xlsx")
        elif scan and cur is None:
            plot.redraw(None, "Select a measurement in the list.")
        elif scan:
            def one(f):
                w, h = f.get_size_inches() * 72
                f.suptitle(cur.legend, fontsize=11, color=pp.INK)
                parts, st = self.parts(kind, cur), replace(pp.SCREEN, **style)
                for i, part in enumerate(parts, 1):
                    ax = f.add_subplot(1, len(parts), i)
                    pp.draw_scan(ax, cur.result, st, self.view(kind), part, (w / len(parts) - 70, h - 75))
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
                ax = f.add_subplot()
                pp.draw_compare(ax, self.legend_items(group), st, self.view(key), self.looks(group), (w - 70, h - 55))
                if pp.has_legend(ax):
                    pp.legend_inside([ax], w - 70, h - 55, st)
                else:
                    f.suptitle(group[0].legend, fontsize=11, color=pp.INK)
            plot.redraw(many, "" if group else f"No {NOUNS[key]} is ticked.\nIf XView took a file for another type, "
                        "change it on the left under “Set type and wavelength”.")
        else:
            cols = min(3, len(good))
            rows = -(-len(good) // cols)

            def grid(f):
                w, h = f.get_size_inches() * 72
                axs = f.subplots(rows, cols, squeeze=False).ravel()
                for ax, e in zip(axs, good):
                    pp.draw_scan(ax, e.result, replace(pp.SCREEN_SMALL, **{**style, "axes": {}}), self.view(e.kind), "fit", (w / cols - 60, h / rows - 60))
                    ax.set_title(pp.shorten(e.legend, 40), fontsize=9, color=pp.INK)
                for ax in axs[len(good):]:
                    ax.set_axis_off()
            plot.redraw(grid, min_height=230 * rows)
        self.b_axes.setEnabled(key != "all" and any(getattr(a, "fv_axes", None) for a in plot.fig.axes))
        self.b_axes.setText("Axes (set)…" if self.axis else "Axes…")
        if self.axes_dialog is not None and self.axes_dialog.isVisible():
            self.axes_dialog.sync()

    # ---- export ---------------------------------------------------------
    def export(self):
        if self.active():
            ExportDialog(self, self.active(), self.current()).exec()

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


def self_test():
    """XView --selftest: opens the demo files and saves every kind of output. Exit code 0 = all fine."""
    import os
    import tempfile
    os.environ["QT_QPA_PLATFORM"] = "offscreen"
    app = QApplication(sys.argv[:1])
    with tempfile.TemporaryDirectory() as d:
        out = Path(d) / "out"
        win = Main(QSettings(str(Path(d) / "test.ini"), QSettings.IniFormat))
        win.materials = ["AlN", "Al₂O₃ (sapphire)"]
        win.add_files(demo_files(), remember=False)
        win.show()
        assert win.entries[0].scan.path.name in win.windowTitle()
        kinds = {e.kind for e in win.entries if e.result}
        assert kinds == set(KINDS), f"demo files: {kinds}"
        e = next(e for e in win.entries if e.kind == "XRR")
        dialog = ModelDialog(win, e)
        dialog.start(refine=True)
        while dialog.steps:
            dialog.work()
        assert e.result.model.fitted and abs(e.model.layers[0].thickness.value - 20) < 0.5, "layer model"
        dialog.close()
        for i in range(win.tabs.count()):
            win.tabs.setCurrentIndex(i)
            app.processEvents()
        box = ExportDialog(win, win.active(), win.current())
        for c in (*box.checks.values(), *box.fmt.values()):
            c.setChecked(True)
        box.dpi.setValue(100)
        box.folder.setText(str(out))
        win.exported = lambda *_: None

        def fail(*args):
            raise RuntimeError(args[-1])     # no window to click on during a test
        QMessageBox.warning = QMessageBox.information = QMessageBox.question = fail
        box.go()
        files = list(out.iterdir())
        assert len(files) > 60 and all(f.stat().st_size for f in files), f"only {len(files)} files saved"
        assert {f.suffix for f in files} == {".xlsx", ".txt", ".csv", ".tiff", ".jpg", ".png", ".pdf", ".svg", ".pptx"}
        from openpyxl import Workbook
        wb = Workbook()
        for row in (["2theta", "Intensity"], *([30 + k / 50, 5 + k % 7] for k in range(60))):
            wb.active.append(row)
        wb.save(Path(d) / "table.xlsx")
        assert len(load_file(Path(d) / "table.xlsx")[0].x) == 60
        assert QSslSocket.supportsSsl(), "no secure connection for the update check"
        for name in ("GUIDE.md", "LICENSE", "THIRD_PARTY_NOTICES.txt", "xview.ico", "xv_scattering.npz"):
            assert (HERE / name).exists(), f"{name} is missing"
        if sys.stdout:                      # None in a windowed .exe
            print(f"{APP} {VERSION}: self test passed, {len(files)} files")


def main():
    if "--selftest" in sys.argv:
        try:
            self_test()
        except Exception:                   # a windowed .exe has no console, so keep the reason in a file
            import traceback
            Path("xview_selftest.log").write_text(traceback.format_exc(), encoding="utf-8")
            sys.exit(1)
        sys.exit(0)
    app = QApplication(sys.argv)
    app.setApplicationName(APP)
    app.setStyle("Fusion")
    app.setPalette(light_palette())
    app.setStyleSheet(QSS)
    win = Main()
    win.show()
    if len(sys.argv) > 1:
        win.add_files(sys.argv[1:])
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
