# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Rebuild a plot in Origin: one workbook with the numbers and one graph per page.

Runs in a program of its own (XView --origin JOB), so that XView stays usable while Origin starts, and
nothing that goes wrong in Origin can close XView. The job is a JSON file made by xv_origin.py.
Needs Windows and Origin 2021 or later. Uses originpro, the package of OriginLab.
"""
from __future__ import annotations

import json
import sys
import time
import traceback
from pathlib import Path

LINE = {"-": 0, "--": 1, ":": 2, "-.": 3}                # numbers of the line styles in Origin
# numbers of the symbols (LabTalk: set -k) and of what is inside (set -kf; the property symbol.interior counts in another way)
SYMBOL = {"s": 1, "o": 2, "^": 3, "v": 4, "D": 5, "+": 6, "x": 7, "a": 8, "_": 9, "|": 10, "<": 15, ">": 16, "h": 17, "*": 18, "p": 19}
INSIDE = {"solid": 0, "open": 1, "dot": 2, "+": 4, "x": 5, "-": 6, "|": 7, "top": 8, "right": 9, "bottom": 10, "left": 11}
SCALE = {"linear": 1, "log": 2, "sqrt": 11}              # 11: custom formula
NO_ORIGIN = ("Origin was not found on this computer.\n\nOpen in Origin needs Origin or OriginPro 2021 or later. If it is installed, start Origin once with a "
             "right-click and \"Run as administrator\", close it, and try again.")


class Problem(Exception):
    """A reason that can be shown to the user as it is"""


class Steps:
    """Runs the settings one by one. One that Origin does not take is written down and the rest goes on"""
    def __init__(self):
        self.log, self.failed, self.start = [], [], time.time()

    def note(self, text):
        self.log.append(f"{time.time() - self.start:6.1f} s  {text}")

    def try_(self, what, fn, *args):
        try:
            return fn(*args)
        except Exception as err:             # every kind: the reasons come from another program
            self.failed.append(what)
            self.note(f"NOT SET  {what}: {type(err).__name__}: {err}")


def installed():
    """Is Origin registered as a program that others can control?"""
    import winreg
    try:
        winreg.CloseKey(winreg.OpenKey(winreg.HKEY_CLASSES_ROOT, r"Origin.ApplicationSI\CLSID"))
        return True
    except OSError:
        return False


def program():
    """The file of Origin, from the entry that starts it for other programs"""
    import re
    import winreg
    with winreg.OpenKey(winreg.HKEY_CLASSES_ROOT, r"Origin.ApplicationSI\CLSID") as key:
        number = winreg.QueryValue(key, None)
    with winreg.OpenKey(winreg.HKEY_CLASSES_ROOT, rf"CLSID\{number}\LocalServer32") as key:
        return Path(re.match(r'\s*"?(.+?\.exe)', winreg.QueryValue(key, None), re.I)[1])


def file_version(path):
    """(10, 1, 0, 178) for Origin 2024 SR1"""
    import ctypes
    import struct
    lib, at, n = ctypes.WinDLL("version"), ctypes.c_void_p(), ctypes.c_uint()
    data = ctypes.create_string_buffer(lib.GetFileVersionInfoSizeW(str(path), None))
    lib.GetFileVersionInfoW(str(path), 0, len(data), data)
    if not lib.VerQueryValueW(data, "\\", ctypes.byref(at), ctypes.byref(n)):
        return ()
    high, low = struct.unpack("<II", ctypes.string_at(at.value + 8, 8))
    return high >> 16, high & 0xFFFF, low >> 16, low & 0xFFFF


def running(exe):
    """How many times this program is open"""
    import subprocess
    out = subprocess.run(["tasklist", "/fo", "csv", "/nh", "/fi", f"imagename eq {exe.name}"], stdin=subprocess.DEVNULL, capture_output=True,
                         creationflags=0x08000000).stdout                # no black window
    return out.lower().count(exe.name.lower().encode())


def main_window(exe):
    """The window of the running program when it answers, or 0. Not the start picture: that has a fixed size"""
    import ctypes
    from ctypes import wintypes as wt
    user, kernel, found, answer = ctypes.WinDLL("user32"), ctypes.WinDLL("kernel32"), [], ctypes.c_size_t()
    kernel.OpenProcess.restype = wt.HANDLE
    kernel.CloseHandle.argtypes = [wt.HANDLE]
    kernel.QueryFullProcessImageNameW.argtypes = [wt.HANDLE, wt.DWORD, wt.LPWSTR, ctypes.POINTER(wt.DWORD)]
    user.SendMessageTimeoutW.argtypes = [wt.HWND, wt.UINT, wt.WPARAM, wt.LPARAM, wt.UINT, wt.UINT, ctypes.POINTER(ctypes.c_size_t)]

    def each(window, _):
        if user.IsWindowVisible(window) and user.IsWindowEnabled(window) and user.GetWindowLongW(window, -16) & 0x40000:
            number, name, n = wt.DWORD(), ctypes.create_unicode_buffer(1024), wt.DWORD(1024)
            user.GetWindowThreadProcessId(window, ctypes.byref(number))
            process = kernel.OpenProcess(0x1000, False, number)          # only to ask for its name
            if process:
                if kernel.QueryFullProcessImageNameW(process, 0, name, ctypes.byref(n)) and name.value.lower().endswith("\\" + exe.name.lower()):
                    found.append(window)
                kernel.CloseHandle(process)
        return True
    user.EnumWindows(ctypes.WINFUNCTYPE(wt.BOOL, wt.HWND, wt.LPARAM)(each), 0)
    return next((w for w in found if user.SendMessageTimeoutW(w, 0, 0, 0, 2, 2000, ctypes.byref(answer))), 0)


def start(note, wait=90.0):
    """Opens Origin as a double-click does. Started by another program, Origin 2024 (10.1.0) draws a line over every text: a known error
    of Origin, corrected in 2024b. When this does not work, Origin is started as before"""
    import subprocess
    import time
    try:
        exe = program()
        version = file_version(exe)
        if version >= (10, 1, 5) or running(exe):                        # 2024b and newer, or Origin is open
            return
        note(f"starting Origin {'.'.join(map(str, version))}")
        subprocess.Popen(["explorer.exe", str(exe)])                     # by the desktop, so nothing of this program goes with it
        end, good = time.monotonic() + wait, 0
        while good < 3 and time.monotonic() < end:
            time.sleep(0.5)
            good = good + 1 if main_window(exe) else 0
        note("Origin is ready" if good == 3 else "Origin did not show its window")
    except Exception as err:
        note(f"start: {type(err).__name__}: {err}")


def numbers(values):
    return [float("nan") if v is None else float(v) for v in values]


def fill(sheet, columns, steps):
    """columns: [(long name, unit, comment, values), ...], always x and y in turn unless the name of the role is given"""
    for i, (name, unit, comment, values, role) in enumerate(columns):
        steps.try_(f"column {name}", lambda: sheet.from_list(i, numbers(values), name, unit, comment, role))


def axis_settings(layer, which, a, steps):
    side, other = which, which + "2"                     # ticks and numbers only on the first one

    def put(prop, value):
        if value is not None:
            steps.try_(f"{which} axis, {prop}", layer.set_float, prop, value)

    def limits():
        put(f"{which}.from", a["from"])
        put(f"{which}.to", a["to"])
    limits()                                             # positive numbers first: a log scale takes no others
    if a["scale"] == "sqrt":
        steps.try_(f"{which} axis, square root", layer.lt_exec,
                   f'layer.{which}.formula$="sign(x)*sqrt(abs(x))";layer.{which}.invformula$="sign(x)*x*x";layer.{which}.type=11;')
    else:
        put(f"{which}.type", SCALE[a["scale"]])
    limits()
    put(f"{which}.inc", a["step"])
    put(f"{which}.firstTick", a["first"])
    put(f"{which}.minorTicks", a["minor"])
    put(f"{which}.showAxes", 3)                          # frame on both sides
    put(f"{which}.showLabels", 1 if a["numbers"] else 0)
    put(f"{side}.ticks", a["ticks"])
    put(f"{other}.ticks", 0)
    for name in (side, other):
        put(f"{name}.thickness", a["frame"])
        put(f"{name}.tickthickness", a["tick_width"])
        put(f"{name}.mtickthickness", a["tick_width"] * 0.75)
    put(f"{side}.label.pt", a["size"])
    steps.try_(f"{which} axis, font", layer.lt_exec, f"layer.{side}.label.font=font(Arial);")
    if a["scale"] == "log":
        put(f"{side}.label.numFormat", 2)                # powers of ten
    got = [steps.try_("read back", layer.get_float, f"{which}.{p}") for p in ("from", "to", "type", "inc")]
    steps.note(f"{side} axis: wanted {a['from']:.6g} to {a['to']:.6g}, {a['scale']}, step {a['step']}; Origin has {got}")


def text_settings(layer, label, t, steps):
    what = f"text {t['text'][:30]!r}"

    def put(prop, value):
        steps.try_(f"{what}, {prop}", label.set_float, prop, value)
    steps.try_(what, setattr, label, "text", t["text"])
    # as a script, by the name of the font: its number is another one on every computer
    steps.try_(f"{what}, font", lambda: layer.lt_exec(f"{label.name}.font=font(Arial);"))
    put("fsize", t["size"])
    steps.try_(f"{what}, color", setattr, label, "color", t["color"])
    if t.get("rotate"):
        put("rotate", t["rotate"])
    if t.get("scales"):
        put("attach", 2)                                 # moves along with the axes
    if t.get("x") is not None:
        put("x", t["x"])                                 # the middle of the text, in the numbers of the axes
        put("y", t["y"])


def draw_layer(layer, data, source, steps):
    """source: [(sheet, number of the x column), ...], one per curve"""
    steps.try_("layer to the front", layer.activate)
    for prop in ("fixed", "factor"):                     # Fixed Factor 1: letters and lines in real points
        steps.try_(f"layer {prop}", layer.set_float, prop, 1)
    for prop, value in (("unit", 4), *zip(("left", "top", "width", "height"), data["box"])):                # 4: mm
        steps.try_(f"layer {prop}", layer.set_float, prop, value)
    got = [steps.try_("read back", layer.get_float, p) for p in ("unit", "left", "top", "width", "height", "fixed", "factor")]
    steps.note(f"frame: wanted {data['box'][2]:.4g} x {data['box'][3]:.4g} mm; Origin has unit, left, top, width, height, fixed, factor {got}")
    plots = []
    for c, (sheet, col) in zip(data["curves"], source):
        p = steps.try_(f"curve {c['name']}", lambda: layer.add_plot(sheet, col + 1, col, type="l" if not c["symbol"] else "y" if c["line"] else "s"))
        if not p:
            steps.failed.append(f"curve {c['name']}")
            steps.note(f"NOT DRAWN  {c['name']}")
            continue
        plots.append(c)
        steps.try_(f"color of {c['name']}", setattr, p, "color", c["color"])
        if c["symbol"]:
            steps.try_("symbol", setattr, p, "symbol_kind", SYMBOL.get(c["symbol"], 2))
            steps.try_("inside of the symbol", p.set_cmd, f"-kf {INSIDE.get(c['inside'], 0)}")
            steps.try_("symbol", setattr, p, "symbol_size", c["size"])
            steps.try_("edge of the symbol", p.set_cmd, f"-kh {c['edge']}")          # percent of its radius
            if c["line"] or c["every"] > 1:                                          # also "-skip 1": without it the line stops short of every symbol
                steps.try_("number of symbols", p.set_cmd, f"-skip {c['every']}")
        if c["line"]:
            steps.try_(f"line of {c['name']}", p.set_cmd, f"-w {round(500 * c['width'])}", f"-d {LINE.get(c['style'], 0)}")
    if data["curves"] and not plots:
        raise Problem("Origin opened, but it did not draw any curve.")
    steps.try_("speed mode off", layer.lt_exec, "speedmode sm:=off;")
    for which in "xy":
        axis_settings(layer, which, data[which], steps)
    length = max(data["x"]["tick_length"], data["y"]["tick_length"])
    steps.try_("tick length", layer.set_float, "tickL", length)               # points (Origin 2024). The manual says 0.1 points: then ten times as much
    got = steps.try_("read back", layer.get_float, "x.ticklength")
    if got and 0 < got < length / 5:                                          # below zero: this Origin does not know the setting
        steps.try_("tick length", layer.set_float, "tickL", 10 * length)
    steps.note(f"ticks: wanted {length:.3g} pt; Origin has {got}")
    for which, name in (("x", "XB"), ("y", "YL")):
        t, label = data[which]["title"], steps.try_("axis title", layer.label, name)
        if t is None:
            if label:
                steps.try_("axis title away", label.remove)
            continue
        if not label:
            steps.try_("axis title", setattr, layer.axis(which), "title", t["text"])
            label = steps.try_("axis title", layer.label, name)
        if label:
            text_settings(layer, label, t, steps)
    old, legend = steps.try_("legend", layer.label, "Legend"), data["legend"]
    if legend is None:
        if old:
            steps.try_("legend away", old.remove)
    else:
        rows = [(c["order"], f"\\l({plots.index(c) + 1}) {c['legend']}") for c in plots if c["legend"]]
        rows = [text for _, text in sorted(rows)]
        n = -(-len(rows) // max(1, legend["columns"]))   # rows of the legend, filled column by column
        rows = "\n".join("   ".join(rows[i::n]) for i in range(n))
        if not old:                                      # layers after the first have none. -s: \\l( ) becomes the line of the curve
            steps.try_("legend", layer.lt_exec, "label -s -n Legend x;")
        label = old or steps.try_("legend", layer.label, "Legend") or steps.try_("legend", layer.add_label, rows)
        if label:
            text_settings(layer, label, {**legend, "text": rows}, steps)
            steps.try_("legend frame", label.set_int, "background", 0)
    for t in data["texts"]:
        label = steps.try_(f"text {t['text'][:30]!r}", layer.add_label, t["text"])
        if label:
            text_settings(layer, label, t, steps)


def build(op, job, steps):
    book = op.new_book("w", job["name"])
    if not book:
        raise Problem("Origin opened, but it did not make a new workbook.")
    made, first = [], True
    where = []
    for page in job["pages"]:
        columns, start = [], []
        for layer in page["layers"]:
            for c in layer["curves"]:
                start.append(len(columns))
                columns += [(c["xname"], c["xunit"], c["name"], c["x"], "X"), (c["yname"], c["yunit"], c["name"], c["y"], "Y")]
        sheet = book[0] if first else book.add_sheet(page["sheet"])
        if first:
            steps.try_("sheet name", setattr, sheet, "name", page["sheet"])
        first = False
        fill(sheet, columns, steps)
        where.append([(sheet, i) for i in start])
    for s in job["sheets"]:
        fill(book.add_sheet(s["name"], False), s["columns"], steps)
    steps.note(f"workbook {book.name}: {len(job['pages']) + len(job['sheets'])} sheets")
    for page, source in zip(job["pages"], where):
        graph = op.new_graph(page["name"])
        if not graph:
            raise Problem("Origin opened, but it did not make a new graph.")
        made.append(graph.name)
        steps.try_("graph to the front", graph.activate)
        keep = steps.try_("read back", graph.get_float, "kar")
        steps.try_("page, any shape", graph.set_float, "kar", 0)                         # with "Keep aspect ratio" the height changes the width again
        size = []
        for side, dots in (("width", "resx"), ("height", "resy")):
            per_inch = steps.try_("read back", graph.get_float, dots) or 600
            steps.try_(f"page {side}", graph.set_float, side, page[side] / 25.4 * per_inch)
            size.append((steps.try_("read back", graph.get_float, side) or 0) / per_inch)
        steps.note(f"page: wanted {page['width'] / 25.4:.4g} x {page['height'] / 25.4:.4g} inch; Origin has {size[0]:.4g} x {size[1]:.4g}")
        if keep:
            steps.try_("page, as before", graph.set_float, "kar", keep)
        at = 0
        for i, data in enumerate(page["layers"]):
            layer = graph[0] if i == 0 else graph.add_layer(0)
            n = len(data["curves"])
            draw_layer(layer, data, source[at:at + n], steps)
            at += n
        steps.note(f"graph {graph.name}: {len(page['layers'])} layers, {at} curves")
        steps.try_("refresh", graph.lt_exec, "doc -uw;")
    if made:
        steps.try_("graph to the front", op.lt_exec, f"win -a {made[0]};")
    return made


def send(job, op=None):
    """Returns {"ok", "error", "failed", "log", "graphs"}. op: a stand-in for originpro in the tests"""
    steps, out = Steps(), {"ok": False, "error": "", "graphs": []}
    here = op is None
    try:
        if here:
            if sys.platform != "win32":
                raise Problem("Origin runs on Windows only.")
            if not installed():
                raise Problem(NO_ORIGIN)
            import originpro as op
            start(steps.note)
            steps.note("connecting")
            op.attach()                                  # an open Origin, or a new one
        op.lt_exec("sec -poc;")                          # wait until it is ready
        version = op.org_ver()
        steps.note(f"Origin {version}")
        if version and version < 9.8:                    # 9.8 = 2021
            raise Problem("This Origin is older than 2021. Open in Origin needs Origin 2021 or later.\n\nExport… still saves the data for your version.")
        op.set_show(True)
        out["graphs"] = build(op, job, steps)
        out["ok"] = True
    except Problem as err:
        out["error"] = str(err)
    except Exception as err:                             # in this program every reason has to reach the user
        out["error"] = f"Origin did not answer as expected:\n{type(err).__name__}: {err}"
        steps.note(traceback.format_exc())
    finally:
        if here and "originpro" in sys.modules:
            try:
                op.detach()                              # let go, and leave Origin open
            except Exception as err:
                steps.note(f"detach: {err}")
    out["failed"], out["log"] = sorted(set(steps.failed)), "\n".join(steps.log)
    return out


def main(path):
    path = Path(path)
    out = send(json.loads(path.read_text(encoding="utf-8")))
    path.with_suffix(".result").write_text(json.dumps(out), encoding="utf-8")
    return 0 if out["ok"] else 1
