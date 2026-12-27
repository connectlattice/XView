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
SYMBOL = {"o": 2, "^": 3, "v": 4, "s": 1, "D": 5}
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


def numbers(values):
    return [float("nan") if v is None else float(v) for v in values]


def fill(sheet, columns, steps):
    """columns: [(long name, unit, comment, values), ...], always x and y in turn unless the name of the role is given"""
    for i, (name, unit, comment, values, role) in enumerate(columns):
        steps.try_(f"column {name}", lambda: sheet.from_list(i, numbers(values), name, unit, comment, role))


def axis_settings(layer, which, a, steps):
    other = which + "2"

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
    put(f"{which}.showAxes", 3)                          # frame on both sides, ticks and numbers only on one
    put(f"{which}.showLabels", 1 if a["numbers"] else 0)
    put(f"{which}.ticks", a["ticks"])
    put(f"{other}.ticks", 0)
    for name in (which, other):
        put(f"{name}.thickness", a["frame"])
        put(f"{name}.tickthickness", a["tick_width"])
        put(f"{name}.mtickthickness", a["tick_width"] * 0.75)
    put(f"{which}.label.pt", a["size"])
    steps.try_(f"{which} axis, font", layer.lt_exec, f"layer.{which}.label.font=font(Arial);")
    if a["scale"] == "log":
        put(f"{which}.label.numFormat", 2)               # powers of ten
    got = [steps.try_("read back", layer.get_float, f"{which}.{p}") for p in ("from", "to", "type", "inc")]
    steps.note(f"{which} axis: wanted {a['from']:.6g} to {a['to']:.6g}, {a['scale']}, step {a['step']}; Origin has {got}")


def text_settings(op, label, t, steps):
    what = f"text {t['text'][:30]!r}"

    def put(prop, value):
        steps.try_(f"{what}, {prop}", label.set_float, prop, value)
    steps.try_(what, setattr, label, "text", t["text"])
    steps.try_(f"{what}, font", lambda: label.set_int("font", op.lt_int("font(Arial)")))
    put("fsize", t["size"])
    steps.try_(f"{what}, color", setattr, label, "color", t["color"])
    if t.get("rotate"):
        put("rotate", t["rotate"])
    if t.get("scales"):
        put("attach", 2)                                 # moves along with the axes
    if t.get("x") is not None:
        put("x", t["x"])                                 # the middle of the text, in the numbers of the axes
        put("y", t["y"])


def draw_layer(op, layer, data, source, steps):
    """source: [(sheet, number of the x column), ...], one per curve"""
    for prop, value in (("unit", 1), *zip(("left", "top", "width", "height"), data["box"])):
        steps.try_(f"layer {prop}", layer.set_float, prop, value)
    for prop in ("fixed", "factor"):                     # sizes in real points
        steps.try_(f"layer {prop}", layer.set_float, prop, 1)
    plots = []
    for c, (sheet, col) in zip(data["curves"], source):
        p = steps.try_(f"curve {c['name']}", lambda: layer.add_plot(sheet, col + 1, col, type="s" if c["symbol"] else "l"))
        if not p:
            steps.failed.append(f"curve {c['name']}")
            steps.note(f"NOT DRAWN  {c['name']}")
            continue
        plots.append(c)
        steps.try_(f"color of {c['name']}", setattr, p, "color", c["color"])
        if c["symbol"]:
            steps.try_("symbol", setattr, p, "symbol_kind", SYMBOL.get(c["symbol"], 2))
            steps.try_("symbol", setattr, p, "symbol_interior", 1)
            steps.try_("symbol", setattr, p, "symbol_size", c["size"])
        else:
            steps.try_(f"line of {c['name']}", p.set_cmd, f"-w {round(500 * c['width'])}", f"-d {LINE.get(c['style'], 0)}")
    if data["curves"] and not plots:
        raise Problem("Origin opened, but it did not draw any curve.")
    steps.try_("speed mode off", layer.lt_exec, "speedmode sm:=off;")
    for which in "xy":
        axis_settings(layer, which, data[which], steps)
    steps.try_("tick length", layer.set_float, "tickL", 10 * max(data["x"]["tick_length"], data["y"]["tick_length"]))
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
            text_settings(op, label, t, steps)
    old, legend = steps.try_("legend", layer.label, "Legend"), data["legend"]
    if legend is None:
        if old:
            steps.try_("legend away", old.remove)
    else:
        rows = "\n".join(f"\\l({plots.index(c) + 1}) {c['legend']}" for c in sorted((c for c in plots if c["legend"]), key=lambda c: c["order"]))
        label = old or steps.try_("legend", layer.add_label, rows)
        if label:
            text_settings(op, label, {**legend, "text": rows}, steps)
            steps.try_("legend frame", label.set_int, "background", 0)
    for t in data["texts"]:
        label = steps.try_(f"text {t['text'][:30]!r}", layer.add_label, t["text"])
        if label:
            text_settings(op, label, t, steps)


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
        for side, dots in (("width", "resx"), ("height", "resy")):
            steps.try_(f"page {side}", lambda: graph.set_float(side, page[side] / 25.4 * (graph.get_float(dots) or 600)))
        at = 0
        for i, data in enumerate(page["layers"]):
            layer = graph[0] if i == 0 else graph.add_layer(0)
            n = len(data["curves"])
            draw_layer(op, layer, data, source[at:at + n], steps)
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
