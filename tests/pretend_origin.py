# SPDX-License-Identifier: GPL-3.0-only
"""A stand-in for Origin, for tests on computers without it. It takes the calls of OriginLab's originpro package, keeps what was
made, and refuses every setting that is not in Origin's documentation (LabTalk reference: Layer, Layer.Axis, Page, graphic objects)."""
import re
import sys
import types

SIDE = {"ticks", "thickness", "tickthickness", "mtickthickness", "label.pt", "label.numFormat", "label.color"}
AXIS = {"from", "to", "inc", "type", "firstTick", "minorTicks", "showAxes", "showLabels"} | SIDE
LAYER = {"x.ticklength", "unit", "left", "top", "width", "height", "fixed", "factor", "tickL"} | {f"{a}.{p}" for a in ("x", "y") for p in AXIS} | {f"{a}2.{p}" for a in "xy" for p in SIDE}
PLOT = {"color", "symbol.size", "symbol.kind", "symbol.interior"}
TEXT = {"x", "y", "x1", "y1", "fsize", "font", "color", "rotate", "attach", "background"}
SCRIPTS = [r"sec -poc;?", r"speedmode sm:=off;", r"doc -uw;", r"win -a \w+;?", r"layadd type:=[02]", r"label -(xb|yl|yr) .+", r"label -s -n (Legend) x;", r"(layer\.[xy]2?\.label|\w+)\.font=font\(Arial\);",
           r'layer\.([xy])\.formula\$="(.+?)";layer\.\1\.invformula\$="(.+?)";layer\.\1\.type=11;',
           r"\{range rr=\[(\w+)\](\d+)!(\d+)((?:;set rr -(?:w|d|kf|kh|skip) \d+)+)\}"]


class Many(list):
    def __getitem__(self, i):
        return next((v for v in self if v.name == i), None) if isinstance(i, str) else super().__getitem__(i)

    __call__ = __getitem__

    def GetCount(self):
        return len(self)


class Thing:
    allowed = ()

    def __init__(self, name, parent=None):
        self.name, self.parent, self.long, self.props, self.valid = name, parent, "", {}, True

    def GetName(self): return self.name
    def SetName(self, v): self.name = v
    def GetLongName(self): return self.long
    def SetLongName(self, v): self.long = v
    def IsValid(self): return self.valid
    def GetParent(self): return self.parent
    def GetIndex(self): return self.parent.Layers.index(self)

    def SetNumProp(self, prop, v):
        if prop.lower() not in self.allowed:
            raise AttributeError(f"{type(self).__name__} has no {prop}")
        self.props[prop] = float(v)

    def GetNumProp(self, prop): return self.props.get(prop, 600.0 if prop.startswith("res") else 0.0)

    def LT_execute(self, script):
        hit = next((m for m in (re.fullmatch(s, script) for s in SCRIPTS) if m), None)
        if not hit:
            raise ValueError(f"unknown script: {script}")
        self.run(script, hit)
        return True

    def run(self, script, hit): pass


class PageBase(Thing):
    allowed = {"width", "height", "active", "kar"}

    def GetType(self): return 2 if isinstance(self, WorksheetPage) else 3

    def __init__(self, name):
        super().__init__(name)
        self.Layers = Many()


class Column(Thing):
    def __init__(self):
        super().__init__("")
        self.data, self.units, self.comments, self.role = [], "", "", ""

    def SetData(self, data, start=0):
        assert all(isinstance(v, float) for v in data)
        self.data = list(data)

    def SetUnits(self, v): self.units = v
    def SetComments(self, v): self.comments = v


class Sheet(Thing):
    def __init__(self, name, parent):
        super().__init__(name, parent)
        self.columns = [Column(), Column()]

    @property
    def Cols(self): return len(self.columns)

    @Cols.setter
    def Cols(self, n): self.columns += [Column() for _ in range(n - len(self.columns))]

    def __getitem__(self, i): return self.columns[i]

    def SetColDesignations(self, spec, repeat, a, b): self.columns[a].role = spec


class WorksheetPage(PageBase):
    def __init__(self, name):
        super().__init__(name)
        self.AddLayer("Sheet1")

    def AddLayer(self, name):
        self.Layers.append(Sheet(name, self))
        return self.Layers[-1]


class Text(Thing):
    allowed = TEXT

    def __init__(self, name, layer):
        super().__init__(name, layer)
        self.Text = ""

    def Destroy(self): self.parent.GraphObjects.remove(self)


class Texts(Many):
    def __init__(self, layer):
        super().__init__()
        self.layer = layer

    def Add(self, kind):
        assert kind == 2
        self.append(Text(f"Text{len(self)}", self.layer))
        return self[-1]


class DataPlot(Thing):
    def GetIndex(self): return self.parent.DataPlots.index(self)


class GraphLayer(Thing):
    def __init__(self, page, right=False):
        super().__init__(f"Layer{len(page.Layers) + 1}", page)
        self.DataPlots, self.GraphObjects, self.right, self.formula = Many(), Texts(self), right, {}
        for name in ("XB", "YL", "Legend") if not page.Layers else ("YR",) if right else ("XB",):              # a new layer may come without some of them
            self.GraphObjects.append(Text(name, self))

    def GetNumProp(self, prop):
        return self.props.get("tickL", 0.0) if prop == "x.ticklength" else super().GetNumProp(prop)

    def SetNumProp(self, prop, v):
        m = re.fullmatch(r"plot(\d+)\.(.+)", prop)
        if m:
            assert m[2] in PLOT, prop
            self.DataPlots[int(m[1]) - 1].props[m[2]] = v
            return
        assert prop in LAYER, prop
        if prop.endswith((".from", ".to")) and self.props.get(prop[0] + ".type") == 2:
            assert v > 0, "a log scale starts above zero"
        self.props[prop] = float(v)

    def AddPlotFromString(self, where, kind):
        book, sheet, x, y = re.fullmatch(r"\[(\w+)\](\d+)!\((\d+), (\d+)\)", where).groups()
        columns = APP.Pages(book).Layers[int(sheet) - 1].columns
        x, y = columns[int(x) - 1], columns[int(y) - 1]
        assert x.role == "X" and y.role == "Y" and len(x.data) == len(y.data) > 0
        p = DataPlot(y.long, self)
        p.x, p.y, p.kind = x.data, y.data, kind
        self.DataPlots.append(p)
        return p

    def run(self, script, hit):
        if script.startswith("layer.") and "formula" in script:
            self.formula[hit[1]] = hit[2], hit[3]
            self.props[hit[1] + ".type"] = 11.0
        elif script.startswith("label"):
            self.GraphObjects.append(Text(hit[1] if hit[1] == "Legend" else hit[1].upper(), self))
            self.GraphObjects[-1].Text = script.split(" ", 2)[2]
        elif script.startswith("{range"):
            self.DataPlots[int(hit[3]) - 1].props |= {k: int(v) for k, v in re.findall(r"-(\w+) (\d+)", hit[4])}


class GraphPage(PageBase):
    def __init__(self, name):
        super().__init__(name)
        self.Layers.append(GraphLayer(self))
        self.props = {"width": 6600.0, "height": 5100.0, "kar": 1.0}           # keep aspect ratio: on in the template of many users

    def SetNumProp(self, prop, v):
        if prop in ("width", "height") and self.props["kar"]:
            other = "height" if prop == "width" else "width"
            self.props[other] *= v / self.props[prop]
        super().SetNumProp(prop, v)

    def run(self, script, hit):
        if script.startswith("layadd"):
            self.Layers.append(GraphLayer(self, script.endswith("2")))


class Application(Thing):
    version = 10.15

    def __init__(self):
        global APP
        super().__init__("Origin")
        self.Pages, self.vars, self.released = Many(), {}, False
        APP = self

    def CreatePage(self, kind, name, template, options):
        n = sum(isinstance(p, {2: WorksheetPage, 3: GraphPage}[kind]) for p in self.Pages) + 1
        self.Pages.append({2: WorksheetPage, 3: GraphPage}[kind](f"{ {2: 'Book', 3: 'Graph'}[kind]}{n}"))
        return self.Pages[-1].name

    def LT_get_var(self, name): return self.version if name == "@V" else 0.0
    def LT_set_var(self, name, v): self.vars[name] = v

    def LT_get_str(self, name):
        assert name == "%H", name
        return self.Pages[-1].name                     # the active window

    def LT_evaluate(self, text):
        if m := re.fullmatch(r"color\(#([0-9a-fA-F]{6})\)", text):
            return float(0x1000000 + int(m[1], 16))
        assert text == "font(Arial)", text
        return 7.0

    def Exit(self, release_only=False):
        assert release_only, "Origin must stay open"
        self.released = True
        return True


APP = None


def load():
    """originpro, connected to the stand-in. None if the package is not installed"""
    fake = types.ModuleType("OriginExt")
    fake.__dict__.update(OPT_WORKSHEET=2, OPT_GRAPH=3, OPT_MATRIX=5, OPT_IMAGE=9, CREATEOPT_VISIBLE=1, CREATEOPT_HIDDEN=2, PageBase=PageBase, WorksheetPage=WorksheetPage, GraphPage=GraphPage,
                         DataRange=type("DataRange", (), {}), Matrixsheet=type("Matrixsheet", (), {}), Application=Application, ApplicationSI=Application)
    for i, name in enumerate(("DOUBLE", "FLOAT", "SHORT", "LONG", "CHAR", "BYTE", "USHORT", "ULONG", "COMPLEX", "DATE", "TIME", "TEXT_NUMERIC", "TEXT")):
        setattr(fake, "DF_" + name, i)
    for name in [n for n in sys.modules if n.split(".")[0] in ("originpro", "OriginExt")]:
        del sys.modules[name]
    sys.modules["OriginExt"] = fake
    try:
        import originpro
        return originpro
    except ImportError:
        return None
    finally:
        del sys.modules["OriginExt"]
