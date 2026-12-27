# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Reads X-ray scans: Rigaku (.ras, .rasx, .raw), PANalytical (.xrdml, .udf), Bruker (.brml, .raw, .uxd), Jade (.mdi),
Sietronics (.cpi), FullProf, and any text or Excel table. The format is recognized by the content, not by the file name."""
from __future__ import annotations

import csv
import re
import struct
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from xml.etree import ElementTree

import numpy as np

TEXT = (".txt", ".xy", ".dat", ".csv", ".asc", ".uxd", ".xye", ".int", ".udf", ".mdi", ".cpi", ".prn", ".chi", ".tsv")
EXCEL = (".xlsx", ".xlsm", ".xls")
SUPPORTED = (".ras", ".rasx", ".xrdml", ".brml", ".raw") + TEXT + EXCEL
WAVELENGTHS = {"Cu": (1.540593, 1.544414), "Co": (1.788996, 1.792835), "Mo": (0.709317, 0.713607),
               "Cr": (2.289746, 2.293652), "Fe": (1.936041, 1.939973), "Ag": (0.559422, 0.563813)}
KINDS = {"XRD": "XRD", "XRR": "XRR", "RC": "Rocking curve", "PHI": "Phi scan"}
MAX_SCANS = 40            # more scans in one file are a map


class DataError(Exception):
    """A message for the user."""


@dataclass
class Scan:
    path: Path
    label: str
    x: np.ndarray                       # degrees: 2θ, or ω (φ, χ) for a rocking curve
    y: np.ndarray                       # corrected for the attenuator
    axis: str = ""                      # "2T", "OM", "PHI", "CHI", or "" when the file does not say
    kind: str = "XRD"                   # "XRD", "XRR", "RC" (rocking curve), "PHI"
    unit: str = ""                      # "counts", "cps" or "" (unknown)
    time: float | np.ndarray | None = None          # seconds per point
    lam: float | None = None            # Kα1 in Å
    lam2: float | None = None           # Kα2 in Å
    meta: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)
    count: int = 1                      # scans in this file
    x_omega: np.ndarray | None = None   # second angle of old Bruker files, which do not say which one was scanned


def number(text):
    """'1.5', '1,5' and '1.5E+03' work; None if it is not a number."""
    if isinstance(text, (int, float)) and not isinstance(text, bool):
        return float(text) if np.isfinite(text) else None
    s = str(text).strip().strip("\"'")
    if s.count(",") == 1 and "." not in s:
        s = s.replace(",", ".")
    try:
        v = float(s)
    except ValueError:
        return None
    return v if np.isfinite(v) else None


# --------------------------------------------------------------------------
# What was scanned
# --------------------------------------------------------------------------
def axis_of(text):
    """'2Theta-Omega', 'TwoThetaTheta', 'Gonio' give "2T"; 'Omega', 'Rocking curve' give "OM"; '' if unknown."""
    t = re.sub(r"[\s_\-/.()°]+", "", str(text).lower().replace("θ", "theta").replace("ϑ", "theta").replace("ω", "omega")
               .replace("φ", "phi").replace("χ", "chi"))
    if re.search(r"2theta|twotheta|2th(?!e)|gonio|coupled|detectorscan", t):
        return "2T"
    if re.search(r"omega|rocking|(?<![a-z])om(?![a-z])", t):
        return "OM"
    if re.search(r"(?<![a-z])phi", t):
        return "PHI"
    if re.fullmatch(r"z(cradle|axis|drive|stage|scan|position|mm)?", t):
        return "Z"
    return "CHI" if t == "chi" else ""


def name_hint(name):
    """(kind, axis) that a file name suggests."""
    n = name.lower()
    n = re.sub(r"\.\w+$", "", n)
    axis = axis_of(n) if re.search(r"theta|gonio|2th", n) else ""
    words = re.findall(r"omega|(?<![a-z])(?:phi|chi)(?![a-z])", n)
    if axis != "2T" and words:                      # the last one counts: "film-phi_Chi" is the χ scan made to set up a φ scan
        axis = {"omega": "OM"}.get(words[-1], words[-1].upper())
    if re.search(r"(?<![a-z])z[\s_-]?(scan|cradle)", n):
        return "Z", "Z"
    if re.search(r"(?<![a-z])xrr(?![a-z])|reflectiv", n):
        return "XRR", axis
    if re.search(r"(?<![a-z])rc(?![a-z])|rocking", n):
        return "RC", axis
    return "", axis


def find_kind(scan):
    hint, axis = name_hint(scan.path.name)
    if not scan.axis:
        scan.axis = axis
    if scan.axis == "Z":
        return "Z"
    if scan.axis in ("OM", "CHI"):
        return "RC"
    if scan.axis == "PHI":
        return "PHI"
    if hint == "RC" and scan.axis != "2T":
        scan.axis = "OM"
        if scan.x_omega is not None:
            scan.x = scan.x_omega
        return "RC"
    if hint == "XRR":
        return "XRR"
    x, y = scan.x, scan.y
    low = x[0] < 2.5 and x[-1] <= 20 and (x[int(np.argmax(y))] < 3 or x[-1] <= 8)
    return "XRR" if low else "XRD"


# --------------------------------------------------------------------------
# Text and Excel
# --------------------------------------------------------------------------
def read_text(path):
    raw = Path(path).read_bytes()
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
        return raw.decode("utf-16", "replace")
    if len(raw) > 3 and (raw[1:4:2] == b"\0\0") != (raw[0:3:2] == b"\0\0"):          # UTF-16 without a mark
        return raw.decode("utf-16-le" if raw[1] == 0 else "utf-16-be", "replace")
    for enc in ("utf-8-sig", "cp1252"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            pass
    return raw.decode("latin-1")


def split(line):
    for d in ("\t", ";"):
        if d in line:
            return [c.strip() for c in line.split(d)]
    if "," in line and not re.match(r"\s*[-+]?\d+,\d+\s+[-+]?\d", line):      # "44,01 120": decimal commas
        return [c.strip() for c in next(csv.reader([line]))]
    return line.split()


def is_data(cells):
    return len(cells) > 1 and number(cells[0]) is not None and number(cells[1]) is not None


COMMENT = ("#", "!", "*", "_", "[", "'", ";", "//", "%")


def columns_in(line):
    """Names of the columns in a header line, '' for each one that cannot be recognized."""
    cells = split(line.lstrip("#;!%/* "))
    if len(cells) < 2:
        cells = re.split(r"\s{2,}", line.lstrip("#;!%/* ").strip())
    return cells


def tables(rows):
    """[(header rows, data as a list of lists), ...]. A new table starts after text or when the angle jumps back."""
    out, head, data = [], [], []

    def close():
        nonlocal head, data
        if len(data) >= 5:
            out.append((head, data))
            head = []
        else:
            head += data
        data = []
    for cells in rows:
        if cells and not str(cells[0]).startswith(COMMENT) and is_data(cells):
            if len(data) > 1:
                d0, d1 = number(data[1][0]) - number(data[0][0]), number(cells[0]) - number(data[-1][0])
                if d0 * d1 < 0:                     # the next scan starts
                    close()
            data.append(cells)
        elif any(str(c).strip() for c in cells):
            if data:
                close()
            head.append(cells)
    close()
    return out


def read_meta(head):
    meta = {}
    for cells in head:
        line = " ".join(str(c) for c in cells).strip()
        m = re.match(r"[#;!%*]*\s*([^=:]{1,60}?)\s*[=:]\s*(.+)", line)
        cells = [str(c).strip() for c in cells if str(c).strip()]
        if m:
            meta[m[1].strip().lstrip("_")] = m[2].strip().strip("'\"")
        elif len(cells) == 2 and number(cells[0]) is None:
            meta[cells[0].lstrip("#*_ ")] = cells[1].strip("'\"")
    return meta


def pick(meta, pattern, low=None, high=None):
    """First header value whose name matches; as a number within the limits if these are given."""
    for k, v in meta.items():
        if re.search(pattern, k, re.I):
            if low is None:
                return v
            m = re.search(r"\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?", str(v))
            n = number(m[0]) if m else None
            if n is not None and low <= n <= high:
                return n
    return None


def scans_in_rows(path, rows, sheet=""):
    out, common = [], {}
    for head, data in tables(rows):
        meta = read_meta(head)
        common = {**common, **meta}                 # later scans inherit the file header
        meta = dict(common)
        width = min(len(r) for r in data)
        a = np.array([[v if (v := number(c)) is not None else np.nan for c in r[:width]] for r in data])
        names = [""] * width
        for cells in reversed(head[-4:]):           # the closest line above the data that looks like column names
            cells = [str(c).strip() for c in cells]
            if len(cells) == 1 or cells[0].startswith(COMMENT):
                cells = columns_in(" ".join(cells) if len(cells) > 1 and cells[0] in ("#", ";") else "\t".join(cells))
            if len(cells) >= 2 and any(axis_of(c) or re.search(r"angle|theta|int|count|cps|deg", c, re.I) for c in cells[:2]) \
                    and number(cells[1]) is None:
                names = (cells + [""] * width)[:width]
                break
        last = " ".join(str(c) for c in head[-1]) if head else ""
        uxd = re.search(r"_(2THETA|THETA|OMEGA|PHI|CHI)?\s*(COUNTS|CPS)\s*$", last, re.I)
        pairs = [(0, 1)]
        for i in range(2, width - 1, 2):            # x1, y1, x2, y2 … as in exported tables
            c = a[:, i][np.isfinite(a[:, i])]
            if len(c) > 5 and (np.diff(c) > 0).all() and (names[i] == names[0] != "" or axis_of(names[i]) and width % 2 == 0):
                pairs.append((i, i + 1))
        for i, j in pairs:
            ok = np.isfinite(a[:, i]) & np.isfinite(a[:, j])
            s = Scan(Path(path), sheet, a[ok, i], a[ok, j], meta=meta)
            if uxd:
                s.axis = {"2THETA": "2T", "THETA": "OM", "OMEGA": "OM", "PHI": "PHI", "CHI": "CHI"}.get((uxd[1] or "").upper(), "")
                s.unit = uxd[2].lower()
            else:
                s.axis = axis_of(names[i]) or axis_of(pick(meta, r"scan.?axis|^drive$|scan.?type") or "")
                word = names[j].lower()
                s.unit = "cps" if re.search(r"cps|counts?\s*(/|per)\s*s|/s\b", word) else "counts" if "count" in word else ""
                if not s.unit:
                    word = (pick(meta, r"intensity.?unit") or "").lower()
                    s.unit = "cps" if "cps" in word or "/s" in word else "counts" if "count" in word else ""
                if re.fullmatch(r"\W*theta\W*(deg\w*|°)?\W*", names[i].lower().replace("θ", "theta")):
                    s.notes.append("The angle column is called “Theta”. Its values are used as 2θ.")
                if len(pairs) == 1 and width > 2 and not re.search(r"att|err|sig|abs|bg|back", names[2], re.I) and names[2]:
                    s.notes.append(f"The file has {width} columns. Column 1 is used as the angle and column 2 as the intensity.")
            s.lam = pick(meta, r"alpha.?1|wavelength|^wl1$|lambda", 0.4, 2.6)
            s.lam2 = pick(meta, r"alpha.?2|^wl2$", 0.4, 2.6)
            s.time = pick(meta, r"time.?per.?step|steptime|step.?time|counting.?time", 1e-4, 1e6)
            if s.time is None and "ScanType" in meta:              # Bruker .raw saved as text
                s.time, s.unit = number(meta.get("Time", "")), s.unit or "counts"
            if len(pairs) > 1 and names[j]:
                s.label = names[j]
            out.append(s)
    return out


def intensity_only(path, text):
    """Text files that give start and step of the angle, then only intensities."""
    lines = text.splitlines()
    meta, first, rest = {}, None, []
    if lines and lines[0].upper().startswith("SIETRONICS") and any(x.strip().upper() == "SCANDATA" for x in lines):
        k = next(i for i, x in enumerate(lines) if x.strip().upper() == "SCANDATA")
        first, rest = (number(lines[1]), number(lines[3])), lines[k + 1:]
        meta = {"Anode": lines[4].strip(), "Wavelength": lines[5].strip()}
    elif any(x.strip().startswith("RawScan") for x in lines[:200]):           # Philips/PANalytical .udf
        k = next(i for i, x in enumerate(lines) if x.strip().startswith("RawScan"))
        for x in lines[:k]:
            c = [v.strip() for v in x.split(",")]
            meta[c[0]] = ", ".join(v for v in c[1:] if v and v != "/")
        first = number(meta.get("DataAngleRange", "").split(",")[0]), number(meta.get("ScanStepSize", ""))
        rest = lines[k + 1:]
        if "LabdaAlpha1" in meta:
            meta["Wavelength"] = meta["LabdaAlpha1"]
    else:
        up = [x.split() for x in lines[:3]]
        if len(up) == 3 and len(up[1]) >= 7 and all(number(v) is not None for i, v in enumerate(up[1][:7]) if i != 3) and number(up[1][3]) is None:
            first, rest = (number(up[1][0]), number(up[1][1])), lines[2:]     # Jade .mdi: start step time anode wavelength stop n
            meta = {"Sample": lines[0].strip(), "Anode": up[1][3], "Wavelength": up[1][4]}
        else:
            for i, c in enumerate(up[:2]):                                    # FullProf: start step stop
                v = [number(x) for x in c[:3]]
                if len(v) == 3 and None not in v and v[0] < v[2] <= 180 and 0 < v[1] < 1 and len(lines) > i + 2 \
                        and abs(sum(len(x.split()) for x in lines[i + 1:]) - ((v[2] - v[0]) / v[1] + 1)) < 3:
                    first, rest = (v[0], v[1]), lines[i + 1:]
                    break
    if not first or None in first:
        return []
    y = []
    for x in rest:
        v = [number(c) for c in re.split(r"[\s,/]+", x.strip()) if c]
        if any(c is None for c in v):
            break
        y += v
    s = Scan(Path(path), "", first[0] + np.arange(len(y)) * first[1], np.array(y, float), axis="2T", unit="counts", meta=meta)
    s.lam = pick(meta, r"^wavelength$", 0.4, 2.6)
    return [s] if len(y) > 4 else []


def load_text(path):
    text = read_text(path)
    return intensity_only(path, text) or scans_in_rows(path, [split(line) for line in text.splitlines()])


def load_excel(path):
    from python_calamine import CalamineWorkbook
    try:
        book = CalamineWorkbook.from_path(str(path))
    except Exception:
        try:
            return load_text(path)                  # many instruments write plain text with an .xls name
        except Exception:
            raise DataError("This Excel file could not be read.") from None
    out = []
    for name in book.sheet_names:
        rows = [["" if c is None else c for c in r] for r in book.get_sheet_by_name(name).to_python(skip_empty_area=True)]
        out += scans_in_rows(path, rows, name if len(book.sheet_names) > 1 else "")
    return out


# --------------------------------------------------------------------------
# Rigaku
# --------------------------------------------------------------------------
def rigaku_scan(path, name, data, axis, unit, speed, speed_unit, step, meta):
    if data.ndim != 2 or data.shape[1] < 2:
        raise DataError("The table with angle and intensity was not found.")
    x, y = data[:, 0], data[:, 1]
    if data.shape[1] > 2:
        y = y * data[:, 2]                          # column 3 is the factor of the attenuator
    s = Scan(Path(path), name, x, y, meta=meta)
    clean = re.sub(r"[^a-z0-9]", "", axis.lower())
    if clean in ("omegatwotheta", "omega2theta", "omega2thetaomega"):       # coupled, but shown against ω
        s.x, s.axis = 2 * x, "2T"
        s.notes.append("The file gives ω of a coupled ω–2θ scan. 2θ = 2ω is used.")
    else:
        s.axis = axis_of(axis)
        if not s.axis and clean == "theta":
            s.axis = "OM"
    s.unit = "cps" if "cps" in unit.lower() or "/s" in unit.lower() else "counts" if "count" in unit.lower() else ""
    if s.unit == "counts" and speed and step:
        t = step / speed * 60 if "min" in speed_unit.lower() else speed if speed_unit.lower().strip() in ("sec", "s", "sec.") else None
        s.time = t
    return s


def load_rigaku_asc(path):
    """Rigaku ASCII: start, stop and step in the header, then only intensities, several per line"""
    out, common, meta, values = [], {}, {}, None

    def number_of(key, pattern=r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"):
        m = re.search(pattern, meta.get(key, ""))
        return float(m[0]) if m else None

    def close():
        start, stop, step = (number_of(k) for k in ("START", "STOP", "STEP"))
        if not values or start is None or not step and stop is None:
            return
        y = np.array(values)
        x = start + np.arange(len(y)) * step if step else np.linspace(start, stop, len(y))
        unit = meta.get("YUNIT", "").lower()
        s = Scan(path, "", x, y, axis_of(meta.get("SCAN_AXIS") or meta.get("SCAN_MODE", "")), unit="cps" if "cps" in unit else "counts" if "count" in unit else "",
                 lam=number_of("WAVE_LENGTH1"), lam2=number_of("WAVE_LENGTH2"), meta=dict(meta))
        speed, dim = number_of("SPEED"), meta.get("SPEED_DIM", "").lower()
        if speed:
            s.time = speed if "sec" in dim and "step" in dim else 60 * step / speed if step and "deg" in dim and "min" in dim else None
        if (n := number_of("COUNT")) and int(n) != len(y):
            s.notes.append(f"The file should have {int(n)} points, but {len(y)} were found.")
        out.append(s)
    for line in read_text(path).splitlines():
        line = line.strip()
        if m := re.match(r"\*(\w+)\s*=\s*(.*)", line):
            if values:                                   # the next scan of the same file
                close()
                meta, values = dict(common), None
            if m[1] in meta and m[1] in ("SLIT_NAME", "SLIT_SPEC", "CTEMPER", "PAREX"):
                continue
            meta[m[1]] = m[2].strip()
        elif line.startswith("*BEGIN"):
            common, values = dict(meta), None
        elif line.startswith("*END"):
            close()
            meta, values = dict(common), None
        elif line and not line.startswith("*"):
            values = values if values is not None else []
            values += [v for c in re.split(r"[,;\s]+", line) if (v := number(c)) is not None]
    close()
    return out


def load_ras(path):
    out, meta, data, mode = [], {}, [], ""
    for line in read_text(path).splitlines():
        line = line.strip()
        if line.startswith("*RAS_HEADER_START"):
            meta, mode = {}, "head"
        elif line.startswith("*RAS_INT_START"):
            data, mode = [], "data"
        elif line.startswith("*RAS_INT_END"):
            mode = ""
            g = meta.get
            s = rigaku_scan(path, "", np.array(data, float), g("MEAS_SCAN_AXIS_X_INTERNAL") or g("MEAS_SCAN_AXIS_X", ""),
                            g("MEAS_SCAN_UNIT_Y", ""), number(g("MEAS_SCAN_SPEED", "")), g("MEAS_SCAN_SPEED_UNIT", ""),
                            number(g("MEAS_SCAN_STEP", "")), meta)
            s.lam, s.lam2 = number(g("HW_XG_WAVE_LENGTH_ALPHA1", "")), number(g("HW_XG_WAVE_LENGTH_ALPHA2", ""))
            out.append(s)
        elif mode == "data" and line:
            data.append([float(v) for v in line.split()[:3]])
        elif mode == "head" and line.startswith("*"):
            m = re.match(r'\*(\S+)\s+"?(.*?)"?$', line)
            if m:
                meta[m[1]] = m[2]
    return out


def load_rasx(path):
    out = []
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        profiles = sorted((n for n in names if re.fullmatch(r"Data\d+/Profile\d+\.txt", n)), key=lambda n: int(re.search(r"\d+", n)[0]))
        if not profiles:
            raise DataError("This .rasx file has no line scan, only images of the 2D detector." if names else "This file is empty.")
        if len(profiles) > MAX_SCANS:
            raise DataError(f"This file has {len(profiles)} scans, so it is probably a map. XView reads single scans.")
        for p in profiles:
            data = np.array([[float(v) for v in r.split()[:3]] for r in z.read(p).decode("utf-8-sig").splitlines() if r.strip()])
            meta, root = {}, None
            cond = next((n for n in names if n.startswith(p.split("/")[0] + "/") and "Conditions" in n), None)
            if cond:
                root = ElementTree.fromstring(z.read(cond).decode("utf-8-sig"))
                for block in ("GeneralInformation", "XrayGenerator", "ScanInformation"):
                    for e in root.iterfind(f".//{block}/*"):
                        if e.text and e.text.strip():
                            meta[e.tag] = e.text.strip()
                for e in root.iterfind(".//Axis"):
                    if e.get("Position") not in (None, "", "None"):
                        meta[f"Axis {e.get('Name')}"] = f"{e.get('Position')} {e.get('Unit') or ''}".strip()
            scan = root.find(".//ScanInformation") if cond else None
            one = (lambda t: (scan.findtext(t) or "").strip()) if scan is not None else (lambda t: "")
            s = rigaku_scan(path, "", data, one("AxisName"), one("IntensityUnit"), number(one("Speed")), one("SpeedUnit"),
                            number(one("Step")), meta)
            s.lam, s.lam2 = (number(root.findtext(f".//{t}") or "") if cond else None for t in ("WavelengthKalpha1", "WavelengthKalpha2"))
            out.append(s)
    return out


# --------------------------------------------------------------------------
# PANalytical
# --------------------------------------------------------------------------
def load_xrdml(path):
    root = ElementTree.fromstring(Path(path).read_bytes())
    for e in root.iter():
        e.tag = e.tag.rsplit("}", 1)[-1]            # the namespace changes with the version of the format
    out = []
    head = {}
    for e in root.iterfind("./comment/entry"):
        m = re.match(r"([^=:]{1,60})[=:]\s*(.+)", e.text or "")
        if m:
            head[m[1].strip()] = m[2].strip()
    for tag, name in (("./sample/id", "Sample ID"), ("./sample/name", "Sample name")):
        if root.findtext(tag):
            head[name] = root.findtext(tag).strip()
    scans = [(m, s) for m in root.iterfind("./xrdMeasurement") for s in m.iterfind("./scan")]
    if len(scans) > MAX_SCANS or any(m.get("measurementType", "").startswith("Area") for m, _ in scans):
        raise DataError(f"This file has {len(scans)} scans of a map. XView reads single scans.")
    for m, s in scans:
        points = s.find("dataPoints")
        ref = None if points is None else points.find("intensities")
        raw = None if points is None else points.find("counts")
        if ref is None and raw is None:
            continue
        y = np.array((ref if ref is not None else raw).text.split(), float)
        n = len(y)
        if ref is None and (f := points.findtext("beamAttenuationFactors")):       # "intensities" are corrected already
            f = np.array(f.split(), float)
            y = y * f if len(f) == n else y
        pos, meta = {}, dict(head)
        for p in points.iterfind("positions"):
            name = p.get("axis")
            if p.findtext("startPosition"):
                pos[name] = np.linspace(float(p.findtext("startPosition")), float(p.findtext("endPosition")), n)
                meta[f"{name} from, to"] = f"{p.findtext('startPosition')}, {p.findtext('endPosition')} {p.get('unit')}"
            elif p.findtext("listPositions"):
                v = np.array(p.findtext("listPositions").split(), float)
                if len(v) == n:
                    pos[name] = v
            elif p.findtext("commonPosition"):
                meta[name] = f"{p.findtext('commonPosition')} {p.get('unit')}"
        axis = s.get("scanAxis", "")
        meta["Scan axis"] = axis
        for tag, name in (("anodeMaterial", "Anode"), ("tension", "Tension (kV)"), ("current", "Current (mA)")):
            if m.findtext(f".//{tag}"):
                meta[name] = m.findtext(f".//{tag}")
        for e in m.iterfind("./incidentBeamPath/*"):
            if e.get("name"):
                meta[f"Incident beam: {e.tag}"] = e.get("name")
        for e in m.iterfind("./diffractedBeamPath/*"):
            if e.get("name"):
                meta[f"Diffracted beam: {e.tag}"] = e.get("name")
        code = axis_of(axis) or ("2T" if "2Theta" in pos else "OM")
        key = {"2T": "2Theta", "OM": "Omega", "PHI": "Phi", "CHI": "Chi", "Z": "Z"}[code]
        if key not in pos:
            raise DataError(f"The scan axis “{axis}” has no positions in this file.")
        t = points.findtext("commonCountingTime")
        many = points.findtext("countingTimes")
        time = float(t) if t else np.array(many.split(), float) if many else None
        if isinstance(time, np.ndarray) and len(time) != n:
            time = None
        element = ref if ref is not None else raw
        w = m.find("usedWavelength")
        lam = [number(w.findtext(k) or "") if w is not None else None for k in ("kAlpha1", "kAlpha2")]
        unit = {"counts": "counts", "cps": "cps"}.get(element.get("unit", "counts"), "")
        out.append(Scan(Path(path), "", pos[key], y, axis=code, unit=unit, time=time, lam=lam[0], lam2=lam[1], meta=meta))
    return out


# --------------------------------------------------------------------------
# Bruker
# --------------------------------------------------------------------------
def bruker_optics(root):
    """Slits, absorber and mirror that the file names"""
    out, kind = {}, "{http://www.w3.org/2001/XMLSchema-instance}type"
    for e in root.iter("InfoData"):
        if not (e.get(kind) or "").startswith("FixedSlit"):
            continue
        name, up = e.get("LogicName", ""), e.find("ParentBeringInfo")
        where = up.get("ObjectPath", "") if up is not None else ""
        h, thick = (e.find(t) for t in ("Height", "OpticThickness"))
        if name.lower().startswith(("absorber", "filter")):
            size = number(thick.get("Value", "")) if thick is not None else None
            out["Absorber or filter"] = name + (f" ({size:g} mm)" if size else "")
        elif "PrimaryTrack" in where or "SecondaryTrack/SlitMount" in where:
            size = number(h.get("Value", "")) if h is not None else None
            side = "Slit on the tube side" if "PrimaryTrack" in where else "Slit on the detector side"
            out[side] = "open" if name.lower().startswith("noslit") or not size else f"{size:g} mm"
    got = [e.get("VisibleName") for e in root.iter("SelectedOptic") if e.get("VisibleName") and e.get("VisibleName") != "Twin_Primary"]
    if got:
        out["Mirror or monochromator"] = ", ".join(dict.fromkeys(got))
    if out:
        out.setdefault("Slit on the tube side", "not listed in the file")
    return out


def tube_slit(meta):
    """(height in mm or None, sentence about the slit in front of the sample or "")"""
    text = meta.get("Slit on the tube side")
    if text is None:
        for k, v in meta.items():
            m = re.fullmatch(r"MEAS_COND_AXIS_NAME-(\d+)", str(k))
            if m and str(v).lower() == "incident slit":
                text = meta.get(f"MEAS_COND_AXIS_POSITION-{m[1]}")
            elif re.fullmatch(r"Axis Incident\s?Slit(Box)?", str(k), re.I):
                text = v
    if not text:
        return None, ""
    size = number(re.sub(r"\s*mm$", "", str(text)))
    if size and size < 5:
        return size, f"The file names a slit of {size:g} mm on the tube side."
    return None, "The file does not name a slit on the tube side." if "not listed" in str(text) else f"Slit on the tube side in the file: {text}."


def load_brml(path):
    out = []
    with zipfile.ZipFile(path) as z:
        parts = sorted((n for n in z.namelist() if re.fullmatch(r"Experiment\d+/RawData\d+\.xml", n)),
                       key=lambda n: [int(v) for v in re.findall(r"\d+", n)])
        if len(parts) > MAX_SCANS:
            raise DataError(f"This file has {len(parts)} scans, so it is probably a map. XView reads single scans.")
        for part in parts:
            root = ElementTree.fromstring(z.read(part))
            kind = "{http://www.w3.org/2001/XMLSchema-instance}type"
            lam = [None, None]
            for i, tag in enumerate(("WaveLengthAlpha1", "WaveLengthAlpha2")):
                e = root.find(f".//{tag}")
                lam[i] = number(e.get("Value", "")) if e is not None else None
            routes = [r for r in root.iterfind(".//DataRoute") if r.find("Datum") is not None]
            for route in routes[:1]:
                info = route.find("ScanInformation")
                rows = np.array([e.text.split(",") for e in route.iterfind("Datum")], float)
                axes = [a.get("AxisId", "") for a in info.iterfind("./ScanAxes/ScanAxisInfo")] if info is not None else []
                label = f"{info.get('ScanName', '')} {info.get('VisibleName', '')}" if info is not None else ""
                views = {}
                for v in route.iterfind(".//RawDataView"):
                    a, n = int(v.get("Start", 0)), int(v.get("Length", 1))
                    views.setdefault(v.get(kind), []).append((a, n, v.get("LogicName", "")))
                recorded = views.get("RecordedRawDataView")
                if not recorded:
                    raise DataError("No detector counts were found in this file.")
                a, n, _ = recorded[0]
                if n > 1:
                    raise DataError("This file holds images of a 2D detector. Integrate them to a line scan first.")
                y = rows[:, a]
                time = next((rows[:, i] for i, _, k in views.get("FixedRawDataView", []) if k == "MeasuredTime"), None)
                absorb = next((rows[:, i] for i, _, k in views.get("FixedRawDataView", []) if k == "AbsorptionFactor"), None)
                if absorb is not None and (absorb > 0).all():
                    y = y * absorb
                first = min((i for i, _, _ in views.get("VaryingRawDataView", [])), default=2)
                code = axis_of(label)
                want = "TwoTheta" if code == "2T" or "TwoTheta" in axes else axes[0] if axes else "TwoTheta"
                k = axes.index(want) if want in axes else 0
                code = "2T" if want == "TwoTheta" else "OM" if want in ("Theta", "Omega") else axis_of(want)
                meta = {"Scan": label.strip(), "Started": root.findtext("TimeStampStarted") or ""}
                for e in info.iterfind("./ScanAxes/ScanAxisInfo") if info is not None else ():
                    meta[f"{e.get('VisibleName')} from, to, step"] = ", ".join(e.findtext(t) or "" for t in ("Start", "Stop", "Increment"))
                meta.update(bruker_optics(root))
                for e in root.iterfind(".//FixedInformation/Drives/InfoData"):
                    p = e.find("Position")
                    if p is not None:
                        meta[e.get("LogicName", "")] = f"{p.get('Value')} {p.get('Unit') or ''}".strip()
                out.append(Scan(Path(path), "", rows[:, first + k], y, axis=code, unit="counts", time=time,
                                lam=lam[0], lam2=lam[1], meta=meta))
    return out


def load_rigaku_raw(path):
    """Rigaku SmartLab .raw: a header of 3158 bytes, then one 4-byte number per point, already corrected for the attenuator.
    The fields were found by comparing such files with the text files saved by the same measurement."""
    b = Path(path).read_bytes()
    if len(b) < 3158 + 20:
        raise DataError("This Rigaku .raw file is incomplete.")
    code, = struct.unpack_from("<H", b, 1482)
    lam, lam2, _ = struct.unpack_from("<3d", b, 1212)
    speed, start, stop, step = struct.unpack_from("<4f", b, 2958)
    n, = struct.unpack_from("<I", b, 3154)
    if not (0 < step < 10 and start < stop and 5 <= n <= (len(b) - 3158) // 4 and abs(start + (n - 1) * step - stop) < 2 * step):
        raise DataError("This Rigaku .raw file has a layout that XView does not know. Please save it as .ras, .rasx or .txt.")
    step = round(step, 6)
    s = Scan(Path(path), "", round(start, 5) + np.arange(n) * step, np.frombuffer(b, "<f4", n, 3158).astype(float), unit="counts",
             axis={18: "2T", 12: "OM", 62: "CHI"}.get(code, ""), time=step / speed * 60 if 0 < speed < 1000 else None)
    if 0.3 < lam < 3 and 0.3 < lam2 < 3:
        s.lam, s.lam2 = lam, lam2
    names = {18: "2θ/ω", 12: "ω", 62: "χ"}
    s.meta = {"Instrument": b[228:260].split(b"\0")[0].decode("latin-1"), "Scan axis": names.get(code, f"code {code}"),
              "Start (°)": f"{start:g}", "Stop (°)": f"{stop:g}", "Step (°)": f"{step:g}", "Speed": f"{speed:g}",
              "Anode": b[1238:1240].decode("latin-1").strip("\0 ")}
    if not s.axis:
        s.axis = name_hint(Path(path).name)[1]
        if not s.axis:
            s.notes.append(f"The scan axis (code {code}) is not known, so 2θ is assumed. Change the type on the left if this is wrong.")
    return [s]


def load_raw(path):
    """Bruker/Siemens DIFFRAC RAW, versions 1 to 4. The layout follows the description in xylib (M. Wojdyr)."""
    b = Path(path).read_bytes()

    def get(fmt, at):
        return struct.unpack_from("<" + fmt, b, at)[0]

    def text(at, n):
        return b[at:at + n].split(b"\0")[0].decode("latin-1").strip()
    out = []
    try:
        if b[:7] == b"RAW1.01":
            meta = {"Date": text(16, 10), "Time": text(26, 10), "User": text(36, 72), "Site": text(108, 218),
                    "Sample": text(326, 60), "Comment": text(386, 160), "Anode": text(608, 4)}
            lam, lam2, at = get("d", 624), get("d", 632), 712
            for _ in range(get("I", 12)):
                size, n = get("I", at), get("I", at + 4)
                theta, two, step, time, extra = (get(f, at + k) for f, k in (("d", 8), ("d", 16), ("d", 176), ("f", 192), ("I", 256)))
                y = np.frombuffer(b, "<f4", n, at + size + extra).astype(float)
                k = np.arange(n) * step
                m = {**meta, "Start θ": f"{theta:.6g}", "Start 2θ": f"{two:.6g}", "Step": f"{step:.6g}", "Time per step (s)": f"{time:.6g}",
                     "Tension (kV)": str(get("I", at + 224)), "Current (mA)": str(get("I", at + 228))}
                out.append(Scan(Path(path), "", two + k, y, unit="counts", time=time or None, lam=lam or None, lam2=lam2 or None, meta=m,
                                x_omega=theta + k))
                at += size + extra + 4 * n
        elif b[:7] == b"RAW4.00":
            meta, at, lam, lam2 = {"Date": text(12, 12), "Time": text(24, 10)}, 61, None, None
            while (seg := get("I", at)) not in (0, 160):
                size = get("I", at + 4)
                if size < 8:
                    raise ValueError
                if seg == 10:
                    meta[text(at + 12, 24).title()] = text(at + 36, size - 36)
                elif seg == 30:
                    lam, lam2 = get("d", at + 80), get("d", at + 88)
                    meta["Anode"] = text(at + 116, 4)
                at += size
            while at + 160 <= len(b) and get("I", at) in (0, 160):
                scan, start, step, n, time = text(at + 32, 24), get("d", at + 72), get("d", at + 80), get("I", at + 88), get("f", at + 92)
                size, more = get("I", at + 136), get("I", at + 140)
                used = get("d", at + 112)
                pos, m = at + 160 + more, {**meta, "Scan": scan, "Step": f"{step:.6g}", "Time per step (s)": f"{time:.6g}"}
                if size < 4 or size % 4:
                    raise DataError("This .raw file has an unusual table. Please open the .brml file, or export it as .xy.")
                y = np.frombuffer(b, "<f4", n * size // 4, pos)[::size // 4].astype(float)       # the intensity comes first
                s = Scan(Path(path), "", start + np.arange(n) * step, y, axis=axis_of(scan), unit="counts", time=time or None,
                         lam=lam or used or None, lam2=lam2 or None, meta=m)
                if not s.axis:
                    s.notes.append(f"Scan type “{scan}” is not known. Check the type and the angle, or use the .brml file.")
                out.append(s)
                at = pos + size * n
        elif b[:4] == b"RAW2":
            lam, lam2, at = get("f", 190), get("f", 194), 256
            meta = {"Date": text(168, 20), "Anode": text(188, 2)}
            for _ in range(get("H", 4)):
                size, n, time, step, start = get("H", at), get("H", at + 2), get("f", at + 8), get("f", at + 12), get("f", at + 16)
                y = np.frombuffer(b, "<f4", n, at + size).astype(float)
                out.append(Scan(Path(path), "", start + np.arange(n) * step, y, unit="counts", time=time or None, lam=lam or None,
                                lam2=lam2 or None, meta=dict(meta)))
                at += size + 4 * n
        elif b[:4] == b"RAW ":
            at, more = 4, 1
            while more:
                if b[at:at + 4] == b"RAW ":
                    at += 4
                n, time, step, start = get("I", at), get("f", at + 4), get("f", at + 8), get("f", at + 20)
                meta = {"Sample": text(at + 36, 32)}
                lam, lam2, more = get("f", at + 68), get("f", at + 72), get("I", at + 148)
                y = np.frombuffer(b, "<f4", n, at + 152).astype(float)
                out.append(Scan(Path(path), "", start + np.arange(n) * step, y, unit="counts", time=time or None, lam=lam or None,
                                lam2=lam2 or None, meta=meta))
                at += 152 + 4 * n
        else:
            raise DataError("This .raw file was not written by Bruker DIFFRAC. Please export the scan as text.")
    except (struct.error, ValueError):
        if not out:
            raise DataError("This .raw file is damaged or has an unknown layout.") from None
        out[-1].notes.append("The file ends too early. Only complete scans are shown.")
    return out


# --------------------------------------------------------------------------
def find_reader(path):
    """The function that can read this file, from its first bytes"""
    size = path.stat().st_size
    if not size:
        raise DataError("The file is empty (0 bytes). Please export it again from the measurement software.")
    with open(path, "rb") as f:
        b = f.read(4096)
    if b[:2] == b"PK":
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
        if any(n.startswith("Experiment") for n in names):
            return load_brml
        if any(re.match(r"Data\d+/", n) for n in names):
            return load_rasx
        return load_excel
    if b[:4] == b"\xd0\xcf\x11\xe0":
        return load_excel
    if b[:3] == b"RAW":
        return load_raw
    if b[:3] == b"FI\0":
        return load_rigaku_raw
    start = b.lstrip(b"\xef\xbb\xbf \r\n\t")
    if start.startswith(b"*RAS_"):
        return load_ras
    if start.startswith(b"*TYPE") and b"*CLASS" in b:
        return load_rigaku_asc
    if start.startswith(b"<") and b"xrdMeasurement" in b:
        return load_xrdml
    wide = b[:2] in (b"\xff\xfe", b"\xfe\xff") or b[1:20:2].count(0) > 8 or b[0:20:2].count(0) > 8
    if not wide and b"\0" in b:
        raise DataError("This binary format is not known. Please export the scan as text (.txt, .xy or .csv) in the measurement software.")
    return load_text


def load_file(path):
    """All scans of one file."""
    path = Path(path)
    try:
        found = find_reader(path)(path)
    except (zipfile.BadZipFile, ElementTree.ParseError):
        raise DataError("The file is damaged or incomplete.") from None
    out = []
    for s in found:
        ok = np.isfinite(s.x) & np.isfinite(s.y)
        s.time = s.time[ok] if isinstance(s.time, np.ndarray) else s.time
        s.x_omega = s.x_omega[ok] if s.x_omega is not None else None
        s.x, s.y = s.x[ok], s.y[ok]
        if len(s.x) < 5 or s.x.min() < -360 or s.x.max() > 360:         # too short, or not an angle
            continue
        if len(s.x) < 12 and (np.diff(s.x) == 0).any():                # steps of a density profile
            continue
        if s.x[0] > s.x[-1]:
            s.x, s.y = s.x[::-1], s.y[::-1]
            s.time = s.time[::-1] if isinstance(s.time, np.ndarray) else s.time
        if (np.diff(s.x) <= 0).any():               # some programs round the angle, so neighbors can be equal
            s.x = s.x + np.arange(len(s.x)) * 1e-9
            if (np.diff(s.x) <= 0).any():
                order = np.argsort(s.x, kind="stable")
                s.x, s.y = s.x[order], s.y[order]
                s.time = s.time[order] if isinstance(s.time, np.ndarray) else s.time
        if (s.y < 0).any():
            s.notes.append("The file has negative intensities. They are kept, but cannot be shown on a log scale.")
        s.kind = find_kind(s)
        out.append(s)
    if not out:
        head = Path(path).read_bytes()[:3000]
        if b"Layer Name" in head or b"GlobalFit" in head:
            raise DataError("This is a results file of a layer model, not a scan. Open the measured curve instead.")
        raise DataError("No table with angle and intensity was found.")
    if len(out) > MAX_SCANS:
        raise DataError(f"This file has {len(out)} scans, so it is probably a map. XView reads single scans.")
    names = set()
    for i, s in enumerate(out, 1):
        s.count = len(out)
        s.label = path.stem + (f" {s.label or f'scan {i}'}" if len(out) > 1 else "")
        if s.label in names:
            s.label += f" ({i})"
        names.add(s.label)
    return out
