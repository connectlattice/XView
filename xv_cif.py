# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Crystal structures from CIF files of the user, and the diffraction pattern calculated from them."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field, replace
from fractions import Fraction
from functools import lru_cache
from math import gcd
from pathlib import Path

import numpy as np

from xv_core import ELEMENTS
from xv_read import DataError, read_text

HC = 12398.41984            # eV·Å


# --------------------------------------------------------------------------
# Reading
# --------------------------------------------------------------------------
def tokens(text):
    """The words of a CIF: [(word, quoted), ...]"""
    out, lines, i = [], text.replace("\r\n", "\n").replace("\r", "\n").split("\n"), 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):                                # text over several lines
            part = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                part.append(lines[i])
                i += 1
            out.append(("\n".join(part).strip(), True))
            line = lines[i][1:] if i < len(lines) else ""
        for m in re.finditer(r"""'((?:[^']|'(?=\S))*)'(?=\s|$)|"((?:[^"]|"(?=\S))*)"(?=\s|$)|(#.*)|(\S+)""", line):
            if m[3] is None:
                out.append((next(g for g in (m[1], m[2], m[4]) if g is not None), m[4] is None))
        i += 1
    return out


def blocks(text):
    """[(name, {tag: value}, {tag: [values]}), ...]. Tags in small letters, with _ instead of the dots of newer files"""
    words, out, i = tokens(text), [], 0

    def tag(k):
        return k < len(words) and not words[k][1] and words[k][0].startswith("_")

    def key(k):
        return k < len(words) and not words[k][1] and re.match(r"(data_|loop_$|save_|stop_$|global_$)", words[k][0], re.I)
    while i < len(words):
        w, quoted = words[i]
        low = w.lower()
        if not quoted and low.startswith("data_"):
            out.append((w[5:], {}, {}))
            i += 1
        elif not quoted and low == "loop_":
            i += 1
            names = []
            while tag(i):
                names.append(words[i][0].lower().replace(".", "_"))
                i += 1
            vals = []
            while i < len(words) and not tag(i) and not key(i):
                vals.append(words[i][0])
                i += 1
            if out and names:
                rows = len(vals) // len(names)
                for j, n in enumerate(names):
                    out[-1][2][n] = vals[j::len(names)][:rows]
        elif tag(i) and i + 1 < len(words) and not tag(i + 1) and not key(i + 1):
            if out:
                out[-1][1][low.replace(".", "_")] = words[i + 1][0]
            i += 2
        else:
            i += 1
    return out


def value(text):
    """'5.431(2)' gives 5.431; None for ? and ."""
    m = re.match(r"\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)", str(text))
    return float(m[1]) if m else None


def operation(text):
    """'-x+1/2, y, z' gives (3 × 3 matrix, shift)"""
    parts = text.lower().replace(" ", "").split(",")
    if len(parts) != 3:
        raise ValueError(text)
    R, t = np.zeros((3, 3)), np.zeros(3)
    for i, p in enumerate(parts):
        used = ""
        for m in re.finditer(r"([-+]?)(?:(\d+(?:\.\d+)?(?:/\d+)?|\.\d+)\*?)?([xyz])?", p):
            if not m[0] or m[0] in "+-":
                continue
            v = float(Fraction(m[2])) if m[2] else 1.0
            v = -v if m[1] == "-" else v
            if m[3]:
                R[i, "xyz".index(m[3])] += v
            else:
                t[i] += v
            used += m[0]
        if used != p:
            raise ValueError(text)
    return R, t


def element(text):
    """'Al3+', 'O2-', 'Fe1' give the element"""
    m = re.match(r"([A-Za-z]{1,2})", text.strip())
    if m:
        for n in (2, 1):
            e = m[1][:n].capitalize()
            if len(m[1]) >= n and e in ELEMENTS:
                return e
        if m[1][0].upper() == "D":                          # deuterium
            return "H"
    return None


@dataclass
class Crystal:
    """cell: a, b, c in Å and α, β, γ in degrees. atoms: (element, x, y, z, occupancy, B in Å²) of the whole cell"""
    path: Path
    name: str
    cell: tuple
    atoms: list
    group: str = ""
    turns: list = field(default_factory=list)          # rotations of the space group
    notes: list = field(default_factory=list)


def nice(v):
    """0.3333 means 1/3"""
    for f in (1 / 3, 2 / 3, 1 / 6, 5 / 6):
        if abs(abs(v) - f) < 6e-4:
            return np.copysign(f, v)
    return v


def matrix(cell):
    """Vectors of the unit cell as rows, Å"""
    a, b, c = cell[:3]
    al, be, ga = np.radians(cell[3:])
    x = np.cos(be)
    y = (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    z2 = 1 - x * x - y * y
    if min(a, b, c) <= 0 or z2 <= 0:
        raise ValueError("cell")
    return np.array([[a, 0, 0], [b * np.cos(ga), b * np.sin(ga), 0], [c * x, c * y, c * np.sqrt(z2)]])


def load_cif(path):
    """All structures of a file"""
    path = Path(path)
    found, why = [], ""
    for name, one, many in blocks(read_text(path)):
        cell = [value(one.get(f"_cell_{k}", "")) for k in ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")]
        cell = cell[:3] + [90.0 if v is None else v for v in cell[3:]]
        if None in cell or "_atom_site_fract_x" not in many:
            why = why or "It has no unit cell or no atoms."
            continue
        c = Crystal(path, "", tuple(cell), [])
        try:
            M = matrix(cell)
        except ValueError:
            why = "The unit cell is not possible."
            continue
        get = {**{k: [v] for k, v in one.items()}, **many}.get
        c.group = " ".join((get("_symmetry_space_group_name_h-m") or get("_space_group_name_h-m_alt") or get("_space_group_name_h-m_ref") or [""])[0].split())
        ops = next((get(k) for k in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz", "_space_group_symop_operation_xyz_") if get(k)), None)
        nr = value((get("_space_group_it_number") or get("_symmetry_int_tables_number") or [""])[0])
        if ops is None:
            if (nr or 1) != 1 or c.group.replace(" ", "").upper() not in ("", "P1", "?"):
                why = (f"It names the space group {c.group or int(nr)}, but does not list its symmetry operations. Open the file in VESTA and export it as CIF again: "
                       "VESTA writes them.")
                continue
            ops = ["x,y,z"]
            if not c.group and nr is None:
                c.notes.append("The file gives no symmetry, so the atoms in the file are taken as the whole cell.")
        try:
            ops = [operation(o) for o in ops]
        except (ValueError, ZeroDivisionError):
            why = "A symmetry operation cannot be read."
            continue
        c.turns = list({R.tobytes(): R for R, _ in ops}.values())
        n = len(many["_atom_site_fract_x"])

        def column(*names, n=n, get=get):
            return next((get(k) for k in names if get(k) and len(get(k)) == n), [None] * n)
        kinds, labels = column("_atom_site_type_symbol"), column("_atom_site_label")
        xyz = [column(f"_atom_site_fract_{k}") for k in "xyz"]
        occ = column("_atom_site_occupancy")
        u, b = column("_atom_site_u_iso_or_equiv"), column("_atom_site_b_iso_or_equiv")
        missing, no_b, short = set(), 0, 0
        for i in range(n):
            e = element(kinds[i] or "") or element(labels[i] or "")
            p = [value(k[i]) for k in xyz]
            if e is None or None in p:
                if None not in p or e:
                    missing.add(labels[i] or kinds[i] or "?")
                continue
            q = value(occ[i]) if occ[i] is not None else None
            B = value(b[i]) if b[i] is not None and value(b[i]) is not None else 8 * np.pi ** 2 * value(u[i]) if u[i] is not None and value(u[i]) is not None else None
            if B is None or not -0.5 < B < 50:
                B, no_b = 0.5, no_b + 1
            p, seen = np.array([nice(v) for v in p]), []
            for R, t in ops:
                w = (R @ p + t) % 1.0
                if not any(np.linalg.norm((d - np.round(d)) @ M) < 0.1 for d in (w - s for s in seen)):
                    seen.append(w)
            short += len(seen)
            c.atoms += [(e, *s, 1.0 if q is None else q, max(B, 0.0)) for s in seen]
        if not c.atoms:
            why = "None of its atoms can be used."
            continue
        if missing:
            c.notes.append(f"Left out, because the element or the position is not known: {', '.join(sorted(missing))}.")
        if no_b:
            c.notes.append("Without thermal parameters in the file, B = 0.5 Å² is used.")
        text = (get("_chemical_formula_sum") or get("_chemical_formula_structural") or [""])[0]
        c.name = "" if text in ("?", ".") else re.sub(r"(?<=[A-Za-z])1(?![\d.])", "", text.replace(" ", ""))
        c.name = c.name or name or path.stem
        found.append(c)
    if not found:
        raise DataError(f"{path.name} cannot be used. {why or 'It is not a CIF file with a crystal structure.'}")
    return found


# --------------------------------------------------------------------------
# Scattering
# --------------------------------------------------------------------------
@lru_cache(None)
def tables():
    here = Path(__file__).resolve().parent
    with np.load(here / "xv_form_factors.npz") as f, np.load(here / "xv_scattering.npz") as g:
        return {k: f[k].astype(float) for k in f.files}, {k: g[k].astype(float) for k in g.files}


def atom_factor(e, s2, lam):
    """Scattering of an atom, with s2 = (sin θ / λ)², Å⁻²"""
    f0, f12 = tables()
    p, (energy, f1, f2) = f0[e], f12[e]
    k = HC / lam
    f = p[5] + np.sum(p[:5, None] * np.exp(-p[6:, None] * s2), axis=0)
    return f + np.interp(k, energy, f1) - ELEMENTS[e][0] + 1j * np.interp(k, energy, f2)


@dataclass
class Line:
    """A reflection. hkl: names of the planes; d in Å; F2: |F|² summed over all planes with this d; strength: % of the strongest line of a powder"""
    hkl: list
    d: float
    two_theta: float
    F2: float
    strength: float = 0.0
    count: int = 1


def structure_factors(c, H, lam):
    """|F|² of the planes H (n × 3)"""
    G = np.linalg.inv(matrix(c.cell))                                # columns: reciprocal vectors
    s2 = np.sum((H @ G.T) ** 2, axis=1) / 4
    F = np.zeros(len(H), complex)
    for e in {a[0] for a in c.atoms}:
        atoms = np.array([a[1:] for a in c.atoms if a[0] == e])
        f = atom_factor(e, s2, lam)
        for lo in range(0, len(atoms), 200):
            a = atoms[lo:lo + 200]
            F += f * np.sum(a[:, 3] * np.exp(-s2[:, None] * a[:, 4]) * np.exp(2j * np.pi * (H @ a[:, :3].T)), axis=1)
    return np.abs(F) ** 2


def spacing(cell, H):
    H = np.atleast_2d(np.asarray(H, float))
    return 1 / np.sqrt(np.sum((H @ np.linalg.inv(matrix(cell)).T) ** 2, axis=1))


def angle(d, lam):
    """2θ; NaN if the plane cannot be reached"""
    s = lam / (2 * np.asarray(d, float))
    return np.where(s < 1, 2 * np.degrees(np.arcsin(np.minimum(s, 1))), np.nan)


def lorentz(two_theta):
    """Lorentz and polarization factor of a powder diffractometer without a monochromator"""
    t = np.radians(np.asarray(two_theta) / 2)
    return (1 + np.cos(2 * t) ** 2) / (np.sin(t) ** 2 * np.cos(t))


def name_of(H):
    """Of all planes that belong together, the usual name: no minus signs, large numbers first in cubic crystals"""
    return tuple(int(v) for v in max(H, key=lambda h: (-(h < 0).sum(), h[0], h[1], h[2])))


def text_of(hkl):
    """(1, 0, -1) gives '10-1'; with spaces if a number has two digits"""
    return (" " if max(abs(v) for v in hkl) > 9 else "").join(map(str, hkl))


def powder(c, lam, lo=0.0, hi=180.0):
    """All reflections between two angles, with their strength in a powder"""
    top = min(np.sin(np.radians(min(hi, 179.9) / 2)) * 2 / lam, 2 / lam)          # largest 1/d
    if c.cell[0] * c.cell[1] * c.cell[2] * top ** 3 > 6e5:
        raise DataError("The unit cell is too large for a calculated pattern.")
    n = [int(np.ceil(v * top)) for v in c.cell[:3]]
    H = np.stack(np.meshgrid(*(np.arange(-k, k + 1) for k in n), indexing="ij"), -1).reshape(-1, 3)
    H = H[np.any(H != 0, axis=1)]
    d = spacing(c.cell, H)
    ok = (1 / d <= top * (1 + 1e-9)) & (angle(d, lam) >= lo)
    H, d = H[ok], d[ok]
    if not len(H):
        return []
    order = np.argsort(-d, kind="stable")
    H, d = H[order], d[order]
    F2 = structure_factors(c, H.astype(float), lam)
    out = []
    for g in np.split(np.arange(len(d)), np.flatnonzero(-np.diff(d) > 2e-6 * d[1:]) + 1):
        total = float(F2[g].sum())
        families = {}                                                # 333 and 511 share a line, but they are not the same planes
        if len(c.turns) > 1:
            left = {tuple(H[i]): i for i in g}
            while left:
                h = np.array(next(iter(left)))
                same = {tuple(int(v) for v in np.round(k * (h @ R))) for R in c.turns for k in (1, -1)}
                families[len(families)] = [left.pop(k) for k in same if k in left] or [left.pop(tuple(h))]
        else:
            for i in g:
                families.setdefault((tuple(sorted(np.abs(H[i]))), round(float(F2[i]) / (F2[g].max() or 1), 2)), []).append(i)
        names = [name_of(H[f]) for f in sorted(families.values(), key=lambda f: -F2[f].sum()) if F2[f].sum() > 1e-3 * total]
        x = float(angle(d[g[0]], lam))
        out.append(Line(names, float(d[g[0]]), x, total, total * float(lorentz(x)), len(g)))
    best = max(q.strength for q in out)
    out = [replace(q, strength=100 * q.strength / best) for q in out if best > 0 and q.strength > 5e-4 * best]
    return out


def planes(text):
    """'001', '0 0 1', '1-10', '(0001)' give (0, 0, 1) and so on. Four numbers are those of a hexagonal crystal"""
    t = text.strip().strip("()[]{}")
    v = [int(k) for k in (re.findall(r"-?\d+", t) if re.search(r"[\s,]", t) else re.findall(r"-?\d", t))]
    if len(v) == 4 and v[0] + v[1] + v[2] == 0:
        v = [v[0], v[1], v[3]]
    if len(v) != 3 or not any(v):
        return None
    g = gcd(*v)
    return tuple(k // g for k in v)


def film(c, lam, plane, lo=0.0, hi=180.0, stretch=1.0):
    """Only the planes parallel to the surface: what a 2θ-ω scan of an epitaxial film shows. stretch: measured spacing / spacing of the CIF"""
    top = int(spacing(c.cell, plane)[0] * stretch * 2 / lam)
    if top < 1:
        return []
    H = np.array([[n * k for k in plane] for n in range(1, top + 1)], float)
    d = spacing(c.cell, H) * stretch
    F2 = structure_factors(c, H, lam)
    x = angle(d, lam)
    s = F2 * lorentz(x)
    return [Line([tuple(int(k) for k in h)], float(a), float(t), float(f), 100 * float(q / s.max()))
            for h, a, t, f, q in zip(H, d, x, F2, s) if s.max() > 0 and lo <= t <= hi and f > 1e-4 * F2.max()]


def curve(lines, x, width):
    """Powder pattern with peaks of one width (FWHM, degrees); the strongest peak has the height 1"""
    y = np.zeros(len(x))
    for q in lines:
        u = (x - q.two_theta) / (width / 2)
        y += q.strength * (0.5 / (1 + u * u) + 0.5 * np.exp(-np.log(2) * u * u))
    return y / y.max() if len(y) and y.max() > 0 else y


# --------------------------------------------------------------------------
# Comparison with a scan
# --------------------------------------------------------------------------
def pairs(lines, peaks, near):
    """{index of the line: peak}. Every peak belongs to one line at most, the closest pairs first"""
    found = sorted((abs(q.two_theta - p.x), i, j) for i, q in enumerate(lines) for j, p in enumerate(peaks) if abs(q.two_theta - p.x) <= near)
    out, used = {}, set()
    for _, i, j in found:
        if i not in out and j not in used:
            out[i] = peaks[j]
            used.add(j)
    return out


def system(cell):
    """Which lattice constants belong together: a list of groups, for example [(0, 1), (2,)] for tetragonal and hexagonal crystals"""
    a, b, c, al, be, ga = cell

    def same(u, v):
        return abs(u - v) < 1e-3 * abs(u)
    right = [abs(v - 90) < 0.02 for v in (al, be, ga)]
    if all(right):
        return [(0, 1, 2)] if same(a, b) and same(b, c) else [(0, 1), (2,)] if same(a, b) else [(0,), (1,), (2,)]
    if right[0] and right[1] and abs(ga - 120) < 0.02 and same(a, b):
        return [(0, 1), (2,)]
    if same(a, b) and same(b, c) and same(al, be) and same(be, ga):
        return [(0, 1, 2)]                                               # rhombohedral; the angle is kept
    return [(0,), (1,), (2,)]


def fit_cell(c, found, lam):
    """Lattice constants that suit the measured peaks best. found: [(hkl, measured 2θ), ...]. Angles are kept.
    Returns (cell, uncertainty of a, b, c, constants that could be fitted)"""
    groups = system(c.cell)
    H = np.array([h for h, _ in found], float)
    want = 2 * np.sin(np.radians(np.array([x for _, x in found]) / 2)) / lam               # 1/d
    cell = list(c.cell)

    def calc(f):
        k = list(c.cell)
        for g, v in zip(groups, f):
            for i in g:
                k[i] = c.cell[i] * v
        return 1 / spacing(k, H)
    f = np.ones(len(groups))
    err = np.full(len(groups), np.nan)
    free = np.zeros(len(groups), bool)
    for _ in range(12):
        now = calc(f)
        J = np.array([(calc(f + 1e-5 * (np.arange(len(f)) == i)) - now) / 1e-5 for i in range(len(f))]).T
        size = np.abs(J).max(axis=0)
        free = size > 1e-3 * size.max()
        U, s, V = np.linalg.svd(J[:, free], full_matrices=False)
        if len(found) < free.sum() or s[-1] < 1e-4 * s[0]:                               # for example, only 002 and 004 say nothing about a
            raise DataError("These peaks do not fix all lattice constants. Peaks of other planes are needed, or choose “Film”.")
        step = V.T @ (U.T @ (want - now) / s)
        f[free] += step
        if np.abs(step).max() < 1e-9:
            break
    rest = want - calc(f)
    if len(found) > free.sum():
        err[free] = np.sqrt(np.sum(rest ** 2) / (len(found) - free.sum()) * np.sum((V.T / s) ** 2, axis=1))
    sig = [np.nan] * 3
    for g, v, e, ok in zip(groups, f, err, free):
        for i in g:
            cell[i] = c.cell[i] * v
            sig[i] = c.cell[i] * e if ok else np.nan
    return tuple(cell), sig, [i for g, ok in zip(groups, free) if ok for i in g]


def save_comparison(rows, path):
    """rows: [[phase, scan, hkl, d, calculated 2θ, strength, measured 2θ, difference, measured height in %], ...]"""
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["CIF", "Measurement", "hkl", "d (Å)", "Calculated 2θ (°)", "Calculated strength (%)", "Measured 2θ (°)", "Measured − calculated (°)",
                    "Measured strength (%)"])
        w.writerows(rows)
