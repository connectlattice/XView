# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Calculations: peaks of XRD scans, film thickness from XRR, smoothing, tables. No interface code.

Rocking curves are in xv_rocking.py, phi scans in xv_phi.py, layer models of XRR curves in xv_model.py."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field

import numpy as np

from xv_read import DataError, load_file

__all__ = ["DataError", "Options", "load_file", "process"]       # for use in other scripts

CU_KA1 = 1.540593                       # Å
R_E = 2.8179403e-5                      # classical electron radius, Å
SHAPES = {"pv": "Pseudo-Voigt", "g": "Gauss", "l": "Lorentz"}

# key: (name, unit, digits) of the results tables
PEAK_COLUMNS = (("x", "2θ", "°"), ("d", "d", "Å"), ("height", "Height", ""), ("fwhm", "FWHM", "°"), ("area", "Area", ""),
                ("size", "Crystallite size", "nm"), ("ref", "Nearest reference line", ""))
XRR_COLUMNS = (("t1", "Thickness 1\n(strongest)", "nm"), ("t2", "Thickness 2", "nm"), ("t3", "Thickness 3", "nm"),
               ("res", "Thickness\nresolution", "nm"), ("tc", "Critical angle\n2θc", "°"), ("rho_e", "Electron density", "e/Å³"))
PHI_COLUMNS = (("n", "Peak", ""), ("x", "φ", "°"), ("gap", "Distance to\nthe next peak", "°"), ("fwhm", "FWHM", "°"), ("height", "Height", ""),
               ("area", "Area", ""), ("share", "Share of\nthe area", "%"))
RC_COLUMNS = (("func", "Function", ""), ("center", "Center", "°"), ("fwhm", "FWHM (fit)", "°"), ("arcsec", "FWHM (fit)", "arcsec"),
              ("direct", "FWHM (read off)", "°"), ("height", "Height", ""), ("eta", "Lorentz part", "%"),
              ("r2", "R²", ""), ("gauss", "FWHM\n(Gauss fit)", "°"), ("gauss_r2", "R²\n(Gauss fit)", ""))


@dataclass
class Smoothing:
    method: str = ""                    # "" = off, "mean", "sg" (Savitzky-Golay), "gauss"
    points: int = 9                     # width of the window (Gauss: FWHM), in points
    fit: bool = False                   # calculate with the smoothed data, not only show them


@dataclass
class Options:
    shape: str = "pv"                   # XRD peaks: "pv", "g", "l"
    background: bool = False            # subtract the background of XRD scans
    limit: float = 5                    # smallest peak, in units of the noise
    ka2: bool = False                   # every peak has a Kα2 partner
    instrument: float = 0               # peak width of the instrument, degrees
    align: float = 0                    # move the scan so that the peak near this 2θ sits exactly there
    cps: bool = False                   # counts per second where the time is known
    refs: tuple = ()                    # [(name, d in Å), ...] for the column "Reference line"
    ref_near: float = 0.3               # a reference line belongs to a peak that is not farther away than this, degrees
    r_min: float = 0                    # XRR: 2θ range for the thickness, 0 = automatic
    r_max: float = 0
    rc_shape: str = "pv"                # rocking curves: a key of xv_rocking.FUNCTIONS
    rc_peaks: int = 1                   # 2: a narrow peak on a broad one
    rc_slope: bool = False              # background: a sloping line instead of a constant
    smooth: dict = field(default_factory=dict)          # {kind: Smoothing}


@dataclass
class Peak:
    x: float
    height: float
    fwhm: float
    area: float
    eta: float
    x_err: float = float("nan")
    fwhm_err: float = float("nan")
    d: float = float("nan")
    size: float = float("nan")
    ref: str = ""
    extra: tuple = ()                   # rocking curves: values that belong to the function
    read_off: bool = False              # no fit was possible: position and width come from the curve itself


@dataclass
class Result:
    kind: str
    axis: str
    x: np.ndarray
    y: np.ndarray
    unit: str
    lam: float
    params: dict = field(default_factory=dict)
    peaks: list = field(default_factory=list)
    fits: list = field(default_factory=list)            # [(x, y), ...] smooth curves
    parts: list = field(default_factory=list)           # [(x, y), ...] the single peaks of a fit with two peaks
    gauss: tuple | None = None                          # rocking curves: (x, y) of the plain Gauss fit
    fft: tuple | None = None                            # (thickness in nm, strength 0…1)
    thickness: list = field(default_factory=list)       # nm, strongest first
    minima: object = None                               # positions of the fringe minima that gave the thickness
    notes: list = field(default_factory=list)
    model: object = None                                # XRR: fitted layer model (xv_model.Model)
    smooth: object = None                               # smoothed intensity, if smoothing is on
    lines: list = field(default_factory=list)           # [(text, d in Å), ...] reference lines that have a peak


# --------------------------------------------------------------------------
# Angles, spacings, reference lines
# --------------------------------------------------------------------------
def q_of(two_theta, lam):
    """Scattering vector in 1/Å"""
    return 4 * np.pi / lam * np.sin(np.radians(np.asarray(two_theta, float) / 2))


def d_of(two_theta, lam):
    s = np.sin(np.radians(two_theta / 2))
    return lam / (2 * s) if s > 0 else float("nan")


def angle_of(d, lam):
    """2θ of a spacing; nan if it cannot be reached with this wavelength."""
    s = lam / (2 * d) if d and d > 0 else 2
    return float(2 * np.degrees(np.arcsin(s))) if s <= 1 else float("nan")


def spacing(system, cell, hkl):
    """d in Å. cell: (a,) cubic, (a, c) hexagonal and tetragonal, (a, b, c) orthorhombic, (a, b, c, β) monoclinic"""
    h, k, l = hkl
    if system == "cubic":
        inv = (h * h + k * k + l * l) / cell[0] ** 2
    elif system == "hexagonal":
        inv = 4 / 3 * (h * h + h * k + k * k) / cell[0] ** 2 + l * l / cell[1] ** 2
    elif system == "tetragonal":
        inv = (h * h + k * k) / cell[0] ** 2 + l * l / cell[1] ** 2
    elif system == "orthorhombic":
        inv = h * h / cell[0] ** 2 + k * k / cell[1] ** 2 + l * l / cell[2] ** 2
    else:
        a, b, c, beta = cell
        s, co = np.sin(np.radians(beta)), np.cos(np.radians(beta))
        inv = (h * h / a ** 2 + (k * s / b) ** 2 + l * l / c ** 2 - 2 * h * l * co / (a * c)) / s ** 2
    return float(inv ** -0.5) if inv > 0 else float("nan")


# usual literature values at room temperature, for orientation. Strain and composition move the real peaks.
# A name with a surface, such as "Si (100)", has only the planes parallel to it. * = forbidden, but seen as a weak, sharp peak.
MATERIALS = {
    "AlN": ("hexagonal", (3.112, 4.982), "100 002 101 102 110 103 112 004"),
    "GaN": ("hexagonal", (3.189, 5.185), "100 002 101 102 110 103 004"),
    "ScN": ("cubic", (4.503,), "111 200 220"),
    "TiN": ("cubic", (4.242,), "111 200 220 222"),
    "Al₂O₃ (sapphire)": ("hexagonal", (4.759, 12.993), "012 104 110 006 113 0,0,12"),
    "Sapphire (0006)": ("hexagonal", (4.759, 12.993), "006 0,0,12"),
    "Si (100)": ("cubic", (5.4310,), "400 200*"),
    "Si (111)": ("cubic", (5.4310,), "111 333 222*"),
    "4H-SiC": ("hexagonal", (3.073, 10.053), "004 008"),
    "6H-SiC": ("hexagonal", (3.081, 15.117), "006 0,0,12"),
    "β-Ga₂O₃": ("monoclinic", (12.23, 3.04, 5.80, 103.7), "-201 400 -402 020 -603"),
    "ZnO": ("hexagonal", (3.250, 5.207), "100 002 101 004"),
    "MgO": ("cubic", (4.212,), "111 200 220 400"),
    "STO (001) = (100)": ("cubic", (3.905,), "001 002 003"),
    "STO (111)": ("cubic", (3.905,), "111 222"),
    "BFO (001)": ("cubic", (3.965,), "001 002 003"),                    # pseudocubic cell
    "BFO (111)": ("cubic", (3.965,), "111 222"),
    "HZO (orthorhombic)": ("orthorhombic", (5.25, 5.04, 5.063), "111 200 020 002 220 022 202"),          # mean of HfO2 and ZrO2
    "HZO (monoclinic)": ("monoclinic", (5.13, 5.19, 5.30, 99.2), "-111 111 200 020 002"),              # mean of HfO2 and ZrO2
    "HfO₂ (orthorhombic)": ("orthorhombic", (5.24, 5.01, 5.05), "111 200 020 002 220"),
    "TiO₂ anatase": ("tetragonal", (3.785, 9.514), "101 004 200 105"),
    "TiO₂ rutile": ("tetragonal", (4.594, 2.959), "110 101 200 111 211"),
    "Pt": ("cubic", (3.924,), "111 200 220"),
    "Au": ("cubic", (4.079,), "111 200 220"),
    "Mo": ("cubic", (3.147,), "110 200 211"),
    "W": ("cubic", (3.165,), "110 200 211"),
    "Al": ("cubic", (4.050,), "111 200 220"),
}


SHORT = {"Sapphire (0006)": "Al₂O₃", "HZO (monoclinic)": "m-HZO", "HZO (orthorhombic)": "o-HZO"}
OLD_NAMES = {"Si": ("Si (100)", "Si (111)"), "SrTiO₃": ("STO (001) = (100)", "STO (111)")}               # settings of older versions


def parse_hkl(text):
    """'002', '-201', '0,0,12' or '1 0 -3'"""
    parts = re.split(r"[\s,]+", text.strip())
    if len(parts) == 1:
        parts = re.findall(r"-?\d", text)
    if len(parts) != 3 or not all(re.fullmatch(r"-?\d+", p) for p in parts):
        raise ValueError(text)
    return tuple(int(p) for p in parts)


def reference_lines(names):
    """[(text, d in Å), ...] of the chosen materials"""
    out = []
    for n in names:
        if n in MATERIALS:
            system, cell, planes = MATERIALS[n]
            for p in planes.split():
                name = SHORT.get(n) or n.split(" (")[0]
                out.append((f"{name} {p.strip('*').replace(',', ' ')}" + (" (forbidden)" if "*" in p else ""), spacing(system, cell, parse_hkl(p.strip("*")))))
    return out


def match_lines(peaks, lines, lam, near):
    """{index of the peak: (text, d, distance in 2θ)}. Every peak gets at most one line and every line one peak, the closest first."""
    pairs = sorted((abs(p.x - a), i, k, p.x - a) for k, (_, d) in enumerate(lines) for a in [angle_of(d, lam)] if a == a
                   for i, p in enumerate(peaks) if abs(p.x - a) <= near)
    out, used = {}, set()
    for _, i, k, off in pairs:
        if i not in out and k not in used:
            out[i] = (*lines[k], off)
            used.add(k)
    return out


def own_lines(text, lam=CU_KA1):
    """'36.0 AlScN 002; 41.7 Al2O3 006' gives [(text, d), ...]. The angles are 2θ for this wavelength."""
    out = []
    for part in re.split(r"[;\n]+", text):
        m = re.match(r"\s*(\d+(?:[.,]\d+)?)\s*°?\s*(.*)", part)
        if m and 0 < float(m[1].replace(",", ".")) < 180:
            out.append((m[2].strip() or m[1], d_of(float(m[1].replace(",", ".")), lam)))
    return out


ELEMENTS = {k: (int(z), float(m)) for k, z, m in (t.split(":") for t in (
    "H:1:1.008 He:2:4.0026 Li:3:6.94 Be:4:9.0122 B:5:10.81 C:6:12.011 N:7:14.007 O:8:15.999 F:9:18.998 Ne:10:20.18 Na:11:22.99 "
    "Mg:12:24.305 Al:13:26.982 Si:14:28.085 P:15:30.974 S:16:32.06 Cl:17:35.45 Ar:18:39.95 K:19:39.098 Ca:20:40.078 Sc:21:44.956 "
    "Ti:22:47.867 V:23:50.942 Cr:24:51.996 Mn:25:54.938 Fe:26:55.845 Co:27:58.933 Ni:28:58.693 Cu:29:63.546 Zn:30:65.38 "
    "Ga:31:69.723 Ge:32:72.63 As:33:74.922 Se:34:78.971 Br:35:79.904 Rb:37:85.468 Sr:38:87.62 Y:39:88.906 Zr:40:91.224 "
    "Nb:41:92.906 Mo:42:95.95 Ru:44:101.07 Rh:45:102.91 Pd:46:106.42 Ag:47:107.87 Cd:48:112.41 In:49:114.82 Sn:50:118.71 "
    "Sb:51:121.76 Te:52:127.6 I:53:126.9 Cs:55:132.91 Ba:56:137.33 La:57:138.91 Ce:58:140.12 Pr:59:140.91 Nd:60:144.24 "
    "Sm:62:150.36 Eu:63:151.96 Gd:64:157.25 Tb:65:158.93 Dy:66:162.5 Ho:67:164.93 Er:68:167.26 Tm:69:168.93 Yb:70:173.05 "
    "Lu:71:174.97 Hf:72:178.49 Ta:73:180.95 W:74:183.84 Re:75:186.21 Os:76:190.23 Ir:77:192.22 Pt:78:195.08 Au:79:196.97 "
    "Hg:80:200.59 Tl:81:204.38 Pb:82:207.2 Bi:83:208.98 Th:90:232.04 U:92:238.03").split())}


def parse_formula(formula):
    """[("Al", 0.67), ("Sc", 0.33), ("N", 1), ...]"""
    text = formula.replace(" ", "").translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
    parts = re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", text)
    if not parts or "".join(a + b for a, b in parts) != text or any(a not in ELEMENTS or b == "." for a, b in parts):
        raise ValueError(formula)
    return [(a, float(b) if b else 1.0) for a, b in parts]


def electrons_per_mass(formula):
    """Z/A of 'Al0.67Sc0.33N'"""
    n = [(ELEMENTS[a], k) for a, k in parse_formula(formula)]
    return sum(z * k for (z, _), k in n) / sum(m * k for (_, m), k in n)


def electron_density(two_theta_c, lam):
    """e/Å³ from the critical angle, from δ = r_e λ² ρ_e / 2π"""
    return np.radians(two_theta_c / 2) ** 2 * np.pi / (R_E * lam ** 2)


def mass_density(rho_e, formula):
    """g/cm³ from e/Å³"""
    return rho_e / (0.602214076 * electrons_per_mass(formula))


def critical_angle(rho, formula, lam):
    return 2 * np.degrees(np.sqrt(rho * 0.602214076 * electrons_per_mass(formula) * R_E * lam ** 2 / np.pi))


# --------------------------------------------------------------------------
# Least squares and peak shapes
# --------------------------------------------------------------------------
def least_squares(fn, p, lo, hi, steps=60):
    """Levenberg-Marquardt within limits. fn(p) gives weighted residuals. Returns (p, standard errors)."""
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    p = np.clip(np.asarray(p, float), lo, hi)
    r = fn(p)
    cost, mu = r @ r, 1e-3

    def jacobian(p, r):
        J = np.empty((len(r), len(p)))
        for i in range(len(p)):
            h = max(abs(p[i]), 1e-3 * min(hi[i] - lo[i], 1e6), 1e-8) * 1e-6
            q = p.copy()
            if q[i] + h > hi[i]:
                h = -h
            q[i] += h
            J[:, i] = (fn(q) - r) / h
        return J
    J = jacobian(p, r)
    for _ in range(steps):
        A, g = J.T @ J, J.T @ r
        free = ~(((p <= lo) & (g > 0)) | ((p >= hi) & (g < 0)))         # parameters pushed against a limit wait
        if not free.any():
            break
        D = np.diag(A).copy()
        D[D == 0] = 1
        better = False
        for _ in range(12):
            step = np.zeros_like(p)
            try:
                step[free] = -np.linalg.solve(A[np.ix_(free, free)] + mu * np.diag(D[free]), g[free])
            except np.linalg.LinAlgError:
                mu *= 10
                continue
            q = np.clip(p + step, lo, hi)
            rq = fn(q)
            new = rq @ rq
            if np.isfinite(new) and new < cost:
                better, gain = True, cost - new
                p, r, cost, mu = q, rq, new, max(mu / 5, 1e-12)
                break
            mu *= 4
        if not better:
            break
        J = jacobian(p, r)
        if gain < 1e-10 * cost:
            break
    dof = max(1, len(r) - len(p))
    try:
        err = np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)), 0, None) * cost / dof)
    except np.linalg.LinAlgError:
        err = np.full(len(p), np.nan)
    err[(p <= lo) | (p >= hi)] = np.nan
    return p, err


def profile(x, x0, w, eta):
    """Pseudo-Voigt with height 1 and full width w at half maximum. eta: Lorentz part"""
    u = ((x - x0) / w) ** 2
    return eta / (1 + 4 * u) + (1 - eta) * np.exp(-4 * np.log(2) * np.minimum(u, 180))


def partner(x0, lam, lam2):
    """Position of the Kα2 peak"""
    s = np.sin(np.radians(x0 / 2)) * lam2 / lam
    return float(2 * np.degrees(np.arcsin(min(1, s))))


def noise_level(y):
    """Factor k in variance = k · y. 1 for plain counts, 1/time for counts per second."""
    d = (y[2:] - 2 * y[1:-1] + y[:-2]) ** 2 / 6
    m = (y[2:] + y[1:-1] + y[:-2]) / 3
    ok = m > 0
    if ok.sum() < 5:
        return 1.0
    k = float(np.median(d[ok] / m[ok]) / 0.455)
    k = k if k > 0 else float(np.mean(d[ok] / m[ok])) or 1e-6
    one = float(y[y > 0].min())                      # counts divided by a factor are multiples of the smallest value
    few = y[(y > 0) & (y < 6.5 * one)] / one
    if len(few) > 20 and np.median(np.abs(few - np.round(few))) < 0.02 and np.count_nonzero(few < 1.5) > 5:
        k = max(k, one)
    return k


def smooth(y, s):
    n = max(1, int(np.ceil(4 * s)))
    g = np.exp(-0.5 * (np.arange(-n, n + 1) / s) ** 2)
    g /= g.sum()
    return np.convolve(np.pad(y, n, mode="edge"), g, "valid")


def background(y, points):
    """SNIP background: peaks up to about this many points wide are clipped away."""
    v = np.log(np.log(np.sqrt(np.clip(y, 0, None) + 1) + 1) + 1)
    v = smooth(v, 2) if len(v) > 20 else v
    for p in range(max(2, int(points)), 0, -1):
        if 2 * p < len(v):
            w = v.copy()
            w[p:-p] = np.minimum(v[p:-p], (v[2 * p:] + v[:-2 * p]) / 2)
            v = w
    return (np.exp(np.exp(v) - 1) - 1) ** 2 - 1


# --------------------------------------------------------------------------
# XRD
# --------------------------------------------------------------------------
def smoothed(y, how):
    """The curve after smoothing. Narrow, strong peaks (a substrate) are left as they are: smoothing would only spoil them."""
    y, n = np.asarray(y, float), max(3, int(how.points)) | 1
    if not how.method or len(y) < n + 2:
        return y
    half = n // 2
    if how.method == "gauss":
        out = smooth(y, how.points / 2.3548)
    else:
        if how.method == "sg":                      # parabola through every window
            t = np.arange(-half, half + 1.0)
            k = np.linalg.pinv(np.vander(t, 3, increasing=True))[0]
        else:
            k = np.full(n, 1 / n)
        left, right = 2 * y[0] - y[half:0:-1], 2 * y[-1] - y[-2:-half - 2:-1]        # mirrored ends keep the slope
        out = np.convolve(np.r_[left, y, right], k[::-1], "valid")
        out = np.maximum(out, min(0.0, float(y.min())))
    noise = noise_level(y)
    far = np.abs(out - y) > 6 * np.sqrt(noise * np.maximum(np.maximum(y, out), noise))          # more than noise can explain
    if far.any():
        near = np.convolve(far, np.ones(2 * half + 1), "same") > 0
        part = smooth(near.astype(float), max(1.0, half / 3))
        out = np.where(near, y, out * (1 - part) + y * part)
    return out


def area_between(x, y, lo, hi):
    """(area, position of the highest point, center of gravity, height) above a straight line between two angles; None if too few points"""
    m = (x >= lo) & (x <= hi)
    if m.sum() < 5:
        return None
    u, v = x[m], y[m]
    e = max(1, len(u) // 20)
    net = v - np.interp(u, [u[:e].mean(), u[-e:].mean()], [v[:e].mean(), v[-e:].mean()])
    part = (net[1:] + net[:-1]) / 2 * np.diff(u)
    area = float(part.sum())
    j = int(np.argmax(net))
    return area, float(u[j]), float((part * (u[1:] + u[:-1]) / 2).sum() / area) if area > 0 else float("nan"), float(net[j])


def clear(y, k, j, half, side=3.0, lowest=0.0):
    """How clearly the counts around point j exceed those on both sides, in standard deviations (Poisson statistics).
    It also works for a handful of counts, where noise often looks like a small peak. lowest: the background is at least this high"""
    n = len(y)
    a, b = max(0, j - half), min(n, j + half + 1)
    if a == 0 or b == n:                                        # the scan starts or ends here: a slope, or half a peak
        return 0.0
    w = int(np.ceil(side * half)) + 3
    gap = half // 2 + 1
    around = [v for v in (y[max(0, a - gap - w):max(0, a - gap)], y[b + gap:b + gap + w]) if len(v) > 2]
    if not around:
        return 0.0
    m = sum(len(v) for v in around)
    level = float(np.mean([np.mean(v) for v in around]))        # on a slope the mean of both sides is right
    mu, got = max(max(level, lowest) * (b - a) / k, 0.3 * (b - a) / m), max(float(y[a:b].sum()) / k, 0.0)
    if got <= mu:
        return 0.0
    z = np.sqrt(2 * (got * np.log(got / mu) - got + mu))
    return float(z / np.sqrt(1 + (b - a) / m * min(1.0, 2 * mu / got)))         # the level is not known exactly either


def find_peaks(x, y, base, limit):
    """[(position, height, width), ...] of everything that stands out of the noise, strongest first"""
    step, n = float(np.median(np.diff(x))), len(x)
    k, net = noise_level(y), y - base
    floor = max(float(np.median(y)) * 0.02, float(y[y > 0].min()) if (y > 0).any() else 1)
    var = k * np.maximum(smooth(np.clip(y, 0, None), 2), floor)
    found = []
    for s in (1.0, 2.5, 6, 14, 32, 70):
        if s * 12 > n or s * step > 0.8:
            break
        ys = smooth(net, s)
        snr = ys / np.sqrt(smooth(var, s) / (2 * np.sqrt(np.pi) * s))
        i = np.flatnonzero((ys[1:-1] > ys[:-2]) & (ys[1:-1] >= ys[2:]) & (snr[1:-1] > limit)) + 1
        for j in i:
            noise = ys[j] / snr[j]
            left, right = j, j                       # down to the valley on both sides
            while left > 0 and ys[left - 1] <= ys[j]:
                left -= 1
            while right < n - 1 and ys[right + 1] <= ys[j]:
                right += 1
            valley = max(ys[left:j + 1].min(), ys[j:right + 1].min())
            if ys[j] - valley < max(limit * noise, 0.12 * (ys[j] + max(0, base[j]) * 0.05)):
                continue
            half = ys[j] / 2
            a, b = j, j
            while a > 0 and ys[a] > half:
                a -= 1
            while b < n - 1 and ys[b] > half:
                b += 1
            if clear(y, k, j, max(1, min(int(round((b - a) / 2)), int(3 * s) + 1))) < limit:
                continue
            wide = (b - a) * step
            true = np.sqrt(max(wide ** 2 - (2.355 * s * step) ** 2, (1.5 * step) ** 2))
            found.append((float(snr[j]), float(x[j]), float(max(ys[j] * wide / true, ys[j])), float(true)))
    out = []
    for q, x0, h, w in sorted(found, reverse=True):
        if all(abs(x0 - p[0]) > 0.6 * max(w, p[2]) for p in out):
            out.append((x0, h, w))
    return out


def shape_limits(shape):
    return {"g": (0, 0), "l": (1, 1)}.get(shape, (0, 1))


def fit_group(x, y, starts, shape, k, lam=None, lam2=None, level=False):
    """Fit neighboring peaks and a straight background together. Returns (peaks, function for the curve).
    level: constant background and equal weight for every point, the usual fit of a rocking curve"""
    e0, e1 = shape_limits(shape)
    step = float(np.median(np.diff(x)))
    xm, span = x.mean(), x[-1] - x[0]
    edge = max(1, len(x) // 20)
    b = float(np.median(np.r_[y[:edge], y[-edge:]]))
    p, lo, hi = [max(b, 0), 0.0], [-np.inf, -np.inf], [np.inf, np.inf]
    top = max(float(y.max()), 1e-12)
    lo[0], hi[0], lo[1], hi[1] = -top, 2 * top, -4 * top / span, 4 * top / span
    for x0, h, w in starts:
        p += [min(h, top), x0, w, min(max(0.5, e0), e1)]
        lo += [0, max(x[0], x0 - max(w, 3 * step)), 0.7 * step, e0]
        hi += [5 * top, min(x[-1], x0 + max(w, 3 * step)), min(span, 6 * w + 5 * step), e1]
    sigma = np.sqrt(k * np.maximum(smooth(np.clip(y, 0, None), 1), max(top * 1e-6, float(np.median(np.clip(y, 0, None))) * 0.1, 1e-12)))
    sigma = np.hypot(sigma, 0.01 * np.clip(y, 0, None) + 0.005 * top)     # a real peak never has exactly this shape

    if level:
        sigma = 0.01 * top
        lo[1], hi[1] = -1e-12 * top / span, 1e-12 * top / span

    def curve(p, x):
        out = p[0] + p[1] * (x - xm)
        for i in range(2, len(p), 4):
            h, x0, w, eta = p[i:i + 4]
            out = out + h * profile(x, x0, w, eta)
            if lam2:
                out = out + 0.5 * h * profile(x, partner(x0, lam, lam2), w, eta)
        return out
    p, err = least_squares(lambda p: (curve(p, x) - y) / sigma, p, lo, hi)
    peaks = []
    for i in range(2, len(p), 4):
        h, x0, w, eta = (float(v) for v in p[i:i + 4])
        area = h * w * (eta * np.pi / 2 + (1 - eta) * np.sqrt(np.pi / np.log(2)) / 2)
        peaks.append(Peak(x0, h, w, float(area), eta, float(err[i + 1]), float(err[i + 2])))
        peaks[-1].bad = not h > 2 * (err[i] if np.isfinite(err[i]) else 0) or w >= hi[i + 2] * 0.999
    return peaks, lambda x: curve(p, x)


def fit_peaks(x, y, starts, shape, k, lam=None, lam2=None):
    """Fit every peak; peaks that overlap are fitted together."""
    peaks, curves = [], []
    todo = sorted(starts)
    groups = []
    for s in todo:
        if groups and s[0] - groups[-1][-1][0] < 2.0 * (s[2] + groups[-1][-1][2]) and len(groups[-1]) < 6:
            groups[-1].append(s)
        else:
            groups.append([s])
    step = float(np.median(np.diff(x)))
    for i, g in enumerate(groups):
        reach = [max(4 * w, 6 * step) for _, _, w in g]
        a, b = min(p[0] - r for p, r in zip(g, reach)), max(p[0] + r for p, r in zip(g, reach))
        if lam2:
            b += partner(g[-1][0], lam, lam2) - g[-1][0]
        if i:                                   # not into the neighbor
            a = max(a, (groups[i - 1][-1][0] + g[0][0]) / 2)
        if i < len(groups) - 1:
            b = min(b, (g[-1][0] + groups[i + 1][0][0]) / 2)
        m = (x >= a) & (x <= b)
        if m.sum() < 4 * len(g) + 3:
            continue
        found, curve = fit_group(x[m], y[m], g, shape, k, lam, lam2)
        while any(p.bad for p in found) and len(g) > 1:              # leave out the least clear one and try again
            def strength(p):
                return p[1] * np.sqrt(p[2])
            bad = [min(g, key=lambda s: abs(s[0] - p.x)) for p in found if p.bad]
            g = [s for s in g if s is not min(bad, key=strength)]
            found, curve = fit_group(x[m], y[m], g, shape, k, lam, lam2)
        if found[0].bad and g[0][2] > 2.5:                            # a hump of the background
            continue
        if found[0].bad:                                             # a real peak that has no simple shape
            x0, h, w = g[0]
            x0 = float(np.clip(x0, x[m][0], x[m][-1]))
            peaks.append(Peak(x0, h, w, float(1.06 * h * w), 0.0, read_off=True))
            continue
        peaks += [p for p in found if x[m][0] + step < p.x < x[m][-1] - step]
        fine = np.linspace(x[m][0], x[m][-1], max(300, int(m.sum())))
        curves.append((fine, curve(fine)))
    return peaks, curves


def shoulders(x, y, peaks, fits, k, limit):
    """Broad peaks that hide in the side of a stronger one: they have no maximum of their own"""
    step = float(np.median(np.diff(x)))
    out = []
    for a, b in fits:
        own = [p for p in peaks if a[0] <= p.x <= a[-1] and not p.read_off]
        if not own:
            continue
        p = max(own, key=lambda p: p.height)
        if p.fwhm < 8 * step or p.fwhm < 0.12:                          # substrate peaks: their feet are no peaks
            continue
        near = np.abs(x - p.x) < 7 * p.fwhm
        model = sum(q.height * profile(x, q.x, q.fwhm, min(q.eta, 0.6)) for q in own)
        level = float(np.percentile(y[near], 10))
        rest = smooth(y - model - level, max(2.0, 0.25 * p.fwhm / step))
        rest[~near] = -np.inf
        for q in own:
            rest[np.abs(x - q.x) < 0.9 * q.fwhm] = -np.inf
        j = int(np.argmax(rest))
        if not 0.05 * p.height < rest[j] < p.height:
            continue
        u, v = j, j
        while u > 0 and rest[u] > rest[j] / 2:
            u -= 1
        while v < len(x) - 1 and rest[v] > rest[j] / 2:
            v += 1
        noise = np.sqrt(k * max(float(np.mean(y[u:v + 1])), 1e-9) / max(v - u, 1))
        if rest[j] > 2 * limit * noise and (v - u) * step > 0.5 * p.fwhm:
            out.append((float(x[j]), float(rest[j]), max(float((v - u) * step), p.fwhm)))
    return out


def process_xrd(scan, x, y, unit, lam, opt, add=(), hide=(), raw=None):
    r = Result("XRD", "2T", x, y, unit, lam)
    step = float(np.median(np.diff(x)))
    base = np.minimum(background(y, 1.5 / step), np.maximum(y, 0) + 1e9)
    raw = y if raw is None else raw              # peaks are always searched in the measured points: smoothed noise looks like peaks
    raw_base = np.minimum(background(raw, 1.5 / step), np.maximum(raw, 0) + 1e9)
    k = noise_level(raw)
    if opt.align:
        m = np.abs(x - opt.align) < 0.8
        if m.sum() > 10:
            net = (raw - raw_base) * m
            i = int(np.argmax(net))
            near = np.abs(x - x[i]) < 0.8
            found = [p for p in find_peaks(x[near], raw[near], raw_base[near], 5) if abs(p[0] - x[i]) < 0.1 + p[2]] if net[i] > 0 else []
            if found:
                fitted, _ = fit_peaks(x[near], y[near], found[:1], opt.shape, k)
                if fitted:
                    shift = opt.align - fitted[0].x
                    x = r.x = x + shift
                    r.params["shift"] = shift
                    r.notes.append(f"Moved by {shift:+.4f}° so that the peak near {opt.align:g}° sits exactly there.")
        if "shift" not in r.params:
            r.notes.append(f"No peak within 0.8° of {opt.align:g}°, so this scan was not moved.")
    starts = find_peaks(x, raw, raw_base, opt.limit)[:40]
    for v in add:                                # chosen by hand
        i = int(np.argmin(np.abs(x - v)))
        if all(abs(v - p[0]) > 0.5 * p[2] for p in starts):
            a = slice(max(0, i - 3), i + 4)
            starts.append((float(v), float(max(y[a].mean() - base[i], y.max() * 1e-6)), max(8 * step, 0.1)))
    starts = [p for p in starts if all(abs(v - p[0]) > max(0.6 * p[2], 2 * step) for v in hide)]
    lam2 = (scan.lam2 or lam * 1.00248) if opt.ka2 else None
    r.peaks, r.fits = fit_peaks(x, y, starts, opt.shape, k, lam, lam2)
    more = [s for s in shoulders(x, raw, r.peaks, r.fits, k, opt.limit) if all(abs(v - s[0]) > 0.6 * s[2] for v in hide)]
    if more:
        peaks, fits = fit_peaks(x, y, starts + more, opt.shape, k, lam, lam2)
        kept = all(any(abs(p.x - q.x) < 0.5 * q.fwhm for p in peaks if not p.read_off) for q in r.peaks if not q.read_off)
        real = [p for s in more for p in peaks if abs(p.x - s[0]) < 0.7 * s[2] and p.fwhm < 4 * s[2] and p.height > 0.03 * max(
            (q.height for q in r.peaks if abs(q.x - p.x) < 7 * q.fwhm + p.fwhm), default=0)] if kept else []
        if len(real) >= len(more):
            r.peaks, r.fits = peaks, fits
    r.peaks.sort(key=lambda p: p.x)
    for p in r.peaks:
        p.d = d_of(p.x, lam)
        wide = np.sqrt(max(p.fwhm ** 2 - opt.instrument ** 2, 0))
        p.size = 0.9 * lam / 10 / (np.radians(wide) * np.cos(np.radians(p.x / 2))) if wide > 0.05 * p.fwhm else float("nan")
        if p.size > 300:                         # far beyond what the Scherrer equation can tell, for example a substrate
            p.size = float("nan")
    for i, (text, d, off) in match_lines(r.peaks, opt.refs, lam, opt.ref_near).items():
        r.peaks[i].ref = f"{text} ({off:+.2f}°)"
        r.lines.append((text, d))
    off = [f"{p.x:.2f}°" for p in r.peaks if p.read_off]
    if off:
        r.notes.append(f"No good fit for the peak at {', '.join(off)}: position and width are read off the curve.")
    if opt.background:
        r.y = y - base
        r.fits = [(a, b - np.interp(a, x, base)) for a, b in r.fits]
    r.params["base"] = base
    if not r.peaks:
        r.notes.append("No peaks above the noise. Choose a higher peak sensitivity, or double-click a peak in the plot.")
    return r


# --------------------------------------------------------------------------
# XRR
# --------------------------------------------------------------------------
def from_minima(s, level, guess, k, y, few=False):
    """Thickness in nm from the spacing of the fringe minima, if they are as regular as those of a single film.
    guess: nm, from the spectrum. Returns (thickness, positions of the minima) or None."""
    period = 2 * np.pi / (guess * 10)
    grid = np.linspace(s[0], s[-1], max(200, int((s[-1] - s[0]) / period * 60)))
    if few:                                      # broad fringes: average the counts, not their logarithm
        v = np.log10(np.maximum(smooth(np.interp(grid, s, 10 ** level), 4), 1e-30))
    else:
        v = smooth(np.interp(grid, s, level), 5)
    rough = np.interp(grid, s, np.sqrt(k / np.maximum(y, k)) / 2.3) * 0.5
    half = 18                                    # points: a minimum must be the lowest within ±0.3 periods
    deep = 0.3 if few else 0.03
    found = [j for j in range(half // 2, len(v) - half // 2)
             if v[j] == v[max(0, j - half):j + half + 1].min()
             and min(v[max(0, j - 30):j + 1].max(), v[j:j + 31].max()) - v[j] > max(deep, 0 if few else 3 * rough[j])]
    if len(found) < 2:
        return None
    pos = grid[found]
    gaps = np.diff(pos)
    n = np.concatenate([[0], np.cumsum(np.maximum(1, np.round(gaps / np.median(gaps))))])
    slope, start = np.polyfit(n, pos, 1)
    spread = np.std(pos - start - slope * n)
    d = 2 * np.pi / slope / 10
    if abs(d / guess - 1) > (0.35 if len(pos) < 4 else 0.12) or spread > 0.05 * slope or n[-1] > len(pos) + 1:
        return None
    return float(d), pos


def process_xrr(scan, x, y, unit, lam, opt):
    r = Result("XRR", "2T", x, y, unit, lam)
    nan = float("nan")
    r.params = dict(tc=nan, rho_e=nan, res=nan, t1=nan, t2=nan, t3=nan)
    k = noise_level(y)
    start = f"The scan starts at 2θ = {x[0]:.2f}°"
    advice = "Start the next one at 0.2 to 0.3°: the critical angle, and with it the density, needs the flat part before the fall."
    ys = smooth(np.clip(y, 0, None), 1)
    top = int(np.argmax(np.where(x < 5, ys, 0)))
    above = np.flatnonzero((ys >= ys[top] / 2) & (x < 5))          # the last point above half: a dip in the plateau does not count
    i = int(above[-1]) + 1 if len(above) else 0
    if not 0 < i < len(x) - 1 or x[top] <= 0:
        r.notes.append("The critical angle does not show: the intensity never falls to half of its maximum.")
        if x[0] > 0.3:
            r.notes.append(f"{start}. {advice}")
        return r
    height = ys[top]
    if q_of(x[i], lam) ** 2 / (16 * np.pi * R_E) < 0.42:
        # This early, a solid film still reflects totally: the direct beam passes the sample. Look for a second plateau.
        s = smooth(np.clip(y, 0, None), 0.02 / (x[1] - x[0]))
        dip = i
        while dip < len(x) - 1 and s[dip + 1] <= s[dip]:
            dip += 1
        part = (x > x[dip]) & (x < 1.6)
        if part.any():
            j = int(np.argmax(np.where(part, s, 0)))
            after = np.flatnonzero((s >= s[j] / 2) & part)
            if s[j] > 1.08 * s[dip] and s[j] > 0.005 * s[top] and x[j] > x[dip] + 0.05 and after[-1] + 1 < len(x):
                r.notes.append(f"The step at {x[i]:.2f}° comes too early for a solid film (direct beam?). The critical angle is taken from the next step.")
                i, height, ys = int(after[-1]) + 1, s[j], s
    tc = float(np.interp(height / 2, [ys[i], ys[i - 1]], [x[i], x[i - 1]]))
    r.params["tc"] = tc
    if x[0] > 0.3 and x[0] > 0.6 * tc:
        r.notes.append(f"{start}, too close to the critical angle. {advice}")
    r.params["rho_e"] = float(electron_density(tc, lam))
    # part of the curve with fringes: from above the critical angle down to the background
    tail = float(np.mean(np.clip(y[-max(5, len(y) // 20):], 0, None)))
    deep = tail < ys[top] * 1e-3
    broad = smooth(np.clip(y, 0, None), max(1.0, len(y) / 150))
    limit = max(2.5 * tail, 1.5 * k)
    low = np.flatnonzero(broad[i:] < limit) if deep else []
    end = float(x[i + low[0]]) if len(low) else float(x[-1])
    high = np.flatnonzero(broad > limit)
    last = float(x[high[-1]]) if deep and len(high) else float(x[-1])          # behind a deep minimum the curve can come back
    a, b = opt.r_min or 1.15 * tc, opt.r_max or end
    a0 = a
    m = (x >= a) & (x <= b) & (y > 0)
    if m.sum() < 25 or b - a < 0.3:
        r.notes.append("Too few points above the critical angle for a thickness.")
        return r
    q = q_of(x[m], lam)
    qc = float(q_of(tc, lam))
    inside = q ** 2 - qc ** 2
    keep = inside > 0
    q, s = q[keep], np.sqrt(inside[keep])                 # wave vector inside the film
    yy = y[m][keep]
    even = max(1, int(0.004 / (x[1] - x[0]))) if len(x) > 1 else 1
    yy = np.maximum(smooth(yy, even), yy.min())
    level = np.log10(yy * q ** 4)
    weight = yy / (yy + 25 * k / even)                    # noisy points count less
    u = 2 * (s - s[0]) / (s[-1] - s[0]) - 1
    T = np.polynomial.legendre.legvander(u, 4)
    rest = level.copy()
    w = weight.copy()
    for _ in range(3):
        c, *_ = np.linalg.lstsq(T * w[:, None], level * w, rcond=None)
        rest = level - T @ c
        spread = 1.4826 * np.median(np.abs(rest)) or 1
        w = weight / (1 + (rest / (4 * spread)) ** 2)
    r.params["fringes"] = x[m][keep], rest.copy()              # log₁₀ of I·q⁴ without the slow fall: only the fringes
    span = s[-1] - s[0]
    ds = float(np.max(np.diff(s)[len(s) // 4:])) if len(s) > 8 else span
    win = 0.5 * (1 + np.cos(np.pi * u)) * weight * np.gradient(s)         # Hann window; even steps in 2θ are not even in s
    res = 2 * np.pi / span / 10                                           # nm
    longest = min(np.pi / ds / 10, 1000)
    shortest = 1.6 * res
    if longest < 2 * shortest:
        r.notes.append("The scan is too short or too coarse for a thickness.")
        return r
    t = np.arange(shortest, longest, res / 12)
    rest = rest - np.sum(rest * win) / np.sum(win)
    P = np.empty(len(t))
    for j in range(0, len(t), 500):                                       # in blocks, to save memory
        P[j:j + 500] = np.abs(np.exp(10j * np.outer(t[j:j + 500], s)) @ (rest * win))
    if not P.max() > 0:
        return r
    typical = float(np.median(P))
    r.fft = (t, P / P.max())
    r.params["res"] = res
    good = []
    for j in np.argsort(P)[::-1]:
        if P[j] < max(5 * typical, 0.12 * P.max()) or len(good) == 6:
            break
        if 0 < j < len(P) - 1 and P[j] >= P[j - 1] and P[j] >= P[j + 1] and all(abs(t[j] - g) > 1.7 * res for g in good):
            a, b, c = P[j - 1:j + 2]
            good.append(float(t[j] + (a - c) / (2 * (a - 2 * b + c)) * (t[1] - t[0]) if a - 2 * b + c else t[j]))
    good = good[:1] + [g for g in good[1:] if g > 3 * res]
    if good:
        exact = None
        for f in (1, 0.85, 0.72, 0.6) if good[0] < 6 * res else (1,):          # few fringes: the spectrum is only a rough guide
            exact = exact or from_minima(s, level, good[0] * f, k / even, yy)
        if exact and len(exact[1]) == 2 and len(good) > 1:
            exact = None
        if not exact and good[0] < 3 * res:
            good = good[1:]                                                     # not even two fringes: could be the slope of the curve
        if exact:
            r.minima = exact[1]
            good = [exact[0]] + [g for g in good[1:] if abs(g - exact[0]) > 1.7 * res]
            if len(exact[1]) > 4:                    # deep fringes are not sine waves: their spectrum has overtones at 2 and 3 times the thickness
                good = good[:1] + [g for g in good[1:] if min(abs(g / good[0] - n) for n in (2, 3)) > 0.03]
            r.notes.append(f"Thickness 1 is from {len(exact[1])} regularly spaced fringe minima.")
    if not good and opt.r_max == 0:                         # two or three broad fringes of a very thin film
        n = (x >= a0) & (x <= last)
        q = q_of(x[n], lam)
        n2 = q > qc
        s2 = np.sqrt(q[n2] ** 2 - qc ** 2)
        y2 = np.maximum(y[n][n2], 0)
        if n2.sum() > 25:
            step = 2 * np.pi / (s2[-1] - s2[0]) / 10
            for f in (1.3, 1.7, 2.2, 2.8, 3.5, 4.5):
                exact = from_minima(s2, np.log10(np.maximum(y2 * q[n2] ** 4, 1e-30)), step * f, k, y2, few=True)
                if exact:
                    good, r.minima = [exact[0]], exact[1]
                    r.notes.append(f"Only {len(exact[1])} fringe minima, so the thickness is approximate.")
                    break
    r.thickness = good[:3]
    r.params["range"] = (float(x[m][keep][0]), float(x[m][keep][-1]))
    for j, v in enumerate(r.thickness, 1):
        r.params[f"t{j}"] = v
    if not good:
        r.notes.append("No clear thickness fringes.")
    elif len(good) > 1:
        r.notes.append("Several fringe periods. In a stack, some of them belong to sums of neighboring layers, not to single layers.")
    return r


# --------------------------------------------------------------------------
# Everything for one scan
# --------------------------------------------------------------------------
def process(scan, kind=None, lam=None, opt=None, add=(), hide=(), setup=None):
    """Everything XView calculates for one scan. lam in Å. setup: fixed values and limits of a rocking curve fit"""
    opt, kind = opt or Options(), kind or scan.kind
    lam = lam or scan.lam or CU_KA1
    x, y, unit = np.array(scan.x, float), np.array(scan.y, float), scan.unit
    if opt.cps and unit == "counts" and scan.time is not None:
        y, unit = y / scan.time, "cps"
    how, raw = opt.smooth.get(kind) or Smoothing(), y
    soft = smoothed(y, how) if how.method else None
    if soft is not None and how.fit:
        y = soft
    if kind == "RC":
        from xv_rocking import process_rc
        r = process_rc(scan, x, y, unit, lam, opt, setup, raw)
    elif kind == "PHI":
        from xv_phi import process_phi
        r = process_phi(scan, x, y, unit, lam, opt, raw)
    elif kind == "XRR":
        r = process_xrr(scan, x, y, unit, lam, opt)
    else:
        r = process_xrd(scan, x, y, unit, lam, opt, add, hide, raw)
    if soft is not None:
        base = r.params.get("base", 0) if opt.background and kind == "XRD" else 0
        r.y, r.smooth = raw - base, soft - base
        if how.fit:
            r.notes.append("Calculated from smoothed data: the widths can be larger than the real ones.")
    r.notes = [*scan.notes, *r.notes]
    if opt.cps and scan.unit == "counts" and scan.time is None:
        r.notes.append("The file does not give the time per point, so the counts are shown.")
    if raw.max() > 20 and np.count_nonzero(raw == raw.max()) > 5 and raw.max() > 50 * max(np.median(raw), 1e-9):
        r.notes.append("The highest value repeats, so the detector may have been saturated.")
    return r


# --------------------------------------------------------------------------
# Results tables
# --------------------------------------------------------------------------
def table_columns(kind):
    return {"XRD": PEAK_COLUMNS, "XRR": XRR_COLUMNS, "RC": RC_COLUMNS, "PHI": PHI_COLUMNS}[kind]


def table_rows(result):
    """Values in the order of table_columns: one row per peak for XRD and phi scans, one row for the others"""
    if result.kind == "XRD":
        return [[getattr(p, k) for k, *_ in PEAK_COLUMNS] for p in result.peaks]
    if result.kind == "PHI":
        return result.params["rows"]
    if result.kind == "RC" and len(result.peaks) == 2:
        nan = float("nan")
        return [[result.params["func"], p.x, p.fwhm, p.fwhm * 3600, nan, p.height, 100 * p.eta, result.params["r2"], nan, nan] for p in result.peaks]
    return [[result.params[k] for k, *_ in table_columns(result.kind)]]


def save_table(kind, items, path):
    """items: [(name, scan, result), ...] of one kind"""
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        cols = table_columns(kind)
        angle = {"XRD": "2θ", "RC": "Center", "PHI": "φ"}.get(kind)
        w.writerow(["Measurement"] + [a.replace("\n", " ") + (f" ({u})" if u else "") for _, a, u in cols]
                   + ([f"{angle} error (°)", "FWHM error (°)"] if angle else []) + ["Wavelength (Å)", "File", "Notes"])
        for name, s, r in items:
            rows = table_rows(r)
            for i, row in enumerate(rows):
                more = [] if not angle else [r.peaks[i].x_err, r.peaks[i].fwhm_err] if i < len(r.peaks) else ["", ""]
                w.writerow([name] + ["" if isinstance(v, float) and v != v else f"{v:.7g}" if isinstance(v, float) else v for v in row + more]
                           + [f"{r.lam:.6g}", s.path.name, " ".join(r.notes)])
