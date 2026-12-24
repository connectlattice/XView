# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Rocking curves: peak functions, fits with fixed values and limits, comparison of functions. No interface code."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from xv_core import Peak, Result, least_squares, noise_level, profile, smooth

LN2 = np.log(2)


# --------------------------------------------------------------------------
# Peak functions: height 1 at x0, full width w at half maximum
# --------------------------------------------------------------------------
def _weideman(n=32):
    """Coefficients of Weideman's rational approximation of the Faddeeva function"""
    m = 2 * n
    k = np.arange(-m + 1, m)
    size = np.sqrt(n / np.sqrt(2))
    t = size * np.tan(k * np.pi / m / 2)
    f = np.r_[0, np.exp(-t ** 2) * (size ** 2 + t ** 2)]
    return size, np.real(np.fft.fft(np.fft.fftshift(f)))[1:n + 1][::-1] / (2 * m)


_SIZE, _COEF = _weideman()


def faddeeva(z):
    s = (_SIZE + 1j * z) / (_SIZE - 1j * z)
    return 2 * np.polyval(_COEF, s) / (_SIZE - 1j * z) ** 2 + 1 / np.sqrt(np.pi) / (_SIZE - 1j * z)


def voigt(x, x0, w, part):
    """Gauss and Lorentz curve convolved. part: Lorentz width / (Lorentz width + Gauss width), 0…1"""
    fl, fg = part, max(1 - part, 1e-4)
    k = w / (0.5346 * fl + np.sqrt(0.2166 * fl ** 2 + fg ** 2))           # Olivero and Longbothum
    s = fg * k / np.sqrt(LN2) / 2
    g = fl * k / 2 / s
    return np.real(faddeeva((x - x0) / s + 1j * g)) / np.real(faddeeva(1j * g))


def pearson7(x, x0, w, m):
    return (1 + 4 * (2 ** (1 / m) - 1) * ((x - x0) / w) ** 2) ** -m


def split(x, x0, w, eta, skew):
    """Pseudo-Voigt with different widths on both sides. skew > 0: wider on the left"""
    return np.where(x < x0, profile(x, x0, w * (1 + skew), eta), profile(x, x0, w * (1 - skew), eta))


# key: (name, function, further values: (name, start, lowest, highest))
FUNCTIONS = {
    "g": ("Gauss", lambda x, x0, w: profile(x, x0, w, 0.0), ()),
    "l": ("Lorentz", lambda x, x0, w: profile(x, x0, w, 1.0), ()),
    "pv": ("Pseudo-Voigt", profile, (("Lorentz part", 0.5, 0.0, 1.0),)),
    "v": ("Voigt", voigt, (("Lorentz share of the width", 0.4, 0.0, 1.0),)),
    "p7": ("Pearson VII", pearson7, (("Exponent m", 3.0, 0.6, 60.0),)),
    "split": ("Asymmetric pseudo-Voigt", split, (("Lorentz part", 0.5, 0.0, 1.0), ("Asymmetry", 0.0, -0.8, 0.8))),
}


def names(shape, peaks, slope):
    """[(name, unit), ...] of all values of a fit, in order"""
    out = [("Background", "")] + ([("Slope", "1/°")] if slope else [])
    for i in range(1, peaks + 1):
        tail = f" {i}" if peaks > 1 else ""
        out += [(f"Height{tail}", ""), (f"Center{tail}", "°"), (f"FWHM{tail}", "°")] + [(n + tail, "") for n, *_ in FUNCTIONS[shape][2]]
    return out


@dataclass
class Setup:
    """What the user fixed or limited, for one measurement. It is used only with the same function."""
    shape: str = ""
    peaks: int = 1
    slope: bool = False
    values: dict = field(default_factory=dict)          # {name: (fitted?, value, lowest, highest)}


@dataclass
class Fit:
    shape: str
    peaks: int
    slope: bool
    p: np.ndarray
    err: np.ndarray
    lo: np.ndarray
    hi: np.ndarray
    free: np.ndarray
    x: np.ndarray
    y: np.ndarray

    def parts(self, p=None):
        """[(height, center, FWHM, further values), ...]"""
        p, k = self.p if p is None else p, 3 + len(FUNCTIONS[self.shape][2])
        first = 1 + self.slope
        return [(p[i], p[i + 1], p[i + 2], tuple(p[i + 3:i + k])) for i in range(first, first + k * self.peaks, k)]

    def level(self, x, p=None):
        p = self.p if p is None else p
        return p[0] + (p[1] * (x - (self.x[0] + self.x[-1]) / 2) if self.slope else 0 * x)

    def curve(self, x, p=None):
        fn = FUNCTIONS[self.shape][1]
        return self.level(x, p) + sum(h * fn(x, c, w, *e) for h, c, w, e in self.parts(p))

    @property
    def rest(self):
        return self.y - self.curve(self.x)

    @property
    def r2(self):
        return 1 - float(self.rest @ self.rest) / (float(np.sum((self.y - self.y.mean()) ** 2)) or 1.0)

    @property
    def adjusted(self):
        n, k = len(self.y), int(self.free.sum())
        return 1 - (1 - self.r2) * (n - 1) / max(n - k, 1)

    @property
    def bic(self):
        """Bayesian information criterion for equal weights. Smaller is better; further values must earn their place."""
        n, k = len(self.y), int(self.free.sum())
        return n * float(np.log(max(float(self.rest @ self.rest) / n, 1e-300))) + k * float(np.log(n))

    def result(self):
        """Peaks as xv_core.Peak"""
        out, j = [], 1 + self.slope
        k = 3 + len(FUNCTIONS[self.shape][2])
        for h, c, w, e in self.parts():
            u = np.linspace(-40, 40, 8001)
            area = float(h * w * np.sum(FUNCTIONS[self.shape][1](u, 0.0, 1.0, *e)) * (u[1] - u[0]))
            eta = {"g": 0.0, "l": 1.0, "p7": float("nan")}.get(self.shape, float(e[0]) if e else 0.0)
            out.append(Peak(float(c), float(h), float(w), area, eta, float(self.err[j + 1]), float(self.err[j + 2]), extra=tuple(map(float, e))))
            j += k
        return out


def fit(x, y, shape, starts, slope=False, setup=None):
    """starts: [(height, center, FWHM), ...]. Least squares; all points count the same."""
    step, span, top = float(np.median(np.diff(x))), float(x[-1] - x[0]), max(float(y.max()), 1e-12)
    edge = max(1, len(x) // 20)
    low = float(np.median(np.r_[y[:edge], y[-edge:]]))
    p, lo, hi = [max(low, 0)], [-top], [2 * top]
    if slope:
        p, lo, hi = p + [0.0], lo + [-4 * top / span], hi + [4 * top / span]
    more = FUNCTIONS[shape][2]
    for h, c, w in starts:
        p += [min(max(h, 0), 5 * top), c, w] + [e[1] for e in more]
        lo += [0, max(x[0], c - max(w, 3 * step)), 0.7 * step] + [e[2] for e in more]
        hi += [5 * top, min(x[-1], c + max(w, 3 * step)), min(span, 6 * w + 5 * step)] + [e[3] for e in more]
    p, lo, hi, free = np.array(p, float), np.array(lo, float), np.array(hi, float), np.ones(len(p), bool)
    if setup and (setup.shape, setup.peaks, setup.slope) == (shape, len(starts), slope):
        for i, (n, _) in enumerate(names(shape, len(starts), slope)):
            if n in setup.values:
                on, v, a, b = setup.values[n]
                free[i] = on
                if a is not None and b is not None and a < b:
                    lo[i], hi[i] = a, b
                if v is not None and not on:
                    p[i], lo[i], hi[i] = v, min(lo[i], v), max(hi[i], v)
    p = np.clip(p, lo, hi)
    out = Fit(shape, len(starts), slope, p, np.full(len(p), np.nan), lo, hi, free, x, y)
    if free.any():
        def full(q):
            v = p.copy()
            v[free] = q
            return v
        q, err = least_squares(lambda q: (out.curve(x, full(q)) - y) / (0.01 * top), p[free], lo[free], hi[free], 80)
        out.p = full(q)
        out.err[free] = err
    return out


def best(x, y, shape, first, slope=False, setup=None):
    """One peak, from several starting widths"""
    h, c, w = first
    return min((fit(x, y, shape, [(h, c, k * w)], slope, setup) for k in (1.0, 0.3)), key=lambda f: -f.r2)


def compare(x, y, starts, slope=False):
    """Every function fitted to the same data, the most suitable one (smallest BIC) first"""
    first = {"g": 1.0, "l": 0.8}
    fits = []
    for shape in FUNCTIONS:
        tries = [fit(x, y, shape, [(h, c, w * k) for h, c, w in starts], slope) for k in {first.get(shape, 1.0), 0.6}]
        fits.append(max(tries, key=lambda f: f.r2))
    return sorted(fits, key=lambda f: f.bic)


# --------------------------------------------------------------------------
# Everything for one rocking curve
# --------------------------------------------------------------------------
def process_rc(scan, x, y, unit, lam, opt, setup=None, raw=None):
    r = Result("RC", scan.axis if scan.axis in ("PHI", "CHI") else "OM", x, y, unit, lam)
    nan = float("nan")
    r.params = dict(func=FUNCTIONS[opt.rc_shape][0], center=nan, fwhm=nan, arcsec=nan, direct=nan, height=nan, eta=nan, r2=nan, gauss=nan, gauss_r2=nan)
    n, k, step = len(x), noise_level(y if raw is None else raw), float(np.median(np.diff(x)))
    s = 1.0
    for s in (0.28, 1.0, 2.0, 4.0, 8.0, 16.0):               # smooth only as much as the noise needs. 0.28 = not at all
        ys = smooth(y, min(s, n / 12)) if s > 0.5 else y
        if ys.max() - ys.min() > 25 * np.sqrt(k * max(ys.max(), 1e-12) / (3.54 * s)):
            break
    edge = max(2, n // 25)
    left, right = float(np.median(y[:edge])), float(np.median(y[-edge:]))
    base = np.interp(x, [x[0], x[-1]], [left, right])
    net = ys - base
    s = max(s, np.count_nonzero(net > net.max() / 2) / 15)   # a wide peak bears more smoothing without getting wider
    if s > 0.5:
        ys = smooth(y, min(s, n / 12))
        net = ys - base
    i = int(np.argmax(net))
    height = float(net[i])
    if height <= 6 * np.sqrt(k * max(float(np.median(y)), 1e-12) / (3.54 * s)) or i < 2 or i > n - 3:
        r.notes.append("No peak found in this rocking curve.")
        return r

    def crossing(way):
        j = i
        while 0 < j < n - 1 and net[j] > height / 2:
            j += way
        if net[j] > height / 2:
            return nan
        return float(np.interp(height / 2, [net[j], net[j - way]], [x[j], x[j - way]]))
    a, b = crossing(-1), crossing(1)
    wide = b - a if a == a and b == b else 0.5 * (x[-1] - x[0])
    r.params["direct"] = b - a
    fine = np.linspace(x[0], x[-1], max(3000, n))
    bell = fit(x, y, "g", [(height, float(x[i]), max(wide, 2 * step))], opt.rc_slope)
    (gh, gc, gw, _), = bell.parts()
    r.params.update(gauss=gw, gauss_r2=bell.r2)
    r.gauss = fine, bell.curve(fine)
    done = best(x, y, opt.rc_shape, (gh, gc, gw), opt.rc_slope, setup)
    if opt.rc_peaks == 2:
        found = None
        given = setup and (setup.shape, setup.peaks, setup.slope) == (opt.rc_shape, 2, opt.rc_slope) and setup.values
        for part in (0.08, 0.25):                            # the second peak starts where the first one misses most
            rest = smooth(bell.rest, max(0.6, part * gw / step / 5))
            j = int(np.argmax(rest))
            two = fit(x, y, opt.rc_shape, [(gh * 0.8, gc, gw * 1.1), (float(max(rest[j], 0.05 * height)), float(x[j]), max(part * gw, 2 * step))],
                      opt.rc_slope, setup)
            peaks = two.result()
            clear = all(q.height * np.sqrt(max(q.fwhm / step, 1)) > 5 * np.sqrt(k * max(float(np.interp(q.x, x, ys)), 1e-12)) for q in peaks)
            sure = all(q.height > 0 and q.fwhm < 0.999 * (x[-1] - x[0]) for q in peaks)
            if (clear and sure or given) and (found is None or two.r2 > found.r2):
                found = two
        if found is not None and (found.r2 > done.r2 or given):
            done = found
        else:
            r.notes.append("No second peak was found in this rocking curve.")
    r.params["fit"], r.params["r2"] = done, done.r2
    r.fits = [(fine, done.curve(fine))]
    peaks = done.result()
    if done.peaks == 2:
        fn = FUNCTIONS[done.shape][1]
        peaks.sort(key=lambda q: -q.area)
        r.parts = [(fine, done.level(fine) + q.height * fn(fine, q.x, q.fwhm, *q.extra)) for q in peaks]      # each alone, on the background
    p = peaks[0]
    r.peaks = peaks
    r.params.update(center=p.x, fwhm=p.fwhm, arcsec=p.fwhm * 3600, height=p.height, eta=100 * p.eta)
    ends = (x[-1] - x[0]) / p.fwhm
    if len(peaks) == 1:
        rest = smooth(done.rest, 1.5)
        j = int(np.argmax(rest))
        if rest[j] > max(0.15 * p.height, 8 * np.sqrt(k * max(y[j], 1) / 5)):
            r.notes.append(f"There is an additional peak near {x[j]:.2f}°. Choose “Two peaks” in the rocking curve fit to fit it separately.")
    if ends < 3 or p.x - x[0] < p.fwhm or x[-1] - p.x < p.fwhm:
        r.notes.append(f"The scan is only {ends:.1f} times as wide as the peak, so the background and the FWHM are not reliable. "
                       "Scan at least 4 times the FWHM.")
    if p.fwhm < 4 * step:
        r.notes.append(f"Only {p.fwhm / step:.1f} points across the FWHM. Use smaller steps.")
    direct = r.params["direct"]
    if len(peaks) == 1 and "“Two" not in "".join(r.notes) and direct == direct and abs(direct - p.fwhm) > max(0.12 * p.fwhm, 1.5 * step):
        r.notes.append("The two FWHM values do not agree: the curve does not have the shape of a single peak. "
                       "If it has a narrow peak on a broad one, choose “Two peaks” in the rocking curve fit.")
    fixed = [n for n, (on, *_) in setup.values.items() if not on] if setup and (setup.shape, setup.peaks, setup.slope) == (done.shape, done.peaks, done.slope) else []
    if fixed:
        r.notes.append(f"Fixed by you: {', '.join(fixed)}.")
    return r
