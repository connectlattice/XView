# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Z scans: the height of the sample, and the height of the beam from the scan in which the sample cuts the direct beam."""
from __future__ import annotations

from dataclasses import dataclass
from math import asin, degrees, erf, sqrt

import numpy as np

from xv_core import smooth
from xv_read import DataError


@dataclass
class ZResult:
    kind: str                          # "stairs" or "hill"
    z: float                           # where to set Z, mm
    height: float = float("nan")       # beam height, mm (stairs)
    err: float = float("nan")
    lo: float = 0.0                    # start and end of the fall, or of the flat top
    hi: float = 0.0
    fit: tuple | None = None
    notes: tuple = ()


def _phi(u):
    """Integral of the normal distribution, and the integral of that"""
    p = 0.5 * (1 + np.array([erf(v / sqrt(2)) for v in np.clip(u, -9, 9)]))
    return p, u * p + np.exp(-0.5 * u * u) / sqrt(2 * np.pi)


def step(x, z, h, s):
    """From 0 to 1: a beam of height h with soft edges (s) that a sharp edge uncovers"""
    a, b = _phi((x - z + h / 2) / s)[1], _phi((x - z - h / 2) / s)[1]
    return np.clip(s * (a - b) / h, 0, 1)


def _solve(x, y, z, h, s):
    A = np.c_[np.ones(len(x)), step(x, z, h, s)]
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ c
    return float(r @ r), c


def analyze(x, y):
    """ZResult of a Z scan"""
    x, y = np.asarray(x, float), np.asarray(y, float)
    order = np.argsort(x)
    x, y = x[order], y[order]
    n = len(x)
    if n < 10 or y.max() <= 0:
        raise DataError("This Z scan has too few points or no intensity.")
    d = float(np.median(np.diff(x)))
    two = _first_fall(x, y, d)
    if two:
        return two
    e = max(3, n // 12)
    left, right, span = np.median(y[:e]), np.median(y[-e:]), float(np.percentile(y, 99) - np.percentile(y, 1))
    if abs(left - right) < 0.45 * span:
        return _hill(x, y, d)
    # ---- stairs: the sample moves into the direct beam, or out of it
    g = np.abs(np.gradient(smooth(y, 1.0), x))
    half = (left + right) / 2
    cross = np.flatnonzero(np.diff(np.sign(smooth(y, 1.0) - half)))
    z0 = float(x[cross[np.argmax(g[cross])]]) if len(cross) else float(x[np.argmax(g)])
    w0 = max(abs(left - right) / max(g.max(), 1e-30), 2 * d)
    return _fit_fall(x, y, d, z0, w0)


def _first_fall(x, y, d):
    """A small sample covers only a part of the beam: the intensity falls at its surface, stays at a lower level, perhaps rises again, and falls a second time at the holder.
    Also for a reflection on top of the edge. None if the curve is a plain fall or a hill"""
    v, w = smooth(y, 1.5), max(3, int(round(0.04 / d)))
    e = max(4, len(x) // 12)
    high = float(np.median(y[:e]))
    noise = float(np.median(np.abs(y[:e] - high))) * 1.4826
    if high < 0.3 * v.max() or noise > 0.15 * high:
        return None                                            # starts low: a hill, or a scan in the other direction
    low = np.flatnonzero(v < 0.85 * high)
    if not len(low) or low[0] < e:
        return None
    i = int(low[0])
    j = i
    while j + w < len(v) and np.median(y[j + 1:j + 1 + w]) < v[j] - max(0.02 * high, noise * 0.6):         # down to where it stays level
        j += 1
    bottom = float(np.median(y[j:j + w]))
    if j + 2 * w >= len(v) or bottom < 0.2 * high:
        two = False
    else:
        two = v[j + w:].min() < 0.6 * bottom
    top = int(np.argmax(v[:i]))
    peak = v[top] > 1.15 * high + 3 * noise
    if not two and not peak:
        return None
    k = i                                                      # the level right before the fall counts: it can rise a little
    while k > 0 and v[k - 1] >= v[k]:
        k -= 1
    before = high if peak else float(np.median(y[max(0, k - 3 * w):k + 1]))
    notes = []
    if two:
        notes.append("The intensity falls in two steps. The sample seems to cover only a part of the beam: the first fall is its surface, the second one probably the holder.")
    if peak:
        half = (before + bottom) / 2
        c = top + int(np.argmax(v[top:] < half))
        z = float(np.interp(half, [v[c], v[c - 1]], [x[c], x[c - 1]]))
        notes.insert(0, "There is a peak before the fall: the detector also catches the beam that the surface reflects. Z is only approximate. "
                        "Set 2θ to the center of the direct beam (measured with the sample out of the beam) and ω to 0, and scan again.")
        return ZResult("stairs", z, lo=float(x[max(0, c - w)]), hi=float(x[min(len(x) - 1, c + w)]), notes=tuple(notes))
    a, b = max(0, k - 4 * w), min(len(x), j + w)
    r = _fit_fall(x[a:b], y[a:b], d, float(np.interp(-(before + bottom) / 2, -v[k:j + 1], x[k:j + 1])), max(x[j] - x[k], 2 * d) * 0.6, True)
    r.notes = tuple(notes) + r.notes
    return r


def _fit_fall(x, y, d, z0, w0, cut=False):
    """The shape of a beam that an edge covers, fitted around z0. cut: x is only a part of the scan"""
    near = np.abs(x - z0) < max(6 * w0, 12 * d)
    u, v = x[near], y[near]
    p = np.array([z0, np.log(w0), np.log(w0 / 6)])
    best, size = _solve(u, v, z0, w0, w0 / 6)[0], np.array([w0, 0.7, 0.9])
    pts = [p] + [p + size * (np.arange(3) == i) for i in range(3)]             # simplex search, enough for three numbers

    def cost(q):
        return _solve(u, v, q[0], np.exp(np.clip(q[1], -12, 5)), np.exp(np.clip(q[2], np.log(d / 20), 3)))[0]
    f = [best] + [cost(q) for q in pts[1:]]
    for _ in range(400):
        k = np.argsort(f)
        pts, f = [pts[i] for i in k], [f[i] for i in k]
        if max(np.abs(pts[3] - pts[0]) / size) < 1e-6:
            break
        mid = np.mean(pts[:3], axis=0)
        r = mid + (mid - pts[3])
        fr = cost(r)
        if fr < f[0]:
            q = mid + 2 * (mid - pts[3])
            fq = cost(q)
            pts[3], f[3] = (q, fq) if fq < fr else (r, fr)
        elif fr < f[2]:
            pts[3], f[3] = r, fr
        else:
            q = mid + 0.5 * ((r if fr < f[3] else pts[3]) - mid)
            fq = cost(q)
            if fq < min(fr, f[3]):
                pts[3], f[3] = q, fq
            else:
                pts = [pts[0]] + [pts[0] + 0.5 * (a - pts[0]) for a in pts[1:]]
                f = [f[0]] + [cost(a) for a in pts[1:]]
    z, h, s = float(pts[0][0]), float(np.exp(pts[0][1])), float(np.exp(np.clip(pts[0][2], np.log(d / 20), 3)))
    _, c = _solve(u, v, z, h, s)

    def width(h, s):                                                              # height of the whole step / steepest slope
        return h / erf(h / (2 * sqrt(2) * s))
    height = width(h, s)
    notes = []
    if height < 4 * d:
        notes.append(f"Only {max(1, round(height / d))} points lie on the fall. Scan again around it with a step of {max(height / 20, 0.001):.3f} mm or less.")
    if min(z - x[0], x[-1] - z) < height and not cut:
        notes.append("The scan ends too close to the fall. Scan a wider range.")
    rest = v - np.c_[np.ones(len(u)), step(u, z, h, s)] @ c
    noise = np.sqrt(np.sum(rest ** 2) / max(len(u) - 5, 1))
    err = max(height * 2 * noise / max(abs(c[1]), 1e-30) * sqrt(d / height), d / 10)
    fine = np.linspace(u[0], u[-1], 600)
    return ZResult("stairs", z, height, float(err), z - height / 2, z + height / 2, (fine, c[0] + c[1] * step(fine, z, h, s)), tuple(notes))


def _hill(x, y, d):
    """Second Z scan, on a reflection: its highest point, or the middle if the top is flat"""
    v = smooth(y, 1.2)
    base = float(min(np.median(v[:3]), np.median(v[-3:]), np.percentile(v, 5)))
    top = float(v.max())
    if top - base < 0.15 * max(top, 1e-30):
        return ZResult("hill", float("nan"), notes=("The intensity hardly changes in this range, so Z cannot be chosen from this scan. Keep the Z of the first scan.",))
    j = int(np.argmax(v))
    level = base + 0.93 * (top - base)
    a = b = j
    while a > 0 and v[a - 1] >= level:
        a -= 1
    while b < len(v) - 1 and v[b + 1] >= level:
        b += 1
    notes = ("The top is cut off by the end of the scan. Scan a wider range.",) if a == 0 or b == len(v) - 1 else ()
    return ZResult("hill", float((x[a] + x[b]) / 2), lo=float(x[a]), hi=float(x[b]), notes=notes)


def spill_angle(height, length):
    """2θ up to which the beam is longer than the sample. height and length in mm"""
    return 2 * degrees(asin(min(1.0, height / length))) if height > 0 and length > 0 else float("nan")
