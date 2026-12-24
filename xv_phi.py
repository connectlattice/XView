# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Phi scans: peaks, spacing, rotation between two layers, probable reflection. No interface code."""
from __future__ import annotations

import csv
import math
import re
from itertools import permutations, product

import numpy as np

from xv_core import MATERIALS, Peak, Result, angle_of, clear, least_squares, noise_level, parse_hkl, profile, smooth, spacing

FULL = 359.0            # a scan of at least this range is a full turn


def process_phi(scan, x, y, unit, lam, opt, raw=None):
    r = Result("PHI", "PHI", x, y, unit, lam)
    raw = y if raw is None else raw
    k, step = noise_level(raw), float(np.median(np.diff(x)))
    full = x[-1] - x[0] >= FULL
    order = np.arange(len(x))
    if full:                                              # start in the quietest place, so that no peak is cut in two
        last = len(x) - 1 if x[-1] - x[0] > 360 - 0.5 * step else len(x)            # 0° and 360° are the same place
        quiet = smooth(np.tile(np.clip(y[:last], 0, None), 3), min(2.0 / step, last / 12))[last:2 * last]
        order = np.roll(np.arange(last), -int(np.argmin(quiet)))
    u, v = x[0] + np.arange(len(order)) * step, y[order]
    first = float(x[order[0]] - x[0])                      # u + first = φ
    level = background(v, step)
    found = find(u, raw[order], k, step, background(raw[order], step), opt.limit)          # smoothed noise would look like peaks
    peaks = []
    for i, (x0, h, w) in enumerate(found):
        a = max(u[0], x0 - max(5 * w, 12 * step), (x0 + found[i - 1][0]) / 2 if i else -np.inf)
        b = min(u[-1], x0 + max(5 * w, 12 * step), (x0 + found[i + 1][0]) / 2 if i < len(found) - 1 else np.inf)
        m = (u >= a) & (u <= b)
        peaks.append(fit_peak(u[m], v[m], k, x0, h, w, level, opt.shape))
    for p, curve, a, b in peaks:
        t = np.linspace(a, b, 400)
        if p.fwhm < 4 * step:
            t = np.unique(np.r_[t, np.linspace(p.x - 6 * p.fwhm, p.x + 6 * p.fwhm, 400)])
        t = t[(t >= a) & (t <= b)]
        turn = (t + first - x[0]) % 360 + x[0] if full else t + first
        for part in np.split(np.arange(len(t)), np.flatnonzero(np.diff(turn) < 0) + 1):
            if len(part) > 1:
                r.fits.append((turn[part], curve(t[part])))
        p.x = float((p.x + first - x[0]) % 360 + x[0]) if full else float(p.x + first)
    r.peaks = sorted((p for p, *_ in peaks), key=lambda p: p.x)
    at = np.array([p.x for p in r.peaks])
    gaps = np.r_[np.diff(at), at[0] + 360 - at[-1] if full else np.nan] if len(at) > 1 else np.full(len(at), np.nan)
    total = sum(p.area for p in r.peaks) or 1.0
    narrow = [p.fwhm < 1.5 * step for p in r.peaks]
    r.params = dict(step=step, full=full, gaps=gaps, fold=fold(at, gaps, full), narrow=narrow, width=float(np.median([p.fwhm for p in r.peaks])) if len(at) else np.nan)
    r.params["rows"] = [[i + 1, p.x, float(g), f"< {1.5 * step:.3g}" if n else p.fwhm, p.height, p.area, 100 * p.area / total]
                        for i, (p, g, n) in enumerate(zip(r.peaks, gaps, narrow))]
    r.params["name"], r.params["guess"] = names(scan, r.lam)
    if not r.peaks:
        r.notes.append("No peaks above the noise. Choose a higher peak sensitivity.")
        return r
    n = r.params["fold"]
    if n:
        r.notes.append(f"{len(at)} peaks, on average {np.nanmean(gaps):.2f}° apart.")
    elif len(at) > 1:
        r.notes.append(f"{len(at)} peaks that are not evenly spaced. This can be several in-plane orientations, or noise.")
    if any(narrow):
        r.notes.append(f"Peaks narrower than the step of {step:.3g}° give no FWHM. Measure one peak again with smaller steps if you need it.")
    guess = r.params["guess"]
    if guess and guess["cubic111"] and n == 6 and guess["hkl"] in ("200", "311", "111"):
        one, two = (100 * sum(p.area for p in r.peaks[i::2]) / total for i in (0, 1))
        r.notes.append(f"One (111) crystal gives 3 of these peaks. Six mean two domains turned by 60°, about {one:.0f}:{two:.0f} by area.")
    return r


def background(v, step):
    """Mean count next to the peaks"""
    s = smooth(np.clip(v, 0, None), max(1.0, min(1.0 / step, len(v) / 30)))
    calm = s <= np.percentile(s, 50)
    return float(np.mean(v[calm])) if calm.any() else 0.0


def find(u, v, k, step, level, limit):
    """[(position, height, width), ...] in the order of the angle"""
    found, n = [], len(v)
    for s in (0.6, 1.2, 2.5, 6, 14, 32, 70, 150):
        if s * 12 > n or s * step > 4:
            break
        ys = smooth(v, s) - level
        for j in np.flatnonzero((ys[1:-1] > ys[:-2]) & (ys[1:-1] >= ys[2:]) & (ys[1:-1] > 0)) + 1:
            a = b = j
            while a > 0 and ys[a] > ys[j] / 2:
                a -= 1
            while b < n - 1 and ys[b] > ys[j] / 2:
                b += 1
            half = max(1, min(int(round((b - a) / 2)), int(3 * s) + 1))
            z = clear(v, k, j, half, lowest=level)
            if z < limit:
                continue
            wide = (b - a) * step
            true = np.sqrt(max(wide ** 2 - (2.3548 * s * step) ** 2, (1.2 * step) ** 2))
            found.append((z, float(u[j]), float(max(ys[j] * wide / true, ys[j])), float(true), float(v[max(0, j - half):j + half + 1].sum())))
    out = []
    for z, x0, h, w, got in sorted(found, reverse=True):
        if all(abs(x0 - p[0]) > 1.5 * max(w, p[2]) for p in out):
            out.append((x0, h, w))
    if out:                                                    # equivalent planes are about as strong as each other
        size = max(h * w for _, h, w in out)
        out = [p for p in out if p[1] * p[2] > 0.02 * size]
    return sorted(out)


def fit_peak(x, y, k, x0, h, w, level, shape):
    """Fit with Poisson statistics, so that it is right for a few counts too. Returns (peak, curve, from, to)"""
    n, step = np.clip(y, 0, None) / k, float(x[1] - x[0])
    lo_eta, hi_eta = {"g": (0, 0), "l": (1, 1)}.get(shape, (0, 1))
    known = np.where(n > 0, n * np.log(np.maximum(n, 1e-12)), 0)

    def curve(p, x):
        return p[0] + p[1] * profile(x, p[2], p[3], p[4])

    def rest(p):
        m = np.maximum(curve(p, x) / k, 1e-9)
        return np.sign(n - m) * np.sqrt(np.maximum(2 * (known - n * np.log(m) - n + m), 0))
    best = None
    for f in (1.0, 0.5, 1.8):
        p, err = least_squares(rest, [max(level, 1e-6), h, x0, w * f, np.clip(0.3, lo_eta, hi_eta)], [0, 0, x0 - 2 * w - step, 0.5 * step, lo_eta],
                               [max(20 * level, 0.5 * h, 1e-3), 20 * h, x0 + 2 * w + step, max(6 * w, 6 * step), hi_eta])
        c = float(np.sum(rest(p) ** 2))
        if best is None or c < best[0] - 1e-9:
            best = c, p, err
    _, p, err = best
    h, eta, w = p[1], p[4], p[3]
    area = h * w * (eta * np.pi / 2 + (1 - eta) * np.sqrt(np.pi / np.log(2)) / 2)
    return Peak(float(p[2]), float(h), float(w), float(area), float(eta), float(err[2]), float(err[3])), lambda t: curve(p, t), float(x[0]), float(x[-1])


def fold(at, gaps, full):
    """Number of evenly spaced peaks in a full turn; 0 = not evenly spaced or unknown"""
    if len(at) < 2:
        return 0
    g = gaps[np.isfinite(gaps)]
    n = 360 / float(np.mean(g))
    if np.max(np.abs(g - np.mean(g))) > min(3.0, 0.1 * np.mean(g)) or abs(n - round(n)) > 0.15:
        return 0
    return int(round(n))


def rotation(a, b):
    """Smallest angle between the peaks of two results, and its uncertainty; None if one has no peaks"""
    if not a.peaks or not b.peaks:
        return None
    pa, pb = np.array([p.x for p in a.peaks]), np.array([p.x for p in b.peaks])
    na, nb = a.params["fold"], b.params["fold"]
    if na and nb:
        period = 360 / math.lcm(na, nb)
        t = np.exp(2j * np.pi * (pa[:, None] - pb[None]) / period)
        mean = t.mean()
        spread = np.sqrt(max(-2 * np.log(min(abs(mean), 1.0)), 0)) * period / (2 * np.pi)
        return abs(float(np.angle(mean) * period / (2 * np.pi))), float(spread / np.sqrt(max(min(len(pa), len(pb)) - 1, 1)))
    d = np.abs((pa[:, None] - pb[None] + 180) % 360 - 180)
    return float(d.min()), float("nan")


# --------------------------------------------------------------------------
# Which reflection is it?
# --------------------------------------------------------------------------
PLANES = {
    **{(n, "001"): "101 102 103 112 104 105" for n in ("AlN", "GaN", "ZnO")},
    ("Al₂O₃ (sapphire)", "001"): "012 104 113 116 024 018",
    **{(n, s): "111 200 220 311 222 400" for n in ("TiN", "ScN", "MgO", "Pt", "Au") for s in ("111", "001")},
    **{(n, s): "111 220 311 400 331 422" for n in ("Si (100)",) for s in ("111", "001")},
    **{(n, s): "100 110 111 200 210 211 220" for n in ("STO (111)", "BFO (111)") for s in ("111", "001")},
}


def tilts(system, cell, hkl, surface):
    """Angles between a family of planes and the surface, degrees"""
    if system == "hexagonal":
        h, k, l = hkl
        a, c = cell
        side = 2 / math.sqrt(3) * math.sqrt(h * h + h * k + k * k) / a
        return [math.degrees(math.atan2(side, l / c))]
    s = np.array(parse_hkl(surface), float)
    out = set()
    for p in set(permutations(hkl)):
        for sign in product((1, -1), repeat=3):
            v = np.array(p) * sign
            out.add(round(math.degrees(math.acos(np.clip(v @ s / np.linalg.norm(v) / np.linalg.norm(s), -1, 1))), 3))
    return sorted(out)


def setting(meta):
    """(2θ, χ) at which a phi scan was made, from the header of the file; None where it is not known"""
    values = {}
    for key, name in meta.items():
        if m := re.fullmatch(r"MEAS_COND_AXIS_NAME-(\d+)", str(key)):
            values[str(name)] = meta.get(f"MEAS_COND_AXIS_POSITION-{m[1]}")
    values = {**{str(k): v for k, v in meta.items()}, **values}
    out = []
    for pattern in (r"(2|two)[- _]?theta( ?\(°\))?", r"chi(_cradle)?( ?\(°\))?"):
        text = next((str(v) for k, v in values.items() if re.fullmatch(pattern, k, re.I) and v is not None), "")
        m = re.match(r"\s*(-?\d+(?:\.\d+)?)", text)
        out.append(float(m[1]) if m else None)
    return tuple(out)


def names(scan, lam):
    """(name of the layer, probable reflection as a dict or None)"""
    text = re.sub(r"(?i)([\s_-]*(?<![a-z])(phi|scan|[φϕ])(?![a-z])[\s_-]*)+", " ", scan.label).strip(" _-") or scan.label
    two, chi = setting(scan.meta)
    if two is None or chi is None or not two > 5:
        return text, None
    best = None
    for (material, surface), planes in PLANES.items():
        system, cell, _ = MATERIALS[material]
        for hkl in planes.split():
            a = angle_of(spacing(system, cell, parse_hkl(hkl)), lam)
            for t in tilts(system, cell, parse_hkl(hkl), surface):
                if not 5 < t < 89.5:
                    continue
                off = min(abs(abs(chi) - t), abs(90 - abs(chi) - t))                    # some machines count χ from the other side
                if abs(two - a) < 0.8 and off < 2.5:
                    miss = (two - a) ** 2 / 0.3 ** 2 + off ** 2
                    if best is None or miss < best[0]:
                        best = miss, dict(material=material.split(" (")[0], hkl=hkl, two=two, chi=chi, tilt=t, cubic111=system == "cubic" and surface == "111")
    if best is None:
        return text, None
    return f"{text} ({best[1]['hkl']})", best[1]


def save_rotations(rows, path):
    """rows: [(layer, reference, angle, uncertainty), ...]"""
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Layer", "Compared with", "In-plane rotation (°)", "± (°)"])
        for a, b, v, e in rows:
            w.writerow([a, b, f"{v:.3f}", "" if e != e else f"{e:.3f}"])
