# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""XRR layer model: Parratt recursion with Nevot-Croce roughness, and the fit of thickness, density and roughness."""
from __future__ import annotations

import csv
import json
import os
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
from dataclasses import asdict, dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np

from xv_core import ELEMENTS, R_E, critical_angle, least_squares, noise_level, parse_formula, smooth
from xv_zscan import spill_angle

# density of the bulk material in g/cm³
DENSITIES = {
    "AlN": 3.26, "ScN": 4.27, "GaN": 6.15, "InN": 6.81, "TiN": 5.40, "HfN": 13.8, "NbN": 8.47, "Si3N4": 3.17, "Al2O3": 3.987, "SiO2": 2.20,
    "HfO2": 10.0, "ZrO2": 5.9, "Hf0.5Zr0.5O2": 8.3, "BiFeO3": 8.34, "TiO2": 4.23, "Ga2O3": 5.95, "ZnO": 5.61, "MgO": 3.58, "In2O3": 7.18, "SrTiO3": 5.12, "BaTiO3": 6.02,
    "Si": 2.329, "Ge": 5.323, "GaAs": 5.318, "SiC": 3.21, "C": 2.2, "Al": 2.70, "Ti": 4.51, "Cr": 7.19, "Ni": 8.91, "Cu": 8.96,
    "Mo": 10.28, "Ru": 12.45, "Ag": 10.49, "Ta": 16.65, "W": 19.25, "Pt": 21.45, "Au": 19.30, "MoS2": 5.06,
}

CORES = min(8, os.cpu_count() or 1)
POOL = ThreadPoolExecutor(CORES)

# names of substrates. The orientation makes no difference for XRR, but it helps to recognize the sample
SUBSTRATES = {"Sapphire (0006)": "Al2O3", "Si (100)": "Si", "Si (111)": "Si", "STO (001)": "SrTiO3", "STO (111)": "SrTiO3"}


def formula_of(material):
    return SUBSTRATES.get(material, material)


@dataclass
class Value:
    """A number that can be fitted between two limits"""
    value: float
    lo: float
    hi: float
    fit: bool = True
    err: float = float("nan")


@dataclass
class Layer:
    material: str
    thickness: Value            # nm; not used for the substrate
    density: Value              # g/cm³
    roughness: Value            # nm, of the upper surface of this layer


@dataclass
class Model:
    """layers: from the surface down; the last one is the substrate."""
    layers: list
    scale: Value                # intensity of total reflection
    background: Value
    spill: Value                # 2θ up to which the beam is longer than the sample, degrees
    width: Value                # resolution, FWHM in 2θ, degrees
    zero: Value                 # shift of 2θ, degrees
    r_min: float = 0            # 2θ range of the fit
    r_max: float = 0
    beam: float = 0             # height of the beam and length of the sample along the beam, mm; 0 = not given
    length: float = 0
    chi: float = float("nan")   # mean deviation of the fit, 1 = as small as expected
    fitted: bool = False
    checked: bool = False       # ± is the spread of several fits, not only the noise
    notes: list = field(default_factory=list)

    def values(self):
        """[(name, Value), ...] of everything that can be fitted"""
        n, out = len(self.layers), []
        for i, layer in enumerate(self.layers):
            name = f"{layer.material} (substrate)" if i == n - 1 else f"{layer.material} (layer {i + 1})" if n > 2 else layer.material
            out += [(f"Thickness of {name}", layer.thickness)] if i < n - 1 else []
            out += [(f"Density of {name}", layer.density), (f"Roughness of {name}", layer.roughness)]
        return out + [("Intensity", self.scale), ("Background", self.background), ("Beam longer than the sample up to", self.spill),
                      ("Resolution", self.width), ("2θ shift", self.zero)]

    def free(self):
        return [v for _, v in self.values() if v.fit and v.hi > v.lo]


# --------------------------------------------------------------------------
# Optical constants
# --------------------------------------------------------------------------
@lru_cache(None)
def table():
    with np.load(Path(__file__).resolve().parent / "xv_scattering.npz") as f:
        return {k: f[k].astype(float) for k in f.files}


@lru_cache(4096)
def optics(formula, lam):
    """(δ, β) for a density of 1 g/cm³"""
    energy = 12398.42 / lam
    if not 4000 <= energy <= 30000:
        raise ValueError(f"The layer model works for wavelengths from 0.42 to 3.09 Å, not for {lam:g} Å.")
    f1 = f2 = mass = 0.0
    for name, n in parse_formula(formula_of(formula)):
        e, a, b = table()[name]
        f1 += n * np.interp(energy, e, a)
        f2 += n * np.exp(np.interp(np.log(energy), np.log(e), np.log(np.maximum(b, 1e-9))))
        mass += n * ELEMENTS[name][1]
    k = R_E * lam ** 2 / (2 * np.pi) * 0.602214076 / mass
    return k * f1, k * f2


def bulk_density(formula):
    """g/cm³ of a known material, or a mean of its parts for alloys like Al0.7Sc0.3N; None if unknown"""
    parts = [(a, n) for a, n in parse_formula(formula_of(formula)) if n > 0]
    for name, rho in DENSITIES.items():
        other = parse_formula(name)
        if len(other) == len(parts) and dict(other).keys() == dict(parts).keys():
            k = parts[0][1] / dict(other)[parts[0][0]]
            if all(abs(n / dict(other)[a] - k) < 0.02 * k for a, n in parts):
                return rho
    last, n_last = parts[-1]
    metals = parts[:-1]
    if len(metals) > 1 and last in ("N", "O", "C") and abs(sum(n for _, n in metals) - n_last) < 0.03 * n_last:       # AlScN, AlGaN, TiAlN
        binary = [(n, DENSITIES.get(a + last), ELEMENTS[a][1] + ELEMENTS[last][1]) for a, n in metals]
        if all(rho for _, rho, _ in binary):
            return sum(n * m for n, _, m in binary) / sum(n * m / rho for n, rho, m in binary)
    return None


# --------------------------------------------------------------------------
# Reflectivity
# --------------------------------------------------------------------------
def parratt(two_theta, lam, delta, beta, thickness, rough):
    """Reflectivity. delta, beta, rough: (models, layers from the surface to the substrate); thickness: the same without the
    substrate, nm. Returns (models, angles)."""
    s2 = np.atleast_2d(np.sin(np.radians(np.maximum(two_theta, 1e-6) / 2)) ** 2)        # one row, or one per model
    k0 = 2 * np.pi / lam * 10                                   # 1/nm
    n = delta.shape[1]
    below = r = None
    for j in range(n - 1, -2, -1):                              # from the substrate up; -1 is air
        here = k0 * np.sqrt(s2 - 2 * delta[:, j, None] + 2j * beta[:, j, None]) if j >= 0 else k0 * np.sqrt(s2)
        if below is not None:
            f = (here - below) / (here + below) * np.exp(-2 * here * below * rough[:, j + 1, None] ** 2)
            if r is None:
                r = f
            else:
                g = r * np.exp(2j * below * thickness[:, j + 1, None])
                r = (f + g) / (1 + f * g)
        below = here
    return np.abs(r) ** 2


def smear(y, step, width):
    """Convolution with a Gauss curve. width: FWHM of every model, in the units of step"""
    n = y.shape[1]
    pad = min(n - 1, 64)
    z = np.concatenate([y[:, pad:0:-1], y, y[:, -2:-pad - 2:-1]], axis=1)
    f = np.fft.rfftfreq(z.shape[1], step)
    return np.fft.irfft(np.fft.rfft(z, axis=1) * np.exp(-2 * (np.pi * f[None] * width[:, None] / 2.3548) ** 2), z.shape[1], axis=1)[:, pad:pad + n]


class Problem:
    """A model together with a measured curve"""
    def __init__(self, model, x, y, lam):
        self.model, self.lam = model, lam
        m = (x >= model.r_min) & (x <= (model.r_max or x[-1])) & (x > 0)
        if m.sum() < 20:
            raise ValueError("The range of the fit has fewer than 20 points.")
        self.k = noise_level(y)
        x, y = x[m], np.maximum(y[m], 0)
        thick = sum(max(v.thickness.hi, v.thickness.value) for v in model.layers[:-1]) or 1
        step = float(np.median(np.diff(x)))
        fringe = np.degrees(lam / (thick * 10))                     # shortest fringe in 2θ, degrees
        n = max(1, min(int(fringe / 12 / step), len(x) // 300))     # fewer points where the scan is finer than needed
        self.points = n
        if n > 1:
            c = len(x) // n * n
            x, y = x[:c].reshape(-1, n).mean(1), y[:c].reshape(-1, n).mean(1)
        self.x, self.y = x, y
        self.even = np.linspace(x[0], x[-1], max(len(x), int((x[-1] - x[0]) / (step * n)) + 1))
        self.step = self.even[1] - self.even[0]
        self.all = [v for _, v in model.values()]
        self.free = [i for i, v in enumerate(self.all) if v.fit and v.hi > v.lo]
        self.base = np.array([v.value for v in self.all], float)
        self.log = np.array([v is model.scale or v is model.background for v in self.all])
        self.lo, self.hi = (np.array([self.pack(i, getattr(self.all[i], e)) for i in self.free]) for e in ("lo", "hi"))
        self.start = np.clip([self.pack(i, self.base[i]) for i in self.free], self.lo, self.hi)
        self.op = np.array([optics(v.material, lam) for v in model.layers])
        k = self.k / n
        self.target = np.log10(y + k)
        self.weight = 1 / np.sqrt(0.03 ** 2 + 0.1886 * k / (smooth(y, 2) + k))         # counting noise and 7 % for what a simple model leaves out

    def pack(self, i, v):
        return np.log10(max(v, 1e-30)) if self.log[i] else v

    def full(self, P):
        """All values of every model from the fitted ones"""
        A = np.repeat(self.base[None], len(P), 0)
        for c, i in enumerate(self.free):
            A[:, i] = 10 ** P[:, c] if self.log[i] else P[:, c]
        return A

    def curves(self, A, x=None):
        """Intensity of every model at the angles x"""
        n = len(self.model.layers)
        v = np.concatenate([A[:, :3 * n - 3], np.zeros((len(A), 1)), A[:, 3 * n - 3:3 * n - 1]], axis=1).reshape(len(A), n, 3)
        scale, back, spill, width, zero = A[:, 3 * n - 1:].T
        grid = self.even if x is None else np.linspace(x[0], x[-1], max(2, len(x), int((x[-1] - x[0]) / self.step) + 1))
        rho = v[:, :, 1]
        angle = grid - zero[:, None] if zero.any() else grid
        I = parratt(angle, self.lam, rho * self.op[:, 0], rho * self.op[:, 1], v[:, :-1, 0], v[:, :, 2])
        lit = np.minimum(1, np.sin(np.radians(grid / 2))[None] / np.sin(np.radians(np.maximum(spill, 1e-6) / 2))[:, None])
        I = smear(I * lit, grid[1] - grid[0], width)
        out = self.x if x is None else x
        if len(out) != len(grid) or abs(out - grid).max() > 1e-3 * self.step:
            I = np.array([np.interp(out, grid, i) for i in I])
        return np.maximum(I, 0) * scale[:, None] + back[:, None]

    def residuals(self, P):
        P = np.atleast_2d(P)
        return (np.log10(self.curves(self.full(P)) + self.k / self.points) - self.target) * self.weight

    def cost(self, P):
        parts = min(CORES, len(P) // 8)                 # NumPy works on several cores at once this way
        r = np.concatenate(list(POOL.map(self.residuals, np.array_split(P, parts)))) if parts > 1 else self.residuals(P)
        # single bad points must not decide: beyond 3 the deviation counts linearly
        a = np.abs(r)
        c = np.where(a < 3, r ** 2, 6 * a - 9).mean(1)
        return np.where(np.isfinite(c), c, 1e30)

    def deviation(self):
        """The same measure as after a fit, for the values as they are now"""
        r = (np.log10(self.curves(self.base[None])[0] + self.k / self.points) - self.target) * self.weight
        a = np.abs(r)
        return float(np.sqrt(np.where(a < 3, r ** 2, 6 * a - 9).mean()))

    def curve(self, x):
        """Intensity of the model as it is now"""
        return self.curves(np.array([[v.value for v in self.all]]), np.asarray(x, float))[0]

    def store(self, p, err=None):
        full = self.full(np.atleast_2d(p))[0]
        for c, i in enumerate(self.free):
            v = self.all[i]
            v.value = float(full[i])
            v.err = float("nan") if err is None else float(err[c] * (v.value * 2.302585 if self.log[i] else 1))


def fit(problem, runs=3, seed=1, refine=False):
    """Generator: yields (part done 0…1, best values so far); afterwards the model holds the result.
    Differential evolution finds the region, least squares the exact values. Several runs show if the answer is unique. refine: only least squares from the present values."""
    pr, n = problem, len(problem.free)
    if not n:
        raise ValueError("Tick at least one value to fit.")
    lo, hi, found = pr.lo, pr.hi, []
    if refine:
        runs = 0
        found = [(float(pr.cost(pr.start[None])[0]), pr.start)]
    size, last = int(np.clip(9 * n, 40, 110)), 260
    for run in range(runs):
        rng = np.random.default_rng(seed + run)
        P = lo + rng.random((size, n)) * (hi - lo)
        if run == 0:
            P[0] = pr.start
        c, before = pr.cost(P), np.inf
        for g in range(last):
            best = P[c.argmin()]
            a, b = (P[rng.integers(0, size, size)] for _ in range(2))
            F = rng.uniform(0.4, 0.95, (size, 1))
            pull = np.where(rng.random((size, 1)) < 0.6, F, 0.0)                     # part of them move towards the best one
            T = P + pull * (best - P) + F * (a - b)
            cross = rng.random((size, n)) < 0.85
            cross[np.arange(size), rng.integers(0, n, size)] = True
            T = np.where(cross, T, P)
            T = np.where(T < lo, (P + lo) / 2, np.where(T > hi, (P + hi) / 2, T))
            ct = pr.cost(T)
            P[ct <= c], c = T[ct <= c], np.minimum(c, ct)
            yield (run + (g + 1) / last) / runs * 0.97, P[c.argmin()]
            if g % 30 == 0:
                if g and c.min() > 0.99 * before and c.max() < 1.5 * c.min() or c.max() < 1.01 * c.min():
                    break
                before = c.min()
        p, _ = least_squares(lambda q: pr.residuals(q)[0], P[c.argmin()], lo, hi, 25)
        p = p if pr.cost(p[None])[0] <= c.min() else P[c.argmin()]
        found.append((float(pr.cost(p[None])[0]), p))
        yield (run + 1) / runs * 0.97, min(found, key=lambda f: f[0])[1]
    found.sort(key=lambda f: f[0])
    p, err = least_squares(lambda q: pr.residuals(q)[0], found[0][1], lo, hi, 40)
    if pr.cost(p[None])[0] > found[0][0] * 1.001:
        p = found[0][1]
    pr.store(p, err / min(1.0, np.sqrt(max(np.mean(pr.residuals(p) ** 2), 1e-9))))          # a very small deviation does not make them better
    finish(pr, p, found)
    yield 1.0, p


def finish(pr, p, found):
    """Quality of the fit and notes about what cannot be trusted"""
    model = pr.model
    model.chi, model.fitted, model.checked, model.notes = float(np.sqrt(pr.cost(p[None])[0])), True, False, []
    names = [n for n, _ in model.values()]
    n = len(model.layers)
    physical = [c for c, i in enumerate(pr.free) if i < 3 * n - 1]
    edge = [names[pr.free[c]] for c in physical if min(p[c] - pr.lo[c], pr.hi[c] - p[c]) < 1e-3 * (pr.hi[c] - pr.lo[c])
            and not ("Roughness" in names[pr.free[c]] and p[c] - pr.lo[c] < pr.hi[c] - p[c])]
    if edge:
        model.notes.append(f"At its limit: {', '.join(edge)}. Widen the limits if this makes sense, or change the model.")
    first = model.layers[0]
    if pr.x[0] > 0.3 and pr.x[0] > 0.9 * critical_angle(first.density.value, formula_of(first.material), pr.lam) and first.density.fit:
        model.notes.append(f"The fit starts at 2θ = {pr.x[0]:.2f}°, where the critical angle does not show any more. The densities are not reliable.")
    if model.chi > 3:
        model.notes.append(f"The model does not describe the curve well (deviation {model.chi:.1f}). A layer may be missing, or a material is wrong.")
    if model.chi > 1.3 and not model.zero.fit:
        model.notes.append("Try ticking “2θ shift”: if the zero of the diffractometer is slightly off, the critical angle does not fit.")
    other = [q for c, q in found[1:] if c < 1.15 * found[0][0]]
    unsure = [names[pr.free[c]] for c in physical if any(abs(q[c] - p[c]) > 0.03 * (pr.hi[c] - pr.lo[c]) for q in other)]
    if unsure:
        model.notes.append(f"Not unique: other values fit almost as well for {', '.join(unsure)}.")
    elif len(found) > 1 and not other:
        model.notes.append("Only one of the runs found this answer. Fit again to check it.")
    if len(physical) > 1:                                   # values that can only change together
        J = np.array([(pr.residuals(np.where(np.arange(len(p)) == c, p + h, p))[0] - pr.residuals(np.where(np.arange(len(p)) == c, p - h, p))[0])
                      / np.ptp(h) if (h := np.where(np.arange(len(p)) == c, 1e-5 * (pr.hi[c] - pr.lo[c]), 0)).any() else 0 for c in range(len(p))]).T
        C = np.linalg.pinv(J.T @ J)
        d = np.sqrt(np.clip(np.diag(C), 1e-30, None))
        pairs = [(a, b) for a in physical for b in physical if a < b and abs(C[a, b]) > 0.97 * d[a] * d[b]]
        if pairs:
            model.notes.append("The curve cannot tell these apart well: " + "; ".join(f"{names[pr.free[a]]} and {names[pr.free[b]]}" for a, b in pairs[:3])
                               + ". Keep one of them fixed if you know it.")
    for i, layer in enumerate(model.layers[:-1]):
        bulk = bulk_density(layer.material)
        if bulk and layer.density.fit and not 0.75 * bulk < layer.density.value < 1.12 * bulk:
            model.notes.append(f"The density of {layer.material} is {layer.density.value / bulk:.0%} of the bulk value ({bulk:.2f} g/cm³). Check the model.")


# --------------------------------------------------------------------------
# How far can the result be trusted?
# --------------------------------------------------------------------------
OXIDES = {"Al": "Al2O3", "Ti": "TiO2", "Si": "SiO2", "Hf": "HfO2", "Zr": "ZrO2", "Ga": "Ga2O3", "In": "In2O3", "Zn": "ZnO", "Mg": "MgO", "Cr": "Cr2O3", "Ni": "NiO", "Cu": "CuO",
          "Mo": "MoO3", "W": "WO3", "Ta": "Ta2O5", "Nb": "Nb2O5", "Ge": "GeO2", "Sc": "Sc2O3", "Fe": "Fe2O3", "Co": "CoO", "V": "V2O5", "Mn": "MnO2"}


def surface_material(model):
    """What probably covers the uppermost layer: its oxide, or for an oxide the same material, less dense. None if a thin layer is there already"""
    top = model.layers[0]
    if len(model.layers) > 2 and top.thickness.value < 5:
        return None
    parts = parse_formula(formula_of(top.material))
    names = {a for a, _ in parts}
    if "O" in names:
        return top.material
    metals = [(n, a) for a, n in parts if a in OXIDES]
    return OXIDES[max(metals)[1]] if metals else "C"


def with_surface(model, material):
    """The same model with a thin layer on top"""
    m = deepcopy(model)
    rho = bulk_density(material) or m.layers[0].density.value
    same = material == m.layers[0].material
    m.layers.insert(0, Layer(material, Value(1.5, 0.0, 5.0), Value(round(0.8 * rho, 3), round(0.5 * rho, 3), round((0.85 if same else 1.05) * rho, 3)), Value(0.4, 0.0, 1.5)))
    for v in m.layers[1:]:                                  # room for the changes that the new layer brings
        if v is not m.layers[-1] and v.thickness.fit:
            t = v.thickness
            t.lo, t.hi = min(t.lo, max(0.0, t.value - 6)), max(t.hi, t.value + 6)
    m.fitted, m.chi, m.notes = False, float("nan"), []
    return m


def check(model, x, y, lam):
    """Generator: yields the part done, 0…1. Fits the curve again in other reasonable ways: other ranges, another zero of 2θ and a thin layer on the surface.
    The ± of every value becomes the spread of the answers. Returns (sentences for the user, the model with a surface layer or None)."""
    def refine(m):
        try:
            for _ in fit(Problem(m, x, y, lam), refine=True):
                pass
            return m
        except ValueError:
            return None
    base = refine(deepcopy(model))
    if base is None:
        raise ValueError("The model cannot be fitted in this range.")
    yield 0.05
    n, span, others = len(base.layers), base.r_max - base.r_min, []              # others: (model, number of extra layers on top)
    for change in ("0.85", "0.7", "start", "zero"):
        m = deepcopy(base)
        if change == "zero":
            if m.zero.fit:
                continue
            m.zero = Value(m.zero.value, m.zero.value - 0.02, m.zero.value + 0.02, True)
        elif change == "start":
            m.r_min += 0.04 * span
        else:
            m.r_max = m.r_min + float(change) * span
        if refine(m):
            others.append((m, 0))
        yield 0.05 + 0.03 * len(others)
    said, covered, most, material = [], None, 0.0, surface_material(base)
    top = base.layers[0]
    if material and n > 1:
        for t in (1.0, 2.0, 3.0):                               # how thick can the layer be before the fit gets worse?
            if t > 0.3 * top.thickness.value or not top.thickness.fit:
                break
            m = with_surface(base, material)
            m.layers[0].thickness = Value(t, t, t, False)
            m.layers[1].thickness.value = top.thickness.value - t
            if not refine(m) or m.chi > 1.1 * base.chi:
                break
            most = t
            others.append((m, 1))
            yield 0.18 + 0.04 * t
        covered = with_surface(base, material)
        for done, _ in fit(Problem(covered, x, y, lam), runs=2):
            yield 0.3 + 0.69 * done
        found = covered.layers[0].thickness.value
        name = f"{material} surface layer" if material != top.material else f"less dense {material} surface layer"
        both = covered.layers[1].thickness.value + found
        if covered.chi < 0.7 * base.chi and 0.3 < found:
            others.append((covered, 1))
            said.append(f"The fit is clearly better with a {name} (deviation {covered.chi:.2f} instead of {base.chi:.2f}), so there probably is one. Its thickness, here "
                        f"{found:.1f} nm, is only a rough value; reliable is the sum, {top.material} + surface layer = {both:.1f} nm. "
                        "This model is in the list of kept models.")
        elif most:
            said.append(f"This curve cannot tell whether there is a thin surface layer: up to {most:g} nm of {material} fits as well. Reliable is the sum, "
                        f"{top.material} + surface layer = {top.thickness.value:.1f} nm. {top.material} alone can be up to {most:g} nm thinner.")
        else:
            said.append(f"A {name} does not make the fit better.")
            both = 0
        if covered.chi > 0.97 * base.chi or both == 0:
            covered = None                                      # nothing to choose from
    for i, layer in enumerate(base.layers):
        for part in ("thickness", "density", "roughness"):
            v = getattr(layer, part)
            if v.fit and v.hi > v.lo:
                # what a surface layer takes from the uppermost film goes in one direction only: the sentence says it, not the ±
                away = [abs(getattr(m.layers[i + k], part).value - v.value) for m, k in others if not (k and i == 0 and part == "thickness")]
                v.err = float(max([v.err if v.err == v.err else 0.0, *away]))
    base.checked = True
    base.notes = [t for t in base.notes if "surface layer" not in t] + said
    for k in vars(base):
        setattr(model, k, getattr(base, k))
    yield 1.0
    return said, covered


def compare_fringes(model, thickness, few=False):
    """A sentence if the thickness from the distance of the fringes fits to no layer and no sum of neighboring layers of the model"""
    t = [v.thickness.value for v in model.layers[:-1]]
    if not (model.fitted and thickness and t):
        return ""
    sums = [sum(t[i:j]) for i in range(len(t)) for j in range(i + 1, len(t) + 1)]
    first = thickness[0]
    if min(abs(v - first) for v in sums) <= max((0.1 if few else 0.04) * first, 1.0 if few else 0.6):
        return ""
    return (f"The fringes alone give {first:.1f} nm, but no layer and no sum of neighboring layers in the model comes close ({', '.join(f'{v:.1f}' for v in sorted(sums))} nm). "
            "Check the starting thicknesses, their limits and the layers.")


# --------------------------------------------------------------------------
# Making, saving and showing models
# --------------------------------------------------------------------------
def new_layer(material, thickness=10.0, substrate=False):
    rho = bulk_density(material) or 5.0
    known = bulk_density(material) is not None
    return Layer(material, Value(thickness, round(0.6 * thickness, 3), round(1.4 * thickness, 3), not substrate),
                 Value(rho, round(rho * (0.75 if known else 0.4), 3), round(rho * (1.1 if known else 2), 3), not substrate),
                 Value(0.3 if substrate else 0.5, 0.0, 1.5 if substrate else 3.0))


def set_beam(model, beam, length):
    """The angle up to which the beam is longer than the sample, from beam height and sample length in mm. A beam with sharp edges gives the value
    itself, one with soft edges a value up to 28 % larger (A. Das et al., arXiv:1804.00839), so the fit may move it a little."""
    known = model.beam > 0 and model.length > 0
    model.beam, model.length = float(beam), float(length)
    if beam > 0 and length > 0:
        v = spill_angle(beam, length)
        model.spill = Value(round(v, 3), round(0.95 * v, 3), round(min(1.3 * v, 180), 3), True)
    elif known:
        model.spill = Value(0.5, 0.0, 2.5)


def start_values(model, scan_x, scan_y, lam, tc=float("nan"), r_min=0.0, r_max=0.0):
    """Range, intensity and background that suit a measured curve"""
    y = np.maximum(scan_y, 0)
    if tc != tc:
        top = model.layers[0]
        tc = critical_angle(top.density.value, formula_of(top.material), lam)
    model.r_min = r_min or round(max(float(scan_x[0]), 0.8 * tc), 3)
    model.r_max = r_max or round(float(scan_x[-1]), 3)
    near = (scan_x >= 0.8 * tc) & (scan_x <= 1.05 * tc)
    high = float(y[near].max() if near.any() else y.max()) or 1.0
    tail = float(np.mean(y[-max(5, len(y) // 20):]))
    low = max(tail, high * 1e-9)
    model.scale = Value(high, high * 0.5, high * 8)
    model.background = Value(low / 2, low / 1000, low * 1.5)
    model.fitted, model.chi, model.notes = False, float("nan"), []
    for _, v in model.values():
        v.err = float("nan")
    return model


def new_model(materials, thicknesses=()):
    """materials: from the surface to the substrate"""
    layers = [new_layer(m, thicknesses[i] if i < len(thicknesses) else 10.0, i == len(materials) - 1) for i, m in enumerate(materials)]
    return Model(layers, Value(1, 0.5, 8), Value(1e-6, 1e-9, 1e-5), Value(0.5, 0.0, 2.5), Value(0.02, 0.0, 0.1), Value(0, -0.1, 0.1, False))


def to_json(model):
    return json.dumps(asdict(model), ensure_ascii=False, indent=1)


def from_json(text):
    try:
        d = json.loads(text)
        d["layers"] = [Layer(v["material"], *(Value(**v[k]) for k in ("thickness", "density", "roughness"))) for v in d["layers"]]
        for k in ("scale", "background", "spill", "width", "zero"):
            d[k] = Value(**d[k])
        model = Model(**d)
        for layer in model.layers:
            parse_formula(formula_of(layer.material))
        assert len(model.layers) >= 1
        return model
    except (KeyError, TypeError, ValueError, AssertionError, AttributeError):
        raise ValueError("This is not an XView layer model.") from None


MODEL_HEADS = ("Layer", "Material", "Thickness (nm)", "± (nm)", "Density (g/cm³)", "± (g/cm³)", "Roughness (nm)", "± (nm)")


def model_rows(model):
    """One row per layer, in the order of MODEL_HEADS"""
    n = len(model.layers)
    return [["Substrate" if i == n - 1 else str(i + 1), v.material, *((None, None) if i == n - 1 else (v.thickness.value, v.thickness.err)),
             v.density.value, v.density.err, v.roughness.value, v.roughness.err] for i, v in enumerate(model.layers)]


def save_models(items, path):
    """items: [(name of the measurement, model), ...]"""
    def text(v):
        return "" if v is None or v != v else f"{v:.5g}" if isinstance(v, float) else v
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Measurement", *MODEL_HEADS, "Deviation of the fit", "Resolution (° 2θ)", "2θ shift (°)", "Range of the fit (° 2θ)", "Notes"])
        for name, m in items:
            for row in model_rows(m):
                w.writerow([name, *map(text, row), text(m.chi), text(m.width.value), text(m.zero.value), f"{m.r_min:g} to {m.r_max:g}", " ".join(m.notes)])


def density_profile(model, points=600):
    """(depth in nm from the surface, density in g/cm³). The roughness blurs every step."""
    from math import erf
    edges = np.concatenate([[0], np.cumsum([v.thickness.value for v in model.layers[:-1]])])
    margin = max(3.0, 4 * max(v.roughness.value for v in model.layers), 0.08 * edges[-1])
    z = np.linspace(-margin, edges[-1] + margin, points)
    rho, last = np.zeros(points), 0.0
    for edge, layer in zip(edges, model.layers):
        s = max(layer.roughness.value, 1e-3)
        rho += (layer.density.value - last) * np.array([0.5 * (1 + erf(v)) for v in (z - edge) / (s * 2 ** 0.5)])
        last = layer.density.value
    return z, rho
