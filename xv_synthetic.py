# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Made-up curves for the self test, the tests and the pictures of the manual. Nothing here was measured, and the program does not offer them."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from xv_core import CU_KA1, profile
from xv_model import optics, parratt


def reflectivity(two_theta, layers, substrate, lam=CU_KA1):
    """layers from the top: (formula, g/cm³, nm, roughness in nm)"""
    rows = [*layers, (*substrate[:2], 0, substrate[2])]
    op = np.array([np.array(optics(f, lam)) * rho for f, rho, _, _ in rows])
    return parratt(np.asarray(two_theta), lam, op[None, :, 0], op[None, :, 1], np.array([[v[2] for v in layers]]), np.array([[v[3] for v in rows]]))[0]


def turn(x, first, count, width, heights, eta=0.3):
    """Peaks evenly spaced in φ"""
    return sum(h * profile((x - first - i * 360 / count + 180) % 360 - 180, 0, width, eta) for i, h in zip(range(count), heights))


def curves():
    """{name: (axis, angle, mean counts, random seed)}"""
    out = {}
    x = np.arange(30, 46, 0.01)
    for name, peak, height, seed in (("XRD_A", 34.40, 7300, 21), ("XRD_B", 34.18, 2600, 22), ("XRD_C", 33.79, 5100, 23)):
        y = 2 + 14 * np.exp(-(x - 30) / 6) + height * profile(x, peak, 0.31, 0.55)
        y += 1.4e5 * profile(x, 42.91, 0.045, 0.4) + 45 * profile(x, 42.5, 1.1, 0.4)
        out[name] = "2Theta", x, y, seed
    x = np.arange(0.2, 6, 0.01)
    foot = np.minimum(1, np.sin(np.radians(x / 2)) / np.sin(np.radians(0.16)))
    for name, layers, seed in (("XRR_A", [("ZnO", 5.5, 24.0, 0.45)], 24), ("XRR_B", [("ZnO", 5.5, 38.0, 0.35)], 25),
                               ("XRR_stack", [("MgO", 3.5, 33.0, 0.5), ("ZnO", 5.5, 14.0, 0.4)], 26)):
        out[name] = "2Theta", x, 1.6e6 * foot * reflectivity(x, layers, ("Si", 2.329, 0.3)) + 2, seed
    x = np.arange(13, 23, 0.02)
    for name, w, h, seed in (("RC_A", 0.85, 3900, 27), ("RC_B", 1.45, 6100, 28), ("RC_C", 2.2, 2300, 29)):
        out[name] = "Omega", x, 45 + h * profile(x, 17.2 + 0.01 * (seed - 27), w, 0.25), seed
    x = np.arange(0, 360.01, 0.05)
    out["Layer_A_phi"] = "Phi", x, 0.1 + turn(x, 68, 4, 2.6, (31, 26, 34, 24)), 30
    out["Layer_B_phi"] = "Phi", x, 0.1 + turn(x, 23, 4, 1.4, (88, 71, 80, 93)), 31
    out["Substrate_phi"] = "Phi", x, 0.2 + turn(x, 23, 4, 0.2, (3100, 3600, 2900, 3300)), 32
    return out


def write(folder):
    """Writes every curve as a text file. Returns the paths"""
    files = []
    for name, (axis, x, y, seed) in curves().items():
        n = np.random.default_rng(seed).poisson(y)
        p = Path(folder) / f"{name}.txt"
        p.write_text(f"# Made-up data, not a measurement\n# Wavelength = {CU_KA1}\n# {axis} (deg)\tIntensity (counts)\n"
                     + "".join(f"{a:.4f}\t{b}\n" for a, b in zip(x, n)), encoding="utf-8")
        files.append(p)
    return files
