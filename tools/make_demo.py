# SPDX-License-Identifier: GPL-3.0-only
"""Makes the synthetic demo files. Nothing in them was measured."""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from xv_core import CU_KA1, profile  # noqa: E402
from xv_model import optics, parratt  # noqa: E402


def reflectivity(two_theta, layers, substrate, lam=CU_KA1):
    """layers from the top: (formula, g/cm³, nm, roughness in nm)"""
    rows = [*layers, (*substrate[:2], 0, substrate[2])]
    op = np.array([np.array(optics(f, lam)) * rho for f, rho, _, _ in rows])
    return parratt(np.asarray(two_theta), lam, op[None, :, 0], op[None, :, 1], np.array([[v[2] for v in layers]]), np.array([[v[3] for v in rows]]))[0]


def write(name, axis, x, y, seed):
    y = np.random.default_rng(seed).poisson(y)
    (ROOT / "demo" / f"demo_synthetic_{name}.txt").write_text(
        f"# Synthetic demo data of XView, not a measurement\n# Wavelength = {CU_KA1}\n# {axis} (deg)\tIntensity (counts)\n"
        + "".join(f"{a:.4f}\t{b}\n" for a, b in zip(x, y)), encoding="utf-8")


def main():
    (ROOT / "demo").mkdir(exist_ok=True)
    x = np.arange(30, 45, 0.01)
    for name, peak, height, seed in (("XRD_A", 36.06, 9000, 1), ("XRD_B", 35.82, 4200, 2), ("XRD_C", 35.55, 1500, 3)):
        y = 4 + 25 * np.exp(-(x - 30) / 5) + height * profile(x, peak, 0.24, 0.4) + 260 * profile(x, 36.75, 0.55, 0.3)
        y += 2.5e5 * profile(x, 41.675, 0.03, 0.5) + 400 * profile(x, 42.6, 0.6, 0.4)
        write(name, "2Theta", x, y, seed)
    x = np.arange(0.2, 6, 0.01)
    foot = np.minimum(1, np.sin(np.radians(x / 2)) / np.sin(np.radians(0.18)))
    for name, layers, seed in (("XRR_20nm", [("Al0.7Sc0.3N", 3.4, 20.0, 0.4)], 4), ("XRR_35nm", [("Al0.7Sc0.3N", 3.4, 35.0, 0.5)], 5),
                               ("XRR_stack", [("Al0.7Sc0.3N", 3.4, 45.0, 0.5), ("TiN", 5.3, 12.0, 0.4)], 6)):
        write(name, "2Theta", x, 2e6 * foot * reflectivity(x, layers, ("Al2O3", 3.98, 0.25)) + 2, seed)
    x = np.arange(13, 23, 0.02)
    for name, w, h, seed in (("RC_A", 1.2, 5200, 7), ("RC_B", 1.9, 3400, 8), ("RC_C", 2.6, 1800, 9)):
        write(name, "Omega", x, 30 + h * profile(x, 18.0 + 0.03 * seed, w, 0.35), seed)


if __name__ == "__main__":
    main()
