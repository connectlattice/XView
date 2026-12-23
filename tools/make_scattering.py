# SPDX-License-Identifier: GPL-3.0-only
"""Write xv_scattering.npz: f1 and f2 of the elements from 4 to 30 keV (C. T. Chantler, NIST), taken from the package xraydb."""
import sys
from pathlib import Path

import numpy as np
import xraydb

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from xv_core import ELEMENTS  # noqa: E402

out = {}
for name, (z, _) in ELEMENTS.items():
    e = np.asarray(xraydb.chantler_energies(name), float)
    e = np.unique(np.concatenate([[4000.0], e[(e > 4000) & (e < 30000)], [30000.0]]))
    out[name] = np.array([e, z + xraydb.f1_chantler(name, e), xraydb.f2_chantler(name, e)], dtype=np.float32)
np.savez_compressed(ROOT / "xv_scattering.npz", **out)
