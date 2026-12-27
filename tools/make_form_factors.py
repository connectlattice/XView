# SPDX-License-Identifier: GPL-3.0-only
"""Write xv_form_factors.npz: how the scattering of the neutral atoms falls with the angle. Parameters of D. Waasmaier and A. Kirfel,
Acta Cryst. A 51, 416 (1995), taken from the table in the public-domain package periodictable."""
import re
import sys
from pathlib import Path

import numpy as np
import periodictable

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from xv_core import ELEMENTS  # noqa: E402

text = (Path(periodictable.__file__).parent / "f0_WaasKirf.dat").read_text(encoding="latin-1")
out = {}
for m in re.finditer(r"^#S\s+\d+\s+(\S+)\s*$(.*?)(?=^#S|\Z)", text, re.M | re.S):
    row = [line for line in m[2].splitlines() if line.strip() and not line.startswith("#")]
    if m[1] in ELEMENTS and row:
        out[m[1]] = np.array(row[0].split(), dtype=np.float32)              # a1 to a5, c, b1 to b5
print(len(out), "elements; missing:", [e for e in ELEMENTS if e not in out])
np.savez_compressed(ROOT / "xv_form_factors.npz", **out)
