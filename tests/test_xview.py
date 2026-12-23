# SPDX-License-Identifier: GPL-3.0-only
"""Run with: python -m unittest discover -s tests"""
import os
import struct
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

import numpy as np

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from xv_core import (CU_KA1, Options, angle_of, critical_angle, d_of, electron_density, mass_density, own_lines,      # noqa: E402
                     process, reference_lines)
import xv_model as xm      # noqa: E402
from xv_read import DataError, load_file      # noqa: E402

X = 30 + np.arange(501) * 0.02
Y = np.round(20 + 5000 * np.exp(-4 * np.log(2) * ((X - 36) / 0.3) ** 2))


def demo(name):
    return load_file(ROOT / "demo" / f"demo_synthetic_{name}.txt")[0]


class Reading(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.dir = Path(d.name)

    def write(self, name, data):
        p = self.dir / name
        p.write_bytes(data if isinstance(data, bytes) else data.encode("utf-8"))
        return p

    def check(self, path, lam=None, axis="2T"):
        s = load_file(path)[0]
        np.testing.assert_allclose(s.x, X, atol=1e-4)
        np.testing.assert_allclose(s.y, Y, atol=0.01)
        self.assertIn(s.axis, (axis, ""))             # "" = the file does not say it
        self.assertEqual(s.kind, "XRD")
        if lam:
            self.assertAlmostEqual(s.lam, lam, 4)
        return s

    def test_text(self):
        for sep in (" ", "\t", ",", ";"):
            self.check(self.write("a.xy", "\n".join(f"{a:.4f}{sep}{b:.1f}" for a, b in zip(X, Y))))

    def test_decimal_comma_and_utf16(self):
        text = "Winkel\tIntensität\n" + "\n".join(f"{a:.4f}\t{b:.1f}".replace(".", ",") for a, b in zip(X, Y))
        self.check(self.write("a.txt", text))
        self.check(self.write("b.txt", text.encode("utf-16")))
        self.check(self.write("c.txt", text.encode("utf-16-le")))

    def test_rigaku_asc(self):
        head = "*TYPE\t=  Raw\n*CLASS\t=  ASCII CLASS\n*SCAN_AXIS\t=  2Theta/Omega\n*WAVE_LENGTH1\t=  1.54059\n*YUNIT\t=  counts\n*SPEED_DIM\t=  sec./step\n"
        rows = "\n".join(", ".join(f"{v:g}" for v in Y[i:i + 4]) for i in range(0, len(Y), 4))
        part = f"*BEGIN\n*GROUP\t=  0\n*START\t=  30\n*STOP\t=  40\n*STEP\t=  0.02\n*SPEED\t=  0.5\n*COUNT\t=  {len(Y)}\n{rows}\n*END\n"
        s = self.check(self.write("a.asc", head + part + "*EOF\n"), 1.54059)
        self.assertEqual((s.time, s.unit), (0.5, "counts"))
        self.assertEqual(len(load_file(self.write("b.asc", head + part + part + "*EOF\n"))), 2)

    def test_rigaku_ras(self):
        text = ('*RAS_DATA_START\n*RAS_HEADER_START\n*MEAS_SCAN_AXIS_X "TwoThetaOmega"\n*HW_XG_WAVE_LENGTH_ALPHA1 "1.540593"\n'
                '*MEAS_SCAN_UNIT_Y "counts"\n*RAS_HEADER_END\n*RAS_INT_START\n'
                + "\n".join(f"{a:.4f} {b / 2:.4f} 2.0000" for a, b in zip(X, Y)) + "\n*RAS_INT_END\n*RAS_DATA_END\n")
        self.check(self.write("a.ras", text), CU_KA1)

    def test_xrdml(self):
        text = ('<?xml version="1.0"?><xrdMeasurements xmlns="http://www.xrdml.com/XRDMeasurement/1.5"><xrdMeasurement><usedWavelength>'
                '<kAlpha1 unit="Angstrom">1.5405980</kAlpha1></usedWavelength><scan scanAxis="2Theta-Omega" status="Completed"><dataPoints>'
                '<positions axis="2Theta" unit="deg"><startPosition>30</startPosition><endPosition>40</endPosition></positions>'
                '<commonCountingTime unit="seconds">1</commonCountingTime>'
                f'<intensities unit="counts">{" ".join(f"{v:g}" for v in Y)}</intensities></dataPoints></scan></xrdMeasurement></xrdMeasurements>')
        self.check(self.write("a.xrdml", text), 1.540598)

    def test_uxd(self):
        text = "; comment\n_WL1=1.540600\n_DRIVE='COUPLED'\n_STEPTIME=1\n_STEPSIZE=0.02\n_START=30\n_2THETACOUNTS\n" + \
            "\n".join(f"{a:.4f} {b:g}" for a, b in zip(X, Y))
        self.check(self.write("a.uxd", text), 1.5406)

    def test_bad_files(self):
        with zipfile.ZipFile(self.dir / "x.brml", "w") as z:
            z.writestr("other.txt", "nothing")
        for p in (self.write("empty.txt", ""), self.write("words.txt", "just some words\nand more"),
                  self.write("junk.raw", struct.pack("<40I", *range(40))), self.dir / "x.brml"):
            with self.assertRaises(DataError, msg=p.name):
                load_file(p)

    def test_types(self):
        self.assertEqual([demo(n).kind for n in ("XRD_A", "XRR_20nm", "RC_A")], ["XRD", "XRR", "RC"])


class Analysis(unittest.TestCase):
    def test_xrd(self):
        r = process(demo("XRD_A"), opt=Options(refs=tuple(reference_lines(["AlN", "Al₂O₃ (sapphire)"]))))
        self.assertTrue(any(p.ref.startswith("AlN 002") for p in r.peaks))
        r = process(demo("XRD_B"), opt=Options(align=41.68))
        self.assertTrue(any(abs(p.x - 41.68) < 2e-3 for p in r.peaks))

    def test_xrr(self):
        for name, t in (("XRR_20nm", 20), ("XRR_35nm", 35)):
            self.assertAlmostEqual(process(demo(name)).thickness[0] / t, 1, delta=0.01)
        found = process(demo("XRR_stack")).thickness
        for t in (45, 57, 12):
            self.assertLess(min(abs(v - t) for v in found), 0.6)

    def test_rocking(self):
        for name, w in (("RC_A", 1.2), ("RC_B", 1.9), ("RC_C", 2.6)):
            r = process(demo(name))
            self.assertAlmostEqual(r.params["fwhm"] / w, 1, delta=0.02)
            self.assertGreater(r.params["r2"], 0.99)

    def test_two_peaks(self):
        rng, s = np.random.default_rng(1), demo("RC_A")
        x = s.x
        bell = lambda c, w, h: h * np.exp(-4 * np.log(2) * ((x - c) / w) ** 2)      # noqa: E731
        s.y = rng.poisson(20 + bell(18, 2, 2000) + bell(18.05, 0.15, 3000)).astype(float)
        w = sorted(p.fwhm for p in process(s, opt=Options(rc_peaks=2)).peaks)
        self.assertAlmostEqual(w[0], 0.15, delta=0.01)
        self.assertAlmostEqual(w[1], 2, delta=0.05)
        s.y = rng.poisson(20 + bell(18, 2, 80)).astype(float)
        self.assertEqual(len(process(s, opt=Options(rc_peaks=2)).peaks), 1)          # noise is not a second peak

    def test_reflectivity(self):
        """One interface: Fresnel's formula with the Nevot-Croce factor"""
        x = np.linspace(0.3, 5, 50)
        d, b = np.array(xm.optics("Si (100)", CU_KA1)) * 2.329
        self.assertAlmostEqual(d * 1e6, 7.57, delta=0.03)
        k = 2 * np.pi / (CU_KA1 / 10) * np.sin(np.radians(x / 2))
        t = np.sqrt(k ** 2 - (2 * np.pi / (CU_KA1 / 10)) ** 2 * (2 * d - 2j * b))
        want = np.abs((k - t) / (k + t) * np.exp(-2 * k * t * 0.4 ** 2)) ** 2
        got = xm.parratt(x, CU_KA1, np.array([[d]]), np.array([[b]]), np.zeros((1, 0)), np.array([[0.4]]))[0]
        np.testing.assert_allclose(got, want, rtol=1e-9)
        same = xm.parratt(x, CU_KA1, np.array([[d, d]]), np.array([[b, b]]), np.array([[20.0]]), np.array([[0.4, 0.0]]))[0]
        np.testing.assert_allclose(same, want, rtol=1e-9)                 # Si on Si is Si

    def test_layer_model(self):
        s = demo("XRR_stack")
        model = xm.new_model(["Al0.7Sc0.3N", "TiN", "Sapphire (0006)"], [38, 15])
        xm.start_values(model, s.x, s.y, CU_KA1)
        for _ in xm.fit(xm.Problem(model, s.x, s.y, CU_KA1), runs=2):
            pass
        film, tin = model.layers[:2]
        self.assertAlmostEqual(film.thickness.value, 45, delta=0.2)
        self.assertAlmostEqual(tin.thickness.value, 12, delta=0.2)
        self.assertAlmostEqual(film.density.value, 3.4, delta=0.07)
        self.assertAlmostEqual(tin.density.value, 5.3, delta=0.1)
        self.assertAlmostEqual(film.roughness.value, 0.5, delta=0.05)
        self.assertLess(model.chi, 1.2)
        self.assertEqual(xm.to_json(xm.from_json(xm.to_json(model))), xm.to_json(model))
        with self.assertRaises(ValueError):
            xm.from_json("{}")

    def test_formulas(self):
        self.assertAlmostEqual(d_of(angle_of(2.491, CU_KA1), CU_KA1), 2.491, 9)
        tc = critical_angle(3.26, "AlN", CU_KA1)
        self.assertAlmostEqual(mass_density(electron_density(tc, CU_KA1), "AlN"), 3.26, 6)
        self.assertEqual([t for t, _ in own_lines("35.9 AlScN 002; 41.68 Al2O3 006")], ["AlScN 002", "Al2O3 006"])


class Program(unittest.TestCase):
    def test_everything(self):
        import subprocess
        p = subprocess.run([sys.executable, str(ROOT / "app.py"), "--selftest"], capture_output=True, text=True, cwd=tempfile.gettempdir())
        self.assertEqual(p.returncode, 0, p.stderr)


if __name__ == "__main__":
    unittest.main()
