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
                     process, reference_lines, Smoothing, area_between)
import xv_model as xm      # noqa: E402
import xv_phi      # noqa: E402
import xv_report      # noqa: E402
import xv_rocking      # noqa: E402
import xv_synthetic      # noqa: E402
from xv_read import DataError, load_file      # noqa: E402

X = 30 + np.arange(501) * 0.02
Y = np.round(20 + 5000 * np.exp(-4 * np.log(2) * ((X - 36) / 0.3) ** 2))


def demo(name):
    """A made-up curve, read back from a text file"""
    with tempfile.TemporaryDirectory() as d:
        return next(load_file(p)[0] for p in xv_synthetic.write(d) if p.stem == name)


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
        self.assertEqual([demo(n).kind for n in ("XRD_A", "XRR_A", "RC_A", "Layer_B_phi")], ["XRD", "XRR", "RC", "PHI"])


class Analysis(unittest.TestCase):
    def test_xrd(self):
        r = process(demo("XRD_A"), opt=Options(refs=tuple(reference_lines(["ZnO", "MgO"]))))
        self.assertTrue(any(p.ref.startswith("ZnO 002") for p in r.peaks))
        r = process(demo("XRD_B"), opt=Options(align=42.92))
        self.assertTrue(any(abs(p.x - 42.92) < 2e-3 for p in r.peaks))

    def test_reference_lines_need_a_peak(self):
        refs = tuple(reference_lines(["ZnO", "MgO", "Si (111)", "TiN"]))
        self.assertCountEqual([t for t, _ in process(demo("XRD_A"), opt=Options(refs=refs)).lines], ["ZnO 002", "MgO 200"])
        self.assertEqual([t for t, _ in process(demo("XRD_C"), opt=Options(refs=refs)).lines], ["MgO 200"])         # 0.6° away from ZnO
        self.assertIn("ZnO 002", [t for t, _ in process(demo("XRD_C"), opt=Options(refs=refs, ref_near=0.8)).lines])

    def test_weak_film_peak(self):
        rng, s = np.random.default_rng(3), demo("XRD_A")
        x = s.x
        s.y = rng.poisson(1 + 2.5e5 / (1 + ((x - 41.68) / 0.015) ** 2) + 12 * np.exp(-4 * np.log(2) * ((x - 36.1) / 0.4) ** 2)).astype(float)
        self.assertEqual([round(p.x, 0) for p in process(s).peaks], [36, 42])
        s.y = rng.poisson(np.full(len(x), 5.0)).astype(float)
        self.assertEqual(process(s).peaks, [])

    def test_smoothing(self):
        s = demo("XRD_B")
        plain = process(s)
        for method in ("mean", "sg", "gauss"):
            r = process(s, opt=Options(smooth={"XRD": Smoothing(method, 15)}))
            np.testing.assert_array_equal(r.y, plain.y)                       # the measured points stay
            self.assertEqual([p.x for p in r.peaks], [p.x for p in plain.peaks])
            quiet = s.x < 33
            self.assertLess(np.diff(r.smooth[quiet]).std(), 0.5 * np.diff(r.y[quiet]).std())
            r = process(s, opt=Options(smooth={"XRD": Smoothing(method, 15, True)}))
            self.assertEqual(len(r.peaks), len(plain.peaks))                  # no peaks made of noise
            self.assertTrue(any("smoothed" in n for n in r.notes))

    def test_area(self):
        x = np.linspace(0, 10, 1001)
        area, top, center, height = area_between(x, 3 + x + 100 * np.exp(-4 * np.log(2) * (x - 5) ** 2), 1, 9)
        self.assertAlmostEqual(area, 100 * np.sqrt(np.pi / np.log(2)) / 2, delta=0.05)
        self.assertAlmostEqual(center, 5, 2)
        self.assertIsNone(area_between(x, x, 4, 4.01))

    def test_phi(self):
        a, t, s = (process(demo(n)) for n in ("Layer_A_phi", "Layer_B_phi", "Substrate_phi"))
        self.assertEqual([len(r.peaks) for r in (a, t, s)], [4, 4, 4])
        self.assertAlmostEqual(np.median([p.fwhm for p in a.peaks]), 2.6, delta=0.2)
        self.assertAlmostEqual(xv_phi.rotation(a, s)[0], 45, delta=0.1)
        self.assertAlmostEqual(xv_phi.rotation(t, s)[0], 0, delta=0.1)
        scan = demo("Layer_B_phi")
        scan.y = np.r_[np.roll(scan.y[:-1], -460), 0]                          # first peak at 0°
        scan.y[-1] = scan.y[0]
        self.assertEqual(len(process(scan).peaks), 4)

    def test_xrr(self):
        for name, t in (("XRR_A", 24), ("XRR_B", 38)):
            self.assertAlmostEqual(process(demo(name)).thickness[0] / t, 1, delta=0.01)
            self.assertEqual(len(process(demo(name)).thickness), 1)          # not twice the thickness as well
        found = process(demo("XRR_stack")).thickness
        for t in (33, 47, 14):
            self.assertLess(min(abs(v - t) for v in found), 0.6)

    def test_rocking(self):
        for name, w in (("RC_A", 0.85), ("RC_B", 1.45), ("RC_C", 2.2)):
            r = process(demo(name))
            self.assertAlmostEqual(r.params["fwhm"] / w, 1, delta=0.02)
            self.assertGreater(r.params["r2"], 0.99)

    def test_rocking_functions(self):
        s = demo("RC_A")
        for shape in xv_rocking.FUNCTIONS:
            self.assertAlmostEqual(process(s, opt=Options(rc_shape=shape)).params["fwhm"] / 0.85, 1, delta=0.15)
        fixed = xv_rocking.Setup("pv", 1, False, {"FWHM": (False, 1.0, None, None)})
        self.assertEqual(process(s, setup=fixed).params["fwhm"], 1.0)
        f = process(s).params["fit"]
        self.assertIn(xv_rocking.compare(f.x, f.y, [q[:3] for q in f.parts()], False)[0].shape, ("pv", "split"))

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
        model = xm.new_model(["MgO", "ZnO", "Si (100)"], [31, 16])
        xm.start_values(model, s.x, s.y, CU_KA1)
        for _ in xm.fit(xm.Problem(model, s.x, s.y, CU_KA1), runs=2):
            pass
        film, lower = model.layers[:2]
        self.assertAlmostEqual(film.thickness.value, 33, delta=0.2)
        self.assertAlmostEqual(lower.thickness.value, 14, delta=0.2)
        self.assertAlmostEqual(film.density.value, 3.5, delta=0.07)
        self.assertAlmostEqual(lower.density.value, 5.5, delta=0.1)
        self.assertAlmostEqual(film.roughness.value, 0.5, delta=0.05)
        self.assertLess(model.chi, 1.2)
        self.assertEqual(xm.to_json(xm.from_json(xm.to_json(model))), xm.to_json(model))
        r = process(s)
        r.model, r.fits = model, [(s.x, xm.Problem(model, s.x, s.y, CU_KA1).curve(s.x))]
        with tempfile.TemporaryDirectory() as d:
            names = {Path(f).name for f in xv_report.save_report(Path(d) / "report", "Stack", s, r, CU_KA1, "XView", {})}
            self.assertTrue({"XRR_report.pdf", "XRR_report.html", "Layers.csv", "Measured.txt", "Calculated.txt", "Model.json"} <= names, names)
        with self.assertRaises(ValueError):
            xm.from_json("{}")

    def test_formulas(self):
        self.assertAlmostEqual(d_of(angle_of(2.491, CU_KA1), CU_KA1), 2.491, 9)
        tc = critical_angle(3.26, "AlN", CU_KA1)
        self.assertAlmostEqual(mass_density(electron_density(tc, CU_KA1), "AlN"), 3.26, 6)
        self.assertEqual([t for t, _ in own_lines("35.9 AlScN 002; 41.68 Al2O3 006")], ["AlScN 002", "Al2O3 006"])


class Program(unittest.TestCase):
    def test_new_version(self):
        import app
        page = f"{app.SOURCE}/releases/download/v99.0/XView_99.0_Setup.exe"
        files = [{"name": "XView_99.0_Setup.exe", "state": "uploaded", "browser_download_url": page}]
        self.assertEqual(app.newer_version([{"tag_name": "v99.0", "assets": files}])[0], "v99.0")
        self.assertIsNone(app.newer_version([{"tag_name": "v99.0", "assets": []}]))                  # still being built
        self.assertIsNone(app.newer_version([{"tag_name": "v" + app.VERSION, "assets": files}]))
        files[0]["browser_download_url"] = "https://example.com/XView_99.0_Setup.exe"
        self.assertIsNone(app.newer_version([{"tag_name": "v99.0", "assets": files}]))               # only from the XView page

    def test_everything(self):
        import subprocess
        p = subprocess.run([sys.executable, str(ROOT / "app.py"), "--selftest"], capture_output=True, text=True, cwd=tempfile.gettempdir())
        self.assertEqual(p.returncode, 0, p.stderr)


if __name__ == "__main__":
    unittest.main()
