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
sys.path[:0] = [str(ROOT), str(ROOT / "tests")]
import made_up      # noqa: E402
from xv_core import (CU_KA1, Options, angle_of, critical_angle, d_of, electron_density, mass_density, own_lines,      # noqa: E402
                     process, reference_lines, Smoothing, area_between)
import xv_cif      # noqa: E402
import xv_model as xm      # noqa: E402
import xv_phi      # noqa: E402
import xv_report      # noqa: E402
import xv_rocking      # noqa: E402
import xv_zscan      # noqa: E402
from xv_read import DataError, Scan, load_file      # noqa: E402

X = 30 + np.arange(501) * 0.02
Y = np.round(20 + 5000 * np.exp(-4 * np.log(2) * ((X - 36) / 0.3) ** 2))


def demo(name):
    """A made-up curve, read back from a text file"""
    with tempfile.TemporaryDirectory() as d:
        return next(load_file(p)[0] for p in made_up.write(d) if p.stem == name)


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

    def test_check_of_a_model(self):
        """A layer missing on top makes the film too thick. The check has to say so"""
        rng, x = np.random.default_rng(4), np.arange(0.2, 5, 0.01)
        y = rng.poisson(3e6 * made_up.reflectivity(x, [("MgO", 3.0, 2.5, 0.4), ("ZnO", 5.5, 30.0, 0.4)], ("Si", 2.329, 0.3)) + 3).astype(float)
        model = xm.new_model(["ZnO", "Si (100)"], [31])
        xm.start_values(model, x, y, CU_KA1)
        for _ in xm.fit(xm.Problem(model, x, y, CU_KA1), runs=2):
            pass
        before, noise = model.layers[0].thickness.value, model.layers[0].density.err
        steps = xm.check(model, x, y, CU_KA1)
        while True:
            try:
                next(steps)
            except StopIteration as end:
                said, covered = end.value
                break
        self.assertTrue(model.checked)
        self.assertAlmostEqual(model.layers[0].thickness.value, before, 2)
        self.assertGreater(model.layers[0].density.err, noise)
        self.assertIn("surface layer", " ".join(said))
        self.assertEqual(xm.compare_fringes(model, [before]), "")
        self.assertIn("fringes alone", xm.compare_fringes(model, [before * 1.4]))
        self.assertEqual(xm.surface_material(xm.new_model(["Ga0.4In0.6N", "Si"], [30])), "In2O3")

    def test_late_start_of_a_scan(self):
        x = np.arange(0.2, 5, 0.01)
        y = 1e6 * made_up.reflectivity(x, [("ZnO", 5.5, 30.0, 0.4)], ("Si", 2.329, 0.3)) + 3
        for first, late in ((0, False), (45, True)):
            r = process(Scan(Path("a.txt"), "a", x[first:], y[first:]), kind="XRR", lam=CU_KA1)
            self.assertEqual("Start the next one at" in " ".join(r.notes), late)

    def test_formulas(self):
        self.assertAlmostEqual(d_of(angle_of(2.491, CU_KA1), CU_KA1), 2.491, 9)
        tc = critical_angle(3.26, "AlN", CU_KA1)
        self.assertAlmostEqual(mass_density(electron_density(tc, CU_KA1), "AlN"), 3.26, 6)
        self.assertEqual([t for t, _ in own_lines("35.9 AlScN 002; 41.68 Al2O3 006")], ["AlScN 002", "Al2O3 006"])


ROCK_SALT = [f"{s[0]}{p[0]}+{t[0]},{s[1]}{p[1]}+{t[1]},{s[2]}{p[2]}+{t[2]}" for p in ("xyz", "yzx", "zxy", "yxz", "xzy", "zyx")
             for s in [(a, b, c) for a in ("", "-") for b in ("", "-") for c in ("", "-")] for t in ((0, 0, 0), (0, "1/2", "1/2"), ("1/2", 0, "1/2"), ("1/2", "1/2", 0))]


def cif(a, sites, ops):
    return ("data_x\n_cell_length_a %s(3)\n_cell_length_b %s\n_cell_length_c %s # Å\n_cell_angle_gamma 90.0\nloop_\n_symmetry_equiv_pos_as_xyz\n%s"
            "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_B_iso_or_equiv\n%s"
            % (a, a, a, "".join(f"'{o}'\n" for o in ops), "".join(f"{s}\n" for s in sites)))


class Crystals(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.file = Path(d.name) / "a.cif"
        self.file.write_text(cif("4.2112", ("Mg1 Mg2+ 0 0 0 0.3", "O1 O2- .5 .5 .5 0.4"), ROCK_SALT), encoding="utf-8")

    def test_powder(self):
        c, = xv_cif.load_cif(self.file)
        self.assertEqual((len(c.atoms), c.cell[0]), (8, 4.2112))
        lines = xv_cif.powder(c, CU_KA1, 20, 80)
        self.assertEqual([xv_cif.text_of(q.hkl[0]) for q in lines], ["111", "200", "220", "311", "222"])          # no mixed planes
        for q, x, s in zip(lines, (36.94, 42.92, 62.30, 74.69, 78.63), (10, 100, 52, 4, 15)):                     # known pattern of MgO
            self.assertAlmostEqual(q.two_theta, x, delta=0.02)
            self.assertAlmostEqual(q.strength, s, delta=5)
        self.assertEqual({xv_cif.text_of(h) for h in xv_cif.powder(c, CU_KA1, 90, 180)[0].hkl}, {"400"})

    def test_film_and_fit(self):
        c, = xv_cif.load_cif(self.file)
        self.assertEqual([q.hkl[0] for q in xv_cif.film(c, CU_KA1, (1, 1, 1), 20, 90)], [(1, 1, 1), (2, 2, 2)])
        self.assertAlmostEqual(xv_cif.film(c, CU_KA1, (0, 0, 1), 20, 90, 1.01)[0].d, 4.2112 * 1.01 / 2, 6)
        real = xv_cif.Crystal(c.path, "", (4.25,) * 3 + (90,) * 3, c.atoms, turns=c.turns)
        peaks = [(q.hkl[0], q.two_theta) for q in xv_cif.powder(real, CU_KA1, 20, 80)]
        cell, _, fitted = xv_cif.fit_cell(c, peaks, CU_KA1)
        self.assertAlmostEqual(cell[2], 4.25, 6)
        self.assertEqual(xv_cif.planes("(0001)"), (0, 0, 1))
        self.assertEqual(xv_cif.planes("1 1 -2 0"), (1, 1, 0))
        self.assertIsNone(xv_cif.planes("film"))

    def test_bad_files(self):
        for text in ("hello", "data_x\n_cell_length_a 3\n", cif("4", ("Qq1 ? 0 0 0 1",), ["x,y,z"]), cif("4", ("Mg1 Mg 0 0 0 1",), ["x,y"])):
            self.file.write_text(text, encoding="utf-8")
            with self.assertRaises(DataError):
                xv_cif.load_cif(self.file)

    def test_z_scan(self):
        rng, x = np.random.default_rng(1), np.arange(-1, 1.001, 0.01)
        r = xv_zscan.analyze(x, rng.poisson(5e4 * (1 - xv_zscan.step(x, -0.6, 0.1, 0.01))))
        self.assertEqual(r.kind, "stairs")
        self.assertAlmostEqual(r.z, -0.6, delta=0.003)
        self.assertAlmostEqual(r.height, 0.1, delta=0.006)
        r = xv_zscan.analyze(x, rng.poisson(2000 * np.exp(-((x - 0.12) / 0.3) ** 4) + 20))
        self.assertEqual(r.kind, "hill")
        self.assertAlmostEqual(r.z, 0.12, delta=0.03)
        self.assertAlmostEqual(xv_zscan.spill_angle(0.1, 10), 1.146, 3)

    def test_z_scan_of_a_small_sample(self):
        """Two falls: the sample covers half of the beam, the holder the rest. The first one counts, also when intensity comes back at the end"""
        rng, x = np.random.default_rng(2), np.arange(-1, 1.001, 0.005)
        step = xv_zscan.step
        y = (3400 - 1700 * step(x, -0.5, 0.11, 0.012) + 500 * np.exp(-np.clip(-x, 0, 9) / 0.12) * step(x, -0.45, 0.1, 0.03)) * (1 - 0.95 * step(x, 0.12, 0.11, 0.015))
        for back in (0, 1400):
            r = xv_zscan.analyze(x, rng.poisson(y + back * step(x, 0.64, 0.1, 0.02)))
            self.assertEqual(r.kind, "stairs")
            self.assertAlmostEqual(r.z, -0.5, delta=0.006)
            self.assertAlmostEqual(r.height, 0.11, delta=0.012)
            self.assertIn("two steps", " ".join(r.notes))
        r = xv_zscan.analyze(x, rng.poisson(y + 2800 * np.exp(-((x + 0.7) / 0.045) ** 2)))         # reflected beam before the fall
        self.assertAlmostEqual(r.z, -0.5, delta=0.01)
        self.assertNotEqual(r.height, r.height)
        self.assertIn("peak before the fall", r.notes[0])

    def test_beam_and_sample(self):
        m = xm.new_model(["ZnO", "Si (100)"], [24])
        xm.set_beam(m, 0.1, 5)
        self.assertAlmostEqual(m.spill.value, 2.292, 3)
        self.assertTrue(m.spill.lo < m.spill.value < m.spill.hi)
        again = xm.from_json(xm.to_json(m))
        self.assertEqual((again.beam, again.length), (0.1, 5))
        xm.set_beam(m, 0.1, 0)
        self.assertEqual(m.spill.hi, 2.5)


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
        with tempfile.TemporaryDirectory() as d:
            made_up.write_all(Path(d) / "test scans")
            for more in ([], [str(Path(d) / "test scans")]):
                p = subprocess.run([sys.executable, str(ROOT / "app.py"), "--selftest", *more], capture_output=True, text=True, cwd=d)
                log = Path(d) / "xview_selftest.log"
                self.assertEqual(p.returncode, 0, log.read_text(encoding="utf-8") if log.exists() else p.stderr)


class Origin(unittest.TestCase):
    """The stand-in in pretend_origin.py plays the part of Origin"""
    def send(self):
        import pretend_origin
        op = pretend_origin.load()
        if op is None:
            self.skipTest("originpro is not installed")
        op.po.Attach()
        import xv_origin
        import xv_plots as pp
        import xv_send
        with tempfile.TemporaryDirectory() as d:
            scans = [load_file(p)[0] for p in made_up.write(d) if p.stem in ("XRD_A", "XRD_B")]
        items = [(f"Film_{{{i}}}", process(s)) for i, s in enumerate(scans, 1)]
        return pretend_origin, xv_origin, pp, xv_send, op, items

    def test_a_comparison_arrives_with_data_colors_names_and_ranges(self):
        fake, xo, pp, xs, op, items = self.send()
        view = pp.View("log", offset=2, refs=(("A 1", 2.6),), all_refs=True)
        fig = pp.compare_figure(items, pp.Style(frame=True), view, [("#112233", "-"), ("#445566", "--")])
        page = xo.describe(fig, "Films", "Plot", ["Film 1", "Film 2"])
        out = xs.send({"name": "XView: Films", "pages": [page], "sheets": []}, op)
        self.assertTrue(out["ok"], out["error"] + out["log"])
        self.assertEqual(out["failed"], [], out["log"])
        graph, layer = fake.APP.Pages[-1], fake.APP.Pages[-1].Layers[0]
        self.assertAlmostEqual(graph.props["width"] / 600, 4.092, 2)
        self.assertAlmostEqual(graph.props["height"] / 600, 3.252, 2)
        self.assertEqual(layer.props["y.type"], 2)
        self.assertEqual(layer.props["y.showLabels"], 0)              # moved curves have no numbers
        self.assertAlmostEqual(layer.props["x.from"], items[0][1].x[0], 6)
        first = next(p for p in layer.DataPlots if int(p.props["color"]) == 0x1112233)
        self.assertEqual(len(first.x), len(items[0][1].x))
        self.assertEqual(next(p for p in layer.DataPlots if int(p.props["color"]) == 0x1445566).props["d"], 1)
        texts = {t.name: t.Text for t in layer.GraphObjects}
        self.assertEqual(texts["XB"], "2θ (°)")
        rows = texts["Legend"].split("\n")
        self.assertEqual([r.split(") ", 1)[1] for r in rows], ["Film\\-(1)", "Film\\-(2)"])
        self.assertIs(layer.DataPlots[int(rows[0][3]) - 1], first)

    def test_every_plot_has_the_same_format(self):
        """Frame 80 x 60 mm, titles 18 pt, numbers 12 pt, Arial, ticks inside with their real length"""
        fake, xo, pp, xs, op, items = self.send()
        st, r = pp.Style(frame=True), items[0][1]
        figs = [pp.scan_figure(r, st, pp.View(scale)) for scale in ("log", "lin", "sqrt")] + [pp.compare_figure(items, st, pp.View("log", offset=1))]
        for fig in figs:
            page = xo.describe(fig, "A", "Plot", ["A"])
            out = xs.send({"name": "A", "pages": [page], "sheets": []}, op)
            self.assertEqual((out["ok"], out["failed"]), (True, []), out["log"])
            graph, layer = fake.APP.Pages[-1], fake.APP.Pages[-1].Layers[0]
            p = layer.props
            self.assertEqual([round(p[k], 6) for k in ("unit", "width", "height", "fixed", "factor")], [4, 80, 60, 1, 1])
            self.assertAlmostEqual(p["tickL"], 4.2)
            self.assertEqual((p["x.label.pt"], p["y.label.pt"], p["x.ticks"]), (12, 12, 1))
            self.assertEqual([layer.GraphObjects(n).props["fsize"] for n in ("XB", "YL")], [18, 18])
            self.assertAlmostEqual(graph.props["height"] / 600, 3.252, 2)
            self.assertTrue(0 < p["left"] and p["left"] + p["width"] < graph.props["width"] / 600 * 25.4)

    def test_lines_and_symbols_arrive(self):
        fake, xo, pp, xs, op, items = self.send()
        for mark, kind, want in ((pp.Mark("scatter", "s", "open", size=6), "s", {"symbol.kind": 1, "kf": 1}),
                                 (pp.Mark("both", "^", "solid", size=5, every=4), "y", {"symbol.kind": 3, "kf": 0, "skip": 4, "w": 750}),
                                 (pp.Mark("both", every=1), "y", {"symbol.kind": 2, "skip": 1})):
            page = xo.describe(pp.compare_figure(items, pp.Style(frame=True, marks={"xrd": mark}), pp.View()), "A", "Plot", ["A", "B"])
            out = xs.send({"name": "A", "pages": [page], "sheets": []}, op)
            self.assertEqual((out["ok"], out["failed"]), (True, []), out["log"])
            for p in fake.APP.Pages[-1].Layers[0].DataPlots:
                self.assertEqual(({k: p.props.get(k) for k in want}, p.props["symbol.size"]), (want, mark.size))
                self.assertEqual(p.kind if isinstance(p.kind, str) else kind, kind)

    def test_zoom_and_square_root_arrive(self):
        fake, xo, pp, xs, op, items = self.send()
        fig = pp.scan_figure(items[0][1], pp.Style(), pp.View("sqrt"))
        page = xo.describe(fig, "Film", "Plot", ["Film"], [((33, 37), (0, 5000))])
        out = xs.send({"name": "Film", "pages": [page], "sheets": []}, op)
        self.assertEqual((out["ok"], out["failed"]), (True, []), out["log"])
        layer = fake.APP.Pages[-1].Layers[0]
        self.assertEqual([layer.props[k] for k in ("x.from", "x.to", "y.from", "y.to", "y.type")], [33, 37, 0, 5000, 11])
        self.assertIsNone(layer.GraphObjects("Legend"))                    # one curve needs none
        self.assertFalse([t for t in layer.GraphObjects if t.Text.startswith("42.")], "label outside the range")

    def test_legend_and_labels_keep_apart(self):
        import xv_plots as pp
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        with tempfile.TemporaryDirectory() as d:
            scans = [load_file(p)[0] for p in made_up.write(d) if p.stem.startswith("XRD_")]
        items = [(f"ZnO at {t} °C", process(s)) for t, s in zip((500, 600, 700), scans)]
        for offset in (0, 3):
            fig = pp.compare_figure(items, pp.Style(), pp.View("log", offset=offset, tags=True))
            canvas, ax = FigureCanvasAgg(fig), fig.axes[0]
            canvas.draw()
            boxes = [t.get_window_extent(canvas.get_renderer()) for t in ax.texts]
            self.assertGreater(len(boxes), 4)
            legend = ax.get_legend().get_window_extent(canvas.get_renderer())
            self.assertFalse(any(b.overlaps(legend) for b in boxes))

    def test_an_old_or_missing_origin_gives_a_clear_reason(self):
        fake, xo, pp, xs, op, items = self.send()
        fake.APP.version = 9.6
        self.assertIn("older than 2021", xs.send({"name": "", "pages": [], "sheets": []}, op)["error"])
        if sys.platform != "win32":
            self.assertIn("Windows", xs.send({"name": "", "pages": [], "sheets": []})["error"])


class Graph(unittest.TestCase):
    """The window Graph properties"""
    @classmethod
    def setUpClass(cls):
        import os
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        import app
        cls.a, cls.q = app, app.QApplication.instance() or app.QApplication([])
        cls.d = tempfile.TemporaryDirectory()
        cls.ini = str(Path(cls.d.name) / "s.ini")
        cls.w = cls.window()
        cls.w.add_files(sorted(p for p in made_up.write(cls.d.name) if not p.stem.startswith("Zscan")), remember=False)

    @classmethod
    def tearDownClass(cls):
        cls.w.close()
        cls.d.cleanup()

    @classmethod
    def window(cls):
        return cls.a.Main(cls.a.QSettings(cls.ini, cls.a.QSettings.IniFormat))

    def tab(self, key):
        self.w.tabs.setCurrentIndex([k for k, _ in self.a.TABS].index(key))
        self.w.refresh_plot()
        return [x for ax in self.w.visible_plot().fig.axes for x in ax.get_lines() if x.get_gid() == "data"]

    def test_all_files_or_one_file(self):
        g = self.w.graph
        data = self.tab("XRD")
        self.assertEqual({x.xv_symbol for x in data}, {("", "")})             # the usual look: lines
        self.w.open_graph()
        g.put(plot="both", symbol="s", fill="open")
        self.assertEqual({(x.xv_symbol, x.get_linestyle()) for x in self.tab("XRD")}, {(("s", "open"), "-")})
        g.put(each=True)
        self.assertEqual(len({x.xv_symbol for x in self.tab("XRD")}), len(data))
        self.assertEqual({x.xv_symbol for x in self.tab("XRR")}, {("", "")})  # every type has its own
        self.tab("XRD")
        g.present(0, self.w.active_kind("XRD")[1])
        g.put(plot="scatter", symbol="*")
        lines = self.tab("XRD")
        self.assertEqual(sorted(x.get_linestyle() for x in lines).count("None"), 1)
        other = self.window()                                                  # the next start
        self.assertEqual(other.marks, self.w.marks)
        other.close()
        g.curve.setCurrentIndex(0)
        g.reset()
        self.assertEqual(({x.xv_symbol for x in self.tab("XRD")}, self.w.marks, [e.mark for e in self.w.active_kind("XRD")]), ({("", "")}, {}, [{}] * len(data)))

    def test_rocking_curve_points_and_fit(self):
        self.w.files.selectRow(next(i for i, e in enumerate(self.w.entries) if e.kind == "RC"))
        self.assertEqual({x.get_linestyle() for x in self.tab("scan")}, {"None"})
        fits = [x for ax in self.w.visible_plot().fig.axes for x in ax.get_lines() if x.get_gid() is None]
        self.assertTrue(fits and all(x.get_linestyle() == "-" for x in fits))
        self.w.open_graph()
        self.assertTrue(self.w.graph.isVisible())
        self.w.graph.close()

    def test_damaged_settings_are_ignored(self):
        for text in ("", "x", "[]", '{"xrd": {"size": -3}}', '{"xrd": {"symbol": "?"}}', '{"no": {}}', '{"xrr": {"other": 1}}'):
            self.assertEqual(self.a.read_marks(text), {})

    def test_every_tab_has_the_window_and_every_symbol_can_be_drawn(self):
        for key, plot in self.w.plots.items():
            self.assertTrue(plot.bar.graph.toolTip().startswith("Graph properties"))
        for shape in (*self.a.pp.SHAPES, *self.a.pp.STROKES):
            for fill in self.a.pp.FILLS:
                self.assertFalse(self.a.symbol_icon(shape, fill).isNull())


class Setup(unittest.TestCase):
    def test_pictures_of_the_installer(self):
        from PIL import Image
        line = next(x for x in (ROOT / "XView.iss").read_text(encoding="utf-8").splitlines() if x.startswith("WizardImageFile="))
        files = [ROOT / f.replace("\\", "/") for f in line.split("=")[1].split(",")]
        self.assertEqual(len(files), 5)
        for f in files:
            with Image.open(f) as im:
                self.assertEqual((im.format, im.mode), ("BMP", "RGB"))


if __name__ == "__main__":
    unittest.main()
