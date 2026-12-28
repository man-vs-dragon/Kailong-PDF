"""Synthetic fixtures only. Run from the repository root with unittest discovery."""
from importlib.util import find_spec
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import _src  # noqa: F401
import gppd
import qwindows
import scatterio


class ScatteringImport(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def write(self, name, content):
        path = self.root / name
        path.write_text(content, encoding="utf-8")
        return path

    def test_probes_and_axes(self):
        neutron = scatterio.load(self.write("中子.sq", "# neutron\nQ[nm-1],S(Q)\n1,1\n2,1\n3,1\n"))
        self.assertEqual((neutron.axis, neutron.signal, neutron.probe), ("qnm", "sq", "neutron"))
        np.testing.assert_allclose(scatterio.to_q(neutron.xy[:, 0], neutron.axis), [.1, .2, .3])
        electron = scatterio.load(self.write("diffraction.fq", "# electron\n1 2\n2 4\n3 5\n"))
        self.assertEqual((electron.signal, electron.probe), ("fq", "electron"))
        powder = scatterio.load(self.write("粉末.xye", "# X-ray\n10 4 1\n20 5 1\n30 6 1\n"))
        self.assertEqual((powder.axis, powder.signal, powder.probe), ("angle", "intensity", "xray"))
        with self.assertRaises(ValueError):
            qwindows.source(powder.xy[:, :2], powder.signal)
        with self.assertRaises(ValueError):
            scatterio.to_q(powder.xy[:, 0], powder.axis)

    def test_labels_take_priority_over_notes(self):
        notes = "# neutron DIFC=1000. Correct before computing G(r).\n"
        for label, expected in (("I(Q)", "intensity"), ("S(Q)", "sq"), ("F(Q)", "fq")):
            with self.subTest(label=label):
                src = scatterio.load(self.write("谱.dat", notes + f"Q (nm⁻¹)   {label}\n1 2\n2 4\n3 6\n"))
                self.assertEqual((src.axis, src.signal), ("qnm", expected))
                np.testing.assert_allclose(scatterio.to_q(src.xy[:, 0], src.axis), [.1, .2, .3])
        rdf = scatterio.load(self.write("分布.gr", notes + "r [Å] g(r)\n1 2\n2 4\n3 6\n"))
        self.assertEqual((rdf.axis, rdf.signal), ("r", "rdf"))

    def test_units_of_axes_and_signal_are_independent(self):
        for label, expected in (("F(Q) [nm^-1]", [.2, .4, .6]), ("F(Q) [Å^-1]", [2, 4, 6])):
            with self.subTest(label=label):
                src = scatterio.load(self.write("谱.fq", f"Q [1/nm]  {label}\n1 2\n2 4\n3 6\n"))
                self.assertEqual((src.axis, src.signal), ("qnm", "fq"))
                np.testing.assert_allclose(src.xy[:, 1], expected)
        tof = scatterio.load(self.write("中子.dat", "TOF [ms] counts\n1 2\n2 4\n3 6\n"))
        np.testing.assert_allclose(tof.xy[:, 0], [1000, 2000, 3000])
        gr = scatterio.load(self.write("实空间.gr", "r [nm] G(r) [nm⁻²]\n.1 2\n.2 4\n.3 6\n"))
        np.testing.assert_allclose(gr.xy, [[1, .02], [2, .04], [3, .06]])

    @unittest.skipUnless(find_spec("h5py"), "optional NeXus reader")
    def test_nexus_declared_axis_beats_an_unrelated_coordinate(self):
        import h5py
        path = self.root / "散射.nxs"
        with h5py.File(path, "w") as f:
            g = f.create_group("entry/data")
            g.attrs.update(signal="sq", axes="x")
            g["x"] = [0., 2., 4., 6.]
            g["x"].attrs["units"] = "1/nm"
            g["tof"] = [100., 110., 120.]
            g["sq"] = [.2, .4, .6]
        src = scatterio.load(path)
        self.assertEqual((src.axis, src.signal), ("qnm", "sq"))
        np.testing.assert_allclose(scatterio.to_q(src.xy[:, 0], src.axis), [.1, .3, .5])

    @unittest.skipUnless(find_spec("h5py"), "optional NeXus reader")
    def test_event_stream_is_not_a_histogram(self):
        import h5py
        path = self.root / "事件.nxs"
        with h5py.File(path, "w") as f:
            f["entry/events/event_id"] = np.arange(16)
            f["entry/events/event_time_offset"] = np.arange(16)
        with self.assertRaisesRegex(ValueError, "事件模式"):
            scatterio.load(path)

    def test_missing_optional_reader_suggests_a_text_table(self):
        path = self.write("测试.nxs", "")
        with patch.dict(sys.modules, {"h5py": None}):
            with self.assertRaisesRegex(ValueError, "h5py.*文本表"):
                scatterio.load(path)

    def test_raw_image_needs_geometry(self):
        from PIL import Image

        path = self.root / "frame.0001"
        Image.fromarray(np.ones((26, 23), dtype=np.uint16)).save(path, format="TIFF")
        detector = scatterio.load(path)
        self.assertEqual((detector.name, detector.signal, detector.wave), ("TIFF", "intensity", None))
        with self.assertRaises(ValueError):
            scatterio.integrate(detector.image, 11, 12, 100, 0, 1)
        iq = scatterio.integrate(detector.image, 11, 12, 100, 200, 1)
        self.assertTrue((np.diff(iq[:, 0]) > 0).all())
        np.testing.assert_allclose(iq[:, 1], 1)

    def test_bank_two_correction_requires_calibration(self):
        path = self.write(
            "GPPD_BANK2_RUN42_BIN1_V.gsa",
            "GPPD Diffraction Histogram for 90-degree bank, RUN42\n"
            "BANK 2 4 4 RALF 1 2 3 0.001 FXYE\n"
            "400 20 2\n500 40 4\n700 60 6\n1000 80 8\n",
        )
        info, x, y, error = gppd.read(path)
        self.assertEqual((info["run"], info["axis"], info["rows"]), (42, "tof", 3))
        np.testing.assert_allclose(x, [450, 600, 850])
        np.testing.assert_allclose(y, .2)
        np.testing.assert_allclose(error, .02)
        with self.assertRaises(ValueError):
            gppd.relative(x, y, "tof", None, None, None, 8, 12)
        prm = self.write("仪器.prm", "INS 1 ICONS 820 0 0\nINS 2 ICONS 1000 2 1\n")
        cal = gppd.calibration(prm)
        self.assertEqual(cal, (1000, 2, 1))
        reciprocal = gppd.relative(x, y, "tof", *cal, 8, 12)
        np.testing.assert_allclose(reciprocal[:, 1], 0, atol=1e-12)
        with self.assertRaises(ValueError):
            gppd.relative(x, y, "tof", *cal, 1, 12)
        with self.assertRaises(ValueError):
            gppd.calibration(self.write("wrong.prm", "INS 1 ICONS 1000 0 0\n"))

    def test_equivalent_f_and_s_observations(self):
        q = np.linspace(0.5, 18, 351)
        s = 1 + np.sinc(2 * q / np.pi)
        settings = dict(qmin=.5, qmax=18, rmin=1, rmax=5, window="cosine")
        sq = qwindows.source(np.c_[q, s], "sq")
        fq = qwindows.source(np.c_[q, q * (s - 1)], "fq")
        gr = qwindows.transform(sq, settings)[0]
        np.testing.assert_allclose(gr, qwindows.transform(fq, settings)[0], atol=1e-12)
        self.assertAlmostEqual(gr[gr[:, 1].argmax(), 0], 2.0, delta=.03)


if __name__ == "__main__":
    unittest.main()
