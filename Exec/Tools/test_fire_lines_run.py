#!/usr/bin/env python3
"""Check fire_lines_run.py, the reader of a fire-and-lines run directory and its fragility fit, on made-up data. Needs numpy.

Two lines: L1 with 2 spans and a frame tower between them, L2 with 1 span and no frames.
"""
import contextlib, io, os, sys, tempfile, unittest

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import fire_lines_run as flr
import numpy as np

META = [dict(name="L1", frames=True, pts=[[0, 0], [300, 0], [600, 0]]), dict(name="L2", frames=False, pts=[[0, 9], [300, 9]])]
SPANS = (("L1", 0), ("L1", 1), ("L2", 0))
WIRE = "conductors/conductor_temperature.dat"
TOWER = "conductors/tower_temperature.dat"
MEMBERS = "conductors/tower_L1_t1_member_temperature.dat"


class Run(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = tmp.name
        os.mkdir(os.path.join(self.d, "conductors"))
        self.write(WIRE, "# head\n" + "".join(f"{t} {l} {k} 5 {t + k} 3 5 10 90 1 {100 * t + k} 0 5\n" for t in (1, 2, 3) for l, k in SPANS))
        self.write(TOWER, "# head\n" + "".join(f"{t} L1_t1 5 {t} 4 {700 - 100 * t} 1 0 20\n" for t in (1, 2, 3)))
        self.write(MEMBERS, "# head\n1 5 8\n2 9 7\n3 6 6\n")
        self.stats([0, 10, 20, 30])

    def write(self, name, text):
        with open(os.path.join(self.d, name), "w") as f:
            f.write(text)

    def text(self, name):
        with open(os.path.join(self.d, name)) as f:
            return f.read()

    def stats(self, times, mode="w"):
        with open(os.path.join(self.d, "fire_stats.csv"), mode) as f:
            f.write("step,time_s,burned_area_ha,head_ros_ms\n" * (mode == "w") + "".join(
                "{},{:.6g},{},nan\n".format(*(t if isinstance(t, tuple) else (t, t)), len(times)) for t in times))

    def plotfile(self, step, time, header=True):
        d = os.path.join(self.d, f"plt_fire_{step:05d}")
        os.makedirs(d, exist_ok=True)
        if header:
            self.write(f"plt_fire_{step:05d}/Header", f"HyperCLaw-V1.1\n2\nfire_phi\nfire_ros\n3\n{time}\n0\n")

    def quiet(self, f, *args):
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            out = f(*args)
        return out, err.getvalue()

    def stops(self, words, f, *args):
        with self.assertRaises(flr.RunError) as e, contextlib.redirect_stderr(io.StringIO()):
            f(*args)
        self.assertIn(words, str(e.exception))

    def test_good_logs(self):
        ct = flr.conductor_log(self.d, META)
        self.assertEqual((len(ct), ct["Tx"].max(), ct["Ex"].max(), ct["line"][2], ct["span"][1]), (9, 4.0, 301.0, "L2", 1))
        (t, T, E), = flr.tower_logs(self.d, META).values()
        self.assertEqual((t.tolist(), T.tolist(), E), ([1, 2, 3], [8, 9, 6], 600.0))     # the flux of the first row, the largest

    def test_cut_off_last_row(self):
        good = self.text(WIRE)
        for cut in (3, 1):            # without its last column, and without its newline only
            self.write(WIRE, good[:-cut])
            ct, err = self.quiet(flr.conductor_log, self.d, META)
            self.assertEqual(ct["t"].tolist(), [1, 1, 1, 2, 2, 2])       # every time has every span
            self.assertIn("cut off", err)
            self.assertIn("the last time, 3 s, does not have every span", err)
        self.write(WIRE, good.replace("2 L1 0 5", "2 L1 0"))
        self.stops("row 4 has 12 columns, not 13", flr.conductor_log, self.d, META)

    def test_one_row_tower_log(self):
        self.write(MEMBERS, "# head\n1 5 8\n")
        (t, T, _), = flr.tower_logs(self.d, META).values()
        self.assertEqual((t.tolist(), T.tolist()), ([1], [8]))

    def test_logs_and_meta_must_agree(self):
        good = self.text(WIRE)
        self.write(WIRE, good.replace("L2", "L9"))
        self.stops("no rows for L2 span 0", flr.conductor_log, self.d, META)
        self.write(WIRE, good + "3 L9 0 5 5 3 5 10 90 1 1 0 5\n")
        self.stops("has L9 span 0, which", flr.conductor_log, self.d, META)
        self.write(WIRE, good.replace("2 L1 0 5 2", "2 L1 0 5 nan"))
        self.stops("not finite", flr.conductor_log, self.d, META)
        self.stops("no rows for L2 tower 1", flr.tower_logs, self.d,
                   [META[0], dict(name="L2", frames=True, pts=[[0, 9], [300, 9], [600, 9]])])
        self.stops("has L1 tower 1, which", flr.tower_logs, self.d, [dict(META[0], frames=False)])
        os.remove(os.path.join(self.d, WIRE))
        self.stops("conductor_temperature.dat: No such file", flr.conductor_log, self.d, META)

    def test_repeated_statistics(self):
        self.assertEqual(self.quiet(flr.fire_stats, self.d)[1], "")
        self.stats([20, 25, 40], "a")                       # restarted from 10 s
        s, err = self.quiet(flr.fire_stats, self.d)
        self.assertEqual((s["time_s"].tolist(), s["burned_area_ha"].tolist()), ([0, 10, 20, 25, 40], [4, 4, 3, 3, 3]))
        self.assertIn("2 rows are repeated", err)
        with open(os.path.join(self.d, "fire_stats.csv"), "a") as f:
            f.write("step,time_s,burned_area_ha,head_ros_ms\n")
        self.stats([0, 5], "a")                             # another run in the same directory
        self.assertEqual(self.quiet(flr.fire_stats, self.d)[0]["time_s"].tolist(), [0, 5])

    def test_statistics_with_equal_printed_times(self):
        self.stats([(n, 10000 + 0.02 * n) for n in range(1, 101)])
        s, err = self.quiet(flr.fire_stats, self.d)
        self.assertEqual((len(s["step"]), err), (100, ""))
        self.stats([(n, 10000 + 0.02 * n) for n in range(100, 103)], "a")       # restarted from step 99
        s, err = self.quiet(flr.fire_stats, self.d)
        self.assertEqual(s["step"].tolist(), list(range(1, 103)))
        self.assertIn("1 rows are repeated", err)

    def test_statistics_columns(self):
        self.assertEqual(len(flr.fire_stats(self.d, ("burned_area_ha",))["step"]), 4)
        self.stops("column head_ros_ms has values that are not finite", flr.fire_stats, self.d, ("head_ros_ms",))
        self.stops("needs a header row with no_such", flr.fire_stats, self.d, ("no_such",))

    def test_plotfiles_of_a_run(self):
        self.stats([(n, 1.234564 * n) for n in range(1, 4)])
        for step in (0, 1, 3):
            self.plotfile(step, 1.234564 * step)
        self.assertEqual(len(flr.fire_plotfiles(self.d)), 3)
        self.plotfile(4, 1.234564 * 4)                      # written before the row of its step
        self.assertEqual(len(flr.fire_plotfiles(self.d)), 4)
        self.plotfile(2, 1.3 * 2)                           # between its neighbours, from a run with another time step
        self.stops("plt_fire_00002 is at 2.6 s, which does not fit", flr.fire_plotfiles, self.d)
        self.plotfile(2, 2.0)
        self.stops("does not fit", flr.fire_plotfiles, self.d)
        self.plotfile(2, 1.234564)
        self.stops("plt_fire_00002 is at 1.234564 s and the earlier step", flr.fire_plotfiles, self.d)

    def test_plotfiles_between_rows(self):
        self.stats([(10, 100.0), (20, 200.0)])
        self.plotfile(15, 150.0)
        self.assertEqual(len(flr.fire_plotfiles(self.d)), 1)
        self.plotfile(15, 90.0)
        self.stops("does not fit", flr.fire_plotfiles, self.d)

    def test_one_step_run(self):
        self.stats([(1, 1.234564)])                         # printed as 1.23456
        self.plotfile(1, 1.234564)
        self.assertEqual(len(flr.fire_plotfiles(self.d)), 1)
        self.stops("yt cannot open", flr.fire_plotfiles, self.d + "/run [a]")

    def test_plotfiles(self):
        self.stats([(9, 0), (99999, 10), (100000, 30)])
        self.stops("no plt_fire_* plotfile", flr.fire_plotfiles, self.d)
        for step, time in ((0, 0.0), (99999, 10.0), (100000, 30.0)):
            self.plotfile(step, time)
        self.plotfile(100001, 0, header=False)
        os.mkdir(os.path.join(self.d, "plt_fire_00007.old.1"))
        files, err = self.quiet(flr.fire_plotfiles, self.d)
        self.assertEqual([os.path.basename(f) for f in files], ["plt_fire_00000", "plt_fire_99999", "plt_fire_100000"])
        self.assertIn("plt_fire_100001: no complete Header", err)
        self.plotfile(100002, 90.0)
        self.stops("does not fit fire_stats.csv (it ends at step 100000, 30 s)", flr.fire_plotfiles, self.d)
        self.plotfile(100002, 20.0)
        self.stops("holds plotfiles of another run", flr.fire_plotfiles, self.d)

    def test_segment_distance(self):
        x, y = np.array([275.0, 900.0]), np.array([40.0, 0.0])
        self.assertAlmostEqual(flr.segment_distance([0, 0], [550, 0], x, y), 40.0)        # between two of 25 points
        self.assertAlmostEqual(flr.segment_distance([0, 0], [550, 0], x[1:], y[1:]), 350.0)
        self.assertAlmostEqual(flr.segment_distance([272, 36], [272, 36], x, y), 5.0)
        self.assertEqual(flr.segment_distance([0, 0], [1, 0], x[:0], y[:0]), float("inf"))

    def test_case_checks(self):
        self.assertEqual(flr.previous_output(self.d), ["conductors", "fire_stats.csv"])
        self.assertEqual(flr.previous_output(os.path.join(self.d, "none")), [])
        self.write("sounding_hrrr.txt", "830.41 295.602 0.0\n5 295.6 0 1 1\n")
        self.write("inputs", "erf.most.pot_surf_temp = 300 # first\nerf.most.pot_surf_temp = 295.602\n")
        flr.check_surface_theta(self.d)
        self.write("inputs", "erf.most.pot_surf_temp = 295.61\n")
        self.stops("pot_surf_temp is 295.61", flr.check_surface_theta, self.d)
        self.write("inputs", "")
        self.stops("pot_surf_temp is missing", flr.check_surface_theta, self.d)

    def test_ignitions(self):
        two = [(600.0, 1.0, 2.0), (700.0, 3.0, 4.0)]
        for text in ("# t x y r\n600 1 2 100\n700 3 4 100\n", "600 1 2 100\n700 3 4 100", "700 3 4 100\n600 1 2 100\n",
                     "600,1,2,100\n700, 3, 4, 100\n", "! note\n\n600 1 2 100 0 5\n700 3 4 100\n"):
            with self.subTest(text=text):
                self.write("ignitions_spinup.csv", text)
                self.assertEqual(flr.ignitions(self.d), two)
        self.assertEqual(flr.after_ignition(self.d, 600.0), 600.0)
        self.stops("before the first ignition at 600 s", flr.after_ignition, self.d, 599.0)
        for text, words in (("# t x y r\n", "no rows"), ("600 1 2\n", "needs time, x, y and radius"), ("a 1 2 3\n", "could not convert")):
            self.write("ignitions_spinup.csv", text)
            self.stops(words, flr.ignitions, self.d)


class Fit(unittest.TestCase):
    def fit(self, items):
        return flr.fit([E for E, _ in items], [y for _, y in items])

    def test_items_without_exposure_do_not_move_the_fit(self):
        exposed = [(10, 0), (20, 1), (30, 0), (50, 1)]       # maximum likelihood: 23.772 kW/m^2, 0.7275
        for zeros in (0, 4, 10, 40):
            with self.subTest(zeros=zeros):
                f, why = self.fit([(0, 0)] * zeros + exposed)
                self.assertIsNone(why)
                self.assertAlmostEqual(f["median_kW"], 23.772, places=2)
                self.assertAlmostEqual(f["beta"], 0.7275, places=3)

    def test_no_curve_where_the_data_have_none(self):
        for items, words, low, high in (([(1, 0), (2, 0), (3, 0), (4, 1), (5, 1)], "only a range", 3, 4),
                                        ([(0, 0)] * 9 + [(17, 0), (215, 1)], "only a range", 17, 215),
                                        ([(1, 1), (2, 1), (3, 0), (4, 1), (5, 0), (6, 0)], "more frequent", None, None),
                                        ([(0, 0), (5, 1), (6, 1)], "every item", None, 5),
                                        ([(0, 0), (5, 0), (6, 0)], "no item", 6, None),
                                        ([(0, 1), (5, 0), (6, 1)], "1 flagged item(s) received no", None, None),
                                        ([(0, 0), (0, 0)], "reached no item", None, None)):
            with self.subTest(items=items):
                f, why = self.fit(items)
                self.assertIsNone(f)
                self.assertIn(words, why["reason"])
                self.assertEqual((why.get("median_above_kW"), why.get("median_below_kW")), (low, high))


if __name__ == "__main__":
    unittest.main()
