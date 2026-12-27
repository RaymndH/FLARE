#!/usr/bin/env python3
"""Check the damage limits per line (fire_lines_limits.py) through the tools that take them.

    python3 test_fire_lines_limits.py Towers       # needs numpy
    python3 test_fire_lines_limits.py Fragility    # needs numpy, scipy and matplotlib

Towers: fire_lines_towers.py copies the limits of lines_config.json to lines_meta.json, leaves the conductor block
as it is without them, and stops on a value out of range; a hand-edited lines_meta.json with a wrong entry, or with
other limits than lines_config.json, is refused. Fragility: made-up spans and towers, all at the same
temperature, of which only the ones of the line with the lower limit pass it. The lines have different numbers of
items, so a limit shared by all lines, or taken from the wrong line, gives another count. With temperatures that rise
with the exposure, T = 20 + 4 E, a limit T_f is passed at E = (T_f - 20) / 4, the median its fit must give.
"""
import json, os, subprocess, sys, tempfile, unittest

HERE = os.path.dirname(os.path.abspath(__file__))


def tool(name, *args, cwd):
    return subprocess.run([sys.executable, os.path.join(HERE, name), *args], cwd=cwd, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)


class Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = tmp.name

    def write(self, name, text):
        with open(os.path.join(self.d, name), "w") as f:
            f.write(text)

    def read(self, name):
        with open(os.path.join(self.d, name)) as f:
            return json.load(f)


class Towers(Case):
    """Two straight lines over flat ground."""

    def build(self, l1, l2, *args):
        self.write("terrain.txt", "2\n2\n0\n2000\n0\n2000\n0\n0\n0\n0\n")
        self.write("inputs", "geometry.prob_lo = 0 0 0\ngeometry.prob_hi = 2000 2000 900\namr.n_cell = 4 4 9\n")
        self.write("osm.json", json.dumps([dict(id=i, voltage=None, name=None, pts=[[300.0 * k + 100, 500.0 * i] for k in range(5)])
                                           for i in (1, 2)]))
        line = dict(box_m=[0, 2000, 0, 2000], min_span_m=150)
        self.write("config.json", json.dumps(dict(air_density=1.0, elevation_m=0, lines=[
            dict(line, name="L1", osm_way=1, frames=True, **l1), dict(line, name="L2", osm_way=2, frames=False, **l2)])))
        return tool("fire_lines_towers.py", "config.json", "--osm", "osm.json", "--terrain", "terrain.txt",
                    "--deck", "inputs", "--meta", "meta.json", *args, cwd=self.d)

    def test_limits_reach_the_meta_file_only(self):
        plain = self.build({}, {})
        self.assertEqual(plain.returncode, 0, plain.stderr)
        for m in self.read("meta.json"):
            self.assertFalse({"wire_limit_C", "steel_limit_C"} & set(m))
        run = self.build(dict(steel_limit_C=500), dict(wire_limit_C=200.5))
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertEqual(run.stdout, plain.stdout)
        l1, l2 = self.read("meta.json")
        self.assertEqual((l1.get("wire_limit_C"), l1.get("steel_limit_C")), (None, 500))
        self.assertEqual((l2.get("wire_limit_C"), l2.get("steel_limit_C")), (200.5, None))

    def test_check_sees_a_changed_limit(self):
        run = self.build({}, dict(wire_limit_C=200))
        self.assertEqual(run.returncode, 0, run.stderr)
        deck = "geometry.prob_lo = 0 0 0\ngeometry.prob_hi = 2000 2000 900\namr.n_cell = 4 4 9\n" + run.stdout
        for limit, code in ((200, 0), (180, 1)):
            cfg = self.read("config.json")
            cfg["lines"][1]["wire_limit_C"] = limit
            self.write("config.json", json.dumps(cfg))
            self.write("inputs", deck)
            check = tool("fire_lines_towers.py", "config.json", "--osm", "osm.json", "--terrain", "terrain.txt",
                         "--deck", "inputs", "--meta", "meta.json", "--check", cwd=self.d)
            self.assertEqual(check.returncode, code, check.stderr)

    def test_range(self):
        for l1, l2, words in ((dict(wire_limit_C=0), {}, "line L1: wire_limit_C must be a number in (0, 660]"),
                              ({}, dict(wire_limit_C=660.1), "line L2: wire_limit_C must be a number in (0, 660]"),
                              (dict(wire_limit_C="200"), {}, "wire_limit_C must be a number"),
                              (dict(wire_limit_C=True), {}, "wire_limit_C must be a number"),
                              (dict(wire_limit_C=float("nan")), {}, "wire_limit_C must be a number"),
                              (dict(wire_limit_C=10**400), {}, "wire_limit_C must be a number"),
                              (dict(steel_limit_C=1200), {}, "steel_limit_C must be a number in (0, 1200)"),
                              ({}, dict(steel_limit_C=500), "line L2: steel_limit_C needs frames = true"),
                              (dict(wire_limit=200), {}, "unknown key(s) ['wire_limit']")):
            with self.subTest(l1=l1, l2=l2):
                run = self.build(l1, l2)
                self.assertEqual(run.returncode, 1)
                self.assertIn(words, run.stderr)
        self.assertEqual(self.build(dict(wire_limit_C=660, steel_limit_C=1199.9), {}).returncode, 0)

    def test_check_names_the_limits(self):
        run = self.build({}, {})
        self.write("inputs", "geometry.prob_lo = 0 0 0\ngeometry.prob_hi = 2000 2000 900\namr.n_cell = 4 4 9\n" + run.stdout)
        cfg = self.read("config.json")
        cfg["lines"][0]["steel_limit_C"] = 500
        self.write("config.json", json.dumps(cfg))
        check = tool("fire_lines_towers.py", "config.json", "--osm", "osm.json", "--terrain", "terrain.txt",
                     "--deck", "inputs", "--meta", "meta.json", "--check", cwd=self.d)
        self.assertEqual(check.returncode, 1)
        self.assertIn("the damage limits", check.stderr)

    def test_meta_file_edited_by_hand(self):
        cfg = dict(lines=[dict(name="L1"), dict(name="L2", wire_limit_C=200)])
        self.write("config.json", json.dumps(cfg))
        good = [dict(name="L1", wire_limit_C=100.0), dict(name="L2", wire_limit_C=200)]
        for text, words in ((json.dumps(good), None),
                            (json.dumps([dict(name="L1"), dict(name="L2")]), "line L2: wire_limit_C is 200 in config.json and 100 in"),
                            (json.dumps([dict(name="L1", wire_limit=300)]), "line L1: unknown key(s) ['wire_limit']"),
                            (json.dumps(good + [dict(name="L1")]), "line L1 is there twice"),
                            ("null", "must be a list of lines"), ("[null]", "must be a list of lines"),
                            ("[{]", "meta.json: ")):
            with self.subTest(text=text):
                self.write("meta.json", text)
                run = tool("fire_lines_limits.py", "config.json", "meta.json", cwd=self.d)
                self.assertEqual(run.returncode, 1 if words else 0, run.stderr)
                self.assertIn(words or "", run.stderr)
                self.assertNotIn("Traceback", run.stderr)


class Fragility(Case):
    """L1 has 1 span and 1 tower, L2 has 2 spans and 3 towers; every wire at wire_T, all steel at steel_T."""

    def flagged(self, l1, l2, wire_T=150.0, steel_T=450.0):
        spans = [("L1", 0), ("L2", 0), ("L2", 1)]
        towers = [("L1", 1), ("L2", 1), ("L2", 2), ("L2", 3)]
        self.write("c_spans.csv", "case,line,span,length_m,peak_T_C,peak_fire_flux_W_m2,closest_burn_m,fire_dx_m\n" + "".join(
            f"c,{l},{k},300,{wire_T},{1000.0 * (n + 1)},0,40\n" for n, (l, k) in enumerate(spans)))
        self.write("c_towers.csv", "case,line,tower,x,y,peak_steel_T_C,closest_burn_m\n" + "".join(
            f"c,{l},{k},0,0,{steel_T},0\n" for l, k in towers))
        self.write("fire_stats.csv", "time_s,head_ros_ms,burned_area_ha\n0,1,0\n2000,1,5\n")
        self.write("ignitions_spinup.csv", "# t x y\n0 0 0\n")
        self.write("lines_meta.json", json.dumps([dict(name="L1", frames=True, **l1), dict(name="L2", frames=True, **l2)]))
        self.run_ = tool("fire_lines_fragility.py", self.d, f"c={self.d}", cwd=self.d)
        if self.run_.returncode:
            return None
        self.assertTrue(os.path.getsize(os.path.join(self.d, "fragility_fire.png")) > 0)
        f = self.read("summary.json")["pool"]["flagged"]
        return f["wire"], f["tower"]

    def test_each_line_flags_at_its_own_limit(self):
        self.assertEqual(self.flagged({}, dict(wire_limit_C=200, steel_limit_C=500)), (1, 1), self.run_.stderr)
        self.assertEqual(self.flagged(dict(wire_limit_C=200, steel_limit_C=500), {}), (2, 3), self.run_.stderr)

    def test_defaults(self):
        self.assertEqual(self.flagged({}, {}, 100.0, 400.0), (0, 0), self.run_.stderr)
        self.assertEqual(self.flagged({}, {}, 100.1, 400.1), (3, 4), self.run_.stderr)

    def test_limits_are_recorded_when_set(self):
        self.assertEqual(self.flagged(dict(wire_limit_C=180), dict(wire_limit_C=200, steel_limit_C=500), 150.0, 390.0), (0, 0),
                         self.run_.stderr)
        self.assertEqual(self.read("summary.json")["pool"]["limits_C"],
                         dict(wire={"c L1": 180.0, "c L2": 200.0}, tower={"c L1": 400.0, "c L2": 500.0}))
        self.flagged({}, {})
        self.assertNotIn("limits_C", self.read("summary.json")["pool"])

    def test_one_curve_per_limit(self):
        self.flagged({}, dict(wire_limit_C=200))
        rows = [(l, k, 1000.0 * (k + 1), 20 + 4 * (k + 1) * (0.8, 1.0, 1.25)[k % 3]) for l in ("L1", "L2") for k in range(80)]
        self.write("c_spans.csv", "case,line,span,length_m,peak_T_C,peak_fire_flux_W_m2,closest_burn_m,fire_dx_m\n" + "".join(
            f"c,{l},{k},300,{T:.2f},{E},0,40\n" for l, k, E, T in rows))
        run = tool("fire_lines_fragility.py", self.d, f"c={self.d}", cwd=self.d)
        self.assertEqual(run.returncode, 0, run.stderr)
        fits = self.read("summary.json")["pool"]["fits"]
        self.assertEqual(set(fits), {"wire 100 C", "wire 200 C", "tower"})
        for name, median in (("wire 100 C", 20.0), ("wire 200 C", 45.0)):
            self.assertAlmostEqual(fits[name]["median_kW"] / median, 1.0, delta=0.08)

    def test_bad_meta_file_stops_the_tool(self):
        self.assertIsNone(self.flagged(dict(wire_limit_C=-5), {}))
        self.assertIn("line L1: wire_limit_C must be a number", self.run_.stderr)
        self.flagged({}, {})
        self.write("lines_meta.json", json.dumps([dict(name="L1", frames=True)]))
        run = tool("fire_lines_fragility.py", self.d, f"c={self.d}", cwd=self.d)
        self.assertEqual(run.returncode, 1)
        self.assertIn("no line named L2", run.stderr)


if __name__ == "__main__":
    unittest.main()
