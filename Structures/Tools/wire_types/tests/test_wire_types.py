#!/usr/bin/env python3
"""Tests of wire_types.py (standard library only; no ERF run).

    python3 test_wire_types.py            every test
    python3 test_wire_types.py Ampacity   one class

Ampacity: the keys the tool writes, read back from its output, give the catalogs' printed
ampacities through the IEEE Std 738-2023 heat balance written out here (no shared code).
Sources: values that do not come from the catalogs' own tables: the Drake conductor of IEEE Std
738-2023 4.6, the diameters, weights and strengths of USDA RUS Bulletin 1724E-200, Appendix B, and
the stiffness and expansion of the Bureau of Reclamation's Transmission Line Design Manual.
Table: relations every row must hold (the masses add up, the diameter fits the metal area, the
resistance follows the aluminium area and rises with temperature as aluminium's does).
Refused: every request out of range stops the tool, named; a stiffness or expansion that the
table does not have is left out, not guessed.
"""
import contextlib
import importlib.util
import io
import math
import os
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("wire_types", os.path.join(HERE, "..", "wire_types.py"))
wt = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(wt)

NEW_KEYS = ["--axial-stiffness", "3.0e7", "--thermal-expansion", "1.9e-5"]


def run(*args):
    """main() on these arguments: its exit code, output and error text."""
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            rc = wt.main(list(args))
        except SystemExit as e:
            rc = e.code
    return rc, out.getvalue(), err.getvalue()


def keys(text, line="L1"):
    """The conductors.<line>.* keys of an inputs file as {key: [float]}; comments dropped."""
    d = {}
    for raw in text.splitlines():
        body = raw.split("#")[0].strip()
        if body:
            k, v = body.split("=")
            assert k.strip().startswith(f"conductors.{line}."), raw
            name = k.strip()[len(f"conductors.{line}."):]
            assert name not in d, f"{name} written twice"
            d[name] = [float(x) for x in v.split()]
    return d


def ampacity(k, T, T_air, wind, sun):
    """The steady current [A] at the conductor temperature T [C], IEEE Std 738-2023: a crosswind at sea level."""
    D = k["diameter"][0]
    film = 0.5 * (T + T_air)
    mu = 1.458e-6 * (film + 273.0) ** 1.5 / (film + 383.4)
    rho = 1.293 / (1.0 + 0.00367 * film)
    cond = 2.424e-2 + 7.477e-5 * film - 4.407e-9 * film ** 2
    Re = D * rho * wind / mu
    dT = T - T_air
    conv = max((1.01 + 1.35 * Re ** 0.52) * cond * dT, 0.754 * Re ** 0.6 * cond * dT,
               3.645 * rho ** 0.5 * D ** 0.75 * dT ** 1.25)
    rad = 17.8 * D * k["emissivity"][0] * (((T + 273.0) / 100.0) ** 4 - ((T_air + 273.0) / 100.0) ** 4)
    (Ra, Rb), (Ta, Tb) = k["resistance"], k["resistance_temperatures"]
    R = Ra + (Rb - Ra) * (T - Ta) / (Tb - Ta)
    return math.sqrt((conv + rad - k["absorptivity"][0] * sun * D) / R)


class Ampacity(unittest.TestCase):
    # the catalogs' conditions: 25 C air, a 2 ft/s crosswind, 96.0 W/ft^2 of sun, sea level, 0.5 and 0.5
    WEATHER = {"T_air": 25.0, "wind": 0.6096, "sun": 96.0 / 0.3048 ** 2}

    def allowed(self, amps, ohms):
        """Half a step of the printed ampacity (5 A) and of the printed resistance, and 0.1 % for the rest."""
        digit = 10.0 ** -len(ohms.split(".")[1])
        return 2.5 + amps * (0.25 * digit / float(ohms) + 0.001)

    def test_at_75_C(self):
        wires = wt.load()
        self.assertGreaterEqual(len(wires), 29)
        for key, row in wires.items():
            rc, out, err = run("--type", key, "--line", "L1")
            self.assertEqual((rc, err), (0, ""))
            amps = float(row["ampacity_75C_A"])
            self.assertAlmostEqual(ampacity(keys(out), 75.0, **self.WEATHER), amps,
                                   delta=self.allowed(amps, row["resistance_75C_ohm_per_kft"]), msg=key)

    def test_at_200_C(self):
        n = 0
        for key, row in wt.load().items():
            if row["family"] != "ACSS":
                self.assertEqual((row["resistance_200C_ohm_per_kft"], row["ampacity_200C_A"]), ("", ""), key)
                continue
            n += 1
            amps = float(row["ampacity_200C_A"])
            allowed = self.allowed(amps, row["resistance_200C_ohm_per_kft"])
            k = keys(run("--type", key, "--line", "L1", "--hot")[1])
            self.assertEqual(k["resistance_temperatures"], [25.0, 200.0])
            self.assertAlmostEqual(ampacity(k, 200.0, **self.WEATHER), amps, delta=allowed, msg=key)
        self.assertGreaterEqual(n, 8)


class Sources(unittest.TestCase):
    # Bulletin 1724E-200, Appendix B: diameter [in], weight [lb/ft], ultimate strength [lb]; it has no ACSS
    # (it prints Grosbeak as GOSBEAK and Elgin as ELOIN, with the same sizes)
    USDA = (
        ("ACSR/Linnet", 0.721, 0.4630, 14100),
        ("ACSR/Hawk", 0.858, 0.6570, 19500),
        ("ACSR/Dove", 0.927, 0.7660, 22600),
        ("ACSR/Grosbeak", 0.990, 0.8750, 25200),
        ("ACSR/Tern", 1.063, 0.8960, 22100),
        ("ACSR/Drake", 1.108, 1.0940, 31500),
        ("ACSR/Cardinal", 1.196, 1.2290, 33800),
        ("ACSR/Bittern", 1.345, 1.4340, 34100),
        ("AAC/Tulip", 0.666, 0.3128, 6150),
        ("AAC/Cosmos", 0.793, 0.4478, 8360),
        ("AAC/Dahlia", 0.856, 0.5220, 9750),
        ("AAC/Orchid", 0.918, 0.5970, 11400),
        ("AAC/Arbutus", 1.026, 0.7460, 13900),
        ("AAC/Magnolia", 1.124, 0.8960, 16400),
        ("AAC/Coreopsis", 1.453, 1.4900, 27000),
        ("AAAC/Canton", 0.721, 0.3703, 13300),
        ("AAAC/Cairo", 0.783, 0.4369, 15600),
        ("AAAC/Darien", 0.858, 0.5252, 18800),
        ("AAAC/Elgin", 0.927, 0.6124, 21900),
        ("AAAC/Flint", 0.991, 0.6954, 24400),
        ("AAAC/Greeley", 1.108, 0.8704, 30500),
    )

    # the ACSS catalog's rated strength with the regular-strength MA2 core [lb]; no second source has ACSS
    ACSS_LBF = {"Linnet": 11200, "Hawk": 15600, "Dove": 18200, "Grosbeak": 20700, "Tern": 14200, "Drake": 25900,
                "Cardinal": 26000, "Bittern": 22300}

    def test_ACSS_strengths(self):
        for code, lbf in self.ACSS_LBF.items():
            k = keys(run("--type", f"ACSS/{code}", "--line", "L1")[1])
            self.assertAlmostEqual(k["rated_breaking_strength"][0], lbf * 4.4482216, delta=0.0005 * lbf * 4.448, msg=code)

    def test_drake_of_IEEE_738(self):
        # IEEE Std 738-2023 4.6: 28.14 mm, 1310 J/(m K), 7.283e-5 and 8.688e-5 ohm/m at 25 and 75 C
        k = keys(run("--type", "ACSR/Drake", "--line", "L1")[1])
        self.assertAlmostEqual(k["diameter"][0], 0.02814, delta=5e-6)
        self.assertAlmostEqual(k["heat_capacity"][0], 1310.0, delta=0.005 * 1310.0)
        self.assertEqual(k["resistance_temperatures"], [25.0, 75.0])
        for r, ieee in zip(k["resistance"], (7.283e-5, 8.688e-5)):
            self.assertAlmostEqual(r, ieee, delta=0.015 * ieee)

    def test_USDA_bulletin(self):
        for key, inch, lb_ft, lbf in self.USDA:
            k = keys(run("--type", key, "--line", "L1")[1])
            self.assertAlmostEqual(k["diameter"][0], inch * 0.0254, delta=0.0011 * 0.0254, msg=key)
            self.assertAlmostEqual(k["mass_per_length"][0], lb_ft * 1.4881639, delta=0.01 * lb_ft * 1.488, msg=key)
            self.assertAlmostEqual(k["rated_breaking_strength"][0], lbf * 4.4482216, delta=0.0005 * lbf * 4.448, msg=key)

    def test_bureau_of_reclamation_manual(self):
        # Transmission Line Design Manual (1980), Tables C-1 (final modulus [GPa]), C-3 (total area [mm^2]) and
        # B-12 and C-3 (final expansion [1/C])
        for code, gpa, mm2, per_c in (("Linnet", 74.188, 198.2, 18.9e-6), ("Hawk", 74.188, 281.0, 18.9e-6),
                                      ("Dove", 74.188, 327.9, 18.9e-6), ("Grosbeak", 74.188, 374.8, 18.9e-6),
                                      ("Drake", 74.188, 468.5, 18.9e-6), ("Tern", 64.466, 430.7, 20.7e-6),
                                      ("Bittern", 64.466, 689.0, 20.7e-6), ("Cardinal", 67.114, 546.1, 19.3e-6)):
            k = keys(run("--type", f"ACSR/{code}", "--line", "L1")[1])
            self.assertAlmostEqual(k["axial_stiffness"][0] / (gpa * 1.0e3 * mm2), 1.0, delta=0.001, msg=code)
            self.assertEqual(k["thermal_expansion"], [per_c], msg=code)
        # its sag example prints AE = 44 419 008 N for Bittern (p. 63)
        k = keys(run("--type", "ACSR/Bittern", "--line", "L1")[1])
        self.assertAlmostEqual(k["axial_stiffness"][0], 44419008.0, delta=0.0005 * 44419008.0)
        # Table B-12, EC aluminum
        for key, r in wt.load().items():
            if key.startswith("AAC/") and r["thermal_expansion_per_C"]:
                self.assertEqual(keys(run("--type", key, "--line", "L1")[1])["thermal_expansion"], [23.0e-6], key)
        self.assertEqual(keys(run("--type", "AAC/Tulip", "--line", "L1")[1])["thermal_expansion"], [23.0e-6])


def aluminium_layers(stranding):
    """Layers of aluminium around the steel core: 6 to 17 strands lie in one, to 35 in two, to 59 in three."""
    n = int(stranding.split("/")[0])
    return 1 + sum(n >= first for first in (18, 36, 60))


def skin_effect(r_dc):
    """R_ac / R_dc of a round conductor at 60 Hz from its DC resistance [ohm/m], IEC 60287-1-1's formula."""
    x4 = (8.0e-7 * math.pi * 60.0 / r_dc) ** 2
    return 1.0 + x4 / (192.0 + 0.8 * x4)


def dc_resistance(r_ac):
    """The DC resistance [ohm/m] that skin_effect() raises to r_ac."""
    r = r_ac
    for _ in range(50):
        r = r_ac / skin_effect(r)
    return r


class Table(unittest.TestCase):
    # R(75 C) / R(25 C) of the AC resistances less the DC ratio, and the resistivity at 25 C [1e-8 ohm m], by the
    # layers of aluminium around a steel core: the currents of an odd number of layers magnetise the core (one layer
    # most), those of an even number cancel, and the skin effect lowers the ratio of a large conductor
    CORED = {1: ((0.05, 0.52), (2.60, 2.90)), 2: ((-0.025, 0.002), (2.75, 3.20)),
             3: ((0.0, 0.04), (2.75, 3.20)), 4: ((-0.05, 0.0), (2.75, 3.45))}
    BARE = {"AAC": (2.87, 2.98), "AAAC": (3.36, 3.43)}      # the DC resistivity at 25 C of the types without a core
    # rows of the catalogs that are not in the table, one for each number of layers: what a user would add
    ADDED = (
        "ACSR,Swan,41.74,6/1,0.0328,0.0382,0.250,57.4,38.9,18.4,1860,0.411,0.524,,140,,,",
        "ACSR,Finch,1113.0,54/19,0.8746,0.9854,1.293,1428,1051,377.1,39100,0.0162,0.0198,,1090,,,",
        "ACSR,Bluebird,2156.0,84/19,1.6930,1.8310,1.762,2510,2041,468.7,60300,0.00903,0.0105,,1620,,,",
        # the catalogs' largest AAC, whose skin effect adds a third to its DC resistance, and largest AAAC
        "AAC,Bluebonnet,3500.0,127,2.749,2.749,2.158,3316,3316,0,58700,0.00669,0.00753,,2025,,,",
        "AAAC,Greeley,927.2,37,0.7282,0.7282,1.108,865.1,865.1,0,30500,0.0226,0.0263,,905,,,",
    )

    def test_every_row(self):
        self.check_rows(wt.load())

    def with_rows(self, rows):
        """A table of these rows alone, through the tool's own reader."""
        with open(wt.TABLE, encoding="utf-8") as f:
            head = f.readline()
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "t.csv")
            with open(path, "w", encoding="utf-8") as f:
                f.write(head + "\n".join(rows) + "\n")
            return wt.load(path)

    def test_added_rows(self):
        self.assertEqual([aluminium_layers(s) for s in ("6/1", "16/19", "18/1", "30/7", "36/1", "54/19", "68/7", "84/19")],
                         [1, 1, 2, 2, 3, 3, 4, 4])
        new = self.with_rows(self.ADDED)
        self.assertEqual(len(new), len(self.ADDED))
        self.check_rows(new)
        for key, r in new.items():
            text = "\n".join(wt.deck(key, r, "L1", 0.5, 0.5))
            amps = float(r["ampacity_75C_A"])
            self.assertAlmostEqual(ampacity(keys(text), 75.0, **Ampacity.WEATHER), amps,
                                   delta=Ampacity.allowed(self, amps, r["resistance_75C_ohm_per_kft"]), msg=key)

    def test_a_slip_in_an_added_row_is_found(self):
        for i, old, new in ((0, ",57.4,", ",54.7,"), (0, "0.411,0.524", "0.524,0.411"), (0, "0.524", "0.424"),
                            (0, "0.0328", "0.0382"), (0, "0.0382", "0.0401"), (0, "0.411", "0.452"),
                            (1, "0.9854", "1.0051"), (4, "0.7282,0.7282", "0.7282,0.7428"), (1, "0.0198", "0.0189"), (1, "0.8746", "0.7846"), (1, ",1.293,", ",1.392,"),
                            (2, "0.0105", "0.0150"), (2, "2156.0", "2516.0"), (2, "468.7", "486.7"), (2, "0.00903", "0.0903"),
                            (3, "0.00753", "0.00735"), (3, "3500.0", "3050.0"), (4, "0.0263", "0.0236"), (4, "0.0226", "0.0262")):
            self.assertIn(old, self.ADDED[i])
            (key, row), = self.with_rows([self.ADDED[i].replace(old, new)]).items()
            with self.assertRaises(AssertionError, msg=(key, old, new)):
                self.check_row(key, row)

    def check_rows(self, rows):
        for key, r in rows.items():
            with self.subTest(key):
                self.check_row(key, r)

    def check_row(self, key, r):
        v = {c: float(x) for c, x in r.items() if x and c not in ("family", "code", "stranding")}
        self.assertAlmostEqual(v["aluminum_mass_lb_per_kft"] + v["steel_mass_lb_per_kft"],
                               v["mass_lb_per_kft"], delta=max(0.15, 0.001 * v["mass_lb_per_kft"]))   # three numbers to 0.1 lb
        self.assertEqual(v["steel_mass_lb_per_kft"] > 0.0, r["family"] in ("ACSR", "ACSS"))
        # the metal's density from its mass and area: aluminium 2.70, stranding adds up to 3 %
        kg_m = v["aluminum_mass_lb_per_kft"] * wt.LB / wt.KFT
        self.assertAlmostEqual(kg_m / (v["aluminum_area_in2"] * wt.INCH ** 2) / 2700.0, 1.015, delta=0.02)
        # round strands fill 70 to 81 % of the circle around them
        fill = v["total_area_in2"] / (0.25 * math.pi * v["diameter_in"] ** 2)
        self.assertTrue(0.70 < fill < 0.81, fill)
        # the rest of the area is the core's: steel of 7780 kg/m^3 with its zinc and its stranding
        core = (v["total_area_in2"] - v["aluminum_area_in2"]) * wt.INCH ** 2
        if v["steel_mass_lb_per_kft"] > 0.0:
            digits = 1.0e-4 / (v["total_area_in2"] - v["aluminum_area_in2"]) + 0.05 / v["steel_mass_lb_per_kft"]
            self.assertAlmostEqual(v["steel_mass_lb_per_kft"] * wt.LB / wt.KFT / core / 7830.0, 1.0, delta=0.012 + digits)
        else:
            self.assertEqual(core, 0.0)
        # 1 kcmil = 7.854e-4 in^2, the size's definition
        self.assertAlmostEqual(v["size_kcmil"] * 7.854e-4 / v["aluminum_area_in2"], 1.0, delta=0.003)
        # the DC ratio R(75)/R(25) from the metal's temperature coefficient at 20 C, 0.00403 at 61 % IACS
        # and in proportion to the conductivity (the catalogs' footnotes)
        a = 0.00403 / 61.0 * {"ACSR": 61.2, "AAC": 61.2, "AAAC": 52.5, "ACSS": 63.0}[r["family"]]
        dc = (1.0 + 55.0 * a) / (1.0 + 5.0 * a)
        # and the resistivity of the aluminium at 25 C, 1350 or 6201 [ohm m]
        r25, r75 = (v[f"resistance_{t}C_ohm_per_kft"] / wt.KFT for t in (25, 75))
        area = v["aluminum_area_in2"] * wt.INCH ** 2
        if "/" in r["stranding"]:       # with the core's and the skin effect's share
            ratios, rhos = self.CORED[aluminium_layers(r["stranding"])]
            self.assertTrue(rhos[0] < 1.0e8 * r25 * area < rhos[1], r25 * area)
            self.assertTrue(ratios[0] < r75 / r25 - dc < ratios[1], r75 / r25 - dc)
        else:                           # the skin effect is known: both within the rounding of the printed digits
            d25 = dc_resistance(r25)
            low, high = self.BARE[r["family"]]
            self.assertTrue(low < 1.0e8 * d25 * area < high, d25 * area)
            digits = sum(0.5 * 10.0 ** -len(x.partition(".")[2]) / float(x)
                         for x in (r["resistance_25C_ohm_per_kft"], r["resistance_75C_ohm_per_kft"]))
            self.assertAlmostEqual(r75 / (dc * d25 * skin_effect(dc * d25)), 1.0, delta=digits + 0.001)
        if "final_modulus_GPa" in v:
            self.assertTrue(50.0 < v["final_modulus_GPa"] < 110.0)
        acsr = wt.load().get(f"ACSR/{r['code']}")
        if r["family"] == "ACSS" and acsr:
            # annealing lowers the strength of the same strands and core
            self.assertTrue(0.53 < v["rated_strength_lbf"] / float(acsr["rated_strength_lbf"]) < 0.91)

    def test_a_damaged_table_is_refused(self):
        with open(wt.TABLE, encoding="utf-8") as f:
            text = f.read()
        with tempfile.TemporaryDirectory() as d:        # a spreadsheet's UTF-8 file starts with a mark
            path = os.path.join(d, "t.csv")
            with open(path, "w", encoding="utf-8-sig") as f:
                f.write(text)
            self.assertEqual(wt.load(path), wt.load())
        for old, new, says in (("0.0514", "", "resistance_25C_ohm_per_kft must be a positive number"),
                               ("0.0514", "nan", "resistance_25C_ohm_per_kft must be a positive number"),
                               ("315.6,145.5", "315.6,", "steel_mass_lb_per_kft must be a number >= 0"),
                               ("315.6,145.5", "315.6,x", "steel_mass_lb_per_kft must be a number >= 0"),
                               ("0.0853", "x", "resistance_200C_ohm_per_kft must be a positive number"),
                               ("0.0853", "", "are given together or not at all"),
                               (",530,,", ",530,", "number of columns"),
                               (",530,,", ",530,,,", "number of columns"),
                               ("74.188", "x", r"final_modulus_GPa must be in \[40, 210\] or blank"),
                               ("74.188", "10760000", r"final_modulus_GPa must be in \[40, 210\] or blank"),
                               ("18.9e-6", "0", r"thermal_expansion_per_C must be in \[1e-06, 0.0001\] or blank"),
                               ("18.9e-6", "18.9", r"thermal_expansion_per_C must be in \[1e-06, 0.0001\] or blank"),
                               ("final_modulus_GPa", "modulus", "no column final_modulus_GPa"),
                               ("26/7", "26-Jul", "stranding must be like 37 or 26/7"),
                               ("stranding,", "strands,", "no column stranding"),
                               ("ACSR,Hawk", "ACSR,Linnet", "ACSR/Linnet appears twice"),
                               ("AAC,Tulip", "ACCC,Tulip", "unknown family"),
                               (text.split("\n", 1)[1], "", "no wire types")):
            with tempfile.TemporaryDirectory() as d:
                path = os.path.join(d, "t.csv")
                with open(path, "w", encoding="utf-8") as f:
                    f.write(text.replace(old, new, 1))
                with self.assertRaisesRegex(wt.WireError, says):
                    wt.load(path)


class Refused(unittest.TestCase):
    def test_each_request(self):
        t = ["--type", "ACSR/Drake", "--line", "L1"]
        for args, says in ((["--type", "ACSR/Duck", "--line", "L1"], "--type 'ACSR/Duck' is not in the table"),
                           (["--type", "Drake", "--line", "L1"], "--type 'Drake' is not in the table"),
                           (["--type", "ACSR/Drake"], "--type needs --line"),
                           (["--type", "ACSR/Drake", "--line", "L 1"], "--line must be letters"),
                           (["--type", "ACSR/Drake", "--line", ""], "--line must be letters"),
                           (["--type", "ACSR/Drake", "--line", "thermal"], "--line may not be 'thermal'"),
                           (t + ["--hot"], "--hot needs a resistance at 200 C"),
                           (t + ["--absorptivity", "1.1"], "--absorptivity must be in [0, 1]"),
                           (t + ["--absorptivity", "-0.1"], "--absorptivity must be in [0, 1]"),
                           (t + ["--emissivity", "nan"], "--emissivity must be in [0, 1]"),
                           (t + ["--axial-stiffness", "0"], "--axial-stiffness must be the stiffness EA in N"),
                           (t + ["--axial-stiffness", "inf"], "--axial-stiffness must be the stiffness EA in N"),
                           (t + ["--axial-stiffness", "74.2"], "in [1.87e+07, 9.84e+07] for ACSR/Drake"),
                           (t + ["--axial-stiffness", "7.8e6"], "--axial-stiffness must be the stiffness EA in N"),
                           (t + ["--axial-stiffness", "1.0e8"], "--axial-stiffness must be the stiffness EA in N"),
                           (t + ["--thermal-expansion", "1.1e-4"], "--thermal-expansion must be in [0, 0.0001]"),
                           (t + ["--current", "-1"], "--current must be in [0, 100000]"),
                           (t + ["--max-operating-temperature", "301"], "--max-operating-temperature must be in [0, 300]")):
            with self.subTest(args):
                rc, out, err = run(*args)
                self.assertEqual((rc, out), (1, ""))
                self.assertIn(says, err)
        self.assertEqual(run()[0], 2)
        self.assertEqual(run("--list", *t[:2])[0], 2)

    def test_the_missing_keys_are_not_guessed(self):
        for key, r in wt.load().items():
            out = run("--type", key, "--line", "L1")[1]
            for name, column in (("axial_stiffness", "final_modulus_GPa"),
                                 ("thermal_expansion", "thermal_expansion_per_C")):
                self.assertEqual(name in keys(out), r[column] != "", (key, name))
            self.assertEqual("while the aluminium carries tension" in out,
                             r["family"] == "ACSR" and r["thermal_expansion_per_C"] != "", key)
        for key, missing in (("ACSR/Drake", ()), ("AAC/Tulip", ("axial_stiffness",)),
                             ("AAAC/Flint", ("axial_stiffness", "thermal_expansion")),
                             ("ACSS/Drake", ("axial_stiffness", "thermal_expansion"))):
            rc, out, _ = run("--type", key, "--line", "L1")
            self.assertEqual(rc, 0)
            for name in ("axial_stiffness", "thermal_expansion"):
                self.assertEqual(name not in keys(out), name in missing, (key, name))
                self.assertEqual(f"# conductors.L1.{name}: needed" in out, name in missing, (key, name))
        k = keys(run("--type", "acsr/drake", "--line", "west_2", *NEW_KEYS, "--current", "600",
                     "--max-operating-temperature", "90", "--absorptivity", "0.8", "--emissivity", "0.7")[1], "west_2")
        self.assertEqual((k["axial_stiffness"], k["thermal_expansion"]), ([3.0e7], [1.9e-5]))
        self.assertEqual((k["current"], k["max_operating_temperature"]), ([600.0], [90.0]))
        self.assertEqual((k["absorptivity"], k["emissivity"]), ([0.8], [0.7]))
        self.assertNotIn("current", keys(out))

    def test_a_limit_above_100_C_names_its_resistance(self):
        for key, limit, hot, says in (("ACSS/Drake", "200", (), "--hot writes the catalog's value at 200 C"),
                                      ("ACSR/Drake", "101", (), "the catalog gives no value at 200 C"),
                                      ("ACSS/Drake", "200", ("--hot",), None), ("ACSR/Drake", "100", (), None)):
            out = run("--type", key, "--line", "L1", "--max-operating-temperature", limit, *hot)[1]
            self.assertEqual("above 100 C the resistance is extended from 25 and 75 C" in out, says is not None, (key, limit, hot))
            if says:
                self.assertIn(says, out)

    def test_the_current_names_the_model_it_needs(self):
        out = run("--type", "ACSR/Drake", "--line", "L1", "--current", "600", "--max-operating-temperature", "90")[1]
        for name in ("current", "max_operating_temperature"):
            line = [x for x in out.splitlines() if x.startswith(f"conductors.L1.{name} ")]
            self.assertEqual(len(line), 1)
            self.assertIn("needs conductors.thermal_model = ieee738", line[0])

    def test_a_table_that_is_not_UTF_8_is_refused_by_name(self):
        default = wt.load.__defaults__
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "t.csv")
            with open(path, "wb") as f:
                f.write(b"family,code\nACSR,Drak\xe9\n")
            try:
                wt.load.__defaults__ = (path,)
                rc, out, err = run("--list")
            finally:
                wt.load.__defaults__ = default
        self.assertEqual((rc, out), (1, ""))
        self.assertTrue(err.startswith("wire_types: "), err)

    def test_the_list_holds_every_type(self):
        rc, out, _ = run("--list")
        self.assertEqual(rc, 0)
        self.assertEqual([r.split()[0] for r in out.splitlines()[2:]], list(wt.load()))


if __name__ == "__main__":
    unittest.main()
