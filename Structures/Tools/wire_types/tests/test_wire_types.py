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


class Table(unittest.TestCase):
    def test_every_row(self):
        for key, r in wt.load().items():
            v = {c: float(x) for c, x in r.items() if x and c not in ("family", "code", "stranding")}
            with self.subTest(key):
                self.assertAlmostEqual(v["aluminum_mass_lb_per_kft"] + v["steel_mass_lb_per_kft"],
                                       v["mass_lb_per_kft"], delta=0.001 * v["mass_lb_per_kft"])
                self.assertEqual(v["steel_mass_lb_per_kft"] > 0.0, r["family"] in ("ACSR", "ACSS"))
                # the metal's density from its mass and area: aluminium 2.70, stranding adds up to 3 %
                kg_m = v["aluminum_mass_lb_per_kft"] * wt.LB / wt.KFT
                self.assertAlmostEqual(kg_m / (v["aluminum_area_in2"] * wt.INCH ** 2) / 2700.0, 1.015, delta=0.02)
                # round strands fill 70 to 80 % of the circle around them
                fill = v["total_area_in2"] / (0.25 * math.pi * v["diameter_in"] ** 2)
                self.assertTrue(0.70 < fill < 0.80, fill)
                # 1 kcmil = 7.854e-4 in^2, the size's definition
                self.assertAlmostEqual(v["size_kcmil"] * 7.854e-4 / v["aluminum_area_in2"], 1.0, delta=0.003)
                # resistivity of the aluminium at 25 C, 1350 or 6201 [ohm m], with the core's and the skin effect's share
                rho = v["resistance_25C_ohm_per_kft"] / wt.KFT * v["aluminum_area_in2"] * wt.INCH ** 2
                low, high = (3.30e-8, 3.55e-8) if r["family"] == "AAAC" else (2.75e-8, 3.20e-8)
                self.assertTrue(low < rho < high, rho)
                # the DC ratio R(75)/R(25) from the metal's temperature coefficient at 20 C, 0.00403 at 61 % IACS
                # and in proportion to the conductivity (the catalogs' footnotes); the skin effect lowers the AC
                # ratio, and the core under three aluminium layers raises it
                a = 0.00403 / 61.0 * {"ACSR": 61.2, "AAC": 61.2, "AAAC": 52.5, "ACSS": 63.0}[r["family"]]
                dc = (1.0 + 55.0 * a) / (1.0 + 5.0 * a)
                ratio = v["resistance_75C_ohm_per_kft"] / v["resistance_25C_ohm_per_kft"]
                three = r["stranding"] in ("45/7", "54/7")
                low, high = (dc, dc + 0.04) if three else (dc - 0.025, dc + 0.002)
                self.assertTrue(low < ratio < high, (low, ratio, high))
                if "final_modulus_GPa" in v:
                    self.assertTrue(50.0 < v["final_modulus_GPa"] < 110.0)
                acsr = wt.load().get(f"ACSR/{r['code']}")
                if r["family"] == "ACSS" and acsr:
                    # annealing lowers the strength of the same strands and core
                    self.assertTrue(0.60 < v["rated_strength_lbf"] / float(acsr["rated_strength_lbf"]) < 0.84)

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
                           (t + ["--axial-stiffness", "0"], "--axial-stiffness must be positive"),
                           (t + ["--axial-stiffness", "inf"], "--axial-stiffness must be positive"),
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
