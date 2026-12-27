#!/usr/bin/env python3
"""collect_conductor_golds.py on a made-up source and build tree, with a stand-in for fcompare
that compares one number per plotfile to the tolerance it is given. Standard library only."""

import contextlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import collect_conductor_golds as ccg  # noqa: E402  pylint: disable=wrong-import-position

FCOMPARE = """#!/bin/sh
# --abort_if_not_all_found -a -r RTOL --abs_tol ATOL GOLD NEW
grep -q nan "$7/Header" "$8/Header" && exit 1
[ "$4" = 1e-3 ] || exit 2
awk -v a="$(cat "$7/Header")" -v b="$(cat "$8/Header")" -v t="$6" 'BEGIN { d = a - b; if (d < 0) d = -d; exit d > t }'
"""


class Collect(unittest.TestCase):
    """Two tests, A and B, share the plotfile gold Flow; each has a log and a .csv table. Both ran and failed."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.source, self.out = self.root / "source", self.root / "out"
        self.fcompare = self.root / "fcompare"
        self.fcompare.write_text(FCOMPARE)
        self.fcompare.chmod(0o755)
        self.write(self.source / "golds/Flow/Header", "1.0")
        self.tests = {name: self.add_test(name) for name in ("A", "B")}

    @staticmethod
    def write(path, text):
        """Write text to path, making its directory."""
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    def add_test(self, name):
        """A test whose run agrees with its golds."""
        run, case = self.root / "build" / name, self.source / "cases" / name
        self.write(run / "conductor_run.txt", "ran\n")
        for path in (run / "plt/Header", run / "plt/job_info"):
            self.write(path, "1.0")
        for path in (run / "span.dat", case / "span.dat.gold"):
            self.write(path, "time load\n0 10\n1 20\n")
        for path in (run / "conductors/table.csv", case / "table.csv.moordyn.gold"):
            self.write(path, "name,peak\nT1,5\n")
        return {"WORKING_DIRECTORY": str(run), "PLTFILE": "plt", "LOG": "span.dat",
                "PLOT_GOLD": str(self.source / "golds/Flow"), "GOLD": str(case / "span.dat.gold"),
                "EXTRA_LOGS": "conductors/table.csv", "GOLD_DIR": str(case), "GOLD_SUFFIX": ".moordyn.gold",
                "FCOMPARE": str(self.fcompare), "RTOL": "1e-3", "ATOL": "1e-6"}

    def collect(self, *failed):
        """Run the collection for the failed tests."""
        return ccg.collect(self.tests, set(failed), self.source, self.out)

    def files(self):
        """The files collected, relative to the output directory."""
        return sorted(str(p.relative_to(self.out)) for p in self.out.rglob("*") if p.is_file())

    def new_flow(self, a, b):
        """Give the two tests' plotfiles these values."""
        self.write(self.root / "build/A/plt/Header", a)
        self.write(self.root / "build/B/plt/Header", b)

    def test_changed_files_only(self):
        """The changed plotfile, without job_info, and the changed log; not the unchanged table."""
        self.new_flow("2.0", "2.0")
        self.write(self.root / "build/A/span.dat", "time load\n0 10\n1 25\n")
        report, held_back = self.collect("A", "B")
        self.assertEqual(self.files(), ["cases/A/span.dat.gold", "golds/Flow/Header"])
        self.assertEqual((self.out / "cases/A/span.dat.gold").read_text(), "time load\n0 10\n1 25\n")
        self.assertFalse(held_back)
        self.assertIn("  span.dat.gold: load 20 -> 25 (25 % of the column's largest)", report)
        self.assertIn("  Flow: changed, see A", report)

    def test_csv_change_is_reported(self):
        """A comma-separated table is read by its columns."""
        self.write(self.root / "build/A/conductors/table.csv", "name,peak\nT1,6\n")
        report, _ = self.collect("A")
        self.assertIn("  table.csv.moordyn.gold: peak 5 -> 6 (20 % of the column's largest)", report)
        self.assertEqual(self.files(), ["cases/A/table.csv.moordyn.gold"])

    def test_passed_test_gives_nothing(self):
        """Only failed tests are collected."""
        self.write(self.root / "build/A/span.dat", "time load\n0 10\n1 25\n")
        self.assertEqual(self.collect(), ([], False))
        self.assertFalse(self.out.exists())

    def test_tolerances(self):
        """A plotfile difference between the two tolerances is a change by the absolute one."""
        self.new_flow("1.0001", "1.0001")
        self.collect("A", "B")
        self.assertEqual(self.files(), ["golds/Flow/Header"])

    def test_decrease_and_small_column(self):
        """A decrease counts by its size; a column below 1e-4 is measured against 1e-4."""
        self.write(self.source / "cases/A/span.dat.gold", "time load tiny\n0 10 1e-9\n1 20 1e-9\n")
        self.write(self.root / "build/A/span.dat", "time load tiny\n0 10 3e-9\n1 15 1e-9\n")
        self.assertIn("  span.dat.gold: load 20 -> 15 (25 % of the column's largest)", self.collect("A")[0])
        self.write(self.source / "cases/A/span.dat.gold", "time sway\n0 0.02\n")
        self.write(self.root / "build/A/span.dat", "time sway\n0 0.03\n")
        self.assertIn("  span.dat.gold: sway 0.02 -> 0.03 (50 % of the column's largest)", self.collect("A")[0])

    def test_new_gold(self):
        """A log without a gold is collected."""
        (self.source / "cases/A/span.dat.gold").unlink()
        self.assertIn("  span.dat.gold: new", self.collect("A")[0])
        self.assertEqual(self.files(), ["cases/A/span.dat.gold"])

    def test_shared_gold_must_agree(self):
        """Two failed tests with one gold and two flows give nothing, but another test's files stay."""
        self.tests["C"] = self.add_test("C")
        self.tests["C"]["PLOT_GOLD"] = str(self.source / "golds/Other")
        self.write(self.source / "golds/Other/Header", "4.0")
        self.new_flow("2.0", "3.0")
        self.write(self.root / "build/B/span.dat", "time load\n0 10\n1 25\n")
        report, held_back = self.collect("A", "B", "C")
        self.assertTrue(held_back)
        self.assertIn("B and A share it but wrote different plotfiles", report[0])
        self.assertEqual(self.files(), ["golds/Other/Header"])

    def test_shared_gold_must_suit_a_passed_test(self):
        """A changed gold that a passed test shares would break that test."""
        self.new_flow("2.0", "1.0")
        self.write(self.root / "build/B/conductor_run.txt", "passed\n")
        self.assertTrue(self.collect("A")[1])
        self.assertFalse(self.out.exists())

    def test_nan(self):
        """A log or a plotfile with a NaN is held back; the test's other files are not."""
        self.write(self.root / "build/A/span.dat", "time load\n0 10.001\n1 -inf\n")
        self.assertIn("  span.dat.gold: no gold, load holds a NaN or an infinity", self.collect("A")[0])
        self.write(self.root / "build/A/span.dat", "time load\n0 10.001\n1 nan\n")
        self.write(self.root / "build/A/conductors/table.csv", "name,peak\nT1,6\n")
        report, held_back = self.collect("A")
        self.assertTrue(held_back)
        self.assertIn("  span.dat.gold: no gold, load holds a NaN or an infinity", report)
        self.assertEqual(self.files(), ["cases/A/table.csv.moordyn.gold"])

    def test_log_without_rows(self):
        """A log that holds only its header, or nothing, is no gold."""
        for text in ("time load\n", "time load\n\n", ""):
            self.write(self.root / "build/A/span.dat", text)
            report, held_back = self.collect("A")
            self.assertTrue(held_back)
            self.assertIn("  span.dat.gold: no gold, the run's span.dat holds no data rows", report)
            self.assertFalse(self.out.exists())
        self.write(self.root / "build/A/span.dat", "time load\n0 11\n")
        self.assertFalse(self.collect("A")[1])
        self.assertEqual(self.files(), ["cases/A/span.dat.gold"])

    def test_totals(self):
        """A run that agrees with its golds and fails on TOTALS gives nothing; one that stopped before says so."""
        self.tests["A"]["TOTALS"] = "conductors/total.dat"
        self.write(self.root / "build/A/conductor_run.txt", "agreed\n")
        self.write(self.root / "build/A/span.dat", "time load\n0 10\n1 20.0\n")
        report, held_back = self.collect("A")
        self.assertFalse(held_back)
        self.assertEqual(len(report), 1)
        self.assertIn("The check of conductors/total.dat failed", report[0])
        self.assertFalse(self.out.exists())
        self.write(self.root / "build/A/conductor_run.txt", "ran\n")
        self.assertIn("  conductors/total.dat: not checked, the test stopped before it", self.collect("A")[0])
        self.assertNotIn("not checked", "\n".join(self.collect("B")[0]))

    def test_shared_gold_of_a_failed_simulation(self):
        """A test whose simulation failed has no say in the gold it shares."""
        self.new_flow("2.0", "3.0")
        (self.root / "build/B/conductor_run.txt").unlink()
        report, held_back = self.collect("A", "B")
        self.assertTrue(held_back)
        self.assertIn("B: no golds, the simulation failed", report)
        self.assertEqual(self.files(), ["golds/Flow/Header"])

    def test_nan_plotfile(self):
        """A plotfile with a NaN is no gold."""
        self.tests.pop("B")
        self.write(self.root / "build/A/plt/Header", "nan")
        report, held_back = self.collect("A")
        self.assertTrue(held_back)
        self.assertIn("A's plotfile does not compare equal to itself", report[0])
        self.assertFalse(self.out.exists())

    def test_stopped_run(self):
        """A run that lacks a file, or whose simulation failed after writing all of them, gives no golds."""
        self.new_flow("2.0", "2.0")
        for missing in ("plt/Header", "conductors/table.csv", "conductor_run.txt"):
            (self.root / "build/A" / missing).unlink()
            report, held_back = self.collect("A")
            self.assertTrue(held_back)
            self.assertIn("the simulation failed" if missing == "conductor_run.txt" else missing, report[0])
            self.assertFalse(self.out.exists())
            self.add_test("A")
            self.new_flow("2.0", "2.0")

    def test_stale_failure(self):
        """A test on ctest's list that has passed since gives nothing."""
        self.write(self.root / "build/A/conductor_run.txt", "passed\n")
        self.write(self.root / "build/A/span.dat", "time load\n0 10\n1 20.0\n")
        report, held_back = self.collect("A")
        self.assertFalse(held_back)
        self.assertIn("passed since", report[0])
        self.assertFalse(self.out.exists())

    def run_main(self, listing, *options):
        """main() with a stand-in for ctest that prints the listing and logs its arguments: (status, output)."""
        ctest = self.root / "ctest"
        self.write(self.root / "listing.json", json.dumps(listing))
        self.write(ctest, f'#!/bin/sh\necho "$@" > "{self.root}/ctest.args"\ncat "{self.root}/listing.json"\n')
        ctest.chmod(0o755)
        argv = ["collect", "--build-dir", str(self.root), "--out", str(self.out), "--ctest", str(ctest), *options]
        output = io.StringIO()
        with mock.patch.object(sys, "argv", argv), contextlib.redirect_stdout(output), \
                contextlib.redirect_stderr(output):
            return ccg.main(), output.getvalue()

    def test_main(self):
        """The exit status, the tests without golds, the configuration, and an output directory that exists."""
        (self.root / "build/A/conductor_run.txt").unlink()
        command = ["cmake"] + [f"-D{k}={v}" for k, v in self.tests["A"].items()] + ["-P", "/s/RunConductors.cmake"]
        listing = {"tests": [{"name": "A", "command": command}, {"name": "Restart", "command": ["cmake"]}]}
        self.assertEqual(self.run_main(listing), (0, f"ctest has recorded no failed test in {self.root}\n"))
        self.write(self.root / "Testing/Temporary/LastTestsFailed.log", "3:Restart\n")
        status, output = self.run_main(listing, "--config", "Debug")
        self.assertEqual(status, 0)
        self.assertRegex(output, "compare no gold.*: Restart")
        self.assertEqual((self.root / "ctest.args").read_text().split(), ["--show-only=json-v1", "-C", "Debug"])
        self.write(self.root / "Testing/Temporary/LastTestsFailed.log", "1:A\n")
        status, output = self.run_main(listing)
        self.assertEqual(status, 1)
        self.assertIn("A: no golds, the simulation failed", output)
        self.out.mkdir()
        with self.assertRaises(SystemExit):
            self.run_main(listing)

    def test_ctest_files(self):
        """The failed names and the -D definitions as ctest gives them."""
        self.assertEqual(ccg.failed_names(self.root), set())
        self.write(self.root / "Testing/Temporary/LastTestsFailed.log", "7:A\n12:B\n")
        self.assertEqual(ccg.failed_names(self.root), {"A", "B"})
        listing = {"tests": [
            {"name": "A", "command": ["cmake", "-DLOG=x", "-DOPTIONS=k=1 l=2", "-P", "/s/RunConductors.cmake"]},
            {"name": "Other", "command": ["cmake", "-P", "/s/RunRestartParity.cmake"]},
            {"name": "NotBuilt"}]}
        self.assertEqual(ccg.gold_tests(listing), {"A": {"LOG": "x", "OPTIONS": "k=1 l=2"}})


if __name__ == "__main__":
    unittest.main()
