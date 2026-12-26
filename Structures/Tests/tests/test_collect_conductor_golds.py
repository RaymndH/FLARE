#!/usr/bin/env python3
"""collect_conductor_golds.py on a made-up source and build tree, with a stand-in for fcompare
that compares one number per plotfile to the tolerance it is given. Standard library only."""

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import collect_conductor_golds as ccg  # noqa: E402  pylint: disable=wrong-import-position

FCOMPARE = """#!/bin/sh
# --abort_if_not_all_found -a -r RTOL --abs_tol ATOL GOLD NEW
awk -v a="$(cat "$7/Header")" -v b="$(cat "$8/Header")" -v t="$6" 'BEGIN { d = a - b; if (d < 0) d = -d; exit d > t }'
"""


class Collect(unittest.TestCase):
    """Two tests, A and B, share the plotfile gold Flow; each has a log and a .csv table."""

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
        for path in (run / "plt/Header", run / "plt/job_info"):
            self.write(path, "1.0")
        for path in (run / "span.dat", case / "span.dat.gold"):
            self.write(path, "time load\n0 10\n1 20\n")
        for path in (run / "conductors/table.csv", case / "table.csv.gold"):
            self.write(path, "name,peak\nT1,5\n")
        return {"WORKING_DIRECTORY": str(run), "PLTFILE": "plt", "LOG": "span.dat",
                "PLOT_GOLD": str(self.source / "golds/Flow"), "GOLD": str(case / "span.dat.gold"),
                "EXTRA_LOGS": "conductors/table.csv", "GOLD_DIR": str(case), "GOLD_SUFFIX": ".gold",
                "FCOMPARE": str(self.fcompare), "RTOL": "1e-6", "ATOL": "1e-6"}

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
        report, incomplete = self.collect("A", "B")
        self.assertEqual(self.files(), ["cases/A/span.dat.gold", "golds/Flow/Header"])
        self.assertEqual((self.out / "cases/A/span.dat.gold").read_text(), "time load\n0 10\n1 25\n")
        self.assertEqual(incomplete, [])
        self.assertIn("  span.dat.gold: load 20 -> 25 (25 % of the column's largest)", report)
        self.assertIn("  Flow: changed, see A", report)

    def test_csv_change_is_reported(self):
        """A comma-separated table is read by its columns."""
        self.write(self.root / "build/A/conductors/table.csv", "name,peak\nT1,6\n")
        report, _ = self.collect("A")
        self.assertIn("  table.csv.gold: peak 5 -> 6 (20 % of the column's largest)", report)
        self.assertEqual(self.files(), ["cases/A/table.csv.gold"])

    def test_passed_test_gives_nothing(self):
        """Only failed tests are collected."""
        self.write(self.root / "build/A/span.dat", "time load\n0 10\n1 25\n")
        self.assertEqual(self.collect(), ([], []))
        self.assertFalse(self.out.exists())

    def test_shared_gold_must_agree(self):
        """Two failed tests with one gold and two flows stop the script."""
        self.new_flow("2.0", "3.0")
        with self.assertRaisesRegex(SystemExit, "B and A share the gold Flow"):
            self.collect("A", "B")

    def test_shared_gold_must_suit_a_passed_test(self):
        """A changed gold that a passed test shares would break that test."""
        self.new_flow("2.0", "1.0")
        with self.assertRaisesRegex(SystemExit, "B and A share the gold Flow"):
            self.collect("A")

    def test_stopped_run(self):
        """A run that stopped early gives no golds."""
        (self.root / "build/A/conductors/table.csv").unlink()
        self.new_flow("2.0", "2.0")
        report, incomplete = self.collect("A")
        self.assertEqual(incomplete, ["A"])
        self.assertIn("table.csv", report[0])
        self.assertFalse(self.out.exists())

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
