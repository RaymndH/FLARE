#!/usr/bin/env python3
"""RunConductors.cmake on a made-up run: shell scripts stand in for the simulation and fcompare.

    test_run_conductors.py [CMAKE]

The simulation copies the files of a directory into the run's; fcompare compares the plotfiles' text.
Standard library only."""

import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

RUNNER = Path(__file__).resolve().parents[1] / "RunConductors.cmake"
CMAKE = "cmake"

LOG = "time load\n0 10.5\n1 20.5\n"
TABLE = "name,peak\nT1,300.0104165\n"
TOTALS = "time dx dy dz fx fy fz sx sy sz\n1 0 0 0 5 0 0 5 0 0\n"


class Run(unittest.TestCase):
    """A run that agrees with its golds; each test changes one file."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.run_dir, self.written, self.golds = (self.root / name for name in ("run", "written", "golds"))
        (self.run_dir / "conductors").mkdir(parents=True)
        self.script("simulation", f'cp -R "{self.written}/." .')
        self.script("fcompare", 'for a; do gold=$new; new=$a; done; cmp "$gold/Header" "$new/Header"')
        for name, text in (("plt/Header", "flow"), ("span.dat", LOG), ("conductors/table.csv", TABLE),
                           ("conductors/total.dat", TOTALS)):
            self.write(self.written / name, text)
        for name, text in (("plt/Header", "flow"), ("span.dat.gold", LOG), ("table.csv.gold", TABLE)):
            self.write(self.golds / name, text)
        self.defs = {"TEST_EXE": self.root / "simulation", "FCOMPARE": self.root / "fcompare", "INPUT": "deck",
                     "WORKING_DIRECTORY": self.run_dir, "PLTFILE": "plt", "PLOT_GOLD": self.golds / "plt",
                     "LOG": "span.dat", "GOLD": self.golds / "span.dat.gold", "SIGDIGITS": 6,
                     "TOTALS": "conductors/total.dat", "EXTRA_LOGS": "conductors/table.csv",
                     "GOLD_DIR": self.golds, "GOLD_SUFFIX": ".gold"}

    def script(self, name, body):
        """An executable shell script."""
        self.write(self.root / name, f"#!/bin/sh\n{body}\n")
        (self.root / name).chmod(0o755)

    @staticmethod
    def write(path, text):
        """Write text to path, making its directory."""
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)

    def check(self, state, message=""):
        """Run it: it must leave this state, fail unless the state is "passed", and print the message."""
        command = [CMAKE] + [f"-D{key}={value}" for key, value in self.defs.items()] + ["-P", str(RUNNER)]
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
        output = " ".join(result.stdout.split())  # cmake wraps its messages
        self.assertEqual(result.returncode == 0, state == "passed", output)
        self.assertIn(message, output)
        path = self.run_dir / "conductor_run.txt"
        self.assertEqual(path.read_text().strip() if path.is_file() else "", state)

    def test_pass(self):
        """Everything agrees, also in a directory that holds an earlier run, and with nothing optional."""
        self.check("passed", "agrees with its gold (3 lines)")
        self.check("passed")
        self.defs.update(TOTALS="", EXTRA_LOGS="")
        self.check("passed")
        self.assertTrue((self.run_dir / "conductors").is_dir())

    def test_differences(self):
        """A plotfile, a log or a table that differs, and a simulation that fails."""
        self.write(self.written / "conductors/table.csv", TABLE.replace("300.01", "300.02"))
        self.check("ran", "conductors/table.csv differs from its gold")
        self.write(self.written / "span.dat", LOG.replace("20.5", "20.6"))
        self.check("ran", "span.dat differs from its gold")
        self.write(self.written / "plt/Header", "other flow")
        self.check("ran", "the plotfile differs from its gold")
        self.script("simulation", "exit 3")
        self.check("", "the simulation failed (3)")

    def test_no_data_rows(self):
        """Two headers agree, but there is nothing to compare."""
        header = LOG.splitlines(keepends=True)[0]
        for text in (header, ""):
            self.write(self.written / "span.dat", text)
            self.write(self.golds / "span.dat.gold", text)
            self.check("ran", "span.dat holds no data rows")

    def test_earlier_files(self):
        """A file that an earlier run left does not stand in for one this run did not write."""
        self.check("passed")
        for name, state, message in (("conductors/total.dat", "agreed", "the run wrote no conductors/total.dat"),
                                     ("conductors/table.csv", "ran", "the run wrote no conductors/table.csv"),
                                     ("span.dat", "ran", "the run wrote no span.dat"),
                                     ("plt", "ran", "the plotfile differs from its gold")):
            path = self.written / name
            shutil.rmtree(path) if path.is_dir() else path.unlink()
            self.check(state, message)

    def test_no_gold(self):
        """A log without a gold fails."""
        (self.golds / "span.dat.gold").unlink()
        self.check("ran", "no gold")

    def test_table_as_log(self):
        """A comma-separated table given as LOG is compared by its columns, to SIGDIGITS digits."""
        self.defs.update(LOG="conductors/table.csv", GOLD=self.golds / "table.csv.gold", EXTRA_LOGS="")
        self.write(self.written / "conductors/table.csv", TABLE.replace("4165", "4166"))
        self.check("passed")
        self.write(self.written / "conductors/table.csv", TABLE.replace("300.01", "300.02"))
        self.check("ran", "conductors/table.csv differs from its gold")

    def test_totals(self):
        """The source must integrate to the force, after the golds agree."""
        self.write(self.written / "conductors/total.dat", TOTALS.replace("5 0 0\n", "5.1 0 0\n"))
        self.check("agreed", "differs from the force on the air")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        CMAKE = sys.argv.pop(1)
    unittest.main()
