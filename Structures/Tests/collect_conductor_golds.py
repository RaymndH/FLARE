#!/usr/bin/env python3
"""Collect what failed conductor gold tests wrote, laid out as FLARE's gold files.

    collect_conductor_golds.py --build-dir BUILD --out OUT [--ctest CTEST]

Run it after `ctest -L conductors`. It reads the failed tests from
BUILD/Testing/Temporary/LastTestsFailed.log and, for each that Structures/Tests/RunConductors.cmake
runs, the files it compares from its ctest command. RunConductors.cmake stops at the first
difference, the plotfile's, so the changes of the logs behind it show only here.

- A plotfile that fcompare finds different from its gold is copied to OUT/<the gold's path in the
  repository>, without job_info. Every test that shares the gold must have written the same
  plotfile, to the tests' own tolerances: the script stops if one did not.
- A log whose text differs from its gold's is copied likewise, and the column that changed most is
  reported with its gold and new values.
- A failed test whose run did not write all its files gives nothing, and the exit status is 1.

OUT can be copied over a checkout. The script changes no gold itself: a difference may be a fault
in the code, so explain it before a gold is replaced.
"""

import argparse
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

RUNNER = "RunConductors.cmake"
NOT_IN_GOLDS = {"job_info"}


def failed_names(build):
    """Names in LastTestsFailed.log ("12:Name" per line); empty when the last run had no failure."""
    log = build / "Testing" / "Temporary" / "LastTestsFailed.log"
    if not log.is_file():
        return set()
    return {line.split(":", 1)[1].strip() for line in log.read_text().splitlines() if ":" in line}


def gold_tests(listing):
    """{test name: its -D definitions} for the tests RunConductors.cmake runs, in ctest's order."""
    tests = {}
    for test in listing["tests"]:
        command = test.get("command", [])
        if any(Path(word).name == RUNNER for word in command):
            tests[test["name"]] = dict(word[2:].split("=", 1) for word in command
                                       if word.startswith("-D") and "=" in word)
    return tests


def plotfile_of(defs):
    """The plotfile the test's run writes."""
    return Path(defs["WORKING_DIRECTORY"]) / defs["PLTFILE"]


def log_pairs(defs):
    """(file the run writes, its gold) for the span's log and the further logs."""
    run = Path(defs["WORKING_DIRECTORY"])
    pairs = [(run / defs["LOG"], Path(defs["GOLD"]))]
    for extra in defs.get("EXTRA_LOGS", "").split():
        pairs.append((run / extra, Path(defs["GOLD_DIR"]) / (Path(extra).name + defs["GOLD_SUFFIX"])))
    return pairs


def compare_plotfiles(defs, gold, plotfile):
    """Whether fcompare finds the two the same to the test's tolerances, and its output."""
    result = subprocess.run([defs["FCOMPARE"], "--abort_if_not_all_found", "-a", "-r", defs["RTOL"],
                             "--abs_tol", defs["ATOL"], str(gold), str(plotfile)],
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=False)
    return result.returncode == 0, result.stdout


def read_table(path):
    """The fields of each line of a log, separated by blanks or commas."""
    return [re.split(r"[,\s]+", line.strip()) for line in path.read_text().splitlines()]


def largest_change(new, gold):
    """The column with the largest change relative to the column's largest gold magnitude."""
    rows_new, rows_gold = read_table(new), read_table(gold)
    if [len(row) for row in rows_new] != [len(row) for row in rows_gold]:
        return "the tables have different shapes"
    scale, change = {}, {}
    for row_new, row_gold in zip(rows_new[1:], rows_gold[1:]):
        for col, (a, b) in enumerate(zip(row_new, row_gold)):
            try:
                x, y = float(a), float(b)
            except ValueError:
                continue
            scale[col] = max(scale.get(col, 0.0), abs(y))
            if abs(x - y) > change.get(col, (0.0,))[0]:
                change[col] = (abs(x - y), b, a)
    # below 1e-4 RunConductors.cmake counts an ungrouped value as zero
    parts = {col: c[0] / max(scale[col], 1e-4) for col, c in change.items()}
    if not parts:
        return "only text differs"
    col = max(parts, key=lambda c: parts[c])
    return (f"{rows_gold[0][col]} {change[col][1]} -> {change[col][2]} "
            f"({100 * parts[col]:.3g} % of the column's largest)")


def collect(tests, failed, source, out):
    """Copy the changed files of the failed tests to out; return (report lines, tests without files)."""
    def in_out(gold):
        return out / Path(gold).resolve().relative_to(source.resolve())

    report, incomplete, new_golds = [], [], {}
    for name, defs in tests.items():
        if name not in failed:
            continue
        needed = [plotfile_of(defs) / "Header"] + [new for new, _ in log_pairs(defs)]
        missing = [str(path) for path in needed if not path.is_file()]
        if missing:
            incomplete.append(name)
            report.append(f"{name}: no golds, the run did not write {', '.join(missing)}")
            continue
        report.append(f"{name}:")
        plot_gold = Path(defs["PLOT_GOLD"])
        if plot_gold in new_golds:
            report.append(f"  {plot_gold.name}: changed, see {new_golds[plot_gold]}")
        elif compare_plotfiles(defs, plot_gold, plotfile_of(defs))[0]:
            report.append(f"  {plot_gold.name}: unchanged")
        else:
            shutil.copytree(plotfile_of(defs), in_out(plot_gold),
                            ignore=lambda _, names: NOT_IN_GOLDS & set(names))
            new_golds[plot_gold] = name
            report.append(f"  {plot_gold.name}: changed")
        for new, gold in log_pairs(defs):
            if gold.is_file() and new.read_text() == gold.read_text():
                report.append(f"  {gold.name}: unchanged")
                continue
            in_out(gold).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(new, in_out(gold))
            report.append(f"  {gold.name}: {largest_change(new, gold) if gold.is_file() else 'new'}")

    # a changed shared gold must suit all its tests, those that passed on the old one included
    for name, defs in tests.items():
        plot_gold = Path(defs["PLOT_GOLD"])
        if plot_gold not in new_golds or name == new_golds[plot_gold] or name in incomplete:
            continue
        if not (plotfile_of(defs) / "Header").is_file():
            report.append(f"{name}: did not run, so its plotfile was not checked against {new_golds[plot_gold]}'s")
            continue
        same, output = compare_plotfiles(defs, in_out(plot_gold), plotfile_of(defs))
        if not same:
            raise SystemExit(f"{name} and {new_golds[plot_gold]} share the gold {plot_gold.name} "
                             f"but wrote different plotfiles:\n{output}")
    return report, incomplete


def main():
    """Read the arguments, collect, print the report."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--build-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="a directory that does not exist yet")
    parser.add_argument("--ctest", default="ctest")
    args = parser.parse_args()
    if args.out.exists():
        parser.error(f"{args.out} exists: the files of two runs must not mix")
    listing = subprocess.run([args.ctest, "--show-only=json-v1"], cwd=args.build_dir,
                             stdout=subprocess.PIPE, text=True, check=True).stdout
    source = Path(__file__).resolve().parents[2]
    report, incomplete = collect(gold_tests(json.loads(listing)), failed_names(args.build_dir), source, args.out)
    print("\n".join(report) if report else "No conductor gold test failed")
    return 1 if incomplete else 0


if __name__ == "__main__":
    sys.exit(main())
