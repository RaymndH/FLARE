#!/usr/bin/env python3
"""Collect what failed conductor gold tests wrote, laid out as FLARE's gold files.

    collect_conductor_golds.py --build-dir BUILD --out OUT [--config CONFIG] [--ctest CTEST]

Run it after `ctest -L conductors`. It reads the failed tests from
BUILD/Testing/Temporary/LastTestsFailed.log and, for each that Structures/Tests/RunConductors.cmake
runs, the files it compares from its ctest command. RunConductors.cmake stops at the first
difference, the plotfile's, so the changes of the logs behind it show only here.

- A plotfile that fcompare finds different from its gold is copied to OUT/<the gold's path in the
  repository>, without job_info. Every test that shares the gold and whose simulation ended well must
  have written the same plotfile, to the tests' own tolerances: if one did not, the failed tests that
  share it give nothing.
- A log whose text differs from its gold's is copied likewise, and the column that changed most is
  reported with its gold and new values.
- A test whose simulation failed or did not write all its files gives nothing, and neither does a
  file that holds a NaN or an infinity, or a log without a row under its header.
- A test whose files all agree but whose TOTALS check failed is named, with nothing to copy.
- ctest leaves its list of failures in place when a later run passes. A listed test that has passed
  since is named and gives nothing.

The exit status is 1 when a file was held back. OUT can be copied over a checkout; the stub's and
MoorDyn-C's builds each give their own logs, so both are needed. The script changes no gold itself:
a difference may be a fault in the code, so explain it before a gold is replaced.
"""

import argparse
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path

RUNNER = "RunConductors.cmake"
NOT_IN_GOLDS = {"job_info"}
RUN_STATE = "conductor_run.txt"  # RunConductors.cmake writes "ran", then "agreed", then "passed"


def failed_names(build):
    """Names in LastTestsFailed.log ("12:Name" per line). ctest keeps the file when a later run passes."""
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


def run_state(defs):
    """How far RunConductors.cmake came: "" (the simulation did not end well), "ran" (it did),
    "agreed" (the plotfile and the logs agree with their golds) or "passed" (all checks)."""
    state = Path(defs["WORKING_DIRECTORY"]) / RUN_STATE
    return state.read_text().strip() if state.is_file() else ""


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


def has_data(path):
    """Whether a log has a row under its header."""
    return sum(1 for line in path.read_text().splitlines() if line.strip()) > 1


def not_finite(path):
    """The column of the first NaN or infinity in a log, or None."""
    rows = read_table(path)
    for row in rows[1:]:
        for col, text in enumerate(row):
            try:
                if not math.isfinite(float(text)):
                    return rows[0][col] if col < len(rows[0]) else f"column {col + 1}"
            except ValueError:
                pass
    return None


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


def new_plot_golds(tests, failed):
    """Of the failed tests' plotfiles: ({gold: the test whose plotfile is the new one}, {gold: why there is none})."""
    chosen, refused = {}, {}
    for name in failed:
        defs = tests[name]
        gold, plotfile = Path(defs["PLOT_GOLD"]), plotfile_of(defs)
        if gold in chosen or compare_plotfiles(defs, gold, plotfile)[0]:
            continue
        chosen[gold] = name
        # fcompare finds a NaN different from itself
        same, output = compare_plotfiles(defs, plotfile, plotfile)
        if not same:
            refused[gold] = f"{name}'s plotfile does not compare equal to itself (a NaN, or fcompare failed):\n{output}"
    # a new shared gold must suit all its tests, those that passed on the old one included
    for name, defs in tests.items():
        gold = Path(defs["PLOT_GOLD"])
        if gold not in chosen or gold in refused or name == chosen[gold] or not run_state(defs):
            continue
        same, output = compare_plotfiles(defs, plotfile_of(tests[chosen[gold]]), plotfile_of(defs))
        if not same:
            refused[gold] = f"{name} and {chosen[gold]} share it but wrote different plotfiles:\n{output}"
    return chosen, refused


def collect(tests, failed, source, out):
    """Copy the changed files of the failed tests to out; return (report lines, whether a file was held back)."""
    def in_out(gold):
        target = out / Path(gold).resolve().relative_to(source.resolve())
        target.parent.mkdir(parents=True, exist_ok=True)
        return target

    report, held_back, complete = [], False, []
    for name in (n for n in tests if n in failed):
        defs = tests[name]
        needed = [plotfile_of(defs) / "Header"] + [new for new, _ in log_pairs(defs)]
        missing = [str(path) for path in needed if not path.is_file()]
        if run_state(defs) == "passed":
            report.append(f"{name}: no golds, it has passed since ctest listed it")
        elif run_state(defs) == "agreed":
            report.append(f"{name}: no golds, the run agrees with them. The check of {defs.get('TOTALS')} failed: "
                          "see the test's output")
        elif missing or not run_state(defs):
            held_back = True
            report.append(f"{name}: no golds, " + (f"the run did not write {', '.join(missing)}" if missing
                                                   else "the simulation failed"))
        else:
            complete.append(name)

    chosen, refused = new_plot_golds(tests, complete)
    for gold, why in refused.items():
        held_back = True
        report.append(f"{gold.name}: no gold. {why}")
    for name in complete:
        defs = tests[name]
        gold = Path(defs["PLOT_GOLD"])
        if gold in refused:
            report.append(f"{name}: no golds, see {gold.name}")
            continue
        report.append(f"{name}:")
        if chosen.get(gold) == name:
            shutil.copytree(plotfile_of(defs), in_out(gold), ignore=lambda _, names: NOT_IN_GOLDS & set(names))
            report.append(f"  {gold.name}: changed")
        else:
            report.append(f"  {gold.name}: " + (f"changed, see {chosen[gold]}" if gold in chosen else "unchanged"))
        if defs.get("TOTALS"):
            report.append(f"  {defs['TOTALS']}: not checked, the test stopped before it")
        for new, gold in log_pairs(defs):
            bad = not_finite(new)
            if not has_data(new):
                held_back = True
                report.append(f"  {gold.name}: no gold, the run's {new.name} holds no data rows")
            elif bad is not None:
                held_back = True
                report.append(f"  {gold.name}: no gold, {bad} holds a NaN or an infinity")
            elif gold.is_file() and new.read_text() == gold.read_text():
                report.append(f"  {gold.name}: unchanged")
            else:
                shutil.copyfile(new, in_out(gold))
                report.append(f"  {gold.name}: {largest_change(new, gold) if gold.is_file() else 'new'}")
    return report, held_back


def main():
    """Read the arguments, collect, print the report."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--build-dir", type=Path, required=True, help="the build ctest ran in")
    parser.add_argument("--out", type=Path, required=True, help="a directory that does not exist yet")
    parser.add_argument("--config", default="", help="the configuration (ctest -C), for a multi-config build")
    parser.add_argument("--ctest", default="ctest", help="the ctest to call")
    args = parser.parse_args()
    if args.out.exists():
        parser.error(f"{args.out} exists: the files of two runs must not mix")
    failed = failed_names(args.build_dir)
    command = [args.ctest, "--show-only=json-v1"] + (["-C", args.config] if args.config else [])
    listing = subprocess.run(command, cwd=args.build_dir, stdout=subprocess.PIPE, text=True, check=True).stdout
    tests = gold_tests(json.loads(listing))
    report, held_back = collect(tests, failed, Path(__file__).resolve().parents[2], args.out)
    others = sorted(failed - set(tests))
    if others:
        report.append("Failed tests that compare no gold, or that ctest lists without a command: " + ", ".join(others))
    if not failed:
        report.append(f"ctest has recorded no failed test in {args.build_dir}")
    print("\n".join(report))
    return 1 if held_back else 0


if __name__ == "__main__":
    sys.exit(main())
