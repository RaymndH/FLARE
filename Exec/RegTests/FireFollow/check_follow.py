#!/usr/bin/env python3
"""Checks on the FireFollow regression test (run_follow.sh). Standard library only.

front     the arrival time of every fire cell equals that of the same fire without a
          second level (follow, cap), or at level 1's time step (finer_dt)
box       at every regrid check the rectangle holds the burned area plus the margins,
          it grew on all four sides during the run, and most checks leave it alone
height    level 1 reaches the domain top in follow and stops 6 cells up in cap
heat      the fire warmed both levels
late      a fire lit at 20 s, with no level 1 before it, burns as without level 1 (to the
          fire's time step), and level 1 follows it
restart   the last fire and atmosphere plotfiles are byte-identical to the straight run's
          (follow, cap, finer_moist, late)
"""
import csv
import glob
import os
import sys

import erf_plotfile as pf

MARGIN = 100.0
results = []


def check(name, ok, detail):
    results.append(bool(ok))
    print(f"  {name:34s} {'PASS' if ok else 'FAIL'}  {detail}")


def last(kind, v):
    p = sorted(glob.glob(f"plt_{kind}_{v}_?????"))
    return p[-1] if p else None


def arrival(v):
    _, d = pf.read_fields(last("fire", v), ["fire_arrival_time"])
    return [c[0] for row in d["fire_arrival_time"] for c in row]


def boxes(v):
    r = [{k: float(x) if x else None for k, x in row.items()} for row in csv.DictReader(open(f"refine_{v}.csv"))]
    return [q for q in r if q["burned_x0_m"] is not None]


def same_data(a, b):
    fa = sorted(glob.glob(os.path.join(a, "Level_*", "Cell_D_*")))
    fb = sorted(glob.glob(os.path.join(b, "Level_*", "Cell_D_*")))
    return len(fa) > 0 and [os.path.relpath(p, a) for p in fa] == [os.path.relpath(p, b) for p in fb] and \
        all(open(x, "rb").read() == open(y, "rb").read() for x, y in zip(fa, fb))


for v, ref in (("follow", "single"), ("cap", "single"), ("finer_dt", "finer_ref")):
    a, b = arrival(v), arrival(ref)
    burned = sum(1 for t in b if t > 0.0)
    worst = max(abs(x - y) for x, y in zip(a, b))
    check(f"front of {v}", len(a) == len(b) and burned > 500 and worst <= 1e-9,
          f"{burned} cells burned after ignition, largest difference {worst:g} s from {ref}")

for v in ("follow", "cap", "finer_dt"):
    r = boxes(v)
    slack = min(min(q["burned_x0_m"] - q["box_x0_m"], q["box_x1_m"] - q["burned_x1_m"],
                    q["burned_y0_m"] - q["box_y0_m"], q["box_y1_m"] - q["burned_y1_m"]) for q in r)
    grew = all((r[0][k] - r[-1][k]) * s > 0 for k, s in
               (("box_x0_m", 1), ("box_x1_m", -1), ("box_y0_m", 1), ("box_y1_m", -1)))
    moves = sum(1 for q in r[1:] if q["changed"])
    check(f"box of {v}", slack >= MARGIN - 1e-6 and grew and moves < len(r) // 2,
          f"{len(r)} checks, {moves} changes after the first, smallest margin {slack:g} m, grew on all sides {grew}")

for v, nz in (("follow", 8), ("cap", 6)):
    b = pf.level_boxes(last("atm", v), 1)
    lo, hi = min(q[0][2] for q in b), max(q[1][2] for q in b)
    check(f"height of level 1 in {v}", (lo, hi) == (0, nz - 1), f"cells {lo} to {hi}")

for v in ("follow", "cap"):
    peak = []
    for lev in (0, 1):
        _, d = pf.read_fields(last("atm", v), ["theta"], lev)
        peak.append(max(x for row in d["theta"] for c in row for x in c if x == x) - 300.0)
    check(f"heat in {v}", peak[0] > 0.1 and peak[1] > 0.1, f"largest warming {peak[0]:.2f} K on level 0, {peak[1]:.2f} K on level 1")

a, b = arrival("three"), arrival("single")
worst = max((abs(x - y) for x, y in zip(a, b)), default=1e9)
check("front of three", len(a) == len(b) and worst == 0.0, f"largest difference {worst:g} s from single")
plt = last("atm", "three")
b = pf.level_boxes(plt, 2)   # cells of 12.5 m: x 500 to 800 m after the move
x0, x1 = min(q[0][0] for q in b) * 12.5, (max(q[1][0] for q in b) + 1) * 12.5
check("box of three", (x0, x1) == (500.0, 800.0), f"level 2 on x = {x0:g} to {x1:g} m after its regrid")
peak = []
for lev in (0, 1, 2):
    _, d = pf.read_fields(plt, ["theta"], lev)
    peak.append(max(x for row in d["theta"] for c in row for x in c if x == x) - 300.0)
check("heat in three", min(peak) > 0.1, "largest warming " + ", ".join(f"{q:.2f} K" for q in peak) + " on levels 0, 1, 2")

a, b = arrival("late"), arrival("late_ref")
burned = sum(1 for t in b if t > 0.0)
extra = sum(1 for x, y in zip(a, b) if (x > 0.0) != (y > 0.0))
worst = max((abs(x - y) for x, y in zip(a, b) if x > 0.0 and y > 0.0), default=1e9)
check("front of late", burned > 300 and extra <= burned // 20 and worst <= 1.0,
      f"{burned} cells burned in late_ref, {extra} in only one of the two, largest difference {worst:g} s")
r = boxes("late")
check("box of late", r[0]["time_s"] >= 20.0 and len(pf.level_boxes(last("atm", "late"), 1)) > 0,
      f"first box at {r[0]['time_s']:g} s")

for v, r in (("follow", "restart"), ("cap", "cap_restart"), ("finer_moist", "finer_restart"), ("late", "late_restart")):
    for kind in ("fire", "atm"):
        a, b = last(kind, v), last(kind, r)
        check(f"{kind} plotfile of {r}", a and b and a[-5:] == b[-5:] and same_data(a, b), f"{a} against {b}")

sys.exit(0 if all(results) else 1)
