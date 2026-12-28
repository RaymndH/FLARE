#!/usr/bin/env python3
"""Checks on restarts of a fire region on other numbers of ranks (run_region_restart.sh).
Standard library only.

fire, atm   every field of every level of the last plotfile equals the straight run's, cell by
            cell: the boxes may differ, so the files are not compared as bytes
grids       level 0 is re-made by the restart on 6 ranks and only by that one
"""
import glob
import sys

import erf_plotfile as pf

results = []


def check(name, ok, detail):
    results.append(bool(ok))
    print(f"  {name:28s} {'PASS' if ok else 'FAIL'}  {detail}")


def last(kind, v):
    p = sorted(q for q in glob.glob(f"plt_{kind}_{v}_?????") if q[-5:].isdigit())
    return p[-1] if p else None


def worst_difference(a, b):
    """(number of fields, largest difference, its field); NaN equals NaN"""
    names = pf._read_header(a)["names"]
    if names != pf._read_header(b)["names"] or pf.finest_level(a) != pf.finest_level(b):
        return 0, float("inf"), "different fields or levels"
    worst, where = 0.0, "-"
    for lev in range(pf.finest_level(a) + 1):
        da, db = (pf.read_fields(p, names, lev)[1] for p in (a, b))
        for f in names:
            for ra, rb in zip(da[f], db[f]):
                if repr(ra) == repr(rb):
                    continue
                for ca, cb in zip(ra, rb):
                    for x, y in zip(ca, cb):
                        if x != y and not (x != x and y != y):
                            d = abs(x - y)
                            if not d <= worst:   # NaN in one of the two counts
                                worst, where = (float("inf") if d != d else d), f"{f}, level {lev}"
    return len(names), worst, where


for v in ("lagged", "finer"):
    fire = last("fire", v)
    t = [c[0] for row in pf.read_fields(fire, ["fire_arrival_time"])[1]["fire_arrival_time"] for c in row]
    burned = sum(1 for x in t if x > 0.0)
    check(f"{v}: fire burned", burned > 500, f"{burned} cells after ignition, "
          f"{len(pf.level_boxes(fire, 0))} fire boxes, {len(pf.level_boxes(last('atm', v), 0))} level-0 boxes")
    for np in (4, 2, 6):
        r = f"{v}_np{np}"
        for kind in ("fire", "atm"):
            a, b = last(kind, v), last(kind, r)
            if not a or not b or a[-5:] != b[-5:]:
                check(f"{r}: {kind}", False, f"{a} against {b}")
                continue
            n, d, where = worst_difference(a, b)
            check(f"{r}: {kind}", n > 0 and d == 0.0, f"{n} fields at step {int(a[-5:])}, largest difference {d:g} ({where})")
        remade = "RESTART: reading level 0 onto new grids" in open(f"run_{r}.log").read()
        check(f"{r}: level-0 grids", remade == (np == 6), "re-made" if remade else "kept")

sys.exit(0 if all(results) else 1)
