#!/usr/bin/env python3
"""Checks on the wind the fire takes from a finer level (run_finer_wind.sh). Standard library only.

    python3 check_finer_wind.py write_maps   # the roughness maps of the two levels
    python3 check_finer_wind.py              # the checks

The fire steps before the atmosphere's levels do, so its reference wind in the fire plotfile of
step 4 comes from the atmosphere plotfile of step 3. wind_interp is nearest: a fire cell takes
the lowest cell of the column that holds it, on level 1 inside level 1's box and on level 0
outside.

inside, outside   every fire cell has that wind (wind), or that wind times
                  ln(6.1 / z0) / ln(z / z0), z the height of that lowest centre and z0 the
                  roughness of that column on that level (wind_z0)
apart             inside the box the wind level 0 would have given is far from the fire's: a
                  fire that ignored level 1 (or level 1's roughness) fails
"""
import math
import sys

import erf_plotfile as pf

L, NX, Z_REF = 1600.0, 32, 6.1
TOL = 1e-10
results = []


def z0_of(level, x):
    """the column's roughness: another map on each level, both changing under level 1's box"""
    return ((0.03, 0.5), (0.08, 0.2))[level][0 if x < 600.0 else 1]


def write_maps():
    for level in (0, 1):
        n = NX * 2 ** level
        with open(f"z0_level{level}.txt", "w") as f:
            for j in range(n + 1):
                for i in range(n + 1):
                    # a column takes the value of its lower corner
                    f.write(f"{i * L / n} {j * L / n} {z0_of(level, (i + 0.5) * L / n)}\n")


def check(name, ok, detail):
    results.append(bool(ok))
    print(f"  {name:18s} {'PASS' if ok else 'FAIL'}  {detail}")


def main():
    for v in ("wind", "wind_z0"):
        hdr, fire = pf.read_fields(f"plt_fire_{v}_00004", ["fire_wind_ref_u", "fire_wind_ref_v"])
        atm = f"plt_atm_{v}_00003"
        wind = [pf.read_fields(atm, ["x_velocity", "y_velocity"], lev)[1] for lev in (0, 1)]
        boxes = pf.level_boxes(atm, 1)
        dz = 400.0 / 8

        def level_wind(lev, x, y):
            h = L / (NX * 2 ** lev)
            i, j, z = int(x / h), int(y / h), 0.5 * dz / 2 ** lev
            z0 = z0_of(lev, x)
            f = math.log(Z_REF / z0) / math.log(z / z0) if v == "wind_z0" else 1.0
            return [wind[lev][c][i][j][0] * f for c in ("x_velocity", "y_velocity")]

        def in_box(x, y):
            i, j = int(x / 25.0), int(y / 25.0)
            return any(lo[0] <= i <= hi[0] and lo[1] <= j <= hi[1] for lo, hi in boxes)

        count, worst, apart = [0, 0], [0.0, 0.0], float("inf")
        u, w = fire["fire_wind_ref_u"], fire["fire_wind_ref_v"]
        for i in range(len(u)):
            x = hdr["prob_lo"][0] + (i + 0.5) * hdr["dx"][0]
            for j in range(len(u[0])):
                y = hdr["prob_lo"][1] + (j + 0.5) * hdr["dx"][1]
                got, lev = (u[i][j][0], w[i][j][0]), int(in_box(x, y))
                want = level_wind(lev, x, y)
                count[lev] += 1
                worst[lev] = max(worst[lev], math.dist(got, want) / math.hypot(*want))
                if lev == 1:
                    apart = min(apart, math.dist(got, level_wind(0, x, y)) / math.hypot(*got))
        for lev, name in ((1, "inside"), (0, "outside")):
            check(f"{name}, {v}", count[lev] > 200 and worst[lev] <= TOL,
                  f"{count[lev]} fire cells, largest relative difference from level {lev}'s wind {worst[lev]:.1e}")
        check(f"apart, {v}", count[1] > 200 and apart > 0.02,
              f"level 0's wind differs from the fire's by at least {100.0 * apart if count[1] else 0.0:.1f} % inside")
    return 0 if all(results) else 1


if __name__ == "__main__":
    if sys.argv[1:] == ["write_maps"]:
        write_maps()
    else:
        sys.exit(main())
