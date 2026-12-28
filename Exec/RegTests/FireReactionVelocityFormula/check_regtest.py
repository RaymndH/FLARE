#!/usr/bin/env python3
"""FireReactionVelocityFormula check: for each combination of
erf.fire.reaction_velocity_formula ("albini" | "rothermel"),
erf.fire.wrf_bmst_compat (false | true) and erf.fire.wrf_net_fuel_load_formula
("rothermel" | "wrf") that is run, calm and at 4.005 m/s, does the head rate
ERF writes (head_ros_ms of the fire statistics CSV) equal the
closed-form Rothermel rate of that combination?

The closed form below is written from the papers (Rothermel 1972 with
Albini's 1976 A, or Rothermel's own Eq. 39 A) in ERF's single-class layout:
the 1-h SAV as the bed SAV and w_n = w_0 (1 - S_T), or w_0 / (1 + S_T) with
the "wrf" net load. It checks that the options reach the solver on the
uniform-fuel path and on the per-fuel table of a fuel map; it is not a
comparison with WRF-Fire.

The per-cell coefficients of erf.fire.moisture_dynamic are built from moistures
the run computes. There the pair "cell_wn" / "cell" is checked: the rate is
linear in the net load, so whatever the moisture the ratio of the two head
rates is 1/(1 - S_T^2).

Pass/fail: every run's relative error must be below TOL_PCT. The case itself
is checked too: for every pair of combinations, at least one wind must put
their closed forms more than SEP_PCT apart (twice the tolerance), so a run that
ignored an option lands outside the tolerance in at least one of its two runs.
At 4.005 m/s the albini pair is only 0.006 % apart; the calm runs separate it.

    python3 check_regtest.py              # check the runs in this directory
    python3 check_regtest.py --self-test  # the checker's own pass/fail logic
"""

import csv
import itertools
import math
import os
import sys
import tempfile

WINDS = {"calm": 0.0, "wind": 4.005}
M1 = 0.06
TOL_PCT = 0.01         # the CSV carries six significant digits
SEP_PCT = 2 * TOL_PCT  # the smallest separation of a pair over the two winds
COMBOS = ("albini", "albini_bmst", "rothermel", "rothermel_bmst", "rothermel_bmst_wn")
FM1 = dict(w0=0.034, sigma=3500.0, delta=1.0, Mx=0.12, h=8000.0, S_T=0.0555, S_e=0.010, rho_p=32.0)
# deck: (reaction_velocity_formula, wrf_bmst_compat, wrf_net_fuel_load_formula)
DECKS = {
    "albini":                ("albini", False, "rothermel"),
    "albini_bmst":           ("albini", True, "rothermel"),
    "rothermel":             ("rothermel", False, "rothermel"),
    "rothermel_bmst":        ("rothermel", True, "rothermel"),
    "rothermel_bmst_map":    ("rothermel", True, "rothermel"),
    "rothermel_bmst_wn":     ("rothermel", True, "wrf"),
    "rothermel_bmst_wn_map": ("rothermel", True, "wrf"),
}
# the per-cell pair: (deck with the "wrf" net load, its reference)
CELL_PAIR = ("cell_wn", "cell")
CELL_RATIO = 1.0 / (1.0 - FM1["S_T"] ** 2)


def rothermel_fm1(formula, wrf_bmst_compat, net_load, M_f, U):
    """Head rate [m/s] of FM1 (only a 1-h load, so the dead-weighted moisture
    is M1) at midflame wind U [m/s], no slope, no wind cap."""
    fp = FM1
    w0 = fp['w0']
    if wrf_bmst_compat:
        w0 = w0 * (1.0 - M_f / (1.0 + M_f))
    w_n = w0 / (1 + fp['S_T']) if net_load == "wrf" else w0 * (1 - fp['S_T'])
    rho_b = w0 / fp['delta']
    beta = rho_b / fp['rho_p']
    s = max(fp['sigma'], 100.0)
    beta_op = 3.348 * s ** -0.8189
    s15 = s ** 1.5
    Gmax = s15 / (495.0 + 0.0594 * s15)
    A = (1.0 / (4.774 * s ** 0.1 - 7.27)) if formula == "rothermel" else (133.0 * s ** -0.7913)
    br = beta / beta_op
    Gp = Gmax * br ** A * math.exp(A * (1 - br))
    rm = min(M_f / fp['Mx'], 1.0)
    eta_M = max(0.0, 1 - 2.59 * rm + 5.11 * rm ** 2 - 3.52 * rm ** 3)
    eta_s = 0.174 * fp['S_e'] ** -0.19
    I_R = Gp * w_n * fp['h'] * eta_M * eta_s
    xi = math.exp((0.792 + 0.681 * math.sqrt(s)) * (beta + 0.1)) / (192.0 + 0.2595 * s)
    eps_h = math.exp(-138.0 / s)
    Q_ig = 250.0 + 1116.0 * M_f
    R0_ftmin = (I_R * xi) / (rho_b * eps_h * Q_ig)
    C = 7.47 * math.exp(-0.133 * s ** 0.55)
    B = 0.02526 * s ** 0.54
    E = 0.715 * math.exp(-3.59e-4 * s)
    phi_w = C * ((U * 196.85) ** B) * (br ** -E)
    return R0_ftmin * (1.0 + phi_w) * 0.00508


def head_ros(csv_file):
    with open(csv_file) as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"'{csv_file}' has no data rows")
    return float(rows[-1]["head_ros_ms"])


def check(rates):
    """rates: {(deck, wind): head rate}. Returns the list of failures."""
    failures = []
    for (deck, wind), ros in sorted(rates.items()):
        if deck in CELL_PAIR:
            continue
        formula, bmst, net_load = DECKS[deck]
        ref = rothermel_fm1(formula, bmst, net_load, M1, WINDS[wind])
        err = abs(ros - ref) / ref * 100.0
        flag = "ok" if err < TOL_PCT else "FAIL"
        print(f"{deck:21s} {wind:5s} formula={formula:9s} wrf_bmst_compat={bmst!s:5s} net_load={net_load:9s} "
              f"ERF {ros:.6g} m/s  closed form {ref:.6g} m/s  error {err:.4f} %  {flag}")
        if err >= TOL_PCT:
            failures.append(f"{deck} {wind}: error {err:.4f} % >= {TOL_PCT} %")
    for wind in WINDS:
        ros, base = (rates[(deck, wind)] for deck in CELL_PAIR)
        ratio = ros / base if base > 0.0 else float("nan")
        err = abs(ratio / CELL_RATIO - 1.0) * 100.0
        ok = err < TOL_PCT   # False for a NaN
        print(f"{'/'.join(CELL_PAIR):21s} {wind:5s} ERF {ros:.6g} / {base:.6g} m/s = {ratio:.6f}  "
              f"1/(1 - S_T^2) = {CELL_RATIO:.6f}  error {err:.4f} %  {'ok' if ok else 'FAIL'}")
        if not ok:
            failures.append(f"{'/'.join(CELL_PAIR)} {wind}: ratio {ratio:.6f}, expected {CELL_RATIO:.6f}")
    return failures + separation_failures(WINDS)


def separation_failures(winds):
    """Pairs of combinations that no wind in `winds` separates by more than
    SEP_PCT: a run that ignored the option telling them apart would pass."""
    failures = []
    for a, b in itertools.combinations(COMBOS, 2):
        seps = []
        for u in winds.values():
            ra, rb = rothermel_fm1(*DECKS[a], M1, u), rothermel_fm1(*DECKS[b], M1, u)
            seps.append(abs(ra - rb) / ra * 100.0)
        if max(seps) <= SEP_PCT:
            failures.append(f"{a} and {b}: closed forms at most {max(seps):.4f} % apart over the winds, "
                            f"the test cannot tell them apart")
    return failures


def run_checks(directory):
    rates = {}
    for deck in (*DECKS, *CELL_PAIR):
        for wind in WINDS:
            path = os.path.join(directory, f"fire_stats_{deck}_{wind}.csv")
            try:
                rates[(deck, wind)] = head_ros(path)
            except (OSError, ValueError, KeyError) as e:
                return [f"cannot read {path}: {e} (run run_regtest.sh first)"]
    return check(rates)


def self_test():
    """The right rates pass; a run that ignored wrf_bmst_compat,
    reaction_velocity_formula or wrf_net_fuel_load_formula fails."""
    # the per-cell pair at a moisture off M1: the ratio must not depend on it
    cell_decks = {"cell": ("albini", False, "rothermel"), "cell_wn": ("albini", False, "wrf")}

    def write(directory, override):
        for deck, options in {**DECKS, **cell_decks}.items():
            for wind, u in WINDS.items():
                M_f = 1.01 * M1 if deck in cell_decks else M1
                with open(os.path.join(directory, f"fire_stats_{deck}_{wind}.csv"), "w") as f:
                    f.write("step,head_ros_ms\n")
                    f.write(f"5,{rothermel_fm1(*override.get(deck, options), M_f, u):.6g}\n")
    cases = [("right rates", {}, True),
             ("albini_bmst ignores wrf_bmst_compat", {"albini_bmst": ("albini", False, "rothermel")}, False),
             ("rothermel deck ignores the formula", {"rothermel": ("albini", False, "rothermel")}, False),
             ("map deck ignores both options", {"rothermel_bmst_map": ("albini", False, "rothermel")}, False),
             ("wn deck ignores the net load", {"rothermel_bmst_wn": ("rothermel", True, "rothermel")}, False),
             ("wn map deck ignores the net load", {"rothermel_bmst_wn_map": ("rothermel", True, "rothermel")}, False),
             ("per-cell deck ignores the net load", {"cell_wn": ("albini", False, "rothermel")}, False)]
    ok = True
    for name, override, should_pass in cases:
        with tempfile.TemporaryDirectory() as d:
            write(d, override)
            passed = not run_checks(d)
        print(f"self-test: {name}: {'passed' if passed else 'failed'} (expected {'pass' if should_pass else 'fail'})")
        ok = ok and (passed == should_pass)
    # the case check: the windy runs alone cannot separate the albini pair
    blind = separation_failures({"wind": WINDS["wind"]})
    print(f"self-test: windy runs only: {len(blind)} pair(s) not separated (expected at least 1)")
    ok = ok and any(f.startswith("albini and albini_bmst") for f in blind)
    ok = ok and not separation_failures(WINDS)
    return ok


def main():
    if "--self-test" in sys.argv[1:]:
        sys.exit(0 if self_test() else "FAIL: the checker's own pass/fail logic is wrong")
    failures = run_checks(".")
    print()
    if failures:
        sys.exit("FAIL:\n  " + "\n  ".join(failures))
    print(f"PASS: every head rate within {TOL_PCT} % of its closed form")


if __name__ == "__main__":
    main()
