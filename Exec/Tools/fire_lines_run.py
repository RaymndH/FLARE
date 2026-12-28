"""Read the output of a fire-and-lines run directory, and fit a fragility curve, for fire_lines_plot.py, fire_lines_fragility.py,
fire_head_distance.py and the case.py of the cases. Needs numpy only.

A reader stops with a RunError (a ValueError whose text is the message for the user) when a file is missing or
does not fit the others: a span or a tower without rows, a line that lines_meta.json does not have, a value that
is not finite, or plotfiles of an earlier run left in the directory. A last row cut off by a run that was stopped
is dropped with a note on stderr.
"""
import glob, os, re, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), "..", "..", "Structures", "Tools", "fragility_fit"))
import fragility_fit

CONDUCTOR_COLUMNS = ["t", "line", "span", "Tm", "Tx", "node", "Ta", "w", "wd", "E", "Ex", "strain", "Tr"]
OUTPUT = ("fire_stats.csv", "plt_fire_*", "conductors")        # what a run writes that these tools read


class RunError(ValueError):
    """The run directory cannot be used; the text says why."""


def note(text):
    print(f"NOTE: {text}", file=sys.stderr)


def rows(fn, ncol=None, sep=None):
    """The rows of a text table as lists of words, without comments. A last row that is cut off is dropped."""
    try:
        with open(fn, encoding="utf-8") as f:
            text = f.read()
    except OSError as e:
        raise RunError(f"{fn}: {e.strerror or e}") from e
    out = [l.split(sep) for l in text.splitlines() if l.strip() and not l.lstrip().startswith("#")]
    if not out:
        raise RunError(f"{fn}: no rows")
    n = ncol or len(out[0])
    # without its newline the last number may have lost digits even when every column is there
    if len(out) > 1 and (len(out[-1]) < n or not text.endswith("\n")):
        note(f"{fn}: the last row is cut off and is left out")
        out.pop()
    for k, r in enumerate(out):
        if len(r) != n:
            raise RunError(f"{fn}: row {k + 1} has {len(r)} columns, not {n}")
    return out


def numbers(fn, words, finite=True):
    """An array of the words of a table; they must be numbers, and finite unless told otherwise."""
    try:
        v = np.array(words, dtype=float)
    except ValueError as e:
        raise RunError(f"{fn}: {e}") from e
    if finite and not np.isfinite(v).all():
        raise RunError(f"{fn}: has values that are not finite")
    return v


def ignitions(run):
    """[(time s, x m, y m)] of ignitions_spinup.csv by time, read as FLARE does (FireEngine/ERF_IgnitionSchedule.H): spaces
    or commas between time, x, y, radius and optional columns; # and ! start a comment line."""
    fn = os.path.join(run, "ignitions_spinup.csv")
    try:
        with open(fn, encoding="utf-8") as f:
            lines = f.read().splitlines()
    except OSError as e:
        raise RunError(f"{fn}: {e.strerror or e}") from e
    out = []
    for line in lines:
        w = line.replace(",", " ").split()
        if not w or w[0][0] in "#!":
            continue
        if len(w) < 4:
            raise RunError(f"{fn}: needs time, x, y and radius in each row, not '{line}'")
        out.append(tuple(numbers(fn, w[:4]).tolist()[:3]))
    if not out:
        raise RunError(f"{fn}: no rows")
    return sorted(out, key=lambda v: v[0])


def conductor_log(run, meta):
    """conductor_temperature.dat as a structured array. Its spans must be the ones of lines_meta.json. The last time is
    left out when the log ends before its last span."""
    fn = os.path.join(run, "conductors", "conductor_temperature.dat")
    r = rows(fn, len(CONDUCTOR_COLUMNS))
    name = f"U{max(len(w[1]) for w in r)}"
    out = np.zeros(len(r), dtype=[(c, name if c == "line" else int if c == "span" else float) for c in CONDUCTOR_COLUMNS])
    out["line"] = [w[1] for w in r]
    for k, c in enumerate(CONDUCTOR_COLUMNS):
        if c != "line":
            out[c] = numbers(fn, [w[k] for w in r])
    want = {(m["name"], k) for m in meta for k in range(len(m["pts"]) - 1)}
    last = out["t"] == out["t"][-1]
    if last.sum() < len(want) and not last.all():
        note(f"{fn}: the last time, {out['t'][-1]:.10g} s, does not have every span and is left out")
        out = out[~last]
    compare(fn, "span", {(l, int(k)) for l, k in zip(out["line"], out["span"])}, want)
    return out


def compare(fn, what, have, want):
    """Stop when the (line, number) items of a log are not the ones lines_meta.json describes."""
    show = lambda items: ", ".join(f"{l} {what} {k}" for l, k in sorted(items)[:5]) + (", ..." if len(items) > 5 else "")
    if want - have:
        raise RunError(f"{fn}: no rows for {show(want - have)}, which lines_meta.json has")
    if have - want:
        raise RunError(f"{fn}: has {show(have - want)}, which lines_meta.json does not have")


def tower_logs(run, meta):
    """{(line, tower): (times, hottest member's temperature C, peak fire radiation on a member W/m^2)} of the frame
    towers; tower k is point k of the line, between spans k-1 and k."""
    want = {(m["name"], k) for m in meta if m.get("frames") for k in range(1, len(m["pts"]) - 1)}
    folder = os.path.join(run, "conductors")
    files = {}
    for fn in glob.glob(os.path.join(glob.escape(folder), "tower_*_member_temperature.dat")):
        m = re.fullmatch(r"tower_(\w+)_t(\d+)_member_temperature\.dat", os.path.basename(fn))
        if m:
            files[m.group(1), int(m.group(2))] = fn
    if not want and not files:
        return {}
    compare(os.path.join(folder, "tower_*_member_temperature.dat"), "tower", set(files), want)
    fn = os.path.join(folder, "tower_temperature.dat")
    flux = {}
    for w in rows(fn, 9):
        m = re.fullmatch(r"(\w+)_t(\d+)", w[1])
        if not m:
            raise RunError(f"{fn}: tower name {w[1]} is not <line>_t<number>")
        k = m.group(1), int(m.group(2))
        flux[k] = max(flux.get(k, 0.0), float(numbers(fn, w[5:6])[0]))
    compare(fn, "tower", set(flux), want)
    out = {}
    for k in sorted(files):
        d = numbers(files[k], rows(files[k]))
        out[k] = d[:, 0], d[:, 1:].max(axis=1), flux[k]
    return out


def fire_stats(run, columns=()):
    """fire_stats.csv as {column: array}; these columns must be there and finite. FLARE appends to the file, so a restart,
    or another run in the same directory, repeats earlier times: the rows written last count."""
    fn = os.path.join(run, "fire_stats.csv")
    r = rows(fn, sep=",")
    head, body = [w.strip() for w in r[0]], [w for w in r[1:] if w[0].strip() != "step"]
    missing = [c for c in ("step", "time_s", *columns) if c not in head]
    if missing or not body:
        raise RunError(f"{fn}: needs a header row with {', '.join(missing or ['step'])} and at least one row")
    v = numbers(fn, body, finite=False)
    t, step = (numbers(fn, v[:, head.index(c)]) for c in ("time_s", "step"))
    # the earliest time written after each row; the file has 6 digits of the time, so steps may share one
    after = lambda x: np.append(np.minimum.accumulate(x[::-1])[::-1][1:], np.inf)
    old = (t > after(t)) | ((t == after(t)) & (step >= after(step)))
    if old.any():
        note(f"{fn}: {int(old.sum())} rows are repeated by later ones (a restart or a second run) and are left out")
    out = {c: v[~old, k] for k, c in enumerate(head)}
    for c in columns:
        if not np.isfinite(out[c]).all():
            raise RunError(f"{fn}: column {c} has values that are not finite")
    return out


def plotfile_time(pf):
    """The time in the Header of an AMReX plotfile."""
    with open(os.path.join(pf, "Header"), encoding="utf-8") as f:
        f.readline()
        for _ in range(int(f.readline())):
            f.readline()
        f.readline()
        return float(f.readline())


def fire_plotfiles(run):
    """The plt_fire_<step> plotfiles by step. A plotfile without a readable Header (a run stopped while writing it)
    is left out. Stops when the time of one is not the time fire_stats.csv has at its step: then it is from another
    run, or from before a restart with another time step."""
    if glob.escape(run) != run:
        raise RunError(f"{run}: yt cannot open plotfiles in a directory with [, ? or * in its name; rename it")
    found = []
    for pf in glob.glob(os.path.join(run, "plt_fire_*")):
        m = re.fullmatch(r"plt_fire_(\d+)", os.path.basename(pf))
        if m and os.path.isdir(pf):
            try:
                found.append((int(m.group(1)), plotfile_time(pf), pf))
            except (OSError, ValueError):
                note(f"{pf}: no complete Header; it is left out")
    if not found:
        raise RunError(f"{run}: no plt_fire_* plotfile")
    found.sort()
    other = "the directory holds plotfiles of another run, or of a part replaced by a restart. Remove those"
    for (_, t0, p0), (_, t1, p1) in zip(found, found[1:]):
        if not t1 > t0:
            raise RunError(f"{p1} is at {t1:.10g} s and the earlier step {os.path.basename(p0)} at {t0:.10g} s: {other}")
    s = fire_stats(run)
    t, step = s["time_s"], s["step"]
    ordered = bool((np.diff(step) > 0).all())        # not when the count started again
    late = 2.0 * (np.diff(t).max() if len(t) > 1 else 0.0)       # a plotfile may be a step past the last row
    for n, time, pf in found:
        slack = 1.0e-5 * abs(time)                    # the 6 digits of the file
        lo, hi = -np.inf, t[-1] + late
        if ordered:
            k = np.searchsorted(step, n)              # the rows at the step, or on both sides of it
            if k < len(step):
                hi = t[k]
                lo = t[k] if step[k] == n else t[k - 1] if k else -np.inf
            else:
                lo = t[-1]
        if not lo - slack <= time <= hi + slack:
            raise RunError(f"{pf} is at {time:.10g} s, which does not fit fire_stats.csv (it ends at step {step[-1]:.0f}, "
                           f"{t[-1]:.10g} s): {other}")
    return [pf for _, _, pf in found]


def after_ignition(run, t_end):
    """The time of the first ignition; stops when the run ended before it."""
    t = ignitions(run)[0][0]
    if t_end < t:
        raise RunError(f"{run}: the run ended at {t_end:.10g} s, before the first ignition at {t:.10g} s")
    return t


def segment_distance(p, q, x, y):
    """Distance from the points (x, y) to the segment p-q; the smallest one, inf without points."""
    if len(x) == 0:
        return float("inf")
    p, d = np.asarray(p, float), np.asarray(q, float) - np.asarray(p, float)
    s = np.clip(((x - p[0]) * d[0] + (y - p[1]) * d[1]) / max(d @ d, 1.0e-30), 0.0, 1.0)
    return float(np.hypot(x - p[0] - s * d[0], y - p[1] - s * d[1]).min())


def previous_output(run):
    """The names in a directory that a run wrote."""
    return sorted(os.path.basename(p) for o in OUTPUT for p in glob.glob(os.path.join(glob.escape(run), o)))


def deck_number(deck, key):
    """The last value of a key in an inputs deck, as ParmParse reads it, or None."""
    v = None
    with open(deck, encoding="utf-8") as f:
        for line in f:
            k, _, rest = line.split("#")[0].partition("=")
            if k.strip() == key and rest.split():
                v = float(rest.split()[0])
    return v


def check_surface_theta(run):
    """erf.most.pot_surf_temp of the deck must be the surface theta in the first row of the sounding."""
    deck, sounding = os.path.join(run, "inputs"), os.path.join(run, "sounding_hrrr.txt")
    want = first_theta(sounding)
    have = deck_number(deck, "erf.most.pot_surf_temp")
    if have is None or abs(have - want) > 0.0015:
        raise RunError(f"{deck}: erf.most.pot_surf_temp is {'missing' if have is None else f'{have:g}'}, and the surface "
                       f"theta in the first row of {sounding} is {want:g} K; give the deck that value")


def first_theta(sounding):
    """The surface potential temperature: the second number of a sounding's first row."""
    try:
        with open(sounding, encoding="utf-8") as f:
            return float(f.readline().split()[1])
    except (OSError, ValueError, IndexError) as e:
        raise RunError(f"{sounding}: no surface theta in the first row ({e})") from e


NO_FIT = {"no_exceedance": "no item that the fire's radiation reached is flagged",
          "all_exceed": "every item that the fire's radiation reached is flagged",
          "one_intensity": "all exposed items have the same exposure",
          "separated": "the flagged items all have more exposure than the others, so only a range for the median is known",
          "not_increasing": "flags do not become more frequent with exposure",
          "flat": "flags hardly depend on exposure", "not_converged": "the fit did not converge"}


def fit(exposure, flagged):
    """The lognormal fragility curve of items with these exposures (kW/m^2) and flags: (dict(median_kW, beta), None),
    or (None, why there is none and the range of the median where the data give one).
    An item without exposure is left out: the curve is 0 there, whatever its median."""
    odd = sum(bool(y) and x <= 0 for x, y in zip(exposure, flagged))
    if odd:
        return None, dict(reason=f"{odd} flagged item(s) received no fire radiation")
    seen = [(float(x), float(y)) for x, y in zip(exposure, flagged) if x > 0]
    if not seen:
        return None, dict(reason="the fire's radiation reached no item")
    f = fragility_fit.fit(seen)
    if f["status"] == "fitted":
        return dict(median_kW=f["theta"], beta=f["beta"]), None
    why = dict(reason=NO_FIT.get(f["status"], f["status"]))
    for key, v in (("median_above_kW", f["bracket_low"]), ("median_below_kW", f["bracket_high"])):
        if v is not None:
            why[key] = v
    return None, why
