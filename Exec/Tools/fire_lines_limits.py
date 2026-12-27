#!/usr/bin/env python3
"""Damage limits of each line: the temperatures above which fire_lines_fragility.py and fire_lines_plot.py
flag a wire or a tower's steel.

    fire_lines_limits.py lines_config.json lines_meta.json     # exit 1 if the two give a line different limits

Two optional keys per line of lines_config.json, which fire_lines_towers.py copies to lines_meta.json:
  wire_limit_C    conductor temperature, in (0, 660] C; default 100, a chosen value. 660 C, where aluminium melts,
                  only bounds the input: wires lose strength at far lower temperatures
  steel_limit_C   tower steel temperature, in (0, 1200) C (the run stops at 1200 C, the end of EN 1993-1-2
                  Table 3.1); default 400, above which k_y < 1 there. Only for a line with frame towers: no other
                  has a steel temperature.
A flag is raised above the limit, not at it; the csv files give the temperatures to 0.01 C. The limits are damage
flags, not operating limits or ratings, and the run does not use them: an existing run can be post-processed again
with other limits.
"""
import json, sys

# key: (default, upper bound, whether the bound itself is allowed), deg C
KEYS = {"wire_limit_C": (100.0, 660.0, True), "steel_limit_C": (400.0, 1200.0, False)}


def error(line):
    """What is wrong with the limits of one line's entry, or None."""
    for key, (_, top, closed) in KEYS.items():
        if key not in line:
            continue
        v = line[key]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not (0 < v < top or (closed and v == top)):
            return f"{key} must be a number in (0, {top:g}{']' if closed else ')'} deg C"
    if "steel_limit_C" in line and not line.get("frames"):
        return "steel_limit_C needs frames = true (a line without frame towers has no steel temperature)"
    return None


def read(meta, source):
    """{line name: {key: limit in deg C}} from the entries of lines_meta.json; ValueError if one is wrong."""
    if not isinstance(meta, list) or not all(isinstance(m, dict) and isinstance(m.get("name"), str) for m in meta):
        raise ValueError(f"{source}: must be a list of lines, each with a name")
    out = {}
    for m in meta:
        # the file may be edited by hand, so a misspelt limit must not pass for a default
        unknown = sorted(k for k in m if "limit" in k.lower() and k not in KEYS)
        e = f"unknown key(s) {unknown}" if unknown else error(m)
        if e:
            raise ValueError(f"{source}: line {m['name']}: {e}")
        if m["name"] in out:
            raise ValueError(f"{source}: line {m['name']} is there twice")
        out[m["name"]] = {key: float(m.get(key, k[0])) for key, k in KEYS.items()}
    return out


def load(fn):
    """The entries of a lines_meta.json file and their limits; ValueError, naming the file, if it is wrong."""
    try:
        with open(fn) as f:
            meta = json.load(f)
    except (OSError, ValueError) as e:
        raise ValueError(f"{fn}: {e}") from e
    return meta, read(meta, fn)


def distinct(limits, key):
    """[(limit, [names])], lowest limit first."""
    by_value = {}
    for name, lim in limits.items():
        by_value.setdefault(lim[key], []).append(name)
    return sorted(by_value.items())


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__.split("\n\n")[1])
    try:
        with open(sys.argv[1]) as f:
            want = read(json.load(f)["lines"], sys.argv[1])
        have = load(sys.argv[2])[1]
    except (OSError, ValueError, KeyError) as e:
        sys.exit(str(e))
    for name, lim in want.items():
        for key, v in lim.items():
            if name in have and have[name][key] != v:
                sys.exit(f"line {name}: {key} is {v:g} in {sys.argv[1]} and {have[name][key]:g} in {sys.argv[2]}; "
                         "give both files the same value")
