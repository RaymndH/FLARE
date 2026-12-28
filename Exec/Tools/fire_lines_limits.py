#!/usr/bin/env python3
"""Damage limits of each line: the temperatures above which fire_lines_fragility.py and fire_lines_plot.py
flag a wire or a tower's steel.

    fire_lines_limits.py lines_config.json lines_meta.json     # exit 1 if their lines or limits differ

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
# every other key of a line, in lines_config.json and in lines_meta.json (fire_lines_towers.py)
CONFIG_KEYS = ("name", "osm_way", "box_m", "min_span_m", "frames")
META_KEYS = ("name", "way", "voltage", "osm_name", "pts", "heights", "frames", "spans", "clearance", "clearance_fire_terrain")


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


def read(meta, source, keys=META_KEYS):
    """{line name: {key: limit in deg C}} from the entries of lines_meta.json, or of lines_config.json with
    keys = CONFIG_KEYS; ValueError if one is wrong."""
    if not isinstance(meta, list) or not all(isinstance(m, dict) and isinstance(m.get("name"), str) for m in meta):
        raise ValueError(f"{source}: must be a list of lines, each with a name")
    out = {}
    for m in meta:
        # the file may be edited by hand, so a misspelt limit must not pass for a default
        unknown = sorted(k for k in m if k not in keys and k not in KEYS)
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
        with open(fn, encoding="utf-8") as f:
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


def compare(config, meta):
    """Stop (ValueError) when lines_config.json and lines_meta.json differ in their lines or limits."""
    try:
        with open(config, encoding="utf-8") as f:
            cfg = json.load(f)
    except (OSError, ValueError) as e:
        raise ValueError(f"{config}: {e}") from e
    if not isinstance(cfg, dict) or "lines" not in cfg:
        raise ValueError(f"{config}: must be an object with the key lines")
    want, have = read(cfg["lines"], config, CONFIG_KEYS), load(meta)[1]
    for a, fa, b, fb in ((want, config, have, meta), (have, meta, want, config)):
        if set(a) - set(b):
            raise ValueError(f"line {', '.join(sorted(set(a) - set(b)))} is in {fa} and not in {fb}")
    for name, lim in want.items():
        for key, v in lim.items():
            if have[name][key] != v:
                raise ValueError(f"line {name}: {key} is {v:g} in {config} and {have[name][key]:g} in {meta}; "
                                 "give both files the same value")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__.split("\n\n")[1])
    try:
        compare(sys.argv[1], sys.argv[2])
    except ValueError as err:
        sys.exit(str(err))
