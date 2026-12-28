#!/usr/bin/env python3
"""Conductor inputs for common bare wire types (standard library only).

Reads wire_types.csv beside this file (sizes of ACSR, AAC, AAAC and ACSS from the manufacturer's
catalogs, in the catalogs' units, with the final modulus and the thermal expansion from a Bureau of
Reclamation manual) and writes the conductors.<line>.* keys of one line in SI units:

    python3 wire_types.py --list
    python3 wire_types.py --type ACSR/Drake --line L1

The sources, the conversions and what the table leaves out are in README.md beside this file. The
sources give no stiffness for AAC, AAAC and ACSS and no thermal expansion for AAAC and ACSS: without
--axial-stiffness and --thermal-expansion these keys are written as comments for the user to set. In
a deck that already describes the line, delete its old conductor keys first: the last value of a key
is used.
"""
import argparse
import csv
import math
import os
import re
import sys

TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wire_types.csv")
FAMILIES = {
    "ACSR": "aluminium conductor, steel reinforced",
    "AAC": "all-aluminium conductor",
    "AAAC": "all-aluminium-alloy conductor (6201)",
    "ACSS": "aluminium conductor, steel supported",
}
LB = 0.45359237              # kg
LBF = 4.4482216152605        # N
INCH = 0.0254                # m
KFT = 304.8                  # m
# IEEE Std 738-2023: specific heats at 25 C [J/(kg K)]; the alloy of AAAC takes aluminium's
CP_ALUMINUM = 955.0
CP_STEEL = 476.0
TEXT = ("family", "code", "size_kcmil", "stranding")
POSITIVE = ("aluminum_area_in2", "total_area_in2", "diameter_in", "mass_lb_per_kft",
            "aluminum_mass_lb_per_kft", "rated_strength_lbf", "resistance_25C_ohm_per_kft",
            "resistance_75C_ohm_per_kft", "ampacity_75C_A")
HOT = ("resistance_200C_ohm_per_kft", "ampacity_200C_A")       # both or neither
# blank where no source gives it; the ranges hold every aluminium and steel conductor and stop a value in other units
OPTIONAL = {"final_modulus_GPa": (40.0, 210.0), "thermal_expansion_per_C": (1.0e-6, 1.0e-4)}
STRANDING = re.compile(r"[0-9]+(/[0-9]+)?\Z")                    # 37 or 26/7; a spreadsheet makes 26-Jul of it
STEEL = "steel_mass_lb_per_kft"                                 # 0 without a steel core
# a name an inputs file can hold without quotes (FLARE itself refuses only commas)
LINE_NAME = re.compile(r"[A-Za-z0-9_-]+\Z")


class WireError(Exception):
    """A request the table or FLARE's ranges cannot serve."""


def number(text):
    """A finite number, or a NaN (which no comparison accepts)."""
    try:
        x = float(text)
    except ValueError:
        return math.nan
    return x if math.isfinite(x) else math.nan


def load(path=TABLE):
    """The table as {'FAMILY/Code': {column: str}}, in the file's order."""
    wires = {}
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for c in TEXT + POSITIVE + HOT + tuple(OPTIONAL) + (STEEL,):
            if c not in (reader.fieldnames or ()):
                raise WireError(f"{path}: no column {c}")
        for r in reader:
            key = f"{r['family']}/{r['code']}"
            if None in r or None in r.values():
                raise WireError(f"{path}: {key}: the row does not have the header's number of columns")
            if r["family"] not in FAMILIES:
                raise WireError(f"{path}: {key}: unknown family")
            if not STRANDING.match(r["stranding"]):
                raise WireError(f"{path}: {key}: stranding must be like 37 or 26/7, got '{r['stranding']}'")
            if key in wires:
                raise WireError(f"{path}: {key} appears twice")
            if (r[HOT[0]] == "") != (r[HOT[1]] == ""):
                raise WireError(f"{path}: {key}: {HOT[0]} and {HOT[1]} are given together or not at all")
            for c in POSITIVE + (HOT if r[HOT[0]] else ()):
                if not number(r[c]) > 0.0:
                    raise WireError(f"{path}: {key}: {c} must be a positive number, got '{r[c]}'")
            for c, (low, high) in OPTIONAL.items():
                if r[c] and not low <= number(r[c]) <= high:
                    raise WireError(f"{path}: {key}: {c} must be in [{low:g}, {high:g}] or blank, got '{r[c]}'")
            if not number(r[STEEL]) >= 0.0:
                raise WireError(f"{path}: {key}: {STEEL} must be a number >= 0, got '{r[STEEL]}'")
            wires[key] = r
    if not wires:
        raise WireError(f"{path}: no wire types")
    return wires


def find(wires, name):
    """The table's key for a type, whatever its case."""
    for key in wires:
        if key.lower() == name.lower():
            return key
    raise WireError(f"--type '{name}' is not in the table; --list prints the types (for example ACSR/Drake)")


def properties(row, hot=False):
    """One type in SI units. hot: the resistance at 25 and 200 C instead of 25 and 75 C (ACSS)."""
    if hot and not row["resistance_200C_ohm_per_kft"]:
        raise WireError(f"--hot needs a resistance at 200 C, which the catalog gives for ACSS only, "
                        f"not for {row['family']}/{row['code']}")
    temps = (25, 200) if hot else (25, 75)
    aluminum = float(row["aluminum_mass_lb_per_kft"]) * LB / KFT
    steel = float(row[STEEL]) * LB / KFT
    modulus, expansion = (float(row[c]) if row[c] else None for c in OPTIONAL)
    return {
        "axial_stiffness": modulus and modulus * 1.0e9 * float(row["total_area_in2"]) * INCH ** 2,
        "thermal_expansion": expansion,
        "diameter": float(row["diameter_in"]) * INCH,
        "mass_per_length": float(row["mass_lb_per_kft"]) * LB / KFT,
        "rated_breaking_strength": float(row["rated_strength_lbf"]) * LBF,
        "heat_capacity": aluminum * CP_ALUMINUM + steel * CP_STEEL,
        "resistance": tuple(float(row[f"resistance_{t}C_ohm_per_kft"]) / KFT for t in temps),
        "resistance_temperatures": tuple(float(t) for t in temps),
    }


def in_range(name, value, low, high):
    if not (math.isfinite(value) and low <= value <= high):
        raise WireError(f"{name} must be in [{low:g}, {high:g}], got {value:g}")


def deck(key, row, line, absorptivity, emissivity, hot=False, axial_stiffness=None,
         thermal_expansion=None, current=None, max_operating_temperature=None):
    """The lines of an ERF inputs file for one conductor of this type."""
    if not LINE_NAME.match(line):
        raise WireError(f"--line must be letters, digits, _ and -, got '{line}'")
    if line == "thermal":
        raise WireError("--line may not be 'thermal': its keys would be the shared conductors.thermal.* settings")
    in_range("--absorptivity", absorptivity, 0.0, 1.0)
    in_range("--emissivity", emissivity, 0.0, 1.0)
    if axial_stiffness is not None:
        # over the metal's area it is a modulus, held to the table column's range: a value in GPa, kN or lbf stops here
        area = float(row["total_area_in2"]) * INCH ** 2
        low, high = (1.0e9 * x * area for x in OPTIONAL["final_modulus_GPa"])
        if not (math.isfinite(axial_stiffness) and low <= axial_stiffness <= high):
            raise WireError(f"--axial-stiffness must be the stiffness EA in N, in [{low:.3g}, {high:.3g}] for {key} "
                            f"(a modulus of {OPTIONAL['final_modulus_GPa'][0]:g} to {OPTIONAL['final_modulus_GPa'][1]:g} GPa), "
                            f"got {axial_stiffness:g}")
    if thermal_expansion is not None:
        in_range("--thermal-expansion", thermal_expansion, 0.0, 1.0e-4)
    if current is not None:
        in_range("--current", current, 0.0, 1.0e5)
    if max_operating_temperature is not None:
        in_range("--max-operating-temperature", max_operating_temperature, 0.0, 300.0)
    p = properties(row, hot)
    k = f"conductors.{line}."
    catalog = f"{row['family']} catalog"
    t = p["resistance_temperatures"]

    def pair(name, value, note):
        return f"{k + name:<44}= {value:<24}# {note}"

    out = [
        f"# {key}: {row['size_kcmil']} kcmil, {row['stranding']} strands, one conductor "
        f"(Structures/Tools/wire_types)",
        f"# delete the line's old conductor keys, and check its stringing tension or lengths for this conductor",
        pair("diameter", f"{p['diameter']:.5g}", f"m; {catalog}, {row['diameter_in']} in"),
        pair("mass_per_length", f"{p['mass_per_length']:.4g}", f"kg/m; {catalog}, {row['mass_lb_per_kft']} lb/kft"),
        pair("rated_breaking_strength", f"{p['rated_breaking_strength']:.4g}",
             f"N; {catalog}, {row['rated_strength_lbf']} lbf; turns the capacity check on"),
    ]
    if axial_stiffness is not None:
        out.append(pair("axial_stiffness", f"{axial_stiffness:.6g}", "N; given with --axial-stiffness"))
    elif p["axial_stiffness"] is not None:
        out.append(pair("axial_stiffness", f"{p['axial_stiffness']:.4g}",
                        f"N; final modulus {row['final_modulus_GPa']} GPa x total area; source in README.md"))
    else:
        out.append(f"# {k}axial_stiffness: needed (N); not in the table, set it from a source")
    out += [
        pair("absorptivity", f"{absorptivity:g}", "assumed; the catalogs' ampacities use 0.5"),
        pair("emissivity", f"{emissivity:g}", "assumed; the catalogs' ampacities use 0.5"),
        pair("heat_capacity", f"{p['heat_capacity']:.4g}",
             f"J/(m K); {CP_ALUMINUM:g} x aluminium" +
             (f" + {CP_STEEL:g} x steel" if float(row[STEEL]) > 0.0 else "") + " mass"),
    ]
    if thermal_expansion is not None:
        out.append(pair("thermal_expansion", f"{thermal_expansion:.6g}", "1/K; given with --thermal-expansion"))
    elif p["thermal_expansion"] is not None:
        out.append(pair("thermal_expansion", f"{p['thermal_expansion']:.4g}", "1/K; source in README.md"
                        + ("; while the aluminium carries tension" if row["family"] == "ACSR" else "")))
    else:
        out.append(f"# {k}thermal_expansion: needed (1/K) with thermal_model = ieee738; "
                   f"not in the table, set it from a source")
    out += [
        pair("resistance", " ".join(f"{r:.4g}" for r in p["resistance"]), f"ohm/m, 60 Hz; {catalog}"),
        pair("resistance_temperatures", f"{t[0]:g} {t[1]:g}", "C"),
    ]
    if max_operating_temperature is not None and max_operating_temperature > 100.0 and not hot:
        out.append(f"# above 100 C the resistance is extended from 25 and 75 C: " +
                   ("--hot writes the catalog's value at 200 C" if row["resistance_200C_ohm_per_kft"]
                    else "the catalog gives no value at 200 C"))
    if current is not None:
        out.append(pair("current", f"{current:g}", "A; needs conductors.thermal_model = ieee738"))
    if max_operating_temperature is not None:
        out.append(pair("max_operating_temperature", f"{max_operating_temperature:g}",
                        "C; needs conductors.thermal_model = ieee738"))
    return out


def listing(wires):
    out = [f"{'type':<16}{'kcmil':>7}{'strands':>9}{'diameter':>10}{'mass':>8}{'strength':>10}{'ampacity':>10}",
           f"{'':<16}{'':>7}{'':>9}{'mm':>10}{'kg/m':>8}{'kN':>10}{'A at 75 C':>10}"]
    for key, r in wires.items():
        p = properties(r)
        out.append(f"{key:<16}{r['size_kcmil']:>7}{r['stranding']:>9}{1e3 * p['diameter']:>10.2f}"
                   f"{p['mass_per_length']:>8.3f}{1e-3 * p['rated_breaking_strength']:>10.1f}{r['ampacity_75C_A']:>10}")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description="FLARE conductor inputs for common bare wire types")
    what = ap.add_mutually_exclusive_group(required=True)
    what.add_argument("--list", action="store_true", help="print the types in the table")
    what.add_argument("--type", help="the wire type, FAMILY/Code (for example ACSR/Drake)")
    ap.add_argument("--line", help="the line's name in conductors.lines; needed with --type")
    ap.add_argument("--absorptivity", type=float, default=0.5, help="[0, 1] (default 0.5)")
    ap.add_argument("--emissivity", type=float, default=0.5, help="[0, 1] (default 0.5)")
    ap.add_argument("--hot", action="store_true", help="ACSS, above 100 C: the resistance at 25 and 200 C instead of 25 and 75 C")
    ap.add_argument("--axial-stiffness", type=float, help="EA in N, 40 to 210 GPa over the type's area "
                    "(default: the table's, where it has one)")
    ap.add_argument("--thermal-expansion", type=float, help="1/K, [0, 1e-4] (default: the table's, where it has one)")
    ap.add_argument("--current", type=float, help="A, [0, 1e5]; needs conductors.thermal_model = ieee738")
    ap.add_argument("--max-operating-temperature", type=float, help="C, [0, 300]: rates the line's spans; "
                    "needs conductors.thermal_model = ieee738")
    a = ap.parse_args(argv)
    try:
        wires = load()
        if a.list:
            print("\n".join(listing(wires)))
            return 0
        if a.line is None:
            raise WireError("--type needs --line, the line's name in conductors.lines")
        key = find(wires, a.type)
        print("\n".join(deck(key, wires[key], a.line, a.absorptivity, a.emissivity, a.hot, a.axial_stiffness,
                             a.thermal_expansion, a.current, a.max_operating_temperature)))
    except (WireError, OSError, UnicodeDecodeError, csv.Error) as e:
        print(f"wire_types: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
