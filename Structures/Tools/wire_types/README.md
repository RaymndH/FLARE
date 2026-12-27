# Wire types

## Purpose

`wire_types.py` writes the `conductors.<line>.*` inputs of a common bare conductor. The table
`wire_types.csv` holds 29 sizes in four families:

| Family | What it is | Sizes |
|---|---|---|
| ACSR | aluminium strands on a steel core | Linnet, Hawk, Dove, Grosbeak, Tern, Drake, Cardinal, Bittern |
| AAC | aluminium strands only | Tulip, Cosmos, Dahlia, Orchid, Arbutus, Magnolia, Coreopsis |
| AAAC | aluminium-alloy (6201) strands only | Canton, Cairo, Darien, Elgin, Flint, Greeley |
| ACSS | annealed aluminium strands on a steel core, for high temperatures | as ACSR |

It is Python with the standard library only and runs no model.

## Files

- `wire_types.py`: the tool.
- `wire_types.csv`: the table, in the catalogs' units, so that a value can be checked against its source.
- `tests/test_wire_types.py`: the tests.
- `WireTypesTests.cmake`: the CTest registrations, included by `Tests/CTestList.cmake`.
- `Structures/Tests/Unit/ERF_GTestWireTypes.cpp`: the model's own span rating against the table.

## Data and acknowledgements

- Prysmian, *TransPowr* Bare Overhead Conductor catalogs, US editions, for ACSR, AAC, AAAC and ACSS
  (https://na.prysmian.com; PDF files dated 2020-09-01). Every number in `wire_types.csv` comes from
  them. We thank Prysmian for making the catalogs available. The catalogs are copyrighted and are not
  redistributed; the table holds the values of 29 sizes that the inputs and the tests need. Prysmian
  has not reviewed this tool.
- U.S. Department of Agriculture, Rural Utilities Service (2015), *Design Manual for High Voltage
  Transmission Lines*, Bulletin 1724E-200, Appendix B
  (https://www.rd.usda.gov/sites/default/files/UEP_Bulletin_1724E-200.pdf). The tests check the
  21 ACSR, AAC and AAAC sizes against its diameters, weights and strengths; it has no ACSS. We thank the Rural Utilities Service.
- IEEE (2023), *IEEE Standard for Calculating the Current-Temperature Relationship of Bare Overhead
  Conductors*, IEEE Std 738-2023, doi:10.1109/IEEESTD.2023.10382442: the specific heats, the heat
  balance and the Drake example in the tests.

A user needs no download. For another size, add a row to `wire_types.csv` from its catalog; the
tests then check that row too.

## How to run

    python3 wire_types.py --list
    python3 wire_types.py --type ACSR/Drake --line L1

Copy the printed lines into the inputs file. If the file already describes the line, delete its old
conductor keys first: when a key appears twice the last one is used, so an old `axial_stiffness` or
`thermal_expansion` would stay in force without a message. Check the line's `stringing_tension` or
`length` for the new conductor too.

| Option | Default | Effect |
|---|---|---|
| `--list` | | print the types with their diameter, mass, strength and ampacity |
| `--type` | | the type, FAMILY/Code, in any case |
| `--line` | | the line's name in `conductors.lines`; needed with `--type`; letters, digits, `_` and `-` |
| `--absorptivity`, `--emissivity` | 0.5, 0.5 | the surface's, in [0, 1]; the catalogs' ampacities use 0.5 |
| `--hot` | off | ACSS only: the resistance at 25 and 200 °C instead of 25 and 75 °C, for conductors above 100 °C (IEEE Std 738-2023, 4.4.6) |
| `--axial-stiffness` | not written | EA in N, positive |
| `--thermal-expansion` | not written | in 1/K, in [0, 1e-4] |
| `--current` | not written | in A, in [0, 1e5] |
| `--max-operating-temperature` | not written | in °C, in [0, 300]; rates the line's spans; FLARE stops if `conductors.thermal_model` is not `ieee738` |

A value out of range stops the tool, which names the option.

**Axial stiffness and thermal expansion.** The catalogs do not give them. Without the two options the
keys are written as comments, and FLARE stops at start-up when a deck lacks them
(`axial_stiffness` always, `thermal_expansion` with `conductors.thermal_model = ieee738`).

**From the catalog to the inputs**

| Input | From |
|---|---|
| `diameter`, `mass_per_length`, `rated_breaking_strength` | converted from inches, lb per 1000 ft and lbf |
| `heat_capacity` | 955 J/(kg K) times the aluminium's mass plus 476 J/(kg K) times the steel's, per metre |
| `resistance` | the 60 Hz AC resistance, converted from ohm per 1000 ft |

What to know before using them:

- `rated_breaking_strength` turns the model's capacity check on. Remove the line to leave it off. The
  strength is the catalog's for a new conductor: ACSR with the regular-strength galvanized core (GA2)
  and ACSS with the regular-strength MA2 core. It does not fall when the conductor is heated.
- The five thermal keys (`absorptivity`, `emissivity`, `heat_capacity`, `resistance` with its
  temperatures, `thermal_expansion`) are read only with `conductors.thermal_model = ieee738`.
- Absorptivity and emissivity depend on the conductor's age and surface, not on its type.
- One conductor is written. A bundle needs its own diameter, mass, stiffness and resistance.
- The AAAC alloy takes aluminium's specific heat.

## Expected Results

The table's diameters and resistances, through the IEEE 738 balance in the catalogs' weather (25 °C
air, a 2 ft/s crosswind, 96.0 W/ft² of sun, sea level), against the ampacities the catalogs print to
the nearest 5 A:

| Family | Conductor at | Sizes | Calculated minus printed |
|---|---|---|---|
| ACSR | 75 °C | 8 | -0.2 to 0.4 % |
| AAC | 75 °C | 7 | -0.3 to 0.2 % |
| AAAC | 75 °C | 6 | -0.4 to 0.2 % |
| ACSS | 75 °C | 8 | -0.1 to 0.3 % |
| ACSS, `--hot` | 200 °C | 8 | -0.3 to 0.1 % |

At 200 °C without `--hot`, the model extends the line through the resistances at 25 and 75 °C. The
ACSS ampacities are then within 1 % of the printed ones.

## CTest

`WireTypes_Ampacity`, `WireTypes_Sources`, `WireTypes_Table` and `WireTypes_Refused` need Python 3.
The unit tests `WireTypes.*` hold the model's `steady_rating()` to the same ampacities.
