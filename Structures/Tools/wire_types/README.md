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
- `wire_types.csv`: the table, in its sources' units, so that a value can be checked: the catalogs' inches,
  pounds and ohm per 1000 ft, and GPa and 1/°C in the last two columns.
- `tests/test_wire_types.py`: the tests.
- `WireTypesTests.cmake`: the CTest registrations, included by `Tests/CTestList.cmake`.
- `Structures/Tests/Unit/ERF_GTestWireTypes.cpp`: the model's own span rating against the table.

## Data and acknowledgements

- Prysmian, *TransPowr* Bare Overhead Conductor catalogs, US editions, for ACSR, AAC, AAAC and ACSS
  (https://na.prysmian.com; PDF files dated 2020-09-01). Every number in `wire_types.csv` but
  the last two columns comes from them. We thank Prysmian for making the catalogs available. The catalogs are copyrighted and are not
  redistributed; the table holds the values of 29 sizes that the inputs and the tests need. Prysmian
  has not reviewed this tool.
- Farr, H. H. (1980), *Transmission Line Design Manual*, U.S. Department of the Interior, Water and
  Power Resources Service (now the Bureau of Reclamation), Denver
  (https://www.usbr.gov/tsc/techreferences/mands//mands-pdfs/TrnsLine.pdf): the last two columns, the
  final modulus of elasticity of the 8 ACSR sizes (Table C-1) and the final thermal expansion of ACSR
  by stranding and of EC (1350) aluminium for AAC (Table B-12). We thank the Bureau of Reclamation.
- U.S. Department of Agriculture, Rural Utilities Service (2015), *Design Manual for High Voltage
  Transmission Lines*, Bulletin 1724E-200, Appendix B
  (https://www.rd.usda.gov/sites/default/files/UEP_Bulletin_1724E-200.pdf). The tests check the
  21 ACSR, AAC and AAAC sizes against its diameters, weights and strengths; it has no ACSS. We thank the Rural Utilities Service.
- Rural Utilities Service, *The Mechanics of Overhead Distribution Line Conductors*, Bulletin
  1724E-152 (https://rd.usda.gov/sites/default/files/UEP_Bulletin_1724E-152.pdf): the temperatures
  at which the aluminium of ACSR lets go of its tension, below.
- IEEE (2023), *IEEE Standard for Calculating the Current-Temperature Relationship of Bare Overhead
  Conductors*, IEEE Std 738-2023, doi:10.1109/IEEESTD.2023.10382442: the specific heats, the heat
  balance and the Drake example in the tests.

A user needs no download. For another size, add a row to `wire_types.csv` from its catalog; the
tests then check that row too. They take every size of the four catalogs with one exception, the #2 AWG 7/1 ACSR, whose printed ampacity is 7 % below the calculated one. Fill the
last two columns (`final_modulus_GPa`, `thermal_expansion_per_C`) from the *Transmission Line Design
Manual*, or leave them blank; name any other source here.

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
| `--axial-stiffness` | the table's (ACSR), else not written | EA in N; over the type's total area it must be a modulus in [40, 210] GPa, which is for aluminium and steel that share the tension: for a hot ACSS line on its steel core alone, set `conductors.<line>.axial_stiffness` in the inputs file |
| `--thermal-expansion` | the table's (ACSR, AAC), else not written | in 1/K, in [0, 1e-4] |
| `--current` | not written | in A, in [0, 1e5]; heats the line; FLARE does not use it if `conductors.thermal_model` is not `ieee738` |
| `--max-operating-temperature` | not written | in °C, in [0, 300]; rates the line's spans; FLARE stops if `conductors.thermal_model` is not `ieee738` |

A value out of range stops the tool, which names the option.

**Axial stiffness and thermal expansion.** The catalogs do not give them. The table has them where the
Bureau of Reclamation manual does:

| Family | `axial_stiffness` | `thermal_expansion` |
|---|---|---|
| ACSR | final modulus x total area | final value for the stranding |
| AAC | needed | value for EC aluminium |
| AAAC, ACSS | needed | needed |

A needed key is written as a comment, and FLARE stops at start-up when a deck lacks it
(`axial_stiffness` always, `thermal_expansion` with `conductors.thermal_model = ieee738`). ACSS has
ACSR's strands, but its annealed aluminium carries less of the tension, so ACSR's values are not
copied to it.

**From the catalog to the inputs**

| Input | From |
|---|---|
| `diameter`, `mass_per_length`, `rated_breaking_strength` | converted from inches, lb per 1000 ft and lbf |
| `axial_stiffness` | the final modulus times the total area of aluminium and steel |
| `thermal_expansion` | as printed, per °C |
| `heat_capacity` | 955 J/(kg K) times the aluminium's mass plus 476 J/(kg K) times the steel's, per metre |
| `resistance` | the 60 Hz AC resistance, converted from ohm per 1000 ft |

What to know before using them:

- `rated_breaking_strength` turns the model's capacity check on. Remove the line to leave it off. The
  strength is the catalog's for a new conductor: ACSR with the regular-strength galvanized core (GA2)
  and ACSS with the regular-strength MA2 core. It does not fall when the conductor is heated.
- The final modulus is the slope of the unloading curve: that of a conductor that has already carried
  its highest tension. A new conductor stretches more on its first loading and then creeps; neither is
  modelled. Give `length` or `stringing_tension` for the final condition: with a new conductor's
  stringing tension the model understates the later sag.
- ACSR's expansion holds while aluminium and steel share the tension. In a hot conductor the steel
  carries it alone and expands less (11.5e-6 per °C), so the model then overstates the sag. Bulletin
  1724E-152, on distribution lines, puts the change near 38 °C for 6/1 and 26/7 strands and near 75 °C for
  18/1. It depends on the span, its tension and its permanent stretch; with
  the same permanent stretch a tighter span reaches it at a higher temperature.
- The thermal keys (`absorptivity`, `emissivity`, `heat_capacity`, `resistance` with its temperatures,
  `thermal_expansion`, `current`) are read only with `conductors.thermal_model = ieee738`. Without it
  FLARE prints a warning with their names at start-up and does not use them.
- For the catalogs' sun set `conductors.thermal.solar_flux = 1033` (96.0 W/ft² in W/m²). FLARE's default
  is 0, no sun, which rates Drake at 75 °C about 10 % higher.
- Above 100 °C IEEE Std 738-2023 (4.4.6) asks for the resistance at 200 °C. The catalogs give it for
  ACSS only (`--hot`). For ACSR, AAC and AAAC the model extends the line through 25 and 75 °C. For the ACSS
  sizes, which have ACSR's strands, that is at most 2.0 % from the printed resistance at 200 °C.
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
