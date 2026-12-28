# FireFollow

A refined level that follows the fire (`erf.fire.refine_margin`). The fire grid stays on
level 0; level 1 is made one rectangle over the burned cells plus a margin at every
regrid, gives the fire its wind and is heated with level 0
(`erf.fire.finest_level_coupling`). The theory is in ERF's *Fire coupling* chapter,
"A finer level around the fire".

## Deck

`inputs_base`: 32 x 32 x 8 cells of 50 m, 4 x 4 fire cells of 12.5 m per column, level 1
refined 2 x 2 x 1, one-way nesting. Still air, no gravity and a prescribed rate of spread of
3 m/s from a disc of 40 m for 60 s, so that the front cannot depend on the grids. Level 1
starts from a refinement indicator that ends after 1 s.

## Running

```
MPIRUN="mpirun -np 2" ./run_follow.sh /path/to/erf_exec
```

| variant | what it is |
|---|---|
| `single` | no second level: the reference front |
| `follow` | level 1 follows the fire; checkpoint at step 30 |
| `restart` | `follow` restarted from step 30 |
| `cap` | level 1 stops 6 cells above the ground (`erf.fire.refine_top_cells`); checkpoint at step 30 |
| `cap_restart` | `cap` restarted from step 30 |
| `finer_dt` | the fire steps with level 1 (`erf.fire.advance_with_finer_level`) |
| `finer_ref` | no second level, at level 1's time step: the reference of `finer_dt` |
| `finer_moist`, `finer_restart` | `finer_dt` with `moisture_dynamic`; restarted from step 30 |
| `late` | ignition at 20 s and no level 1 before it, `advance_with_finer_level`; checkpoint at step 30 |
| `late_restart` | `late` restarted from step 30 |
| `late_ref` | no second level: the reference of `late` |
| `three` | fixed level 1, and a level 2 that changes its box at 7.5 s, inside a step of level 0 and after the fire's step |

## Checks

| check | measured |
|---|---|
| arrival time of every fire cell equals the reference's (`follow`, `cap`, `finer_dt`) | largest difference 0 s, 936 cells burned |
| at every regrid check the rectangle holds the burned cells plus the margin | smallest margin 100 m of 100 m |
| it grows on all four sides, and most checks leave it alone | 1 change after the first in 11 checks |
| `three`: arrival times equal `single`'s, level 2 moved, all three levels are heated | largest difference 0 s; x 400-700 m to 500-800 m; 49.12 K, 49.81 K, 50.40 K |
| `cap` stops at its height, `follow` reaches the domain top | 6 and 8 cells |
| the fire warms both levels | 49.1 K on level 0, 49.8 K on level 1 |
| fire and atmosphere plotfiles at step 60 after a restart at step 30 (`follow`, `cap`, `finer_moist`, `late`) | byte-identical |

The front check is about the coupling and the regridding, not about accuracy: in real
wind the fire of a moving level differs from that of a fixed one by the changed inflow.

`run_region_restart.sh` restarts a fire grid on part of level 0 (`erf.fire.region`) on other
numbers of ranks. The deck runs on 4 level-0 boxes with the fire grid on 24 x 24 of the 32 x 32
columns, is written on 4 ranks at step 30 and restarted on 4, 2 and 6; 6 ranks are more than the
checkpoint has level-0 boxes, so level 0 is re-made. It does so with the fire stepping with
level 0 (`lagged`) and with level 1 and `moisture_dynamic` (`finer`). Every field of every level
at step 60 must equal the straight run's, cell by cell. The `FireFollow_region_restart` ctest
runs it.

```
./run_region_restart.sh /path/to/erf_exec mpirun -np
```

`run_finer_wind.sh` checks that the fire reads level 1's wind. The other runs are in still air
with a prescribed rate of spread, so they would pass without it. Here the wind has vertical
shear and level 1 is refined in height too, so the lowest centres of the two levels, at 12.5 m
and 25 m, have different winds. In the fire plotfile of step 4 the reference wind of every fire
cell must be that of its column on level 1 inside level 1's box, and on level 0 outside, in the
atmosphere plotfile of step 3 (the fire steps first). `wind` takes that wind as it is.
`wind_z0` brings it to 6.1 m with a log profile over a roughness map of its own on each level
(`erf.fire.wind_sample_z0_source = surface_layer`), with the fire grid on part of level 0
(`erf.fire.region`). The `FireFollow_finer_wind` ctest runs it.

| check | measured |
|---|---|
| fire cells inside level 1's box have its wind | 1024 cells, equal to every digit in both variants |
| fire cells outside have level 0's wind | 15360 (`wind`) and 8192 (`wind_z0`) cells, equal to every digit |
| level 0's wind differs from the fire's everywhere inside the box, so ignoring level 1 fails | at least 3.4 % (`wind`) and 4.0 % (`wind_z0`) |

The `FireFollow` ctest (MPI builds, not Windows) runs the script on two ranks, in about
a minute. Nine more tests pass when the run stops with the expected message, at start-up
except for `FireFollow_indicator_abort`, which stops at the first regrid:

| test | input that must be refused |
|---|---|
| `FireFollow_anchor_abort` | the fire grid on level 1: only level 0 can keep its grid in a run that regrids |
| `FireFollow_height_abort` | a height that is not a whole number of blocks |
| `FireFollow_regrid_abort` | no regridding |
| `FireFollow_buffer_abort` | `amr.n_error_buf` above 0 |
| `FireFollow_ratio_abort` | a fire cell that would straddle two columns of level 1 |
| `FireFollow_indicator_abort` | a refinement indicator that stays on and does not form one rectangle with the fire's box |
| `FireFollow_bilinear_abort` | `wind_interp = bilinear` (the default) with several fire cells per column of level 1 and the fire stepping with level 0 |
| `FireFollow_open_columns_abort` | `structures.wind_open_columns` |
| `FireFollow_rain_abort` | `precip_source = atmosphere` with `advance_with_finer_level` |
