#!/bin/bash
# Does the fire read level 1's wind inside level 1's box and level 0's outside?
#
#   [MPIRUN="mpirun -np 2"] ./run_finer_wind.sh /path/to/erf_exec
#   SKIP_RUN=1 ./run_finer_wind.sh x     # only rerun the checks on existing output
#
# inputs_base in a wind with vertical shear, with level 1 refined 2 x 2 x 2: its lowest cell
# centre is at 12.5 m and level 0's at 25 m, so the winds the two levels give the fire differ.
#
# wind      the wind of the lowest centre, as it is
# wind_z0   that wind brought to 6.1 m with a log profile, over a roughness map of its own on
#           each level (erf.fire.wind_sample_z0_source = surface_layer), with the fire grid on
#           part of level 0 (erf.fire.region)

set -u
EXE=${1:?usage: run_finer_wind.sh /path/to/erf_exec}
PY=${PYTHON:-python3}

if [ "${SKIP_RUN:-0}" != "1" ]; then
    rm -rf plt_fire_wind* plt_atm_wind* run_wind*.log refine_wind*.csv z0_level?.txt
    $PY check_finer_wind.py write_maps || exit 1
    { grep -v "^[xy]\(lo\|hi\).type\|^geometry.is_periodic\|^amr.ref_ratio_vect\|^amr.max_grid_size_z\|^erf.init_type\|^erf.use_gravity\|^erf.plot\|^erf.fire.plot_int\|^max_step" inputs_base; cat <<'EOF'
geometry.is_periodic = 1 1 0
amr.ref_ratio_vect = 2 2 2
amr.max_grid_size_z = 16
erf.init_type = input_sounding
erf.input_sounding_file = input_sounding_shear
erf.sounding_type = Ideal
erf.use_gravity = true
erf.plot_int_1 = 1
erf.plot_vars_1 = x_velocity y_velocity
erf.fire.plot_int = 4
max_step = 4
EOF
    } > inputs_wind
    Z0="erf.fire.wind_below_first_cell=log erf.fire.wind_sample_z0_source=surface_layer"
    for v in wind wind_z0; do
        case $v in
            wind)    set -- ;;
            wind_z0) set -- $Z0 "erf.most.roughness_file_name=z0_level0.txt z0_level1.txt" "erf.fire.region=100.0 200.0 1300.0 1400.0" ;;
        esac
        ${MPIRUN:-} "$EXE" inputs_wind erf.fire.plot_file="plt_fire_${v}_" erf.plot_file_1="plt_atm_${v}_" \
            erf.fire.fire_stats_csv_file="fire_stats_${v}.csv" erf.fire.refine_log_file="refine_${v}.csv" "$@" \
            > "run_${v}.log" 2>&1 || { echo "run $v failed; the end of run_${v}.log:"; tail -n 30 "run_${v}.log"; exit 1; }
    done
fi

if $PY check_finer_wind.py; then echo "ALL PASS"; else echo "SOME CHECKS FAILED"; exit 1; fi
