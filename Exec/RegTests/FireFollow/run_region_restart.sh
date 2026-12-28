#!/bin/bash
# Restart a fire grid on part of its level (erf.fire.region) on other numbers of ranks.
#
#   ./run_region_restart.sh /path/to/erf_exec mpirun -np [launcher options]
#   SKIP_RUN=1 ./run_region_restart.sh x     # only rerun the check on existing output
#
# The FireFollow deck on 4 level-0 boxes, with the fire grid on 24 x 24 of the 32 x 32 columns.
# Written on 4 ranks at step 30, restarted on 4, 2 and 6. Six ranks are more than the checkpoint
# has level-0 boxes, so that restart re-makes level 0.
# Level 1 has boxes of at most 8 cells, at least 9 of them, so that its grids are the same on every
# number of ranks. Were it split for 6 ranks, the restart would re-make it at its first regrid,
# and a level that is re-made differs from one that is not (4e-8 K here after 30 steps).
#
# lagged   the fire steps with level 0
# finer    the fire steps with level 1 (erf.fire.advance_with_finer_level), moisture_dynamic

set -u
EXE=${1:?usage: run_region_restart.sh /path/to/erf_exec launcher ranks-flag [launcher options]}
LAUNCHER=${2:-mpirun}
FLAG=${3:--np}
[ $# -ge 3 ] && shift 3 || shift $#
PY=${PYTHON:-python3}
# six ranks on a machine with fewer cores (Open MPI 4, Open MPI 5; other MPIs ignore these)
export OMPI_MCA_rmaps_base_oversubscribe=1 PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe

PREFLAGS="$*"
run () {   # ranks name [extra erf args...]
    np=$1; name=$2; shift 2
    if ! "$LAUNCHER" "$FLAG" "$np" $PREFLAGS "$EXE" inputs_base amr.max_grid_size="16 8" \
        erf.fire.region="0.0 100.0 1200.0 1300.0" erf.fire.plot_file="plt_fire_${name}_" \
        erf.plot_file_1="plt_atm_${name}_" erf.fire.fire_stats_csv_file="fire_stats_${name}.csv" \
        erf.fire.refine_log_file="refine_${name}.csv" "$@" > "run_${name}.log" 2>&1; then
        echo "run $name on $np ranks failed; the end of run_${name}.log:"
        tail -n 30 "run_${name}.log"
        exit 1
    fi
}

if [ "${SKIP_RUN:-0}" != "1" ]; then
    rm -rf plt_fire_* plt_atm_* chk_lagged* chk_finer* fire_stats_*.csv refine_*.csv run_*.log Backtrace.*
    for v in lagged finer; do
        EXTRA=""
        [ $v = finer ] && EXTRA="erf.fire.advance_with_finer_level=true erf.fire.moisture_dynamic=true"
        run 4 $v $EXTRA erf.check_int=30 erf.check_file=chk_$v
        for np in 4 2 6; do run $np ${v}_np$np $EXTRA erf.restart=chk_${v}00030; done
    done
fi

if $PY check_region_restart.py; then echo "ALL PASS"; else echo "SOME CHECKS FAILED"; exit 1; fi
