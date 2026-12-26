#!/bin/bash
# Run the FireFollow variants and check them.
#
#   [MPIRUN="mpirun -np 2"] ./run_follow.sh /path/to/erf_exec
#   SKIP_RUN=1 ./run_follow.sh x     # only rerun the checks on existing output
#
# single    no second level: the reference front
# follow    level 1 follows the fire, checkpoint at step 30
# restart   follow restarted from step 30
# cap       the rectangle stops 6 cells above the ground (erf.fire.refine_top_cells), checkpoint at step 30
# cap_restart  cap restarted from step 30
# finer_dt  the fire steps with level 1 (erf.fire.advance_with_finer_level); reference
#           finer_ref, no second level at level 1's time step
# finer_restart  finer_dt with moisture_dynamic, checkpoint at step 30 (finer_moist), restarted from it
# late      ignition at 20 s, no level 1 before it, the fire steps with level 1 once that exists;
#           checkpoint at step 30; reference late_ref, no second level
# late_restart  late restarted from step 30
# three     fixed level 1, and a level 2 that changes its box inside a step of level 0, after the
#           fire's step (at 7.5 s)

set -u
EXE=${1:?usage: run_follow.sh /path/to/erf_exec}
PY=${PYTHON:-python3}

DECK=inputs_base
must_run () {   # variant [extra erf args...]
    v=$1; shift
    if ! ${MPIRUN:-} "$EXE" "$DECK" erf.fire.plot_file="plt_fire_${v}_" erf.plot_file_1="plt_atm_${v}_" \
        erf.fire.fire_stats_csv_file="fire_stats_${v}.csv" erf.fire.refine_log_file="refine_${v}.csv" "$@" > "run_${v}.log" 2>&1; then
        echo "run $v failed; the end of run_${v}.log:"
        tail -n 30 "run_${v}.log"
        exit 1
    fi
}
SINGLE="amr.max_level=0 erf.fire.finest_level_coupling=false"

if [ "${SKIP_RUN:-0}" != "1" ]; then
    rm -rf plt_fire_* plt_atm_* chk_follow* chk_cap* chk_moist* chk_late* fire_stats_*.csv refine_*.csv run_*.log Backtrace.*
    # the margins need a level to move: the one-level references leave them out
    grep -v "erf.fire.refine_\|erf.refinement_indicators\|erf.box1\." inputs_base > inputs_single
    for v in "single erf.fixed_dt=1.0" "finer_ref erf.fixed_dt=0.5 max_step=120 erf.fire.plot_int=60 erf.plot_int_1=60"; do
        set -- $v; name=$1; shift
        ${MPIRUN:-} "$EXE" inputs_single $SINGLE erf.fire.plot_file="plt_fire_${name}_" erf.plot_file_1="plt_atm_${name}_" \
            erf.fire.fire_stats_csv_file="fire_stats_${name}.csv" "$@" > "run_${name}.log" 2>&1 || { tail -n 30 "run_${name}.log"; exit 1; }
    done
    must_run follow   erf.check_int=30 erf.check_file=chk_follow
    must_run restart  erf.restart=chk_follow00030
    must_run cap      erf.fire.refine_top_cells=6 erf.check_int=30 erf.check_file=chk_cap
    must_run cap_restart erf.fire.refine_top_cells=6 erf.restart=chk_cap00030
    FINER="erf.fire.advance_with_finer_level=true"
    must_run finer_dt $FINER
    must_run finer_moist $FINER erf.fire.moisture_dynamic=true erf.check_int=30 erf.check_file=chk_moist
    must_run finer_restart $FINER erf.fire.moisture_dynamic=true erf.restart=chk_moist00030
    # nothing burns, and nothing makes level 1, before 20 s
    LATE="erf.fire.ignition_r=0.0 erf.fire.ignition.schedule_file=late.csv"
    grep -v "erf.refinement_indicators\|erf.box1\." inputs_base > inputs_late
    ${MPIRUN:-} "$EXE" inputs_single $SINGLE $LATE erf.fire.plot_file=plt_fire_late_ref_ erf.plot_file_1=plt_atm_late_ref_ \
        erf.fire.fire_stats_csv_file=fire_stats_late_ref.csv > run_late_ref.log 2>&1 || { tail -n 30 run_late_ref.log; exit 1; }
    { grep -v "^amr.max_level\|^amr.ref_ratio_vect" inputs_single; cat <<'EOF'
amr.max_level = 2
amr.ref_ratio_vect = 2 2 1 2 2 1
erf.refinement_indicators = outer west east
erf.outer.max_level = 1
erf.outer.in_box_lo = 300.0 400.0
erf.outer.in_box_hi = 900.0 1000.0
erf.west.max_level = 2
erf.west.in_box_lo = 400.0 500.0
erf.west.in_box_hi = 700.0 900.0
erf.west.end_time = 7.2
erf.east.max_level = 2
erf.east.in_box_lo = 500.0 500.0
erf.east.in_box_hi = 800.0 900.0
erf.east.start_time = 7.2
EOF
    } > inputs_three
    DECK=inputs_three
    must_run three amr.v=1
    DECK=inputs_late
    must_run late $LATE $FINER erf.check_int=30 erf.check_file=chk_late
    must_run late_restart $LATE $FINER erf.restart=chk_late00030
fi

if $PY check_follow.py; then echo "ALL PASS"; else echo "SOME CHECKS FAILED"; exit 1; fi
