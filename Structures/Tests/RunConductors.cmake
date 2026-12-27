# Run a conductor deck and check what it writes: the plotfile against its gold with fcompare,
# and the log LOG (a line's log, <output_root>.dat for a single span or <output_root>_spanK.dat
# for span K of a line on towers, one row per step) against the committed gold log GOLD, field
# by field to SIGDIGITS significant digits.
#
# With TOTALS (a file such as conductors/total_load.dat, columns time, drag_x..z, force_on_air_x..z,
# source_x..z, in N), every row must also have the integrated momentum source equal to the force
# the lines put into the air, to SIGDIGITS digits: the spreading's normalisation is exact.
#
# With EXTRA_LOGS (space-separated files written by the run), each is compared the same way with
# the gold <GOLD_DIR>/<file name><GOLD_SUFFIX>; a comma-separated table (.csv) is compared as a
# whitespace-separated one.
#
# The run leaves its state in WORKING_DIRECTORY/conductor_run.txt for collect_conductor_golds.py:
# "ran" once the simulation has ended well, "passed" once everything agrees; no file before.
#
# With OPTIONS (space-separated key=value inputs), the run takes them after the deck: a deck's
# variant, such as the old forms of a model against golds of their own.
#
# Variables: MPIEXEC, MPIEXEC_NUMPROC_FLAG, MPIEXEC_PREFLAGS, NRANKS, TEST_EXE, CONFIG, INPUT,
# WORKING_DIRECTORY, FCOMPARE, PLTFILE, PLOT_GOLD, RTOL, ATOL, LOG, GOLD, SIGDIGITS, TOTALS,
# EXTRA_LOGS, GOLD_DIR, GOLD_SUFFIX, OPTIONS.

cmake_minimum_required(VERSION 3.20)
include("${CMAKE_CURRENT_LIST_DIR}/../../Submodules/ERF/Tests/MPILauncher.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/../../Submodules/ERF/Tests/ResolveExecutable.cmake")
include("${CMAKE_CURRENT_LIST_DIR}/../../Tests/CompareDataLogs.cmake")
# The golds come from another machine: a quantity zero by symmetry (the drag along a span set
# square to the wind, the wind along it) prints as roundoff, 1e-12 on one machine and 1e-7 on
# another, which no number of significant digits compares. Below 1e-4 an ungrouped logged value
# counts as zero. The rule is for such roundoff of exact zeros (the stub's swing_deg at time 0,
# say); a small value that is real (a cross-arm displacement of 1e-5 m, the drag along a span in
# N) belongs to one of the groups below, which do not use the rule.
set(ERF_DATALOG_ZERO_EXPONENT -4)
# The components of one vector, the loads one support carries and the statistics of one quantity
# compare normwise (ConductorLogGroups.cmake)
include("${CMAKE_CURRENT_LIST_DIR}/ConductorLogGroups.cmake")

foreach(arg TEST_EXE INPUT WORKING_DIRECTORY FCOMPARE PLTFILE PLOT_GOLD LOG GOLD)
    if(NOT DEFINED ${arg} OR "${${arg}}" STREQUAL "")
        message(FATAL_ERROR "RunConductors.cmake: ${arg} must be given")
    endif()
endforeach()
if(NOT DEFINED NRANKS OR "${NRANKS}" STREQUAL "")
    set(NRANKS 1)
endif()
if(NOT DEFINED SIGDIGITS OR "${SIGDIGITS}" STREQUAL "")
    set(SIGDIGITS 8)
endif()
if(NOT DEFINED RTOL OR "${RTOL}" STREQUAL "")
    set(RTOL 2.0e-10)
endif()
if(NOT DEFINED ATOL OR "${ATOL}" STREQUAL "")
    set(ATOL 2.0e-10)
endif()

erf_resolve_executable(TEST_EXE "${TEST_EXE}" CONFIG "${CONFIG}" CONTEXT "RunConductors.cmake: ERF executable")
erf_resolve_executable(FCOMPARE "${FCOMPARE}" CONFIG "${CONFIG}" CONTEXT "RunConductors.cmake: fcompare")
erf_mpi_launcher_command(launcher
    LAUNCHER "${MPIEXEC}" NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}" NRANKS ${NRANKS}
    PREFLAGS "${MPIEXEC_PREFLAGS}" CONTEXT "RunConductors.cmake")
erf_mpi_launcher_command(launch_one
    LAUNCHER "${MPIEXEC}" NUMPROC_FLAG "${MPIEXEC_NUMPROC_FLAG}" NRANKS 1
    PREFLAGS "${MPIEXEC_PREFLAGS}" CONTEXT "RunConductors.cmake")

set(log "${WORKING_DIRECTORY}/simulation.log")
set(run_state "${WORKING_DIRECTORY}/conductor_run.txt")
separate_arguments(extra UNIX_COMMAND "${EXTRA_LOGS}")
file(REMOVE "${run_state}" "${WORKING_DIRECTORY}/${LOG}")
foreach(extra_log IN LISTS extra)
    file(REMOVE "${WORKING_DIRECTORY}/${extra_log}")
endforeach()
file(REMOVE_RECURSE "${WORKING_DIRECTORY}/${PLTFILE}")
separate_arguments(options UNIX_COMMAND "${OPTIONS}")
execute_process(
    COMMAND ${launcher} ${TEST_EXE} ${INPUT} amrex.call_addr2line=0 ${options}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_FILE "${log}"
    ERROR_FILE "${log}"
    RESULT_VARIABLE result)
if(NOT result EQUAL 0)
    file(READ "${log}" contents)
    message(FATAL_ERROR "RunConductors.cmake: the simulation failed (${result}):\n${contents}")
endif()
file(WRITE "${run_state}" "ran\n")

# ---- plotfile against the gold ----
execute_process(
    COMMAND ${launch_one} ${FCOMPARE} --abort_if_not_all_found -a -r ${RTOL} --abs_tol ${ATOL}
            ${PLOT_GOLD} ${WORKING_DIRECTORY}/${PLTFILE}
    WORKING_DIRECTORY "${WORKING_DIRECTORY}"
    OUTPUT_VARIABLE fc_out ERROR_VARIABLE fc_out
    RESULT_VARIABLE fc_result)
if(NOT fc_result EQUAL 0)
    message(FATAL_ERROR "RunConductors.cmake: the plotfile differs from its gold (${fc_result}):\n${fc_out}")
endif()

# ---- the span's log against the gold log ----
if(NOT EXISTS "${WORKING_DIRECTORY}/${LOG}")
    message(FATAL_ERROR "RunConductors.cmake: the run wrote no ${LOG}")
endif()
erf_compare_data_logs("${WORKING_DIRECTORY}/${LOG}" "${GOLD}" ${SIGDIGITS} 2 logs_agree log_message)
if(NOT logs_agree)
    message(FATAL_ERROR "RunConductors.cmake: ${LOG} differs from its gold: ${log_message}")
endif()
file(STRINGS "${WORKING_DIRECTORY}/${LOG}" rows)
list(LENGTH rows nrows)
message(STATUS "RunConductors: ${LOG} agrees with its gold (${nrows} rows), plotfile agrees")

# ---- further logs against their golds ----
if(DEFINED EXTRA_LOGS AND NOT "${EXTRA_LOGS}" STREQUAL "")
    foreach(extra_log IN LISTS extra)
        get_filename_component(extra_name "${extra_log}" NAME)
        set(extra_gold "${GOLD_DIR}/${extra_name}${GOLD_SUFFIX}")
        if(NOT EXISTS "${WORKING_DIRECTORY}/${extra_log}")
            message(FATAL_ERROR "RunConductors.cmake: the run wrote no ${extra_log}")
        endif()
        if(NOT EXISTS "${extra_gold}")
            message(FATAL_ERROR "RunConductors.cmake: no gold ${extra_gold} for ${extra_log}")
        endif()
        set(run_table "${WORKING_DIRECTORY}/${extra_log}")
        if(extra_name MATCHES "\\.csv$")
            foreach(which run gold)
                if(which STREQUAL "run")
                    file(READ "${WORKING_DIRECTORY}/${extra_log}" table)
                else()
                    file(READ "${extra_gold}" table)
                endif()
                string(REPLACE "," " " table "${table}")
                file(WRITE "${WORKING_DIRECTORY}/compare_${which}_${extra_name}.txt" "${table}")
            endforeach()
            set(run_table "${WORKING_DIRECTORY}/compare_run_${extra_name}.txt")
            set(extra_gold "${WORKING_DIRECTORY}/compare_gold_${extra_name}.txt")
        endif()
        erf_compare_data_logs("${run_table}" "${extra_gold}" ${SIGDIGITS} 2 logs_agree log_message)
        if(NOT logs_agree)
            message(FATAL_ERROR "RunConductors.cmake: ${extra_log} differs from its gold: ${log_message}")
        endif()
        message(STATUS "RunConductors: ${extra_log} agrees with its gold")
    endforeach()
endif()

# ---- the spread source integrates to the force on the air ----
if(DEFINED TOTALS AND NOT "${TOTALS}" STREQUAL "")
    if(NOT EXISTS "${WORKING_DIRECTORY}/${TOTALS}")
        message(FATAL_ERROR "RunConductors.cmake: the run wrote no ${TOTALS}")
    endif()
    file(STRINGS "${WORKING_DIRECTORY}/${TOTALS}" total_rows)
    list(LENGTH total_rows ntotal)
    if(ntotal LESS 2)
        message(FATAL_ERROR "RunConductors.cmake: ${TOTALS} holds no data rows")
    endif()
    # at least one force of 1 N or more, so that the check is not of roundoff alone
    set(nonzero FALSE)
    foreach(row IN LISTS total_rows)
        if(row MATCHES "^time")
            continue()
        endif()
        string(REGEX MATCHALL "[^ \t]+" fields "${row}")
        list(LENGTH fields nfields)
        if(NOT nfields EQUAL 10)
            message(FATAL_ERROR "RunConductors.cmake: ${TOTALS} row '${row}' does not have 10 columns")
        endif()
        foreach(d 0 1 2)
            math(EXPR ia "4 + ${d}")
            math(EXPR ib "7 + ${d}")
            list(GET fields ${ia} force)
            list(GET fields ${ib} source)
            erf_numbers_close("${force}" "${source}" ${SIGDIGITS} 2 close)
            if(NOT close)
                message(FATAL_ERROR "RunConductors.cmake: ${TOTALS}: the integrated source ${source} N differs from the "
                                    "force on the air ${force} N in row '${row}'")
            endif()
            erf_read_decimal("${force}" force_ok force_sign force_digits force_exp)
            if(force_ok AND NOT "${force_digits}" STREQUAL "0")
                string(LENGTH "${force_digits}" force_ndigits)
                math(EXPR force_lead "${force_exp} + ${force_ndigits} - 1")
                if(NOT force_lead LESS 0)
                    set(nonzero TRUE)
                endif()
            endif()
        endforeach()
    endforeach()
    if(NOT nonzero)
        message(FATAL_ERROR "RunConductors.cmake: ${TOTALS}: no force on the air reaches 1 N; nothing was checked")
    endif()
    message(STATUS "RunConductors: the integrated source equals the force on the air in every row of ${TOTALS}")
endif()

file(WRITE "${run_state}" "passed\n")
