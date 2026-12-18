# Usage: cmake -DDIR=<output dir> -P check_run_output.cmake
# Checks that a run produced the initial snapshot, a .pvd collection and a
# diagnostics file with at least one step after the initial row.
foreach(f snapshot_000000.vtu run.pvd diagnostics.csv)
  if(NOT EXISTS "${DIR}/${f}")
    message(FATAL_ERROR "missing output ${DIR}/${f}")
  endif()
endforeach()
file(STRINGS "${DIR}/diagnostics.csv" rows)
list(LENGTH rows n)
if(n LESS 3)
  message(FATAL_ERROR "diagnostics.csv has only ${n} lines")
endif()
file(GLOB snapshots "${DIR}/snapshot_*.vtu")
list(LENGTH snapshots ns)
message(STATUS "${DIR}: ${ns} snapshots, ${n} diagnostics lines")
