# Usage: cmake -DEXE=<program> -DARGS=<a;b;c> -DEXPECT_CODE=<n> -DPATTERN=<regex> -P expect_failure.cmake
# Passes if the program exits with EXPECT_CODE and its stderr matches PATTERN.
execute_process(COMMAND ${EXE} ${ARGS} RESULT_VARIABLE code ERROR_VARIABLE err OUTPUT_QUIET)
if(NOT code EQUAL EXPECT_CODE)
  message(FATAL_ERROR "exit code ${code}, expected ${EXPECT_CODE}; stderr:\n${err}")
endif()
string(FIND "${err}" "${PATTERN}" pos)
if(pos EQUAL -1)
  message(FATAL_ERROR "stderr does not contain '${PATTERN}':\n${err}")
endif()
