# Refresh on every build. Unknown Git values become null in the JSON.
set(commit "")
set(edited -1)
if(GIT_EXECUTABLE)
  set(ENV{GIT_OPTIONAL_LOCKS} 0)
  execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse --verify HEAD
    RESULT_VARIABLE result OUTPUT_VARIABLE revision OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(result STREQUAL "0")
    set(commit "${revision}")
    execute_process(COMMAND "${GIT_EXECUTABLE}" status --porcelain --untracked-files=no
      RESULT_VARIABLE result OUTPUT_VARIABLE changes ERROR_QUIET)
    if(result STREQUAL "0")
      if(changes STREQUAL "")
        set(edited 0)
      else()
        set(edited 1)
      endif()
    endif()
  endif()
endif()

# Leave the timestamp alone when the same revision is rebuilt.
set(header "#pragma once
#define DREMTUBES_GIT_COMMIT \"${commit}\"
#define DREMTUBES_EDITED_OVER_LAST_COMMIT ${edited}
")
if(EXISTS "${GIT_HEADER}")
  file(READ "${GIT_HEADER}" previous)
endif()
if(NOT header STREQUAL previous)
  file(WRITE "${GIT_HEADER}" "${header}")
endif()
