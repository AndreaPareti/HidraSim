# Generate build provenance without changing the header's timestamp when the
# values are unchanged. Git is optional; unavailable values remain unknown.
if(NOT DEFINED DREMTUBES_SOURCE_DIR OR NOT DEFINED DREMTUBES_GIT_HEADER)
  message(FATAL_ERROR "DREMTUBES_SOURCE_DIR and DREMTUBES_GIT_HEADER are required")
endif()

set(git_commit "")
set(edited_over_last_commit -1)

if(GIT_EXECUTABLE)
  # Git status need not refresh the source checkout's index during a build.
  set(ENV{GIT_OPTIONAL_LOCKS} 0)
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" -C "${DREMTUBES_SOURCE_DIR}" rev-parse --verify HEAD
    RESULT_VARIABLE commit_result
    OUTPUT_VARIABLE commit_output
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
    )
  if(commit_result STREQUAL "0" AND commit_output MATCHES "^[0-9a-fA-F]+$")
    set(git_commit "${commit_output}")
    execute_process(
      COMMAND "${GIT_EXECUTABLE}" -C "${DREMTUBES_SOURCE_DIR}"
        status --porcelain=v1 --untracked-files=no
      RESULT_VARIABLE status_result
      OUTPUT_VARIABLE status_output
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET
      )
    if(status_result STREQUAL "0")
      if(status_output STREQUAL "")
        set(edited_over_last_commit 0)
      else()
        set(edited_over_last_commit 1)
      endif()
    else()
      message(WARNING "Cannot determine local Git edits; software.edited_over_last_commit will be null")
    endif()
  else()
    message(WARNING "Cannot determine Git commit; software Git fields will be null")
  endif()
else()
  message(WARNING "Git is unavailable; software Git fields will be null")
endif()

set(header_content "// Generated at build time; do not edit.
#ifndef DREMTUBES_GIT_VERSION_HH
#define DREMTUBES_GIT_VERSION_HH
#define DREMTUBES_GIT_COMMIT \"${git_commit}\"
#define DREMTUBES_EDITED_OVER_LAST_COMMIT ${edited_over_last_commit}
#endif
")
set(previous_content "")
if(EXISTS "${DREMTUBES_GIT_HEADER}")
  file(READ "${DREMTUBES_GIT_HEADER}" previous_content)
endif()
if(NOT previous_content STREQUAL header_content)
  get_filename_component(header_directory "${DREMTUBES_GIT_HEADER}" DIRECTORY)
  file(MAKE_DIRECTORY "${header_directory}")
  file(WRITE "${DREMTUBES_GIT_HEADER}" "${header_content}")
endif()
