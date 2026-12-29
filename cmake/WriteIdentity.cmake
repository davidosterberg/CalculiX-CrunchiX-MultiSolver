include("${SETTINGS}")
set(CCX_SOURCE_REVISION "unknown")
set(CCX_SOURCE_STATE "unknown")
if(CCX_IDENTITY_GIT AND EXISTS "${CCX_IDENTITY_GIT}")
    execute_process(COMMAND "${CCX_IDENTITY_GIT}" rev-parse --show-toplevel
        WORKING_DIRECTORY "${CCX_IDENTITY_SOURCE_DIR}"
        RESULT_VARIABLE _root_result OUTPUT_VARIABLE _root
        OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    # Do not accidentally identify an enclosing repository for a source archive.
    if(_root_result EQUAL 0)
        file(REAL_PATH "${_root}" _root)
        file(REAL_PATH "${CCX_IDENTITY_SOURCE_DIR}" _source)
        if(_root STREQUAL _source)
            execute_process(COMMAND "${CCX_IDENTITY_GIT}" rev-parse HEAD
                WORKING_DIRECTORY "${_source}" RESULT_VARIABLE _rev_result
                OUTPUT_VARIABLE _revision OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
            execute_process(COMMAND "${CCX_IDENTITY_GIT}" status --porcelain --untracked-files=normal
                WORKING_DIRECTORY "${_source}" RESULT_VARIABLE _status_result
                OUTPUT_VARIABLE _status OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
            if(_rev_result EQUAL 0 AND _status_result EQUAL 0)
                set(CCX_SOURCE_REVISION "${_revision}")
                if(_status STREQUAL "")
                    set(CCX_SOURCE_STATE "clean")
                else()
                    set(CCX_SOURCE_STATE "dirty")
                endif()
            endif()
        endif()
    endif()
endif()

set(_header "/* Generated at build time; do not edit. */\n")
foreach(_name CCX_PRODUCT_NAME CCX_PRODUCT_VERSION CCX_EXECUTABLE_NAME
        CCX_CALCULIX_VERSION CCX_BUILT_SOLVERS CCX_DEFAULT_SOLVER
        CCX_C_COMPILER CCX_FORTRAN_COMPILER CCX_BUILD_INT64 CCX_BUILD_OPENMP
        CCX_BUILD_NATIVE CCX_SOURCE_REVISION CCX_SOURCE_STATE)
    set(_value "${${_name}}")
    string(REPLACE "\\" "\\\\" _value "${_value}")
    string(REPLACE "\"" "\\\"" _value "${_value}")
    string(REPLACE "\n" "\\n" _value "${_value}")
    string(REPLACE "\r" "\\r" _value "${_value}")
    string(REPLACE "\t" "\\t" _value "${_value}")
    string(APPEND _header "#define ${_name} \"${_value}\"\n")
endforeach()
file(WRITE "${CCX_IDENTITY_HEADER}.tmp" "${_header}")
execute_process(COMMAND "${CMAKE_COMMAND}" -E copy_if_different
    "${CCX_IDENTITY_HEADER}.tmp" "${CCX_IDENTITY_HEADER}" COMMAND_ERROR_IS_FATAL ANY)
file(REMOVE "${CCX_IDENTITY_HEADER}.tmp")
