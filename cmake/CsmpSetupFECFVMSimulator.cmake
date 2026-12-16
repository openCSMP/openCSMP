# SPDX-FileCopyrightText: © 2026 The openCSMP project
#
# SPDX-License-Identifier: LGPL-3.0-only

# Sets up the directory in which the FECFVM simulator is run (its "run directory").
#
# Run through the build target (also done whenever csmp_FECFVM_simulator is built)
#     cmake --build <build dir> --target setup_fecfvm_simulator
# or directly
#     cmake -DCSMP_FECFVM_EXAMPLES=<repository>/FECFVM_simulator/example_input_data
#           -DCSMP_FECFVM_RUN_DIR=<run directory> [-DCSMP_REPOSITORY=<repository>]
#           [-DCSMP_FECFVM_EXECUTABLE=<path of csmp_FECFVM_simulator>]
#           -P cmake/CsmpSetupFECFVMSimulator.cmake
#
# Copies each example model to <run directory>/<model directory>. Files that already exist there
# are left untouched, so that inputs edited by the user and results of earlier runs survive a
# repeated setup. To get a fresh copy of an input file, delete it in the run directory.
#
# With CSMP_FECFVM_EXECUTABLE, it also writes the launcher <run directory>/csmp_FECFVM_simulator
# (csmp_FECFVM_simulator.cmd on Windows), which runs that executable in the current directory:
#     cd <run directory>/InjectorProducer_model
#     ../csmp_FECFVM_simulator xsection 4
# The launcher is re-written by every setup, so that it follows the build directory.

if(NOT CSMP_FECFVM_EXAMPLES OR NOT CSMP_FECFVM_RUN_DIR)
    message(FATAL_ERROR "CsmpSetupFECFVMSimulator.cmake: CSMP_FECFVM_EXAMPLES and CSMP_FECFVM_RUN_DIR must be set")
endif()

# a leading ~ is not expanded when the path comes from a CMake cache entry
if(CSMP_FECFVM_RUN_DIR MATCHES "^~" AND DEFINED ENV{HOME})
    string(REGEX REPLACE "^~" "$ENV{HOME}" CSMP_FECFVM_RUN_DIR "${CSMP_FECFVM_RUN_DIR}")
endif()
get_filename_component(_examples "${CSMP_FECFVM_EXAMPLES}" ABSOLUTE)
get_filename_component(_run_dir  "${CSMP_FECFVM_RUN_DIR}"  ABSOLUTE)

if(NOT IS_DIRECTORY "${_examples}")
    message(FATAL_ERROR "Example models of the FECFVM simulator not found: ${_examples}")
endif()

# simulation output does not belong into the repository
if(CSMP_REPOSITORY)
    get_filename_component(_repository "${CSMP_REPOSITORY}" ABSOLUTE)
    string(FIND "${_run_dir}/" "${_repository}/" _position)
    if(_position EQUAL 0)
        message(FATAL_ERROR
                "The run directory of the FECFVM simulator must be located outside of the repository.\n"
                "  run directory: ${_run_dir}\n"
                "  repository:    ${_repository}\n"
                "Configure with -DCSMP_FECFVM_RUN_DIR=<directory outside of the repository>")
    endif()
endif()

file(MAKE_DIRECTORY "${_run_dir}")

file(GLOB_RECURSE _files RELATIVE "${_examples}" "${_examples}/*")
set(_copied 0)
set(_kept   0)
foreach(_file IN LISTS _files)
    if(_file MATCHES "(^|/)\\.DS_Store$" OR _file MATCHES "(^|/)__MACOSX/")
        continue()
    endif()
    if(EXISTS "${_run_dir}/${_file}")
        math(EXPR _kept "${_kept} + 1")
    else()
        get_filename_component(_subdirectory "${_file}" DIRECTORY)
        file(COPY "${_examples}/${_file}" DESTINATION "${_run_dir}/${_subdirectory}")
        math(EXPR _copied "${_copied} + 1")
    endif()
endforeach()

# the launcher: runs the csmp_FECFVM_simulator of this build in the directory it is called from
set(_launcher "")
if(CSMP_FECFVM_EXECUTABLE)
    get_filename_component(_executable "${CSMP_FECFVM_EXECUTABLE}" ABSOLUTE)
    if(CMAKE_HOST_WIN32)
        set(_launcher "${_run_dir}/csmp_FECFVM_simulator.cmd")
        file(TO_NATIVE_PATH "${_executable}" _native_executable)
        file(WRITE "${_launcher}"
             "@echo off\r\n"
             "rem Runs the FECFVM simulator in the current directory. Written by the setup_fecfvm_simulator\r\n"
             "rem target of openCSMP, which re-writes it every time: do not edit.\r\n"
             "if not exist \"${_native_executable}\" (\r\n"
             "  echo csmp_FECFVM_simulator was not found at ${_native_executable} 1>&2\r\n"
             "  echo Build it first, then run this launcher again. 1>&2\r\n"
             "  exit /b 1\r\n"
             ")\r\n"
             "\"${_native_executable}\" %*\r\n")
    else()
        set(_launcher "${_run_dir}/csmp_FECFVM_simulator")
        file(WRITE "${_launcher}"
             "#!/bin/sh\n"
             "# Runs the FECFVM simulator in the current directory. Written by the setup_fecfvm_simulator\n"
             "# target of openCSMP, which re-writes it every time: do not edit.\n"
             "if [ ! -x \"${_executable}\" ]; then\n"
             "  echo \"csmp_FECFVM_simulator was not found at ${_executable}\" 1>&2\n"
             "  echo \"Build it first, then run this launcher again.\" 1>&2\n"
             "  exit 1\n"
             "fi\n"
             "exec \"${_executable}\" \"$@\"\n")
        file(CHMOD "${_launcher}" PERMISSIONS
             OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
    endif()
endif()

message(STATUS "Run directory of the FECFVM simulator: ${_run_dir}")
message(STATUS "  example files copied: ${_copied}, already present (kept): ${_kept}")
if(_launcher)
    message(STATUS "  launcher: ${_launcher}")
endif()
