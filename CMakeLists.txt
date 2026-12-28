# vertical_grids: the vertical grids of a water column, made once at start-up (zoomed sigma
# layers, the s-coordinates of ROMS and CROCO), as pure kernels. An add-on for GOTM and MBW
# (made from the template of the externals repository, docs/writing_an_addon.md).
#
#   cmake -S . -B build && cmake --build build && ctest --test-dir build
#
# Options:
#   VERTICAL_GRIDS_REAL_KIND  kind of the reals: real32, real64 (default); a model
#                          passes its own before externals_add(vertical_grids ...)
#   VERTICAL_GRIDS_TESTS      build the tests (default: on when this is the top project)
#   VERTICAL_GRIDS_PYTHON     build the Python extension (set by pip install .); the kernels are
#                          bind(c), so the reals are C's float or double (no real128);
#                          the Python package is real64
cmake_minimum_required(VERSION 3.14)
project(vertical_grids VERSION 0.1.0 LANGUAGES Fortran)

set(VERTICAL_GRIDS_REAL_KIND real64 CACHE STRING "Kind of the reals (a constant of iso_fortran_env)")
set_property(CACHE VERTICAL_GRIDS_REAL_KIND PROPERTY STRINGS real32 real64)
if(VERTICAL_GRIDS_REAL_KIND STREQUAL "real64")
  set(VERTICAL_GRIDS_C_KIND c_double)
elseif(VERTICAL_GRIDS_REAL_KIND STREQUAL "real32")
  set(VERTICAL_GRIDS_C_KIND c_float)
else()
  message(FATAL_ERROR "VERTICAL_GRIDS_REAL_KIND must be real32 or real64 (the kernels are bind(c)), not '${VERTICAL_GRIDS_REAL_KIND}'")
endif()
option(VERTICAL_GRIDS_PYTHON "Build the Python extension (set by pip install)" OFF)
if(VERTICAL_GRIDS_PYTHON AND NOT VERTICAL_GRIDS_REAL_KIND STREQUAL "real64")
  message(FATAL_ERROR "The Python package needs VERTICAL_GRIDS_REAL_KIND real64 (numpy's float64)")
endif()
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR AND NOT VERTICAL_GRIDS_PYTHON)
  set(_tests_default ON)
else()
  set(_tests_default OFF)
endif()
option(VERTICAL_GRIDS_TESTS "Build the tests of vertical_grids" ${_tests_default})

configure_file(src/vertical_grids_kinds.F90.in ${CMAKE_CURRENT_BINARY_DIR}/vertical_grids_kinds.F90 @ONLY)
add_library(vertical_grids src/vertical_grids.F90 src/vertical_grids_c.F90
            ${CMAKE_CURRENT_BINARY_DIR}/vertical_grids_kinds.F90)
add_library(vertical_grids::vertical_grids ALIAS vertical_grids)
set_target_properties(vertical_grids PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules)
target_include_directories(vertical_grids PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/modules> $<INSTALL_INTERFACE:include>)
set(_targets vertical_grids)

if(VERTICAL_GRIDS_TESTS)
  enable_testing()
  add_executable(test_vertical_grids tests/test_vertical_grids.F90)
  set_target_properties(test_vertical_grids PROPERTIES Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules_test)
  target_link_libraries(test_vertical_grids PRIVATE vertical_grids)
  add_test(NAME test_vertical_grids COMMAND test_vertical_grids)
  set_tests_properties(test_vertical_grids PROPERTIES LABELS vertical_grids)
endif()

if(VERTICAL_GRIDS_PYTHON)
  enable_language(C)
  find_package(Python3 REQUIRED COMPONENTS Interpreter Development.Module NumPy)
  add_custom_command(OUTPUT _vertical_grids.c
    COMMENT "Cython: _vertical_grids.pyx -> _vertical_grids.c"
    COMMAND Python3::Interpreter -m cython "${CMAKE_CURRENT_SOURCE_DIR}/python/_vertical_grids.pyx"
            -o "${CMAKE_CURRENT_BINARY_DIR}/_vertical_grids.c"
    DEPENDS python/_vertical_grids.pyx
    VERBATIM
  )
  Python3_add_library(_vertical_grids MODULE WITH_SOABI "${CMAKE_CURRENT_BINARY_DIR}/_vertical_grids.c")
  target_link_libraries(_vertical_grids PRIVATE vertical_grids Python3::NumPy)
  install(TARGETS _vertical_grids DESTINATION vertical_grids)
elseif(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  include(GNUInstallDirs)
  install(TARGETS ${_targets} EXPORT vertical_gridsTargets)
  install(DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/modules/ DESTINATION include)
  install(EXPORT vertical_gridsTargets NAMESPACE vertical_grids:: FILE vertical_gridsConfig.cmake
          DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/vertical_grids)
endif()

# SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS
# SPDX-License-Identifier: EUPL-1.2
