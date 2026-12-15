cmake_minimum_required(VERSION 3.16)
project(multiphysics LANGUAGES CXX)

# Build (PETSc is located through PETSC_DIR; MPI through the compiler wrapper):
#   export PETSC_DIR=/path/to/petsc            # prefix install (contains lib/pkgconfig/PETSc.pc)
#   cmake -S . -B build-cmake -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_BUILD_TYPE=Release
#   cmake --build build-cmake -j
#   ctest --test-dir build-cmake --output-on-failure          # unit tests + metrics baseline
# The Makefile keeps working and builds into ./build and ./multiphysics.

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(MP_BUILD_TESTS "Build unit tests and register CTest tests" ON)
option(MP_REGRESSION_CASES "Also register the (slow) validation drivers as CTest tests" OFF)
set(MP_PYTHON "python3" CACHE STRING "Python interpreter used by the regression tests")

# ---- PETSc -------------------------------------------------------------------
# Prefix install assumed (same as the Makefile): $PETSC_DIR/include, $PETSC_DIR/lib/pkgconfig/PETSc.pc.
# The .pc file is parsed directly so that pkg-config itself is not required.
set(PETSC_DIR "$ENV{PETSC_DIR}" CACHE PATH "PETSc install prefix")
if(NOT PETSC_DIR)
  message(FATAL_ERROR "Set PETSC_DIR (environment or -DPETSC_DIR=...) to the PETSc install prefix")
endif()
find_file(MP_PETSC_PC NAMES PETSc.pc petsc.pc PATHS "${PETSC_DIR}/lib/pkgconfig" NO_DEFAULT_PATH)
if(NOT MP_PETSC_PC)
  message(FATAL_ERROR "No PETSc.pc under ${PETSC_DIR}/lib/pkgconfig (is PETSC_DIR a prefix install?)")
endif()
file(STRINGS "${MP_PETSC_PC}" MP_PETSC_PRIVATE REGEX "^Libs\\.private:")
string(REGEX REPLACE "^Libs\\.private:[ \t]*" "" MP_PETSC_PRIVATE "${MP_PETSC_PRIVATE}")
separate_arguments(MP_PETSC_PRIVATE UNIX_COMMAND "${MP_PETSC_PRIVATE}")
set(PETSC_STATIC_INCLUDE_DIRS "${PETSC_DIR}/include")
set(PETSC_STATIC_LDFLAGS "-L${PETSC_DIR}/lib" "-lpetsc" ${MP_PETSC_PRIVATE})

# ---- Library with every translation unit except main() ------------------------
file(GLOB_RECURSE MP_SOURCES CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/src/*.cpp")
list(FILTER MP_SOURCES EXCLUDE REGEX "/src/main\\.cpp$")

add_library(mpcore STATIC ${MP_SOURCES})
target_include_directories(mpcore PUBLIC "${CMAKE_SOURCE_DIR}/src" ${PETSC_STATIC_INCLUDE_DIRS})
target_compile_options(mpcore PUBLIC -Wall -Wextra -Wpedantic)
target_link_libraries(mpcore PUBLIC ${PETSC_STATIC_LDFLAGS})

add_executable(multiphysics src/main.cpp)
target_link_libraries(multiphysics PRIVATE mpcore)

# ---- Tests ---------------------------------------------------------------------
if(MP_BUILD_TESTS)
  enable_testing()
  file(GLOB MP_TEST_SOURCES CONFIGURE_DEPENDS "${CMAKE_SOURCE_DIR}/tests/test_*.cpp")
  foreach(test_source ${MP_TEST_SOURCES})
    get_filename_component(test_name "${test_source}" NAME_WE)
    add_executable(${test_name} "${test_source}" tests/TestMain.cpp)
    target_include_directories(${test_name} PRIVATE tests)
    target_link_libraries(${test_name} PRIVATE mpcore)
    add_test(NAME ${test_name} COMMAND ${test_name})
    set_tests_properties(${test_name} PROPERTIES LABELS unit)
  endforeach()

  # Compares the current validation/*_metrics.csv with the committed baseline.
  # Re-run the validation drivers first (see MP_REGRESSION_CASES) to refresh them.
  add_test(NAME metrics_vs_baseline
    COMMAND ${MP_PYTHON} "${CMAKE_SOURCE_DIR}/tests/regression/compare_metrics.py"
            --baseline "${CMAKE_SOURCE_DIR}/tests/regression/baseline"
            --current "${CMAKE_SOURCE_DIR}/validation")
  set_tests_properties(metrics_vs_baseline PROPERTIES LABELS regression)

  # CLI smoke test: unknown settings must produce a warning on stderr.
  add_test(NAME config_unused_key_warning
    COMMAND ${MP_PYTHON} "${CMAKE_SOURCE_DIR}/tests/regression/check_unused_key_warning.py"
            $<TARGET_FILE:multiphysics> "${CMAKE_SOURCE_DIR}")
  set_tests_properties(config_unused_key_warning PROPERTIES LABELS unit)

  if(MP_REGRESSION_CASES)
    # The validation drivers launch <repo>/multiphysics, so put the binary there
    # (same place the Makefile uses).
    set_target_properties(multiphysics PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}")
    # Each driver runs the solver on its cases, rewrites validation/*_metrics.csv,
    # then the comparison is repeated for the whole directory.
    set(MP_SUITES validate_neutron validate_acoustic validate_elastic validate_multispecies
                  validate_reacting validate_multiphase validate_coupling validate_coupling_complex
                  validate_nth validate_thermal_compressible)
    foreach(suite ${MP_SUITES})
      add_test(NAME regression_${suite}
        COMMAND ${MP_PYTHON} "${CMAKE_SOURCE_DIR}/cases/${suite}.py" --run
        WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}")
      set_tests_properties(regression_${suite} PROPERTIES LABELS "regression;slow" TIMEOUT 3600)
    endforeach()
  endif()
endif()
