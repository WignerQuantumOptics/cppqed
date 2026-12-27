# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#
# The executables of the framework benchmarks (#80), built only when CPPQED_FRAMEWORK_BENCHMARKS is ON
# (benchmarks/frameworks/README.md). Each is a system of the comparison, as an executable like those of examples/.

message(STATUS "Configuring the framework benchmarks")

# The numbers of atoms for which atoms_cavity.cc is compiled: an executable for each, since the number of subsystems
# is a compile-time parameter
set(CPPQED_BENCHMARK_ATOMS "1;2;3;4;5;6" CACHE STRING "Numbers of atoms that the framework benchmark's atoms-in-a-cavity system is built for")

function(add_framework_benchmark name source)
  add_executable(${name} ${source})
  target_link_libraries(${name} CPPQED::CPPQEDelements)
  if (TARGET PkgConfig::JEMALLOC)
    target_link_libraries(${name} PkgConfig::JEMALLOC) # directly into the executable, as for the examples
  endif ()
  set_property(GLOBAL APPEND PROPERTY CPPQED_FRAMEWORK_BENCHMARK_TARGETS ${name})
endfunction()

add_framework_benchmark(bench_cavity cavity.cc)
add_framework_benchmark(bench_jaynes_cummings jaynes_cummings.cc)
add_framework_benchmark(bench_particle_cavity particle_cavity.cc)

foreach(m ${CPPQED_BENCHMARK_ATOMS})
  add_framework_benchmark(bench_atoms${m}_cavity atoms_cavity.cc)
  target_compile_definitions(bench_atoms${m}_cavity PRIVATE ATOMS=${m})
endforeach()

get_property(targets GLOBAL PROPERTY CPPQED_FRAMEWORK_BENCHMARK_TARGETS)
add_custom_target(frameworkBenchmarks DEPENDS ${targets})

# What each executable applies, written out as matrices, against the model that the other frameworks are given for the
# same system (run.py --models-only, with the reference driver: Python alone). A change to an element that changes
# its operators, or to an executable that the model doesn't follow, fails here.
if (BUILD_TESTING)
  find_package(Python3 COMPONENTS Interpreter)
  if (Python3_Interpreter_FOUND)
    add_test(NAME frameworks_models
             COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/../run.py --models-only --build ${CMAKE_BINARY_DIR})
    # What a session does about the time limit and about failures, with drivers that are made up: nothing is built for
    # it and no framework is needed. A smoke session never gets to these parts of run.py
    add_test(NAME frameworks_session
             COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/../test_run.py)
  endif ()
endif ()
