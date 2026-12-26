# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)

message(STATUS "Configuring tests")

# Unit tests (Catch2 v3, as the library). An installed Catch2 3 is used when present.
include(FetchContent)
FetchContent_Declare(Catch2
  GIT_REPOSITORY    https://github.com/catchorg/Catch2.git
  GIT_TAG           fa43b77429ba76c462b1898d6cd2f2d7a9416b14 # v3.7.1
  FIND_PACKAGE_ARGS 3)
FetchContent_MakeAvailable(Catch2)

# testHeaders.cc goes in twice, as two translation units, to catch ODR violations in the headers (#51)
add_library(cppqedTestsHeadersCopy OBJECT unit/testHeaders.cc)
target_compile_definitions(cppqedTestsHeadersCopy PRIVATE ODR_COPY="2")
target_link_libraries(cppqedTestsHeadersCopy PRIVATE CPPQED::CPPQEDelements Catch2::Catch2)

add_executable(cppqedTests unit/testOperators.cc unit/testSlicing.cc unit/testComposite.cc unit/testDissipation.cc unit/testODE.cc unit/testPars.cc unit/testTrajectory.cc
                           unit/testRandom.cc unit/testCompileTime.cc unit/testInteractionPicture.cc unit/testSubnormals.cc unit/testMultiLevel.cc unit/testParticle.cc unit/testEnsemble.cc
                           physics/testPhysics.cc physics/testComposites.cc physics/testMaster.cc physics/testLambdaAtom.cc physics/testParticleMotion.cc physics/testParticleCavity.cc
                           unit/testHeaders.cc
                           $<TARGET_OBJECTS:cppqedTestsHeadersCopy>)
target_link_libraries(cppqedTests PRIVATE CPPQED::CPPQEDelements Catch2::Catch2WithMain)

if(catch2_SOURCE_DIR)
  list(APPEND CMAKE_MODULE_PATH ${catch2_SOURCE_DIR}/extras)
else()
  list(APPEND CMAKE_MODULE_PATH ${Catch2_DIR})
endif()
include(Catch)
catch_discover_tests(cppqedTests)

# Subnormal numbers are flushed to zero in an executable, and its intro says so (#105)
add_test(NAME mode_qjmc_subnormals COMMAND mode_qjmc --T 0)
set_tests_properties(mode_qjmc_subnormals PROPERTIES PASS_REGULAR_EXPRESSION "# Subnormal numbers are flushed to zero")

# Regression: jc_qjmc against the output of the code before the switch to cppqed-multidiagonal.
# Regenerate (only for an intended change of results): compareTrajectory.py <jc_qjmc> jc_qjmc.ref --regenerate
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME jc_qjmc_regression
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/compareTrajectory.py
                   $<TARGET_FILE:jc_qjmc> ${CMAKE_CURRENT_SOURCE_DIR}/regression/jc_qjmc.ref)
  # Continuation from the state file: a killed job resubmitted, and the cases in which a run must refuse to continue (#43, #48)
  add_test(NAME jc_qjmc_continuation
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/continuation.py $<TARGET_FILE:jc_qjmc>)
  # An unknown option or a stray argument stops the run (#44)
  add_test(NAME jc_qjmc_unknown_options
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/unknownOptions.py $<TARGET_FILE:jc_qjmc>)
  # The streaming mode that --dc, --Dt and --NDt select (#45), and the digits of --streamSwitch (#46)
  add_test(NAME jc_qjmc_run_control
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/runControl.py $<TARGET_FILE:jc_qjmc>)
  # The master equation continues from its state file as a trajectory does, bit for bit (#26)
  add_test(NAME jc_master_continuation
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/continuation.py $<TARGET_FILE:jc_master> --cutoffm 8)
  # An ensemble of trajectories in one process is the average of its trajectories run one by one, as a job array would
  # run them, with the streams of random numbers that go with --prngStream and --nTraj (#59)
  add_test(NAME jc_qjmc_ensemble
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/ensemble.py $<TARGET_FILE:jc_qjmc>)
  # … and continues from its state file, which has every trajectory, bit for bit
  add_test(NAME jc_qjmc_ensemble_continuation
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/continuation.py $<TARGET_FILE:jc_qjmc> --nTraj 4)
  # A run stops by itself when what it streams doesn't change any more, if asked to (#60)
  add_test(NAME jc_master_autostop
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/autostop.py $<TARGET_FILE:jc_master>)
  # The picture must not show in the results: the executables in the interaction picture, its unitary part, the
  # Schrödinger picture, and mixed (#57, #98, #30)
  add_test(NAME jc_qjmc_pictures
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/pictures.py $<TARGET_FILE:jc_qjmc>)
  add_test(NAME jc_master_pictures
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/pictures.py $<TARGET_FILE:jc_master> --cutoffm 8 --etam 1)
  # The same for a three-level atom in a cavity, whose driven, decaying and coupled transitions are lists on the command line (#101).
  # Seven jumps of four kinds; their instants are searched for to --normTol, which has to be as tight as the comparison
  add_test(NAME lambda_qjmc_pictures
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/pictures.py $<TARGET_FILE:lambda_qjmc>
                   --system "--deltasa 0,0.5,-2 --etasa (0,2,3) --gammasa (0,2,1),(1,2,.8),(0,1,.3) --gs (1,2,1.5),(0,1,(0,.4)) --etam 1.5 --kappam 1 --deltam -5 --cutoffm 12 --dc 0 --Dt 0.25 --T 4 --epsRel 1e-10 --epsAbs 1e-13 --normTol 1e-10 --precision 12"
                   a:atom m:mode)
  # ... and for a particle moving along a cavity, in a classical field that it scatters into the mode (#63)
  add_test(NAME particle_cavity_qjmc_pictures
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/pictures.py $<TARGET_FILE:particle_cavity_qjmc>
                   --system "--etam 1.5 --kappam 1 --deltam -2 --cutoffm 8 --Unot -2 --modeCav cos --omrecp 0.5 --finp 4 --x0p 0.3 --sigp 0.5 --vClassp -3 --dc 0 --Dt 0.25 --T 4 --epsRel 1e-10 --epsAbs 1e-13 --normTol 1e-10 --precision 12"
                   m:mode p:particle)
  # ... and for the ion in a trap and a cavity, three subsystems, at small cutoffs (#99)
  add_test(NAME ca40_cavity_qjmc_pictures
           COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/regression/pictures.py $<TARGET_FILE:ca40_cavity_qjmc>
                   --system "--phononCutoff 4 --cavityCutoff 3 --dc 0 --Dt 0.02 --T 0.4 --epsRel 1e-10 --epsAbs 1e-13 --normTol 1e-10 --precision 12"
                   I:ion P:phonon C:cavity)
else()
  message(WARNING "Python 3 not found: regression tests disabled")
endif()
