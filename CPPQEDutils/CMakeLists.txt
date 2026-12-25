# Copyright András Vukics 2020–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)

message(STATUS "Configuring CPPQEDutils")

# ### Library detection
# Of Boost.Iostreams only headers are used (CommentingStream.h), so its compiled library is not asked for (#106)
find_package(Boost ${BOOST_MINIMAL} REQUIRED COMPONENTS json serialization)

# Eigen ≥ 3.4, checked after find_package rather than requested in it: Eigen's package version file accepts only its
# own major version, so a request for 3.4 rejects Eigen 5 (#92). cppqed-multidiagonal asks for no version either.
find_package(Eigen3 REQUIRED NO_MODULE)
if (Eigen3_VERSION VERSION_LESS 3.4)
  message(FATAL_ERROR "Eigen >= 3.4 needed, found ${Eigen3_VERSION}")
endif ()
message(STATUS "Eigen ${Eigen3_VERSION}")

# ### Source dependencies, pinned to full commit SHAs
#
# Offline builds (cluster compute nodes): -DFETCHCONTENT_FULLY_DISCONNECTED=ON together with
# -DFETCHCONTENT_SOURCE_DIR_<NAME>=<local copy> for each of the names below (upper case).
# Co-development against a sibling library checkout:
# -DFETCHCONTENT_SOURCE_DIR_CPPQED-MULTIDIAGONAL=../cppqed-multidiagonal
include(FetchContent)

# An installed 0.6.x is used when present: since 0.5, the installed package accepts only requests for its own minor
# version while 0.x (library #9), so a pin to a new minor version bumps FIND_PACKAGE_ARGS too.
FetchContent_Declare(cppqed-multidiagonal
  GIT_REPOSITORY    https://github.com/WignerQuantumOptics/cppqed-multidiagonal.git
  GIT_TAG           266ad64194ecca65c997049e0308452ae938b581 # v0.6.0, 2026-11-10
  FIND_PACKAGE_ARGS 0.6)

# header-only; popl's own CMakeLists (examples, tests) is skipped by pointing SOURCE_SUBDIR at include/
FetchContent_Declare(popl
  GIT_REPOSITORY https://github.com/badaix/popl.git
  GIT_TAG        bda5f43099d67419089a44c9e54474e4998a9a26  # master, 2021-08-02
  SOURCE_SUBDIR  include)
FetchContent_Declare(pcg-cpp
  GIT_REPOSITORY https://github.com/imneme/pcg-cpp.git
  GIT_TAG        428802d1a5634f96bcd0705fab379ff0113bcf13) # master, 2022-04-08
FetchContent_Declare(xoshiro-cpp
  GIT_REPOSITORY https://github.com/Reputeless/Xoshiro-cpp.git
  GIT_TAG        19bcbb2ce0ed158233187f524fd0964c105a65b3) # master, 2021-08-05

FetchContent_MakeAvailable(cppqed-multidiagonal popl pcg-cpp xoshiro-cpp)

add_library(ThirdParty INTERFACE)
target_include_directories(ThirdParty INTERFACE ${xoshiro-cpp_SOURCE_DIR} ${pcg-cpp_SOURCE_DIR}/include ${popl_SOURCE_DIR}/include)

add_library(CPPQEDutils SHARED
            $<TARGET_OBJECTS:cppqedGitSHA1>
            Pars.cc Subnormals.cc Trajectory.cc UncaughtException.cc Version.cc
            )

add_library(CPPQED::CPPQEDutils ALIAS CPPQEDutils)

# The startup check of the instruction set (#93), compiled for the x86-64 baseline so that it runs on any x86-64 processor.
# It lives here because every other library of the framework depends on this one, so it runs before their code.
if (CPPQED_ARCH MATCHES "^x86-64-v[234]$")
  target_sources(CPPQEDutils PRIVATE InstructionSetCheck.cc)
  set_source_files_properties(InstructionSetCheck.cc PROPERTIES
                              COMPILE_OPTIONS -march=x86-64 COMPILE_DEFINITIONS "CPPQED_ARCH=\"${CPPQED_ARCH}\"")
endif ()

target_link_libraries(CPPQEDutils PUBLIC ThirdParty cppqed::multidiagonal Boost::json Boost::serialization Eigen3::Eigen)

install(TARGETS CPPQEDutils DESTINATION lib)