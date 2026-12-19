// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// An exception that nothing catches ends the executable with its message and exit code 1 (#102).
/// By default it would end in abort(): the message wrapped in “terminate called after throwing an instance of …”,
/// exit code 134 and, where core dumps are enabled, a core file from every task of a job array.
/// A run refuses to start by throwing (no state to continue from, contradictory options, an initial state without norm),
/// and the set-up of a system throws as well. A terminate handler is the one place all of this goes through,
/// in every executable that links the framework, without anything in its `main`.
#include <cstdlib>
#include <exception>
#include <iostream>

namespace {

[[noreturn]] void reportAndExit() noexcept
{
  if (const auto e=std::current_exception()) {
    try {std::rethrow_exception(e);}
    catch (const std::exception& ex) {std::cerr<<ex.what()<<std::endl;}
    catch (...) {std::cerr<<"An exception that is not derived from std::exception"<<std::endl;}
    std::cout.flush(); // what was streamed to the standard output so far
    std::_Exit(EXIT_FAILURE);
  }
  std::abort(); // terminate() without an exception: something else is wrong, and the default tells more about it
}

[[maybe_unused]] const std::terminate_handler previousHandler=std::set_terminate(reportAndExit);

} // anonymous
