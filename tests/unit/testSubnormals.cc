// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// Subnormal numbers are flushed to zero in an executable that links the framework, as this one does (#105).
#include "Subnormals.h"

#include <catch2/catch_test_macros.hpp>

#include <limits>
#include <thread>

using namespace cppqedutils;

namespace {

/// The number of halvings that take 1 to zero: 1023 when subnormal results are flushed (the smallest normal number is 2^-1022),
/// 1075 when they are kept (the smallest subnormal one is 2^-1074)
int halvingsToZero()
{
  volatile double x=1., half=.5;
  int n=0;
  while (x!=0. && n<2000) {x=x*half; ++n;}
  return n;
}

/// The smallest subnormal number, 2^-1074, multiplied up into the normal range: 1 when subnormal operands are kept, 0 when flushed
double scaledUp()
{
  volatile double x=std::numeric_limits<double>::denorm_min(), large=0x1p1000;
  return x*large*0x1p74;
}

} // anonymous


TEST_CASE("Subnormal numbers are flushed to zero from the start, in every thread, and can be kept on request — #105", "[utils][subnormals]")
{
#if !defined(__x86_64__) && !defined(__aarch64__)
  SKIP("Flushing subnormal numbers to zero is implemented for x86-64 and AArch64 only");
#endif

  // as the framework left it before main: nothing in this executable has asked for it
  CHECK(subnormalsAreFlushed());
  CHECK(halvingsToZero()==1023);
  CHECK(scaledUp()==0.);

  // a thread inherits the setting from the one that starts it: trajectories that run in parallel rely on this
  bool inThread=false;
  std::thread{[&] {inThread=subnormalsAreFlushed();}}.join();
  CHECK(inThread);

  // switched off, the arithmetic is that of IEEE 754, and the query tells
  flushSubnormals(false);
  CHECK_FALSE(subnormalsAreFlushed());
  CHECK(halvingsToZero()==1075);
  CHECK(scaledUp()==1.);

  inThread=true;
  std::thread{[&] {inThread=subnormalsAreFlushed();}}.join();
  CHECK_FALSE(inThread);

  // and back, for the tests that follow
  flushSubnormals();
  CHECK(subnormalsAreFlushed());
  CHECK(halvingsToZero()==1023);
}
