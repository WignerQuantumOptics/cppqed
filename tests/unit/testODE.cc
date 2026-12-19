// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The tolerances of the ODE engine: epsRel is the relative and epsAbs the absolute one (#31).
#include "ODE.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <complex>
#include <vector>

using namespace cppqedutils;

namespace {

using State=std::vector<std::complex<double>>;

/// Integrates dy/dt = −y from y(0) = y0 up to t = 5, and returns the relative error of y(5) with the number of steps
auto decay(double y0, double epsRel, double epsAbs)
{
  ODE_EngineBoost<State> oe{0.1,epsRel,epsAbs};
  State y{y0};
  double t=0;
  while (t<5.) step(oe,5.-t,[] (const State& y, State& dydt, double) {dydt[0]=-y[0];},t,y);
  return std::pair{std::abs(y[0]/(y0*std::exp(-5.))-1.),logOutro(oe)["nSteps"].as_int64()};
}

} // anonymous


TEST_CASE("ODE engine: a small solution is followed to the relative tolerance — #31", "[ode]")
{
  // From 1e-3 down to 7e-6 the solution stays far above the absolute tolerance, 1e-12, so the relative one, 1e-6, decides.
  // With the two swapped, the absolute tolerance was 1e-6, a tenth of the final value.
  const auto [error,nSteps]=decay(1e-3,1e-6,1e-12);
  CAPTURE(nSteps);
  CHECK(error<1e-5);
}


TEST_CASE("ODE engine: each tolerance acts as its own — #31", "[ode]")
{
  const double small=std::ldexp(1.,-27); // 7.5e-9; a power of two, so that scaling the solution by it is exact

  // the relative tolerance alone: the equation is linear, so the steps don’t depend on the scale of the solution …
  CHECK(decay(1.,1e-6,0.).second==decay(small,1e-6,0.).second);
  // … while under the absolute tolerance alone, a small solution is followed loosely
  CHECK(decay(small,0.,1e-9).second<decay(1.,0.,1e-9).second);
}
