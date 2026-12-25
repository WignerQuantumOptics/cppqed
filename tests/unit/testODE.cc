// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The tolerances of the ODE engine: epsRel is the relative and epsAbs the absolute one (#31).
// Its edge cases: a first step backward, a state that is not finite, and steppers that are refused (#49).
// Long and very short intervals in turn (#103).
#include "ODE.h"

#include "pcg_random.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <complex>
#include <limits>
#include <random>
#include <vector>

using namespace cppqedutils;

namespace {

using State=std::vector<std::complex<double>>;

/// A state of one element. Not inlined: where the size is known at compile time, GCC 13 warns about the copies
/// that Boost.Odeint makes of such a vector (-Warray-bounds, a false positive)
[[gnu::noinline]] State state(double y0) {return State(1,y0);}

/// Integrates dy/dt = −y from y(0) = y0 up to t = 5, and returns the relative error of y(5) with the number of steps
auto decay(double y0, double epsRel, double epsAbs)
{
  ODE_EngineBoost<State> oe{0.1,epsRel,epsAbs};
  State y{state(y0)};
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


TEST_CASE("ODE engine: the first step may go backward — #49", "[ode]")
{
  // the trial step used to be set to minus the size of the last step, which is zero before any step: the time never moved
  ODE_EngineBoost<State> oe{0.1,1e-9,1e-12};
  State y{state(1.)};
  double t=0;
  size_t nSteps=0;
  for (; t>-1. && nSteps<1000; ++nSteps) step(oe,-1.-t,[] (const State& y, State& dydt, double) {dydt[0]=-y[0];},t,y);

  CHECK(t==-1.);
  CHECK(std::abs(y[0]-std::exp(1.))<1e-7);

  // and it turns around again
  for (nSteps=0; t<0. && nSteps<1000; ++nSteps) step(oe,-t,[] (const State& y, State& dydt, double) {dydt[0]=-y[0];},t,y);
  CHECK(t==0.);
  CHECK(std::abs(y[0]-1.)<1e-7);
}


TEST_CASE("ODE engine: a state that is not finite stops the integration — #49", "[ode]")
{
  // the error control accepts a step with NaN in it, since no comparison with NaN holds
  ODE_EngineBoost<State> oe{0.1,1e-6,1e-12};
  State y{1.,2.};
  double t=0;
  CHECK_THROWS_AS(step(oe,1.,[] (const State&, State& dydt, double) {dydt[0]=0.; dydt[1]=std::numeric_limits<double>::quiet_NaN();},t,y), std::runtime_error);

  CHECK(ode::isFinite(State{1.,{2.,-3.}}));
  CHECK(!ode::isFinite(State{1.,{2.,std::numeric_limits<double>::infinity()}}));
  CHECK(!ode::isFinite(State{{std::numeric_limits<double>::quiet_NaN(),0.},1.}));
}


TEST_CASE("ODE engine: a driven, damped oscillator followed to 1000 random instants — #103", "[ode]")
{
  // The HarmonicOscillatorRandomTimes test of v2. dy/dt = −zy + e^{iωt} from y(0) = 0: y = (e^{iωt} − e^{−zt})/(z+iω)
  using namespace std::complex_literals;
  const std::complex<double> z{.1,-1.};
  const double omega=.7;
  const auto derivative = [=] (const State& y, State& dydt, double t) {dydt[0]=-z*y[0]+std::exp(1i*omega*t);};
  const auto exact = [=] (double t) {return (std::exp(1i*omega*t)-std::exp(-z*t))/(z+1i*omega);};

  // intervals between 1e-6 and 1, uniform in their logarithm
  pcg64 randomEngine{1001};
  std::uniform_real_distribution<double> exponent{-6.,0.};

  ODE_EngineBoost<State> oe{.1,1e-9,1e-12};
  State y{state(0.)};
  double t=0, deviation=0;
  size_t missed=0;
  for (size_t i=0; i<1000; ++i) {
    const double instant=t+std::pow(10.,exponent(randomEngine));
    while (t<instant) step(oe,instant-t,derivative,t,y);
    missed+=(t!=instant);
    deviation=std::max(deviation,std::abs(y[0]-exact(t)));
  }
  CAPTURE(t);
  CHECK(missed==0);
  CHECK(deviation<1e-7);

  // An interval much shorter than the trial step takes one step, and leaves the trial step as it was. So the intervals
  // cost about one step each on top of what the same stretch takes in one go; with the trial step cut down to each
  // short interval, growing back would take several steps every time.
  ODE_EngineBoost<State> inOneGo{.1,1e-9,1e-12};
  State yRef{state(0.)};
  double tRef=0;
  while (tRef<t) step(inOneGo,t-tRef,derivative,tRef,yRef);

  const auto nSteps=logOutro(oe)["nSteps"].as_int64(), nStepsInOneGo=logOutro(inOneGo)["nSteps"].as_int64();
  CAPTURE(nSteps,nStepsInOneGo);
  CHECK(nSteps<1000+nStepsInOneGo+100);
  CHECK(std::abs(y[0]-yRef[0])<1e-7);
}


// Steppers that keep the last derivative of a step for the next one (“first same as last”) are refused at compile time (#49)
namespace {
namespace bno=boost::numeric::odeint;
template <typename ErrorStepper> concept engine_exists = requires { typename ode::Base<bno::controlled_runge_kutta<ErrorStepper>>; };
static_assert(engine_exists<bno::runge_kutta_cash_karp54<State>>);
static_assert(engine_exists<bno::runge_kutta_fehlberg78<State>>);
static_assert(!engine_exists<bno::runge_kutta_dopri5<State>>);
}
