// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// The simplest executable: a single driven, damped mode as a quantum-jump trajectory.
// With one subsystem there is nothing to compose: what mode::make returns goes to the trajectory as it is.

#include "Mode.h"

#include "QuantumJumpMonteCarlo.h"

#include "Pars.h"
#include "pcg_random.hpp"

using namespace cppqedutils;
using namespace quantumtrajectory;


int main(int argc, const char* argv[])
{
  auto op = optionParser();

  trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating, pcg64>> pt{op};
  mode::Pars pm{op};

  parse(op, argc, argv);

  // the Hamiltonian comes with the exact propagator in whose picture it is (--picture)
  auto [cutoff, ha, li, ev, ex, descr] = mode::make(pm);

  quantumtrajectory::run<qjmc::Algorithm::integrating, ODE_EngineBoost>( ha, li, ev, ex, descr, mode::init(pm), pt, trajectory::observerNoOp );
}
