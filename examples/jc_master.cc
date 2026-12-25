// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// The Jaynes-Cummings system of jc_qjmc.cc with the master equation instead of a quantum-jump trajectory:
// the same subsystems, Hamiltonian, Liouvillian and expectation values, and a density operator as the state.
// axis 0 = qubit, axis 1 = mode. The density operator has the square of the dimension of the state vector as its size.

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "Qbit.h"

#include "Master.h"

#include "Pars.h"

using namespace cppqedutils;
using namespace quantumdata;
using namespace quantumtrajectory;
using namespace quantumdynamics;


int main(int argc, const char* argv[])
{
  // ─── Parameter registration ───────────────────────────────────────────

  auto op = optionParser();

  cppqedutils::trajectory::Pars<master::Pars> pt{op};
  // For the master equation the default picture is the unitary part of the interaction picture: the propagator takes
  // the detunings, and the decay stays in the ODE. With the decay in the propagator as well, a density operator that
  // is stationary becomes one that grows exponentially within a step, which costs more steps than it saves.
  qbit::Pars pq{op, "q", "UIP"};
  mode::Pars pm{op, "m", "UIP"};
  double g;
  add(op, parameters::_("g", "Jaynes-Cummings coupling strength", 1., g));

  parse(op, argc, argv);

  // ─── Initial state ────────────────────────────────────────────────────
  // a pure one, ρ = |ψ⟩⟨ψ| with psi_ij = psiQ_i * psiM_j

  StateVector<2> psi{ qbit::init(pq) % mode::init(pm) };

  // ─── Broadcasters ─────────────────────────────────────────────────────

  Broadcaster<2,0> bQ{psi.extents};  // qubit on axis 0
  Broadcaster<2,1> bM{psi.extents};  // mode on axis 1

  // ─── Unpack subsystem descriptors ─────────────────────────────────────

  // each Hamiltonian comes with the exact propagator in whose picture it is (--pictureq, --picturem)

  auto [cutoffQ, haQ, liQ, evQ, exQ, descrQ] = qbit::make(pq);
  auto [cutoffM, haM, liM, evM, exM, descrM] = mode::make(pm);

  // ─── Compose ──────────────────────────────────────────────────────────

  auto ha = hana::make_tuple(
    bQ(haQ),
    bM(haM),
    jaynescummings::hamiltonian<0,1>(pm.cutoff, g, exQ, exM)  // the coupling is in the picture of both
  );

  auto ex = hana::make_tuple( bQ(exQ), bM(exM) );

  auto li = bQ(liQ);
  for (auto& l : bM(liM)) li.push_back(std::move(l));

  auto ev = hana::make_tuple( bQ(evQ), bM(evM) );

  auto descr = json::object{
    {"system", "Jaynes-Cummings"},
    {"qubit",  descrQ},
    {"mode",   descrM},
    {"g",      g}
  };

  // ─── Run ──────────────────────────────────────────────────────────────

  quantumtrajectory::run<ODE_EngineBoost>( ha, li, ev, ex, descr, DensityOperator<2>{psi}, pt, trajectory::observerNoOp );

}
