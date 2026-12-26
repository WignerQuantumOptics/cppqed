// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// A three-level atom in a cavity, as a quantum-jump trajectory: the multilevel system, with the transitions that are
// driven, that decay, and that couple to the mode given as lists at run time.
// axis 0 = atom, axis 1 = mode
//
// A Raman transition from level 0 to level 1 through the far-detuned level 2, with a drive on 0–2 and the cavity on
// 1–2, which leaves a photon in the cavity that then leaks out:
//
//   lambda_qjmc --deltasa 0,0,-20 --etasa "(0,2,4)" --gs "(1,2,3)" --gammasa "(0,2,.1),(1,2,.1)" --deltam 0 --kappam 1 --T 20

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "MultiLevel.h"

#include "QuantumJumpMonteCarlo.h"

#include "Pars.h"
#include "pcg_random.hpp"

using namespace cppqedutils;
using namespace quantumdata;
using namespace quantumtrajectory;
using namespace quantumdynamics;


int main(int argc, const char* argv[])
{
  // ─── Parameter registration ───────────────────────────────────────────
  // The number of levels is in the type; which of them are driven, decay, or couple to the mode, is on the command line

  auto op = optionParser();

  cppqedutils::trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating, pcg64>> pt{op};
  multilevel::Pars<3> pa{op, "a"};
  mode::Pars pm{op, "m"};
  multilevel::Transitions<dcomp> gs;
  add(op, parameters::_("gs", "couplings to the mode: (i,j,g),... for H = i(g*|i><j|a^dagger - h.c.), or none", multilevel::Transitions<dcomp>{}, gs));

  parse(op, argc, argv);

  // ─── Initial state ────────────────────────────────────────────────────

  StateVector<2> psi{ multilevel::init(pa) % mode::init(pm) };

  // ─── Broadcasters ─────────────────────────────────────────────────────

  Broadcaster<2,0> bA{psi.extents};  // atom on axis 0
  Broadcaster<2,1> bM{psi.extents};  // mode on axis 1

  // ─── Unpack subsystem descriptors ─────────────────────────────────────

  // each Hamiltonian comes with the exact propagator in whose picture it is (--picturea, --picturem)

  auto [levels, haA, liA, evA, exA, descrA] = multilevel::make(pa);
  auto [cutoff, haM, liM, evM, exM, descrM] = mode::make(pm);

  // ─── Compose ──────────────────────────────────────────────────────────

  auto ha = hana::make_tuple(
    bA(haA),
    bM(haM),
    jaynescummings::hamiltonian(levels, cutoff, gs, exA, exM)  // the coupling is in the picture of both
  );

  auto ex = hana::make_tuple( bA(exA), bM(exM) );

  auto li = bA(liA);
  for (auto& l : bM(liM)) li.push_back(std::move(l));

  auto ev = hana::make_tuple( bA(evA), bM(evM) );

  auto descr = json::object{
    {"system", "three-level atom in a cavity"},
    {"atom",   descrA},
    {"mode",   descrM},
    {"gs",     json::value_from(gs)}
  };

  // ─── Run ──────────────────────────────────────────────────────────────

  quantumtrajectory::run<qjmc::Algorithm::integrating, ODE_EngineBoost>( ha, li, ev, ex, descr, std::move(psi), pt, trajectory::observerNoOp );

}
