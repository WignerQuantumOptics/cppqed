// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// A particle that moves along the axis of a driven, lossy cavity, as a quantum-jump trajectory.
// axis 0 = mode, axis 1 = particle
//
// The photons of the mode are an optical lattice for the particle, and the particle shifts the frequency of the mode
// by where it is: the dispersive coupling U0 a†a |f(x)|², with f the mode function. The particle can scatter into the
// mode as well: a pump across the axis (--etaeff), and a classical field along it (--vClassp), which is a potential for
// the particle on its own.
//
// A wave packet in the lattice of a cavity that holds a few photons:
//
//   particle_cavity_qjmc --etam 4 --kappam 2 --deltam -2 --cutoffm 16 --Unot -10 --modeCav cos --x0p 0.1 --sigp 0.25 --T 3 --Dt 0.05

#include "Composite.h"
#include "Mode.h"
#include "ParticleCavity.h"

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

  auto op = optionParser();

  cppqedutils::trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating, pcg64>> pt{op};
  mode::Pars pm{op, "m"};
  particle::Pars pp{op, "p"};
  particlecavity::Pars pc{op};

  parse(op, argc, argv);

  // ─── Initial state ────────────────────────────────────────────────────

  StateVector<2> psi{ mode::init(pm) % particle::init(pp) };

  // ─── Broadcasters ─────────────────────────────────────────────────────

  Broadcaster<2,0> bM{psi.extents};  // mode on axis 0
  Broadcaster<2,1> bP{psi.extents};  // particle on axis 1

  // ─── Unpack subsystem descriptors ─────────────────────────────────────

  // each Hamiltonian comes with the exact propagator in whose picture it is (--picturem, --picturep):
  // for the particle, the propagator has the kinetic energy

  auto [cutoff, haM, liM, evM, exM, descrM] = mode::make(pm);
  auto [dim, haP, liP, evP, exP, descrP] = particle::make(pp);

  // ─── Compose ──────────────────────────────────────────────────────────

  const auto f = particle::modeFunction(pc.modeCav, pc.kCav);        // of the mode, along the axis
  const auto pump = particle::modeFunction(pp.modePart, pp.kPart);   // of the classical field, if there is one

  // the couplings are in the picture of both subsystems
  auto ha = hana::make_tuple(
    bM(haM),
    bP(haP),
    particlecavity::dispersive(cutoff, dim, pc.uNot, f, exM, exP),
    particlecavity::scattering(cutoff, dim, pc.etaeff, conj(f), exM, exP),  // from a pump across the axis
    particlecavity::scattering(cutoff, dim, pp.vClass ? particlecavity::etaEff(pc.uNot, pp.vClass) : 0., conj(f)*pump, exM, exP)  // from the classical field
  );

  auto ex = hana::make_tuple( bM(exM), bP(exP) );

  auto li = bM(liM);  // the particle has no jumps

  auto ev = hana::make_tuple( bM(evM), bP(evP) );

  auto descr = json::object{
    {"system",   "particle moving along a cavity"},
    {"mode",     descrM},
    {"particle", descrP},
    {"coupling", pc.jsonize()}
  };

  // ─── Run ──────────────────────────────────────────────────────────────

  quantumtrajectory::run<qjmc::Algorithm::integrating, ODE_EngineBoost>( ha, li, ev, ex, descr, std::move(psi), pt, trajectory::observerNoOp );

}
