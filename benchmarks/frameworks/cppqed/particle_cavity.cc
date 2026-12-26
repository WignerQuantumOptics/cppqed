// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// Framework benchmark (#80): a particle that moves along the axis of a driven, lossy cavity, as in
// examples/particle_cavity_qjmc.cc: the dispersive coupling U0 a†a |f(x)|², and the scattering from a pump across
// the axis. The system of the benchmark with a quadratic spectrum: the kinetic energy.
// axis 0 = mode, axis 1 = particle
//
// Streams: norm; photon number, photon number square, ladder operator; momentum, momentum square, exp(2iKx)

#include "Benchmark.h"

#include "Composite.h"
#include "Mode.h"
#include "ParticleCavity.h"

using namespace cppqedutils;
using namespace quantumdata;
using namespace quantumdynamics;


int main(int argc, const char* argv[])
{
  auto op = optionParser();

  benchmark::TrajectoryPars pt{op};
  benchmark::Pars pb{op};
  mode::Pars pm{op, "m"};
  particle::Pars pp{op, "p"};
  particlecavity::Pars pc{op};

  parse(op, argc, argv);

  benchmark::requireSchrödingerPicture(pb,{pm.picture,pp.picture});

  StateVector<2> psi{ mode::init(pm) % particle::init(pp) };

  Broadcaster<2,0> bM{psi.extents};  // mode on axis 0
  Broadcaster<2,1> bP{psi.extents};  // particle on axis 1

  // each Hamiltonian comes with the exact propagator in whose picture it is (--picturem, --picturep):
  // for the particle, the propagator has the kinetic energy
  auto [cutoff, haM, liM, evM, exM, descrM] = mode::make(pm);
  auto [dim, haP, liP, evP, exP, descrP] = particle::make(pp);

  const auto f = particle::modeFunction(pc.modeCav, pc.kCav);  // of the mode, along the axis

  // the couplings are in the picture of both subsystems
  auto ha = hana::make_tuple(
    bM(haM),
    bP(haP),
    particlecavity::dispersive(cutoff, dim, pc.uNot, f, exM, exP),
    particlecavity::scattering(cutoff, dim, pc.etaeff, conj(f), exM, exP)  // from a pump across the axis
  );

  auto ex = hana::make_tuple( bM(exM), bP(exP) );

  auto li = bM(liM);  // the particle has no jumps

  auto ev = hana::make_tuple( bM(benchmark::normEV), bM(evM), bP(benchmark::particleEV) );

  auto descr = json::object{
    {"system",   "particle moving along a cavity"},
    {"mode",     descrM},
    {"particle", descrP},
    {"coupling", pc.jsonize()}
  };

  benchmark::evolve<2>( pb, ha, li, ev, ex, descr, std::move(psi), pt );
}
