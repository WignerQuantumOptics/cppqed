// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// Framework benchmark (#80): the Jaynes-Cummings system of examples/jc_qjmc.cc, under each kind of evolution.
// axis 0 = qubit, axis 1 = mode
//
// Streams: norm; population0, polarization; photon number, photon number square, ladder operator

#include "Benchmark.h"

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "Qbit.h"

using namespace cppqedutils;
using namespace quantumdata;
using namespace quantumdynamics;


int main(int argc, const char* argv[])
{
  auto op = optionParser();

  benchmark::TrajectoryPars pt{op};
  benchmark::Pars pb{op};
  qbit::Pars pq{op, "q"};
  mode::Pars pm{op, "m"};
  dcomp g;
  add(op, parameters::_("g", "Jaynes-Cummings coupling: H = i(g* sigma a^dagger - h.c.)", dcomp{1.}, g));

  parse(op, argc, argv);

  benchmark::requireSchrödingerPicture(pb,{pq.picture,pm.picture});

  StateVector<2> psi{ qbit::init(pq) % mode::init(pm) };

  Broadcaster<2,0> bQ{psi.extents};  // qubit on axis 0
  Broadcaster<2,1> bM{psi.extents};  // mode on axis 1

  // each Hamiltonian comes with the exact propagator in whose picture it is (--pictureq, --picturem)
  auto [dimQ, haQ, liQ, evQ, exQ, descrQ] = qbit::make(pq);
  auto [cutoff, haM, liM, evM, exM, descrM] = mode::make(pm);

  auto ha = hana::make_tuple(
    bQ(haQ),
    bM(haM),
    jaynescummings::hamiltonian<0,1>(cutoff, g, exQ, exM)  // the coupling is in the picture of both
  );

  auto ex = hana::make_tuple( bQ(exQ), bM(exM) );

  auto li = bQ(liQ);
  for (auto& l : bM(liM)) li.push_back(std::move(l));

  auto ev = hana::make_tuple( bQ(benchmark::normEV), bQ(evQ), bM(evM) );

  auto descr = json::object{
    {"system", "Jaynes-Cummings"},
    {"qubit",  descrQ},
    {"mode",   descrM},
    {"g",      json::value_from(g)}
  };

  benchmark::evolve<2>( pb, ha, li, ev, ex, descr, std::move(psi), pt );
}
