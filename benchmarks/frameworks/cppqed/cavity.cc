// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// Framework benchmark (#80): a driven, damped mode, with a Kerr nonlinearity if asked for. The smallest system:
// what mode::make returns goes to the evolution as it is, with the norm as one more streamed value.
//
// Streams: norm, photon number, photon number square, ladder operator

#include "Benchmark.h"

#include "Mode.h"

using namespace cppqedutils;


int main(int argc, const char* argv[])
{
  auto op = optionParser();

  benchmark::TrajectoryPars pt{op};
  benchmark::Pars pb{op};
  mode::Pars pm{op};

  parse(op, argc, argv);

  benchmark::requireSchrödingerPicture(pb,{pm.picture});

  // the Hamiltonian comes with the exact propagator in whose picture it is (--picture)
  auto [cutoff, ha, li, evM, ex, descr] = mode::make(pm);

  auto ev = hana::make_tuple( benchmark::normEV, evM );

  benchmark::evolve<1>( pb, ha, li, ev, ex, descr, mode::init(pm), pt );
}
