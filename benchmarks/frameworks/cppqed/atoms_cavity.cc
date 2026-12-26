// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// Framework benchmark (#80): several three-level atoms in one cavity, each coupled to the mode on two of its
// transitions. The number of atoms is the number of subsystems, so it is a compile-time parameter (-DATOMS=M): an
// executable for each. This is the system of the benchmark whose dimension grows with the number of subsystems.
// axes 0 … M−1 = atoms, axis M = mode
//
// The atoms are alike, but for a shift of the levels that grows from atom to atom (--stagger): level k of atom i is
// detuned by i·stagger·k more, so that the atoms are not interchangeable.
//
// Streams: norm; for each atom population0, population1, population2; photon number, photon number square, ladder operator

#include "Benchmark.h"

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "MultiLevel.h"

#include <array>
#include <utility>

using namespace cppqedutils;
using namespace quantumdata;
using namespace quantumdynamics;

#ifndef ATOMS
#error "The number of atoms is a compile-time parameter: -DATOMS=M"
#endif

constexpr size_t M=ATOMS, RANK=M+1, LEVELS=3;


/// The coupling of atom I to the mode, lifted over the axis of the atom and the last one
/** With a single atom the coupling has the rank of the system already, and there is nothing to lift it over. */
template <size_t I>
auto lifted(Extents<RANK> extents, auto&& coupling)
{
  if constexpr (RANK==2) return FWD(coupling);
  else return Broadcaster<RANK,I,M>{extents}(FWD(coupling));
}


template <size_t... I>
void evolveSystem(std::index_sequence<I...>, const benchmark::Pars& pb, const multilevel::Pars<LEVELS>& pa, const mode::Pars& pm,
                  const multilevel::Transitions<dcomp>& gs, double stagger, const benchmark::TrajectoryPars& pt)
{
  // ─── Subsystems ───────────────────────────────────────────────────────
  // each Hamiltonian comes with the exact propagator in whose picture it is (--picturea, --picturem)

  const auto deltas = [&] (size_t i) {
    multilevel::PerLevel<double,LEVELS> res{pa.deltas};
    for (size_t k=0; k<LEVELS; ++k) res[k]+=double(i)*stagger*double(k);
    return res;
  };

  // for each atom (levels, Hamiltonian, Liouvillian, expectation values, exact propagator, description)
  std::array atoms{ multilevel::make<LEVELS>(deltas(I),pa.etas,pa.gammas,pa.gamma_parallel,pa.jsonize(),parsePicture(pa.picture))... };

  auto [cutoff, haM, liM, evM, exM, descrM] = mode::make(pm);

  // ─── Initial state ────────────────────────────────────────────────────

  StateVector<RANK> psi{ ( ((void)I, multilevel::init(pa)) % ... % mode::init(pm) ) };

  const auto extents{psi.extents};

  // ─── Compose ──────────────────────────────────────────────────────────
  // an atom alone is lifted over its axis, its coupling to the mode over its axis and the last one

  auto ha = hana::make_tuple(
    Broadcaster<RANK,I>{extents}(std::get<1>(atoms[I]))...,
    Broadcaster<RANK,M>{extents}(haM),
    lifted<I>(extents,jaynescummings::hamiltonian(LEVELS,cutoff,gs,std::get<4>(atoms[I]),exM))...
  );

  auto ex = hana::make_tuple( Broadcaster<RANK,I>{extents}(std::get<4>(atoms[I]))..., Broadcaster<RANK,M>{extents}(exM) );

  Liouvillian<RANK> li;
  const auto append = [&] (Liouvillian<RANK> lifted) {for (auto& l : lifted) li.push_back(std::move(l));};
  ( append(Broadcaster<RANK,I>{extents}(std::get<2>(atoms[I]))), ... );
  append(Broadcaster<RANK,M>{extents}(liM));

  auto ev = hana::make_tuple(
    Broadcaster<RANK,0>{extents}(benchmark::normEV),
    Broadcaster<RANK,I>{extents}(multilevel::expectationValues<LEVELS>)...,
    Broadcaster<RANK,M>{extents}(evM)
  );

  auto descr = json::object{
    {"system",  "three-level atoms in a cavity"},
    {"atoms",   M},
    {"atom",    pa.jsonize()},
    {"stagger", stagger},
    {"mode",    descrM},
    {"gs",      json::value_from(gs)}
  };

  benchmark::evolve<RANK>( pb, ha, li, ev, ex, descr, std::move(psi), pt );
}


int main(int argc, const char* argv[])
{
  auto op = optionParser();

  benchmark::TrajectoryPars pt{op};
  benchmark::Pars pb{op};
  multilevel::Pars<LEVELS> pa{op, "a"};
  mode::Pars pm{op, "m"};
  multilevel::Transitions<dcomp> gs;
  double stagger;
  add(op,
      parameters::_("gs", "couplings of each atom to the mode: (i,j,g),... for H = i(g*|i><j|a^dagger - h.c.), or none", multilevel::Transitions<dcomp>{}, gs),
      parameters::_("stagger", "level k of atom i is detuned by i*stagger*k more", 0., stagger));

  parse(op, argc, argv);

  benchmark::requireSchrödingerPicture(pb,{pa.picture,pm.picture});

  evolveSystem(std::make_index_sequence<M>{}, pb, pa, pm, gs, stagger, pt);
}
