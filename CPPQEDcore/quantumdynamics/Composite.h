// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "ExpectationValues.h"
#include "Liouvillian.h"

#include "SliceIterator.h"


using namespace quantumdynamics;

/// Lifts the descriptors of a subsystem (Hamiltonian, Lindblads, expectation values) to the full rank
/**
 * The subsystem lives on the axes `ra` of a system of rank `RANK`. A lifted descriptor applies the subsystem’s one to
 * every slice of the state along the other axes.
 *
 * The offsets of the slices are taken from the state the lifted descriptor is called with (#36). For a whole state
 * of the given extents they are calculated once, here. A state that is itself a slice of a larger one, as when a
 * composite is nested in another one and its Broadcasters meet the slices of the outer one, has other strides, and
 * gets its own offsets (cppqedutils::SliceOffsets).
 */
template <size_t RANK, size_t ... ra> requires ( sizeof...(ra) < RANK )
struct Broadcaster
{
  static constexpr std::array retainedAxes{ra...};
  static constexpr size_t RRANK = sizeof...(ra);

  using Offsets = SliceOffsets<retainedAxes,RANK>;
  using MatrixOffsets = SliceOffsets<extendedAxes<retainedAxes,RANK>,2*RANK>; ///< for density operators: row and column indices

  Broadcaster(Extents<RANK> extents) : offsets{extents} {}

  const Offsets offsets;

  Lindblad<RANK> operator()(const Lindblad<RRANK>& l)
  {
    return {

      .label{l.label} ,

      .jump{ [o=offsets,&l] (double t, StateVectorView<RANK> psi) {
        for (auto&& psiElem : sliceRange<retainedAxes>(psi,o(psi))) applyJump(l.jump,t,psiElem);
      } } ,

      // the slices have the rank of the subsystem (#35)
      .rate{ [&l] (double t, StateVectorConstView<RANK> psi) {
        return partialTrace<retainedAxes,RANK>(LDO<StateVector,RANK>{psi},
                                               [&] (StateVectorConstView<RRANK> psiElem) {return calculateRate(l.rate,t,psiElem); },
                                               std::plus{} );
      } } ,

      // row offsets fastest, as in storage (#90)
      .superoperator{ [o=MatrixOffsets{},&l] (double t, DensityOperatorConstView<RANK> rho, DensityOperatorView<RANK> drhodt) {
        const auto& matrixOffsets{o(rho)};
        for ( auto&& [rho,drhodt] : std::views::zip( sliceRange<extendedAxes<retainedAxes,RANK>>(rho,matrixOffsets),
                                                     sliceRange<extendedAxes<retainedAxes,RANK>>(drhodt,matrixOffsets) ) )
          applySuperoperator<RRANK>(l.superoperator,t,rho,drhodt) ;
      } }

    };
  }


  Liouvillian<RANK> operator()(const Liouvillian<RRANK>& l)
  {
    Liouvillian<RANK> result( size(l) );
    std::ranges::transform( l, result.begin(), [this] (const Lindblad<RRANK>& v) {return (*this)(v);} );
    return result;
  }


  // TODO: taking S here as const reference is inconsistent with the definitions of the hamiltonian and expectation_values concepts
  template<typename S>
  auto operator() (const S& s)
  {
    if      constexpr (hamiltonian<S,RRANK>)
      return [o=offsets,&s] ( double t, StateVectorConstView<RANK> psi, StateVectorView<RANK> dpsidt, double t0 ) {
        const auto& sliceOffsets{o(psi)};
        for ( auto&& [psi,dpsidt] : std::views::zip( sliceRange<retainedAxes>(psi,sliceOffsets), sliceRange<retainedAxes>(dpsidt,sliceOffsets) ) )
          applyHamiltonian(s,t,psi,dpsidt,t0);
      };
    else if constexpr (expectation_values<S,RRANK>)
      return [&s] ( double t, lazy_density_operator<RANK> auto matrix) {
        return partialTrace<retainedAxes,RANK>( matrix,
                                                [&] (auto psiElem) {return calculateExpectationValues<RRANK>(s,t,psiElem); },
                                                plusTDP{} );
      };
    else static_assert(always_false<S>::value, "Unsupported type in Broadcaster");
  }

};

