// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "ExpectationValues.h"
#include "Liouvillian.h"

#include "SliceIterator.h"


#include <memory>


using namespace quantumdynamics;


namespace quantumdynamics::broadcaster_ns {

/// What a lifted descriptor keeps of the leaf it is made from: a copy of its own (#37)
/**
 * With a reference to the leaf, broadcasting a temporary, or returning a composite from the function that builds it,
 * left the lifted descriptor dangling. An rvalue is moved in, an lvalue is copied; owners such as MultiDiagonal are
 * move-only, and are copied with `copy()`. The copy is shared among the copies of the lifted descriptor, which
 * therefore stays copyable whatever the leaf is.
 */
template <typename S>
auto own(S&& s)
{
  using T=std::decay_t<S>;
  if constexpr (std::is_lvalue_reference_v<S> && !std::copy_constructible<T>) return std::make_shared<const T>(copy(s));
  else return std::make_shared<const T>(FWD(s));
}

} // quantumdynamics::broadcaster_ns


/// Lifts the descriptors of a subsystem (Hamiltonian, exact propagator, Lindblads, expectation values) to the full rank
/**
 * The subsystem lives on the axes `ra` of a system of rank `RANK`. A lifted descriptor applies the subsystem’s one to
 * every slice of the state along the other axes.
 *
 * The offsets of the slices are taken from the state the lifted descriptor is called with (#36). For a whole state
 * of the given extents they are calculated once, here. A state that is itself a slice of a larger one, as when a
 * composite is nested in another one and its Broadcasters meet the slices of the outer one, has other strides, and
 * gets its own offsets (cppqedutils::SliceOffsets).
 *
 * A lifted descriptor holds its own copy of what it is made from (#37), so it may outlive both the leaf and the
 * Broadcaster.
 *
 * The axes are checked where the type is named (#104): at least one, fewer than the rank, since otherwise there is
 * nothing to broadcast over, each below the rank, and none twice.
 */
template <size_t RANK, size_t ... ra>
requires ( sizeof...(ra) > 0 && sizeof...(ra) < RANK && slice_iterator::consistent<cppqedutils::retainedAxes<ra...>,RANK> )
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

      .jump{ [o=offsets,jump=l.jump] (double t, StateVectorView<RANK> psi) {
        for (auto&& psiElem : sliceRange<retainedAxes>(psi,o(psi))) applyJump(jump,t,psiElem);
      } } ,

      // the slices have the rank of the subsystem (#35)
      .rate{ [rate=l.rate] (double t, StateVectorConstView<RANK> psi) {
        return partialTrace<retainedAxes,RANK>(LDO<StateVector,RANK>{psi},
                                               [&] (StateVectorConstView<RRANK> psiElem) {return calculateRate(rate,t,psiElem); },
                                               std::plus{} );
      } } ,

      // row offsets fastest, as in storage (#90)
      .superoperator{ [o=MatrixOffsets{},superoperator=l.superoperator] (double t, DensityOperatorConstView<RANK> rho, DensityOperatorView<RANK> drhodt) {
        const auto& matrixOffsets{o(rho)};
        for ( auto&& [rho,drhodt] : std::views::zip( sliceRange<extendedAxes<retainedAxes,RANK>>(rho,matrixOffsets),
                                                     sliceRange<extendedAxes<retainedAxes,RANK>>(drhodt,matrixOffsets) ) )
          applySuperoperator<RRANK>(superoperator,t,rho,drhodt) ;
      } }

    };
  }


  Liouvillian<RANK> operator()(const Liouvillian<RRANK>& l)
  {
    Liouvillian<RANK> result( size(l) );
    std::ranges::transform( l, result.begin(), [this] (const Lindblad<RRANK>& v) {return (*this)(v);} );
    return result;
  }


  /// A Hamiltonian, an exact propagator or a set of expectation values of the subsystem: moved in if an rvalue, copied otherwise (#37)
  /**
   * A lifted propagator applies the subsystem’s one to every slice, with the same times, so the subsystem’s factors
   * are calculated once for the whole state. One that is known to do nothing (the Schrödinger picture) is not applied.
   */
  template<typename S> requires ( hamiltonian<std::decay_t<S>,RRANK> || exact_propagator<std::decay_t<S>,RRANK> || expectation_values<std::decay_t<S>,RRANK> )
  auto operator() (S&& s)
  {
    if constexpr (hamiltonian<std::decay_t<S>,RRANK>)
      return [o=offsets,s=broadcaster_ns::own(FWD(s))] ( double t, StateVectorConstView<RANK> psi, StateVectorView<RANK> dpsidt, double t0 ) {
        const auto& sliceOffsets{o(psi)};
        for ( auto&& [psi,dpsidt] : std::views::zip( sliceRange<retainedAxes>(psi,sliceOffsets), sliceRange<retainedAxes>(dpsidt,sliceOffsets) ) )
          applyHamiltonian(*s,t,psi,dpsidt,t0);
      };
    else if constexpr (exact_propagator<std::decay_t<S>,RRANK>)
      return [o=offsets,s=broadcaster_ns::own(FWD(s))] ( double t, StateVectorView<RANK> psi, double t0 ) {
        if (exact_propagator_ns::isTrivial(*s)) return;
        for ( auto&& psiElem : sliceRange<retainedAxes>(psi,o(psi)) ) applyPropagator(*s,t,psiElem,t0);
      };
    else
      return [s=broadcaster_ns::own(FWD(s))] ( double t, lazy_density_operator<RANK> auto matrix) {
        return partialTrace<retainedAxes,RANK>( matrix,
                                                [&] (auto psiElem) {return calculateExpectationValues<RRANK>(*s,t,psiElem); },
                                                plusTDP{} );
      };
  }

};

