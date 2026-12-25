// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "FrameworkTraits.h"
#include "StateVector.h"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>


namespace quantumdynamics {

using namespace quantumdata;


/// The complex frequencies λ_k of a free evolution that is diagonal in the basis: dψ_k/dt = −λ_k ψ_k
/**
 * For a mode with z = κ(2n_th+1) − iδ these are λ_k = kz. The real part is decay, so the evolution is not necessarily
 * unitary. An empty spectrum means no free evolution.
 */
using Spectrum = std::vector<dcomp>;


namespace exact_propagator_ns {

inline const struct NoOp {/* LogTree label{"noOp"};*/} noOp;

template <typename H, size_t RANK>
concept one_time_dependent_functional = requires (const H& h, double t, StateVectorView<RANK> psi) { h(t,psi); };

template <typename H, size_t RANK>
concept two_time_dependent_functional = requires (const H& h, double t, StateVectorView<RANK> psi, double t0) { h(t,psi,t0); };

template <typename H, size_t RANK>
concept functional = one_time_dependent_functional<H,RANK> || two_time_dependent_functional<H,RANK> || std::same_as<std::decay_t<H>,NoOp> ;

/// A functional, or a Hana sequence of what satisfies this trait: a composite carries the propagators of its subsystems
template <typename H, size_t RANK> constexpr bool recursiveTrait = [] {
  if constexpr (hana_sequence<H>)
    return !!hana::all_of(
      decltype(hana::transform(std::declval<H>(), hana::typeid_)){},
      [] <class T> (T) { return recursiveTrait<typename T::type,RANK>; } );
  else return functional<H,RANK> ;
} ();

} // exact_propagator_ns


/// The exact propagator U of the part of the dynamics that is not left to the ODE engine
/**
 * U is diagonal in the basis: that is what lets the terms left to the ODE keep their diagonals in the interaction
 * picture (InteractionPictureTerm), and Master transform the density operator with it element by element.
 * It is not necessarily unitary.
 */
template <typename H, size_t RANK>
concept exact_propagator = exact_propagator_ns::recursiveTrait<H,RANK>;


/// Replaces ψ by U(t,t0)ψ. Unlike a Hamiltonian, which adds to dψ/dt
/** With t < t0 this is the inverse. */
template <size_t RANK, exact_propagator<RANK> T>
void applyPropagator(const T& ex, double t, StateVectorView<RANK> psi, double t0)
{
  if      constexpr (hana_sequence<T>) hana::for_each( ex, [&] (const auto& e) {applyPropagator<RANK>(e,t,psi,t0);} );
  else if constexpr (exact_propagator_ns::one_time_dependent_functional<T,RANK>) ex(t-t0,psi);
  else if constexpr (exact_propagator_ns::two_time_dependent_functional<T,RANK>) ex(t,psi,t0);
}


/// The exact propagator of a subsystem whose free evolution has the given spectrum: U(τ) = diag(e^{−λ_k τ})
/**
 * The factors are calculated when τ changes, so that a propagator lifted to a composite system, which is applied to
 * all the slices of the state with the same τ, calculates them once. This makes an object of this class unfit for use
 * from several threads at once.
 *
 * The spectrum is public: an interaction between subsystems takes from it the frequencies that its own term acquires
 * in the interaction picture (cf. interactionPicture).
 */
struct UnaryDiagonalPropagator
{
  UnaryDiagonalPropagator() = default; ///< no free evolution: U = 1

  explicit UnaryDiagonalPropagator(Spectrum s) : spectrum(std::move(s)) {}

  Spectrum spectrum;

  void operator()(double tau, StateVectorView<1> psi) const
  {
    if (spectrum.empty() || tau==0.) return;
    if (psi.extents[0]!=spectrum.size())
      throw std::runtime_error("UnaryDiagonalPropagator: a spectrum of "+std::to_string(spectrum.size())+" levels applied to a state of "+std::to_string(psi.extents[0]));
    if (tau!=tau_) {
      factors_.resize(spectrum.size());
      for (size_t k=0; k<spectrum.size(); ++k) factors_[k]=std::exp(-tau*spectrum[k]);
      tau_=tau;
    }
    for (size_t k=0; k<factors_.size(); ++k) psi(k)*=factors_[k];
  }

private:
  mutable double tau_=std::numeric_limits<double>::quiet_NaN();
  mutable std::vector<dcomp> factors_;

};


namespace exact_propagator_ns {

/// Whether a propagator is known to do nothing, so that applying it can be skipped
inline bool isTrivial(const NoOp&) {return true;}
inline bool isTrivial(const UnaryDiagonalPropagator& ex) {return ex.spectrum.empty();}
bool isTrivial(const auto&) {return false;}

} // exact_propagator_ns


} // quantumdynamics
