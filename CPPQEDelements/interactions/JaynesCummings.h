// Copyright András Vukics 2006–2023. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "Mode.h"
#include "MultiLevel.h"


namespace jaynescummings {

using namespace ::quantumdata;


/// The coupling H = i(g* σa† − g σ†a) between the levels i (lower) and j (upper) of the system on axis 0 and the mode on axis 1, as H/i
/**
 * The mode’s operators are applied between the two rows of the state that belong to the two levels, with σ and σ†
 * implicit in the choice of the rows.
 *
 * The coupling moves a quantum in both subsystems, so it lives in the picture of both: it takes the exact propagators
 * of the two, as their `make` returned them, and with them the frequencies that its terms acquire
 * (cf. quantumdynamics::interactionPicture). In the Schrödinger picture the propagators are empty, and so are the frequencies.
 */
template <size_t i, size_t j>
auto hamiltonian(size_t cutoff, dcomp g, const ::quantumdynamics::UnaryDiagonalPropagator& exLevels, const ::quantumdynamics::UnaryDiagonalPropagator& exMode)
{
  using ::quantumdynamics::interactionPicture;

  // between the levels: λ_j − λ_i for the term that raises i to j
  const dcomp shift{exLevels.spectrum.empty() ? dcomp{0.} : exLevels.spectrum.at(j)-exLevels.spectrum.at(i)};

  return [
    aOp = interactionPicture<1>(-g*::mode::aOp(cutoff),{exMode.spectrum},shift),
    aDagOp = interactionPicture<1>(conj(g)*::mode::aDagOp(cutoff),{exMode.spectrum},-shift)
  ] (double tau, StateVectorConstView<2> psi, StateVectorView<2> dpsidt) {
    using ::cppqedutils::multiarray::_;
    aOp(tau,psi(i,_),dpsidt(j,_));
    aDagOp(tau,psi(j,_),dpsidt(i,_));
  };
}

// TODO: I cannot get this to be picked up
// template <size_t i, size_t j>
// LogTree label(decltype(hamiltonian<0,1>(0,0.))) { return {"fullH"}; }


/// The same coupling for several pairs of levels given at run time: H = i Σ (g* σ a† − g σ† a) with σ = |i⟩⟨j| for each (i,j,g)
/**
 * For a system of `levels` levels on axis 0 (multilevel::make) and the mode on axis 1; what v2 called the multilevel
 * Jaynes–Cummings coupling. Each pair costs what it does for a qubit: the mode’s operators are applied between the
 * two rows of the state that belong to its levels, and the pairs that are not in the list cost nothing.
 *
 * Each term gets the frequency of its pair of levels from the propagator of the level system, whose spectrum has no
 * regularity, besides those of the mode’s propagator.
 *
 * Throws if a pair names a level that doesn’t exist, or the same level twice.
 */
inline auto hamiltonian(size_t levels, size_t cutoff, const ::multilevel::Transitions<dcomp>& couplings,
                        const ::quantumdynamics::UnaryDiagonalPropagator& exLevels, const ::quantumdynamics::UnaryDiagonalPropagator& exMode)
{
  using ::quantumdynamics::interactionPicture, ::quantumdynamics::InteractionPictureTerm;

  if (!exLevels.spectrum.empty() && exLevels.spectrum.size()!=levels)
    throw std::runtime_error("jaynescummings::hamiltonian: a propagator of "+std::to_string(exLevels.spectrum.size())+" levels for a system of "+std::to_string(levels));

  struct Pair
  {
    size_t i, j;
    InteractionPictureTerm<1> aOp, aDagOp;
  };

  std::vector<Pair> pairs;

  for (const auto& [i,j,g] : couplings) {
    if (i>=levels || j>=levels)
      throw std::out_of_range("jaynescummings::hamiltonian: the coupling ("+std::to_string(i)+","+std::to_string(j)+") names a level that a system of "
                              +std::to_string(levels)+" levels doesn’t have (they count from 0)");
    if (i==j) throw std::invalid_argument("jaynescummings::hamiltonian: the coupling ("+std::to_string(i)+","+std::to_string(j)+") needs two levels");
    if (g==0.) continue;

    const dcomp shift{exLevels.spectrum.empty() ? dcomp{0.} : exLevels.spectrum[j]-exLevels.spectrum[i]};
    pairs.push_back({i,j,
                     interactionPicture<1>(-g*::mode::aOp(cutoff),{exMode.spectrum},shift),
                     interactionPicture<1>(conj(g)*::mode::aDagOp(cutoff),{exMode.spectrum},-shift)});
  }

  return [pairs=std::move(pairs)] (double tau, StateVectorConstView<2> psi, StateVectorView<2> dpsidt) {
    using ::cppqedutils::multiarray::_;
    for (const Pair& p : pairs) {
      p.aOp(tau,psi(p.i,_),dpsidt(p.j,_));
      p.aDagOp(tau,psi(p.j,_),dpsidt(p.i,_));
    }
  };
}

} // jaynescummings
