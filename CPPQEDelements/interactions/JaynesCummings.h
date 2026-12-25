// Copyright András Vukics 2006–2023. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "Mode.h"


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

} // jaynescummings



// JaynesCummings is a template which knows about the levels between which it steps @ compile time => it covers also the former MLCJ

// two versions: one which treats the sigma operator “by hand”, and one with purely (binary) MultiDiagonal design
