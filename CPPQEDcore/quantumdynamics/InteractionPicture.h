// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// The interaction picture of a free evolution that is diagonal in the basis: which part of a Hamiltonian the exact
/// propagator takes, and the form of the terms that are left to the ODE engine.
#pragma once

#include "ExactPropagator.h"
#include "Hamiltonian.h"

#include <multidiagonal/MultiDiagonal.h>

#include <array>
#include <string>
#include <utility>


namespace quantumdynamics {


/// How much of the diagonal part of a Hamiltonian the exact propagator takes
/**
 * A Hamiltonian is stored as H/i, and is in general non-Hermitian, so its main diagonal −λ_k is complex: the imaginary
 * part of λ_k is a frequency, and the real part a decay rate.
 * - interaction: all of it. The propagator is U(τ) = diag(e^{−λ_k τ}), not unitary if there is decay, and the ODE is
 *   left with the terms that move quanta.
 * - unitaryInteraction: the frequencies only, U(τ) = diag(e^{−i Im(λ_k) τ}). The decay stays in the ODE.
 * - schrödinger: none. There is no propagator, and the ODE gets the whole Hamiltonian.
 */
enum class Picture { interaction, unitaryInteraction, schrödinger };


/// The picture from its name as a parameter: IP, UIP or Sch
inline Picture parsePicture(const std::string& name)
{
  if (name=="IP") return Picture::interaction;
  if (name=="UIP") return Picture::unitaryInteraction;
  if (name=="Sch") return Picture::schrödinger;
  throw std::runtime_error("Unknown picture “"+name+"”: the choices are IP (interaction picture), UIP (its unitary part: the frequencies, without the decay) and Sch (Schrödinger picture)");
}


/// A multidiagonal operator as a term of a Hamiltonian in the interaction picture: two multidiagonals of the same
/// diagonals, the coefficients α and the frequencies f, applied as α e^{fτ}
/**
 * This is the multidiagonal operator of cppqed-multidiagonal with what it needs to be a term in an interaction
 * picture. That library’s operators carry no frequencies; the physics layer keeps this pair instead: before the
 * term is applied at a new τ, a third operator is written over with α e^{fτ}, and then applied.
 *
 * Why a multidiagonal can be in a picture at all: with a free evolution U(τ) = diag(e^{−λ_k τ}), a term A of the
 * Schrödinger picture becomes U(−τ) A U(τ) in the interaction picture, whose element between the levels m and n is
 * A_mn e^{(λ_m−λ_n)τ}. The term keeps its diagonals, and each element gets a factor that depends on the two levels
 * it connects. Here τ = t − t0 is the time since the instant at which the two pictures coincided, which the
 * trajectories reset after every step.
 *
 * Being in the picture is not tied to this class. Any functional of the kind that receives τ is a term in the
 * picture (the Jaynes–Cummings coupling is one that applies a mode’s operators between two rows of the state);
 * this is the form of those that are multidiagonal as a whole, which a new subsystem or interaction gets from
 * `interactionPicture` and `inPicture` below.
 *
 * - Where the frequency is the same along a diagonal (a linear spectrum: a mode, a qubit, a spin), this takes one
 *   exponential for the diagonal. Otherwise (a Kerr term or kinetic energy in the propagator) one for each element.
 * - A diagonal of zero frequency is left alone, and a term without frequencies is applied as it is: the Schrödinger
 *   picture costs nothing here.
 * - The update is the work of the operator’s size, not of the state’s: a term lifted to a composite system is
 *   updated once for all the slices of the state, since they come with the same τ.
 *
 * As a Hamiltonian this is a functional of the kind that receives τ (hamiltonian_ns::one_time_dependent_functional).
 *
 * The operator written over is a cache: an object of this class must not be applied from several threads at once.
 */
template <size_t RANK>
class InteractionPictureTerm
{
public:
  using Operator = ::quantumoperator::MultiDiagonal<RANK>;

  InteractionPictureTerm() = default; ///< the empty term

  /// A term without frequencies: it is what it is in the Schrödinger picture
  explicit InteractionPictureTerm(Operator coefficients) : coefficients_{std::move(coefficients)} {}

  /// `frequencies` has to have the diagonals of `coefficients`, with the same extents
  InteractionPictureTerm(Operator coefficients, Operator frequencies)
    : coefficients_{std::move(coefficients)}, frequencies_{std::move(frequencies)}, phased_{copy(coefficients_)}
  {
    if (frequencies_.diagonals.size()!=coefficients_.diagonals.size()) throw std::runtime_error("InteractionPictureTerm: coefficients and frequencies differ in their diagonals");
    auto c=coefficients_.diagonals.cbegin();
    for (const auto& [offsets,f] : frequencies_.diagonals) {
      if (offsets!=c->first || f.extents!=c->second.extents) throw std::runtime_error("InteractionPictureTerm: coefficients and frequencies differ in their diagonals");
      // the frequency is the same along the diagonal if no element differs from the first by more than rounding
      const dcomp first{f.dataView.empty() ? dcomp{0.} : f.dataView[0]};
      const bool tabulated=std::ranges::any_of(f.dataView,[=] (dcomp v) {return std::abs(v-first)>1e-12*std::abs(first);});
      perDiagonal_.push_back({tabulated,first});
      ++c;
    }
  }

  InteractionPictureTerm(InteractionPictureTerm&&) = default; InteractionPictureTerm& operator=(InteractionPictureTerm&&) = default;

  /// Named deep copy, as for the operators it is made of
  friend InteractionPictureTerm copy(const InteractionPictureTerm& t)
  {
    return t.perDiagonal_.empty() ? InteractionPictureTerm{copy(t.coefficients_)} : InteractionPictureTerm{copy(t.coefficients_),copy(t.frequencies_)};
  }

  const Operator& coefficients() const {return coefficients_;}

  const Operator& frequencies() const {return frequencies_;} ///< without diagonals if the term doesn’t depend on time

  bool dependsOnTime() const {return !perDiagonal_.empty();}

  /// Adds the term at τ, applied to `psi`, to `dpsidt`
  void operator()(double tau, StateVectorConstView<RANK> psi, StateVectorView<RANK> dpsidt) const
  {
    if (perDiagonal_.empty()) coefficients_(tau,psi,dpsidt);
    else {
      if (tau!=tau_) update(tau);
      phased_(tau,psi,dpsidt);
    }
  }

private:
  void update(double tau) const
  {
    auto f=frequencies_.diagonals.cbegin();
    auto p=phased_.diagonals.begin();
    auto d=perDiagonal_.cbegin();
    for (const auto& [offsets,alpha] : coefficients_.diagonals) {
      if (d->tabulated)
        std::ranges::transform(alpha.dataView,f->second.dataView,p->second.dataStorage().begin(),[=] (dcomp a, dcomp w) {return a*std::exp(tau*w);});
      else if (d->frequency!=0.)
        std::ranges::transform(alpha.dataView,p->second.dataStorage().begin(),[c=std::exp(tau*d->frequency)] (dcomp a) {return c*a;});
      ++f; ++p; ++d;
    }
    tau_=tau;
  }

  struct PerDiagonal
  {
    bool tabulated;  ///< whether the frequency changes along the diagonal
    dcomp frequency; ///< if it doesn’t
  };

  Operator coefficients_, frequencies_;

  std::vector<PerDiagonal> perDiagonal_; ///< in the order of the diagonals; empty if the term doesn’t depend on time

  mutable Operator phased_; ///< α e^{fτ} at the τ of the last application
  mutable double tau_=std::numeric_limits<double>::quiet_NaN();

};


/// The term `a` of the Schrödinger picture in the interaction picture of free evolutions with the given spectra
/**
 * There is one spectrum for each axis of the term, empty where the axis has no free evolution. The element between
 * the levels m and n (multi-indices) gets the frequency Σ_s (λ⁽ˢ⁾_{m_s} − λ⁽ˢ⁾_{n_s}), plus `shift`: for a term that
 * is part of a larger one, the frequency from the axes that it doesn’t have (e.g. the mode’s operator in a
 * Jaynes–Cummings coupling, between two levels of the qubit).
 *
 * This is all that a new interaction needs for the picture: its term as in the Schrödinger picture, and the
 * propagators’ spectra of the subsystems that it couples.
 */
template <size_t RANK>
InteractionPictureTerm<RANK> interactionPicture(::quantumoperator::MultiDiagonal<RANK> a, const std::array<Spectrum,RANK>& spectra, dcomp shift=0.)
{
  using Operator = ::quantumoperator::MultiDiagonal<RANK>;

  Operator frequencies;
  bool anyFrequency=false;

  for (const auto& [offsets,diagonal] : a.diagonals) {
    const auto extents{diagonal.extents};
    for (size_t s=0; s<RANK; ++s)
      if (!spectra[s].empty() && spectra[s].size()!=extents[s]+size_t(std::abs(offsets[s])))
        throw std::runtime_error("interactionPicture: a spectrum of "+std::to_string(spectra[s].size())+" levels for an axis of dimension "+std::to_string(extents[s]+size_t(std::abs(offsets[s]))));

    frequencies.diagonals.emplace(offsets, typename Operator::Diagonal{extents, [&] (size_t e) {
      std::vector<dcomp> f(e,shift);
      Extents<RANK> k{}; // the multi-index along the diagonal, with the index of axis 0 as the fast one
      for (dcomp& v : f) {
        // the element connects the row k+max(−o,0) with the column k+max(o,0) on each axis
        for (size_t s=0; s<RANK; ++s) if (!spectra[s].empty())
          v+=spectra[s][k[s]+size_t(std::max(-offsets[s],ptrdiff_t{0}))]-spectra[s][k[s]+size_t(std::max(offsets[s],ptrdiff_t{0}))];
        anyFrequency|=(v!=0.);
        for (size_t s=0; s<RANK && ++k[s]==extents[s]; ++s) k[s]=0;
      }
      return f;
    }});
  }

  return anyFrequency ? InteractionPictureTerm<RANK>{std::move(a),std::move(frequencies)} : InteractionPictureTerm<RANK>{std::move(a)};
}


/// The spectrum that a picture takes out of the Hamiltonian of a subsystem, stored as H/i
/** λ_k is minus the main diagonal, or the imaginary part of that (cf. Picture). Empty if there is nothing to take. */
inline Spectrum freeSpectrum(const ::quantumoperator::MultiDiagonal<1>& hOverI, Picture picture)
{
  const auto mainDiagonal{hOverI.diagonals.find({0})};
  if (picture==Picture::schrödinger || mainDiagonal==hOverI.diagonals.end()) return {};

  Spectrum res;
  for (dcomp v : mainDiagonal->second.dataView) res.push_back(picture==Picture::interaction ? -v : dcomp{0.,-v.imag()});

  if (std::ranges::all_of(res,[] (dcomp v) {return v==0.;})) return {};
  return res;
}


/// The Hamiltonian of a subsystem, given as H/i in the Schrödinger picture, split for a picture
/**
 * Returns the term left to the ODE engine, in its interaction-picture form, and the exact propagator of what was taken
 * out. Whatever the picture, the two together are the Hamiltonian that was given, each part of it exactly once.
 */
inline std::pair<InteractionPictureTerm<1>,UnaryDiagonalPropagator> inPicture(::quantumoperator::MultiDiagonal<1> hOverI, Picture picture)
{
  Spectrum spectrum{freeSpectrum(hOverI,picture)};

  if (!spectrum.empty()) {
    auto mainDiagonal{hOverI.diagonals.find({0})};
    auto& values{mainDiagonal->second.dataStorage()};
    for (size_t k=0; k<values.size(); ++k) values[k]+=spectrum[k];
    if (std::ranges::all_of(values,[] (dcomp v) {return v==0.;})) hOverI.diagonals.erase(mainDiagonal);
  }

  auto term{interactionPicture<1>(std::move(hOverI),{spectrum})};
  return {std::move(term),UnaryDiagonalPropagator{std::move(spectrum)}};
}


} // quantumdynamics
