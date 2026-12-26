// Copyright András Vukics 2006–2023. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \briefFile{Defines the qbit-bundle (tackling the dynamics of a single qbit)}
#pragma once

#include "ExpectationValues.h"
#include "InteractionPicture.h"
#include "Liouvillian.h"

#include <multidiagonal/MultiDiagonal.h>

#include "Pars.h"


namespace qbit {

using namespace ::quantumdynamics;

inline auto diagonalH(dcomp z) { return [=] (StateVectorConstView<1> psi, StateVectorView<1> dpsidt) {dpsidt(1)-=z*psi(1);}; }

inline auto offDiagonalH(dcomp eta) { return [=] (StateVectorConstView<1> psi, StateVectorView<1> dpsidt) {dpsidt(0)+=-conj(eta)*psi(1); dpsidt(1)+=eta*psi(0);}; }

/// The non-Hermitian Hamiltonian of the qubit, as H/i
/**
 * Its anti-Hermitian part has to be the full ½ΣJ†J = γ₋|1⟩⟨1| + γ₊|0⟩⟨0| = (γ₋−γ₊)|1⟩⟨1| + γ₊ of the two jump operators,
 * because the integrating quantum-jump algorithm relies on d‖ψ‖²/dt = −Σ‖Jψ‖². `diagonalH(z)` with z = γ₋ − γ₊ − iδ
 * holds the part on level 1, and `gamma_p` adds the part proportional to the identity. Without it, a qubit in its
 * lower state never jumps upwards (#32).
 */
inline auto fullH(dcomp z, dcomp eta, double gamma_p=0) { return [diag=diagonalH(z),offDiag=offDiagonalH(eta),gamma_p] (StateVectorConstView<1> psi, StateVectorView<1> dpsidt) {
  diag(psi,dpsidt); offDiag(psi,dpsidt);
  if (gamma_p) {dpsidt(0)-=gamma_p*psi(0); dpsidt(1)-=gamma_p*psi(1);}
};}

// ::cppqedutils::LogTree label(decltype(diagonalH(dcomp{}))) { return {"diagonalH"}; }
// ::cppqedutils::LogTree label(decltype(offDiagonalH(dcomp{}))) { return {"offDiagonalH"}; }
// ::cppqedutils::LogTree label(decltype(fullH(dcomp{},dcomp{}))) { return {"fullH"}; }


/// The Hamiltonian of the qubit in a picture, as H/i: what `fullH` is in the Schrödinger picture
/**
 * With the exact propagator U(τ) = diag(e^{−λ₀τ}, e^{−λ₁τ}), the ODE keeps −z₀ and −z₁ of the diagonal, and the drive
 * between the two levels gets e^{±(λ₁−λ₀)τ}. Being two by two, this is written out by hand instead of going through
 * InteractionPictureTerm; the two factors are calculated when τ changes, as there.
 */
struct Hamiltonian
{
  Hamiltonian(dcomp z0, dcomp z1, dcomp eta, dcomp zI) : z0_{z0}, z1_{z1}, eta_{eta}, zI_{zI}, up_{eta}, down_{conj(eta)} {}

  void operator()(double tau, StateVectorConstView<1> psi, StateVectorView<1> dpsidt) const
  {
    if (zI_!=0. && tau!=tau_) {const dcomp factor{std::exp(tau*zI_)}; up_=eta_*factor; down_=conj(eta_)/factor; tau_=tau;}
    dpsidt(0)-=z0_*psi(0)+down_*psi(1);
    dpsidt(1)+=up_*psi(0)-z1_*psi(1);
  }

private:
  dcomp z0_, z1_, ///< dψ_k/dt gets −z_k ψ_k from the ODE
        eta_, zI_; ///< the drive, and λ₁−λ₀ of the exact propagator

  mutable dcomp up_, down_; ///< η e^{(λ₁−λ₀)τ} and η* e^{−(λ₁−λ₀)τ}
  mutable double tau_=std::numeric_limits<double>::quiet_NaN();
};


/// The Hamiltonian of `fullH` split for a picture: what is left to the ODE engine, and the exact propagator of the rest
/** The diagonal of H/i is −γ₊ on level 0 and −(z+γ₊) on level 1 (cf. fullH), each part of which goes to exactly one of the two. */
inline std::pair<Hamiltonian,UnaryDiagonalPropagator> hamiltonian(dcomp z, dcomp eta, double gamma_p, Picture picture)
{
  const dcomp lambda0{gamma_p}, lambda1{z+gamma_p};
  Spectrum spectrum;
  if (picture==Picture::interaction) spectrum={lambda0,lambda1};
  else if (picture==Picture::unitaryInteraction) spectrum={dcomp{0.,lambda0.imag()},dcomp{0.,lambda1.imag()}};
  if (!spectrum.empty() && spectrum[0]==0. && spectrum[1]==0.) spectrum.clear();

  const dcomp taken0{spectrum.empty() ? 0. : spectrum[0]}, taken1{spectrum.empty() ? 0. : spectrum[1]};
  return {Hamiltonian{lambda0-taken0,lambda1-taken1,eta,taken1-taken0},UnaryDiagonalPropagator{std::move(spectrum)}};
}

TimeIndependentJump<1> sigmaJump(double gamma_m);
TimeIndependentJump<1> sigmaPlusJump(double gamma_p);
TimeIndependentJump<1> sigma_zJump(double gamma_phi);

TimeIndependentSuperoperator<1> sigmaSuperoperator(double gamma_m);
TimeIndependentSuperoperator<1> sigmaPlusSuperoperator(double gamma_p);
TimeIndependentSuperoperator<1> sigma_zSuperoperator(double gamma_phi);

TimeIndependentRate<1> sigmaRate(double gamma_m);
TimeIndependentRate<1> sigmaPlusRate(double gamma_p);
TimeIndependentRate<1> sigma_zRate(double gamma_phi);

inline Lindblad<1> loss(double gamma_m) {return {"loss", sigmaJump(gamma_m), sigmaRate(gamma_m), sigmaSuperoperator(gamma_m)};}
inline Lindblad<1> gain(double gamma_p) {return {"gain", sigmaPlusJump(gamma_p), sigmaPlusRate(gamma_p), sigmaPlusSuperoperator(gamma_p)};}

/// Dephasing as a phase flip: the jump √(2γ_φ)(|0⟩⟨0| − |1⟩⟨1|)
/**
 * It leaves the populations as they are, on each trajectory, and takes the polarization to zero at the rate 4γ_φ.
 * Its rate, 2γ_φ‖ψ‖², doesn’t depend on the state, and ½J†J = γ_φ on both levels, which the Hamiltonian has to have (#32).
 */
inline Lindblad<1> dephasing(double gamma_phi) {return {"dephasing", sigma_zJump(gamma_phi), sigma_zRate(gamma_phi), sigma_zSuperoperator(gamma_phi)};}


/// The population of the lower state, and the polarization ⟨σ⟩ = ρ₁₀
/**
 * σ = |0⟩⟨1| is the lowering operator, so the polarization is the counterpart of the ⟨a⟩ that Mode streams as
 * “ladder operator”: in a Jaynes–Cummings system the two have the phases of the same convention (#39).
 */
inline constexpr auto expectationValues = [] (lazy_density_operator<1> auto rho)
{
  return hana::make_tuple( slv<"population0">(_(rho,0)), slv<"polarization">(_(rho,1,0)) );
};


/// `z` is the complex frequency of level 1 without the part of the decay proportional to the identity: γ₋ − γ₊ − iδ (cf. fullH)
/**
 * Returns (dimension, Hamiltonian, Liouvillian, expectation values, exact propagator, description). The Hamiltonian is
 * in the picture of the propagator: the two belong together, and go to the trajectory together.
 *
 * The part of the decay that is proportional to the identity is γ₊ of the gain and γ_φ of the dephasing.
 */
inline auto make(dcomp z, dcomp eta, double gamma_m, double gamma_p, double gamma_phi, const json::object& descr, Picture picture=Picture::interaction)
{
  Liouvillian<1> liouvillian;

  if (gamma_m) liouvillian.push_back(loss(gamma_m));
  if (gamma_p) liouvillian.push_back(gain(gamma_p));
  if (gamma_phi) liouvillian.push_back(dephasing(gamma_phi));

  auto [ha,ex]=hamiltonian(z,eta,gamma_p+gamma_phi,picture);

  return std::make_tuple(2, ha, liouvillian, expectationValues, std::move(ex), descr);
}

/// Without dephasing
inline auto make(dcomp z, dcomp eta, double gamma_m, double gamma_p, const json::object& descr, Picture picture=Picture::interaction)
{
  return make(z,eta,gamma_m,gamma_p,0.,descr,picture);
}


inline auto make(double delta, dcomp eta, double gamma_m, double gamma_p, double gamma_phi, const json::object& descr, Picture picture=Picture::interaction)
{
  return make(dcomp{gamma_m-gamma_p,-delta},eta,gamma_m,gamma_p,gamma_phi,descr,picture);
}

inline auto make(double delta, dcomp eta, double gamma_m, double gamma_p, const json::object& descr, Picture picture=Picture::interaction)
{
  return make(delta,eta,gamma_m,gamma_p,0.,descr,picture);
}



struct Pars : ::parameters::JSONizable
{
  double delta, gamma_m, gamma_p, gamma_phi;
  dcomp eta, init;
  std::string picture;

  /// `defaultPicture` is the default of the option `--picture`: `IP` suits a trajectory, `UIP` the master equation (benchmarks/picture)
  Pars(popl::OptionParser& op, std::string mod="", std::string defaultPicture="IP")
  {
    using namespace ::parameters;
    add(mod,op,tjc,"Qubit",
      _("delta","detuning",-10.,delta),
      _("eta","drive",0.,eta),
      _("gamma_m","decay rate",10.,gamma_m),
      _("gamma_p","gain rate",0.,gamma_p),
      _("gamma_phi","dephasing rate (a phase flip: the polarization decays at four times this)",0.,gamma_phi),
      _("picture","what the exact propagator takes: IP (detuning and decay), UIP (detuning) or Sch (nothing)",defaultPicture,picture),
      _("init","initial condition",dcomp(0.),init,noJSON));
  }

};


StateVector<1> state0();
StateVector<1> state1();
StateVector<1> init(dcomp psi1);

inline StateVector<1> init(const Pars& p) {return init(p.init);}


inline auto make(const Pars& p)
{
  return make(p.delta,p.eta,p.gamma_m,p.gamma_p,p.gamma_phi,p.jsonize(),parsePicture(p.picture));
}


// operators are defined here as MultiDiagonals, which is an overkill, of course
/**
 * TODO: define qbit operators as Sigmas, and define composition of MultiDiagonal with Sigma
 */
/// @brief Spin-½ operators, in the convention of `spin` for 2s = 1: |0⟩ is down, |1⟩ is up (excited), so
/// σ⁺ = |1⟩⟨0| is the lower diagonal and σz = diag(−½, +½); `sz()` and `spin::sz(1)` agree.
namespace multidiagonal {

using namespace ::quantumdynamics;
using MultiDiagonal = ::quantumoperator::MultiDiagonal<1> ;


MultiDiagonal splus();

MultiDiagonal sminus();

MultiDiagonal sx();
MultiDiagonal sy();


MultiDiagonal sz();

}

} // qbit

