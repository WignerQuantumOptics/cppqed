// Copyright András Vukics 2006–2023. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "ExpectationValues.h"
#include "InteractionPicture.h"
#include "Liouvillian.h"

#include <multidiagonal/MultiDiagonal.h>

#include "Pars.h"



namespace mode {


using namespace ::quantumdynamics;
using MultiDiagonal = ::quantumoperator::MultiDiagonal<1> ;


MultiDiagonal aOp(size_t cutoff);

MultiDiagonal aDagOp(size_t cutoff);

MultiDiagonal nOp(size_t cutoff);


inline double photonnumber(StateVectorConstView<1> psi)
{
  double res=0;
  for (size_t n=0; n<psi.extents[0]; ++n) res+=n*sqrAbs(psi(n));
  return res;
}


inline auto hamiltonian(size_t cutoff, dcomp z, double omegaKerr, dcomp eta)
{
  MultiDiagonal ham, a{aOp(cutoff)}, aDag{aDagOp(cutoff)};

  if (abs(z)) ham-=z*nOp(cutoff);
  if (omegaKerr) ham+=(omegaKerr/1.i) * (aDag*aDag*a*a);
  if (abs(eta)) ham+=twoITimesImagPartOf(eta*aDag); // drive H = i(ηa† − η*a), so H/i = ηa† − η*a

  return ham;
}

/// The non-Hermitian Hamiltonian of a mode with photon loss and, at finite temperature, photon gain, stored as H/i
/**
 * Its anti-Hermitian part has to be the full ½ΣJ†J = κ(n_th+1) a†a + κ n_th aa† of the two jump operators, because
 * the integrating quantum-jump algorithm relies on d‖ψ‖²/dt = −Σ‖Jψ‖². The number operator with
 * z = κ(2n_th+1) − iδ holds only the part proportional to n. What remains is κ n_th (aa† − a†a): for the truncated
 * operators this is κ n_th on every level except the last, which the truncated a† cannot raise. Without it, a thermal
 * mode in vacuum never jumps (#32).
 */
inline auto hamiltonian(size_t cutoff, double delta, double omegaKerr, dcomp eta, double kappa, double nTh)
{
  auto ham{hamiltonian(cutoff,
                       {kappa*(2*nTh+1),-delta},
                       omegaKerr,eta)};

  if (kappa && nTh) {
    MultiDiagonal a{aOp(cutoff)}, aDag{aDagOp(cutoff)};
    ham-=(kappa*nTh) * (a*aDag-aDag*a);
  }

  return ham;
}


TimeIndependentJump<1> aJump(double fact);
TimeIndependentJump<1> aDagJump(double fact);

TimeIndependentSuperoperator<1> aSuperoperator(double fact);
TimeIndependentSuperoperator<1> aDagSuperoperator(double fact);


Lindblad<1> photonLoss(double kappa, double nTh);
Lindblad<1> photonGain(double kappa, double nTh);


inline constexpr auto expectationValues = [] (lazy_density_operator<1> auto rho)
{
  double pn=0, pnn=0; dcomp a=0;
  for (size_t n=1; n<rho.extents[0]; ++n) {
    pn +=n*  _(rho,n);
    pnn+=n*n*_(rho,n);
    a+=sqrt(n)*_(rho,n,n-1);
  }
  return hana::make_tuple(slv<"photon number">(pn),slv<"photon number square">(pnn),slv<"ladder operator">(a));
};


/// Returns (cutoff, Hamiltonian, Liouvillian, expectation values, exact propagator, description)
/**
 * The Hamiltonian is that of `hamiltonian` above, split for the picture (cf. quantumdynamics::inPicture): the exact
 * propagator takes its diagonal part, which is everything but the drive, and the term left to the ODE engine is in
 * the picture of that propagator. The two belong together, and go to the trajectory together.
 * - In the interaction picture the propagator is U(τ) = diag(e^{−λ_n τ}) with λ_n = nz for z = κ(2n_th+1) − iδ, plus
 *   κ n_th below the last level at finite temperature, plus the Kerr term. With a Kerr term the spectrum is not
 *   linear, and the drive gets a frequency that changes along its diagonals.
 * - In its unitary part, the propagator has the imaginary part of these, and the decay stays in the ODE.
 */
inline auto make(size_t cutoff, double delta, double omegaKerr, dcomp eta, double kappa, double nTh, json::object descr, Picture picture=Picture::interaction)
{
  Liouvillian<1> liouvillian;

  if (kappa) {
    liouvillian.push_back(photonLoss(kappa,nTh));
    if (nTh) liouvillian.push_back(photonGain(kappa,nTh));
  }

  auto [ha,ex]=inPicture(hamiltonian(cutoff,delta,omegaKerr,eta,kappa,nTh),picture);

  return std::make_tuple( cutoff, std::move(ha), liouvillian, expectationValues, std::move(ex), descr );

}



struct Pars : ::parameters::JSONizable
{
  size_t cutoff, initFock;
  double delta, omegaKerr, kappa, nTh;
  dcomp eta, init;
  std::string picture;

  /// `defaultPicture` is the default of the option `--picture`: `IP` suits a trajectory, `UIP` the master equation (benchmarks/picture)
  Pars(popl::OptionParser& op, std::string mod="", std::string defaultPicture="IP")
  {
    using namespace ::parameters;
    add(mod,op,tjc,"Mode",
        _("cutoff","Fock space cutoff",10,cutoff),
        _("delta","detuning",-10.,delta),
        _("omegaKerr","Kerr constant",0.,omegaKerr),
        _("eta","drive amplitude",dcomp(0),eta),
        _("kappa","decay rate",10.,kappa),
        _("nTh","thermal photon number",0.,nTh),
        _("picture","what the exact propagator takes: IP (detuning, decay, Kerr), UIP (detuning, Kerr) or Sch (nothing)",defaultPicture,picture),
        _("initFock","Fock state initial condition",0,initFock,noJSON),
        _("init","Coherent state initial condition",dcomp(0),init,noJSON)
        );
  }

    // minitFock(p.add<size_t>("minitFock",mod,"Mode initial Fock state",0)),
    // minit(p.add<dcomp>("minit",mod,"Mode initial field",0)),

};


inline auto make(const Pars& p)
{
  return make(p.cutoff,p.delta,p.omegaKerr,p.eta,p.kappa,p.nTh,p.jsonize(),parsePicture(p.picture));
}


/// Coherent state
/**
 * The implementation relies on mathutils::coherentElement, which works also for high Fock-state elements
 *
 * \note The user has to take care that `alpha` is not too large for the given `cutoff` (rule of thumb: `cutoff>|alpha|^2`)
 */
StateVector<1> coherent(dcomp alpha, ///< amplitude
                        size_t cutoff ///< cutoff
                       );

StateVector<1> fock(size_t n, size_t dim, double phase=0);

/// Dispatcher for initial condition
StateVector<1> init(const Pars&);



} // mode
