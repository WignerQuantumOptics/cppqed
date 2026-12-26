// Copyright András Vukics 2011–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// A ⁴⁰Ca⁺ ion in a trap and a cavity: the system of v2’s script Ca40InCavityWithPhonons, for ca40_cavity_qjmc.cc
/**
 * Three subsystems: the ion’s eight levels on axis 0, the phonons of its harmonic motion in the trap on axis 1, and
 * a cavity mode on axis 2.
 *
 *     levels 0, 1: 4²S_1/2 (m = −½, +½)     levels 2, 3: 4²P_1/2     levels 4 … 7: 3²D_3/2
 *
 * - A laser drives the two S–P transitions 1–2 and 0–3, with the Rabi frequency η. To first order in the
 *   Lamb–Dicke parameter (`phononCouplingFactor`) it also does so with the exchange of a phonon: a coupling of the
 *   same two transitions to the phonon mode, of the strength −iη times that parameter.
 * - The cavity couples the six P–D transitions, with g times their Clebsch–Gordan coefficients.
 * - P decays to S (four transitions, γ_PS) and to D (six, γ_PD); the cavity loses photons.
 *
 * Frequencies are in units of 2π MHz, as in the script. In its frame the levels have no detunings: the detunings of
 * the laser and of the cavity enter through their difference alone, which is the detuning of the cavity mode.
 */
#pragma once

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "MultiLevel.h"

#include <cmath>


namespace ca40 {

using namespace ::quantumdynamics;
using ::multilevel::Transitions;

inline constexpr size_t levels=8;


struct Parameters
{
  dcomp eta{30.,0.},  ///< Rabi frequency of the laser
        etaC{0.,0.};  ///< drive of the cavity

  double phononCouplingFactor=.12, ///< the phonon coupling is −iη times this
         g=1.4,                    ///< ion–cavity coupling, to be multiplied by the Clebsch–Gordan coefficients
         deltaEta=-318.803,        ///< detuning of the laser
         deltaG=-315.12,           ///< detuning of the cavity
         omegaPhonon=1.,           ///< frequency of the trap
         kappa=.055,               ///< decay rate of the cavity field
         gammaPS=10.48, gammaPD=.73; ///< decay of P to S and to D

  size_t phononCutoff=20, cavityCutoff=3;
};


/// The laser on the S–P transitions
/**
 * v2’s multilevel system had a drive (i,j,η) as H = i(η*|i⟩⟨j| − η|j⟩⟨i|), v3 has H = i(η|j⟩⟨i| − η*|i⟩⟨j|), as
 * for a qubit and a mode: the script’s η is −η here. Its sign matters, since the coupling to the phonons has a
 * phase relative to it.
 */
inline Transitions<dcomp> drives(const Parameters& p) {return {{1,2,-p.eta},{0,3,-p.eta}};}

/// The same two transitions with the exchange of a phonon (the convention of the coupling is that of v2)
inline Transitions<dcomp> phononCouplings(const Parameters& p)
{
  const dcomp gP{dcomp{0.,-1.}*p.phononCouplingFactor*p.eta};
  return {{1,2,gP},{0,3,gP}};
}

/// The P–D transitions, with their Clebsch–Gordan coefficients
inline Transitions<dcomp> cavityCouplings(const Parameters& p)
{
  const double sqrt13=std::sqrt(1./3), sqrt12=std::sqrt(1./2), sqrt16=std::sqrt(1./6);
  return {{4,2,sqrt12*p.g},{5,2,sqrt13*p.g},{6,2,sqrt16*p.g},{5,3,sqrt16*p.g},{6,3,sqrt13*p.g},{7,3,sqrt12*p.g}};
}

/// P to S and P to D, as the script has them: each rate is γ times the Clebsch–Gordan coefficient of its transition
inline Transitions<double> decays(const Parameters& p)
{
  const double sqrt13=std::sqrt(1./3), sqrt23=std::sqrt(2./3), sqrt12=std::sqrt(1./2), sqrt16=std::sqrt(1./6);
  return {{0,2,sqrt13*p.gammaPS},{1,2,sqrt23*p.gammaPS},{0,3,sqrt23*p.gammaPS},{1,3,sqrt13*p.gammaPS},
          {4,2,sqrt12*p.gammaPD},{5,2,sqrt13*p.gammaPD},{6,2,sqrt16*p.gammaPD},{5,3,sqrt16*p.gammaPD},{6,3,sqrt13*p.gammaPD},{7,3,sqrt12*p.gammaPD}};
}

/// The detuning of the cavity mode: that of the cavity less that of the laser
inline double cavityDetuning(const Parameters& p) {return p.deltaG-p.deltaEta;}


/// The composite: (Hamiltonian, Liouvillian, expectation values, exact propagator, the spectra of the three propagators)
/** Each subsystem in its own picture. The two couplings are lifted over the axes 0 and 1, and 0 and 2. */
inline auto system(const Parameters& p, Picture pictureIon=Picture::interaction, Picture picturePhonon=Picture::interaction, Picture pictureCavity=Picture::interaction)
{
  const Extents<3> extents{levels,p.phononCutoff,p.cavityCutoff};

  auto [dimI,haI,liI,evI,exI,descrI]=::multilevel::make<levels>({},drives(p),decays(p),json::object{},pictureIon);
  auto [dimP,haP,liP,evP,exP,descrP]=::mode::make(p.phononCutoff,-p.omegaPhonon,0.,0.,0.,0.,json::object{},picturePhonon);
  auto [dimC,haC,liC,evC,exC,descrC]=::mode::make(p.cavityCutoff,cavityDetuning(p),0.,p.etaC,p.kappa,0.,json::object{},pictureCavity);

  Broadcaster<3,0> bI{extents};
  Broadcaster<3,1> bP{extents};
  Broadcaster<3,2> bC{extents};
  Broadcaster<3,0,1> bIP{extents};
  Broadcaster<3,0,2> bIC{extents};

  auto li{bI(liI)};
  for (auto& l : bC(liC)) li.push_back(std::move(l)); // the phonons have no jumps

  return std::make_tuple(
    hana::make_tuple(bI(haI),bP(haP),bC(haC),
                     bIP(::jaynescummings::hamiltonian(levels,p.phononCutoff,phononCouplings(p),exI,exP)),
                     bIC(::jaynescummings::hamiltonian(levels,p.cavityCutoff,cavityCouplings(p),exI,exC))),
    std::move(li),
    hana::make_tuple(bI(evI),bP(evP),bC(evC)),
    hana::make_tuple(bI(exI),bP(exP),bC(exC)),
    std::array<Spectrum,3>{exI.spectrum,exP.spectrum,exC.spectrum});
}

} // ca40
