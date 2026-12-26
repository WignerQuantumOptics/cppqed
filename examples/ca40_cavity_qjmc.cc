// Copyright András Vukics 2011–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
//
// A ⁴⁰Ca⁺ ion in a trap and a cavity, as a quantum-jump trajectory: v2’s script Ca40InCavityWithPhonons.
// axis 0 = the ion’s eight levels, axis 1 = the phonons of its motion, axis 2 = the cavity mode
//
// The system is in Ca40InCavity.h. Its parameters are those of the script, in units of 2π MHz:
//
//   ca40_cavity_qjmc --eta 30 --g 1.4 --phononCutoff 20 --cavityCutoff 3 --T 10 --Dt 0.1

#include "Ca40InCavity.h"

#include "QuantumJumpMonteCarlo.h"

#include "Pars.h"
#include "pcg_random.hpp"

using namespace cppqedutils;
using namespace quantumdata;
using namespace quantumtrajectory;
using namespace quantumdynamics;


int main(int argc, const char* argv[])
{
  // ─── Parameter registration ───────────────────────────────────────────
  // A few physical parameters, from which the lists of the driven, coupled and decaying transitions follow

  auto op = optionParser();

  cppqedutils::trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating, pcg64>> pt{op};

  ca40::Parameters p;
  std::string pictureIon, picturePhonon, pictureCavity;

  using parameters::_;
  add(op, "Ca40 ion in a trap and a cavity",
    _("eta", "Rabi frequency of the laser", p.eta, p.eta),
    _("etaC", "drive of the cavity", p.etaC, p.etaC),
    _("phononCouplingFactor", "phonon coupling strength: -i*eta*phononCouplingFactor", p.phononCouplingFactor, p.phononCouplingFactor),
    _("g", "ion-cavity coupling: Clebsch-Gordan coefficients times g", p.g, p.g),
    _("deltaEta", "detuning of the laser", p.deltaEta, p.deltaEta),
    _("deltaG", "detuning of the cavity", p.deltaG, p.deltaG),
    _("omegaPhonon", "phonon frequency", p.omegaPhonon, p.omegaPhonon),
    _("phononCutoff", "cutoff of the phonon mode", p.phononCutoff, p.phononCutoff),
    _("cavityCutoff", "cutoff of the cavity mode", p.cavityCutoff, p.cavityCutoff),
    _("pictureI", "picture of the ion: IP, UIP or Sch", "IP", pictureIon),
    _("pictureP", "picture of the phonon mode", "IP", picturePhonon),
    _("pictureC", "picture of the cavity mode", "IP", pictureCavity));

  parse(op, argc, argv);

  // ─── Initial state ────────────────────────────────────────────────────
  // the ion in level 1, no phonons, no photons

  StateVector<3> psi{ multilevel::level(1, ca40::levels) % mode::fock(0, p.phononCutoff) % mode::fock(0, p.cavityCutoff) };

  // ─── The system ───────────────────────────────────────────────────────

  auto [ha, li, ev, ex, spectra] = ca40::system(p, parsePicture(pictureIon), parsePicture(picturePhonon), parsePicture(pictureCavity));

  auto descr = json::object{
    {"system", "Ca40 ion in a trap and a cavity"},
    {"eta", json::value_from(p.eta)}, {"etaC", json::value_from(p.etaC)}, {"phononCouplingFactor", p.phononCouplingFactor}, {"g", p.g},
    {"deltaEta", p.deltaEta}, {"deltaG", p.deltaG},
    {"ion",    {{"levels", ca40::levels}, {"gammaPS", p.gammaPS}, {"gammaPD", p.gammaPD}, {"picture", pictureIon}}},
    {"phonon", {{"cutoff", p.phononCutoff}, {"omega", p.omegaPhonon}, {"picture", picturePhonon}}},
    {"cavity", {{"cutoff", p.cavityCutoff}, {"delta", ca40::cavityDetuning(p)}, {"kappa", p.kappa}, {"picture", pictureCavity}}}
  };

  // ─── Run ──────────────────────────────────────────────────────────────

  quantumtrajectory::run<qjmc::Algorithm::integrating, ODE_EngineBoost>( ha, li, ev, ex, descr, std::move(psi), pt, trajectory::observerNoOp );

}
