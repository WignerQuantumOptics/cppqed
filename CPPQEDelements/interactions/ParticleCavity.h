// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// The couplings of a moving particle to the modes of a cavity
/**
 * A particle far detuned from the field scatters photons without being excited. Between photons of the same mode
 * this shifts the frequency of the mode by an amount that depends on where the particle is, which is at the same
 * time a potential for the particle, as deep as there are photons: the dispersive coupling. Between a pump and a
 * mode, or between two modes, it is a source of photons that depends on where the particle is, and each photon
 * scattered gives the particle the difference of the two momenta.
 *
 * The terms are for a mode on axis 0 and the particle on axis 1 (two modes: on the axes 0 and 1, the particle on 2);
 * a Broadcaster with its axes in another order lifts them to any other layout. Each is in the picture of the
 * subsystems it couples, so it takes their exact propagators, as their `make` returned them
 * (cf. quantumdynamics::interactionPicture): with the kinetic energy in the particle’s propagator, the frequency of
 * a term changes along its diagonals.
 *
 * The functions of the position are those of particle::ModeFunction, and their products are products of functions:
 * |f(x)|² is the function, not the square of an operator on the grid.
 */
#pragma once

#include "Mode.h"
#include "Particle.h"


namespace particlecavity {

using namespace ::quantumdynamics;
using ::particle::ModeFunction, ::particle::ModeFunctionType;


/// The dispersive coupling H = U₀ a†a |f(x)|², with f the mode function of the mode at the place of the particle
/** With the constant part of |f(x)|²: for a standing wave the mode is shifted by U₀/2 on average. (v2 left that to the detuning of the mode.) */
InteractionPictureTerm<2> dispersive(size_t cutoff, size_t dim, double uNot, const ModeFunction& f,
                                     const UnaryDiagonalPropagator& exMode, const UnaryDiagonalPropagator& exParticle);

/// The particle as a source of the mode: H = η a† g(x) + η* a g*(x)
/**
 * `g` is the amplitude with which the particle at x scatters a pump photon into the mode: f_mode*(x) f_pump(x), the
 * pump photon absorbed and the photon of the mode emitted. With the pump along the axis of the particle and the mode
 * across it, that is f_pump(x); with the pump across and the mode along, f_mode*(x). A photon scattered into a
 * running wave e^{iKx} takes K from the particle: g = e^{−iKx} lowers its momentum.
 */
InteractionPictureTerm<2> scattering(size_t cutoff, size_t dim, dcomp eta, const ModeFunction& g,
                                     const UnaryDiagonalPropagator& exMode, const UnaryDiagonalPropagator& exParticle);

/// The particle scattering between two modes: H = χ a₀† a₁ g(x) + χ* a₀ a₁† g*(x), with g = f₀*(x) f₁(x)
/** For the two modes of a ring cavity, or two modes of different wavenumbers. The modes are on the axes 0 and 1, the particle on axis 2. */
InteractionPictureTerm<3> twoModes(size_t cutoff0, size_t cutoff1, size_t dim, dcomp chi, const ModeFunction& g,
                                   const UnaryDiagonalPropagator& exMode0, const UnaryDiagonalPropagator& exMode1, const UnaryDiagonalPropagator& exParticle);


/// The strength with which a particle scatters between two fields that it couples to with U₀ and V: sign(U₀)√(U₀V)
/** U₀ = g²/Δ and V = η²/Δ of the same detuning Δ have the same sign, and the cross term gη/Δ is this. Throws if they have not. */
double etaEff(double uNot, double vClass);


/// The parameters of a mode whose axis the particle moves along
struct Pars : ::parameters::JSONizable
{
  double uNot, etaeff;
  size_t kCav;
  ModeFunctionType modeCav;

  Pars(popl::OptionParser& op, std::string mod="")
  {
    using namespace ::parameters;
    add(mod,op,tjc,"ParticleCavity",
      _("Unot","dispersive coupling: the shift of the mode by the particle where the mode function is 1",-1.,uNot),
      _("kCav","wavenumber of the mode",1,kCav),
      _("modeCav","mode function of the mode: sin, cos, plus or minus",ModeFunctionType::sin,modeCav),
      _("etaeff","strength of the scattering from a pump across the axis into the mode (0: none)",0.,etaeff));
  }

};

} // particlecavity
