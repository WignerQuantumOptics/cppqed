// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#include "ParticleCavity.h"

#include <cmath>
#include <stdexcept>


using namespace cppqedutils; using namespace quantumdynamics;

using ::particle::op;


InteractionPictureTerm<2> particlecavity::dispersive(size_t cutoff, size_t dim, double uNot, const ModeFunction& f,
                                                     const UnaryDiagonalPropagator& exMode, const UnaryDiagonalPropagator& exParticle)
{
  if (!uNot) return {}; // no term
  // H/i, the mode’s operator first
  return interactionPicture<2>((uNot/1.i)*(::mode::nOp(cutoff) % op(absSqr(f),dim)),{exMode.spectrum,exParticle.spectrum});
}


InteractionPictureTerm<2> particlecavity::scattering(size_t cutoff, size_t dim, dcomp eta, const ModeFunction& g,
                                                     const UnaryDiagonalPropagator& exMode, const UnaryDiagonalPropagator& exParticle)
{
  if (eta==0.) return {};
  // (X + X†)/i with X = η a† g(x)
  return interactionPicture<2>((1./1.i)*twoTimesRealPartOf(eta*(::mode::aDagOp(cutoff) % op(g,dim))),{exMode.spectrum,exParticle.spectrum});
}


InteractionPictureTerm<3> particlecavity::twoModes(size_t cutoff0, size_t cutoff1, size_t dim, dcomp chi, const ModeFunction& g,
                                                   const UnaryDiagonalPropagator& exMode0, const UnaryDiagonalPropagator& exMode1, const UnaryDiagonalPropagator& exParticle)
{
  if (chi==0.) return {};
  // (X + X†)/i with X = χ a₀† a₁ g(x)
  return interactionPicture<3>((1./1.i)*twoTimesRealPartOf(chi*(::mode::aDagOp(cutoff0) % ::mode::aOp(cutoff1) % op(g,dim))),
                               {exMode0.spectrum,exMode1.spectrum,exParticle.spectrum});
}


double particlecavity::etaEff(double uNot, double vClass)
{
  if (uNot*vClass<0) throw std::domain_error("particlecavity::etaEff: U0 and V of opposite signs");
  return (uNot<0 ? -1. : 1.)*std::sqrt(uNot*vClass);
}
