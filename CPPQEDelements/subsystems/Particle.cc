// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#include "Particle.h"

#include <boost/math/special_functions/hermite.hpp>

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>


using namespace cppqedutils; using namespace quantumdynamics;

namespace md = ::quantumoperator::multidiagonal;


particle::ModeFunction particle::expINKX(ptrdiff_t n) {return ModeFunction{{{n,1.}}};}

particle::ModeFunction particle::cosNKX(ptrdiff_t n) {return .5*(expINKX(n)+expINKX(-n));}

particle::ModeFunction particle::sinNKX(ptrdiff_t n) {return dcomp{0.,-.5}*(expINKX(n)+(-1.)*expINKX(-n));} // (e^{inKx} − e^{−inKx})/2i


particle::ModeFunction particle::modeFunction(ModeFunctionType type, size_t n)
{
  switch (type) {
    case ModeFunctionType::sin  : return sinNKX(ptrdiff_t(n));
    case ModeFunctionType::cos  : return cosNKX(ptrdiff_t(n));
    case ModeFunctionType::plus : return expINKX(ptrdiff_t(n));
    case ModeFunctionType::minus: return expINKX(-ptrdiff_t(n));
  }
  throw std::logic_error("particle::modeFunction: unknown type");
}


std::istream& particle::operator>>(std::istream& is, ModeFunctionType& type)
{
  std::string name;
  if (is>>name) {
    if (name=="sin") type=ModeFunctionType::sin;
    else if (name=="cos") type=ModeFunctionType::cos;
    else if (name=="plus") type=ModeFunctionType::plus;
    else if (name=="minus") type=ModeFunctionType::minus;
    else is.setstate(std::ios_base::failbit);
  }
  return is;
}


std::ostream& particle::operator<<(std::ostream& os, ModeFunctionType type)
{
  switch (type) {
    case ModeFunctionType::sin  : return os<<"sin";
    case ModeFunctionType::cos  : return os<<"cos";
    case ModeFunctionType::plus : return os<<"plus";
    case ModeFunctionType::minus: return os<<"minus";
  }
  return os;
}


void particle::tag_invoke(json::value_from_tag, json::value& jv, ModeFunctionType type)
{
  jv=type==ModeFunctionType::sin ? "sin" : type==ModeFunctionType::cos ? "cos" : type==ModeFunctionType::plus ? "plus" : "minus";
}


particle::MultiDiagonal particle::op(const ModeFunction& f, size_t dim)
{
  MultiDiagonal res;
  for (const auto& [n,c] : f.coefficients()) {
    const size_t shift=size_t(n<0 ? -n : n);
    if (shift<dim) res+=md::diagonal(-n,std::vector<dcomp>(dim-shift,c));
  }
  return res;
}


particle::MultiDiagonal particle::hamiltonian(const Spatial& space, double omrec, double vClass, const ModeFunction& f)
{
  const size_t dim=space.dimension();

  std::vector<dcomp> kinetic(dim);
  for (size_t j=0; j<dim; ++j) kinetic[j]=dcomp{0.,-omrec*sqr(space.k(j))}; // (ω_rec k²)/i

  MultiDiagonal ham{md::diagonal(0,std::move(kinetic))};
  if (vClass) ham+=(vClass/1.i)*op(absSqr(f),dim);

  return ham;
}


particle::ExpectationValues::ExpectationValues(const Spatial& space)
  : k_(space.dimension()), weightX_(space.dimension()), weightXX_(space.dimension())
{
  const size_t dim=space.dimension();
  for (size_t j=0; j<dim; ++j) k_[j]=space.k(j);
  for (size_t d=0; d<dim; ++d) {
    dcomp x=0, xx=0;
    for (size_t j=0; j<dim; ++j) {
      const dcomp phase{std::exp(dcomp{0.,double(d)*space.deltaK*space.x(j)})};
      x+=space.x(j)*phase; xx+=sqr(space.x(j))*phase;
    }
    weightX_[d]=x/double(dim); weightXX_[d]=xx/double(dim);
  }
}


StateVector<1> particle::wavePacket(const Spatial& space, double x0, double k0, double sig)
{
  if (!(sig>0)) throw std::invalid_argument("particle::wavePacket: the width has to be positive");

  // The Fourier transform of exp(−(x−x0)²/(4σ²) + ik0x): a Gaussian of variance 1/(4σ²) around k0, with the phase of the position
  StateVector<1> res({space.dimension()},noInit);
  for (size_t j=0; j<space.dimension(); ++j) {
    const double k=space.k(j)-k0;
    res(j)=std::exp(dcomp{-sqr(sig*k),-k*x0});
  }
  renorm(res);
  return res;
}


StateVector<1> particle::hoState(const Spatial& space, size_t n, double x0, double sig)
{
  if (!(sig>0)) throw std::invalid_argument("particle::hoState: the width has to be positive");

  // In position the n-th state is H_n(ξ) e^{−ξ²/2} with ξ = (x−x0)/s, where s = √2 σ for a ground state of the
  // variance σ². Its Fourier transform is (−i)^n H_n(ks) e^{−(ks)²/2}, with the phase of the position
  const double s=std::sqrt(2.)*sig;
  const dcomp phase{std::array<dcomp,4>{dcomp{1.,0.},dcomp{0.,-1.},dcomp{-1.,0.},dcomp{0.,1.}}[n%4]}; // (−i)^n

  StateVector<1> res({space.dimension()},noInit);
  for (size_t j=0; j<space.dimension(); ++j) {
    const double k=space.k(j);
    res(j)=phase*boost::math::hermite(unsigned(n),k*s)*std::exp(dcomp{-sqr(k*s)/2,-k*x0});
  }
  renorm(res);
  return res;
}


double particle::groundStateWidth(double omrec, double vClass, size_t n)
{
  if (!vClass || !n) throw std::invalid_argument("particle::groundStateWidth: there is no potential");
  return std::pow(omrec/(std::abs(vClass)*sqr(double(n))),.25)/std::sqrt(2.);
}


StateVector<1> particle::init(const Pars& p)
{
  const Spatial space{p.fin};
  const double x0=std::numbers::pi*p.x0, sig=p.sig ? p.sig : groundStateWidth(p.omrec,p.vClass,p.kPart);
  return p.hoInitn<0 ? wavePacket(space,x0,p.k0,sig) : hoState(space,size_t(p.hoInitn),x0,sig);
}
