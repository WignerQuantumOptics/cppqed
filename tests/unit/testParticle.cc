// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The motional degree of freedom (#63): the grids, the algebra of the mode functions, their operators on the momentum
// grid, the parameters, and the initial conditions.
#include "Particle.h"
#include "ParticleCavity.h"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <numbers>
#include <sstream>

using namespace cppqedutils; using namespace quantumdata; using namespace quantumdynamics;
using particle::Spatial, particle::ModeFunction, particle::ModeFunctionType, particle::expINKX, particle::cosNKX, particle::sinNKX, particle::op;

namespace {

constexpr double tol = 1e-13;
constexpr double pi = std::numbers::pi;

/// The oracle: probe with unit vectors
CMatrix densify(const quantumoperator::MultiDiagonal<1>& md, size_t dim)
{
  CMatrix res{CMatrix::Zero(dim,dim)};
  for (size_t k=0; k<dim; ++k) {
    StateVector<1> psi{{dim},multiarray::zeroInit<dcomp>}, dpsidt{{dim},multiarray::zeroInit<dcomp>};
    psi(k)=1.;
    md(0.,psi,dpsidt.mutableView());
    for (size_t i=0; i<dim; ++i) res(i,k)=dpsidt(i);
  }
  return res;
}

/// The coefficient of e^{inKx} in f, zero if it has none
dcomp coefficient(const ModeFunction& f, ptrdiff_t n)
{
  const auto it=f.coefficients().find(n);
  return it==f.coefficients().end() ? dcomp{0.} : it->second;
}

/// The values streamed by the particle: ⟨k⟩, ⟨k²⟩, ⟨x⟩, ⟨x²⟩
std::array<double,4> moments(const Spatial& space, const StateVector<1>& psi)
{
  const auto tdp{particle::ExpectationValues{space}(LDO<StateVector,1>{psi.constView()})};
  return {hana::at_c<0>(tdp).value,hana::at_c<1>(tdp).value,hana::at_c<2>(tdp).value,hana::at_c<3>(tdp).value};
}

dcomp overlap(const StateVector<1>& a, const StateVector<1>& b)
{
  dcomp res=0;
  for (size_t j=0; j<a.extents[0]; ++j) res+=std::conj(a(j))*b(j);
  return res;
}

} // anonymous


TEST_CASE("Particle: the momentum grid and the position grid of the ring that belongs to it — #63", "[particle]")
{
  const Spatial space{3};
  CHECK(space.dimension()==8);
  CHECK(space.k(0)==-4.); CHECK(space.k(4)==0.); CHECK(space.k(7)==3.);
  CHECK(std::abs(space.x(0)+pi)<tol); CHECK(std::abs(space.x(4))<tol); CHECK(std::abs(space.x(7)-.75*pi)<tol);

  // a finer momentum grid is a longer ring
  const Spatial finer{3,.5};
  CHECK(finer.k(0)==-2.); CHECK(finer.k(7)==1.5);
  CHECK(std::abs(finer.x(0)+2*pi)<tol);
  CHECK(std::abs(finer.deltaX()*finer.deltaK-2*pi/8)<tol);
}


TEST_CASE("Mode functions: the algebra is that of the functions, with wavenumbers that add — #63", "[particle][modefunction]")
{
  // the values
  for (double x : {-2.3,0.,.4,1.9}) {
    CHECK(std::abs(expINKX(2)(x)-std::exp(dcomp{0.,2*x}))<tol);
    CHECK(std::abs(cosNKX(1)(x)-std::cos(x))<tol);
    CHECK(std::abs(sinNKX(3)(x)-std::sin(3*x))<tol);
    CHECK(std::abs((sinNKX(1)*cosNKX(2))(x)-std::sin(x)*std::cos(2*x))<tol);
    CHECK(std::abs(conj(expINKX(1)*sinNKX(2))(x)-std::conj(std::exp(dcomp{0.,x})*std::sin(2*x)))<tol);
    CHECK(std::abs((dcomp{0.,2.}*cosNKX(1)+sinNKX(1))(x)-(dcomp{0.,2.}*std::cos(x)+std::sin(x)))<tol);
  }

  // what v2 had a table for, and only for equal wavenumbers
  const ModeFunction cosSqr{cosNKX(1)*cosNKX(1)}, sinSqr{absSqr(sinNKX(1))};
  CHECK(cosSqr.coefficients().size()==3);
  CHECK(std::abs(coefficient(cosSqr,0)-.5)<tol); CHECK(std::abs(coefficient(cosSqr,2)-.25)<tol); CHECK(std::abs(coefficient(cosSqr,-2)-.25)<tol);
  CHECK(std::abs(coefficient(sinSqr,0)-.5)<tol); CHECK(std::abs(coefficient(sinSqr,2)+.25)<tol);

  const ModeFunction one{cosSqr+sinSqr}; // the terms at ±2K cancel, and are gone
  CHECK(one.coefficients().size()==1);
  CHECK(std::abs(coefficient(one,0)-1.)<tol);

  CHECK(absSqr(expINKX(3)).coefficients().size()==1); // a running wave has the same intensity everywhere
  CHECK(std::abs(coefficient(sinNKX(1)*cosNKX(1),2)-dcomp{0.,-.25})<tol); // ½ sin 2Kx
  CHECK(std::abs(coefficient(conj(expINKX(1))*sinNKX(2),1)-dcomp{0.,-.5})<tol); // different wavenumbers: e^{−iKx} sin 2Kx
  CHECK(std::abs(coefficient(conj(expINKX(1))*sinNKX(2),-3)-dcomp{0.,.5})<tol);

  // by name, as parameters have them
  CHECK(std::abs(particle::modeFunction(ModeFunctionType::sin,2)(.7)-std::sin(1.4))<tol);
  CHECK(std::abs(particle::modeFunction(ModeFunctionType::cos,2)(.7)-std::cos(1.4))<tol);
  CHECK(std::abs(particle::modeFunction(ModeFunctionType::plus,2)(.7)-std::exp(dcomp{0.,1.4}))<tol);
  CHECK(std::abs(particle::modeFunction(ModeFunctionType::minus,2)(.7)-std::exp(dcomp{0.,-1.4}))<tol);
}


TEST_CASE("Mode functions on the momentum grid: e^{inKx} raises the momentum by n, on a lower diagonal — #63", "[particle][modefunction][operators]")
{
  const size_t dim=8;

  // e^{iKx}|k_j⟩ = |k_{j+1}⟩, and the last state is taken off the grid
  const CMatrix raise{densify(op(expINKX(1),dim),dim)};
  for (size_t j=0; j<dim; ++j) for (size_t i=0; i<dim; ++i) CHECK(raise(i,j)==(i==j+1 ? 1. : 0.));
  CHECK(op(expINKX(1),dim).diagonals.begin()->first[0]==-1);

  // sin Kx = (e^{iKx} − e^{−iKx})/2i has the sign of that: with the other diagonal it would be −sin Kx
  CHECK((densify(op(sinNKX(1),dim),dim)-(raise-raise.adjoint())/dcomp{0.,2.}).norm()<tol);
  CHECK((densify(op(cosNKX(1),dim),dim)-(raise+raise.adjoint())/2.).norm()<tol);
  CHECK((densify(op(expINKX(-2),dim),dim)-raise.adjoint()*raise.adjoint()).norm()<tol);

  // a wavenumber that the grid cannot hold gives nothing
  CHECK(op(expINKX(8),dim).diagonals.empty());
}


TEST_CASE("The square of the truncated cos Kx is not the truncation of cos² Kx: the Hamiltonians mean the function — #63", "[particle][modefunction][operators]")
{
  // The finding of the review of 2026-11-10, for a grid of 8 points and the wavenumber 2. The operator of the
  // function has ½ all along its main diagonal. The product of the two operators has ¼ on the two outermost states
  // of either end: one of the two paths, out of the grid and back, is missing.
  const size_t dim=8;
  const CMatrix ofTheFunction{densify(op(cosNKX(2)*cosNKX(2),dim),dim)}, ofTheOperators{densify(op(cosNKX(2),dim)*op(cosNKX(2),dim),dim)};

  for (size_t j=0; j<dim; ++j) {
    CAPTURE(j);
    CHECK(std::abs(ofTheFunction(j,j)-.5)<tol);
    CHECK(std::abs(ofTheOperators(j,j)-(j<2 || j>=dim-2 ? .25 : .5))<tol);
  }
  // off the main diagonal the two are the same: ¼ at ±4
  CMatrix difference{ofTheFunction-ofTheOperators};
  for (size_t j=0; j<dim; ++j) difference(j,j)=0.;
  CHECK(difference.norm()<tol);

  // the potential of the particle is that of the function
  const CMatrix H{densify(particle::hamiltonian(Spatial{3},0.,1.,cosNKX(2)),dim)}; // V = 1, no kinetic energy: H/i
  CHECK((H-ofTheFunction/dcomp{0.,1.}).norm()<tol);
}


TEST_CASE("Particle: the parameters, with a mode function by its name — #63", "[particle][pars]")
{
  auto op=optionParser();
  particle::Pars pp{op,"p"};
  particlecavity::Pars pc{op};

  CHECK(pp.fin==6); CHECK(pp.vClass==0.); CHECK(pp.modePart==ModeFunctionType::sin); CHECK(pc.modeCav==ModeFunctionType::sin); CHECK(pc.etaeff==0.);

  const char* const argv[]{"test","--finp","5","--omrecp","0.5","--vClassp","-20","--modePartp","cos","--kPartp","2","--x0p","0.25","--sigp","0","--modeCav","minus","--kCav","3","--Unot","-2.5"};
  parse(op,std::size(argv),argv);

  CHECK(pp.fin==5); CHECK(pp.modePart==ModeFunctionType::cos); CHECK(pp.kPart==2); CHECK(pc.modeCav==ModeFunctionType::minus); CHECK(pc.kCav==3); CHECK(pc.uNot==-2.5);

  // the initial condition is not part of the description
  CHECK(json::serialize(pp.jsonize())==R"({"######":"Particle","fin":5,"omrec":5E-1,"vClass":-2E1,"kPart":2,"modePart":"cos","picture":"IP"})");
  CHECK(json::serialize(pc.jsonize())==R"({"######":"ParticleCavity","Unot":-2.5E0,"kCav":3,"modeCav":"minus","etaeff":0E0})");

  const auto [dim,ha,li,ev,ex,descr]=particle::make(pp);
  CHECK(dim==32);
  CHECK(li.empty());
  CHECK(ex.spectrum.size()==32);

  // a width of zero means that of the ground state of a well, here of the potential −20 cos²(2Kx); the packet is at x0 = π/4
  const Spatial space{5};
  const StateVector<1> psi{particle::init(pp)};
  const double sig=particle::groundStateWidth(.5,-20.,2);
  CHECK(std::abs(sig-std::pow(.5/80.,.25)/std::sqrt(2.))<tol);
  CHECK(std::abs(overlap(psi,particle::wavePacket(space,pi/4,0.,sig))-1.)<1e-12);

  // a name that is no mode function stops the parsing
  std::istringstream is{"tan"};
  ModeFunctionType type{};
  is>>type;
  CHECK(is.fail());

  CHECK_THROWS_AS(particle::groundStateWidth(1.,0.),std::invalid_argument);
  CHECK_THROWS_AS(particle::wavePacket(space,0.,0.,0.),std::invalid_argument);
  CHECK_THROWS_AS(particlecavity::etaEff(-1.,2.),std::domain_error);
  CHECK(std::abs(particlecavity::etaEff(-2.,-8.)+4.)<tol);
}


TEST_CASE("Particle: a wave packet has the position, the momentum and the widths it was asked for; oscillator states — #63", "[particle]")
{
  const Spatial space{7}; // momenta from −64 to 63
  const double x0=.7, k0=5., sig=.2;

  const StateVector<1> psi{particle::wavePacket(space,x0,k0,sig)};
  CHECK(std::abs(normSqr(psi)-1.)<tol);

  const auto [k,kk,x,xx]=moments(space,psi);
  CHECK(std::abs(k-k0)<1e-10);
  CHECK(std::abs(kk-k*k-1/(4*sig*sig))<1e-10); // the product of the two widths is ½
  CHECK(std::abs(x-x0)<1e-10);
  CHECK(std::abs(xx-x*x-sig*sig)<1e-10);

  // the states of a harmonic oscillator whose ground state has that width: orthonormal, centred, of the widths (2n+1)σ²
  std::vector<StateVector<1>> ho;
  for (size_t n=0; n<4; ++n) ho.push_back(particle::hoState(space,n,x0,sig));
  CHECK(std::abs(std::abs(overlap(ho[0],particle::wavePacket(space,x0,0.,sig)))-1.)<1e-12);
  for (size_t m=0; m<4; ++m) for (size_t n=0; n<4; ++n) {
    CAPTURE(m,n);
    CHECK(std::abs(overlap(ho[m],ho[n])-(m==n ? 1. : 0.))<1e-10);
  }
  for (size_t n=0; n<4; ++n) {
    const auto [kn,kkn,xn,xxn]=moments(space,ho[n]);
    CAPTURE(n);
    CHECK(std::abs(kn)<1e-10);
    CHECK(std::abs(xn-x0)<1e-9);
    CHECK(std::abs(xxn-xn*xn-(2*n+1.)*sig*sig)<1e-9);
    CHECK(std::abs(kkn-(2*n+1.)/(4*sig*sig))<1e-9);
  }
}
