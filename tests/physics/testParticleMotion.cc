// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The motional degree of freedom on its own (#63): its operators and what it streams against their definitions with
// dense matrices, a free wave packet against its closed formulas, and a wave packet in a lattice against the
// evolution with the dense Hamiltonian and against the harmonic oscillation of the well.
// In the interaction picture, where the kinetic energy is in the exact propagator, and in the Schrödinger picture.
#include "Physics.h"

#include "Particle.h"

#include <catch2/catch_test_macros.hpp>

using namespace physics;
using particle::Spatial, particle::ModeFunction, particle::expINKX, particle::cosNKX, particle::sinNKX;

namespace {

constexpr double pi = std::numbers::pi;

/// The values that Particle streams, from a density operator as a matrix: ⟨k⟩, ⟨k²⟩, ⟨x⟩, ⟨x²⟩
std::vector<double> particleValues(const CMatrix& rho)
{
  const size_t dim=rho.rows();
  const CMatrix K{momentum(dim)};
  return {expectation(rho,K).real(),expectation(rho,K*K).real(),expectation(rho,position(dim)).real(),expectation(rho,position(dim,2)).real()};
}

std::vector<double> streamed(const temporal_data_point auto& tdp) {std::vector<double> res; flatten(tdp,res); return res;}

double deviation(const std::vector<double>& a, const std::vector<double>& b)
{
  REQUIRE(a.size()==b.size());
  double res=0;
  for (size_t j=0; j<a.size(); ++j) res=std::max(res,std::abs(a[j]-b[j]));
  return res;
}

} // anonymous


TEST_CASE("Particle: the operator of a mode function, and the Hamiltonian, against the definition with dense matrices — #63", "[physics][particle][operators]")
{
  // The element of f(x) between two momenta is the Fourier coefficient of f at their difference. The reference takes
  // it from the values of the function by quadrature, and knows nothing of the algebra of the mode functions.
  const size_t dim=16;
  const Extents<1> extents{dim};

  const auto matrixOfOperator = [&] (const quantumoperator::MultiDiagonal<1>& a) {
    return matrixOf(extents,[&] (StateVector<1> psi) {StateVector<1> res{psi.extents,multiarray::zeroInit<dcomp>}; a(0.,psi,res.mutableView()); return res;});
  };

  const std::vector<std::pair<ModeFunction,std::function<dcomp(double)>>> functions{
    {sinNKX(1),[] (double x) {return dcomp{std::sin(x)};}},
    {sinNKX(2),[] (double x) {return dcomp{std::sin(2*x)};}},
    {cosNKX(3),[] (double x) {return dcomp{std::cos(3*x)};}},
    {expINKX(1),[] (double x) {return std::exp(dcomp{0.,x});}},
    {expINKX(-2),[] (double x) {return std::exp(dcomp{0.,-2*x});}},
    {absSqr(sinNKX(2)),[] (double x) {return dcomp{sqr(std::sin(2*x))};}},
    {conj(expINKX(1))*cosNKX(2),[] (double x) {return std::exp(dcomp{0.,-x})*std::cos(2*x);}},
    {sinNKX(1)*cosNKX(1),[] (double x) {return dcomp{std::sin(x)*std::cos(x)};}}};

  size_t n=0;
  for (const auto& [f,values] : functions) {
    CAPTURE(n++);
    CHECK(largest(matrixOfOperator(particle::op(f,dim))-multiplicationOperator(dim,values))<1e-13);
  }

  // H/i = −i(ω_rec k² + V|f(x)|²), with the momenta −8 … 7
  const double omrec=.7, vClass=-12.;
  const CMatrix K{momentum(dim)}, H{omrec*K*K+vClass*multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::cos(2*x))};})};
  CHECK(largest(H-H.adjoint())<1e-13);
  CHECK(largest(matrixOfOperator(particle::hamiltonian(Spatial{4},omrec,vClass,cosNKX(2)))-H/dcomp{0.,1.})<1e-12);
}


TEST_CASE("Particle: the moments of momentum and position that it streams, of a pure state and of a mixed one — #63", "[physics][particle]")
{
  for (size_t fin : {3uz,5uz}) {
    const Spatial space{fin};
    const size_t dim=space.dimension();
    const particle::ExpectationValues ev{space};

    // states without any symmetry
    StateVector<1> psi({dim},multiarray::zeroInit<dcomp>), phi({dim},multiarray::zeroInit<dcomp>);
    for (size_t j=0; j<dim; ++j) {psi(j)=std::polar(1./(1.+.3*j),.37*j*j); phi(j)=std::polar(1.+std::sin(1.7*j),-.9*j+.05*j*j);}
    renorm(psi); renorm(phi);

    const CVector a{amplitudes(psi)}, b{amplitudes(phi)};
    const CMatrix pure{a*a.adjoint()}, mixed{.3*a*a.adjoint()+.7*b*b.adjoint()};

    CAPTURE(fin);
    CHECK(deviation(streamed(ev(LDO<StateVector,1>{psi.constView()})),particleValues(pure))<1e-12);
    const DensityOperator<1> rho{densityOperator<1>({dim},mixed)};
    CHECK(deviation(streamed(ev(LDO<DensityOperator,1>{rho.constView()})),particleValues(mixed))<1e-12);
  }

  // the position grid is that of Particle: a wave packet is where it was put
  const Spatial space{6};
  const StateVector<1> packet{particle::wavePacket(space,-1.1,3.,.3)};
  const CVector c{amplitudes(packet)};
  const std::vector<double> values{particleValues(c*c.adjoint())};
  CHECK(std::abs(values[0]-3.)<1e-10);
  CHECK(std::abs(values[2]+1.1)<1e-10);
  CHECK(std::abs(values[3]-values[2]*values[2]-.09)<1e-10);
}


TEST_CASE("Particle: a free wave packet moves at 2ω_rec k₀ and spreads, in every picture — #63, #103", "[physics][particle][picture]")
{
  // ⟨x⟩ = x₀ + 2ω_rec k₀ t, the variance of x is σ² + (ω_rec t/σ)², and the momentum doesn’t change (v2’s test VII).
  // In the interaction picture the propagator has all of it, and the ODE engine nothing.
  const Spatial space{6};
  const double omrec=1., x0=-.5*pi, k0=6., sig=.25;

  const auto expected = [&] (double t) {
    const double x=x0+2*omrec*k0*t;
    return std::vector<double>{k0,k0*k0+1/(4*sig*sig),x,x*x+sig*sig+sqr(omrec*t/sig)};
  };

  for (Picture picture : pictures) {
    const auto [dim,ha,li,ev,ex,descr]=particle::make(space,omrec,0.,ModeFunction{},json::object{},picture);
    CAPTURE(pictureName(picture));
    CHECK(li.empty());

    // the Schrödinger equation: without jump operators there is no quantum-jump trajectory
    const Evolved e{evolveClosed<1>(ha,ev,ex,particle::wavePacket(space,x0,k0,sig),DeterministicRun{.08,.01})};
    REQUIRE(e.times.size()==9);

    double deviationFromFormulas=0;
    for (size_t k=0; k<e.times.size(); ++k) deviationFromFormulas=std::max(deviationFromFormulas,deviation(e.values[k],expected(e.times[k])));
    CAPTURE(deviationFromFormulas);
    CHECK(deviationFromFormulas<1e-7);
    CHECK(std::abs(e.normSqr-1.)<1e-9);
  }
}


TEST_CASE("Particle in a lattice: the wave packet of a well’s ground state, displaced, oscillates at 2√(|V|ω_rec) — #63, #103", "[physics][particle][picture]")
{
  // The potential V cos²(Kx) with V < 0 has a minimum at x = 0, where it is |V|x². With the kinetic energy ω_rec k²
  // that is a harmonic oscillator of the frequency 2√(|V|ω_rec), whose displaced ground state keeps its shape:
  // ⟨x⟩ = x₁ cos ωt and ⟨k⟩ = −(ω/2ω_rec) x₁ sin ωt (v2’s test VIII).
  const Spatial space{6};
  const double omrec=1., x1=.02*pi;

  // The well is harmonic to the extent that the packet is narrow and its excursion small: sin²x = x² − x⁴/3 + …
  // lowers the frequency, to first order by σ² + x₁²/4 of it, where σ² = ½√(ω_rec/|V|) is the variance of the position
  // in the ground state (the quantum part) and x₁²/4 what a classical particle of that amplitude has.
  // Returns the largest deviation of ⟨x⟩ and ⟨k⟩ over two periods, in units of their amplitudes, from the oscillation
  // at the harmonic frequency, and from that at the frequency with the first-order correction
  const auto fromHarmonic = [&] (double vClass, Picture picture, bool againstDense) {
    const double sig=particle::groundStateWidth(omrec,vClass), harmonic=2*std::sqrt(std::abs(vClass)*omrec), T=2*2*pi/harmonic;
    const auto [dim,ha,li,ev,ex,descr]=particle::make(space,omrec,vClass,cosNKX(1),json::object{},picture);
    const StateVector<1> psi{particle::wavePacket(space,x1,0.,sig)};

    const Evolved e{evolveClosed<1>(ha,ev,ex,StateVector<1>{copy(psi)},DeterministicRun{T,T/40})};

    if (againstDense) {
      // the same evolution with the dense Hamiltonian, built from the definitions: to the tolerance of the ODE engine
      const CMatrix K{momentum(dim)}, H{omrec*K*K+vClass*multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::cos(x))};})};
      const auto states{closedEvolution(H,amplitudes(psi),e.times)};
      double deviationFromDense=0;
      for (size_t k=0; k<e.times.size(); ++k) deviationFromDense=std::max(deviationFromDense,deviation(e.values[k],particleValues(states[k]*states[k].adjoint())));
      CAPTURE(pictureName(picture),vClass,deviationFromDense);
      CHECK(deviationFromDense<1e-6);
      CHECK(std::abs(e.normSqr-1.)<1e-7); // the norm is conserved to the tolerance of the ODE engine: nothing renormalizes
    }

    const auto from = [&] (double omega) {
      double res=0;
      for (size_t k=0; k<e.times.size(); ++k)
        res=std::max({res,std::abs(e.values[k][2]-x1*std::cos(omega*e.times[k]))/x1,std::abs(e.values[k][0]+omega/(2*omrec)*x1*std::sin(omega*e.times[k]))/(omega/(2*omrec)*x1)});
      return res;
    };
    return std::pair{from(harmonic),from(harmonic*(1-sig*sig-x1*x1/4))};
  };

  // At the harmonic frequency the phase is off by 4π σ² after two periods: 0.31 for σ² = 0.025, and half of that in a
  // lattice four times as deep. With the first-order correction of the frequency, what is left is of second order
  // (the particle has no decay, so the interaction picture and its unitary part are the same for it)
  double shallow=0, shallowCorrected=0;
  for (Picture picture : {Picture::schrödinger,Picture::interaction}) std::tie(shallow,shallowCorrected)=fromHarmonic(-400.,picture,true);
  const auto [deep,deepCorrected]=fromHarmonic(-1600.,Picture::interaction,false);
  CAPTURE(shallow,deep,shallowCorrected,deepCorrected);
  CHECK(shallow<.4);
  CHECK(deep<.6*shallow);
  CHECK(deep>.4*shallow);
  CHECK(shallowCorrected<.1*shallow);
  CHECK(deepCorrected<.1*deep);
}


TEST_CASE("Particle in a lattice: tunnelling between the two wells of the ring, at the splitting of the lowest band — #63, #103", "[physics][particle][picture]")
{
  // V sin²(Kx) with V > 0 has its minima at x = 0 and at x = ±π, which are one point of the ring: two wells. The
  // ground state of a well is, nearly, the sum or the difference of the two lowest states of the lattice, which
  // tunnelling splits by Δ: the particle is in the other well after the time π/Δ, and back after 2π/Δ (v2’s test
  // XII, which compared with a stored Wannier calculation; here Δ is from the dense Hamiltonian).
  const Spatial space{4};
  const size_t dim=space.dimension();
  const double omrec=1., vClass=10.;

  const CMatrix K{momentum(dim)}, H{omrec*K*K+vClass*multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::sin(x))};})};
  const Eigen::SelfAdjointEigenSolver<CMatrix> eigen{H};
  const double splitting=eigen.eigenvalues()(1)-eigen.eigenvalues()(0), gap=eigen.eigenvalues()(2)-eigen.eigenvalues()(1);
  CAPTURE(splitting,gap);
  CHECK(gap>30*splitting); // the lowest band is far below the next one

  const StateVector<1> psi{particle::wavePacket(space,0.,0.,particle::groundStateWidth(omrec,vClass))};
  const double halfPeriod=pi/splitting;

  for (Picture picture : {Picture::schrödinger,Picture::interaction}) {
    const auto [d,ha,li,ev,ex,descr]=particle::make(space,omrec,vClass,sinNKX(1),json::object{},picture);
    const Evolved e{evolveClosed<1>(ha,ev,ex,StateVector<1>{copy(psi)},DeterministicRun{2*halfPeriod,halfPeriod/10})}; // there and back
    REQUIRE(e.times.size()==21);

    // against the evolution with the dense Hamiltonian
    const auto states{closedEvolution(H,amplitudes(psi),e.times)};
    double deviationFromDense=0;
    for (size_t k=0; k<e.times.size(); ++k) deviationFromDense=std::max(deviationFromDense,deviation(e.values[k],particleValues(states[k]*states[k].adjoint())));

    // ⟨x²⟩ is the square of the width in the well at 0, and nearly π² in the other one: its excess goes as the
    // probability of the other well, sin²(Δt/2). The state is not exactly of the lowest band, hence the tolerance
    const double there=e.values[10][3]-e.values[0][3];
    double deviationFromTunnelling=0;
    for (size_t k=0; k<e.times.size(); ++k)
      deviationFromTunnelling=std::max(deviationFromTunnelling,std::abs((e.values[k][3]-e.values[0][3])/there-sqr(std::sin(splitting*e.times[k]/2))));

    CAPTURE(pictureName(picture),deviationFromDense,deviationFromTunnelling,there);
    CHECK(deviationFromDense<1e-6);
    CHECK(there>6.); // it does get there: π² less the width of the well
    CHECK(deviationFromTunnelling<.05);
  }
}
