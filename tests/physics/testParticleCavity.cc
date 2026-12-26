// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// A moving particle and the modes of a cavity (#63): the two sides of the dispersive coupling U₀ a†a |f(x)|², the
// particle as a source of the field, and two modes that it couples.
// - The photons are a potential for the particle: with n of them, a lattice of the depth U₀n.
// - The particle is a source and a shift for the field: a heavy atom that moves along a mode function, which the
//   field of a lossy cavity follows (v2’s test IX, never ported), with the mode functions sin Kx, sin 2Kx, cos Kx and
//   the two running waves, which tell the sign of a momentum kick.
// - An atom at rest couples the two modes of a cavity: two linear equations for their amplitudes (v2’s test XI).
// - With every term at once, and losses: the average of trajectories, and Master, against the dense master equation.
#include "Physics.h"

#include "Composite.h"
#include "Mode.h"
#include "ParticleCavity.h"

#include <catch2/catch_test_macros.hpp>

using namespace physics;
using particle::Spatial, particle::ModeFunction, particle::expINKX, particle::cosNKX, particle::sinNKX;

namespace {

constexpr double pi = std::numbers::pi;

template <size_t RANK>
void append(Liouvillian<RANK>& li, Liouvillian<RANK>&& more) {for (auto& l : more) li.push_back(std::move(l));}

double deviation(const std::vector<std::vector<double>>& values, const std::vector<std::vector<double>>& reference)
{
  REQUIRE(values.size()==reference.size());
  double res=0;
  for (size_t k=0; k<values.size(); ++k) {
    REQUIRE(values[k].size()==reference[k].size());
    for (size_t j=0; j<values[k].size(); ++j) res=std::max(res,std::abs(values[k][j]-reference[k][j]));
  }
  return res;
}

/// The values streamed by Mode: ⟨n⟩, ⟨n²⟩ and ⟨a⟩
std::vector<double> modeValues(const CMatrix& rho, const CMatrix& a)
{
  const CMatrix n{a.adjoint()*a};
  const dcomp alpha{expectation(rho,a)};
  return {expectation(rho,n).real(),expectation(rho,n*n).real(),alpha.real(),alpha.imag()};
}

/// The values streamed by Particle on the given axis of a system: ⟨k⟩, ⟨k²⟩, ⟨x⟩, ⟨x²⟩
std::vector<double> particleValues(const CMatrix& rho, const std::vector<size_t>& dims, size_t axis)
{
  const size_t dim=dims[axis];
  const CMatrix K{onAxis(dims,axis,momentum(dim))};
  return {expectation(rho,K).real(),expectation(rho,K*K).real(),
          expectation(rho,onAxis(dims,axis,position(dim))).real(),expectation(rho,onAxis(dims,axis,position(dim,2))).real()};
}

} // anonymous


TEST_CASE("A particle in a cavity with n photons: a lattice of the depth U₀n, as that of a classical field — #63", "[physics][particle][particlecavity][picture]")
{
  // One side of U₀ a†a cos²(Kx): the photon number is conserved, and with n photons the particle is in the potential
  // U₀n cos²(Kx). So it does what it does alone in a classical field of that depth, to the tolerance of the ODE
  // engine, and oscillates in a well at 2√(|U₀|n ω_rec), the √n of the photons.
  const size_t cutoff=4;
  const Spatial space{6};
  const double omrec=1., uNot=-400., x1=.02*pi, deltaM=-3.;

  for (auto [n,pictureM,pictureP] : {std::tuple{1uz,Picture::interaction,Picture::interaction},std::tuple{3uz,Picture::schrödinger,Picture::unitaryInteraction}}) {
    const double depth=uNot*n, sig=particle::groundStateWidth(omrec,depth), omega=2*std::sqrt(std::abs(depth)*omrec), T=2*pi/omega; // a period
    const DeterministicRun r{T,T/20};

    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,0.,0.,0.,json::object{},pictureM);
    const auto [dimP,haP,liP,evP,exP,descrP]=particle::make(space,omrec,0.,ModeFunction{},json::object{},pictureP);

    StateVector<2> psi{mode::fock(n,cutoff) % particle::wavePacket(space,x1,0.,sig)};

    Broadcaster<2,0> bM{psi.extents};
    Broadcaster<2,1> bP{psi.extents};
    const auto ha{hana::make_tuple(bM(haM),bP(haP),particlecavity::dispersive(cutoff,space.dimension(),uNot,cosNKX(1),exM,exP))};
    const auto ev{hana::make_tuple(bM(evM),bP(evP))};
    const auto ex{hana::make_tuple(bM(exM),bP(exP))};

    const Evolved inCavity{evolveClosed<2>(ha,ev,ex,std::move(psi),r)};

    // the same particle alone in the classical field
    const auto [dimC,haC,liC,evC,exC,descrC]=particle::make(space,omrec,depth,cosNKX(1),json::object{},pictureP);
    const Evolved alone{evolveClosed<1>(haC,evC,exC,particle::wavePacket(space,x1,0.,sig),r)};

    double fromClassical=0, fromHarmonic=0, photons=0;
    for (size_t k=0; k<alone.times.size(); ++k) {
      for (size_t j=0; j<4; ++j) fromClassical=std::max(fromClassical,std::abs(inCavity.values[k][4+j]-alone.values[k][j]));
      // the frequency of the well, lowered to first order by its anharmonicity (cf. the test of the particle in a lattice)
      fromHarmonic=std::max(fromHarmonic,std::abs(inCavity.values[k][6]-x1*std::cos(omega*(1-sig*sig-x1*x1/4)*alone.times[k]))/x1);
      photons=std::max(photons,std::abs(inCavity.values[k][0]-n));
    }
    CAPTURE(n,pictureName(pictureM),pictureName(pictureP),fromClassical,fromHarmonic,photons);
    CHECK(fromClassical<1e-6);
    CHECK(fromHarmonic<1e-2);
    CHECK(photons<1e-7);
  }
}


TEST_CASE("The field of a lossy cavity follows a heavy atom that moves along a mode function, whose sign of the wavenumber shows — #63, #103", "[physics][particle][particlecavity][picture]")
{
  // The other side. The atom scatters a pump into the mode with the amplitude g(x) where it is, and ⟨a⟩ obeys
  // dα/dt = (iδ − κ)α − iη⟨g(x)⟩ exactly. A heavy atom moves at the velocity 2ω_rec k₀ whatever the field does to it,
  // and for its Gaussian wave packet ⟨e^{inKx}⟩ = e^{inK⟨x⟩} e^{−n²Var(x)/2}, with the variance of the free packet.
  // The reference integrates that equation. What it leaves out is the recoil: the few photons scattered change the
  // momentum of 44 by a fraction.
  // With a running wave the atom sees the pump Doppler-shifted, up or down with the sign of the wavenumber: e^{iKx}
  // on the other diagonal would be e^{−iKx}, which sin and cos could hide.
  const size_t cutoff=3; // for a field of |α|² < 0.01
  const Spatial space{7}; // momenta from −64
  const double omrec=1/88., k0=44., x0=-.4, sig=.25, velocity=2*omrec*k0, kappa=2., deltaM=-1., T=2*pi/velocity; // one wavelength at the velocity 1

  const auto position = [&] (double t) {return x0+velocity*t;};
  const auto variance = [&] (double t) {return sig*sig+sqr(omrec*t/sig);};

  struct Source {std::string name; ModeFunction g; std::function<dcomp(double,double)> average;}; // ⟨g⟩ from the position and the variance
  const std::vector<Source> sources{
    {"sin Kx",sinNKX(1),[] (double x, double v) {return dcomp{std::exp(-v/2)*std::sin(x)};}},
    {"sin 2Kx",sinNKX(2),[] (double x, double v) {return dcomp{std::exp(-2*v)*std::sin(2*x)};}},
    {"cos Kx",cosNKX(1),[] (double x, double v) {return dcomp{std::exp(-v/2)*std::cos(x)};}},
    {"e^{iKx}",expINKX(1),[] (double x, double v) {return std::exp(dcomp{-v/2,x});}},
    {"e^{-iKx}",expINKX(-1),[] (double x, double v) {return std::exp(dcomp{-v/2,-x});}}};

  // α at the given times from dα/dt = (iδ − κ − i shift(t))α + drive(t), by fourth-order Runge–Kutta
  const auto field = [&] (const std::vector<double>& times, const std::function<dcomp(double)>& drive, const std::function<double(double)>& shift) -> std::vector<dcomp> {
    const auto derivative = [&] (double t, dcomp alpha) {return dcomp{-kappa,deltaM-shift(t)}*alpha+drive(t);};
    std::vector<dcomp> res{0.};
    dcomp alpha=0.;
    for (size_t k=1; k<times.size(); ++k) {
      const size_t steps=100;
      const double h=(times[k]-times[k-1])/steps;
      for (size_t i=0; i<steps; ++i) {
        const double t=times[k-1]+i*h;
        const dcomp k1{derivative(t,alpha)}, k2{derivative(t+h/2,alpha+.5*h*k1)}, k3{derivative(t+h/2,alpha+.5*h*k2)}, k4{derivative(t+h,alpha+h*k3)};
        alpha+=(h/6)*(k1+2.*k2+2.*k3+k4);
      }
      res.push_back(alpha);
    }
    return res;
  };

  // The largest deviation of ⟨a⟩ along a trajectory from the reference, in units of the largest |⟨a⟩| of the trajectory, and that.
  // The reference gets the times of the trajectory
  const auto run = [&] (Picture picture, dcomp etaM, double uNot, const ModeFunction& f, dcomp eta, const ModeFunction& g,
                        const std::function<std::vector<dcomp>(const std::vector<double>&)>& reference) {
    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,0.,json::object{},picture);
    const auto [dimP,haP,liP,evP,exP,descrP]=particle::make(space,omrec,0.,ModeFunction{},json::object{},picture);

    StateVector<2> psi{mode::fock(0,cutoff) % particle::wavePacket(space,x0,k0,sig)};

    Broadcaster<2,0> bM{psi.extents};
    Broadcaster<2,1> bP{psi.extents};
    const auto ha{hana::make_tuple(bM(haM),bP(haP),particlecavity::dispersive(cutoff,space.dimension(),uNot,f,exM,exP),
                                   particlecavity::scattering(cutoff,space.dimension(),eta,g,exM,exP))};
    const auto li{bM(liM)};
    const auto ev{hana::make_tuple(bM(evM),bP(evP))};
    const auto ex{hana::make_tuple(bM(exM),bP(exP))};

    const Sampled s{sample<2>(ha,li,ev,ex,std::move(psi),Run{T,T/16,1e-8,1e-12})};
    const std::vector<dcomp> alpha{reference(s.times)};

    double res=0, scale=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      res=std::max(res,std::abs(dcomp{s.values[k][2],s.values[k][3]}-alpha[k]));
      scale=std::max(scale,std::abs(dcomp{s.values[k][2],s.values[k][3]}));
    }
    return std::pair{res/scale,scale};
  };

  const auto none = [] (double) {return 0.;};

  SECTION("the atom as a source, with each mode function") {
    const dcomp eta{.1,.15};
    std::vector<double> amplitudes;
    for (const Source& source : sources) {
      const auto [deviation,scale]=run(Picture::interaction,0.,0.,ModeFunction{},eta,source.g,[&] (const std::vector<double>& times) {
        return field(times,[&] (double t) {return -1i*eta*source.average(position(t),variance(t));},none);
      });
      CAPTURE(source.name,deviation,scale);
      CHECK(deviation<5e-3);
      CHECK(scale>.02); // there is a field to compare
      amplitudes.push_back(scale);
    }
    // the two running waves are shifted by ±Kv = ±1 from the mode, which is detuned by −1: one is on resonance
    // with the Doppler-shifted pump, the other two linewidths away
    CAPTURE(amplitudes[3],amplitudes[4]);
    CHECK(amplitudes[4]>1.2*amplitudes[3]);
  }

  SECTION("in every picture, and with half the pump: the recoil that the reference leaves out goes with its square") {
    const dcomp eta{.1,.15};
    const Source& source{sources[1]};
    const auto reference = [&] (dcomp e) {
      return [&,e] (const std::vector<double>& times) {return field(times,[&] (double t) {return -1i*e*source.average(position(t),variance(t));},none);};
    };

    double inIP=0;
    for (Picture picture : pictures) {
      const double deviation=run(picture,0.,0.,ModeFunction{},eta,source.g,reference(eta)).first;
      if (picture==Picture::interaction) inIP=deviation;
      CAPTURE(pictureName(picture),deviation);
      CHECK(deviation<5e-3);
    }
    const double weaker=run(Picture::interaction,0.,0.,ModeFunction{},.5*eta,source.g,reference(.5*eta)).first;
    CAPTURE(inIP,weaker);
    CHECK(weaker<.5*inIP);
  }

  SECTION("the atom as a shift of the mode, which is driven: dα/dt = [i(δ − U₀cos²Kx) − κ]α + η for each path of the atom") {
    // Here the equation of ⟨a⟩ doesn’t close: the shift multiplies the field. But the paths of a free particle are
    // those of its Wigner function, a Gaussian in position and momentum: x(t) = x + 2ω_rec k t. The reference
    // integrates the equation of the field along each path of a grid of them, and averages; what it leaves out is of
    // the order of ω_rec
    const dcomp etaM{.12,.05};
    const double uNot=-3.;

    const auto averaged = [&] (double speedOfPaths) {
      return [&,speedOfPaths] (const std::vector<double>& times) {
        std::vector<dcomp> res(times.size(),0.);
        double sum=0;
        for (int i=-5; i<=5; ++i) for (int j=-5; j<=5; ++j) { // ±3.5 standard deviations each, in steps of 0.7
          const double x=x0+.7*i*sig, k=k0+.7*j/(2*sig), weight=std::exp(-.49*(i*i+j*j)/2.);
          const std::vector<dcomp> alpha{field(times,[&] (double) {return etaM;},[&] (double t) {return uNot*sqr(std::cos(x+speedOfPaths*2*omrec*k*t));})};
          for (size_t n=0; n<times.size(); ++n) res[n]+=weight*alpha[n];
          sum+=weight;
        }
        for (dcomp& v : res) v/=sum;
        return res;
      };
    };

    const auto [deviation,scale]=run(Picture::interaction,etaM,uNot,cosNKX(1),0.,ModeFunction{},averaged(1.));
    CAPTURE(deviation,scale);
    CHECK(deviation<5e-3);

    // with the atom at rest in the reference, the field is another one: the test tells
    const double atRest=run(Picture::interaction,etaM,uNot,cosNKX(1),0.,ModeFunction{},averaged(0.)).first;
    CAPTURE(atRest);
    CHECK(atRest>10*deviation);
  }
}


TEST_CASE("An atom at rest couples two modes: their amplitudes obey two linear equations at each place the atom may be — #63, #103", "[physics][particle][particlecavity][picture]")
{
  // Without kinetic energy the position is a constant of the motion: for each point of the position grid the two
  // amplitudes obey dα₀/dt = i(δ₀ − U₀|f₀|²)α₀ − iχ g α₁ + η₀ and the same with 0 and 1 exchanged and χ g conjugated,
  // and what is streamed is the average over where the atom is. For the two running waves of a ring cavity, for
  // sin with cos, and for sin Kx with sin 2Kx (v2’s test XI).
  const size_t cutoff=4; // for amplitudes below 0.1
  const Spatial space{6}; // the momenta that the scattering leads to have to fit: up to 3 at a time, with sin Kx and sin 2Kx
  const size_t dim=space.dimension();
  const double delta0=-1.2, delta1=.7, uNot0=-.6, uNot1=-.9, T=4.;
  const dcomp eta0{.025,.01}, eta1{-.015,.02}, chi{.7,-.3};

  const StateVector<1> packet{particle::wavePacket(space,.4,0.,.3)};

  // the probability of each point of the position grid
  std::vector<double> x(dim), probability(dim);
  {
    const CVector c{amplitudes(packet)};
    for (size_t j=0; j<dim; ++j) {
      x[j]=2*pi*double(j)/double(dim)-pi;
      dcomp amplitude=0;
      for (size_t a=0; a<dim; ++a) amplitude+=std::exp(dcomp{0.,(double(a)-double(dim)/2)*x[j]})*c(a)/std::sqrt(double(dim));
      probability[j]=sqrAbs(amplitude);
    }
  }

  // each pair of mode functions with the modes and the particle in another pair of pictures
  struct Pair {std::string name; ModeFunction f0, f1; std::function<dcomp(double)> value0, value1; Picture pictureM, pictureP;};
  const std::vector<Pair> modePairs{
    {"e^{iKx} and e^{-iKx}",expINKX(1),expINKX(-1),[] (double x) {return std::exp(dcomp{0.,x});},[] (double x) {return std::exp(dcomp{0.,-x});},Picture::interaction,Picture::interaction},
    {"sin Kx and cos Kx",sinNKX(1),cosNKX(1),[] (double x) {return dcomp{std::sin(x)};},[] (double x) {return dcomp{std::cos(x)};},Picture::schrödinger,Picture::unitaryInteraction},
    {"sin Kx and sin 2Kx",sinNKX(1),sinNKX(2),[] (double x) {return dcomp{std::sin(x)};},[] (double x) {return dcomp{std::sin(2*x)};},Picture::unitaryInteraction,Picture::schrödinger}};

  for (const Pair& p : modePairs) {
    const Picture pictureM=p.pictureM, pictureP=p.pictureP;
    const auto [dim0,ha0,li0,ev0,ex0,descr0]=mode::make(cutoff,delta0,0.,eta0,0.,0.,json::object{},pictureM);
    const auto [dim1,ha1,li1,ev1,ex1,descr1]=mode::make(cutoff,delta1,0.,eta1,0.,0.,json::object{},pictureM);
    const auto [dimP,haP,liP,evP,exP,descrP]=particle::make(space,0.,0.,ModeFunction{},json::object{},pictureP);

    StateVector<3> psi{mode::fock(0,cutoff) % mode::fock(0,cutoff) % packet};

    Broadcaster<3,0> b0{psi.extents};
    Broadcaster<3,1> b1{psi.extents};
    Broadcaster<3,2> bP{psi.extents};
    Broadcaster<3,0,2> b0P{psi.extents};
    Broadcaster<3,1,2> b1P{psi.extents};

    const auto ha{hana::make_tuple(b0(ha0),b1(ha1),bP(haP),
                                   b0P(particlecavity::dispersive(cutoff,dim,uNot0,p.f0,ex0,exP)),
                                   b1P(particlecavity::dispersive(cutoff,dim,uNot1,p.f1,ex1,exP)),
                                   particlecavity::twoModes(cutoff,cutoff,dim,chi,conj(p.f0)*p.f1,ex0,ex1,exP))};
    const auto ev{hana::make_tuple(b0(ev0),b1(ev1))};
    const auto ex{hana::make_tuple(b0(ex0),b1(ex1),bP(exP))};

    const Evolved e{evolveClosed<3>(ha,ev,ex,std::move(psi),DeterministicRun{T,T/10})};

    double deviation=0, largestAmplitude=0;
    for (size_t k=0; k<e.times.size(); ++k) {
      dcomp a0=0, a1=0; double n0=0, n1=0;
      for (size_t j=0; j<dim; ++j) {
        const dcomp v0{p.value0(x[j])}, v1{p.value1(x[j])}, g{std::conj(v0)*v1};
        CMatrix M(2,2); M<<dcomp{0.,-delta0+uNot0*sqrAbs(v0)},1i*chi*g,1i*std::conj(chi*g),dcomp{0.,-delta1+uNot1*sqrAbs(v1)};
        CVector b(2); b<<eta0,eta1;
        const CVector alpha{linearRelaxation(M,b,CVector::Zero(2),e.times[k])};
        a0+=probability[j]*alpha(0); a1+=probability[j]*alpha(1); n0+=probability[j]*sqrAbs(alpha(0)); n1+=probability[j]*sqrAbs(alpha(1));
      }
      deviation=std::max({deviation,std::abs(dcomp{e.values[k][2],e.values[k][3]}-a0),std::abs(dcomp{e.values[k][6],e.values[k][7]}-a1),
                          std::abs(e.values[k][0]-n0),std::abs(e.values[k][4]-n1)});
      largestAmplitude=std::max({largestAmplitude,std::abs(a0),std::abs(a1)});
    }
    CAPTURE(p.name,pictureName(pictureM),pictureName(pictureP),deviation,largestAmplitude);
    CHECK(deviation<1e-7);
    CHECK(largestAmplitude>.02);
  }
}


TEST_CASE("A particle in a driven, lossy cavity, with every term: the average of trajectories, and Master, follow the master equation — #63", "[physics][particle][particlecavity][ensemble][master]")
{
  // The particle in a classical field, the dispersive coupling to the mode, the scattering of a pump across the axis
  // into the mode, and photon loss and gain. On a grid of 8 momenta, where the truncation of the operators shows, and
  // is the same in the reference: Kronecker products of dense matrices built from the definitions.
  const size_t cutoff=4;
  const Spatial space{3};
  const size_t dim=space.dimension();
  const double deltaM=-.6, kappa=.7, nTh=.1, omrec=.3, vClass=-1.5, uNot=-1.2;
  const dcomp etaM{.5,-.3}, etaEff{.4,.6};

  const std::vector<size_t> dims{cutoff,dim};
  const StateVector<2> psi{mode::coherent(dcomp{.4,-.2},cutoff) % particle::wavePacket(space,.3,.5,.6)};

  const CMatrix a{onAxis(dims,0,lowering(cutoff))}, K{onAxis(dims,1,momentum(dim))},
                potential{onAxis(dims,1,multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::sin(x))};}))},
                intensity{onAxis(dims,1,multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::cos(x))};}))},
                g{onAxis(dims,1,multiplicationOperator(dim,[] (double x) {return dcomp{std::cos(x)};}))};
  const MasterEquation master{ladderHamiltonian(a,deltaM,etaM)+omrec*K*K+vClass*potential+uNot*a.adjoint()*a*intensity+etaEff*a.adjoint()*g+std::conj(etaEff)*a*g.adjoint(),
                              {std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

  const auto referenceAt = [&] (const std::vector<double>& times, double h) {
    std::vector<std::vector<double>> res;
    for (const CMatrix& rho : master.evolve(amplitudes(psi),times,h)) {
      res.push_back(modeValues(rho,a));
      for (double v : particleValues(rho,dims,1)) res.back().push_back(v);
    }
    return res;
  };

  const auto system = [&] (Picture picture) {
    auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{},picture);
    auto [dimP,haP,liP,evP,exP,descrP]=particle::make(space,omrec,vClass,sinNKX(1),json::object{},picture);

    Broadcaster<2,0> bM{psi.extents};
    Broadcaster<2,1> bP{psi.extents};
    return std::make_tuple(hana::make_tuple(bM(haM),bP(haP),particlecavity::dispersive(cutoff,dim,uNot,cosNKX(1),exM,exP),
                                            particlecavity::scattering(cutoff,dim,etaEff,conj(cosNKX(1)),exM,exP)),
                           bM(liM),hana::make_tuple(bM(evM),bP(evP)),hana::make_tuple(bM(exM),bP(exP)));
  };

  SECTION("an ensemble of trajectories, to 5 standard errors") {
    const auto [ha,li,ev,ex]=system(Picture::interaction);
    Run r{1.5,.25,1e-6,1e-12};
    const Averaged avr{ensemble<2>(ha,li,ev,ex,psi,r,200)};

    const auto [inErrors,error]=deviation(avr,referenceAt(avr.times,1e-2));
    CAPTURE(inErrors,error,avr.jumps);
    CHECK(inErrors<5.);
    CHECK(avr.jumps>200);
  }

  SECTION("Master, deterministically, in every picture") {
    std::vector<std::vector<double>> reference;
    for (Picture picture : pictures) {
      const auto [ha,li,ev,ex]=system(picture);
      const Integrated m{integrate<2>(ha,li,ev,ex,DensityOperator<2>{psi},DeterministicRun{1.5,.25})};
      if (reference.empty()) reference=referenceAt(m.times,4e-3);
      CAPTURE(pictureName(picture),m.maxNonHermiticity,m.maxTraceDeviation);
      CHECK(deviation(m.values,reference)<1e-7);
      CHECK(m.maxNonHermiticity<1e-13);
      CHECK(m.maxTraceDeviation<(picture==Picture::interaction ? 1e-9 : 1e-13));
    }
  }
}
