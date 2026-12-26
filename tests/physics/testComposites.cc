// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// Composite systems (#103, after the “non-interacting composite”, “four modes” and QbitMode_Matrix tests of v2):
// a subsystem that nothing couples to evolves in a composite as it does on its own, in systems of two, three and four
// subsystems; and what a composite adds to dψ/dt, and what its jumps do, are the matrices built by Kronecker products.
// All of it in the interaction picture, in its unitary part and in the Schrödinger picture, also mixed among the
// subsystems (#57, #98): whatever the exact propagators take, the Hamiltonian and they together are the same generator.
#include "Physics.h"

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "MultiLevel.h"
#include "ParticleCavity.h"
#include "Qbit.h"

#include "../../examples/Ca40InCavity.h"

#include <catch2/catch_test_macros.hpp>

#include <functional>

using namespace physics;

namespace {

/// What a subsystem streams at time t, appended to `out`
using Expected=std::function<void(double,std::vector<double>&)>;

/// A driven, damped mode started from the coherent state α₀: it stays coherent, with dα/dt = −(κ−iδ)α + η
struct CoherentMode
{
  size_t cutoff;
  double delta, kappa;
  dcomp eta, alpha0;

  auto make(Picture picture) const {return mode::make(cutoff,delta,0.,eta,kappa,0.,json::object{},picture);}

  auto state() const {return mode::coherent(alpha0,cutoff);}

  Expected expected() const
  {
    return [*this] (double t, std::vector<double>& out) {
      const dcomp z{kappa,-delta}, steady{eta/z}, alpha{steady+(alpha0-steady)*std::exp(-z*t)};
      const double n=sqrAbs(alpha);
      out.insert(out.end(),{n,n*n+n,alpha.real(),alpha.imag()});
    };
  }
};

/// A driven qubit started from its lower state: Rabi oscillations
struct RabiQubit
{
  double delta;
  dcomp eta;

  auto make(Picture picture) const {return qbit::make(delta,eta,1e-9,0.,json::object{},picture);} // with this decay rate it doesn’t jump

  Expected expected() const
  {
    return [*this] (double t, std::vector<double>& out) {
      const double Omega=std::sqrt(4*sqrAbs(eta)+sqr(delta)), sine=std::sin(Omega*t/2), cosine=std::cos(Omega*t/2);
      const dcomp sigma{(2.*eta/Omega)*sine*dcomp{cosine,delta/Omega*sine}};
      out.insert(out.end(),{1-4*sqrAbs(eta)/sqr(Omega)*sqr(sine),sigma.real(),sigma.imag()});
    };
  }
};

/// The largest deviation of what a trajectory streamed from what its subsystems are expected to, in the order of the axes
double deviation(const Sampled& s, const std::vector<Expected>& expected)
{
  double res=0;
  std::vector<double> e;
  for (size_t k=0; k<s.times.size(); ++k) {
    e.clear();
    for (const Expected& f : expected) f(s.times[k],e);
    REQUIRE(e.size()==s.values[k].size());
    for (size_t j=0; j<e.size(); ++j) res=std::max(res,std::abs(s.values[k][j]-e[j]));
  }
  return res;
}

template <size_t RANK>
void append(Liouvillian<RANK>& li, Liouvillian<RANK>&& more) {for (auto& l : more) li.push_back(std::move(l));}

/// A state with every amplitude different from zero, and from the others
template <size_t RANK>
StateVector<RANK> probe(Extents<RANK> extents)
{
  StateVector<RANK> psi{extents,multiarray::zeroInit<dcomp>};
  size_t i=0;
  for (dcomp& v : psi.dataStorage()) {v=std::polar(1./(1.+.1*i),.37*i*i); ++i;}
  renorm(psi);
  return psi;
}

/// Each jump of a Liouvillian against its matrix, and each rate against ‖Jψ‖²
template <size_t RANK>
void checkJumps(Extents<RANK> extents, const Liouvillian<RANK>& li, const std::vector<CMatrix>& J)
{
  REQUIRE(li.size()==J.size());
  const StateVector<RANK> psi{probe(extents)};
  for (size_t k=0; k<J.size(); ++k) {
    CAPTURE(k,li[k].label);
    CHECK(largest(matrixOfJump(extents,li[k])-J[k])<1e-13);
    CHECK(std::abs(calculateRate<RANK>(li[k].rate,0.,psi)-(J[k]*amplitudes(psi)).squaredNorm())<1e-13);
  }
}

/// A composite’s Hamiltonian `ha` and exact propagator `ex` against the generator K = −iH − ½ΣJ†J with dense matrices
/**
 * `spectra` are those of the subsystems’ propagators, one for each axis. With F = −Σλ on the diagonal, what they take:
 * - the propagator multiplies the amplitudes by e^{Fτ};
 * - where the pictures coincide, the Hamiltonian is K − F: each part of K is in exactly one of the two;
 * - at the time τ from there, it is U(τ)⁻¹ (K−F) U(τ), also for τ < 0.
 */
template <size_t RANK>
void checkPicture(Extents<RANK> extents, const auto& ha, const auto& ex, const std::vector<Spectrum>& spectra, const CMatrix& K)
{
  const CMatrix F{freeGenerator(std::vector<size_t>(extents.begin(),extents.end()),spectra)}, rest{K-F};

  CHECK(largest(matrixOfHamiltonian(extents,ha)-rest)<1e-13);

  for (double tau : {.3,-.2}) {
    const CVector u{factorsOf(extents,ex,tau)};
    CMatrix inPicture(rest.rows(),rest.cols());
    double deviationOfFactors=0;
    for (Eigen::Index i=0; i<rest.rows(); ++i) {
      deviationOfFactors=std::max(deviationOfFactors,std::abs(u(i)/std::exp(tau*F(i,i))-1.));
      for (Eigen::Index j=0; j<rest.cols(); ++j) inPicture(i,j)=rest(i,j)*u(j)/u(i);
    }
    CAPTURE(tau);
    CHECK(deviationOfFactors<1e-13);
    CHECK(largest(matrixOfHamiltonian(extents,ha,tau)-inPicture)<1e-12*(1+largest(inPicture)));
  }
}

} // anonymous


TEST_CASE("A qubit and a mode without coupling: Rabi oscillations beside a coherent state, as if each were alone, in every picture — #103, #57", "[physics][composite][picture]")
{
  // The mode’s jumps leave no trace: a coherent state is an eigenstate of a, and the jump acts on the mode alone
  const RabiQubit q{3.,{.7,.4}};
  const CoherentMode m{40,2.,1.,{1.5,.5},{1.2,-.8}};

  for (Picture picture : pictures) {
    const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=q.make(picture);
    const auto [dimM,haM,liM,evM,exM,descrM]=m.make(picture);

    StateVector<2> psi{qbit::init(dcomp{0.}) % m.state()};

    Broadcaster<2,0> bQ{psi.extents};
    Broadcaster<2,1> bM{psi.extents};
    const auto ha{hana::make_tuple(bQ(haQ),bM(haM))};
    auto li{bQ(liQ)}; append(li,bM(liM));
    const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};
    const auto ex{hana::make_tuple(bQ(exQ),bM(exM))};

    const Sampled s{sample<2>(ha,li,ev,ex,std::move(psi),Run{6.,.25})};

    CAPTURE(pictureName(picture),s.jumps);
    CHECK(deviation(s,{q.expected(),m.expected()})<1e-7);
    CHECK(s.jumps>5);
  }
}


TEST_CASE("Three subsystems without coupling, each in another picture, the qubit on the middle axis: each as if it were alone — #103, #57", "[physics][composite][picture]")
{
  const CoherentMode a{14,-1.5,.8,{.5,-.3},{-.4,.3}};
  const RabiQubit q{-1.5,{0.,-.9}};
  const CoherentMode c{20,2.5,1.4,{1.1,.6},{.2,.9}};

  const auto [dimA,haA,liA,evA,exA,descrA]=a.make(Picture::interaction);
  const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=q.make(Picture::unitaryInteraction);
  const auto [dimC,haC,liC,evC,exC,descrC]=c.make(Picture::schrödinger);

  StateVector<3> psi{a.state() % qbit::init(dcomp{0.}) % c.state()};

  Broadcaster<3,0> bA{psi.extents};
  Broadcaster<3,1> bQ{psi.extents};
  Broadcaster<3,2> bC{psi.extents};
  const auto ha{hana::make_tuple(bA(haA),bQ(haQ),bC(haC))};
  auto li{bA(liA)}; append(li,bQ(liQ)); append(li,bC(liC));
  const auto ev{hana::make_tuple(bA(evA),bQ(evQ),bC(evC))};
  const auto ex{hana::make_tuple(bA(exA),bQ(exQ),bC(exC))};

  const Sampled s{sample<3>(ha,li,ev,ex,std::move(psi),Run{5.,.25})};

  CAPTURE(s.jumps);
  CHECK(deviation(s,{a.expected(),q.expected(),c.expected()})<1e-7);
  CHECK(s.jumps>0);
}


TEST_CASE("Four modes without coupling, each with its own cutoff, detuning, drive and loss: four coherent states — #103", "[physics][composite][picture]")
{
  // The cutoffs differ on every axis, and are small, so the amplitudes have to be small as well. A truncated coherent
  // state is an eigenstate of the truncated a except for its top level, which a jump empties, since nothing comes down
  // into it; jumps that follow each other before the drive refills the levels empty one more each. With 0.01 to 0.04
  // photons, the top levels are occupied to less than the tolerance.
  const CoherentMode m0{4,1.,.5,{.05,.025},{.03,-.08}},
                     m1{5,-2.,1.,{-.20,.15},{.10,.05}},
                     m2{6,.5,1.5,{.20,-.15},{-.08,.10}},
                     m3{7,-1.,2.,{.30,.30},{.10,-.10}};

  const auto [dim0,ha0,li0,ev0,ex0,descr0]=m0.make(Picture::interaction);
  const auto [dim1,ha1,li1,ev1,ex1,descr1]=m1.make(Picture::unitaryInteraction);
  const auto [dim2,ha2,li2,ev2,ex2,descr2]=m2.make(Picture::schrödinger);
  const auto [dim3,ha3,li3,ev3,ex3,descr3]=m3.make(Picture::interaction);

  StateVector<4> psi{m0.state() % m1.state() % m2.state() % m3.state()};

  Broadcaster<4,0> b0{psi.extents};
  Broadcaster<4,1> b1{psi.extents};
  Broadcaster<4,2> b2{psi.extents};
  Broadcaster<4,3> b3{psi.extents};
  const auto ha{hana::make_tuple(b0(ha0),b1(ha1),b2(ha2),b3(ha3))};
  auto li{b0(li0)}; append(li,b1(li1)); append(li,b2(li2)); append(li,b3(li3));
  const auto ev{hana::make_tuple(b0(ev0),b1(ev1),b2(ev2),b3(ev3))};
  const auto ex{hana::make_tuple(b0(ex0),b1(ex1),b2(ex2),b3(ex3))};

  const Sampled s{sample<4>(ha,li,ev,ex,std::move(psi),Run{4.,.5})};

  CAPTURE(s.jumps); // few, at these photon numbers: the jumps of a system of this rank are checked as matrices below
  CHECK(deviation(s,{m0.expected(),m1.expected(),m2.expected(),m3.expected()})<1e-7);
}


TEST_CASE("Jaynes–Cummings as matrices: Hamiltonian and propagator together are −iH − ½ΣJ†J of the Kronecker products, in every picture — #103, #98", "[physics][composite][jaynescummings][picture]")
{
  // What the ensemble test of this system checks to a standard error, here deterministically, to rounding. The mode
  // has a Kerr term, so in the interaction picture its spectrum is not linear, and the frequencies of the drive and of
  // the coupling change along their diagonals.
  const size_t cutoff=6;
  const double deltaQ=.8, gamma_m=.4, gamma_p=.05, deltaM=-.6, omegaKerr=.3, kappa=.5, nTh=.15;
  const dcomp etaQ{.3,.2}, etaM{.6,-.4}, g{1.2,.5};

  // the qubit is on axis 0, the fast index
  const Extents<2> extents{2,cutoff};
  const CMatrix sigma{onAxis({2,cutoff},0,lowering(2))}, a{onAxis({2,cutoff},1,lowering(cutoff))};
  const std::vector<CMatrix> J{std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()};
  const MasterEquation master{ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(a,deltaM,etaM)+omegaKerr*a.adjoint()*a.adjoint()*a*a+coupling(sigma,a,g),J};

  for (Picture pictureQ : pictures) for (Picture pictureM : pictures) {
    const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{},pictureQ);
    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,omegaKerr,etaM,kappa,nTh,json::object{},pictureM);

    Broadcaster<2,0> bQ{extents};
    Broadcaster<2,1> bM{extents};
    const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g,exQ,exM))};
    const auto ex{hana::make_tuple(bQ(exQ),bM(exM))};
    auto li{bQ(liQ)}; append(li,bM(liM));

    CAPTURE(pictureName(pictureQ),pictureName(pictureM));
    CHECK(exQ.spectrum.empty()==(pictureQ==Picture::schrödinger));
    CHECK(exM.spectrum.empty()==(pictureM==Picture::schrödinger));
    checkPicture(extents,ha,ex,{exQ.spectrum,exM.spectrum},master.nonHermitian());
    checkJumps(extents,li,J);
  }
}


TEST_CASE("A qubit coupled to two modes, as matrices: Broadcasters over one axis and over two, adjacent or not, in every picture — #103, #98", "[physics][composite][picture]")
{
  // The coupling to the mode on axis 2 is lifted over the axes 0 and 2, with axis 1 between them
  const size_t cutoffB=4, cutoffC=5;
  const double deltaQ=-.7, gamma_m=.6, gamma_p=.1;
  const dcomp etaQ{.2,-.5}, gB{.9,-.4}, gC{-.3,1.1};

  // axis 0 is the fast index, axis 2 the slow one
  const std::vector<size_t> dims{2,cutoffB,cutoffC};
  const Extents<3> extents{2,cutoffB,cutoffC};
  const CMatrix sigma{onAxis(dims,0,lowering(2))}, b{onAxis(dims,1,lowering(cutoffB))}, c{onAxis(dims,2,lowering(cutoffC))};
  const std::vector<CMatrix> J{std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),
                               std::sqrt(2*.5*1.2)*b,std::sqrt(2*.5*.2)*b.adjoint(),
                               std::sqrt(2*.8)*c};
  const MasterEquation master{ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(b,1.3,{.4,.1})+ladderHamiltonian(c,-.9,{-.2,.6})
                              +coupling(sigma,b,gB)+coupling(sigma,c,gC),J};

  for (Picture picture : pictures) {
    const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{},picture);
    const auto [dimB,haB,liB,evB,exB,descrB]=mode::make(cutoffB,1.3,0.,dcomp{.4,.1},.5,.2,json::object{},picture);
    const auto [dimC,haC,liC,evC,exC,descrC]=mode::make(cutoffC,-.9,0.,dcomp{-.2,.6},.8,0.,json::object{},picture);

    Broadcaster<3,0> bQ{extents};
    Broadcaster<3,1> bB{extents};
    Broadcaster<3,2> bC{extents};
    Broadcaster<3,0,1> bQB{extents};
    Broadcaster<3,0,2> bQC{extents};

    const auto ha{hana::make_tuple(bQ(haQ),bB(haB),bC(haC),
                                   bQB(jaynescummings::hamiltonian<0,1>(cutoffB,gB,exQ,exB)),
                                   bQC(jaynescummings::hamiltonian<0,1>(cutoffC,gC,exQ,exC)))};
    const auto ex{hana::make_tuple(bQ(exQ),bB(exB),bC(exC))};
    auto li{bQ(liQ)}; append(li,bB(liB)); append(li,bC(liC));

    CAPTURE(pictureName(picture));
    checkPicture(extents,ha,ex,{exQ.spectrum,exB.spectrum,exC.spectrum},master.nonHermitian());
    checkJumps(extents,li,J);
  }
}


TEST_CASE("Two qubits and two modes, as matrices: four subsystems in mixed pictures, and a coupling lifted over axes in descending order — #103, #98", "[physics][composite][picture]")
{
  // Qubits on the axes 0 and 2, modes on the axes 1 and 3. Each qubit is coupled to the mode after it, and the qubit on
  // axis 2 also to the mode on axis 1: the coupling takes the qubit first, so that one is lifted over the axes (2,1)
  const std::vector<size_t> dims{2,3,2,4};
  const dcomp g01{.9,-.4}, g23{-.3,1.1}, g21{.6,.7};

  const Extents<4> extents{dims[0],dims[1],dims[2],dims[3]};
  const CMatrix s0{onAxis(dims,0,lowering(2))}, a1{onAxis(dims,1,lowering(dims[1]))}, s2{onAxis(dims,2,lowering(2))}, a3{onAxis(dims,3,lowering(dims[3]))};
  const std::vector<CMatrix> J{std::sqrt(2*.6)*s0,std::sqrt(2*.1)*s0.adjoint(),
                               std::sqrt(2*.5*1.2)*a1,std::sqrt(2*.5*.2)*a1.adjoint(),
                               std::sqrt(2*.3)*s2,
                               std::sqrt(2*.8)*a3};
  const MasterEquation master{ladderHamiltonian(s0,-.7,{.2,-.5})+ladderHamiltonian(a1,1.3,{.4,.1})+ladderHamiltonian(s2,1.1,{-.3,.2})+ladderHamiltonian(a3,-.9,{-.2,.6})
                              +coupling(s0,a1,g01)+coupling(s2,a3,g23)+coupling(s2,a1,g21),J};

  using enum Picture;
  for (const std::array<Picture,4>& p : {std::array{interaction,interaction,interaction,interaction},
                                         std::array{schrödinger,schrödinger,schrödinger,schrödinger},
                                         std::array{interaction,unitaryInteraction,schrödinger,interaction},
                                         std::array{unitaryInteraction,schrödinger,interaction,unitaryInteraction}}) {
    const auto [dimQ0,haQ0,liQ0,evQ0,exQ0,descrQ0]=qbit::make(-.7,dcomp{.2,-.5},.6,.1,json::object{},p[0]);
    const auto [dimM1,haM1,liM1,evM1,exM1,descrM1]=mode::make(dims[1],1.3,0.,dcomp{.4,.1},.5,.2,json::object{},p[1]);
    const auto [dimQ2,haQ2,liQ2,evQ2,exQ2,descrQ2]=qbit::make(1.1,dcomp{-.3,.2},.3,0.,json::object{},p[2]);
    const auto [dimM3,haM3,liM3,evM3,exM3,descrM3]=mode::make(dims[3],-.9,0.,dcomp{-.2,.6},.8,0.,json::object{},p[3]);

    Broadcaster<4,0> b0{extents};
    Broadcaster<4,1> b1{extents};
    Broadcaster<4,2> b2{extents};
    Broadcaster<4,3> b3{extents};
    Broadcaster<4,0,1> b01{extents};
    Broadcaster<4,2,3> b23{extents};
    Broadcaster<4,2,1> b21{extents};

    const auto ha{hana::make_tuple(b0(haQ0),b1(haM1),b2(haQ2),b3(haM3),
                                   b01(jaynescummings::hamiltonian<0,1>(dims[1],g01,exQ0,exM1)),
                                   b23(jaynescummings::hamiltonian<0,1>(dims[3],g23,exQ2,exM3)),
                                   b21(jaynescummings::hamiltonian<0,1>(dims[1],g21,exQ2,exM1)))};
    const auto ex{hana::make_tuple(b0(exQ0),b1(exM1),b2(exQ2),b3(exM3))};
    auto li{b0(liQ0)}; append(li,b1(liM1)); append(li,b2(liQ2)); append(li,b3(liM3));

    CAPTURE(pictureName(p[0]),pictureName(p[1]),pictureName(p[2]),pictureName(p[3]));
    checkPicture(extents,ha,ex,{exQ0.spectrum,exM1.spectrum,exQ2.spectrum,exM3.spectrum},master.nonHermitian());
    checkJumps(extents,li,J);
  }
}


TEST_CASE("MultiLevel as matrices: Hamiltonian and propagator together are −iH − ½ΣJ†J, in every picture; with two levels it is the qubit — #101", "[physics][multilevel][picture]")
{
  SECTION("four levels, with drives and decays in both directions, and two levels that dephase") {
    const multilevel::PerLevel<double,4> deltas{{0.,.7,-1.3,2.1}}, dephasing{{0.,.05,.15,0.}};
    const multilevel::Transitions<dcomp> drives{{0,2,{.6,-.3}},{3,1,{-.2,.9}},{1,2,{.4,.1}}};
    const multilevel::Transitions<double> decays{{0,2,.4},{1,2,.3},{3,1,.25},{0,3,.2}};

    std::vector<CMatrix> J{levelsJumps(4,decays)}; // the decays, then the phase flips
    for (const CMatrix& flip : levelsPhaseFlips(4,dephasing)) J.push_back(flip);
    const MasterEquation master{levelsHamiltonian({deltas.begin(),deltas.end()},drives),J};

    for (Picture picture : pictures) {
      const auto [levels,ha,li,ev,ex,descr]=multilevel::make<4>(deltas,drives,decays,dephasing,json::object{},picture);
      CAPTURE(pictureName(picture));
      CHECK(levels==4);
      CHECK(ex.spectrum.empty()==(picture==Picture::schrödinger));
      checkPicture<1>({4},ha,ex,{ex.spectrum},master.nonHermitian());
      checkJumps<1>({4},li,J);
    }
  }

  SECTION("two levels: the Hamiltonian, the propagator and the jumps of Qbit, its dephasing as the phase flip of level 1") {
    const double delta=.8, gamma_m=.4, gamma_p=.05, gamma_phi=.15;
    const dcomp eta{.3,.2};

    for (Picture picture : pictures) {
      const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(delta,eta,gamma_m,gamma_p,gamma_phi,json::object{},picture);
      const auto [dimL,haL,liL,evL,exL,descrL]=multilevel::make<2>({{0.,delta}},{{0,1,eta}},{{0,1,gamma_m},{1,0,gamma_p}},{{0.,gamma_phi}},json::object{},picture);

      CAPTURE(pictureName(picture));
      REQUIRE(exL.spectrum.size()==exQ.spectrum.size());
      for (size_t k=0; k<exQ.spectrum.size(); ++k) CHECK(std::abs(exL.spectrum[k]-exQ.spectrum[k])<1e-14);
      for (double tau : {0.,.3,-.2}) CHECK(largest(matrixOfHamiltonian<1>({2},haL,tau)-matrixOfHamiltonian<1>({2},haQ,tau))<1e-14);
      REQUIRE(liL.size()==liQ.size());
      for (size_t k=0; k<liQ.size(); ++k) CHECK(largest(matrixOfJump<1>({2},liL[k])-matrixOfJump<1>({2},liQ[k]))<1e-14);
    }
  }
}


TEST_CASE("A three-level system coupled to two modes through lists of pairs of levels, as matrices, in every picture — #101", "[physics][composite][multilevel][jaynescummings][picture]")
{
  // The layout of an ion with its motion and a cavity: the levels on axis 0, a mode on axis 1 and one on axis 2, each
  // coupled to two transitions. The couplings are lifted over the axes 0 and 1, and 0 and 2.
  const size_t cutoffB=4, cutoffC=3;
  const multilevel::PerLevel<double,3> deltas{{0.,.9,-1.7}}, dephasing{{.05,0.,.1}};
  const multilevel::Transitions<dcomp> drives{{0,2,{.6,-.3}}}, gB{{0,2,{.9,-.4}},{1,2,{-.3,1.1}}}, gC{{1,2,{.5,.7}},{0,1,{-.8,.2}}};
  const multilevel::Transitions<double> decays{{0,2,.4},{1,2,.3},{0,1,.1}};

  const std::vector<size_t> dims{3,cutoffB,cutoffC};
  const Extents<3> extents{3,cutoffB,cutoffC};
  const CMatrix b{onAxis(dims,1,lowering(cutoffB))}, c{onAxis(dims,2,lowering(cutoffC))};

  CMatrix H{onAxis(dims,0,levelsHamiltonian({deltas.begin(),deltas.end()},drives))+ladderHamiltonian(b,1.3,{.4,.1})+ladderHamiltonian(c,-.9,{-.2,.6})};
  for (const auto& [i,j,g] : gB) H+=coupling(onAxis(dims,0,ketBra(3,i,j)),b,g);
  for (const auto& [i,j,g] : gC) H+=coupling(onAxis(dims,0,ketBra(3,i,j)),c,g);

  std::vector<CMatrix> J;
  for (const CMatrix& j : levelsJumps(3,decays)) J.push_back(onAxis(dims,0,j));
  for (const CMatrix& j : levelsPhaseFlips(3,dephasing)) J.push_back(onAxis(dims,0,j));
  J.insert(J.end(),{std::sqrt(2*.5*1.2)*b,std::sqrt(2*.5*.2)*b.adjoint(),std::sqrt(2*.8)*c});

  const MasterEquation master{H,J};

  // the levels in each picture, the modes together in each
  for (Picture pictureL : pictures) for (Picture pictureM : pictures) {
    const auto [dimL,haL,liL,evL,exL,descrL]=multilevel::make<3>(deltas,drives,decays,dephasing,json::object{},pictureL);
    const auto [dimB,haB,liB,evB,exB,descrB]=mode::make(cutoffB,1.3,0.,dcomp{.4,.1},.5,.2,json::object{},pictureM);
    const auto [dimC,haC,liC,evC,exC,descrC]=mode::make(cutoffC,-.9,0.,dcomp{-.2,.6},.8,0.,json::object{},pictureM);

    Broadcaster<3,0> bL{extents};
    Broadcaster<3,1> bB{extents};
    Broadcaster<3,2> bC{extents};
    Broadcaster<3,0,1> bLB{extents};
    Broadcaster<3,0,2> bLC{extents};

    const auto ha{hana::make_tuple(bL(haL),bB(haB),bC(haC),
                                   bLB(jaynescummings::hamiltonian(3,cutoffB,gB,exL,exB)),
                                   bLC(jaynescummings::hamiltonian(3,cutoffC,gC,exL,exC)))};
    const auto ex{hana::make_tuple(bL(exL),bB(exB),bC(exC))};
    auto li{bL(liL)}; append(li,bB(liB)); append(li,bC(liC));

    CAPTURE(pictureName(pictureL),pictureName(pictureM));
    checkPicture(extents,ha,ex,{exL.spectrum,exB.spectrum,exC.spectrum},master.nonHermitian());
    checkJumps(extents,li,J);
  }
}


TEST_CASE("The coupling of a list with one pair of levels is the Jaynes–Cummings coupling of that pair — #101", "[physics][multilevel][jaynescummings][picture]")
{
  const size_t cutoff=5;
  const dcomp g{1.2,.5};
  const Extents<2> extents{2,cutoff};

  for (Picture picture : pictures) {
    const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(.8,dcomp{.3,.2},.4,.05,json::object{},picture);
    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,-.6,.3,dcomp{.6,-.4},.5,.15,json::object{},picture);

    CAPTURE(pictureName(picture));
    for (double tau : {0.,.3,-.2})
      CHECK(largest(matrixOfHamiltonian(extents,jaynescummings::hamiltonian(2,cutoff,{{0,1,g}},exQ,exM),tau)
                    -matrixOfHamiltonian(extents,jaynescummings::hamiltonian<0,1>(cutoff,g,exQ,exM),tau))<1e-14);
  }
}


TEST_CASE("Particle as matrices: the kinetic energy in the propagator, and a potential in its picture — #63", "[physics][particle][picture]")
{
  // The spectrum of the propagator is quadratic, so the frequency of the potential’s terms changes along their diagonals
  const particle::Spatial space{3};
  const size_t dim=space.dimension();
  const double omrec=.7, vClass=-3.;

  const CMatrix K{momentum(dim)};
  const MasterEquation master{omrec*K*K+vClass*multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::sin(2*x))};}),{}};

  for (Picture picture : pictures) {
    const auto [d,ha,li,ev,ex,descr]=particle::make(space,omrec,vClass,particle::sinNKX(2),json::object{},picture);
    CAPTURE(pictureName(picture));
    CHECK(d==dim);
    CHECK(li.empty());
    CHECK(ex.spectrum.empty()==(picture==Picture::schrödinger));
    if (picture!=Picture::schrödinger) CHECK(std::abs(ex.spectrum[1]-ex.spectrum[0]-dcomp{0.,omrec*(9.-16.)})<1e-14); // i ω_rec k², at k = −3 and −4
    checkPicture<1>({dim},ha,ex,{ex.spectrum},master.nonHermitian());
  }
}


TEST_CASE("A mode and a particle, as matrices: the dispersive coupling and the scattering from a pump, in every picture — #63", "[physics][composite][particle][picture]")
{
  // The mode has the mode function cos Kx along the axis of the particle, which a running wave e^{2iKx} pumps along the
  // same axis, and which sits in the classical field sin 2Kx as well. The scattering has the two wavenumbers 1 and 2,
  // which v2 could not compose.
  const size_t cutoff=4;
  const particle::Spatial space{3};
  const size_t dim=space.dimension();
  const double deltaM=-.6, kappa=.5, nTh=.15, omrec=.7, vClass=-3., uNot=-1.3;
  const dcomp etaM{.6,-.4}, etaEff{.8,.3};

  // the mode is on axis 0, the fast index
  const std::vector<size_t> dims{cutoff,dim};
  const Extents<2> extents{cutoff,dim};
  const CMatrix a{onAxis(dims,0,lowering(cutoff))}, K{onAxis(dims,1,momentum(dim))},
                potential{onAxis(dims,1,multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::sin(2*x))};}))},
                intensity{onAxis(dims,1,multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::cos(x))};}))},
                g{onAxis(dims,1,multiplicationOperator(dim,[] (double x) {return std::cos(x)*std::exp(dcomp{0.,2*x});}))};

  const std::vector<CMatrix> J{std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()};
  const MasterEquation master{ladderHamiltonian(a,deltaM,etaM)+omrec*K*K+vClass*potential
                              +uNot*a.adjoint()*a*intensity+etaEff*a.adjoint()*g+std::conj(etaEff)*a*g.adjoint(),J};
  CHECK(largest(master.H-master.H.adjoint())<1e-13);

  const particle::ModeFunction f{particle::cosNKX(1)};

  for (Picture pictureM : pictures) for (Picture pictureP : pictures) {
    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{},pictureM);
    const auto [dimP,haP,liP,evP,exP,descrP]=particle::make(space,omrec,vClass,particle::sinNKX(2),json::object{},pictureP);

    Broadcaster<2,0> bM{extents};
    Broadcaster<2,1> bP{extents};
    const auto ha{hana::make_tuple(bM(haM),bP(haP),
                                   particlecavity::dispersive(cutoff,dim,uNot,f,exM,exP),
                                   particlecavity::scattering(cutoff,dim,etaEff,conj(f)*particle::expINKX(2),exM,exP))};
    const auto ex{hana::make_tuple(bM(exM),bP(exP))};
    auto li{bM(liM)}; append(li,bP(liP));

    CAPTURE(pictureName(pictureM),pictureName(pictureP));
    checkPicture(extents,ha,ex,{exM.spectrum,exP.spectrum},master.nonHermitian());
    checkJumps(extents,li,J);
  }
}


TEST_CASE("Two modes and a particle that scatters between them, as matrices, in every picture — #63", "[physics][composite][particle][picture]")
{
  // The two modes of a cavity with the mode functions sin Kx and cos 2Kx on the axes 0 and 1, the particle on axis 2.
  // Each mode has its dispersive coupling, lifted over its axis and that of the particle; the term of rank 3 takes a
  // photon from one mode to the other
  const size_t cutoff0=3, cutoff1=3;
  const particle::Spatial space{3};
  const size_t dim=space.dimension();
  const double omrec=.7, uNot0=-1.3, uNot1=-.8;
  const dcomp chi{.9,-.4};

  const std::vector<size_t> dims{cutoff0,cutoff1,dim};
  const Extents<3> extents{cutoff0,cutoff1,dim};
  const CMatrix a0{onAxis(dims,0,lowering(cutoff0))}, a1{onAxis(dims,1,lowering(cutoff1))}, K{onAxis(dims,2,momentum(dim))},
                intensity0{onAxis(dims,2,multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::sin(x))};}))},
                intensity1{onAxis(dims,2,multiplicationOperator(dim,[] (double x) {return dcomp{sqr(std::cos(2*x))};}))},
                g{onAxis(dims,2,multiplicationOperator(dim,[] (double x) {return dcomp{std::sin(x)*std::cos(2*x)};}))};

  const std::vector<CMatrix> J{std::sqrt(2*.5*1.2)*a0,std::sqrt(2*.5*.2)*a0.adjoint(),std::sqrt(2*.8)*a1};
  const MasterEquation master{ladderHamiltonian(a0,1.3,{.4,.1})+ladderHamiltonian(a1,-.9,{-.2,.6})+omrec*K*K
                              +uNot0*a0.adjoint()*a0*intensity0+uNot1*a1.adjoint()*a1*intensity1
                              +chi*a0.adjoint()*a1*g+std::conj(chi)*a0*a1.adjoint()*g.adjoint(),J};
  CHECK(largest(master.H-master.H.adjoint())<1e-13);

  const particle::ModeFunction f0{particle::sinNKX(1)}, f1{particle::cosNKX(2)};

  for (Picture pictureM : pictures) for (Picture pictureP : pictures) {
    const auto [dim0,ha0,li0,ev0,ex0,descr0]=mode::make(cutoff0,1.3,0.,dcomp{.4,.1},.5,.2,json::object{},pictureM);
    const auto [dim1,ha1,li1,ev1,ex1,descr1]=mode::make(cutoff1,-.9,0.,dcomp{-.2,.6},.8,0.,json::object{},pictureM);
    const auto [dimP,haP,liP,evP,exP,descrP]=particle::make(space,omrec,0.,particle::ModeFunction{},json::object{},pictureP);

    Broadcaster<3,0> b0{extents};
    Broadcaster<3,1> b1{extents};
    Broadcaster<3,2> bP{extents};
    Broadcaster<3,0,2> b0P{extents};
    Broadcaster<3,1,2> b1P{extents};

    const auto ha{hana::make_tuple(b0(ha0),b1(ha1),bP(haP),
                                   b0P(particlecavity::dispersive(cutoff0,dim,uNot0,f0,ex0,exP)),
                                   b1P(particlecavity::dispersive(cutoff1,dim,uNot1,f1,ex1,exP)),
                                   particlecavity::twoModes(cutoff0,cutoff1,dim,chi,conj(f0)*f1,ex0,ex1,exP))};
    const auto ex{hana::make_tuple(b0(ex0),b1(ex1),bP(exP))};
    auto li{b0(li0)}; append(li,b1(li1));

    CAPTURE(pictureName(pictureM),pictureName(pictureP));
    checkPicture(extents,ha,ex,{ex0.spectrum,ex1.spectrum,exP.spectrum},master.nonHermitian());
    checkJumps(extents,li,J);
  }
}


TEST_CASE("⁴⁰Ca⁺ in a trap and a cavity: the ported system is that of v2’s script, as matrices, in every picture — #99", "[physics][composite][multilevel][jaynescummings][picture]")
{
  // examples/Ca40InCavity.h against the script Ca40InCavityWithPhonons of v2, typed in here once more in v2’s
  // conventions, which differ from v3’s in the sign of a drive:
  //   a pump (i,j,η) of the levels:    H = i(η* σ − η σ†)         with σ = |i⟩⟨j|
  //   a coupling (i,j,g) to a mode a:  H = i(g* σ a† − g σ† a)
  //   a decay (i,j,γ):                 J = √(2γ) σ
  //   a mode:                          H = −δ a†a + i(η a† − η* a),  J = √(2κ) a
  // With small cutoffs, a complex Rabi frequency and a driven cavity, so that every phase shows
  ca40::Parameters p;
  p.phononCutoff=3; p.cavityCutoff=2; p.eta=dcomp{30.,7.}; p.etaC=dcomp{.3,-.2};

  const std::vector<size_t> dims{ca40::levels,p.phononCutoff,p.cavityCutoff};
  const Extents<3> extents{ca40::levels,p.phononCutoff,p.cavityCutoff};
  const CMatrix b{onAxis(dims,1,lowering(p.phononCutoff))}, c{onAxis(dims,2,lowering(p.cavityCutoff))};
  const auto sigma = [&] (size_t i, size_t j) {return onAxis(dims,0,ketBra(ca40::levels,i,j));};

  const double sqrt13=std::sqrt(1./3), sqrt23=std::sqrt(2./3), sqrt12=std::sqrt(1./2), sqrt16=std::sqrt(1./6);

  // the phonon mode has δ = −ω, the cavity mode δ = δ_G − δ_η
  CMatrix H{p.omegaPhonon*b.adjoint()*b-(p.deltaG-p.deltaEta)*c.adjoint()*c+1i*(p.etaC*c.adjoint()-std::conj(p.etaC)*c)};

  const dcomp gP{-1i*p.phononCouplingFactor*p.eta};
  for (auto [i,j] : {std::pair{1uz,2uz},std::pair{0uz,3uz}}) { // Pump<1,2>, Pump<0,3>, and the phonon couplings of the same two
    H+=1i*(std::conj(p.eta)*sigma(i,j)-p.eta*sigma(i,j).adjoint());
    H+=1i*(std::conj(gP)*sigma(i,j)*b.adjoint()-gP*sigma(i,j).adjoint()*b);
  }
  for (auto [i,j,clebsch] : {std::tuple{4uz,2uz,sqrt12},std::tuple{5uz,2uz,sqrt13},std::tuple{6uz,2uz,sqrt16},
                             std::tuple{5uz,3uz,sqrt16},std::tuple{6uz,3uz,sqrt13},std::tuple{7uz,3uz,sqrt12}})
    H+=1i*clebsch*p.g*(sigma(i,j)*c.adjoint()-sigma(i,j).adjoint()*c);
  CHECK(largest(H-H.adjoint())<1e-12);

  std::vector<CMatrix> J;
  for (auto [i,j,gamma] : {std::tuple{0uz,2uz,sqrt13*p.gammaPS},std::tuple{1uz,2uz,sqrt23*p.gammaPS},std::tuple{0uz,3uz,sqrt23*p.gammaPS},std::tuple{1uz,3uz,sqrt13*p.gammaPS},
                           std::tuple{4uz,2uz,sqrt12*p.gammaPD},std::tuple{5uz,2uz,sqrt13*p.gammaPD},std::tuple{6uz,2uz,sqrt16*p.gammaPD},
                           std::tuple{5uz,3uz,sqrt16*p.gammaPD},std::tuple{6uz,3uz,sqrt13*p.gammaPD},std::tuple{7uz,3uz,sqrt12*p.gammaPD}})
    J.push_back(std::sqrt(2*gamma)*sigma(i,j));
  J.push_back(std::sqrt(2*p.kappa)*c);

  const MasterEquation master{H,J};

  for (auto [pictureI,pictureP,pictureC] : {std::tuple{Picture::interaction,Picture::interaction,Picture::interaction},
                                            std::tuple{Picture::unitaryInteraction,Picture::unitaryInteraction,Picture::unitaryInteraction},
                                            std::tuple{Picture::schrödinger,Picture::schrödinger,Picture::schrödinger},
                                            std::tuple{Picture::interaction,Picture::schrödinger,Picture::unitaryInteraction},
                                            std::tuple{Picture::schrödinger,Picture::unitaryInteraction,Picture::interaction}}) {
    const auto [ha,li,ev,ex,spectra]=ca40::system(p,pictureI,pictureP,pictureC);
    CAPTURE(pictureName(pictureI),pictureName(pictureP),pictureName(pictureC));
    checkPicture(extents,ha,ex,{spectra[0],spectra[1],spectra[2]},master.nonHermitian());
    checkJumps(extents,li,J);
  }
}
