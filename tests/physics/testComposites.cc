// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// Composite systems (#103, after the “non-interacting composite”, “four modes” and QbitMode_Matrix tests of v2):
// a subsystem that nothing couples to evolves in a composite as it does on its own, in systems of two, three and four
// subsystems; and what a composite adds to dψ/dt, and what its jumps do, are the matrices built by Kronecker products.
#include "Physics.h"

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "Qbit.h"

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

  auto make() const {return mode::make(cutoff,delta,0.,eta,kappa,0.,json::object{});}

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

  auto make() const {return qbit::make(delta,eta,1e-9,0.,json::object{});} // with this decay rate it doesn’t jump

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

} // anonymous


TEST_CASE("A qubit and a mode without coupling: Rabi oscillations beside a coherent state, as if each were alone — #103", "[physics][composite]")
{
  // The mode’s jumps leave no trace: a coherent state is an eigenstate of a, and the jump acts on the mode alone
  const RabiQubit q{3.,{.7,.4}};
  const CoherentMode m{40,2.,1.,{1.5,.5},{1.2,-.8}};

  const auto [dimQ,haQ,liQ,evQ,descrQ]=q.make();
  const auto [dimM,haM,liM,evM,descrM]=m.make();

  StateVector<2> psi{qbit::init(dcomp{0.}) % m.state()};

  Broadcaster<2,0> bQ{psi.extents};
  Broadcaster<2,1> bM{psi.extents};
  const auto ha{hana::make_tuple(bQ(haQ),bM(haM))};
  auto li{bQ(liQ)}; append(li,bM(liM));
  const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};

  const Sampled s{sample<2>(ha,li,ev,std::move(psi),Run{6.,.25})};

  CAPTURE(s.jumps);
  CHECK(deviation(s,{q.expected(),m.expected()})<1e-7);
  CHECK(s.jumps>5);
}


TEST_CASE("Three subsystems without coupling, the qubit on the middle axis: each as if it were alone — #103", "[physics][composite]")
{
  const CoherentMode a{14,-1.5,.8,{.5,-.3},{-.4,.3}};
  const RabiQubit q{-1.5,{0.,-.9}};
  const CoherentMode c{20,2.5,1.4,{1.1,.6},{.2,.9}};

  const auto [dimA,haA,liA,evA,descrA]=a.make();
  const auto [dimQ,haQ,liQ,evQ,descrQ]=q.make();
  const auto [dimC,haC,liC,evC,descrC]=c.make();

  StateVector<3> psi{a.state() % qbit::init(dcomp{0.}) % c.state()};

  Broadcaster<3,0> bA{psi.extents};
  Broadcaster<3,1> bQ{psi.extents};
  Broadcaster<3,2> bC{psi.extents};
  const auto ha{hana::make_tuple(bA(haA),bQ(haQ),bC(haC))};
  auto li{bA(liA)}; append(li,bQ(liQ)); append(li,bC(liC));
  const auto ev{hana::make_tuple(bA(evA),bQ(evQ),bC(evC))};

  const Sampled s{sample<3>(ha,li,ev,std::move(psi),Run{5.,.25})};

  CAPTURE(s.jumps);
  CHECK(deviation(s,{a.expected(),q.expected(),c.expected()})<1e-7);
  CHECK(s.jumps>0);
}


TEST_CASE("Four modes without coupling, each with its own cutoff, detuning, drive and loss: four coherent states — #103", "[physics][composite]")
{
  // The cutoffs differ on every axis, and are small, so the amplitudes have to be small as well. A truncated coherent
  // state is an eigenstate of the truncated a except for its top level, which a jump empties, since nothing comes down
  // into it; jumps that follow each other before the drive refills the levels empty one more each. With 0.01 to 0.04
  // photons, the top levels are occupied to less than the tolerance.
  const CoherentMode m0{4,1.,.5,{.05,.025},{.03,-.08}},
                     m1{5,-2.,1.,{-.20,.15},{.10,.05}},
                     m2{6,.5,1.5,{.20,-.15},{-.08,.10}},
                     m3{7,-1.,2.,{.30,.30},{.10,-.10}};

  const auto [dim0,ha0,li0,ev0,descr0]=m0.make();
  const auto [dim1,ha1,li1,ev1,descr1]=m1.make();
  const auto [dim2,ha2,li2,ev2,descr2]=m2.make();
  const auto [dim3,ha3,li3,ev3,descr3]=m3.make();

  StateVector<4> psi{m0.state() % m1.state() % m2.state() % m3.state()};

  Broadcaster<4,0> b0{psi.extents};
  Broadcaster<4,1> b1{psi.extents};
  Broadcaster<4,2> b2{psi.extents};
  Broadcaster<4,3> b3{psi.extents};
  const auto ha{hana::make_tuple(b0(ha0),b1(ha1),b2(ha2),b3(ha3))};
  auto li{b0(li0)}; append(li,b1(li1)); append(li,b2(li2)); append(li,b3(li3));
  const auto ev{hana::make_tuple(b0(ev0),b1(ev1),b2(ev2),b3(ev3))};

  const Sampled s{sample<4>(ha,li,ev,std::move(psi),Run{4.,.5})};

  CAPTURE(s.jumps); // few, at these photon numbers: the jumps of a system of this rank are checked as matrices below
  CHECK(deviation(s,{m0.expected(),m1.expected(),m2.expected(),m3.expected()})<1e-7);
}


TEST_CASE("Jaynes–Cummings as matrices: the composite’s H/i is −iH − ½ΣJ†J of the Kronecker products, to rounding — #103", "[physics][composite][jaynescummings]")
{
  // What the ensemble test of this system checks to a standard error, here deterministically
  const size_t cutoff=6;
  const double deltaQ=.8, gamma_m=.4, gamma_p=.05, deltaM=-.6, kappa=.5, nTh=.15;
  const dcomp etaQ{.3,.2}, etaM{.6,-.4}, g{1.2,.5};

  const auto [dimQ,haQ,liQ,evQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{});
  const auto [dimM,haM,liM,evM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{});

  const Extents<2> extents{2,cutoff};
  Broadcaster<2,0> bQ{extents};
  Broadcaster<2,1> bM{extents};
  const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g))};
  auto li{bQ(liQ)}; append(li,bM(liM));

  // the qubit is on axis 0, the fast index
  const CMatrix sigma{kron(identity(cutoff),lowering(2))}, a{kron(lowering(cutoff),identity(2))};
  const std::vector<CMatrix> J{std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()};
  const MasterEquation master{ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(a,deltaM,etaM)+coupling(sigma,a,g),J};

  CHECK(largest(matrixOfHamiltonian(extents,ha)-master.nonHermitian())<1e-13);
  checkJumps(extents,li,J);
}


TEST_CASE("A qubit coupled to two modes, as matrices: Broadcasters over one axis and over two, adjacent or not — #103", "[physics][composite]")
{
  // The coupling to the mode on axis 2 is lifted over the axes 0 and 2, with axis 1 between them
  const size_t cutoffB=4, cutoffC=5;
  const double deltaQ=-.7, gamma_m=.6, gamma_p=.1;
  const dcomp etaQ{.2,-.5}, gB{.9,-.4}, gC{-.3,1.1};

  const auto [dimQ,haQ,liQ,evQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{});
  const auto [dimB,haB,liB,evB,descrB]=mode::make(cutoffB,1.3,0.,dcomp{.4,.1},.5,.2,json::object{});
  const auto [dimC,haC,liC,evC,descrC]=mode::make(cutoffC,-.9,0.,dcomp{-.2,.6},.8,0.,json::object{});

  const Extents<3> extents{2,cutoffB,cutoffC};
  Broadcaster<3,0> bQ{extents};
  Broadcaster<3,1> bB{extents};
  Broadcaster<3,2> bC{extents};
  Broadcaster<3,0,1> bQB{extents};
  Broadcaster<3,0,2> bQC{extents};

  const auto ha{hana::make_tuple(bQ(haQ),bB(haB),bC(haC),
                                 bQB(jaynescummings::hamiltonian<0,1>(cutoffB,gB)),
                                 bQC(jaynescummings::hamiltonian<0,1>(cutoffC,gC)))};
  auto li{bQ(liQ)}; append(li,bB(liB)); append(li,bC(liC));

  // axis 0 is the fast index, axis 2 the slow one
  const CMatrix sigma{kron(identity(cutoffC),kron(identity(cutoffB),lowering(2)))},
                b{kron(identity(cutoffC),kron(lowering(cutoffB),identity(2)))},
                c{kron(lowering(cutoffC),kron(identity(cutoffB),identity(2)))};
  const std::vector<CMatrix> J{std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),
                               std::sqrt(2*.5*1.2)*b,std::sqrt(2*.5*.2)*b.adjoint(),
                               std::sqrt(2*.8)*c};
  const MasterEquation master{ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(b,1.3,{.4,.1})+ladderHamiltonian(c,-.9,{-.2,.6})
                              +coupling(sigma,b,gB)+coupling(sigma,c,gC),J};

  CHECK(largest(matrixOfHamiltonian(extents,ha)-master.nonHermitian())<1e-13);
  checkJumps(extents,li,J);
}


TEST_CASE("Two qubits and two modes, as matrices: four subsystems, and a coupling lifted over axes in descending order — #103", "[physics][composite]")
{
  // Qubits on the axes 0 and 2, modes on the axes 1 and 3. Each qubit is coupled to the mode after it, and the qubit on
  // axis 2 also to the mode on axis 1: the coupling takes the qubit first, so that one is lifted over the axes (2,1)
  const std::vector<size_t> dims{2,3,2,4};
  const dcomp g01{.9,-.4}, g23{-.3,1.1}, g21{.6,.7};

  const auto [dimQ0,haQ0,liQ0,evQ0,descrQ0]=qbit::make(-.7,dcomp{.2,-.5},.6,.1,json::object{});
  const auto [dimM1,haM1,liM1,evM1,descrM1]=mode::make(dims[1],1.3,0.,dcomp{.4,.1},.5,.2,json::object{});
  const auto [dimQ2,haQ2,liQ2,evQ2,descrQ2]=qbit::make(1.1,dcomp{-.3,.2},.3,0.,json::object{});
  const auto [dimM3,haM3,liM3,evM3,descrM3]=mode::make(dims[3],-.9,0.,dcomp{-.2,.6},.8,0.,json::object{});

  const Extents<4> extents{dims[0],dims[1],dims[2],dims[3]};
  Broadcaster<4,0> b0{extents};
  Broadcaster<4,1> b1{extents};
  Broadcaster<4,2> b2{extents};
  Broadcaster<4,3> b3{extents};
  Broadcaster<4,0,1> b01{extents};
  Broadcaster<4,2,3> b23{extents};
  Broadcaster<4,2,1> b21{extents};

  const auto ha{hana::make_tuple(b0(haQ0),b1(haM1),b2(haQ2),b3(haM3),
                                 b01(jaynescummings::hamiltonian<0,1>(dims[1],g01)),
                                 b23(jaynescummings::hamiltonian<0,1>(dims[3],g23)),
                                 b21(jaynescummings::hamiltonian<0,1>(dims[1],g21)))};
  auto li{b0(liQ0)}; append(li,b1(liM1)); append(li,b2(liQ2)); append(li,b3(liM3));

  const CMatrix s0{onAxis(dims,0,lowering(2))}, a1{onAxis(dims,1,lowering(dims[1]))}, s2{onAxis(dims,2,lowering(2))}, a3{onAxis(dims,3,lowering(dims[3]))};
  const std::vector<CMatrix> J{std::sqrt(2*.6)*s0,std::sqrt(2*.1)*s0.adjoint(),
                               std::sqrt(2*.5*1.2)*a1,std::sqrt(2*.5*.2)*a1.adjoint(),
                               std::sqrt(2*.3)*s2,
                               std::sqrt(2*.8)*a3};
  const MasterEquation master{ladderHamiltonian(s0,-.7,{.2,-.5})+ladderHamiltonian(a1,1.3,{.4,.1})+ladderHamiltonian(s2,1.1,{-.3,.2})+ladderHamiltonian(a3,-.9,{-.2,.6})
                              +coupling(s0,a1,g01)+coupling(s2,a3,g23)+coupling(s2,a1,g21),J};

  CHECK(largest(matrixOfHamiltonian(extents,ha)-master.nonHermitian())<1e-13);
  checkJumps(extents,li,J);
}
