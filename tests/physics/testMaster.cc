// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The master equation (#26–#29): its superoperators and its right-hand side against dense matrices, to rounding; its
// solution against that of the reference with dense matrices (Physics.h), which the ensembles of trajectories are
// compared with as well, and against what is known in closed form: the driven qubit in the regime of the Mollow
// triplet, the steady state of the optical Bloch equations, thermal equilibrium.
#include "Physics.h"

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "Qbit.h"

#include <catch2/catch_test_macros.hpp>

using namespace physics;

namespace {

/// A matrix with every element different from zero and from the others, and no symmetry
CMatrix probeMatrix(size_t dim)
{
  CMatrix res(dim,dim);
  for (size_t i=0; i<dim; ++i) for (size_t j=0; j<dim; ++j) res(i,j)=std::polar(1./(1.+.3*i+.2*j),.37*i*i-.53*j+.11*i*j);
  return res;
}

/// A density operator without any symmetry beyond its own: Hermitian, positive, of trace 1
CMatrix probeDensityOperator(size_t dim)
{
  const CMatrix m{probeMatrix(dim)};
  const CMatrix res{m*m.adjoint()};
  return res/res.trace();
}

template <size_t RANK>
void append(Liouvillian<RANK>& li, Liouvillian<RANK>&& more) {for (auto& l : more) li.push_back(std::move(l));}

/// What the right-hand side of the reference gives: Kρ + ρK† + ΣJρJ†
CMatrix lindbladian(const MasterEquation& master, const CMatrix& rho)
{
  const CMatrix K{master.nonHermitian()};
  CMatrix res{K*rho+rho*K.adjoint()};
  for (const CMatrix& j : master.J) res+=j*rho*j.adjoint();
  return res;
}

/// The right-hand side of Master at ρ, as a matrix
template <size_t RANK>
CMatrix derivativeOf(Extents<RANK> extents, const auto& ha, const Liouvillian<RANK>& li, const CMatrix& rho)
{
  const DensityOperator<RANK> in{densityOperator(extents,rho)};
  DensityOperator<RANK> out{extents,multiarray::zeroInit<dcomp>};
  const SliceOffsets<compileTimeOrdinals<RANK>,2*RANK> columnOffsets;
  const DensityOperatorConstView<RANK> view{in};
  master::derivative<RANK>(ha,li,0.,view,out.mutableView(),0.,columnOffsets(view));
  return matrix(out);
}

/// The values streamed by Qbit: the population of the lower state, and ⟨σ⟩
std::vector<double> qubitValues(const CMatrix& rho, const CMatrix& sigma)
{
  const dcomp s{expectation(rho,sigma)};
  return {expectation(rho,sigma*sigma.adjoint()).real(),s.real(),s.imag()};
}

/// The values streamed by Mode: ⟨n⟩, ⟨n²⟩ and ⟨a⟩
std::vector<double> modeValues(const CMatrix& rho, const CMatrix& a)
{
  const CMatrix n{a.adjoint()*a};
  const dcomp alpha{expectation(rho,a)};
  return {expectation(rho,n).real(),expectation(rho,n*n).real(),alpha.real(),alpha.imag()};
}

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

/// The defects that the steps of Master left in ρ before they were removed: rounding, since the right-hand side has
/// no trace and is Hermitian (with a superoperator of a wrong rate the trace is off by 1e-2 in a step)
void checkDefects(const Integrated& m)
{
  CAPTURE(m.maxNonHermiticity,m.maxTraceDeviation);
  CHECK(m.maxNonHermiticity<1e-13);
  CHECK(m.maxTraceDeviation<1e-13);
}

} // anonymous


TEST_CASE("The superoperator of every Lindblad is JρJ† of its jump — #28", "[physics][master]")
{
  // The recycling terms of the master equation have to be those of the jumps as they are truncated, with the same rates.
  // On a matrix without symmetry, to rounding.
  SECTION("Mode") {
    const size_t cutoff=7;
    for (auto [kappa,nTh] : {std::pair{1.,0.}, std::pair{10.,0.}, std::pair{.4,2.5}}) {
      const auto [dim,ha,li,ev,descr]=mode::make(cutoff,-3.,0.,dcomp{.6,-.3},kappa,nTh,json::object{});
      for (const auto& l : li) {
        const CMatrix J{matrixOfJump<1>({cutoff},l)}, rho{probeMatrix(cutoff)};
        CAPTURE(kappa,nTh,l.label);
        CHECK(largest(superoperatorOn<1>({cutoff},l,rho)-J*rho*J.adjoint())<1e-13);
      }
    }
  }

  SECTION("Qbit") {
    const auto [dim,ha,li,ev,descr]=qbit::make(2.,dcomp{.7,.2},1.5,.4,json::object{});
    for (const auto& l : li) {
      const CMatrix J{matrixOfJump<1>({2},l)}, rho{probeMatrix(2)};
      CAPTURE(l.label);
      CHECK(largest(superoperatorOn<1>({2},l,rho)-J*rho*J.adjoint())<1e-13);
    }
  }

  SECTION("lifted by Broadcasters, in a system of three subsystems") {
    const Extents<3> extents{2,3,4};
    const auto [dimQ,haQ,liQ,evQ,descrQ]=qbit::make(-.7,dcomp{.2,-.5},.6,.1,json::object{});
    const auto [dimB,haB,liB,evB,descrB]=mode::make(extents[1],1.3,0.,dcomp{.4,.1},.5,.2,json::object{});
    const auto [dimC,haC,liC,evC,descrC]=mode::make(extents[2],-.9,0.,dcomp{-.2,.6},.8,0.,json::object{});

    auto li{Broadcaster<3,0>{extents}(liQ)}; append(li,Broadcaster<3,1>{extents}(liB)); append(li,Broadcaster<3,2>{extents}(liC));

    const CMatrix rho{probeMatrix(24)};
    for (const auto& l : li) {
      const CMatrix J{matrixOfJump(extents,l)};
      CAPTURE(l.label);
      CHECK(largest(superoperatorOn(extents,l,rho)-J*rho*J.adjoint())<1e-13);
    }
  }
}


TEST_CASE("Master: the right-hand side is that of the Lindblad equation with dense matrices, and has no trace — #26", "[physics][master]")
{
  // Jaynes–Cummings with drive, detunings and four jump operators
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

  const CMatrix sigma{onAxis({2,cutoff},0,lowering(2))}, a{onAxis({2,cutoff},1,lowering(cutoff))};
  const MasterEquation master{
    ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(a,deltaM,etaM)+coupling(sigma,a,g),
    {std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

  const CMatrix rho{probeDensityOperator(2*cutoff)}, drhodt{derivativeOf(extents,ha,li,rho)};

  CHECK(largest(drhodt-lindbladian(master,rho))<1e-13);
  CHECK(std::abs(drhodt.trace())<1e-13);
  CHECK(largest(drhodt-drhodt.adjoint())<1e-13);

  SECTION("for a pure state without jumps, it is |dψ⟩⟨ψ| + |ψ⟩⟨dψ| of the state-vector code that it reuses") {
    StateVector<2> psi{extents,multiarray::zeroInit<dcomp>}, dpsidt{extents,multiarray::zeroInit<dcomp>};
    size_t i=0;
    for (dcomp& v : psi.dataStorage()) {v=std::polar(1./(1.+.1*i),.37*i*i); ++i;}
    applyHamiltonian<2>(ha,0.,psi,dpsidt.mutableView(),0.);
    const CVector v{amplitudes(psi)}, dv{amplitudes(dpsidt)};
    CHECK(largest(derivativeOf(extents,ha,Liouvillian<2>{},v*v.adjoint())-(dv*v.adjoint()+v*dv.adjoint()))<1e-13);
  }
}


TEST_CASE("Master, a resonantly driven qubit in the regime of the Mollow triplet: the closed solution of the Bloch equations — #29", "[physics][master][qbit]")
{
  // With Γ = 2γ₋ and the Rabi frequency Ω = 2|η| > Γ/4, the Bloch vector relaxes at three rates, which are the positions
  // and widths of the three lines of the fluorescence spectrum: −Γ/2, and −3Γ/4 ± iμ with μ = √(Ω² − Γ²/16).
  const double gamma_m=.5, Gamma=2*gamma_m, eta=2.5, Omega=2*eta, mu=std::sqrt(sqr(Omega)-sqr(Gamma)/16);

  const auto [dim,ha,li,ev,descr]=qbit::make(0.,dcomp{eta},gamma_m,0.,json::object{});
  const DeterministicRun r{8.,.05};

  SECTION("from the lower state, the population of the upper one rings at μ and decays at 3Γ/4") {
    const Integrated m{integrate<1>(ha,li,ev,DensityOperator<1>{qbit::init(dcomp{0.})},r)};

    double deviation=0;
    for (size_t k=0; k<m.times.size(); ++k) {
      const double t=m.times[k],
                   upper=sqr(Omega)/(2*sqr(Omega)+sqr(Gamma))*(1-std::exp(-.75*Gamma*t)*(std::cos(mu*t)+.75*Gamma/mu*std::sin(mu*t)));
      deviation=std::max({deviation, std::abs(m.values[k][0]-(1-upper)), std::abs(m.values[k][2])}); // ⟨σ⟩ stays real for a real η
    }
    CHECK(deviation<1e-7);
    checkDefects(m);
  }

  SECTION("the component of ⟨σ⟩ out of phase with the drive decays at Γ/2, whatever the rest does") {
    const dcomp psi1{.3,.6};
    const StateVector<1> psi{qbit::init(psi1)};
    const dcomp sigma0{psi(1)*std::conj(psi(0))};
    REQUIRE(std::abs(sigma0.imag())>.1);

    const Integrated m{integrate<1>(ha,li,ev,DensityOperator<1>{psi},r)};

    double deviation=0;
    for (size_t k=0; k<m.times.size(); ++k) deviation=std::max(deviation,std::abs(m.values[k][2]-sigma0.imag()*std::exp(-.5*Gamma*m.times[k])));
    CHECK(deviation<1e-7);
    checkDefects(m);
  }
}


TEST_CASE("Master, a detuned, driven, decaying qubit: the steady state of the optical Bloch equations — #29", "[physics][master][qbit]")
{
  // The upper state is populated with |η|²/(γ²+δ²+2|η|²), and ⟨σ⟩ = η(1−2p)/(γ−iδ). The reference goes there as well.
  const double delta=.5, gamma_m=.5;
  const dcomp eta{.6,-.3};
  const double p=sqrAbs(eta)/(sqr(gamma_m)+sqr(delta)+2*sqrAbs(eta));
  const dcomp sigmaSteady{eta*(1-2*p)/dcomp{gamma_m,-delta}};

  const auto [dim,ha,li,ev,descr]=qbit::make(delta,eta,gamma_m,0.,json::object{});
  const Integrated m{integrate<1>(ha,li,ev,DensityOperator<1>{qbit::init(dcomp{0.})},DeterministicRun{50.,50.})};

  CHECK(std::abs(m.values.back()[0]-(1-p))<1e-9);
  CHECK(std::abs(dcomp{m.values.back()[1],m.values.back()[2]}-sigmaSteady)<1e-9);
  checkDefects(m);

  const CMatrix sigma{lowering(2)};
  const MasterEquation master{ladderHamiltonian(sigma,delta,eta),{std::sqrt(2*gamma_m)*sigma}};
  const CMatrix rho{master.evolve(amplitudes(qbit::init(dcomp{0.})),{0.,50.},.02).back()};

  CHECK(largest(m.rho-rho)<1e-9);
  CHECK(std::abs(expectation(rho,sigma)-sigmaSteady)<1e-9);
}


TEST_CASE("The Bloch test: Master, an ensemble of trajectories and the analytic steady state of a driven qubit agree — #29", "[physics][master][qbit][ensemble]")
{
  // The system on which the master equation was seen to fail, and the acceptance test of its repair (#15)
  const double delta=.5, gamma_m=.5;
  const dcomp eta{2.5};

  const auto [dim,ha,li,ev,descr]=qbit::make(delta,eta,gamma_m,0.,json::object{});

  // the ensemble follows Master within its standard error …
  Run r{6.,.1,1e-6,1e-12};
  const Averaged a{ensemble<1>(ha,li,ev,qbit::init(dcomp{0.}),r,2000)};
  const Integrated m{integrate<1>(ha,li,ev,DensityOperator<1>{qbit::init(dcomp{0.})},DeterministicRun{6.,.1})};
  REQUIRE(m.times==a.times);

  const auto [inErrors,error]=deviation(a,m.values);
  CAPTURE(inErrors,error,a.jumps);
  CHECK(inErrors<5.);
  CHECK(error<.02);

  // … and Master arrives at the steady state of the optical Bloch equations
  const double p=sqrAbs(eta)/(sqr(gamma_m)+sqr(delta)+2*sqrAbs(eta));
  const Integrated steady{integrate<1>(ha,li,ev,DensityOperator<1>{qbit::init(dcomp{0.})},DeterministicRun{60.,60.})};
  CHECK(std::abs(steady.values.back()[0]-(1-p))<1e-9);
  CHECK(std::abs(dcomp{steady.values.back()[1],steady.values.back()[2]}-eta*(1-2*p)/dcomp{gamma_m,-delta})<1e-9);
  checkDefects(steady);
}


TEST_CASE("Master against the reference with dense matrices, which the ensembles of trajectories follow as well — #29", "[physics][master]")
{
  // The three systems of the ensemble tests (#52). This comparison is deterministic: it holds to the tolerance of the
  // two integrations, not to a standard error.
  SECTION("a strongly driven, decaying qubit with gain") {
    const double delta=.5, gamma_m=.5, gamma_p=.1;
    const dcomp eta{2.5};

    const auto [dim,ha,li,ev,descr]=qbit::make(delta,eta,gamma_m,gamma_p,json::object{});
    const Integrated m{integrate<1>(ha,li,ev,DensityOperator<1>{qbit::init(dcomp{0.})},DeterministicRun{6.,.1})};

    const CMatrix sigma{lowering(2)};
    const MasterEquation master{ladderHamiltonian(sigma,delta,eta),{std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint()}};

    std::vector<std::vector<double>> reference;
    const auto rhos{master.evolve(amplitudes(qbit::init(dcomp{0.})),m.times,2e-3)};
    for (const CMatrix& rho : rhos) reference.push_back(qubitValues(rho,sigma));

    CHECK(deviation(m.values,reference)<1e-7);
    CHECK(largest(m.rho-rhos.back())<1e-7);
    checkDefects(m);
  }

  SECTION("a mode from a Fock state to thermal equilibrium, with a drive") {
    const size_t cutoff=14;
    const double delta=1., kappa=.7, nTh=.6;
    const dcomp eta{.4,-.3};

    const auto [dim,ha,li,ev,descr]=mode::make(cutoff,delta,0.,eta,kappa,nTh,json::object{});
    const Integrated m{integrate<1>(ha,li,ev,DensityOperator<1>{mode::fock(3,cutoff)},DeterministicRun{4.,.2})};

    const CMatrix a{lowering(cutoff)};
    const MasterEquation master{ladderHamiltonian(a,delta,eta),{std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

    std::vector<std::vector<double>> reference;
    const auto rhos{master.evolve(amplitudes(mode::fock(3,cutoff)),m.times,2e-3)};
    for (const CMatrix& rho : rhos) reference.push_back(modeValues(rho,a));

    CHECK(deviation(m.values,reference)<1e-7);
    CHECK(largest(m.rho-rhos.back())<1e-7);
    checkDefects(m);
  }

  SECTION("Jaynes–Cummings with drive, detunings and four jump operators") {
    const size_t cutoff=7;
    const double deltaQ=.8, gamma_m=.4, gamma_p=.05, deltaM=-.6, kappa=.5, nTh=.15;
    const dcomp etaQ{.3,.2}, etaM{.6,-.4}, g{1.2,.5};

    const auto [dimQ,haQ,liQ,evQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{});
    const auto [dimM,haM,liM,evM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{});

    const StateVector<2> psi{qbit::init(dcomp{.6,.3}) % mode::coherent(dcomp{.7,-.2},cutoff)};

    Broadcaster<2,0> bQ{psi.extents};
    Broadcaster<2,1> bM{psi.extents};
    const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g))};
    auto li{bQ(liQ)}; append(li,bM(liM));
    const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};

    const Integrated m{integrate<2>(ha,li,ev,DensityOperator<2>{psi},DeterministicRun{3.,.2})};

    const CMatrix sigma{onAxis({2,cutoff},0,lowering(2))}, a{onAxis({2,cutoff},1,lowering(cutoff))};
    const MasterEquation master{
      ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(a,deltaM,etaM)+coupling(sigma,a,g),
      {std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

    std::vector<std::vector<double>> reference;
    const auto rhos{master.evolve(amplitudes(psi),m.times,2e-3)};
    for (const CMatrix& rho : rhos) {
      reference.push_back(qubitValues(rho,sigma));
      for (double v : modeValues(rho,a)) reference.back().push_back(v);
    }

    CHECK(deviation(m.values,reference)<1e-7);
    CHECK(largest(m.rho-rhos.back())<1e-7);
    checkDefects(m);
  }
}


TEST_CASE("Master takes a mode to thermal equilibrium: the Bose–Einstein distribution — #29", "[physics][master][mode]")
{
  // With the truncated operators the steady state is the truncated thermal distribution exactly (cf. the test of the
  // reference): this holds only if the loss and the gain of the master equation are those of the truncated jumps
  const size_t cutoff=12;
  const double kappa=1., nTh=.15, q=nTh/(nTh+1);

  const auto [dim,ha,li,ev,descr]=mode::make(cutoff,.7,0.,0.,kappa,nTh,json::object{});
  const Integrated m{integrate<1>(ha,li,ev,DensityOperator<1>{mode::coherent(dcomp{1.,-.5},cutoff)},DeterministicRun{24.,24.})};

  double deviation=0, coherence=0;
  for (size_t n=0; n<cutoff; ++n) for (size_t k=0; k<cutoff; ++k) {
    if (n==k) deviation=std::max(deviation,std::abs(m.rho(n,n)-(1-q)*std::pow(q,n)/(1-std::pow(q,cutoff))));
    else coherence=std::max(coherence,std::abs(m.rho(n,k)));
  }
  CHECK(deviation<1e-9);
  CHECK(coherence<1e-9);
  CHECK(std::abs(m.values.back()[0]-nTh)<1e-8);
  CHECK(std::abs(m.values.back()[1]-(2*nTh*nTh+nTh))<1e-8);
  checkDefects(m);
}
