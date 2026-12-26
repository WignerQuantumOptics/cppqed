// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The master equation (#26–#29): its superoperators and its right-hand side against dense matrices, to rounding; its
// solution against that of the reference with dense matrices (Physics.h), which the ensembles of trajectories are
// compared with as well, and against what is known in closed form: the driven qubit in the regime of the Mollow
// triplet, the steady state of the optical Bloch equations, thermal equilibrium.
// In the interaction picture, in its unitary part and in the Schrödinger picture (#30): with a propagator that is not
// unitary, the jump terms have to be applied to the density operator of the Schrödinger picture.
#include "Physics.h"

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "MultiLevel.h"
#include "Qbit.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/generators/catch_generators.hpp>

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

/// The right-hand side of Master at ρ, at the time tau since the interaction picture coincided with the Schrödinger picture, as a matrix
template <size_t RANK>
CMatrix derivativeOf(Extents<RANK> extents, const auto& ha, const Liouvillian<RANK>& li, const auto& ex, const CMatrix& rho, double tau=0.)
{
  const DensityOperator<RANK> in{densityOperator(extents,rho)};
  DensityOperator<RANK> out{extents,multiarray::zeroInit<dcomp>};
  master::Workspace<RANK> workspace{extents};
  master::derivative<RANK>(ha,li,ex,tau,in,out.mutableView(),0.,workspace);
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

/// The defects that the steps of Master left in ρ before they were removed (with a superoperator of a wrong rate the
/// trace is off by 1e-2 in a step)
/**
 * The right-hand side is Hermitian and has no trace. In the Schrödinger picture, and with a unitary propagator, the
 * ODE engine then conserves the trace exactly, and what is left is rounding. With a propagator that is not unitary,
 * the trace in the Schrödinger picture is not an invariant of the equation that the engine integrates, and is
 * conserved to its tolerance, which is 1e-10 in these tests.
 */
void checkDefects(const Integrated& m, Picture picture)
{
  CAPTURE(pictureName(picture),m.maxNonHermiticity,m.maxTraceDeviation);
  CHECK(m.maxNonHermiticity<1e-13);
  CHECK(m.maxTraceDeviation<(picture==Picture::interaction ? 1e-9 : 1e-13));
}

} // anonymous


TEST_CASE("The superoperator of every Lindblad is JρJ† of its jump — #28", "[physics][master]")
{
  // The recycling terms of the master equation have to be those of the jumps as they are truncated, with the same rates.
  // On a matrix without symmetry, to rounding.
  SECTION("Mode") {
    const size_t cutoff=7;
    for (auto [kappa,nTh] : {std::pair{1.,0.}, std::pair{10.,0.}, std::pair{.4,2.5}}) {
      const auto [dim,ha,li,ev,ex,descr]=mode::make(cutoff,-3.,0.,dcomp{.6,-.3},kappa,nTh,json::object{});
      for (const auto& l : li) {
        const CMatrix J{matrixOfJump<1>({cutoff},l)}, rho{probeMatrix(cutoff)};
        CAPTURE(kappa,nTh,l.label);
        CHECK(largest(superoperatorOn<1>({cutoff},l,rho)-J*rho*J.adjoint())<1e-13);
      }
    }
  }

  SECTION("Qbit") {
    const auto [dim,ha,li,ev,ex,descr]=qbit::make(2.,dcomp{.7,.2},1.5,.4,.25,json::object{}); // loss, gain and dephasing
    REQUIRE(li.size()==3);
    for (const auto& l : li) {
      const CMatrix J{matrixOfJump<1>({2},l)}, rho{probeMatrix(2)};
      CAPTURE(l.label);
      CHECK(largest(superoperatorOn<1>({2},l,rho)-J*rho*J.adjoint())<1e-13);
    }
  }

  SECTION("MultiLevel") {
    // decays in both directions, two from the same level, and the phase flips of two levels
    const auto [levels,ha,li,ev,ex,descr]=multilevel::make<4>({},{{0,2,{.6,-.3}}},{{0,2,.4},{1,2,.3},{3,1,.25},{0,3,.2}},{{0.,.05,.15,0.}},json::object{});
    REQUIRE(li.size()==6);
    for (const auto& l : li) {
      const CMatrix J{matrixOfJump<1>({4},l)}, rho{probeMatrix(4)};
      CAPTURE(l.label);
      CHECK(largest(superoperatorOn<1>({4},l,rho)-J*rho*J.adjoint())<1e-13);
    }
  }

  SECTION("lifted by Broadcasters, in a system of three subsystems") {
    const Extents<3> extents{2,3,4};
    const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(-.7,dcomp{.2,-.5},.6,.1,json::object{});
    const auto [dimB,haB,liB,evB,exB,descrB]=mode::make(extents[1],1.3,0.,dcomp{.4,.1},.5,.2,json::object{});
    const auto [dimC,haC,liC,evC,exC,descrC]=mode::make(extents[2],-.9,0.,dcomp{-.2,.6},.8,0.,json::object{});

    auto li{Broadcaster<3,0>{extents}(liQ)}; append(li,Broadcaster<3,1>{extents}(liB)); append(li,Broadcaster<3,2>{extents}(liC));

    const CMatrix rho{probeMatrix(24)};
    for (const auto& l : li) {
      const CMatrix J{matrixOfJump(extents,l)};
      CAPTURE(l.label);
      CHECK(largest(superoperatorOn(extents,l,rho)-J*rho*J.adjoint())<1e-13);
    }
  }
}


TEST_CASE("Master: the right-hand side is that of the Lindblad equation with dense matrices, in every picture — #26, #30", "[physics][master][picture]")
{
  // Jaynes–Cummings with drive, detunings and four jump operators
  const size_t cutoff=6;
  const double deltaQ=.8, gamma_m=.4, gamma_p=.05, deltaM=-.6, kappa=.5, nTh=.15;
  const dcomp etaQ{.3,.2}, etaM{.6,-.4}, g{1.2,.5};

  const Extents<2> extents{2,cutoff};
  const CMatrix sigma{onAxis({2,cutoff},0,lowering(2))}, a{onAxis({2,cutoff},1,lowering(cutoff))};
  const MasterEquation master{
    ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(a,deltaM,etaM)+coupling(sigma,a,g),
    {std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

  const CMatrix rhoI{probeDensityOperator(2*cutoff)};

  for (Picture picture : pictures) {
    const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{},picture);
    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{},picture);

    Broadcaster<2,0> bQ{extents};
    Broadcaster<2,1> bM{extents};
    const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g,exQ,exM))};
    const auto ex{hana::make_tuple(bQ(exQ),bM(exM))};
    auto li{bQ(liQ)}; append(li,bM(liM));

    const CMatrix F{freeGenerator({2,cutoff},{exQ.spectrum,exM.spectrum})};

    // With ρ = U ρ_I U† and U = e^{Fτ}, the equation for ρ_I is dρ_I/dτ = U⁻¹ [L(ρ) − Fρ − ρF†] U⁻†, L being the Lindbladian
    for (double tau : {0.,.3,-.2}) {
      CMatrix U{CMatrix::Zero(F.rows(),F.cols())};
      for (Eigen::Index k=0; k<F.rows(); ++k) U(k,k)=std::exp(tau*F(k,k));
      const CMatrix rho{U*rhoI*U.adjoint()}, Uinverse{U.inverse()},
                    expected{Uinverse*(lindbladian(master,rho)-F*rho-rho*F.adjoint())*Uinverse.adjoint()},
                    drhodt{derivativeOf(extents,ha,li,ex,rhoI,tau)};

      CAPTURE(pictureName(picture),tau);
      CHECK(largest(drhodt-expected)<1e-12*(1+largest(expected)));
      CHECK(largest(drhodt-drhodt.adjoint())<1e-13*(1+largest(expected)));
      if (picture!=Picture::interaction) CHECK(std::abs(drhodt.trace())<1e-13); // the trace of ρ_I is that of ρ if U is unitary
    }

    { // for a pure state without jumps, it is |dψ⟩⟨ψ| + |ψ⟩⟨dψ| of the state-vector code that it reuses
      StateVector<2> psi{extents,multiarray::zeroInit<dcomp>}, dpsidt{extents,multiarray::zeroInit<dcomp>};
      size_t i=0;
      for (dcomp& v : psi.dataStorage()) {v=std::polar(1./(1.+.1*i),.37*i*i); ++i;}
      applyHamiltonian<2>(ha,.3,psi,dpsidt.mutableView(),0.);
      const CVector v{amplitudes(psi)}, dv{amplitudes(dpsidt)};
      CAPTURE(pictureName(picture));
      CHECK(largest(derivativeOf(extents,ha,Liouvillian<2>{},ex,v*v.adjoint(),.3)-(dv*v.adjoint()+v*dv.adjoint()))<1e-13);
    }
  }
}


TEST_CASE("Master, a resonantly driven qubit in the regime of the Mollow triplet: the closed solution of the Bloch equations — #29", "[physics][master][qbit]")
{
  // With Γ = 2γ₋ and the Rabi frequency Ω = 2|η| > Γ/4, the Bloch vector relaxes at three rates, which are the positions
  // and widths of the three lines of the fluorescence spectrum: −Γ/2, and −3Γ/4 ± iμ with μ = √(Ω² − Γ²/16).
  const double gamma_m=.5, Gamma=2*gamma_m, eta=2.5, Omega=2*eta, mu=std::sqrt(sqr(Omega)-sqr(Gamma)/16);

  const DeterministicRun r{8.,.05};

  const Picture picture=GENERATE(Picture::interaction,Picture::unitaryInteraction,Picture::schrödinger);
  const auto [dim,ha,li,ev,ex,descr]=qbit::make(0.,dcomp{eta},gamma_m,0.,json::object{},picture);

  SECTION("from the lower state, the population of the upper one rings at μ and decays at 3Γ/4") {
    const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{qbit::init(dcomp{0.})},r)};

    double deviation=0;
    for (size_t k=0; k<m.times.size(); ++k) {
      const double t=m.times[k],
                   upper=sqr(Omega)/(2*sqr(Omega)+sqr(Gamma))*(1-std::exp(-.75*Gamma*t)*(std::cos(mu*t)+.75*Gamma/mu*std::sin(mu*t)));
      deviation=std::max({deviation, std::abs(m.values[k][0]-(1-upper)), std::abs(m.values[k][2])}); // ⟨σ⟩ stays real for a real η
    }
    CHECK(deviation<1e-7);
    checkDefects(m,picture);
  }

  SECTION("the component of ⟨σ⟩ out of phase with the drive decays at Γ/2, whatever the rest does") {
    const dcomp psi1{.3,.6};
    const StateVector<1> psi{qbit::init(psi1)};
    const dcomp sigma0{psi(1)*std::conj(psi(0))};
    REQUIRE(std::abs(sigma0.imag())>.1);

    const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{psi},r)};

    double deviation=0;
    for (size_t k=0; k<m.times.size(); ++k) deviation=std::max(deviation,std::abs(m.values[k][2]-sigma0.imag()*std::exp(-.5*Gamma*m.times[k])));
    CHECK(deviation<1e-7);
    checkDefects(m,picture);
  }
}


TEST_CASE("Master, a detuned, driven, decaying qubit: the steady state of the optical Bloch equations — #29", "[physics][master][qbit]")
{
  // The upper state is populated with |η|²/(γ²+δ²+2|η|²), and ⟨σ⟩ = η(1−2p)/(γ−iδ). The reference goes there as well.
  const double delta=.5, gamma_m=.5;
  const dcomp eta{.6,-.3};
  const double p=sqrAbs(eta)/(sqr(gamma_m)+sqr(delta)+2*sqrAbs(eta));
  const dcomp sigmaSteady{eta*(1-2*p)/dcomp{gamma_m,-delta}};

  const CMatrix sigma{lowering(2)};
  const MasterEquation master{ladderHamiltonian(sigma,delta,eta),{std::sqrt(2*gamma_m)*sigma}};
  const CMatrix rho{master.evolve(amplitudes(qbit::init(dcomp{0.})),{0.,50.},.02).back()};

  CHECK(std::abs(expectation(rho,sigma)-sigmaSteady)<1e-9);

  for (Picture picture : pictures) {
    const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,eta,gamma_m,0.,json::object{},picture);
    const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{qbit::init(dcomp{0.})},DeterministicRun{50.,50.})};

    CAPTURE(pictureName(picture));
    CHECK(std::abs(m.values.back()[0]-(1-p))<1e-9);
    CHECK(std::abs(dcomp{m.values.back()[1],m.values.back()[2]}-sigmaSteady)<1e-9);
    CHECK(largest(m.rho-rho)<1e-9);
    checkDefects(m,picture);
  }
}


TEST_CASE("Autostop: the master equation of a driven, decaying qubit stops by itself in its steady state — #60", "[physics][master][qbit][autostop]")
{
  // The same steady state. The approach to it is at the rate γ, so the lines, a time 1 apart, come to agree to 1e-8
  // at t = 34: the run asked to go on to 1000 ends there, with the steady state to about that precision.
  const double delta=.5, gamma_m=.5;
  const dcomp eta{.6,-.3};
  const double p=sqrAbs(eta)/(sqr(gamma_m)+sqr(delta)+2*sqrAbs(eta));
  const dcomp sigmaSteady{eta*(1-2*p)/dcomp{gamma_m,-delta}};

  for (Picture picture : pictures) {
    const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,eta,gamma_m,0.,json::object{},picture);

    DeterministicRun r{1000.,1.};
    r.p.autoStopRepetition=3; r.p.autoStopEpsilonRel=1e-8; r.p.autoStopEpsilonAbs=1e-12;
    const Integrated stopped{integrate<1>(ha,li,ev,ex,DensityOperator<1>{qbit::init(dcomp{0.})},r)};

    CAPTURE(pictureName(picture),stopped.times.back());
    CHECK(stopped.times.back()>30.); CHECK(stopped.times.back()<60.);
    CHECK_THAT(stopped.values.back()[0], Catch::Matchers::WithinAbs(1-p,1e-7));
    CHECK(std::abs(dcomp{stopped.values.back()[1],stopped.values.back()[2]}-sigmaSteady)<1e-7);

    // The rule, on what was streamed: the last line agrees with each of the three before it, the population as a
    // real number and ⟨σ⟩ as a complex one, and the line before the last did not yet do so
    const auto agree = [&] (size_t i, size_t j) {
      const auto& a=stopped.values[i]; const auto& b=stopped.values[j];
      const dcomp sa{a[1],a[2]}, sb{b[1],b[2]};
      return std::abs(a[0]-b[0])<=1e-12+1e-8*std::max(std::abs(a[0]),std::abs(b[0])) && std::abs(sa-sb)<=1e-12+1e-8*std::max(std::abs(sa),std::abs(sb));
    };
    const size_t last=stopped.values.size()-1;
    CHECK( (agree(last-3,last) && agree(last-2,last) && agree(last-1,last)) );
    CHECK(!(agree(last-4,last-1) && agree(last-3,last-1) && agree(last-2,last-1)));

    // without the repetition the run goes to its end
    DeterministicRun whole{80.,1.};
    CHECK(integrate<1>(ha,li,ev,ex,DensityOperator<1>{qbit::init(dcomp{0.})},whole).times.back()==80.);
  }
}


TEST_CASE("The Bloch test: Master, an ensemble of trajectories and the analytic steady state of a driven qubit agree — #29", "[physics][master][qbit][ensemble]")
{
  // The system on which the master equation was seen to fail, and the acceptance test of its repair (#15)
  const double delta=.5, gamma_m=.5;
  const dcomp eta{2.5};

  const Picture picture=Picture::interaction; // of both
  const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,eta,gamma_m,0.,json::object{},picture);

  // the ensemble follows Master within its standard error …
  Run r{6.,.1,1e-6,1e-12};
  const Averaged a{ensemble<1>(ha,li,ev,ex,qbit::init(dcomp{0.}),r,2000)};
  const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{qbit::init(dcomp{0.})},DeterministicRun{6.,.1})};
  REQUIRE(m.times==a.times);

  const auto [inErrors,error]=deviation(a,m.values);
  CAPTURE(inErrors,error,a.jumps);
  CHECK(inErrors<5.);
  CHECK(error<.02);

  // … and Master arrives at the steady state of the optical Bloch equations
  const double p=sqrAbs(eta)/(sqr(gamma_m)+sqr(delta)+2*sqrAbs(eta));
  const Integrated steady{integrate<1>(ha,li,ev,ex,DensityOperator<1>{qbit::init(dcomp{0.})},DeterministicRun{60.,60.})};
  CHECK(std::abs(steady.values.back()[0]-(1-p))<1e-9);
  CHECK(std::abs(dcomp{steady.values.back()[1],steady.values.back()[2]}-eta*(1-2*p)/dcomp{gamma_m,-delta})<1e-9);
  checkDefects(steady,picture);
}


TEST_CASE("Master against the reference with dense matrices, which the ensembles of trajectories follow as well — #29", "[physics][master]")
{
  // The three systems of the ensemble tests (#52). This comparison is deterministic: it holds to the tolerance of the
  // two integrations, not to a standard error.
  SECTION("a strongly driven, decaying qubit with gain") {
    const double delta=.5, gamma_m=.5, gamma_p=.1;
    const dcomp eta{2.5};

    const CMatrix sigma{lowering(2)};
    const MasterEquation master{ladderHamiltonian(sigma,delta,eta),{std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint()}};
    std::vector<std::vector<double>> reference;
    CMatrix last;

    for (Picture picture : pictures) {
      const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,eta,gamma_m,gamma_p,json::object{},picture);
      const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{qbit::init(dcomp{0.})},DeterministicRun{6.,.1})};

      if (reference.empty()) {
        const auto rhos{master.evolve(amplitudes(qbit::init(dcomp{0.})),m.times,2e-3)};
        for (const CMatrix& rho : rhos) reference.push_back(qubitValues(rho,sigma));
        last=rhos.back();
      }

      CAPTURE(pictureName(picture));
      CHECK(deviation(m.values,reference)<1e-7);
      CHECK(largest(m.rho-last)<1e-7);
      checkDefects(m,picture);
    }
  }

  SECTION("a mode from a Fock state to thermal equilibrium, with a drive") {
    const size_t cutoff=14;
    const double delta=1., kappa=.7, nTh=.6;
    const dcomp eta{.4,-.3};

    const CMatrix a{lowering(cutoff)};
    const MasterEquation master{ladderHamiltonian(a,delta,eta),{std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};
    std::vector<std::vector<double>> reference;
    CMatrix last;

    for (Picture picture : pictures) {
      const auto [dim,ha,li,ev,ex,descr]=mode::make(cutoff,delta,0.,eta,kappa,nTh,json::object{},picture);
      const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{mode::fock(3,cutoff)},DeterministicRun{4.,.2})};

      if (reference.empty()) {
        const auto rhos{master.evolve(amplitudes(mode::fock(3,cutoff)),m.times,2e-3)};
        for (const CMatrix& rho : rhos) reference.push_back(modeValues(rho,a));
        last=rhos.back();
      }

      CAPTURE(pictureName(picture));
      CHECK(deviation(m.values,reference)<1e-7);
      CHECK(largest(m.rho-last)<1e-7);
      checkDefects(m,picture);
    }
  }

  SECTION("Jaynes–Cummings with drive, detunings and four jump operators") {
    const size_t cutoff=7;
    const double deltaQ=.8, gamma_m=.4, gamma_p=.05, deltaM=-.6, kappa=.5, nTh=.15;
    const dcomp etaQ{.3,.2}, etaM{.6,-.4}, g{1.2,.5};

    const StateVector<2> psi{qbit::init(dcomp{.6,.3}) % mode::coherent(dcomp{.7,-.2},cutoff)};

    const CMatrix sigma{onAxis({2,cutoff},0,lowering(2))}, a{onAxis({2,cutoff},1,lowering(cutoff))};
    const MasterEquation master{
      ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(a,deltaM,etaM)+coupling(sigma,a,g),
      {std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};
    std::vector<std::vector<double>> reference;
    CMatrix last;

    for (Picture picture : pictures) {
      const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{},picture);
      const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{},picture);

      Broadcaster<2,0> bQ{psi.extents};
      Broadcaster<2,1> bM{psi.extents};
      const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g,exQ,exM))};
      auto li{bQ(liQ)}; append(li,bM(liM));
      const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};
      const auto ex{hana::make_tuple(bQ(exQ),bM(exM))};

      const Integrated m{integrate<2>(ha,li,ev,ex,DensityOperator<2>{psi},DeterministicRun{3.,.2})};

      if (reference.empty()) {
        const auto rhos{master.evolve(amplitudes(psi),m.times,2e-3)};
        for (const CMatrix& rho : rhos) {
          reference.push_back(qubitValues(rho,sigma));
          for (double v : modeValues(rho,a)) reference.back().push_back(v);
        }
        last=rhos.back();
      }

      CAPTURE(pictureName(picture));
      CHECK(deviation(m.values,reference)<1e-7);
      CHECK(largest(m.rho-last)<1e-7);
      checkDefects(m,picture);
    }
  }
}


TEST_CASE("Master takes a mode to thermal equilibrium: the Bose–Einstein distribution — #29", "[physics][master][mode]")
{
  // With the truncated operators the steady state is the truncated thermal distribution exactly (cf. the test of the
  // reference): this holds only if the loss and the gain of the master equation are those of the truncated jumps
  const size_t cutoff=12;
  const double kappa=1., nTh=.15, q=nTh/(nTh+1);

  for (Picture picture : pictures) {
    const auto [dim,ha,li,ev,ex,descr]=mode::make(cutoff,.7,0.,0.,kappa,nTh,json::object{},picture);
    const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{mode::coherent(dcomp{1.,-.5},cutoff)},DeterministicRun{24.,24.})};

    double deviation=0, coherence=0;
    for (size_t n=0; n<cutoff; ++n) for (size_t k=0; k<cutoff; ++k) {
      if (n==k) deviation=std::max(deviation,std::abs(m.rho(n,n)-(1-q)*std::pow(q,n)/(1-std::pow(q,cutoff))));
      else coherence=std::max(coherence,std::abs(m.rho(n,k)));
    }
    CAPTURE(pictureName(picture));
    CHECK(deviation<1e-9);
    CHECK(coherence<1e-9);
    CHECK(std::abs(m.values.back()[0]-nTh)<1e-8);
    CHECK(std::abs(m.values.back()[1]-(2*nTh*nTh+nTh))<1e-8);
    checkDefects(m,picture);
  }
}


TEST_CASE("Dephasing is a phase flip: the coherences decay at 4γ, and no trajectory changes its populations — #101", "[physics][master][qbit][multilevel][ensemble][dephasing]")
{
  // v2’s dephasing, the jump √(2γ)(1 − 2|i⟩⟨i|) for level i. Under the master equation the coherence between the
  // levels i and j decays at 4(γ_i + γ_j) and the populations stay. On a trajectory every jump changes the sign of
  // one amplitude: the populations stay there as well, and so does the size of every coherence. (The jump onto the
  // level, which has the same master equation, would end with the whole population in one level.)
  SECTION("Qbit: the polarization decays at 4γ_φ") {
    const double delta=.7, gamma_phi=.3, T=2.;
    const dcomp psi1{.48,.36}; // the amplitude of the upper level
    const double lower=1-sqrAbs(psi1);
    const dcomp sigma0{psi1*std::sqrt(lower)};

    const auto expected = [&] (double t) {
      const dcomp sigma{sigma0*std::exp(dcomp{-4*gamma_phi,delta}*t)};
      return std::vector<double>{lower,sigma.real(),sigma.imag()};
    };

    for (Picture picture : pictures) {
      const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,0.,0.,0.,gamma_phi,json::object{},picture);
      REQUIRE(li.size()==1);
      const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{qbit::init(psi1)},DeterministicRun{T,.1})};
      std::vector<std::vector<double>> reference;
      for (double t : m.times) reference.push_back(expected(t));
      CAPTURE(pictureName(picture));
      CHECK(deviation(m.values,reference)<1e-7);
      checkDefects(m,picture);
    }

    const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,0.,0.,0.,gamma_phi,json::object{});

    // a single trajectory, with its jumps
    const Sampled s{sample<1>(ha,li,ev,ex,qbit::init(psi1),Run{10.,.5})};
    double population=0, coherence=0;
    for (const auto& v : s.values) {population=std::max(population,std::abs(v[0]-lower)); coherence=std::max(coherence,std::abs(std::abs(dcomp{v[1],v[2]})-std::abs(sigma0)));}
    CAPTURE(s.jumps,population,coherence);
    CHECK(s.jumps>2);
    CHECK(population<1e-9);
    CHECK(coherence<1e-9);

    // and the average of trajectories has the polarization of the master equation
    Run r{T,.25,1e-6,1e-12};
    const Averaged avr{ensemble<1>(ha,li,ev,ex,qbit::init(psi1),r,400)};
    std::vector<std::vector<double>> reference;
    for (double t : avr.times) reference.push_back(expected(t));
    const auto [inErrors,error]=physics::deviation(avr,reference);
    CAPTURE(inErrors,error,avr.jumps);
    CHECK(inErrors<5.);
  }

  SECTION("MultiLevel: the coherence between two levels decays at four times the sum of their rates") {
    const multilevel::PerLevel<double,3> deltas{{0.,.5,-.8}}, dephasing{{.1,0.,.25}};
    const std::vector<dcomp> amplitudes{{.6,0.},{.48,.36},{0.,.52915026221291812}}; // of norm 1
    const double T=1.5;

    for (Picture picture : pictures) {
      const auto [levels,ha,li,ev,ex,descr]=multilevel::make<3>(deltas,{},{},dephasing,json::object{},picture);
      REQUIRE(li.size()==2);
      const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{multilevel::init(amplitudes)},DeterministicRun{T,.25})};

      double populations=0, coherences=0;
      for (const auto& v : m.values) for (size_t k=0; k<3; ++k) populations=std::max(populations,std::abs(v[k]-sqrAbs(amplitudes[k])));
      for (size_t i=0; i<3; ++i) for (size_t j=0; j<3; ++j) if (i!=j)
        coherences=std::max(coherences,std::abs(m.rho(i,j)-amplitudes[i]*std::conj(amplitudes[j])*std::exp(dcomp{-4*(dephasing[i]+dephasing[j]),deltas[i]-deltas[j]}*T)));
      CAPTURE(pictureName(picture),populations,coherences);
      CHECK(populations<1e-7);
      CHECK(coherences<1e-7);
      checkDefects(m,picture);
    }

    const auto [levels,ha,li,ev,ex,descr]=multilevel::make<3>(deltas,{},{},dephasing,json::object{});
    const Sampled s{sample<1>(ha,li,ev,ex,multilevel::init(amplitudes),Run{10.,.5})};
    double populations=0;
    for (const auto& v : s.values) for (size_t k=0; k<3; ++k) populations=std::max(populations,std::abs(v[k]-sqrAbs(amplitudes[k])));
    CAPTURE(s.jumps,populations);
    CHECK(s.jumps>2);
    CHECK(populations<1e-9);
  }
}
