// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The non-Hermitian Hamiltonians of Mode, Qbit and MultiLevel against their jump operators (#32, #33, #40, #101),
// thermal equilibrium along a quantum-jump trajectory, and the normalization of its initial state (#38).
#include "Mode.h"
#include "MultiLevel.h"
#include "Qbit.h"
#include "QuantumJumpMonteCarlo.h"

#include "pcg_random.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <sstream>

using namespace cppqedutils; using namespace quantumdata; using namespace quantumdynamics; using namespace quantumtrajectory;
using Catch::Matchers::WithinAbs;

namespace {

constexpr double tol = 1e-12;

/// A normalized state with every level occupied, the last one included
StateVector<1> probe(size_t dim)
{
  StateVector<1> psi({dim},multiarray::zeroInit<dcomp>);
  for (size_t n=0; n<dim; ++n) psi(n)=std::polar(1./(1.+n),.7*n*n);
  renorm(psi);
  return psi;
}

StateVector<1> level(size_t n, size_t dim)
{
  StateVector<1> psi({dim},multiarray::zeroInit<dcomp>);
  psi(n)=1.;
  return psi;
}

/// d‖ψ‖²/dt under a Hamiltonian, which adds (H/i)ψ to dψ/dt: 2 Re⟨ψ|(H/i)ψ⟩
double normSqrDerivative(const auto& ha, const StateVector<1>& psi)
{
  StateVector<1> dpsidt(psi.extents,multiarray::zeroInit<dcomp>);
  applyHamiltonian<1>(ha,0.,psi,dpsidt.mutableView(),0.);
  double res=0;
  for (size_t n=0; n<psi.extents[0]; ++n) res+=2*real(conj(psi(n))*dpsidt(n));
  return res;
}

/// What the integrating quantum-jump algorithm relies on: each rate is ‖Jψ‖², and the norm decays by their sum
void checkNormDecay(const auto& ha, const Liouvillian<1>& li, const StateVector<1>& psi)
{
  double sum=0;
  for (const auto& l : li) {
    const double rate=calculateRate<1>(l.rate,0.,psi);
    StateVector<1> jumped{copy(psi)};
    applyJump<1>(l.jump,0.,jumped.mutableView());
    CAPTURE(l.label);
    CHECK_THAT(rate, WithinAbs(normSqr(jumped),tol));
    sum+=rate;
  }
  CHECK_THAT(normSqrDerivative(ha,psi), WithinAbs(-sum,tol));
}

using Pars=trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating,pcg64>>;

/// A single trajectory in memory, sampled at intervals Dt up to T
auto sample(const auto& ha, const Liouvillian<1>& li, const auto& ev, const auto& ex, StateVector<1> psi, double T, double Dt)
{
  auto op=optionParser();
  Pars p{op};
  p.T=T; p.dc=0; p.Dt=Dt;
  auto traj{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},std::move(psi),p)};
  return run(traj,p,trajectory::observerNoOp,false,true);
}

/// The time average of the first streamed value, leaving out the transient before `from`
double timeAverage(const auto& stream, double from)
{
  double sum=0; size_t n=0;
  for (const auto& [t,dtDid,tdp] : stream) if (t>=from) {sum+=hana::at_c<0>(tdp).value; ++n;}
  return sum/n;
}

} // anonymous


TEST_CASE("Mode: the anti-Hermitian part of H is ½ΣJ†J of the truncated jumps, so d‖ψ‖²/dt = −Σ‖Jψ‖² — #32, #40", "[mode][qjmc]")
{
  const size_t cutoff=8;
  for (auto [kappa,nTh] : {std::pair{1.,0.}, std::pair{1.,1.}, std::pair{.4,2.5}}) {
    CAPTURE(kappa,nTh);
    // detuning, Kerr and drive are Hermitian. In the Schrödinger picture, where the whole Hamiltonian is in `ha`
    const auto [dim,ha,li,ev,ex,descr]=mode::make(cutoff,-3.,.2,dcomp{.6,-.3},kappa,nTh,json::object{},Picture::schrödinger);
    checkNormDecay(ha,li,probe(cutoff));
    checkNormDecay(ha,li,level(cutoff-1,cutoff)); // on the last level only loss acts: the truncated a† cannot raise it
    CHECK_THAT(normSqrDerivative(ha,level(0,cutoff)), WithinAbs(-2*kappa*nTh,tol)); // the vacuum decays by photon gain alone
  }
}


TEST_CASE("Qbit: the anti-Hermitian part of H is γ₋|1⟩⟨1| + γ₊|0⟩⟨0| + γ_φ, so d‖ψ‖²/dt = −Σ‖Jψ‖² — #32, #33", "[qbit][qjmc]")
{
  for (auto [gamma_m,gamma_p,gamma_phi] : {std::tuple{1.5,0.,0.}, std::tuple{1.5,.4,0.}, std::tuple{0.,.4,0.}, std::tuple{1.5,.4,.25}, std::tuple{0.,0.,.25}}) {
    CAPTURE(gamma_m,gamma_p,gamma_phi);
    const auto [dim,ha,li,ev,ex,descr]=qbit::make(2.,dcomp{.7,.2},gamma_m,gamma_p,gamma_phi,json::object{},Picture::schrödinger); // detuning and drive are Hermitian
    checkNormDecay(ha,li,probe(2));
    // the lower state decays by gain, the upper by loss, and both by the dephasing, a jump whose rate is the same in every state
    CHECK_THAT(normSqrDerivative(ha,level(0,2)), WithinAbs(-2*(gamma_p+gamma_phi),tol));
    CHECK_THAT(normSqrDerivative(ha,level(1,2)), WithinAbs(-2*(gamma_m+gamma_phi),tol));
  }
}


TEST_CASE("MultiLevel: the anti-Hermitian part of H is Σγ|j⟩⟨j| over the decays from j, plus Σγ of the phase flips, so d‖ψ‖²/dt = −Σ‖Jψ‖² — #32, #101", "[multilevel][qjmc]")
{
  // decays out of three of the four levels, two of them from the same one, in both directions; two levels that
  // dephase. Detunings and drives are Hermitian. In the Schrödinger picture, where the whole Hamiltonian is in `ha`
  const multilevel::PerLevel<double,4> deltas{{0.,.7,-1.3,2.1}}, dephasing{{0.,.05,.15,0.}};
  const multilevel::Transitions<dcomp> drives{{0,2,{.6,-.3}},{1,3,{-.2,.9}}};
  const multilevel::Transitions<double> decays{{0,2,.4},{1,2,.3},{3,1,.25},{0,3,.2}};

  const auto [levels,ha,li,ev,ex,descr]=multilevel::make<4>(deltas,drives,decays,dephasing,json::object{},Picture::schrödinger);
  REQUIRE(li.size()==6);
  checkNormDecay(ha,li,probe(4));
  // a phase flip comes at the same rate in every state: without the dephasing nothing would leave level 0
  CHECK_THAT(normSqrDerivative(ha,level(0,4)), WithinAbs(-2*.2,tol));
  CHECK_THAT(normSqrDerivative(ha,level(1,4)), WithinAbs(-2*(.25+.2),tol));
  CHECK_THAT(normSqrDerivative(ha,level(2,4)), WithinAbs(-2*(.4+.3+.2),tol));
  CHECK_THAT(normSqrDerivative(ha,level(3,4)), WithinAbs(-2*(.2+.2),tol));
}


TEST_CASE("QJMC: the initial state is normalized, and its norm recorded — #38", "[qjmc]")
{
  const auto [cutoff,ha,li,ev,ex,descr]=mode::make(6,0.,0.,0.,1.,0.,json::object{});
  auto op=optionParser();
  Pars p{op};

  // 3|1⟩: one photon, not nine
  StateVector<1> psi{mode::fock(1,cutoff)};
  for (dcomp& v : psi.dataStorage()) v*=3.;

  auto traj{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},std::move(psi),p)};

  CHECK_THAT(normSqr(traj.psi), WithinAbs(1.,tol));
  CHECK_THAT(hana::at_c<0>(temporalDataPoint(traj)).value, WithinAbs(1.,tol));
  CHECK_THAT(logIntro(traj).at("Quantum-Jump Monte Carlo").as_object().at("normOfInitialState").as_double(), WithinAbs(3.,tol));

  // an initial condition read as an array on its own is normalized as well
  std::ostringstream oss(std::ios_base::binary);
  {
    StateVector<1> fromFile{mode::fock(2,cutoff)};
    for (dcomp& v : fromFile.dataStorage()) v*=.5;
    oarchive oar(oss);
    oar & trajectory::SerializationMetadata{"CArray",trajectory::SerializationMetadata::ARRAY_ONLY,1} & fromFile;
  }
  std::istringstream iss(oss.str(),std::ios_base::binary);
  iarchive iar(iss);
  trajectory::ReadState<decltype(traj)>::_(traj,iar);

  CHECK_THAT(normSqr(traj.psi), WithinAbs(1.,tol));
  CHECK_THAT(hana::at_c<0>(temporalDataPoint(traj)).value, WithinAbs(2.,tol));

  // a state without norm is refused
  const auto fromZero = [&] {
    return qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},StateVector<1>{{cutoff},multiarray::zeroInit<dcomp>},p);
  };
  CHECK_THROWS_AS(fromZero(), std::runtime_error);
}


TEST_CASE("QJMC: a step that ends in a jump returns the log of the jump, also when it is found by bisection — #41", "[qjmc]")
{
  const auto [cutoff,ha,li,ev,ex,descr]=mode::make(25,0.,0.,0.,1.,1.,json::object{});
  auto op=optionParser();
  Pars p{op};
  auto traj{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},mode::fock(0,cutoff),p)};

  size_t logged=0;
  while (getTime(traj)<20.) logged+=step(traj,20.-getTime(traj)).contains("jump");

  const size_t jumps=logOutro(traj).at("QJMC").as_object().at("Jump trajectory").as_array().size();
  CHECK(jumps>20);
  CHECK(logged==jumps);
}


TEST_CASE("run(): in Dt mode the trajectory is streamed at the multiples of Dt, with no last step of rounding size — #96", "[qjmc][trajectory]")
{
  const auto [cutoff,ha,li,ev,ex,descr]=mode::make(10,0.,0.,0.,1.,.5,json::object{});
  const auto stream{sample(ha,li,ev,ex,mode::fock(0,cutoff),1.,.1)}; // ten times 0.1 added up fall short of 1

  REQUIRE(stream.size()==11);
  size_t k=0, offGrid=0, tinySteps=0;
  for (const auto& [t,dtDid,tdp] : stream) {offGrid+=(t!=k*.1); tinySteps+=(k && dtDid<1e-10); ++k;}
  CHECK(offGrid==0);
  CHECK(tinySteps==0);
}


TEST_CASE("Mode: started from vacuum, a thermal mode reaches ⟨n⟩ = n_th along a trajectory — #32", "[mode][qjmc][physics]")
{
  const double kappa=1., nTh=1.;
  const auto [cutoff,ha,li,ev,ex,descr]=mode::make(25,0.,0.,0.,kappa,nTh,json::object{});
  const auto stream{sample(ha,li,ev,ex,mode::fock(0,cutoff),400.,.1)};

  // n(t) jumps between Fock states, with variance n_th(n_th+1) = 2 and correlation time 1/(2κ):
  // the standard deviation of its average over T = 400 is about √(2/T) = 0.07
  CHECK_THAT(timeAverage(stream,5.), WithinAbs(nTh,.3));
}


TEST_CASE("Qbit: with loss and gain, the lower state is occupied with γ₋/(γ₋+γ₊) along a trajectory — #32, #33", "[qbit][qjmc][physics]")
{
  const double gamma_m=1., gamma_p=.5;
  const auto [dim,ha,li,ev,ex,descr]=qbit::make(0.,0.,gamma_m,gamma_p,json::object{});
  const auto stream{sample(ha,li,ev,ex,level(0,2),400.,.1)};

  // a telegraph process with variance 2/9 and correlation time 1/(2(γ₋+γ₊)): standard deviation of the average about 0.02
  CHECK_THAT(timeAverage(stream,5.), WithinAbs(gamma_m/(gamma_m+gamma_p),.1));
}
