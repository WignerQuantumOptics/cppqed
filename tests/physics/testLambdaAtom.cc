// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The physics of the multilevel system and of its coupling to a mode (#101), with a Λ atom: two ground states, 0 and 1,
// and an excited state, 2.
// - Raman transitions (the tests that v2 had as scripts only, #103): far from resonance the excited state can be
//   eliminated, and the two ground states are a two-level system, with two drives, and with a drive and a mode.
// - The dark state, which the two drives don’t couple to the excited state.
// - With every kind of term at once, the average of trajectories and Master against the reference with dense matrices.
#include "Physics.h"

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "MultiLevel.h"
#include "Qbit.h"

#include <catch2/catch_test_macros.hpp>

#include <numbers>

using namespace physics;
using multilevel::Transitions, multilevel::PerLevel;

namespace {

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

/// The values streamed by a system of levels: its populations
std::vector<double> populations(const CMatrix& rho, const std::vector<size_t>& dims)
{
  std::vector<double> res;
  for (size_t k=0; k<dims[0]; ++k) res.push_back(expectation(rho,onAxis(dims,0,ketBra(dims[0],k,k))).real());
  return res;
}

/// The values streamed by Mode: ⟨n⟩, ⟨n²⟩ and ⟨a⟩
std::vector<double> modeValues(const CMatrix& rho, const CMatrix& a)
{
  const CMatrix n{a.adjoint()*a};
  const dcomp alpha{expectation(rho,a)};
  return {expectation(rho,n).real(),expectation(rho,n*n).real(),alpha.real(),alpha.imag()};
}

/// The two drives of a Raman transition between the ground states of a Λ atom, detuned by δ from its excited state
/**
 * With dc₂/dt = iδc₂ + η₀c₀ + η₁c₁ and dc_k/dt = −η_k* c₂, far from resonance c₂ ≈ i(η₀c₀ + η₁c₁)/δ, and the ground
 * states obey i dc/dt = H_eff c with H_eff = (1/δ) [[|η₀|², η₀*η₁], [η₁*η₀, |η₁|²]]: a two-level system with the
 * coupling η₀*η₁/δ, whose levels are shifted by |η₀|²/δ and |η₁|²/δ.
 */
struct Raman
{
  double delta;
  dcomp eta0, eta1;

  /// The Rabi frequency: √(4|V|² + Δ²) with V = η₀*η₁/δ and Δ = (|η₁|²−|η₀|²)/δ, which is (|η₀|²+|η₁|²)/|δ|
  double frequency() const {return (sqrAbs(eta0)+sqrAbs(eta1))/std::abs(delta);}

  /// The population of level 1 at time t, from level 0
  double transferred(double t) const {return 4*sqrAbs(eta0)*sqrAbs(eta1)/sqr(sqrAbs(eta0)+sqrAbs(eta1))*sqr(std::sin(frequency()*t/2));}

  /// What limits the elimination: ε = (|η₀|²+|η₁|²)/δ², the scale of the population of the excited state
  /** That population reaches 4ε: the excited state starts empty, so its amplitude oscillates, at the frequency δ,
   *  between zero and twice the value that the elimination gives it. The ground states miss as much. */
  double smallParameter() const {return (sqrAbs(eta0)+sqrAbs(eta1))/sqr(delta);}

  /// The largest deviation of the populations of the two ground states from those of the two-level system, over a Rabi period and a tenth
  double deviation(Picture picture) const
  {
    const auto [levels,ha,li,ev,ex,descr]=multilevel::make<3>({{0.,0.,delta}},{{0,2,eta0},{1,2,eta1}},{},json::object{},picture);
    const double T=1.1*2*std::numbers::pi/frequency();
    const Evolved e{evolveClosed<1>(ha,ev,ex,multilevel::level(0,3),DeterministicRun{T,T/100,1e-7,1e-11})}; // far tighter than ε

    double res=std::abs(e.normSqr-1.);
    for (size_t k=0; k<e.times.size(); ++k)
      res=std::max({res,std::abs(e.values[k][1]-transferred(e.times[k])),std::abs(e.values[k][0]-(1-transferred(e.times[k])))});
    return res;
  }
};

} // anonymous


TEST_CASE("MultiLevel, a Λ atom with two drives far from resonance: Raman transitions between the ground states, as in a two-level system — #101, #103", "[physics][multilevel]")
{
  // v2’s Raman script, at a detuning where the test is short (the time to follow the fast oscillation of the excited
  // state through a Rabi period goes with 1/ε): ε = 4e-3
  const Raman raman{-135.,{6.,5.},{-3.,2.}};

  double deviationIP=0;
  for (Picture picture : pictures) {
    const double deviation=raman.deviation(picture);
    if (picture==Picture::interaction) deviationIP=deviation;
    CAPTURE(pictureName(picture),deviation,raman.smallParameter());
    CHECK(deviation<8*raman.smallParameter());
    CHECK(deviation>raman.smallParameter()); // and it is not a better description than it can be
  }

  // Twice as far from resonance with drives √2 times as strong, the two-level system is the same, and its
  // description twice as good
  const Raman farther{2*raman.delta,std::sqrt(2.)*raman.eta0,std::sqrt(2.)*raman.eta1};
  CHECK(std::abs(farther.frequency()-raman.frequency())<1e-14);
  const double deviationFarther=farther.deviation(Picture::interaction);
  CAPTURE(deviationIP,deviationFarther);
  CHECK(deviationFarther<.6*deviationIP);
  CHECK(deviationFarther>.4*deviationIP);

  // The two-level system is Qbit with the drive η₀η₁*/(iδ) and the detuning (|η₀|²−|η₁|²)/δ:
  // dc₁/dt = iδ_q c₁ + η_q c₀ for the qubit, and −i(|η₁|²−|η₀|²)/δ c₁ − i(η₁*η₀/δ) c₀ here, after a common phase.
  // The run of the qubit, whose population of the lower level is the closed formula the atom was compared with
  const dcomp etaQ{raman.eta0*std::conj(raman.eta1)/(1i*raman.delta)};
  const double deltaQ=(sqrAbs(raman.eta0)-sqrAbs(raman.eta1))/raman.delta, T=1.1*2*std::numbers::pi/raman.frequency();

  const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(deltaQ,etaQ,0.,0.,json::object{});
  const Evolved q{evolveClosed<1>(haQ,evQ,exQ,qbit::init(dcomp{0.}),DeterministicRun{T,T/100})};

  double deviationOfQubit=0;
  for (size_t k=0; k<q.times.size(); ++k) deviationOfQubit=std::max(deviationOfQubit,std::abs(q.values[k][0]-(1-raman.transferred(q.times[k]))));
  CAPTURE(deviationOfQubit);
  CHECK(deviationOfQubit<1e-8);
}


TEST_CASE("A Λ atom with a drive and a mode far from resonance: Raman transitions with a photon, at the frequency 2|ηg|√(n+1)/|δ| — #101, #103", "[physics][multilevel][jaynescummings]")
{
  // The drive on the transition 0–2 and the mode on 1–2: |0,n⟩ and |1,n+1⟩ are a two-level system with the coupling
  // η*g√(n+1)/δ, the way |1,n⟩ and |0,n+1⟩ are in the vacuum Rabi oscillation of a qubit and a mode. The shifts
  // |η|²/δ of the one and |g|²(n+1)/δ of the other are made up for by the detuning of level 1, so the exchange is full:
  // sin² of |ηg|√(n+1)t/|δ|.
  const size_t cutoff=5;
  const double deltaM=-3.; // of the mode; the transition notices only the sum of this and the detuning of level 1

  struct Case {double delta; dcomp eta, g; size_t n;};

  const auto deviationOf = [&] (const Case& c, Picture pictureL, Picture pictureM) {
    const double delta1=(sqrAbs(c.g)*(c.n+1)-sqrAbs(c.eta))/c.delta-deltaM, rabi=std::abs(c.eta*c.g)*std::sqrt(c.n+1.)/std::abs(c.delta), T=1.1*std::numbers::pi/rabi;

    const auto [levels,haL,liL,evL,exL,descrL]=multilevel::make<3>({{0.,delta1,c.delta}},{{0,2,c.eta}},{},json::object{},pictureL);
    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,0.,0.,0.,json::object{},pictureM);

    StateVector<2> psi{multilevel::level(0,3) % mode::fock(c.n,cutoff)};

    Broadcaster<2,0> bL{psi.extents};
    Broadcaster<2,1> bM{psi.extents};
    const auto ha{hana::make_tuple(bL(haL),bM(haM),jaynescummings::hamiltonian(3,cutoff,{{1,2,c.g}},exL,exM))};
    const auto ev{hana::make_tuple(bL(evL),bM(evM))};
    const auto ex{hana::make_tuple(bL(exL),bM(exM))};

    const Evolved e{evolveClosed<2>(ha,ev,ex,std::move(psi),DeterministicRun{T,T/100,1e-7,1e-11})};

    // the populations of the levels 0 and 1, and the photon number
    double res=std::abs(e.normSqr-1.);
    for (size_t k=0; k<e.times.size(); ++k) {
      const double exchanged=sqr(std::sin(rabi*e.times[k]));
      res=std::max({res,std::abs(e.values[k][0]-(1-exchanged)),std::abs(e.values[k][1]-exchanged),std::abs(e.values[k][3]-(c.n+exchanged))});
    }
    return res;
  };

  // what limits the elimination of the excited state, as with two drives: its population is up to four times this
  const auto smallParameter = [] (const Case& c) {return (sqrAbs(c.eta)+sqrAbs(c.g)*(c.n+1))/sqr(c.delta);};

  const Case vacuum{-95.,{4.,3.},{3.,-1.},0}; // ε = 4e-3

  // each of the three pictures for the levels, and for the mode
  double deviationIP=0;
  for (auto [pictureL,pictureM] : {std::pair{Picture::interaction,Picture::interaction},std::pair{Picture::unitaryInteraction,Picture::schrödinger},
                                   std::pair{Picture::schrödinger,Picture::unitaryInteraction}}) {
    const double deviation=deviationOf(vacuum,pictureL,pictureM);
    if (pictureL==Picture::interaction) deviationIP=deviation;
    CAPTURE(pictureName(pictureL),pictureName(pictureM),deviation,smallParameter(vacuum));
    CHECK(deviation<8*smallParameter(vacuum));
    CHECK(deviation>smallParameter(vacuum));
  }

  // with photons to begin with, the frequency has the √(n+1) of the mode
  {
    const Case c{vacuum.delta,vacuum.eta,vacuum.g,3};
    const double deviation=deviationOf(c,Picture::interaction,Picture::interaction);
    CAPTURE(deviation,smallParameter(c));
    CHECK(deviation<8*smallParameter(c));
  }

  // twice as far from resonance, with the same two-level system: twice as good
  const Case farther{2*vacuum.delta,std::sqrt(2.)*vacuum.eta,std::sqrt(2.)*vacuum.g,0};
  const double deviationFarther=deviationOf(farther,Picture::interaction,Picture::interaction);
  CAPTURE(deviationIP,deviationFarther);
  CHECK(deviationFarther<.6*deviationIP);
  CHECK(deviationFarther>.4*deviationIP);
}


TEST_CASE("A Λ atom on two-photon resonance: the dark state doesn’t evolve, and the decay of the excited state pumps the atom into it — #101", "[physics][multilevel][master]")
{
  // η₁|0⟩ − η₀|1⟩ is not coupled to the excited state: dc₂/dt = η₀c₀ + η₁c₁ = 0. It has no excited part, so it neither
  // decays nor jumps, whatever the detuning of the excited state.
  const double delta2=1.5, gamma0=.6, gamma1=.9;
  const dcomp eta0{1.2,.5}, eta1{-.7,1.1};
  const double S=sqrAbs(eta0)+sqrAbs(eta1);

  const PerLevel<double,3> deltas{{0.,0.,delta2}};
  const Transitions<dcomp> drives{{0,2,eta0},{1,2,eta1}};
  const Transitions<double> decays{{0,2,gamma0},{1,2,gamma1}};

  CVector dark(3); dark<<eta1,-eta0,0.; dark/=std::sqrt(S);
  const CMatrix darkProjector{dark*dark.adjoint()};

  const MasterEquation master{levelsHamiltonian({deltas.begin(),deltas.end()},drives),levelsJumps(3,decays)};
  std::vector<std::vector<double>> reference;

  for (Picture picture : pictures) {
    const auto [levels,ha,li,ev,ex,descr]=multilevel::make<3>(deltas,drives,decays,json::object{},picture);
    CAPTURE(pictureName(picture));

    { // a trajectory started in the dark state stays in it, without a jump
      const Sampled s{sample<1>(ha,li,ev,ex,multilevel::init({eta1,-eta0,0.}),Run{20.,.5})};
      double deviation=0;
      for (const auto& v : s.values) deviation=std::max({deviation,std::abs(v[0]-sqrAbs(eta1)/S),std::abs(v[1]-sqrAbs(eta0)/S),std::abs(v[2])});
      CHECK(deviation<1e-9);
      CHECK(s.jumps==0);
    }

    { // from level 0 the master equation arrives at the dark state. The transient against the dense reference, as for
      // the other systems (testMaster.cc)
      const Integrated transient{integrate<1>(ha,li,ev,ex,DensityOperator<1>{multilevel::level(0,3)},DeterministicRun{5.,.25})};
      if (reference.empty())
        for (const CMatrix& rho : master.evolve(amplitudes(multilevel::level(0,3)),transient.times,2e-3)) reference.push_back(populations(rho,{3}));
      CHECK(deviation(transient.values,reference)<1e-7);

      // and the steady state: a pure one, with the coherence of the dark state between the ground states
      const Integrated m{integrate<1>(ha,li,ev,ex,DensityOperator<1>{multilevel::level(0,3)},DeterministicRun{120.,10.})};
      CAPTURE(largest(m.rho-darkProjector));
      CHECK(largest(m.rho-darkProjector)<1e-7);
      CHECK(std::abs(m.rho(0,1)+eta1*std::conj(eta0)/S)<1e-7);
    }
  }
}


TEST_CASE("A Λ atom in a driven, lossy cavity, with every decay: the average of trajectories, and Master, follow the master equation — #101", "[physics][multilevel][jaynescummings][ensemble][master]")
{
  // The multilevel system, its coupling to a mode through a list, and their jumps, with the dephasing of two levels,
  // near resonance, where nothing can be eliminated. The reference knows of none of this: Kronecker products of dense matrices.
  const size_t cutoff=5;
  const PerLevel<double,3> deltas{{0.,.4,-1.1}}, dephasing{{0.,.2,.05}};
  const Transitions<dcomp> drives{{0,2,{1.3,-.4}}}, gs{{1,2,{1.1,.6}},{0,1,{-.3,.2}}};
  const Transitions<double> decays{{0,2,.5},{1,2,.3},{0,1,.1}};
  const double deltaM=-.6, kappa=.7, nTh=.1;
  const dcomp etaM{.5,-.3};

  const std::vector<size_t> dims{3,cutoff};
  const StateVector<2> psi{multilevel::init({dcomp{.8,0.},dcomp{.3,.4},dcomp{0.,.2}}) % mode::coherent(dcomp{.5,-.2},cutoff)};

  const CMatrix a{onAxis(dims,1,lowering(cutoff))};
  CMatrix H{onAxis(dims,0,levelsHamiltonian({deltas.begin(),deltas.end()},drives))+ladderHamiltonian(a,deltaM,etaM)};
  for (const auto& [i,j,g] : gs) H+=coupling(onAxis(dims,0,ketBra(3,i,j)),a,g);
  std::vector<CMatrix> J;
  for (const CMatrix& j : levelsJumps(3,decays)) J.push_back(onAxis(dims,0,j));
  for (const CMatrix& j : levelsPhaseFlips(3,dephasing)) J.push_back(onAxis(dims,0,j));
  J.insert(J.end(),{std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()});
  const MasterEquation master{H,J};

  // with steps of at most h; `evolve` normalizes the state, as the trajectories do
  const auto referenceAt = [&] (const std::vector<double>& times, double h) {
    std::vector<std::vector<double>> res;
    for (const CMatrix& rho : master.evolve(amplitudes(psi),times,h)) {
      res.push_back(populations(rho,dims));
      for (double v : modeValues(rho,a)) res.back().push_back(v);
    }
    return res;
  };

  const auto system = [&] (Picture picture) {
    auto [levels,haL,liL,evL,exL,descrL]=multilevel::make<3>(deltas,drives,decays,dephasing,json::object{},picture);
    auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{},picture);

    Broadcaster<2,0> bL{psi.extents};
    Broadcaster<2,1> bM{psi.extents};
    auto li{bL(liL)}; append(li,bM(liM));
    return std::make_tuple(hana::make_tuple(bL(haL),bM(haM),jaynescummings::hamiltonian(3,cutoff,gs,exL,exM)),std::move(li),
                           hana::make_tuple(bL(evL),bM(evM)),hana::make_tuple(bL(exL),bM(exM)));
  };

  SECTION("an ensemble of trajectories, to 5 standard errors") {
    const auto [ha,li,ev,ex]=system(Picture::interaction);
    Run r{2.,.25,1e-6,1e-12};
    const Averaged avr{ensemble<2>(ha,li,ev,ex,psi,r,400)};

    const auto [inErrors,error]=deviation(avr,referenceAt(avr.times,1e-2));
    CAPTURE(inErrors,error,avr.jumps);
    CHECK(inErrors<5.);
    CHECK(avr.jumps>400); // more than one for a trajectory
  }

  SECTION("Master, deterministically, in every picture") {
    std::vector<std::vector<double>> reference;
    for (Picture picture : pictures) {
      const auto [ha,li,ev,ex]=system(picture);
      const Integrated m{integrate<2>(ha,li,ev,ex,DensityOperator<2>{psi},DeterministicRun{2.,.25})};
      if (reference.empty()) reference=referenceAt(m.times,2e-3);
      CAPTURE(pictureName(picture),m.maxNonHermiticity,m.maxTraceDeviation);
      CHECK(deviation(m.values,reference)<1e-7);
      CHECK(m.maxNonHermiticity<1e-13);
      CHECK(m.maxTraceDeviation<(picture==Picture::interaction ? 1e-9 : 1e-13));
    }
  }
}
