// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// Physics against analytic results (#52, #103): single trajectories against closed formulas where the trajectory is
// deterministic, and ensembles of trajectories against the master equation with dense matrices.
#include "Physics.h"

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "Qbit.h"

#include <catch2/catch_test_macros.hpp>

using namespace physics;

namespace {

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

} // anonymous


TEST_CASE("Mode: a driven, damped mode stays in a coherent state, whose amplitude relaxes to η/(κ−iδ) — #52", "[physics][mode]")
{
  // dα/dt = −(κ−iδ)α + η. A coherent state is an eigenstate of the jump operator, so every trajectory follows this,
  // whenever its jumps come.
  const size_t cutoff=40;
  const double delta=2., kappa=1.;
  const dcomp eta{1.5,.5}, z{kappa,-delta}, steady{eta/z};

  const auto [dim,ha,li,ev,descr]=mode::make(cutoff,delta,0.,eta,kappa,0.,json::object{});
  const Run r{6.,.25};

  for (dcomp alpha0 : {dcomp{0.}, dcomp{1.2,-.8}}) {
    const Sampled s{sample<1>(ha,li,ev,mode::coherent(alpha0,cutoff),r)};
    double deviation=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      const dcomp alpha{steady+(alpha0-steady)*std::exp(-z*s.times[k])};
      const double n=sqrAbs(alpha);
      deviation=std::max({deviation, std::abs(s.values[k][0]-n), std::abs(s.values[k][1]-(n*n+n)), std::abs(dcomp{s.values[k][2],s.values[k][3]}-alpha)});
    }
    CAPTURE(alpha0,s.jumps);
    CHECK(deviation<1e-7);
    CHECK(s.jumps>5); // the jumps are there, and leave no trace
  }
}


TEST_CASE("Qbit: Rabi oscillations at √(4|η|²+δ²), with amplitude 4|η|²/(4|η|²+δ²) — #52", "[physics][qbit]")
{
  const double gamma=1e-9; // a trajectory needs a jump operator; with this rate it doesn’t jump, and the decay stays below the tolerance
  const Run r{8.,.1};

  for (auto [delta,eta] : {std::pair{0.,dcomp{1.2}}, std::pair{3.,dcomp{.7,.4}}, std::pair{-1.5,dcomp{0.,-.9}}}) {
    const auto [dim,ha,li,ev,descr]=qbit::make(delta,eta,gamma,0.,json::object{});
    const Sampled s{sample<1>(ha,li,ev,qbit::init(dcomp{0.}),r)};

    const double Omega=std::sqrt(4*sqrAbs(eta)+sqr(delta));
    double deviation=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      const double sine=std::sin(Omega*s.times[k]/2), cosine=std::cos(Omega*s.times[k]/2);
      const double upper=4*sqrAbs(eta)/sqr(Omega)*sqr(sine);                         // the population of the upper state
      const dcomp sigma{(2.*eta/Omega)*sine*dcomp{cosine,delta/Omega*sine}};          // ⟨σ⟩ = ψ₁ψ₀*
      deviation=std::max({deviation, std::abs(s.values[k][0]-(1-upper)), std::abs(dcomp{s.values[k][1],s.values[k][2]}-sigma)});
    }
    CAPTURE(delta,eta);
    CHECK(deviation<1e-7);
    CHECK(s.jumps==0);
  }
}


TEST_CASE("Jaynes–Cummings: the vacuum Rabi oscillation, and its frequency 2|g|√(n+1) with n photons — #52", "[physics][jaynescummings]")
{
  // the upper state with n photons and the lower state with n+1 exchange their populations: cos² and sin² of |g|√(n+1)t
  const size_t cutoff=8;
  const double tiny=1e-9; // the rates of the two jump operators: see the test of the Rabi oscillations
  const Run r{5.,.05};

  const auto [dimQ,haQ,liQ,evQ,descrQ]=qbit::make(0.,0.,tiny,0.,json::object{});
  const auto [dimM,haM,liM,evM,descrM]=mode::make(cutoff,0.,0.,0.,tiny,0.,json::object{});

  for (dcomp g : {dcomp{1.3}, std::polar(.8,1.1)}) for (size_t n : {0uz,1uz,3uz}) {
    StateVector<2> psi{qbit::init(dcomp{1.}) % mode::fock(n,cutoff)};

    Broadcaster<2,0> bQ{psi.extents};
    Broadcaster<2,1> bM{psi.extents};
    const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g))};
    auto li{bQ(liQ)};
    for (auto& l : bM(liM)) li.push_back(std::move(l));
    const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};

    const Sampled s{sample<2>(ha,li,ev,std::move(psi),r)};

    double deviation=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      const double exchanged=sqr(std::sin(std::abs(g)*std::sqrt(n+1.)*s.times[k]));
      deviation=std::max({deviation, std::abs(s.values[k][0]-exchanged), std::abs(s.values[k][3]-(n+exchanged))});
    }
    CAPTURE(g,n);
    CHECK(deviation<1e-7);
    CHECK(s.jumps==0);
  }
}


TEST_CASE("Schrödinger equation: the Rabi oscillations of closed systems, with the norm conserved — #26", "[physics][closed]")
{
  const DeterministicRun r{8.,.1};

  SECTION("a driven qubit") {
    for (auto [delta,eta] : {std::pair{0.,dcomp{1.2}}, std::pair{3.,dcomp{.7,.4}}, std::pair{-1.5,dcomp{0.,-.9}}}) {
      const auto [dim,ha,li,ev,descr]=qbit::make(delta,eta,0.,0.,json::object{});
      const Evolved e{evolveClosed<1>(ha,ev,qbit::init(dcomp{0.}),r)};

      const double Omega=std::sqrt(4*sqrAbs(eta)+sqr(delta));
      double deviation=0;
      for (size_t k=0; k<e.times.size(); ++k) {
        const double sine=std::sin(Omega*e.times[k]/2), cosine=std::cos(Omega*e.times[k]/2);
        const dcomp sigma{(2.*eta/Omega)*sine*dcomp{cosine,delta/Omega*sine}};
        deviation=std::max({deviation, std::abs(e.values[k][0]-(1-4*sqrAbs(eta)/sqr(Omega)*sqr(sine))), std::abs(dcomp{e.values[k][1],e.values[k][2]}-sigma)});
      }
      CAPTURE(delta,eta);
      CHECK(deviation<1e-7);
      CHECK(std::abs(e.normSqr-1)<1e-8);
    }
  }

  SECTION("a qubit and a mode exchanging one excitation at 2|g|√(n+1)") {
    const size_t cutoff=8, n=2;
    const dcomp g{.8,1.1};
    const auto [dimQ,haQ,liQ,evQ,descrQ]=qbit::make(0.,0.,0.,0.,json::object{});
    const auto [dimM,haM,liM,evM,descrM]=mode::make(cutoff,0.,0.,0.,0.,0.,json::object{});

    StateVector<2> psi{qbit::init(dcomp{1.}) % mode::fock(n,cutoff)};
    Broadcaster<2,0> bQ{psi.extents};
    Broadcaster<2,1> bM{psi.extents};
    const auto ha{hana::make_tuple(jaynescummings::hamiltonian<0,1>(cutoff,g))};
    const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};

    const Evolved e{evolveClosed<2>(ha,ev,std::move(psi),r)};

    double deviation=0;
    for (size_t k=0; k<e.times.size(); ++k) {
      const double exchanged=sqr(std::sin(std::abs(g)*std::sqrt(n+1.)*e.times[k]));
      deviation=std::max({deviation, std::abs(e.values[k][0]-exchanged), std::abs(e.values[k][3]-(n+exchanged))});
    }
    CHECK(deviation<1e-7);
    CHECK(std::abs(e.normSqr-1)<1e-8);
  }
}


TEST_CASE("Mode with a second drive at another frequency: a Hamiltonian that depends on time, and a state that stays coherent — #103", "[physics][mode]")
{
  // In the frame of the first drive the second one rotates at their difference Δ: H₂(t) = i(η′e^{iΔt} a† − η′*e^{−iΔt} a).
  // Then dα/dt = −(κ−iδ)α + η + η′e^{iΔt}, and the state stays coherent, so the jumps leave no trace here either.
  const size_t cutoff=40;
  const double delta=2., kappa=1., Delta=5.;
  const dcomp eta{1.,.5}, etaOther{.8,-.6}, alpha0{.6,-.4}, z{kappa,-delta};

  auto [dim,haMode,li,ev,descr]=mode::make(cutoff,delta,0.,eta,kappa,0.,json::object{});

  // The form of a Hamiltonian term that receives the time itself (the last argument is the instant from which the
  // interaction picture is counted, of no use here)
  double earliest=1., latest=-1.;
  const auto secondDrive = [=,&earliest,&latest] (double t, StateVectorConstView<1> psi, StateVectorView<1> dpsidt, double) {
    earliest=std::min(earliest,t); latest=std::max(latest,t);
    const dcomp c{etaOther*std::exp(1i*Delta*t)}; // H₂/i = c a† − c* a
    for (size_t n=0; n+1<cutoff; ++n) {
      const double root=std::sqrt(n+1.);
      dpsidt(n+1)+=c*root*psi(n); dpsidt(n)-=std::conj(c)*root*psi(n+1);
    }
  };

  const auto ha{hana::make_tuple(std::move(haMode),secondDrive)};
  const Run r{6.,.25};
  const Sampled s{sample<1>(ha,li,ev,mode::coherent(alpha0,cutoff),r)};

  double deviation=0;
  for (size_t k=0; k<s.times.size(); ++k) {
    const double t=s.times[k];
    const dcomp decay{std::exp(-z*t)}, alpha{alpha0*decay+eta/z*(1.-decay)+etaOther*(std::exp(1i*Delta*t)-decay)/(z+1i*Delta)};
    const double n=sqrAbs(alpha);
    deviation=std::max({deviation, std::abs(s.values[k][0]-n), std::abs(s.values[k][1]-(n*n+n)), std::abs(dcomp{s.values[k][2],s.values[k][3]}-alpha)});
  }
  CAPTURE(s.jumps,earliest,latest);
  CHECK(deviation<1e-7);
  CHECK(s.jumps>5);
  CHECK(earliest==0.); // the time of the trajectory, from its start …
  CHECK(latest>5.);    // … towards its end, and not the time since the last step
}


TEST_CASE("Qbit, weakly driven: ⟨σ⟩ obeys the equation of a driven, damped oscillator — #103", "[physics][qbit]")
{
  // dσ/dt = −(γ−iδ)σ + η(1 − 2σ†σ), and far from saturation the last factor is 1: the Heisenberg–Langevin test of v2.
  // The decay rate is large here, in contrast to the Rabi oscillations above.
  const double delta=1000., gamma=100.;
  const dcomp eta{.1,-.08}, z{gamma,-delta}, steady{eta/z};

  const auto [dim,ha,li,ev,descr]=qbit::make(delta,eta,gamma,0.,json::object{});
  const Run r{.1,.001}; // ten decay times, sixteen periods of the detuning
  const Sampled s{sample<1>(ha,li,ev,qbit::init(dcomp{0.}),r)};

  double deviation=0;
  for (size_t k=0; k<s.times.size(); ++k)
    deviation=std::max(deviation,std::abs(dcomp{s.values[k][1],s.values[k][2]}-steady*(1.-std::exp(-z*s.times[k]))));

  // the neglected term is 2σ†σ of the drive, which is up to 8|η/z|² = 1e-7 while σ overshoots to twice its steady value
  CAPTURE(deviation/std::abs(steady),sqrAbs(steady));
  CHECK(deviation<1e-5*std::abs(steady));
  CHECK(s.jumps==0);
}


TEST_CASE("Jaynes–Cummings far from saturation: two coupled, driven, damped oscillators — #103", "[physics][jaynescummings]")
{
  // With the qubit near its lower state, σ behaves as the amplitude of a second oscillator:
  //   dσ/dt = −(γ−iδ_q)σ − g a + η_q
  //   da/dt = −(κ−iδ_m)a + g*σ + η_m
  // The parameters of the QbitMode test of v2, with the drives a hundred times weaker
  const size_t cutoff=5;
  const double deltaQ=-1000., gamma=100., deltaM=-62., kappa=10.;
  const dcomp g{80.,10.}, etaQ{-.08,.01}, etaM{.01,.08};

  const auto [dimQ,haQ,liQ,evQ,descrQ]=qbit::make(deltaQ,etaQ,gamma,0.,json::object{});
  const auto [dimM,haM,liM,evM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,0.,json::object{});

  StateVector<2> psi{qbit::init(dcomp{0.}) % mode::fock(0,cutoff)};

  Broadcaster<2,0> bQ{psi.extents};
  Broadcaster<2,1> bM{psi.extents};
  const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g))};
  auto li{bQ(liQ)};
  for (auto& l : bM(liM)) li.push_back(std::move(l));
  const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};

  const Run r{.3,.003};
  const Sampled s{sample<2>(ha,li,ev,std::move(psi),r)};

  CMatrix M(2,2); M << dcomp{gamma,-deltaQ}, g, -std::conj(g), dcomp{kappa,-deltaM};
  CVector b(2); b << etaQ, etaM;

  double deviation=0, scale=0;
  for (size_t k=0; k<s.times.size(); ++k) {
    const CVector x{linearRelaxation(M,b,CVector::Zero(2),s.times[k])};
    deviation=std::max({deviation, std::abs(dcomp{s.values[k][1],s.values[k][2]}-x(0)), std::abs(dcomp{s.values[k][5],s.values[k][6]}-x(1))});
    scale=std::max(scale,std::abs(x(0)));
  }

  // the neglected terms are of the relative size of the population of the upper state, 1e-7
  CAPTURE(deviation,scale);
  CHECK(scale>1e-4);
  CHECK(deviation<1e-5*scale);
  CHECK(s.jumps==0);
}


TEST_CASE("Qbit, strongly driven and decaying: the average of trajectories follows the optical Bloch equations — #52", "[physics][qbit][ensemble]")
{
  // The regime of the Mollow triplet: the Rabi frequency 2|η| = 5 is well above the linewidth, and the Bloch vector
  // goes to its steady state in an oscillation damped at three quarters of the decay rate, beside a part that decays monotonically
  const double delta=.5, gamma_m=.5, gamma_p=.1;
  const dcomp eta{2.5};

  const auto [dim,ha,li,ev,descr]=qbit::make(delta,eta,gamma_m,gamma_p,json::object{});
  Run r{6.,.1,1e-6,1e-12};
  const Averaged a{ensemble<1>(ha,li,ev,qbit::init(dcomp{0.}),r,2000)};

  const CMatrix sigma{lowering(2)};
  const MasterEquation master{ladderHamiltonian(sigma,delta,eta),{std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint()}};

  std::vector<std::vector<double>> reference;
  for (const CMatrix& rho : master.evolve(amplitudes(qbit::init(dcomp{0.})),a.times)) reference.push_back(qubitValues(rho,sigma));

  const auto [inErrors,error]=deviation(a,reference);
  CAPTURE(inErrors,error,a.jumps);
  CHECK(inErrors<5.);
  CHECK(error<.02); // the comparison is as sharp as this
}


TEST_CASE("Mode: from a Fock state to thermal equilibrium, the average of trajectories follows the master equation — #52", "[physics][mode][ensemble]")
{
  const size_t cutoff=14;
  const double delta=1., kappa=.7, nTh=.6;
  const dcomp eta{.4,-.3};

  const auto [dim,ha,li,ev,descr]=mode::make(cutoff,delta,0.,eta,kappa,nTh,json::object{});
  Run r{4.,.2,1e-6,1e-12};
  const Averaged avr{ensemble<1>(ha,li,ev,mode::fock(3,cutoff),r,1000)};

  // the truncated operators on both sides: the gain acts on every level but the last
  const CMatrix a{lowering(cutoff)};
  const MasterEquation master{ladderHamiltonian(a,delta,eta),{std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

  std::vector<std::vector<double>> reference;
  for (const CMatrix& rho : master.evolve(amplitudes(mode::fock(3,cutoff)),avr.times)) reference.push_back(modeValues(rho,a));

  const auto [inErrors,error]=deviation(avr,reference);
  CAPTURE(inErrors,error,avr.jumps);
  CHECK(inErrors<5.);
  CHECK(reference.back()[0]<1.5); // from three photons towards the thermal number, with the drive on top
}


TEST_CASE("The reference itself: the master equation takes a mode to the Bose–Einstein distribution — #103", "[physics][mode][reference]")
{
  // The ensembles are compared with the master equation with dense matrices at every instant, ⟨n²⟩ included. Here that
  // reference is compared with what is known in closed form: with truncated operators the steady state is the
  // truncated thermal distribution exactly, p_n ∝ (n_th/(n_th+1))ⁿ, by detailed balance between neighbouring levels.
  const size_t cutoff=12;
  const double kappa=1., nTh=.15;

  const CMatrix a{lowering(cutoff)};
  const MasterEquation master{ladderHamiltonian(a,.7,0.),{std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

  // From a coherent state, whose coherences have to go, at the rate κ. Only the end matters, so the steps are long
  const CMatrix rho{master.evolve(amplitudes(mode::coherent(dcomp{1.,-.5},cutoff)),{0.,24.},.02).back()};

  const double q=nTh/(nTh+1);
  double deviation=0, coherence=0;
  for (size_t n=0; n<cutoff; ++n) for (size_t m=0; m<cutoff; ++m) {
    if (n==m) deviation=std::max(deviation,std::abs(rho(n,n)-(1-q)*std::pow(q,n)/(1-std::pow(q,cutoff))));
    else coherence=std::max(coherence,std::abs(rho(n,m)));
  }
  CHECK(deviation<1e-9);
  CHECK(coherence<1e-9);

  // at this cutoff the truncation is below the tolerance: ⟨n⟩ = n_th, ⟨n²⟩ = 2n_th² + n_th
  const std::vector<double> values{modeValues(rho,a)};
  CHECK(std::abs(values[0]-nTh)<1e-8);
  CHECK(std::abs(values[1]-(2*nTh*nTh+nTh))<1e-8);
}


TEST_CASE("Jaynes–Cummings with drive, detunings and losses: the average of trajectories follows the master equation — #52", "[physics][jaynescummings][ensemble]")
{
  // Everything at once: both subsystems lifted by Broadcasters, their coupling, four jump operators.
  // The reference knows of none of this: Kronecker products of dense matrices.
  const size_t cutoff=7;
  const double deltaQ=.8, gamma_m=.4, gamma_p=.05, deltaM=-.6, kappa=.5, nTh=.15;
  const dcomp etaQ{.3,.2}, etaM{.6,-.4}, g{1.2,.5};

  const auto [dimQ,haQ,liQ,evQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{});
  const auto [dimM,haM,liM,evM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{});

  const StateVector<2> psi{qbit::init(dcomp{.6,.3}) % mode::coherent(dcomp{.7,-.2},cutoff)};

  Broadcaster<2,0> bQ{psi.extents};
  Broadcaster<2,1> bM{psi.extents};
  const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g))};
  auto li{bQ(liQ)};
  for (auto& l : bM(liM)) li.push_back(std::move(l));
  const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};

  Run r{3.,.2,1e-6,1e-12};
  const Averaged avr{ensemble<2>(ha,li,ev,psi,r,800)};

  // the qubit is on axis 0, the fast index; the coupling is H = i(g* σa† − g σ†a)
  const CMatrix sigma{kron(identity(cutoff),lowering(2))}, a{kron(lowering(cutoff),identity(2))};
  const MasterEquation master{
    ladderHamiltonian(sigma,deltaQ,etaQ)+ladderHamiltonian(a,deltaM,etaM)+coupling(sigma,a,g),
    {std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint(),std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

  std::vector<std::vector<double>> reference;
  for (const CMatrix& rho : master.evolve(amplitudes(psi),avr.times)) {
    reference.push_back(qubitValues(rho,sigma));
    for (double v : modeValues(rho,a)) reference.back().push_back(v);
  }

  const auto [inErrors,error]=deviation(avr,reference);
  CAPTURE(inErrors,error,avr.jumps);
  CHECK(inErrors<5.);
}


TEST_CASE("QJMC: the stream ordinal of the random number generator selects the trajectory — #52", "[physics][qjmc][random]")
{
  const auto [dim,ha,li,ev,descr]=mode::make(20,0.,0.,0.,1.,1.,json::object{});
  Run r{10.,.5,1e-6,1e-12};

  const auto trajectory = [&] (unsigned long seed, unsigned long stream) {
    r.p.seed=seed; r.p.prngStream=stream;
    return sample<1>(ha,li,ev,mode::fock(0,dim),r);
  };

  const Sampled first{trajectory(1001,1)}, again{trajectory(1001,1)}, otherStream{trajectory(1001,2)}, otherSeed{trajectory(1002,1)};

  CHECK(first.jumps>20);
  CHECK(first.values==again.values);       // the same seed and ordinal: the same trajectory, to the last digit
  CHECK(first.values!=otherStream.values);
  CHECK(first.values!=otherSeed.values);
  CHECK(otherStream.values!=otherSeed.values);
}
