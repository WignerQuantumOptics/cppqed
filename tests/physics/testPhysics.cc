// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// Physics against analytic results (#52, #103): single trajectories against closed formulas where the trajectory is
// deterministic, and ensembles of trajectories against the master equation with dense matrices.
// The deterministic ones in the interaction picture, in its unitary part and in the Schrödinger picture (#57, #98):
// the picture is a matter of numerics, and must not show in any result.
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

  const Run r{6.,.25};

  for (Picture picture : pictures) for (dcomp alpha0 : {dcomp{0.}, dcomp{1.2,-.8}}) {
    const auto [dim,ha,li,ev,ex,descr]=mode::make(cutoff,delta,0.,eta,kappa,0.,json::object{},picture);
    const Sampled s{sample<1>(ha,li,ev,ex,mode::coherent(alpha0,cutoff),r)};
    double deviation=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      const dcomp alpha{steady+(alpha0-steady)*std::exp(-z*s.times[k])};
      const double n=sqrAbs(alpha);
      deviation=std::max({deviation, std::abs(s.values[k][0]-n), std::abs(s.values[k][1]-(n*n+n)), std::abs(dcomp{s.values[k][2],s.values[k][3]}-alpha)});
    }
    CAPTURE(pictureName(picture),alpha0,s.jumps);
    CHECK(deviation<1e-7);
    CHECK(s.jumps>5); // the jumps are there, and leave no trace
  }
}


TEST_CASE("Qbit: Rabi oscillations at √(4|η|²+δ²), with amplitude 4|η|²/(4|η|²+δ²) — #52", "[physics][qbit]")
{
  const double gamma=1e-9; // a trajectory needs a jump operator; with this rate it doesn’t jump, and the decay stays below the tolerance
  const Run r{8.,.1};

  for (Picture picture : pictures) for (auto [delta,eta] : {std::pair{0.,dcomp{1.2}}, std::pair{3.,dcomp{.7,.4}}, std::pair{-1.5,dcomp{0.,-.9}}}) {
    const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,eta,gamma,0.,json::object{},picture);
    const Sampled s{sample<1>(ha,li,ev,ex,qbit::init(dcomp{0.}),r)};

    const double Omega=std::sqrt(4*sqrAbs(eta)+sqr(delta));
    double deviation=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      const double sine=std::sin(Omega*s.times[k]/2), cosine=std::cos(Omega*s.times[k]/2);
      const double upper=4*sqrAbs(eta)/sqr(Omega)*sqr(sine);                         // the population of the upper state
      const dcomp sigma{(2.*eta/Omega)*sine*dcomp{cosine,delta/Omega*sine}};          // ⟨σ⟩ = ψ₁ψ₀*
      deviation=std::max({deviation, std::abs(s.values[k][0]-(1-upper)), std::abs(dcomp{s.values[k][1],s.values[k][2]}-sigma)});
    }
    CAPTURE(pictureName(picture),delta,eta);
    CHECK(deviation<1e-7);
    CHECK(s.jumps==0);
  }
}


TEST_CASE("Jaynes–Cummings: the vacuum Rabi oscillation, and its frequency 2|g|√(n+1) with n photons — #52", "[physics][jaynescummings]")
{
  // the upper state with n photons and the lower state with n+1 exchange their populations: cos² and sin² of |g|√(n+1)t.
  // The qubit and the mode are detuned by the same amount, which the exchange doesn’t notice, but the pictures do:
  // in the interaction picture the two frequencies cancel in the coupling, and the ODE is left with a constant term
  const size_t cutoff=8;
  const double tiny=1e-9, // the rates of the two jump operators: see the test of the Rabi oscillations
               delta=7.;
  const Run r{5.,.05};

  for (Picture picture : pictures) for (dcomp g : {dcomp{1.3}, std::polar(.8,1.1)}) for (size_t n : {0uz,1uz,3uz}) {
    const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(delta,0.,tiny,0.,json::object{},picture);
    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,delta,0.,0.,tiny,0.,json::object{},picture);

    StateVector<2> psi{qbit::init(dcomp{1.}) % mode::fock(n,cutoff)};

    Broadcaster<2,0> bQ{psi.extents};
    Broadcaster<2,1> bM{psi.extents};
    const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g,exQ,exM))};
    auto li{bQ(liQ)};
    for (auto& l : bM(liM)) li.push_back(std::move(l));
    const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};
    const auto ex{hana::make_tuple(bQ(exQ),bM(exM))};

    const Sampled s{sample<2>(ha,li,ev,ex,std::move(psi),r)};

    double deviation=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      const double exchanged=sqr(std::sin(std::abs(g)*std::sqrt(n+1.)*s.times[k]));
      deviation=std::max({deviation, std::abs(s.values[k][0]-exchanged), std::abs(s.values[k][3]-(n+exchanged))});
    }
    CAPTURE(pictureName(picture),g,n);
    CHECK(deviation<1e-7);
    CHECK(s.jumps==0);
  }
}


TEST_CASE("Schrödinger equation: the Rabi oscillations of closed systems, with the norm conserved — #26", "[physics][closed]")
{
  const DeterministicRun r{8.,.1};

  SECTION("a driven qubit") {
    for (Picture picture : {Picture::interaction,Picture::schrödinger}) for (auto [delta,eta] : {std::pair{0.,dcomp{1.2}}, std::pair{3.,dcomp{.7,.4}}, std::pair{-1.5,dcomp{0.,-.9}}}) {
      const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,eta,0.,0.,json::object{},picture);
      const Evolved e{evolveClosed<1>(ha,ev,ex,qbit::init(dcomp{0.}),r)};

      const double Omega=std::sqrt(4*sqrAbs(eta)+sqr(delta));
      double deviation=0;
      for (size_t k=0; k<e.times.size(); ++k) {
        const double sine=std::sin(Omega*e.times[k]/2), cosine=std::cos(Omega*e.times[k]/2);
        const dcomp sigma{(2.*eta/Omega)*sine*dcomp{cosine,delta/Omega*sine}};
        deviation=std::max({deviation, std::abs(e.values[k][0]-(1-4*sqrAbs(eta)/sqr(Omega)*sqr(sine))), std::abs(dcomp{e.values[k][1],e.values[k][2]}-sigma)});
      }
      CAPTURE(pictureName(picture),delta,eta);
      CHECK(deviation<1e-7);
      CHECK(std::abs(e.normSqr-1)<1e-8);
    }
  }

  SECTION("a qubit and a mode exchanging one excitation at 2|g|√(n+1)") {
    const size_t cutoff=8, n=2;
    const double delta=-4.; // of both, as in the test with trajectories
    const dcomp g{.8,1.1};

    for (Picture picture : {Picture::interaction,Picture::schrödinger}) {
      const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(delta,0.,0.,0.,json::object{},picture);
      const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,delta,0.,0.,0.,0.,json::object{},picture);

      StateVector<2> psi{qbit::init(dcomp{1.}) % mode::fock(n,cutoff)};
      Broadcaster<2,0> bQ{psi.extents};
      Broadcaster<2,1> bM{psi.extents};
      const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g,exQ,exM))};
      const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};
      const auto ex{hana::make_tuple(bQ(exQ),bM(exM))};

      const Evolved e{evolveClosed<2>(ha,ev,ex,std::move(psi),r)};

      double deviation=0;
      for (size_t k=0; k<e.times.size(); ++k) {
        const double exchanged=sqr(std::sin(std::abs(g)*std::sqrt(n+1.)*e.times[k]));
        deviation=std::max({deviation, std::abs(e.values[k][0]-exchanged), std::abs(e.values[k][3]-(n+exchanged))});
      }
      CAPTURE(pictureName(picture));
      CHECK(deviation<1e-7);
      CHECK(std::abs(e.normSqr-1)<1e-8);
    }
  }
}


TEST_CASE("Mode with a second drive at another frequency: a Hamiltonian that depends on time, and a state that stays coherent — #103", "[physics][mode]")
{
  // In the frame of the first drive the second one rotates at their difference Δ: H₂(t) = i(η′e^{iΔt} a† − η′*e^{−iΔt} a).
  // Then dα/dt = −(κ−iδ)α + η + η′e^{iΔt}, and the state stays coherent, so the jumps leave no trace here either.
  const size_t cutoff=40;
  const double delta=2., kappa=1., Delta=5.;
  const dcomp eta{1.,.5}, etaOther{.8,-.6}, alpha0{.6,-.4}, z{kappa,-delta};

  for (Picture picture : pictures) {
    auto [dim,haMode,li,ev,ex,descr]=mode::make(cutoff,delta,0.,eta,kappa,0.,json::object{},picture);

    // The form of a Hamiltonian term that receives both the time t itself, for its own time dependence, and the
    // instant t0 at which the interaction picture coincided with the Schrödinger picture: a term that the user writes
    // has to be in the picture of the propagator like any other. Here a† gets e^{(λ₁−λ₀)(t−t0)}, and a its inverse,
    // with the spectrum of the mode’s propagator, which is linear.
    const dcomp zI{ex.spectrum.empty() ? dcomp{0.} : ex.spectrum[1]-ex.spectrum[0]};
    double earliest=1., latest=-1., longest=0.;
    const auto secondDrive = [=,&earliest,&latest,&longest] (double t, StateVectorConstView<1> psi, StateVectorView<1> dpsidt, double t0) {
      earliest=std::min(earliest,t); latest=std::max(latest,t); longest=std::max(longest,t-t0);
      const dcomp c{etaOther*std::exp(1i*Delta*t)}, inPicture{std::exp(zI*(t-t0))}; // H₂/i = c a† − c* a
      for (size_t n=0; n+1<cutoff; ++n) {
        const double root=std::sqrt(n+1.);
        dpsidt(n+1)+=c*inPicture*root*psi(n); dpsidt(n)-=std::conj(c)/inPicture*root*psi(n+1);
      }
    };

    const auto ha{hana::make_tuple(std::move(haMode),secondDrive)};
    const Run r{6.,.25};
    const Sampled s{sample<1>(ha,li,ev,ex,mode::coherent(alpha0,cutoff),r)};

    double deviation=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      const double t=s.times[k];
      const dcomp decay{std::exp(-z*t)}, alpha{alpha0*decay+eta/z*(1.-decay)+etaOther*(std::exp(1i*Delta*t)-decay)/(z+1i*Delta)};
      const double n=sqrAbs(alpha);
      deviation=std::max({deviation, std::abs(s.values[k][0]-n), std::abs(s.values[k][1]-(n*n+n)), std::abs(dcomp{s.values[k][2],s.values[k][3]}-alpha)});
    }
    CAPTURE(pictureName(picture),s.jumps,earliest,latest,longest);
    CHECK(deviation<1e-7);
    CHECK(s.jumps>5);
    CHECK(earliest==0.); // the time of the trajectory, from its start …
    CHECK(latest>5.);    // … towards its end,
    CHECK(longest<.25);  // … while t − t0 stays within a step: the interaction picture is reset after every one
  }
}


TEST_CASE("Qbit, weakly driven: ⟨σ⟩ obeys the equation of a driven, damped oscillator — #103", "[physics][qbit]")
{
  // dσ/dt = −(γ−iδ)σ + η(1 − 2σ†σ), and far from saturation the last factor is 1: the Heisenberg–Langevin test of v2.
  // The decay rate is large here, in contrast to the Rabi oscillations above.
  const double delta=1000., gamma=100.;
  const dcomp eta{.1,-.08}, z{gamma,-delta}, steady{eta/z};

  const Run r{.1,.001}; // ten decay times, sixteen periods of the detuning

  for (Picture picture : pictures) {
    const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,eta,gamma,0.,json::object{},picture);
    const Sampled s{sample<1>(ha,li,ev,ex,qbit::init(dcomp{0.}),r)};

    double deviation=0;
    for (size_t k=0; k<s.times.size(); ++k)
      deviation=std::max(deviation,std::abs(dcomp{s.values[k][1],s.values[k][2]}-steady*(1.-std::exp(-z*s.times[k]))));

    // the neglected term is 2σ†σ of the drive, which is up to 8|η/z|² = 1e-7 while σ overshoots to twice its steady value
    CAPTURE(pictureName(picture),deviation/std::abs(steady),sqrAbs(steady));
    CHECK(deviation<1e-5*std::abs(steady));
    CHECK(s.jumps==0);
  }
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

  CMatrix M(2,2); M << dcomp{gamma,-deltaQ}, g, -std::conj(g), dcomp{kappa,-deltaM};
  CVector b(2); b << etaQ, etaM;

  for (Picture picture : pictures) {
    const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(deltaQ,etaQ,gamma,0.,json::object{},picture);
    const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,0.,json::object{},picture);

    StateVector<2> psi{qbit::init(dcomp{0.}) % mode::fock(0,cutoff)};

    Broadcaster<2,0> bQ{psi.extents};
    Broadcaster<2,1> bM{psi.extents};
    const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g,exQ,exM))};
    auto li{bQ(liQ)};
    for (auto& l : bM(liM)) li.push_back(std::move(l));
    const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};
    const auto ex{hana::make_tuple(bQ(exQ),bM(exM))};

    const Run r{.3,.003};
    const Sampled s{sample<2>(ha,li,ev,ex,std::move(psi),r)};

    double deviation=0, scale=0;
    for (size_t k=0; k<s.times.size(); ++k) {
      const CVector x{linearRelaxation(M,b,CVector::Zero(2),s.times[k])};
      deviation=std::max({deviation, std::abs(dcomp{s.values[k][1],s.values[k][2]}-x(0)), std::abs(dcomp{s.values[k][5],s.values[k][6]}-x(1))});
      scale=std::max(scale,std::abs(x(0)));
    }

    // the neglected terms are of the relative size of the population of the upper state, 1e-7
    CAPTURE(pictureName(picture),deviation,scale);
    CHECK(scale>1e-4);
    CHECK(deviation<1e-5*scale);
    CHECK(s.jumps==0);
  }
}


TEST_CASE("Qbit, strongly driven and decaying: the average of trajectories follows the optical Bloch equations — #52", "[physics][qbit][ensemble]")
{
  // The regime of the Mollow triplet: the Rabi frequency 2|η| = 5 is well above the linewidth, and the Bloch vector
  // goes to its steady state in an oscillation damped at three quarters of the decay rate, beside a part that decays monotonically
  const double delta=.5, gamma_m=.5, gamma_p=.1;
  const dcomp eta{2.5};

  const CMatrix sigma{lowering(2)};
  const MasterEquation master{ladderHamiltonian(sigma,delta,eta),{std::sqrt(2*gamma_m)*sigma,std::sqrt(2*gamma_p)*sigma.adjoint()}};
  std::vector<std::vector<double>> reference;

  // In every picture: the jumps come when the norm of the state in the Schrödinger picture has decayed to its
  // threshold, whichever part of the decay the propagator takes
  for (Picture picture : pictures) {
    const auto [dim,ha,li,ev,ex,descr]=qbit::make(delta,eta,gamma_m,gamma_p,json::object{},picture);
    Run r{6.,.1,1e-6,1e-12};
    const Averaged a{ensemble<1>(ha,li,ev,ex,qbit::init(dcomp{0.}),r,2000)};

    if (reference.empty()) for (const CMatrix& rho : master.evolve(amplitudes(qbit::init(dcomp{0.})),a.times)) reference.push_back(qubitValues(rho,sigma));

    const auto [inErrors,error]=deviation(a,reference);
    CAPTURE(pictureName(picture),inErrors,error,a.jumps);
    CHECK(inErrors<5.);
    CHECK(error<.02); // the comparison is as sharp as this
  }
}


TEST_CASE("Mode: from a Fock state to thermal equilibrium, the average of trajectories follows the master equation — #52", "[physics][mode][ensemble]")
{
  const size_t cutoff=14;
  const double delta=1., kappa=.7, nTh=.6;
  const dcomp eta{.4,-.3};

  // In the Schrödinger picture: the interaction picture has its ensemble of a mode in the next test, and of one with a
  // drive in the Jaynes–Cummings system below
  const auto [dim,ha,li,ev,ex,descr]=mode::make(cutoff,delta,0.,eta,kappa,nTh,json::object{},Picture::schrödinger);
  Run r{4.,.2,1e-6,1e-12};
  const Averaged avr{ensemble<1>(ha,li,ev,ex,mode::fock(3,cutoff),r,1000)};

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


TEST_CASE("Mode, decaying in the interaction picture with nothing left to the ODE: the jumps still come when they have to — #57", "[physics][mode][ensemble][picture]")
{
  // Without a drive, the exact propagator takes the whole Hamiltonian. The ODE engine then integrates dφ/dτ = 0, and
  // nothing keeps its steps short: a step runs far past the next jump, and the instant of the jump has to be found
  // from the state before the step, forward only. A thermal mode, so that jumps go both ways.
  const size_t cutoff=14;
  const double kappa=.7, nTh=.6;

  const auto [dim,ha,li,ev,ex,descr]=mode::make(cutoff,1.,0.,0.,kappa,nTh,json::object{},Picture::interaction);
  REQUIRE(largest(matrixOfHamiltonian<1>({cutoff},ha))==0.);

  Run r{4.,.2,1e-6,1e-12};
  const Averaged avr{ensemble<1>(ha,li,ev,ex,mode::fock(3,cutoff),r,1000)};

  const CMatrix a{lowering(cutoff)};
  const MasterEquation master{ladderHamiltonian(a,1.,0.),{std::sqrt(2*kappa*(nTh+1))*a,std::sqrt(2*kappa*nTh)*a.adjoint()}};

  std::vector<std::vector<double>> reference;
  for (const CMatrix& rho : master.evolve(amplitudes(mode::fock(3,cutoff)),avr.times)) reference.push_back(modeValues(rho,a));

  const auto [inErrors,error]=deviation(avr,reference);
  CAPTURE(inErrors,error,avr.jumps);
  CHECK(inErrors<5.);
  CHECK(avr.jumps>3000);
}


TEST_CASE("Jaynes–Cummings with drive, detunings and losses: the average of trajectories follows the master equation, also as an ensemble in one process — #52, #59", "[physics][jaynescummings][ensemble]")
{
  // Everything at once: both subsystems lifted by Broadcasters, their coupling, four jump operators.
  // The reference knows of none of this: Kronecker products of dense matrices.
  const size_t cutoff=7;
  const double deltaQ=.8, gamma_m=.4, gamma_p=.05, deltaM=-.6, kappa=.5, nTh=.15;
  const dcomp etaQ{.3,.2}, etaM{.6,-.4}, g{1.2,.5};

  const auto [dimQ,haQ,liQ,evQ,exQ,descrQ]=qbit::make(deltaQ,etaQ,gamma_m,gamma_p,json::object{});
  const auto [dimM,haM,liM,evM,exM,descrM]=mode::make(cutoff,deltaM,0.,etaM,kappa,nTh,json::object{});

  const StateVector<2> psi{qbit::init(dcomp{.6,.3}) % mode::coherent(dcomp{.7,-.2},cutoff)};

  Broadcaster<2,0> bQ{psi.extents};
  Broadcaster<2,1> bM{psi.extents};
  const auto ha{hana::make_tuple(bQ(haQ),bM(haM),jaynescummings::hamiltonian<0,1>(cutoff,g,exQ,exM))};
  auto li{bQ(liQ)};
  for (auto& l : bM(liM)) li.push_back(std::move(l));
  const auto ev{hana::make_tuple(bQ(evQ),bM(evM))};
  const auto ex{hana::make_tuple(bQ(exQ),bM(exM))};

  // The run with the ordinal 0 of ensembles of 800: the streams 0 … 799 (#59).
  // ⟨n²⟩ has a skewed distribution here, and 800 trajectories are few for it: of eight sets of 800 streams, two were
  // 3.8 and 5.0 of their own standard errors off (the latter is the set of the ordinal 1), a set that lacks the rare
  // trajectories with many photons underestimating its error as well. The others were within 2.8, this one is at 1.8,
  // and with 6400 and 25600 trajectories the largest deviation is 1.8 and 1.1: nothing that grows with the ensemble.
  constexpr size_t nTraj=800;
  constexpr unsigned long ordinal=0;
  Run r{3.,.2,1e-6,1e-12};
  const Averaged avr{ensemble<2>(ha,li,ev,ex,psi,r,nTraj,randomutils::streamOrdinal(ordinal,nTraj,0))};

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

  // The same trajectories as an ensemble in one process (#59), which streams the expectation values in the density
  // operator of the ensemble: the average of what the trajectories streamed each by itself, to rounding, and so within
  // the same standard errors of the master equation. An average of states that are not normalized, or other streams
  // of random numbers, would show here.
  const Sampled inProcess{ensembleInProcess<2>(ha,li,ev,ex,psi,r,nTraj,ordinal)};
  REQUIRE(inProcess.times==avr.times);
  double difference=0;
  for (size_t k=0; k<avr.mean.size(); ++k) for (size_t j=0; j<avr.mean[k].size(); ++j) difference=std::max(difference,std::abs(inProcess.values[k][j]-avr.mean[k][j]));
  CAPTURE(difference);
  CHECK(difference<1e-12);
  CHECK(inProcess.jumps==avr.jumps);

  Averaged streamed{avr};
  streamed.mean=inProcess.values;
  CHECK(deviation(streamed,reference).inErrors<5.);
}


TEST_CASE("QJMC: the stream ordinal of the random number generator selects the trajectory — #52", "[physics][qjmc][random]")
{
  const auto [dim,ha,li,ev,ex,descr]=mode::make(20,0.,0.,0.,1.,1.,json::object{});
  Run r{10.,.5,1e-6,1e-12};

  const auto trajectory = [&] (unsigned long seed, unsigned long stream) {
    r.p.seed=seed; r.p.prngStream=stream;
    return sample<1>(ha,li,ev,ex,mode::fock(0,dim),r);
  };

  const Sampled first{trajectory(1001,1)}, again{trajectory(1001,1)}, otherStream{trajectory(1001,2)}, otherSeed{trajectory(1002,1)};

  CHECK(first.jumps>20);
  CHECK(first.values==again.values);       // the same seed and ordinal: the same trajectory, to the last digit
  CHECK(first.values!=otherStream.values);
  CHECK(first.values!=otherSeed.values);
  CHECK(otherStream.values!=otherSeed.values);
}
