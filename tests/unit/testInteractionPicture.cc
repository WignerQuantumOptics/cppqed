// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// The interaction picture (#57, #98): the exact propagator of a diagonal free evolution, a term of a Hamiltonian in the
// picture of that propagator as coefficients and frequencies, and the split of a subsystem’s Hamiltonian between the
// two. Against dense matrices: a term A becomes U(−τ) A U(τ).
// The instant of a quantum jump, which with a propagator that is not unitary can only be searched for forward in time.
#include "Composite.h"
#include "InteractionPicture.h"
#include "Mode.h"
#include "MultiLevel.h"
#include "Particle.h"
#include "Qbit.h"
#include "QuantumJumpMonteCarlo.h"

#include "pcg_random.hpp"

#include <catch2/catch_test_macros.hpp>

#include <Eigen/Dense>

#include <cmath>
#include <random>

using namespace cppqedutils; using namespace quantumdata; using namespace quantumdynamics; using namespace quantumtrajectory;

namespace {

namespace md = ::quantumoperator::multidiagonal;

/// The matrix of what a functional of the form (τ, ψ, dψ/dt) adds, column by column; the index of axis 0 is the fast one
template <size_t RANK>
CMatrix matrixOf(Extents<RANK> extents, const auto& term, double tau)
{
  const size_t dim=multiarray::calculateExtent(extents);
  CMatrix res(dim,dim);
  for (size_t i=0; i<dim; ++i) {
    StateVector<RANK> psi{extents,multiarray::zeroInit<dcomp>}, dpsidt{extents,multiarray::zeroInit<dcomp>};
    psi.dataStorage()[i]=1.;
    term(tau,psi,dpsidt.mutableView());
    res.col(i)=Eigen::Map<const CVector>{dpsidt.dataStorage().data(),Eigen::Index(dim)};
  }
  return res;
}

/// U(−τ) A U(τ) for U(τ) = diag(e^{−λτ}): the element between the levels m and n gets e^{(λ_m−λ_n)τ}
CMatrix inPictureOf(const CMatrix& A, const std::vector<dcomp>& lambda, double tau)
{
  CMatrix res{A};
  for (Eigen::Index m=0; m<A.rows(); ++m) for (Eigen::Index n=0; n<A.cols(); ++n) res(m,n)*=std::exp(tau*(lambda[m]-lambda[n]));
  return res;
}

double largest(const CMatrix& m) {return m.cwiseAbs().maxCoeff();}

/// An operator with five diagonals, none of them with any regularity
quantumoperator::MultiDiagonal<1> fiveDiagonals(size_t dim)
{
  quantumoperator::MultiDiagonal<1> res;
  for (ptrdiff_t offset : {-2,-1,0,1,2}) {
    std::vector<dcomp> values(dim-size_t(std::abs(offset)));
    for (size_t k=0; k<values.size(); ++k) values[k]=std::polar(1.+.2*k,.3*k*k+.7*offset);
    res+=md::diagonal(offset,std::move(values));
  }
  return res;
}

Spectrum linearSpectrum(size_t dim, dcomp z) {Spectrum res(dim); for (size_t k=0; k<dim; ++k) res[k]=double(k)*z; return res;}

/// As with a Kerr term in the propagator
Spectrum quadraticSpectrum(size_t dim, dcomp z, double omega) {Spectrum res(dim); for (size_t k=0; k<dim; ++k) res[k]=double(k)*z+dcomp{0.,omega*k*(k-1.)}; return res;}

} // anonymous


TEST_CASE("Exact propagator: U(τ) = diag(e^{−λτ}), forward and backward — #57", "[picture]")
{
  const size_t dim=6;
  const Spectrum lambda{quadraticSpectrum(dim,{.7,-2.},.3)};
  const UnaryDiagonalPropagator ex{lambda};

  StateVector<1> psi{{dim},multiarray::zeroInit<dcomp>};
  for (size_t k=0; k<dim; ++k) psi(k)=std::polar(1./(1.+k),.4*k);
  const StateVector<1> psi0{copy(psi)};

  applyPropagator<1>(ex,1.3,psi.mutableView(),1.); // from t0 = 1 to t = 1.3
  double deviation=0;
  for (size_t k=0; k<dim; ++k) deviation=std::max(deviation,std::abs(psi(k)-std::exp(-.3*lambda[k])*psi0(k)));
  CHECK(deviation<1e-15);

  // further, and back all the way: U(τ₁)U(τ₂) = U(τ₁+τ₂), and U(−τ) is the inverse
  applyPropagator<1>(ex,2.,psi.mutableView(),1.3);
  applyPropagator<1>(ex,1.,psi.mutableView(),2.);
  deviation=0;
  for (size_t k=0; k<dim; ++k) deviation=std::max(deviation,std::abs(psi(k)-psi0(k)));
  CHECK(deviation<1e-14);

  SECTION("without a spectrum, and over no time, it does nothing") {
    applyPropagator<1>(UnaryDiagonalPropagator{},5.,psi.mutableView(),0.);
    applyPropagator<1>(ex,3.,psi.mutableView(),3.);
    applyPropagator<1>(exact_propagator_ns::noOp,5.,psi.mutableView(),0.);
    CHECK(std::ranges::equal(psi.dataStorage(),psi0.dataStorage(),[] (dcomp a, dcomp b) {return std::abs(a-b)<1e-14;}));
    CHECK(exact_propagator_ns::isTrivial(UnaryDiagonalPropagator{}));
    CHECK(!exact_propagator_ns::isTrivial(ex));
  }

  SECTION("a spectrum of another size is refused") {
    StateVector<1> other{{dim+1},multiarray::zeroInit<dcomp>};
    CHECK_THROWS_AS(applyPropagator<1>(ex,1.,other.mutableView(),0.),std::runtime_error);
  }
}


TEST_CASE("Exact propagators lifted by Broadcasters: the propagator of a composite is the product over its subsystems — #57", "[picture][composite]")
{
  const Extents<3> extents{2,3,4};
  const Spectrum lambda0{dcomp{.1},dcomp{.6,-3.}}, lambda2{linearSpectrum(4,{.4,1.5})};

  // nothing on the middle axis
  const auto ex{hana::make_tuple(Broadcaster<3,0>{extents}(UnaryDiagonalPropagator{lambda0}),
                                 Broadcaster<3,1>{extents}(UnaryDiagonalPropagator{}),
                                 Broadcaster<3,2>{extents}(UnaryDiagonalPropagator{lambda2}))};

  StateVector<3> psi{extents,multiarray::zeroInit<dcomp>};
  for (size_t i=0; dcomp& v : psi.dataStorage()) {v=std::polar(1./(1.+.1*i),.37*i*i); ++i;}
  const StateVector<3> psi0{copy(psi)};

  for (double tau : {.4,-.25}) {
    applyPropagator<3>(ex,tau,psi.mutableView(),0.);
    double deviation=0;
    for (size_t a=0; a<2; ++a) for (size_t b=0; b<3; ++b) for (size_t c=0; c<4; ++c)
      deviation=std::max(deviation,std::abs(psi(a,b,c)-std::exp(-tau*(lambda0[a]+lambda2[c]))*psi0(a,b,c)));
    CAPTURE(tau);
    CHECK(deviation<1e-15);
    applyPropagator<3>(ex,0.,psi.mutableView(),tau); // and back
  }
}


TEST_CASE("A term in the interaction picture is U(−τ) A U(τ): its coefficients times e^{fτ} — #98", "[picture]")
{
  const size_t dim=7;
  const auto A{fiveDiagonals(dim)};
  const CMatrix dense{matrixOf<1>({dim},A,0.)};

  SECTION("a linear spectrum: one frequency for each diagonal") {
    const Spectrum lambda{linearSpectrum(dim,{.5,-2.})};
    const auto term{interactionPicture<1>(copy(A),{lambda})};

    CHECK(term.dependsOnTime());
    for (double tau : {0.,.3,-.2,.3}) { // the last one again, after another
      CAPTURE(tau);
      CHECK(largest(matrixOf<1>({dim},term,tau)-inPictureOf(dense,lambda,tau))<1e-13);
    }
    // along each diagonal that moves o quanta, the frequency is −o z
    for (const auto& [offsets,f] : term.frequencies().diagonals)
      for (dcomp v : f.dataView) CHECK(std::abs(v+double(offsets[0])*dcomp{.5,-2.})<1e-14);
  }

  SECTION("a quadratic spectrum: the frequency changes along a diagonal") {
    const Spectrum lambda{quadraticSpectrum(dim,{.5,-2.},.3)};
    const auto term{interactionPicture<1>(copy(A),{lambda})};

    for (double tau : {0.,.3,-.2}) {
      CAPTURE(tau);
      CHECK(largest(matrixOf<1>({dim},term,tau)-inPictureOf(dense,lambda,tau))<1e-13);
    }
  }

  SECTION("a shift, for the part of a larger term") {
    const Spectrum lambda{linearSpectrum(dim,{.5,-2.})};
    const dcomp shift{-.2,1.1};
    const auto term{interactionPicture<1>(copy(A),{lambda},shift)};
    CHECK(largest(matrixOf<1>({dim},term,.3)-std::exp(.3*shift)*inPictureOf(dense,lambda,.3))<1e-13);
  }

  SECTION("without a spectrum the term doesn’t depend on time, and is applied as it is") {
    const auto term{interactionPicture<1>(copy(A),{Spectrum{}})};
    CHECK(!term.dependsOnTime());
    CHECK(term.frequencies().diagonals.empty());
    CHECK(largest(matrixOf<1>({dim},term,.3)-dense)==0.);
  }

  SECTION("a copy is a term of its own") {
    const Spectrum lambda{linearSpectrum(dim,{.5,-2.})};
    const auto term{interactionPicture<1>(copy(A),{lambda})};
    const auto other{copy(term)};
    const CMatrix at3{matrixOf<1>({dim},term,.3)};
    CHECK(largest(matrixOf<1>({dim},other,-.2)-inPictureOf(dense,lambda,-.2))<1e-13);
    CHECK(largest(matrixOf<1>({dim},term,.3)-at3)==0.); // the original, at its own τ still
  }

  SECTION("a spectrum of another size is refused") {
    CHECK_THROWS_AS(interactionPicture<1>(copy(A),{linearSpectrum(dim+1,1.)}),std::runtime_error);
  }
}


TEST_CASE("A term on two axes in the picture of two subsystems, one of them without a free evolution — #98", "[picture]")
{
  // (σ⁺ + 0.5 σ⁻) ⊗ (five diagonals): the direct product has ten
  const size_t dim=5;
  const auto qubitPart{md::diagonal(-1,{1.})+md::diagonal(1,{.5})};
  const auto A{qubitPart % fiveDiagonals(dim)};
  const Extents<2> extents{2,dim};
  const CMatrix dense{matrixOf(extents,A,0.)};

  const Spectrum lambdaQ{dcomp{.1},dcomp{.6,-3.}}, lambdaM{quadraticSpectrum(dim,{.5,-2.},.3)};

  for (const auto& [sQ,sM] : {std::pair{lambdaQ,lambdaM}, std::pair{Spectrum{},lambdaM}, std::pair{lambdaQ,Spectrum{}}}) {
    const auto term{interactionPicture<2>(copy(A),{sQ,sM})};

    // the spectrum of the composite: the sum, with the index of axis 0 as the fast one
    std::vector<dcomp> lambda(2*dim);
    for (size_t m=0; m<dim; ++m) for (size_t q=0; q<2; ++q) lambda[q+2*m]=(sQ.empty() ? 0. : sQ[q])+(sM.empty() ? 0. : sM[m]);

    for (double tau : {.3,-.2}) {
      CAPTURE(tau,sQ.size(),sM.size());
      CHECK(largest(matrixOf(extents,term,tau)-inPictureOf(dense,lambda,tau))<1e-13);
    }
  }
}


TEST_CASE("The Hamiltonian of a subsystem split for a picture: each part of it is in the propagator or in the term, exactly once — #57, #58", "[picture][mode][qbit][multilevel][particle]")
{
  SECTION("Mode, with a Kerr term and at finite temperature") {
    const size_t cutoff=8;
    const double delta=-3., omegaKerr=.2, kappa=.4, nTh=2.5;
    const dcomp eta{.6,-.3};

    const CMatrix H{matrixOf<1>({cutoff},mode::hamiltonian(cutoff,delta,omegaKerr,eta,kappa,nTh),0.)};

    for (Picture picture : {Picture::interaction,Picture::unitaryInteraction,Picture::schrödinger}) {
      const auto [term,ex]=inPicture(mode::hamiltonian(cutoff,delta,omegaKerr,eta,kappa,nTh),picture);
      const Spectrum& lambda{ex.spectrum};

      CAPTURE(int(picture));
      CHECK(lambda.empty()==(picture==Picture::schrödinger));

      // the generator: the term where the pictures coincide, minus λ on the diagonal
      CMatrix generator{matrixOf<1>({cutoff},term,0.)};
      for (size_t k=0; k<lambda.size(); ++k) generator(k,k)-=lambda[k];
      CHECK(largest(generator-H)<1e-14);

      if (picture==Picture::interaction) {
        // the propagator has taken the whole diagonal: the term is left with the drive
        CHECK(matrixOf<1>({cutoff},term,0.).diagonal().cwiseAbs().maxCoeff()==0.);
        CHECK(std::abs(lambda[1]-lambda[0]-dcomp{kappa*(2*nTh+1),-delta})<1e-14);
      }
      if (picture==Picture::unitaryInteraction) {
        // only what is unitary: the decay stays in the term
        for (dcomp l : lambda) CHECK(l.real()==0.);
        CHECK(std::abs(matrixOf<1>({cutoff},term,0.)(1,1)+kappa*(2*nTh+1)+kappa*nTh)<1e-14);
      }

      if (!lambda.empty()) for (double tau : {.3,-.2}) {
        CMatrix rest{H}; for (size_t k=0; k<lambda.size(); ++k) rest(k,k)+=lambda[k];
        CHECK(largest(matrixOf<1>({cutoff},term,tau)-inPictureOf(rest,lambda,tau))<1e-13);
      }
    }
  }

  SECTION("Qbit, with loss and gain") {
    const double delta=2., gamma_m=1.5, gamma_p=.4;
    const dcomp eta{.7,.2}, z{gamma_m-gamma_p,-delta};

    const CMatrix H{matrixOf<1>({2},[h=qbit::fullH(z,eta,gamma_p)] (double, StateVectorConstView<1> psi, StateVectorView<1> dpsidt) {h(psi,dpsidt);},0.)};

    for (Picture picture : {Picture::interaction,Picture::unitaryInteraction,Picture::schrödinger}) {
      const auto [ha,ex]=qbit::hamiltonian(z,eta,gamma_p,picture);
      const Spectrum& lambda{ex.spectrum};

      CAPTURE(int(picture));
      CHECK(lambda.empty()==(picture==Picture::schrödinger));

      CMatrix generator{matrixOf<1>({2},ha,0.)};
      for (size_t k=0; k<lambda.size(); ++k) generator(k,k)-=lambda[k];
      CHECK(largest(generator-H)<1e-14);

      if (!lambda.empty()) for (double tau : {.3,-.2,.3}) {
        CMatrix rest{H}; for (size_t k=0; k<lambda.size(); ++k) rest(k,k)+=lambda[k];
        CHECK(largest(matrixOf<1>({2},ha,tau)-inPictureOf(rest,lambda,tau))<1e-13);
      }
    }
  }

  SECTION("MultiLevel, with detunings and decays that have no regularity") {
    const size_t levels=4;
    const std::vector<double> deltas{0.,.7,-1.3,2.1}, dephasing{0.,.05,.15,0.}; // the phase flips add 0.2 to the decay of every level
    const multilevel::Transitions<dcomp> drives{{0,2,{.6,-.3}},{1,3,{-.2,.9}},{1,2,{.4,.1}}};
    const multilevel::Transitions<double> decays{{0,2,.4},{1,2,.3},{3,1,.25}};

    const CMatrix H{matrixOf<1>({levels},multilevel::hamiltonian(deltas,drives,decays,dephasing),0.)};

    for (Picture picture : {Picture::interaction,Picture::unitaryInteraction,Picture::schrödinger}) {
      const auto [term,ex]=inPicture(multilevel::hamiltonian(deltas,drives,decays,dephasing),picture);
      const Spectrum& lambda{ex.spectrum};

      CAPTURE(int(picture));
      CHECK(lambda.empty()==(picture==Picture::schrödinger));

      CMatrix generator{matrixOf<1>({levels},term,0.)};
      for (size_t k=0; k<lambda.size(); ++k) generator(k,k)-=lambda[k];
      CHECK(largest(generator-H)<1e-14);

      if (picture==Picture::interaction) {
        // the propagator has the detuning and the decay of each level: on level 2, γ = .4 + .3 + .2 and δ = −1.3
        CHECK(matrixOf<1>({levels},term,0.).diagonal().cwiseAbs().maxCoeff()==0.);
        CHECK(std::abs(lambda[2]-dcomp{.9,1.3})<1e-14);
        CHECK(std::abs(lambda[0]-.2)<1e-14);
      }
      if (picture==Picture::unitaryInteraction) {
        for (dcomp l : lambda) CHECK(l.real()==0.);
        CHECK(std::abs(matrixOf<1>({levels},term,0.)(2,2)+.9)<1e-14);
      }

      // each drive has a frequency of its own: the difference of the two levels it connects
      CHECK(term.dependsOnTime()==(picture!=Picture::schrödinger));
      if (!lambda.empty()) for (double tau : {.3,-.2}) {
        CMatrix rest{H}; for (size_t k=0; k<lambda.size(); ++k) rest(k,k)+=lambda[k];
        CHECK(largest(matrixOf<1>({levels},term,tau)-inPictureOf(rest,lambda,tau))<1e-13);
      }
    }
  }

  SECTION("Particle, with a potential: the kinetic energy is all that the propagator takes") {
    const particle::Spatial space{3};
    const size_t dim=space.dimension();
    const double omrec=.7, vClass=-3.;

    const CMatrix H{matrixOf<1>({dim},particle::hamiltonian(space,omrec,vClass,particle::sinNKX(1)),0.)};

    for (Picture picture : {Picture::interaction,Picture::unitaryInteraction,Picture::schrödinger}) {
      const auto [term,ex]=inPicture(particle::hamiltonian(space,omrec,vClass,particle::sinNKX(1)),picture);
      const Spectrum& lambda{ex.spectrum};

      CAPTURE(int(picture));
      CHECK(lambda.empty()==(picture==Picture::schrödinger));

      CMatrix generator{matrixOf<1>({dim},term,0.)};
      for (size_t k=0; k<lambda.size(); ++k) generator(k,k)-=lambda[k];
      CHECK(largest(generator-H)<1e-14);

      if (!lambda.empty()) {
        // there is no decay, so the picture and its unitary part are the same: i(ω_rec k² + V/2), the constant being
        // that of sin², with k from −4
        for (size_t j=0; j<dim; ++j) CHECK(std::abs(lambda[j]-dcomp{0.,omrec*sqr(double(j)-4.)+vClass/2})<1e-14);
        CHECK(matrixOf<1>({dim},term,0.).diagonal().cwiseAbs().maxCoeff()==0.);
        CHECK(term.dependsOnTime());
        for (double tau : {.3,-.2}) {
          CMatrix rest{H}; for (size_t k=0; k<lambda.size(); ++k) rest(k,k)+=lambda[k];
          CHECK(largest(matrixOf<1>({dim},term,tau)-inPictureOf(rest,lambda,tau))<1e-13);
        }
      }
    }
  }

  SECTION("a picture has a name as a parameter, and a misspelt one stops the run") {
    CHECK(parsePicture("IP")==Picture::interaction);
    CHECK(parsePicture("UIP")==Picture::unitaryInteraction);
    CHECK(parsePicture("Sch")==Picture::schrödinger);
    CHECK_THROWS_AS(parsePicture("ip"),std::runtime_error);
  }
}


TEST_CASE("QJMC: the jump comes at the instant when the norm reaches its threshold, in every picture — #57", "[picture][qjmc]")
{
  // A mode with one photon and nothing else: the squared norm decays as e^{−2κt}, so the photon leaves at
  // t = −ln(r)/(2κ), where r is the first random number of the trajectory. In the interaction picture the propagator
  // takes all of this, the ODE engine has nothing to integrate and takes one step to the end: the instant of the jump
  // is found from the state before that step, forward only.
  const size_t cutoff=4;
  const double kappa=.3, normTol=1e-9;

  for (Picture picture : {Picture::interaction,Picture::unitaryInteraction,Picture::schrödinger}) for (unsigned long stream : {1ul,2ul,3ul}) {
    const auto [dim,ha,li,ev,ex,descr]=mode::make(cutoff,5.,0.,0.,kappa,0.,json::object{},picture);

    auto op=optionParser();
    trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating,pcg64>> p{op};
    p.prngStream=stream; p.normTol=normTol; p.epsRel=1e-12; p.epsAbs=1e-14;

    // the same engine with the same seed and stream draws the same first number
    randomutils::EngineWithParameters<pcg64> twin{p.seed,p.prngStream};
    const double r=std::uniform_real_distribution<double>{}(twin.engine), expected=-std::log(r)/(2*kappa);

    auto traj{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},mode::fock(1,cutoff),p)};

    size_t steps=0;
    while (getTime(traj)<expected+1. && steps<100000) {step(traj,expected+1.-getTime(traj)); ++steps;}

    const auto log{logOutro(traj).at("QJMC").as_object()};
    const auto& jumps{log.at("Jump trajectory").as_array()};

    CAPTURE(int(picture),stream,r,expected,steps,log);
    REQUIRE(jumps.size()==1);
    // the norm is within normTol of r, and decays at the rate 2κr there
    CHECK(std::abs(jumps[0].as_array()[0].as_double()-expected)<2*normTol/(2*kappa*r));
    CHECK(log.at("maxIterOvershot").as_object().at("times").as_int64()==0);
    CHECK(std::abs(normSqr(traj.psi)-1.)<1e-14); // the vacuum, normalized
    if (picture==Picture::interaction) CHECK(steps<10); // nothing to integrate: a step to the jump, and one to the end
  }
}
