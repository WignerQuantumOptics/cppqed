// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// Ensembles of quantum-jump trajectories in one process (#59): what is averaged (the normalized states), which stream
// of random numbers each trajectory takes, that the trajectories don’t disturb each other in the system they share,
// the state file of an ensemble, an initial condition from an array, the logs, and an ensemble of ensembles.
#include "Mode.h"
#include "QuantumJumpMonteCarlo.h"

#include "pcg_random.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

using namespace cppqedutils; using namespace quantumdata; using namespace quantumdynamics; using namespace quantumtrajectory;
using Catch::Matchers::WithinAbs;

namespace {

constexpr size_t cutoff=12;

/// A mode with drive, detuning, loss and thermal photons: two kinds of jump, and something left to the ODE in the interaction picture
auto system() {return mode::make(cutoff,-.5,0.,dcomp{1.,.5},1.,.3,json::object{});}

/// The parameters of an ensemble of `nTraj` trajectories in the run with the ordinal `prngStream`
struct Setup
{
  using Pars=trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating,pcg64>>;

  Setup(size_t nTraj, unsigned long prngStream=1) {p.nTraj=nTraj; p.prngStream=prngStream; p.dc=0; p.Dt=.1; p.T=1.;}

  popl::OptionParser op{optionParser()};
  Pars p{op};
};

auto makeEnsemble(const auto& ha, const Liouvillian<1>& li, const auto& ev, const auto& ex, const Setup& s, size_t photons=1)
{
  return qjmc::makeEnsemble<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},mode::fock(photons,cutoff),s.p);
}

double photonNumber(const auto& trajectory) {return hana::at_c<0>(temporalDataPoint(trajectory)).value;}

dcomp amplitude(const auto& trajectory) {return hana::at_c<2>(temporalDataPoint(trajectory)).value;}

/// The ordinal of the stream of random numbers, from the intro of a trajectory
unsigned long streamOf(const LogTree& intro)
{
  return intro.at("Quantum-Jump Monte Carlo").as_object().at("randomEngine").as_object().at("PCG64").as_object().at("streamOrdo").to_number<unsigned long>();
}

size_t jumpsOf(const LogTree& outroOfTrajectory) {return outroOfTrajectory.at("QJMC").as_object().at("Jump trajectory").as_array().size();}

bool sameState(const auto& a, const auto& b) {return getTime(a)==getTime(b) && std::ranges::equal(a.psi.dataStorage(),b.psi.dataStorage());}

/// The largest difference of two density operators, element by element
double distance(const DensityOperator<1>& a, const DensityOperator<1>& b)
{
  double res=0;
  for (size_t k=0; k<a.dataStorage().size(); ++k) res=std::max(res,std::abs(a.dataStorage()[k]-b.dataStorage()[k]));
  return res;
}

/// What an ensemble of ensembles streams here: the photon number in the average of everything in it
struct AverageOfEnsembles
{
  mutable DensityOperator<1> rho;

  auto operator()(double, const auto& ensembles) const
  {
    for (dcomp& v : rho.dataStorage()) v=0.;
    for (const auto& e : ensembles) addToAverage(e,rho,1./std::size(ensembles));
    double n=0;
    for (size_t k=0; k<cutoff; ++k) n+=k*real(rho(k,k));
    return hana::make_tuple(slv<"photon number">(n));
  }
};

} // anonymous


TEST_CASE("Ensemble: the density operator is the average of the normalized states, and what is streamed is the average of the trajectories — #59", "[ensemble][qjmc]")
{
  const auto [dim,ha,li,ev,ex,descr]=system();
  const Setup s{9};
  auto e{makeEnsemble(ha,li,ev,ex,s)};
  REQUIRE(e.trajs.size()==9);

  for (double deltaT : {.37,.2,.5}) {
    advance(e,deltaT);

    // the norm of a state decays between its jumps: an average of the states as they are would be off by this much
    double smallestNorm=1;
    for (const auto& t : e.trajs) smallestNorm=std::min(smallestNorm,normSqr(t.psi));
    CHECK(smallestNorm<.9);

    const auto tdp{temporalDataPoint(e)};
    const DensityOperator<1>& rho=e.tdpCalculator.rho;

    double deviation=0, nonHermiticity=0, meanPhotonNumber=0;
    dcomp meanAmplitude=0;
    for (size_t i=0; i<dim; ++i) for (size_t j=0; j<dim; ++j) {
      dcomp expected=0;
      for (const auto& t : e.trajs) expected+=t.psi(i)*conj(t.psi(j))/normSqr(t.psi)/double(e.trajs.size());
      deviation=std::max(deviation,std::abs(rho(i,j)-expected));
      nonHermiticity=std::max(nonHermiticity,std::abs(rho(i,j)-conj(rho(j,i))));
    }
    for (const auto& t : e.trajs) {meanPhotonNumber+=photonNumber(t)/e.trajs.size(); meanAmplitude+=amplitude(t)/double(e.trajs.size());}

    CAPTURE(getTime(e));
    CHECK(deviation<1e-15);
    CHECK(nonHermiticity<1e-15);
    CHECK_THAT(trace(rho), WithinAbs(1.,1e-14));
    CHECK_THAT(hana::at_c<0>(tdp).value, WithinAbs(meanPhotonNumber,1e-13));
    CHECK(std::abs(hana::at_c<2>(tdp).value-meanAmplitude)<1e-13);
  }

  CHECK_THAT(getTime(e), WithinAbs(1.07,1e-14));
}


TEST_CASE("Ensemble: trajectory i takes the stream prngStream·nTraj + i, and evolves as it would on its own — #59", "[ensemble][qjmc][random]")
{
  const auto [dim,ha,li,ev,ex,descr]=system();

  // the mapping: runs with consecutive ordinals and ensembles of the same size share no stream
  CHECK(randomutils::streamOrdinal(7,0,0)==7); // a single trajectory
  CHECK(randomutils::streamOrdinal(7,1,0)==7); // … is an ensemble of one
  {
    std::vector<unsigned long> streams;
    for (unsigned long run=0; run<4; ++run) for (size_t i=0; i<5; ++i) streams.push_back(randomutils::streamOrdinal(run,5,i));
    std::vector<unsigned long> expected(20);
    for (size_t k=0; k<20; ++k) expected[k]=k;
    CHECK(streams==expected);
  }

  const Setup s{5,3};
  auto e{makeEnsemble(ha,li,ev,ex,s)};
  for (size_t i=0; i<5; ++i) CHECK(streamOf(logIntro(e.trajs[i]))==15+i);

  // The trajectories of the ensemble share the system, whose terms and propagator cache what they calculated for the
  // last τ: each must still evolve, to the last digit, as the trajectory with its stream does alone
  std::vector<double> intervals{.3,.05,.4,.25,1.};
  for (double deltaT : intervals) advance(e,deltaT);

  size_t jumps=0;
  for (size_t i=0; i<5; ++i) {
    auto alone{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},mode::fock(1,cutoff),s.p,15+i)};
    for (double deltaT : intervals) advance(alone,deltaT);
    CAPTURE(i);
    CHECK(sameState(e.trajs[i],alone));
    jumps+=jumpsOf(logOutro(alone));
  }
  CHECK(jumps>5);

  // different streams: different trajectories
  CHECK(!std::ranges::equal(e.trajs[0].psi.dataStorage(),e.trajs[1].psi.dataStorage()));

  // an ensemble of one is the single trajectory of the same run
  const Setup one{1,4};
  auto ensembleOfOne{makeEnsemble(ha,li,ev,ex,one)};
  auto single{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},mode::fock(1,cutoff),one.p)};
  advance(ensembleOfOne,2.); advance(single,2.);
  CHECK(streamOf(logIntro(single))==4);
  CHECK(sameState(ensembleOfOne.trajs.front(),single));
  CHECK_THAT(photonNumber(ensembleOfOne), WithinAbs(photonNumber(single),1e-13));

  CHECK_THROWS_AS(makeEnsemble(ha,li,ev,ex,Setup{0}), std::invalid_argument);
}


TEST_CASE("Ensemble: made from a system that is handed over, it owns it, and can be moved — #59", "[ensemble][qjmc]")
{
  const Setup s{4};

  // the system exists only within this function: the ensemble that leaves it has to own what its trajectories refer to
  const auto owning = [&] {
    auto [dim,ha,li,ev,ex,descr]=system();
    auto e{qjmc::makeEnsemble<qjmc::Algorithm::integrating,ODE_EngineBoost>(std::move(ha),li,std::move(ev),std::move(ex),json::object{},mode::fock(1,cutoff),s.p)};
    advance(e,.5);
    return e;
  };

  auto e{owning()};
  auto moved{std::move(e)};
  advance(moved,.5);

  const auto [dim,ha,li,ev,ex,descr]=system();
  auto reference{makeEnsemble(ha,li,ev,ex,s)};
  advance(reference,.5); advance(reference,.5);

  for (size_t i=0; i<4; ++i) CHECK(sameState(moved.trajs[i],reference.trajs[i]));
  CHECK(photonNumber(moved)==photonNumber(reference));
}


TEST_CASE("Ensemble: the state file has every trajectory, and belongs to an ensemble of its size — #59", "[ensemble][qjmc][trajectory]")
{
  const auto [dim,ha,li,ev,ex,descr]=system();
  const Setup s{5};
  auto e{makeEnsemble(ha,li,ev,ex,s)};
  advance(e,1.);

  std::ostringstream oss(std::ios_base::binary);
  {
    oarchive oar(oss);
    trajectory::WriteState<decltype(e)>::_(e,oar);
  }

  // a new ensemble, as a resubmitted run makes it, takes over the state: the trajectories, their random numbers and their logs
  auto restored{makeEnsemble(ha,li,ev,ex,s)};
  {
    std::istringstream iss(oss.str(),std::ios_base::binary);
    iarchive iar(iss);
    trajectory::ReadState<decltype(restored)>::_(restored,iar);
  }
  CHECK(getTime(restored)==1.);
  CHECK(getDtDid(restored)==getDtDid(e));

  advance(e,1.5); advance(restored,1.5);
  for (size_t i=0; i<5; ++i) CHECK(sameState(restored.trajs[i],e.trajs[i]));
  CHECK(photonNumber(restored)==photonNumber(e));
  CHECK(json::serialize(logOutro(restored))==json::serialize(logOutro(e)));

  // an ensemble of another size must not continue from it
  const Setup four{4};
  auto other{makeEnsemble(ha,li,ev,ex,four)};
  std::istringstream iss(oss.str(),std::ios_base::binary);
  iarchive iar(iss);
  CHECK_THROWS_WITH(trajectory::ReadState<decltype(other)>::_(other,iar), Catch::Matchers::ContainsSubstring("an ensemble of 5 trajectories, and this one has 4"));

  // nor a single trajectory from the state of an ensemble, nor the other way round
  auto single{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},mode::fock(1,cutoff),s.p)};
  {
    std::istringstream forSingle(oss.str(),std::ios_base::binary);
    iarchive iarForSingle(forSingle);
    CHECK_THROWS_AS(trajectory::ReadState<decltype(single)>::_(single,iarForSingle), std::runtime_error);
  }
  {
    std::ostringstream ofSingle(std::ios_base::binary);
    {
      oarchive oar(ofSingle);
      trajectory::WriteState<decltype(single)>::_(single,oar);
    }
    std::istringstream forEnsemble(ofSingle.str(),std::ios_base::binary);
    iarchive iarForEnsemble(forEnsemble);
    CHECK_THROWS_AS(trajectory::ReadState<decltype(other)>::_(other,iarForEnsemble), std::runtime_error);
  }
}


TEST_CASE("Ensemble: an initial condition that is an array on its own is that of every trajectory, normalized — #59, #38", "[ensemble][qjmc][trajectory]")
{
  const auto [dim,ha,li,ev,ex,descr]=system();
  const Setup s{3};
  auto e{makeEnsemble(ha,li,ev,ex,s)};
  CHECK_THAT(photonNumber(e), WithinAbs(1.,1e-14));

  std::ostringstream oss(std::ios_base::binary);
  {
    StateVector<1> fromFile{mode::fock(2,cutoff)};
    for (dcomp& v : fromFile.dataStorage()) v*=.5;
    oarchive oar(oss);
    oar & trajectory::SerializationMetadata{"CArray",trajectory::SerializationMetadata::ARRAY_ONLY,1} & fromFile;
  }
  std::istringstream iss(oss.str(),std::ios_base::binary);
  iarchive iar(iss);
  trajectory::ReadState<decltype(e)>::_(e,iar);

  for (const auto& t : e.trajs) {
    CHECK_THAT(normSqr(t.psi), WithinAbs(1.,1e-14));
    CHECK_THAT(photonNumber(t), WithinAbs(2.,1e-14));
  }
  CHECK_THAT(photonNumber(e), WithinAbs(2.,1e-14));

  // they go on as different trajectories
  advance(e,2.);
  CHECK(!std::ranges::equal(e.trajs[0].psi.dataStorage(),e.trajs[1].psi.dataStorage()));
}


TEST_CASE("Ensemble: the log of an interval has the jumps of each trajectory under its index, the outro every trajectory — #59, #41", "[ensemble][qjmc]")
{
  const auto [dim,ha,li,ev,ex,descr]=system();
  const Setup s{6};
  auto e{makeEnsemble(ha,li,ev,ex,s)};

  const LogTree intro{logIntro(e)};
  CHECK(intro.at("Ensemble").as_object().at("trajectories").to_number<size_t>()==6);
  CHECK(intro.contains("Trajectory 0"));

  std::vector<size_t> logged(6,0);
  for (size_t k=0; k<10; ++k) {
    const LogTree log=advance(e,.3);
    if (!std::size(log)) continue;
    for (const auto& ofTrajectory : log.at("trajectories").as_object())
      for (const auto& step : ofTrajectory.value().as_object().at("advance").as_array())
        logged[std::stoul(std::string(ofTrajectory.key()))]+=step.as_object().contains("jump");
  }

  const LogTree outro{logOutro(e)};
  const auto& outros=outro.at("Ensemble").as_array();
  REQUIRE(outros.size()==6);
  size_t jumps=0;
  for (size_t i=0; i<6; ++i) {
    CAPTURE(i);
    CHECK(logged[i]==jumpsOf(outros[i].as_object()));
    jumps+=logged[i];
  }
  CHECK(jumps>10);
}


TEST_CASE("Ensemble of ensembles: averaged like one ensemble of all the trajectories — #59", "[ensemble][qjmc]")
{
  const auto [dim,ha,li,ev,ex,descr]=system();

  // runs 0 and 1 with three trajectories each have the streams 0…2 and 3…5; run 0 with six has all of them
  const Setup first{3,0}, second{3,1}, all{6,0};

  using Inner=decltype(makeEnsemble(ha,li,ev,ex,first));
  std::vector<Inner> inner;
  inner.push_back(makeEnsemble(ha,li,ev,ex,first)); inner.push_back(makeEnsemble(ha,li,ev,ex,second));
  trajectory::Ensemble<Inner,AverageOfEnsembles> nested{std::move(inner),AverageOfEnsembles{DensityOperator<1>{{cutoff},zeroInit}}};

  auto flat{makeEnsemble(ha,li,ev,ex,all)};

  for (size_t k=0; k<5; ++k) {advance(nested,.4); advance(flat,.4);}

  CHECK(getTime(nested)==getTime(flat));
  CHECK_THAT(getDtDid(nested), WithinAbs(getDtDid(flat),1e-15));
  for (size_t i=0; i<6; ++i) CHECK(sameState(nested.trajs[i/3].trajs[i%3],flat.trajs[i]));

  const double n=hana::at_c<0>(temporalDataPoint(nested)).value;
  CHECK_THAT(n, WithinAbs(photonNumber(flat),1e-13));
  CHECK(distance(nested.tdpCalculator.rho,flat.tdpCalculator.rho)<1e-15);

  const LogTree outro{logOutro(nested)};
  CHECK(outro.at("Ensemble").as_array().size()==2);
  CHECK(outro.at("Ensemble").as_array()[1].as_object().at("Ensemble").as_array().size()==3);
}


TEST_CASE("Ensemble through run(): streamed at intervals of time, as the average of its trajectories at those times — #59", "[ensemble][qjmc][trajectory]")
{
  const auto [dim,ha,li,ev,ex,descr]=system();
  Setup s{8};
  s.p.Dt=.25; s.p.T=1.;

  auto e{makeEnsemble(ha,li,ev,ex,s)};
  const auto stream{run(e,s.p,false,true)};

  // the same trajectories, each run by itself
  std::vector<std::vector<double>> photonNumbers;
  for (size_t i=0; i<8; ++i) {
    auto alone{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,json::object{},mode::fock(1,cutoff),s.p,randomutils::streamOrdinal(s.p.prngStream,8,i))};
    auto& ofTrajectory=photonNumbers.emplace_back();
    for (const auto& [t,dtDid,tdp] : run(alone,s.p,false,true)) ofTrajectory.push_back(hana::at_c<0>(tdp).value);
  }

  REQUIRE(stream.size()==5);
  size_t k=0;
  for (const auto& [t,dtDid,tdp] : stream) {
    double mean=0;
    for (const auto& ofTrajectory : photonNumbers) mean+=ofTrajectory.at(k)/8;
    CAPTURE(k);
    CHECK(t==k*.25);
    CHECK_THAT(hana::at_c<0>(tdp).value, WithinAbs(mean,1e-13));
    ++k;
  }
}
