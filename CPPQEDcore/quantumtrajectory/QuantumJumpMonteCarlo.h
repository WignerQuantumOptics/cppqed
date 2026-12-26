// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "QuantumTrajectory.h"

#include "Liouvillian.h"
#include "StochasticTrajectory.h"

#include <cmath>
#include <limits>
#include <memory>
#include <numeric>
#include <ranges>
#include <stdexcept>
#include <vector>


namespace quantumtrajectory {

/// Auxiliary tools to QuantumJumpMonteCarlo  
namespace qjmc {


/// The integrating algorithm is the only one: v2’s stepwise algorithm is not ported to v3 (#58)
enum class Algorithm { integrating } ;


/// Aggregate of parameters of QuantumJumpMonteCarlo
template<typename RandomEngine>
using ParsBase = trajectory::ParsStochastic<RandomEngine>;


template<Algorithm, typename> struct Pars;

template<typename RandomEngine>
struct Pars<Algorithm::integrating,RandomEngine> : public ParsBase<RandomEngine> {

  double normTol;

  Pars(popl::OptionParser& op) : ParsBase<RandomEngine>{op}
  {
    using ::parameters::_;
    add(op,"QuantumJumpMonteCarlo",
      _("normTol","QJMC: how close the squared norm has to come to its random threshold at a jump",1e-6/*0.001*/,normTol)
    );
  }

};


inline LogTree defaultLogger()
{
  return {{"Jump trajectory",json::array{}}};
}


} // qjmc


/// Implements a single Quantum-Jump Monte Carlo trajectory
/**
 * Built from a Hamiltonian, a Liouvillian, expectation values, and the exact propagator in whose picture the
 * Hamiltonian is (exact_propagator_ns::noOp for the Schrödinger picture). The jumps, their rates and the expectation
 * values are those of the Schrödinger picture: after every step of the ODE engine the propagator takes the state
 * back there, and the two pictures coincide again from that instant on (the continuous reset of the interaction
 * picture). Never remove or defer this: without it the factors of a non-unitary propagator accumulate without bound.
 */
template <qjmc::Algorithm, size_t RANK, hamiltonian<RANK> HA, expectation_values<RANK> EV, exact_propagator<RANK> EX, ode::engine<StorageType>, std::uniform_random_bit_generator>
struct QuantumJumpMonteCarlo;


using Rates = std::vector<double>;


template<
  size_t RANK,
  hamiltonian<RANK> HA,
  expectation_values<RANK> EV,
  exact_propagator<RANK> EX,
  ode::engine<StorageType> OE,
  std::uniform_random_bit_generator RandomEngine >
struct QuantumJumpMonteCarloBase
{
  QuantumJumpMonteCarloBase(QuantumJumpMonteCarloBase&&) = default;

  QuantumJumpMonteCarloBase(auto&& ha, const Liouvillian<RANK>& li, auto&& ev, auto&& ex, const json::object& descr,
                            auto&& psi, auto&& oe, randomutils::EngineWithParameters<RandomEngine> re)
  : ha{FWD(ha)}, li{li}, ev{FWD(ev)}, ex{FWD(ex)},
    psi{FWD(psi)}, oe{FWD(oe)}, re{re},
    log_{qjmc::defaultLogger()},
    intro_{{"Quantum-Jump Monte Carlo",{{"odeEngine",logIntro(this->oe)},{"randomEngine",logIntro(this->re)}}},{"system",descr}}
    {
      if (!size(li)) throw std::runtime_error("No Lindblad in QuantumJumpMonteCarlo");
      // The algorithms count the norm from 1, so the initial state is normalized here, and its norm recorded in the intro (#38).
      // A state read from a state file afterwards replaces this one together with its norm, which decays between jumps.
      const double normOfInitialState=norm(this->psi);
      if (!(normOfInitialState>0) || !std::isfinite(normOfInitialState))
        throw std::runtime_error("QuantumJumpMonteCarlo: the norm of the initial state is "+std::to_string(normOfInitialState));
      for (dcomp& v : this->psi.dataStorage()) v/=normOfInitialState;
      intro_["Quantum-Jump Monte Carlo"].as_object()["normOfInitialState"]=normOfInitialState;
      intro_.emplace("dimensions",json::value_from(getDimensions(this->psi)));
    }

  double time=0.,
         time0=0.; ///< the instant at which the interaction picture coincides with the Schrödinger picture: `time` between steps
  HA ha;
  const Liouvillian<RANK> li;
  EV ev;
  EX ex;
  StateVector<RANK> psi; ///< between steps, in the Schrödinger picture
  OE oe;
  randomutils::EngineWithParameters<RandomEngine> re;

  friend double getDtDid(const QuantumJumpMonteCarloBase& q) {return getDtDid(q.oe);}

  friend double getTime(const QuantumJumpMonteCarloBase& q) {return q.time;}

  /// TODO: put here the system-specific things
  friend LogTree logIntro(const QuantumJumpMonteCarloBase& q)
  {
    q.intro_["Jump operators"]=toJSON_array(q.li);
    return q.intro_;
  }

  friend LogTree logOutro(const QuantumJumpMonteCarloBase& q) {return {{"QJMC",q.log_},{"ODE_Engine",logOutro(q.oe)}};}

  /// An array on its own is an initial condition, hence normalized as in the constructor (#38)
  friend iarchive& readFromArrayOnlyArchive(QuantumJumpMonteCarloBase& q, iarchive& iar) {iar & q.psi; renorm(q.psi); return iar;} // MultiArray can be (de)serialized

  /** 
   * structure of QuantumJumpMonteCarlo archives:
   * metaData – array – time – ( odeStepper – odeLogger – dtDid – dtTry ) – randomEngine – logger
   * (state should precede time in order to be compatible with array-only archives)
   */
  template <typename Archive>
  friend auto& stateIO(QuantumJumpMonteCarloBase& q, Archive& ar)
  {
    stateIO(q.oe, ar & q.psi & q.time) & q.re.engine & q.log_;
    q.time0=q.time;
    return ar;
  }
  
  auto calculateRates() const
  {
    Rates res(std::size(li));
    std::ranges::transform(li, res.begin(), [&] (const Lindblad<RANK>& l) -> double {return calculateRate(l.rate,time,psi); } );
    return res;
    // TODO: with std::ranges::to the following beautiful solution will be possible:
    // return li | std::views::transform([&] (const Lindblad<RANK>& l) -> double {return calculateRate(l.rate,time,psi); } ) | std::ranges::to<Rates>() ;
  }

  double sampleRandom() {return distro_(re.engine);}

  /// Adds `weight` times |ψ⟩⟨ψ|/‖ψ‖² to the density operator of an ensemble: the norm of the state decays between its jumps (#59)
  friend void addToAverage(const QuantumJumpMonteCarloBase& q, DensityOperator<RANK>& rho, double weight) {addTo(q.psi,rho,weight/normSqr(q.psi));}

protected:
  mutable LogTree log_, intro_; // serialization can be solved via converting to/from string

  std::uniform_real_distribution<double> distro_{};

  LogTree performJump(const Rates& rates, double random)
  {
    LogTree res;

    size_t lindbladNo=0; // TODO: this could be expressed with an iterator into rates

    for (; random>0 && lindbladNo!=rates.size(); random-=rates[lindbladNo++]) ;

    if (random<0) { // Jump corresponding to Lindblad no. lindbladNo-1 occurs
      applyJump(li[--lindbladNo].jump,time,psi.mutableView());

      double normFactor=sqrt(rates[lindbladNo]);

      for (dcomp& v : psi.dataStorage()) v/=normFactor;

      res.emplace("jump",LogTree{{"no.",lindbladNo},{"at time",time}});
      log_["Jump trajectory"].as_array().push_back({time,lindbladNo});
    }

    return res;

  }


};


/// THE INTEGRATING ALGORITHM, cf. https://qutip.org/docs/latest/guide/dynamics/dynamics-monte.html
/**
 * Between jumps the state evolves under the non-Hermitian Hamiltonian, and its squared norm decays from 1. A jump comes
 * when it reaches a threshold drawn uniformly from (0,1).
 *
 * A step that takes the norm below the threshold has gone past the jump. The instant of the jump is then searched for
 * **forward only**: the state from before the step is kept, and shorter steps are tried from it, until the norm is at
 * the threshold within `normTol`. The state is never evolved backward in time. Backward, the decay becomes growth: with
 * a non-unitary propagator and a step of length Δ, the errors of the amplitudes of the level n would be magnified by
 * e^{nκΔ}, and in the interaction picture the ODE engine doesn’t keep Δ short, since the decay is not its business.
 */
template<
  size_t RANK,
  hamiltonian<RANK> HA,
  expectation_values<RANK> EV,
  exact_propagator<RANK> EX,
  ode::engine<StorageType> OE,
  std::uniform_random_bit_generator RandomEngine >
struct QuantumJumpMonteCarlo<qjmc::Algorithm::integrating,RANK,HA,EV,EX,OE,RandomEngine> : QuantumJumpMonteCarloBase<RANK,HA,EV,EX,OE,RandomEngine>
{
  QuantumJumpMonteCarlo(QuantumJumpMonteCarlo&&) = default;

  QuantumJumpMonteCarlo(auto&& ha, const Liouvillian<RANK>& li, auto&& ev, auto&& ex, const json::object& descr,
                        auto&& psi, auto&& oe, randomutils::EngineWithParameters<RandomEngine> re, double normTol)
    : QuantumJumpMonteCarloBase<RANK,HA,EV,EX,OE,RandomEngine>{
        FWD(ha),li,FWD(ev),FWD(ex),descr,
        FWD(psi),FWD(oe),re},
      normTol_{normTol}, normAt_{this->sampleRandom()}
  {
    this->log_["bisectMaxIter"]=0z;
    this->log_["maxIterOvershot"]={{"times",0z},{"maxDev",0.}};
    {
      auto& intro=this->intro_["Quantum-Jump Monte Carlo"].as_object();
      intro["algorithm"]="integrating"; intro["normTol"]=normTol;
    }
  }


  /// A single adaptive step of at most `deltaT`, ending in a jump if the jump comes within it
  friend LogTree step(QuantumJumpMonteCarlo& q, double deltaT)
  {
    // The state to return to if the step goes past the jump
    q.psiBefore_=q.psi.dataStorage();
    double tLo=q.time;
    const double dtTryBefore=q.oe.dtTry, nLo=q.normSqr_;

    q.evolve(deltaT);

    if (q.normSqr_>q.normAt_+q.normTol_) return {}; // not yet there

    // The jump is within this step, between tLo, where the norm is above the threshold, and tHi, where it is below.
    // The instant is searched for with the secant method on the logarithm of the norm, which decays about
    // exponentially, kept within the bracket by bisection. Every try is a step from tLo, or from a later instant that
    // a try has shown to be before the jump.
    double tHi=q.time,
           tOlder=tLo, gOlder=q.logDistance(nLo), tLast=tHi, gLast=q.logDistance(q.normSqr_);
    long iter=0;

    for (; std::abs(q.normSqr_-q.normAt_)>=q.normTol_ && iter<maxIter_; ++iter) {
      double tTry=tLast-gLast*(tLast-tOlder)/(gLast-gOlder);
      if (!(tTry>tLo && tTry<tHi)) tTry=(tLo+tHi)/2.; // also if the secant has no slope to go by

      q.psi.dataStorage()=q.psiBefore_; q.time=q.time0=tLo;
      q.evolve(tTry-tLo); // may fall short of tTry if the ODE engine shortens the step: any instant in the bracket will do

      tOlder=tLast; gOlder=gLast; tLast=q.time; gLast=q.logDistance(q.normSqr_);

      if (q.normSqr_>q.normAt_) {tLo=q.time; q.psiBefore_=q.psi.dataStorage();}
      else tHi=q.time;
    }

    {
      auto& l=q.log_["bisectMaxIter"].as_int64(); l=std::max(l,iter);
      if (const double dev=std::abs(q.normSqr_-q.normAt_); dev>=q.normTol_) {
        auto& o=q.log_["maxIterOvershot"].as_object();
        ++o["times"].as_int64(); o["maxDev"].as_double()=std::max(o["maxDev"].as_double(),dev);
      }
    }

    // the jump
    q.normAt_=q.sampleRandom();
    renorm(q.psi);

    auto rates(q.calculateRates());

    LogTree res=q.performJump(rates,
                              std::accumulate(rates.begin(),rates.end(),0.)*q.sampleRandom());

    q.normSqr_=1.;
    q.oe.dtTry=dtTryBefore; // the tries were short: the trial step is what it was before them

    return res;
  }


  friend auto temporalDataPoint(const QuantumJumpMonteCarlo& q)
  {
    auto res{calculateExpectationValues<RANK>( q.ev, q.time, LDO<StateVector,RANK>(q.psi) )};
    renormTDP(res,q.normSqr_);
    return res;
  }


  template <typename Archive>
  friend auto& stateIO(QuantumJumpMonteCarlo& q, Archive& ar)
  {
    return stateIO(static_cast<QuantumJumpMonteCarloBase<RANK,HA,EV,EX,OE,RandomEngine>&>(q),ar) & q.normAt_ & q.normSqr_;
  }


private:
  /// A step of the ODE engine of at most `deltaT` in the interaction picture, and back to the Schrödinger picture
  void evolve(double deltaT)
  {
    step(this->oe, deltaT, [this] (const StorageType& psiRaw, StorageType& dpsidtRaw, double t)
    {
      applyHamiltonian(this->ha,t,
                       StateVectorConstView<RANK>{this->psi.extents,this->psi.strides,0,psiRaw},
                       StateVectorView<RANK>{this->psi.extents,this->psi.strides,0,dpsidtRaw.begin(),std::ranges::fill(dpsidtRaw,0)},
                       this->time0);
    },this->time,this->psi.dataStorage());

    // The continuous reset of the interaction picture: never remove or defer it
    applyPropagator(this->ex,this->time,this->psi.mutableView(),this->time0); this->time0=this->time;

    normSqr_=normSqr(this->psi);
  }

  /// How far the squared norm `n` is from the threshold, on a logarithmic scale; a norm that underflowed counts as tiny
  double logDistance(double n) const {return std::log(std::max(n,std::numeric_limits<double>::min())/normAt_);}

  const double normTol_;
  double normAt_,     ///< the threshold of the next jump
         normSqr_=1.; ///< the squared norm of the state, which decays between jumps

  StorageType psiBefore_;

  static constexpr long maxIter_=50;

};



namespace qjmc {

/// `ex` is the exact propagator in whose picture `ha` is, as the `make` of a subsystem returns the two; exact_propagator_ns::noOp if there is none
/** `stream` is the ordinal of the trajectory’s stream of random numbers */
template <Algorithm a, template<typename> class OE, size_t RANK, typename HA, typename EV, typename EX, typename SV, typename RandomEngine>
auto make(HA&& ha, const Liouvillian<RANK>& li, EV&& ev, EX&& ex, const json::object& descr, SV&& state, const Pars<a,RandomEngine>& p, unsigned long stream)
{
  using ODE=OE<StorageType>;

  double iDt=initialTimeStep(ha,getDimensions(state)); // precalculate, since ha gets forwarded (i.e., potentially moved)

  return QuantumJumpMonteCarlo<a,RANK,HA,EV,EX,ODE,RandomEngine>{
    FWD(ha),li,FWD(ev),FWD(ex),descr,
    FWD(state),
    ODE{iDt,p.epsRel,p.epsAbs},
    randomutils::EngineWithParameters<RandomEngine>{p.seed,stream},
    p.normTol };
}


/// A single trajectory: its stream of random numbers is that of the run, `--prngStream`
template <Algorithm a, template<typename> class OE, size_t RANK, typename HA, typename EV, typename EX, typename SV, typename RandomEngine>
auto make(HA&& ha, const Liouvillian<RANK>& li, EV&& ev, EX&& ex, const json::object& descr, SV&& state, const Pars<a,RandomEngine>& p)
{
  return make<a,OE>(FWD(ha),li,FWD(ev),FWD(ex),descr,FWD(state),p,randomutils::streamOrdinal(p.prngStream,1,0));
}


/// What the trajectories of an ensemble share: the system, which they evolve one after the other
/**
 * The terms of a Hamiltonian in the interaction picture and the exact propagators cache what they calculated for the
 * last τ, and calculate again when the next trajectory comes with its own. One system therefore serves any number of
 * trajectories that take their turns, as in an Ensemble. Trajectories running at once, in threads, would need a copy
 * each (#59).
 *
 * A member is a reference where the ensemble was made from an lvalue, as with a single trajectory.
 */
template <typename HA, typename EV, typename EX>
struct SharedSystem { HA ha; EV ev; EX ex; };


/// What an ensemble of trajectories streams: the expectation values in the average of their states
/**
 * The density operator ρ = Σ|ψ⟩⟨ψ|/(N‖ψ‖²) is formed at each output, each state counting with its own norm, which decays
 * between its jumps. That takes N·dim² operations and dim² of memory: an ensemble in one process is for a system whose
 * density operator fits in memory, and for an output that is not too dense. Beyond that, the trajectories are run as
 * jobs of their own, and what they stream is averaged afterwards.
 *
 * It owns the system that the trajectories share, on the heap: they refer to it, and the ensemble can still be moved.
 */
template <size_t RANK, typename HA, typename EV, typename EX>
struct EnsembleAverage
{
  std::unique_ptr<const SharedSystem<HA,EV,EX>> system;
  mutable DensityOperator<RANK> rho; ///< the average at the last output

  auto operator()(double t, const auto& trajs) const
  {
    for (dcomp& v : rho.dataStorage()) v=0.;
    for (const auto& traj : trajs) addToAverage(traj,rho,1./std::size(trajs));
    return calculateExpectationValues<RANK>(system->ev,t,LDO<DensityOperator,RANK>(rho));
  }

};


/// An ensemble of `p.nTraj` trajectories from the same initial state, which is copied into each
/**
 * Trajectory i has the stream randomutils::streamOrdinal(p.prngStream,p.nTraj,i) of random numbers: runs with
 * different `--prngStream` and the same `--nTraj` share none.
 */
template <Algorithm a, template<typename> class OE, size_t RANK, typename HA, typename EV, typename EX, typename RandomEngine>
auto makeEnsemble(HA&& ha, const Liouvillian<RANK>& li, EV&& ev, EX&& ex, const json::object& descr, const StateVector<RANK>& psi, const Pars<a,RandomEngine>& p)
{
  if (!p.nTraj) throw std::invalid_argument("An ensemble needs at least one trajectory");

  using HAR=const std::remove_reference_t<HA>&; using EVR=const std::remove_reference_t<EV>&; using EXR=const std::remove_reference_t<EX>&;
  using Single=QuantumJumpMonteCarlo<a,RANK,HAR,EVR,EXR,OE<StorageType>,RandomEngine>;

  auto system{std::make_unique<const SharedSystem<HA,EV,EX>>(FWD(ha),FWD(ev),FWD(ex))};

  std::vector<Single> trajs; trajs.reserve(p.nTraj);
  for (size_t i=0; i<p.nTraj; ++i)
    trajs.push_back(make<a,OE,RANK,HAR,EVR,EXR>(system->ha,li,system->ev,system->ex,descr,
                                                StateVector<RANK>{copy(psi)},p,randomutils::streamOrdinal(p.prngStream,p.nTraj,i)));

  return trajectory::Ensemble<Single,EnsembleAverage<RANK,HA,EV,EX>>{
    std::move(trajs), {std::move(system),DensityOperator<RANK>{getDimensions(psi),zeroInit}} };
}


} // qjmc


/// An initial condition that is an array on its own is that of every trajectory of an ensemble, normalized as for a single one (#38)
template <qjmc::Algorithm a, size_t RANK, typename HA, typename EV, typename EX, typename OE, typename RandomEngine>
iarchive& readEnsembleFromArrayOnlyArchive(std::vector<QuantumJumpMonteCarlo<a,RANK,HA,EV,EX,OE,RandomEngine>>& trajs, iarchive& iar)
{
  readFromArrayOnlyArchive(trajs.front(),iar);
  for (auto& t : trajs | std::views::drop(1)) t.psi=StateVector<RANK>{copy(trajs.front().psi)};
  return iar;
}


/// Runs a trajectory, or, with `--nTraj`, an ensemble of them in this process
/**
 * Without an observer the run stops by itself when what it streams doesn’t change any more, if `--autoStopRepetition`
 * asks for that (trajectory::AutostopHandlerGeneric). An observer, called with each temporal data point that is
 * streamed, takes the place of this.
 */
template <qjmc::Algorithm a, template<typename> class OE, typename RandomEngine, size_t RANK, typename HA, typename EV, typename EX, typename SV, typename... AH>
requires ( sizeof...(AH)<=1 )
void run(HA&& ha, const Liouvillian<RANK>& li, EV&& ev, EX&& ex, const json::object& descr, SV&& state, trajectory::Pars<qjmc::Pars<a,RandomEngine>>& p, AH&&... observer)
{
  if (!p.nTraj) // single trajectory
    run(qjmc::make<a,OE>(FWD(ha),li,FWD(ev),FWD(ex),descr,FWD(state),p),p,FWD(observer)...);
  else
    run(qjmc::makeEnsemble<a,OE>(FWD(ha),li,FWD(ev),FWD(ex),descr,state,p),p,FWD(observer)...);
}


} // quantumtrajectory


template <quantumtrajectory::qjmc::Algorithm a, size_t RANK, typename HA, typename EV, typename EX, typename ODE_Engine, typename RandomEngine>
struct cppqedutils::trajectory::MakeSerializationMetadata<quantumtrajectory::QuantumJumpMonteCarlo<a,RANK,HA,EV,EX,ODE_Engine,RandomEngine>>
{
  static auto _() {return SerializationMetadata{"CArray","QuantumJumpMonteCarlo",RANK};}
};
