// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "Random.h"
#include "Trajectory.h"

#include <stdexcept>
#include <string>
#include <vector>


namespace cppqedutils::trajectory {


/// Aggregate of parameters pertaining to stochastic simulations
/** \copydetails ParsRun */
template <std::uniform_random_bit_generator RandomEngine>
struct ParsStochastic : randomutils::Pars<RandomEngine,ode::Pars<>>
{
  size_t nTraj; ///< the number of trajectories of an ensemble run in one process; 0: a single trajectory

  ParsStochastic(popl::OptionParser& op) : randomutils::Pars<RandomEngine,ode::Pars<>>{op} {
    add(op,"StochasticTrajectory",::parameters::_("nTraj","Number of trajectories of an ensemble, averaged in one process (0: a single trajectory)",0,nTraj));
  }

};


/// An ensemble of trajectories, evolved one after the other, with a function that says what to stream of them
/**
 * \tparam SingleTrajectory the type of a trajectory of the ensemble; an Ensemble is itself a trajectory, so it can be one
 * \tparam TDP_Calculator called as `tdpCalculator(time, trajs)`, it returns the temporal data point of the ensemble
 *
 * What makes an average of trajectories is up to the trajectories and to the calculator: the ensemble only keeps the
 * trajectories together, in time (they are advanced by the same interval), in the state file, and in the logs.
 * The convention for the average is the free function `addToAverage(trajectory, result, weight)`, which the Ensemble
 * has as well: it passes the call on to its trajectories with the weight divided among them. So an ensemble of
 * ensembles is averaged like the trajectories in it, without the averages in between ever being formed.
 *
 * An ensemble has no steps of its own, hence no dc mode: it streams at intervals of time.
 */
template<uniform_step SingleTrajectory, typename TDP_Calculator>
class Ensemble
{
public:
  using TrajectoriesContainer = std::vector<SingleTrajectory>;

  TrajectoriesContainer trajs;
  TDP_Calculator tdpCalculator;

  /// An average of `dtDid`s from individual trajectories.
  friend double getDtDid(const Ensemble& e)
  {
    return std::ranges::fold_left_first( e.trajs | std::views::transform([] (const SingleTrajectory& t) {
      return getDtDid(t);
    }), std::plus{} ).value()/e.trajs.size();
  }

  friend double getTime(const Ensemble& e) {return getTime(e.trajs.front());}

  /// Advances every trajectory by `deltaT`; the log has what each of them logged underway, under its index
  /** The call is unqualified, so that it finds this very function when the trajectories are ensembles themselves (#59) */
  friend ::cppqedutils::LogTree advance(Ensemble& e, double deltaT)
  {
    ::cppqedutils::LogTree res;
    for (size_t i=0; i<e.trajs.size(); ++i)
      if (::cppqedutils::LogTree log=advance(e.trajs[i],deltaT); std::size(log)) res.emplace(std::to_string(i),std::move(log));
    return std::size(res) ? ::cppqedutils::LogTree{{"trajectories",res}} : res;
  }

  /// The trajectories are made alike: the intro of the first one stands for all (in what differs, as the stream of random numbers, the others follow it)
  friend ::cppqedutils::LogTree logIntro(const Ensemble& e)
  {
    return {{"Ensemble",{{"trajectories",e.trajs.size()}}},{"Trajectory 0",logIntro(e.trajs.front())}};
  }

  /// The outro of every trajectory, in their order
  friend ::cppqedutils::LogTree logOutro(const Ensemble& e)
  {
    ::cppqedutils::json::array res;
    for (const auto& t : e.trajs) res.emplace_back(logOutro(t));
    return {{"Ensemble",res}};
  }

  friend auto temporalDataPoint(const Ensemble& e) {return e.tdpCalculator(getTime(e),e.trajs);}

  /// Adds the trajectories to an average, each with an equal share of `weight`
  friend void addToAverage(const Ensemble& e, auto& result, double weight)
  {
    for (const auto& t : e.trajs) addToAverage(t,result,weight/e.trajs.size());
  }

  /// An array on its own is the initial condition of every trajectory, if their type says how (`readEnsembleFromArrayOnlyArchive`)
  friend ::cppqedutils::iarchive& readFromArrayOnlyArchive(Ensemble& e, ::cppqedutils::iarchive& iar)
  {
    if constexpr (requires { readEnsembleFromArrayOnlyArchive(e.trajs,iar); }) return readEnsembleFromArrayOnlyArchive(e.trajs,iar);
    else throw std::runtime_error("An ensemble of trajectories of this type cannot be initialized from an array on its own");
  }

  /// The number of trajectories comes first: a state continues an ensemble of the same size only (#59)
  template <typename Archive>
  friend auto& stateIO(Ensemble& e, Archive& ar)
  {
    size_t n=e.trajs.size();
    ar & n;
    if (n!=e.trajs.size())
      throw std::runtime_error("The state is that of an ensemble of "+std::to_string(n)+" trajectories, and this one has "+std::to_string(e.trajs.size()));
    for (auto& t : e.trajs) stateIO(t,ar);
    return ar;
  }

};


} // cppqedutils::trajectory



template <typename SingleTrajectory, typename TDP_Calculator>
struct cppqedutils::trajectory::MakeSerializationMetadata<cppqedutils::trajectory::Ensemble<SingleTrajectory,TDP_Calculator>>
{
  static auto _()
  {
    auto metadataForSingle=MakeSerializationMetadata<SingleTrajectory>::_();
    return SerializationMetadata{metadataForSingle.typeID,"Ensemble of "+metadataForSingle.trajectoryID,metadataForSingle.rank};
  }
};
