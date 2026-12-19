// Copyright András Vukics 2021–2023. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "Archive.h"
#include "Pars.h"
#include "FrameworkTraits.h"

#include <boost/numeric/odeint.hpp>

#include <bitset>
#include <cmath>
#include <optional>
#include <ranges>
#include <stdexcept>


namespace cppqedutils {


template <typename T, typename Time=double> concept adaptive_timestep_keeper = requires (const T& t) {
  { getDtDid(t) } -> std::convertible_to<Time>; };


namespace ode {

inline static const double epsRelDefault=1e-6; ///< The ultimate default of \link ode_engine::Pars::epsRel epsRel\endlink in the framework
inline static const double epsAbsDefault=1e-12; ///< ” for \link ode_engine::Pars::epsAbs epsAbs\endlink

/**
 * Since dtTry is at most deltaT, dtTry will drop severely if deltaT is very small (e.g. when completing a given interval at its end).
 * Since this drop can be several orders of magnitude, this must not be allowed as it would slow down the simulation extremely.
 * To patch this, we check before the actual timestep whether we are in the case of a *very small* `deltaT` (`< dtTry/nextDtTryCorrectionFactor`).
 * In such a case the actual dtTry is cached and used unchanged in the next step. That is, such a tiny step is excluded from stepsize control.
 */
inline static const double nextDtTryCorrectionFactor=10.;


/// Embodies the concept defined at https://www.boost.org/doc/libs/1_80_0/libs/numeric/odeint/doc/html/boost_numeric_odeint/concepts/system.html
template <typename T, typename State, typename Time=double>
concept system = requires (T&& t, ConstReference<State> stateIn, Reference<State> stateOut, Time time) { t(stateIn,stateOut,time) ; };


template <typename State, typename Time=double>
using SystemFunctional = std::function<void(ConstReference<State>, Reference<State>, Time)>;

/// Embodies the concept defined at https://www.boost.org/doc/libs/1_80_0/libs/numeric/odeint/doc/html/boost_numeric_odeint/concepts/controlled_stepper.html
/**
 * Lots of decays in concepts are ugly, however, cf.
 * [this suggestion](http://developercommunity.visualstudio.com/t/c-concepts-should-be-decayed/1268876)
 * [and this Q&A](http://stackoverflow.com/questions/74999063/when-if-ever-c-concepts-must-be-decayed-do-it-at-concept-definition-or-at)
 */
template <typename T, typename State, typename Time=double>
concept controlled_stepper =
  std::convertible_to<typename std::decay_t<T>::state_type,std::decay_t<State>> &&
  std::convertible_to<typename std::decay_t<T>::deriv_type,std::decay_t<State>> &&
  std::convertible_to<typename std::decay_t<T>::time_type,std::decay_t<Time>> &&
  requires (T&& t, Time deltaT, SystemFunctional<State,Time> sys, Time time, State&& stateInOut ) { t.try_step( sys , stateInOut , time , deltaT ); };


/// TODO: see whether it’s not too big an overhead to produce a LogTree every time step is calculated
/** Otherwise step can get a reference to a LogTree from the call scope */
template <typename T, typename State, typename Time=double>
concept engine = adaptive_timestep_keeper<T,Time> && logger<T> &&
  requires ( T&& t, Time deltaT, SystemFunctional<State,Time> sys, Time& time, State&& stateInOut ) {
    { step(t,deltaT,sys,time,stateInOut) } -> std::convertible_to<LogTree>; };


/// Aggregate condensing parameters related to adaptive ODE evolution in the style of a popl::OptionParser
template <typename BASE=Empty>
struct Pars : BASE
{
  double
    epsRel, ///< relative precision of ODE stepping
    epsAbs; ///< absolute precision ”

  /// The option parser keeps the addresses of the members: a copy would be left with its defaults (#50)
  Pars(const Pars&) = delete; Pars& operator=(const Pars&) = delete;

  Pars(popl::OptionParser& op) : BASE{op}
  {
    add(op,"ODE_Engine generic parameters",
      ::parameters::_("epsRel","ODE engine relative precision",epsRelDefault,epsRel),
      ::parameters::_("epsAbs","ODE engine absolute precision",epsAbsDefault,epsAbs));
  }
      
};


namespace bno=boost::numeric::odeint;


/// Binds together a ControlledErrorStepper with its construction parameters, that unfortunalety cannot be recovered from the Boost steppers otherwise.
template <typename ControlledErrorStepper>
struct ControlledErrorStepperWrapper
{
  LogTree logIntro() const {return {{"epsRel",epsRel},{"epsAbs",epsAbs}};}

  ControlledErrorStepper stepper;
  double epsRel, epsAbs;
};


template <typename Stepper>
constexpr auto StepperDescriptor=std::nullopt;


template <typename ControlledErrorStepper>
struct MakeControlledErrorStepper;


template <typename ControlledErrorStepper>
struct SerializeControlledErrorStepper
{
  template <typename Archive>
  static Archive& _(Archive& ar, ControlledErrorStepper)
  {
    return ar;
  }
};


/// A controlled stepper that doesn’t keep the derivative from the end of a step for the beginning of the next one
/**
 * “First same as last” steppers do. Between two steps the trajectories change the state behind the stepper’s back
 * (a quantum jump, renormalization, the return from the interaction picture), which would leave that derivative stale,
 * so such steppers are refused at compile time (#49).
 */
template <typename CES>
concept non_fsal_stepper = !std::same_as<typename CES::stepper_category,boost::numeric::odeint::explicit_controlled_stepper_fsal_tag>;


/// Whether every element of a state is finite: their sum is, unless one of them is NaN or infinite
bool isFinite(const std::ranges::range auto& state)
{
  double sum=0;
  for (const auto& v : state) sum+=std::real(v)+std::imag(v);
  return std::isfinite(sum);
}


/// \note These cannot be unsigned because after serialization, they will not be parsed as such, so the as_uint64 will throw
inline LogTree defaultLogger()
{
  return {{"nSteps",0z},{"nFailedSteps",0z},{"nDerivsCalls",0z}};
}


template <non_fsal_stepper CES //< here we cannot use the controlled_stepper concept, since at this point we don’t know the time, state, and system types – this comes only in the step function
         >
struct Base
{
  using Time=typename CES::time_type;
  
  Base(Time dtInit, auto&&... args)
    : ces{MakeControlledErrorStepper<CES>::_(FWD(args)...)},
      dtTry(dtInit), logger{defaultLogger()} {}

  template <typename State> requires controlled_stepper<CES,State,Time>
  auto tryStep(system<State,Time> auto sys, Time& time, State&& stateInOut) {return ces.stepper.try_step(sys,stateInOut,time,dtTry);}

  template <typename State> requires controlled_stepper<CES,State,Time>
  auto tryStep(system<State,Time> auto sys, Time& time, ConstReference<State> stateIn, State&& stateOut) {return ces.stepper.try_step(sys,stateIn,time,stateOut,dtTry);}
  
  ControlledErrorStepperWrapper<CES> ces;
  
  Time dtDid=0., dtTry;
  
  LogTree logger;
  
  friend double getDtDid(const Base& b) {return b.dtDid;}

  friend LogTree logIntro(const Base& b)
  {
    return {{StepperDescriptor<CES>,b.ces.logIntro()}}; // alternatively: {{"name",StepperDescriptor<CES>},{"parameters",b.ces.logIntro()}}, which provides standard labels
  }

  friend LogTree logOutro(const Base& b) {return b.logger;}

  /// The signature is such that it matches the signature of step in trajectories without the trailing parameters
  /**
  * The possibility of FSAL steppers (that can reuse the derivative calculated in the last stage of the previous step)
  * is not included, that would require more involved logic.
  */
  friend LogTree step(Base& b, typename CES::time_type deltaT, auto sys, typename CES::time_type& time, auto&&... states)
  {
    using Time=typename CES::time_type;

    const Time timeBefore=time;
    Time nextDtTry=( fabs(deltaT)<fabs(b.dtTry/nextDtTryCorrectionFactor) ? b.dtTry : 0. );

    // Stepping in the other direction: try the size of the last step. Before any step is done there is none,
    // and a trial step of zero would never advance, so the trial step itself is turned around (#49)
    if ( ( deltaT<0 && b.dtTry>0 ) || ( deltaT>0 && b.dtTry<0 ) ) b.dtTry = b.dtDid!=0 ? -b.dtDid : -b.dtTry;

    if (fabs(b.dtTry)>fabs(deltaT)) b.dtTry=deltaT;

    size_t nFailedSteps=0;

    for (;
          // wraps the sys functional in order that the number of calls to it can be logged
          b.tryStep( [&] (const auto& y, auto& dydt, double t) {
            ++b.logger["nDerivsCalls"].as_int64();
            return sys(y,dydt,t);
          },time,states...)!=bno::success;
          ++nFailedSteps) ;

    // The error control accepts a step whose error estimate is NaN, since no comparison with NaN holds:
    // without this check the run would go on, streaming NaNs to its end (#49)
    if ( !( isFinite(states) && ... ) )
      throw std::runtime_error("ODE engine: the state is not finite (NaN or infinity) after the step from time "+std::to_string(timeBefore));

    b.dtDid=time-timeBefore;
    if (nextDtTry) b.dtTry=nextDtTry;

    ++b.logger["nSteps"].as_int64(); b.logger["nFailedSteps"].as_int64()+=nFailedSteps;

    return {{"nFailedSteps",nFailedSteps}};
  }


  template <typename Archive>
  friend Archive& stateIO(Base& b, Archive& ar) {return SerializeControlledErrorStepper<CES>::_(ar,b.ces.stepper) & b.logger & b.dtDid & b.dtTry;}


};



/// Specializations for Boost.Odeint controlled_runge_kutta & runge_kutta_cash_karp54

template <typename ErrorStepper>
inline const std::string StepperDescriptor<bno::controlled_runge_kutta<ErrorStepper>> = "Boost.Odeint." + StepperDescriptor<ErrorStepper>;


template <typename StateType>
inline const std::string StepperDescriptor<bno::runge_kutta_cash_karp54<StateType>> = "RKCK54";


template <typename ErrorStepper>
struct MakeControlledErrorStepper<bno::controlled_runge_kutta<ErrorStepper>>
{
  static auto _(double epsRel, double epsAbs)
  {
    return ControlledErrorStepperWrapper<bno::controlled_runge_kutta<ErrorStepper>>{
      make_controlled(epsAbs,epsRel,ErrorStepper{}),epsRel,epsAbs}; // Boost.Odeint takes the absolute tolerance first (#31)
  }

  template <typename P>
  static auto _(const P& p) {return _(p.epsRel,p.epsAbs);}

  
};


} // ode


/// from this point on, Time is double everywhere
template <typename StateType>
using ODE_EngineBoost = ode::Base<boost::numeric::odeint::controlled_runge_kutta<boost::numeric::odeint::runge_kutta_cash_karp54<StateType>>>;


namespace ode {

template <typename StateType, typename P>
ODE_EngineBoost<StateType> makeBoost(double dtInit, const P& p)
{
  return {dtInit,p.epsRel,p.epsAbs};
}



} // ode


} // cppqedutils

