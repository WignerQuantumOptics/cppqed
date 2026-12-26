// Copyright András Vukics 2023–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "QuantumTrajectory.h"


namespace quantumtrajectory {


namespace schrödinger { using Pars = ode::Pars<>; } // schrödinger


/// The Schrödinger equation dψ/dt = (H/i)ψ from a state-vector initial condition: a closed system
/**
 * Built from a Hamiltonian, expectation values and the exact propagator in whose picture the Hamiltonian is, as a
 * quantum-jump trajectory is, without the Liouvillian. After every step the propagator takes the state back to the
 * Schrödinger picture (cf. QuantumJumpMonteCarlo).
 *
 * Nothing is done to the state between the steps. With a Hermitian Hamiltonian the norm stays 1 to the tolerance of
 * the ODE engine. With the non-Hermitian Hamiltonian of an open system the norm decays, and the expectation values,
 * which are not divided by it, decay with it: for an open system use QuantumJumpMonteCarlo or Master.
 */
template <size_t RANK,
          hamiltonian<RANK> HA,
          expectation_values<RANK> EV,
          exact_propagator<RANK> EX,
          ode::engine<StorageType> OE>
struct Schrödinger
{
  Schrödinger(Schrödinger&&) = default;

  Schrödinger(auto&& ha, auto&& ev, auto&& ex, const json::object& descr, auto&& psi, auto&& oe)
    : ha{FWD(ha)}, ev{FWD(ev)}, ex{FWD(ex)}, psi{FWD(psi)}, oe{FWD(oe)},
      intro_{{"Schrödinger equation",{{"odeEngine",logIntro(this->oe)}}},{"system",descr}}
  {
    // The initial state is normalized, and its norm recorded in the intro, as for a quantum-jump trajectory (#38)
    const double normOfInitialState=norm(this->psi);
    if (!(normOfInitialState>0) || !std::isfinite(normOfInitialState))
      throw std::runtime_error("Schrödinger: the norm of the initial state is "+std::to_string(normOfInitialState));
    for (dcomp& v : this->psi.dataStorage()) v/=normOfInitialState;
    intro_["Schrödinger equation"].as_object()["normOfInitialState"]=normOfInitialState;
    intro_.emplace("dimensions",json::value_from(getDimensions(this->psi)));
  }

  double time=0., time0=0.;
  HA ha;
  EV ev;
  EX ex;
  StateVector<RANK> psi;
  OE oe;

  friend double getDtDid(const Schrödinger& s) {return getDtDid(s.oe);}

  friend double getTime(const Schrödinger& s) {return s.time;}

  friend LogTree logIntro(const Schrödinger& s) {return s.intro_;}

  friend LogTree logOutro(const Schrödinger& s) {return {{"ODE_Engine",logOutro(s.oe)}};}

  friend LogTree step(Schrödinger& s, double deltaT)
  {
    auto res = step(s.oe, deltaT, [&] (const StorageType& psiRaw, StorageType& dpsidtRaw, double t)
    {
      applyHamiltonian(s.ha,t,
                       StateVectorConstView<RANK>{s.psi.extents,s.psi.strides,0,psiRaw},
                       StateVectorView<RANK>{s.psi.extents,s.psi.strides,0,dpsidtRaw.begin(),std::ranges::fill(dpsidtRaw,0)},
                       s.time0);
    },s.time,s.psi.dataStorage());

    // The continuous reset of the interaction picture: never remove or defer it
    applyPropagator(s.ex,s.time,s.psi.mutableView(),s.time0); s.time0=s.time;

    return res;
  }

  friend auto temporalDataPoint(const Schrödinger& s)
  {
    return calculateExpectationValues<RANK>( s.ev, s.time, LDO<StateVector,RANK>(s.psi) );
  }

  /// An array on its own is an initial condition, hence normalized as in the constructor
  friend iarchive& readFromArrayOnlyArchive(Schrödinger& s, iarchive& iar) {iar & s.psi; renorm(s.psi); return iar;}

  /**
   * structure of Schrödinger archives:
   * metaData – array – time – ( odeStepper – odeLogger – dtDid – dtTry )
   * (state should precede time in order to be compatible with array-only archives)
   */
  template <typename Archive>
  friend auto& stateIO(Schrödinger& s, Archive& ar)
  {
    stateIO(s.oe, ar & s.psi & s.time);
    s.time0=s.time;
    return ar;
  }

private:
  LogTree intro_;

};


namespace schrödinger {


template <template<typename> class OE, typename HA, typename EV, typename EX, typename SV>
auto make(HA&& ha, EV&& ev, EX&& ex, const json::object& descr, SV&& psi, const Pars& p)
{
  constexpr size_t RANK=multiArrayRank_v<std::decay_t<SV>>;
  using ODE=OE<StorageType>;

  double iDt=initialTimeStep<RANK>(ha,getDimensions(psi)); // precalculate, since ha gets forwarded (i.e., potentially moved)

  return Schrödinger<RANK,HA,EV,EX,ODE>{FWD(ha),FWD(ev),FWD(ex),descr,FWD(psi),ODE{iDt,p.epsRel,p.epsAbs}};
}


} // schrödinger


/// Runs the Schrödinger equation from the state vector `psi`
/** An observer, called with each temporal data point that is streamed, takes the place of autostop (trajectory::AutostopHandlerGeneric) */
template <template<typename> class OE, typename HA, typename EV, typename EX, typename SV, typename... AH>
requires ( sizeof...(AH)<=1 )
void run(HA&& ha, EV&& ev, EX&& ex, const json::object& descr, SV&& psi, trajectory::Pars<schrödinger::Pars>& p, AH&&... observer)
{
  run(schrödinger::make<OE>(FWD(ha),FWD(ev),FWD(ex),descr,FWD(psi),p),p,FWD(observer)...);
}


} // quantumtrajectory


template <size_t RANK, typename HA, typename EV, typename EX, typename OE>
struct cppqedutils::trajectory::MakeSerializationMetadata<quantumtrajectory::Schrödinger<RANK,HA,EV,EX,OE>>
{
  static auto _() {return SerializationMetadata{"CArray","Schrödinger",RANK};}
};
