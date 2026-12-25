// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "Liouvillian.h"
#include "QuantumTrajectory.h"

#include "SliceIterator.h"



namespace quantumtrajectory {


/// Auxiliary tools to Master
namespace master {

using Pars = ode::Pars<>;

/// Adds the right-hand side of the master equation to `drhodt`, which the caller has zeroed
/**
 * With K = H_eff/i = −iH − ½ΣJ†J, which is what the Hamiltonian `ha` adds to dψ/dt, the equation is
 * dρ/dt = Kρ + ρK† + Σ JρJ†.
 *
 * - Kρ: `ha` is applied to every column of ρ as to a state vector (the row indices are those of the ket). So the
 *   master equation needs no Hamiltonian of its own, and gets every term of it that a trajectory gets.
 * - ρK† = (Kρ)† for a Hermitian ρ, so the adjoint of what the first step gave is added, in place. Under this shortcut
 *   the part of ρ that rounding makes anti-Hermitian is not damped but grows, which is why Master makes ρ Hermitian
 *   again after every step.
 * - Σ JρJ†: the superoperators of the Lindblads.
 *
 * The trace is conserved when K + K† = −ΣJ†J holds for the jumps as they are truncated (#32), and each
 * superoperator is JρJ† of the same truncated J (#28).
 *
 * `columnOffsets` are the offsets of the columns of `rho`: of its slices along the first RANK axes.
 */
template <size_t RANK>
void derivative(const hamiltonian<RANK> auto& ha, const Liouvillian<RANK>& li, double t,
                DensityOperatorConstView<RANK> rho, DensityOperatorView<RANK> drhodt, double t0,
                const std::vector<size_t>& columnOffsets)
{
  for (auto&& [psi,dpsidt] : std::views::zip(sliceRange<compileTimeOrdinals<RANK>>(rho,columnOffsets),
                                             sliceRange<compileTimeOrdinals<RANK>>(drhodt,columnOffsets)))
    applyHamiltonian(ha,t,psi,dpsidt,t0);

  twoTimesRealPartOfSelf(drhodt);

  for (const Lindblad<RANK>& l : li) applySuperoperator<RANK>(l.superoperator,t,rho,drhodt);
}

inline LogTree defaultLogger() {return {{"maxNonHermiticity",0.},{"maxTraceDeviation",0.}};}

} // master


/// Master equation evolution from a \link quantumdata::DensityOperator density-operator\endlink initial condition
/**
 * Built from what a quantum-jump trajectory is built from: a Hamiltonian (non-Hermitian, cf. master::derivative),
 * a Liouvillian, whose Lindblads need their superoperators here, and expectation values.
 *
 * After every step ρ is made Hermitian and its trace 1 again. The Hermiticity is essential (cf. master::derivative).
 * What the step left of either defect is recorded before it is removed, and the largest of each goes into the outro
 * of the log (`maxNonHermiticity`, `maxTraceDeviation`). Both are rounding, 1e-15, when the Hamiltonian and the
 * superoperators are consistent with the jumps, since the right-hand side is then Hermitian and has no trace. A
 * larger `maxTraceDeviation` tells of a Hamiltonian or a superoperator that doesn't belong to the jumps.
 *
 * There is no exact propagator here yet (#30, #57): the equation is integrated in the Schrödinger picture.
 *
 * \note The ODE engine stores several (for RKCK54, seven) density operators.
 */
template <size_t RANK,
          hamiltonian<RANK> HA,
          expectation_values<RANK> EV,
          ode::engine<StorageType> OE>
struct Master
{
  Master(Master&&) = default;

  Master(auto&& ha, const Liouvillian<RANK>& li, auto&& ev, const json::object& descr, auto&& rho, auto&& oe)
    : ha{FWD(ha)}, li{li}, ev{FWD(ev)}, rho{FWD(rho)}, oe{FWD(oe)},
      log_{master::defaultLogger()},
      intro_{{"Master equation",{{"odeEngine",logIntro(this->oe)}}},{"system",descr}}
  {
    for (const Lindblad<RANK>& l : this->li)
      if (!std::visit([] (const auto& s) {return bool(s);},l.superoperator))
        throw std::runtime_error("Master: the Lindblad “"+l.label+"” has no superoperator");

    // The trace is counted from 1, so the initial state is normalized here, and its trace recorded in the intro (cf. #38)
    const double traceOfInitialState=trace(this->rho);
    if (!(traceOfInitialState>0) || !std::isfinite(traceOfInitialState))
      throw std::runtime_error("Master: the trace of the initial state is "+std::to_string(traceOfInitialState));
    for (dcomp& v : this->rho.dataStorage()) v/=traceOfInitialState;
    intro_["Master equation"].as_object()["traceOfInitialState"]=traceOfInitialState;
    intro_.emplace("dimensions",json::value_from(getDimensions(this->rho)));
  }

  double time=0., time0=0.;
  HA ha;
  const Liouvillian<RANK> li;
  EV ev;
  DensityOperator<RANK> rho;
  OE oe;

  friend double getDtDid(const Master& m) {return getDtDid(m.oe);}

  friend double getTime(const Master& m) {return m.time;}

  friend LogTree logIntro(const Master& m)
  {
    m.intro_["Jump operators"]=toJSON_array(m.li);
    return m.intro_;
  }

  friend LogTree logOutro(const Master& m) {return {{"Master",m.log_},{"ODE_Engine",logOutro(m.oe)}};}

  friend LogTree step(Master& m, double deltaT)
  {
    auto res = step ( m.oe, deltaT, [&] (const StorageType& rhoRaw, StorageType& drhodtRaw, double t)
    {
      const DensityOperatorConstView<RANK> rho{m.rho.extents,m.rho.strides,0,rhoRaw};
      master::derivative<RANK>(m.ha,m.li,t,rho,
                               DensityOperatorView<RANK>{m.rho.extents,m.rho.strides,0,drhodtRaw.begin(),std::ranges::fill(drhodtRaw,0)},
                               m.time0,m.columnOffsets_(rho));
    },m.time,m.rho.dataStorage());

    // ρ is made exactly Hermitian and of trace 1: ρ + ρ†, divided by its trace. Never remove or defer the first
    // (cf. master::derivative). What the step left of the two defects is recorded before.
    m.record("maxNonHermiticity",nonHermiticity(m.rho));
    twoTimesRealPartOfSelf(m.rho.mutableView());
    m.record("maxTraceDeviation",std::abs(renorm(m.rho)/2.-1.));

    return res;
  }

  friend auto temporalDataPoint(const Master& m)
  {
    return calculateExpectationValues<RANK>( m.ev, m.time, LDO<DensityOperator,RANK>(m.rho) );
  }

  /// An array on its own is an initial condition, hence normalized as in the constructor
  friend iarchive& readFromArrayOnlyArchive(Master& m, iarchive& iar) {iar & m.rho; renorm(m.rho); return iar;}

  /**
   * structure of Master archives:
   * metaData – array – time – ( odeStepper – odeLogger – dtDid – dtTry ) – logger
   * (state should precede time in order to be compatible with array-only archives)
   */
  template <typename Archive>
  friend auto& stateIO(Master& m, Archive& ar)
  {
    stateIO(m.oe, ar & m.rho & m.time) & m.log_;
    m.time0=m.time;
    return ar;
  }

private:
  void record(const char* key, double value) {double& v=log_[key].as_double(); v=std::max(v,value);}

  mutable LogTree log_, intro_;

  const SliceOffsets<compileTimeOrdinals<RANK>,2*RANK> columnOffsets_;

};



namespace master {


template <template<typename> class OE, size_t RANK, typename HA, typename EV, typename DO>
auto make(HA&& ha, const Liouvillian<RANK>& li, EV&& ev, const json::object& descr, DO&& rho, const Pars& p)
{
  using ODE=OE<StorageType>;

  double iDt=initialTimeStep(ha,getDimensions(rho)); // precalculate, since ha gets forwarded (i.e., potentially moved)

  return Master<RANK,HA,EV,ODE>{FWD(ha),li,FWD(ev),descr,FWD(rho),ODE{iDt,p.epsRel,p.epsAbs}};
}


} // master


/// Runs the master equation from the density operator `rho`
template <template<typename> class OE, size_t RANK, typename HA, typename EV, typename DO, typename AH>
void run(HA&& ha, const Liouvillian<RANK>& li, EV&& ev, const json::object& descr, DO&& rho, trajectory::Pars<master::Pars>& p, AH&& observer)
{
  run(master::make<OE>(FWD(ha),li,FWD(ev),descr,FWD(rho),p),p,FWD(observer));
}


} // quantumtrajectory


template <size_t RANK, typename HA, typename EV, typename OE>
struct cppqedutils::trajectory::MakeSerializationMetadata<quantumtrajectory::Master<RANK,HA,EV,OE>>
{
  static auto _() {return SerializationMetadata{"CArray","Master",2*RANK};}
};
