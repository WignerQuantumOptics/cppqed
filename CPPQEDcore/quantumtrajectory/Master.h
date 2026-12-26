// Copyright András Vukics 2006–2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
#pragma once

#include "Liouvillian.h"
#include "QuantumTrajectory.h"

#include "SliceIterator.h"

#include <optional>



namespace quantumtrajectory {


/// Auxiliary tools to Master
namespace master {

using Pars = ode::Pars<>;


/// What the right-hand side of the master equation needs besides ρ: the offsets of its columns, and, in the interaction picture, room to take ρ to the Schrödinger picture
template <size_t RANK>
class Workspace
{
public:
  explicit Workspace(Dimensions<RANK> dimensions) : factors_{dimensions,zeroInit} {}

  /// The offsets of the columns of `rho`: of its slices along the first RANK axes
  const std::vector<size_t>& columnOffsets(DensityOperatorConstView<RANK> rho) const {return columnOffsets_(rho);}

  /// Calculates the factors u of U(t,t0) = diag(u), by applying the propagator to a state of ones. Returns whether U differs from 1
  bool setFactors(const exact_propagator<RANK> auto& ex, double t, double t0)
  {
    std::ranges::fill(factors_.dataStorage(),1.);
    applyPropagator(ex,t,factors_.mutableView(),t0);
    return std::ranges::any_of(factors_.dataStorage(),[] (dcomp u) {return u!=1.;});
  }

  const StorageType& factors() const {return factors_.dataStorage();}

  /// Two arrays of the size of ρ, there from the first call on: without a propagator they are never asked for
  std::pair<DensityOperator<RANK>&,DensityOperator<RANK>&> scratch()
  {
    if (!scratch_) scratch_.emplace(DensityOperator<RANK>{factors_.extents,zeroInit},DensityOperator<RANK>{factors_.extents,zeroInit});
    return {scratch_->first,scratch_->second};
  }

private:
  StateVector<RANK> factors_;
  SliceOffsets<compileTimeOrdinals<RANK>,2*RANK> columnOffsets_;
  std::optional<std::pair<DensityOperator<RANK>,DensityOperator<RANK>>> scratch_;

};


/// ρ ← UρU† for U = diag(u): ρ_ij u_i u_j*. `rho` is a whole density operator (contiguous, without offset)
template <size_t RANK>
void transform(DensityOperatorView<RANK> rho, const StorageType& u)
{
  const size_t dim=u.size();
  for (size_t j=0; j<dim; ++j) for (size_t i=0; i<dim; ++i) rho.dataView[i+dim*j]*=u[i]*conj(u[j]);
}


/// Adds the right-hand side of the master equation to `drhodt`, which the caller has zeroed
/**
 * With K = H_eff/i = −iH − ½ΣJ†J, which is what the Hamiltonian adds to dψ/dt, the equation is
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
 * **In the interaction picture** of the exact propagator `ex`, `rho` is ρ_I, with ρ = U ρ_I U† for U = U(t,t0), and
 * `ha` is in that picture already. The superoperators are not: like the jumps of a trajectory, they are those of the
 * Schrödinger picture, whatever the picture (#30). So ρ_I is taken to the Schrödinger picture, the superoperators
 * are applied there, and what they give is taken back: U⁻¹ [Σ J (U ρ_I U†) J†] U⁻†. U is diagonal, so the two
 * transformations are an elementwise product each. They cost two passes over ρ, where the Hamiltonian costs a pass
 * for each of its diagonals.
 *
 * With a non-unitary U the factors are e^{∓(λ_i+λ_j*)(t−t0)}: for a mode they span e^{±2Nκ(t−t0)} over N levels.
 * The continuous reset keeps t−t0 within a step, but a step is not shortened for their sake. Where 2Nκ times the
 * step could approach 700, the range of a double, use the unitary part of the interaction picture.
 */
template <size_t RANK>
void derivative(const hamiltonian<RANK> auto& ha, const Liouvillian<RANK>& li, const exact_propagator<RANK> auto& ex, double t,
                DensityOperatorConstView<RANK> rho, DensityOperatorView<RANK> drhodt, double t0, Workspace<RANK>& w)
{
  {
    const auto& columnOffsets{w.columnOffsets(rho)};
    for (auto&& [psi,dpsidt] : std::views::zip(sliceRange<compileTimeOrdinals<RANK>>(rho,columnOffsets),
                                               sliceRange<compileTimeOrdinals<RANK>>(drhodt,columnOffsets)))
      applyHamiltonian(ha,t,psi,dpsidt,t0);
  }

  twoTimesRealPartOfSelf(drhodt);

  if (li.empty()) return;

  if (!w.setFactors(ex,t,t0)) {
    for (const Lindblad<RANK>& l : li) applySuperoperator<RANK>(l.superoperator,t,rho,drhodt);
    return;
  }

  auto [rhoS,recycled]=w.scratch();
  const StorageType& u{w.factors()};
  const size_t dim=u.size();

  for (size_t j=0; j<dim; ++j) for (size_t i=0; i<dim; ++i) rhoS.dataStorage()[i+dim*j]=u[i]*conj(u[j])*rho.dataView[i+dim*j];

  std::ranges::fill(recycled.dataStorage(),0.);
  for (const Lindblad<RANK>& l : li) applySuperoperator<RANK>(l.superoperator,t,rhoS,recycled.mutableView());

  for (size_t j=0; j<dim; ++j) for (size_t i=0; i<dim; ++i) drhodt.dataView[i+dim*j]+=recycled.dataStorage()[i+dim*j]/(u[i]*conj(u[j]));
}

inline LogTree defaultLogger() {return {{"maxNonHermiticity",0.},{"maxTraceDeviation",0.}};}

} // master


/// Master equation evolution from a \link quantumdata::DensityOperator density-operator\endlink initial condition
/**
 * Built from what a quantum-jump trajectory is built from: a Hamiltonian (non-Hermitian, cf. master::derivative),
 * a Liouvillian, whose Lindblads need their superoperators here, expectation values, and the exact propagator in
 * whose picture the Hamiltonian is. After every step the propagator takes ρ back to the Schrödinger picture,
 * ρ ← UρU†, and the two pictures coincide again from that instant on (cf. QuantumJumpMonteCarlo).
 *
 * After that ρ is made Hermitian and its trace 1 again. The Hermiticity is essential (cf. master::derivative).
 * What the step left of either defect is recorded before it is removed, and the largest of each goes into the outro
 * of the log (`maxNonHermiticity`, `maxTraceDeviation`). When the Hamiltonian and the superoperators are consistent
 * with the jumps, the right-hand side is Hermitian and has no trace, and:
 * - in the Schrödinger picture, and with a unitary propagator, both are rounding (1e-15): the ODE engine conserves
 *   the trace, a linear invariant, exactly;
 * - with a non-unitary propagator, the trace of the density operator in the Schrödinger picture is not an invariant of
 *   the equation that the ODE engine integrates, so `maxTraceDeviation` is at the tolerance of the engine.
 * A larger `maxTraceDeviation` tells of a Hamiltonian or a superoperator that doesn’t belong to the jumps.
 *
 * \note The ODE engine stores several (for RKCK54, seven) density operators, and the interaction picture two more.
 */
template <size_t RANK,
          hamiltonian<RANK> HA,
          expectation_values<RANK> EV,
          exact_propagator<RANK> EX,
          ode::engine<StorageType> OE>
struct Master
{
  Master(Master&&) = default;

  Master(auto&& ha, const Liouvillian<RANK>& li, auto&& ev, auto&& ex, const json::object& descr, auto&& rho, auto&& oe)
    : ha{FWD(ha)}, li{li}, ev{FWD(ev)}, ex{FWD(ex)}, rho{FWD(rho)}, oe{FWD(oe)},
      log_{master::defaultLogger()},
      intro_{{"Master equation",{{"odeEngine",logIntro(this->oe)}}},{"system",descr}},
      workspace_{getDimensions(this->rho)}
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

  double time=0.,
         time0=0.; ///< the instant at which the interaction picture coincides with the Schrödinger picture: `time` between steps
  HA ha;
  const Liouvillian<RANK> li;
  EV ev;
  EX ex;
  DensityOperator<RANK> rho; ///< between steps, in the Schrödinger picture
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
      master::derivative<RANK>(m.ha,m.li,m.ex,t,
                               DensityOperatorConstView<RANK>{m.rho.extents,m.rho.strides,0,rhoRaw},
                               DensityOperatorView<RANK>{m.rho.extents,m.rho.strides,0,drhodtRaw.begin(),std::ranges::fill(drhodtRaw,0)},
                               m.time0,m.workspace_);
    },m.time,m.rho.dataStorage());

    // Back to the Schrödinger picture: the continuous reset of the interaction picture. Never remove or defer it
    if (m.workspace_.setFactors(m.ex,m.time,m.time0)) master::transform<RANK>(m.rho.mutableView(),m.workspace_.factors());
    m.time0=m.time;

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

  master::Workspace<RANK> workspace_;

};



namespace master {


/// `ex` is the exact propagator in whose picture `ha` is, as the `make` of a subsystem returns the two; exact_propagator_ns::noOp if there is none
template <template<typename> class OE, size_t RANK, typename HA, typename EV, typename EX, typename DO>
auto make(HA&& ha, const Liouvillian<RANK>& li, EV&& ev, EX&& ex, const json::object& descr, DO&& rho, const Pars& p)
{
  using ODE=OE<StorageType>;

  double iDt=initialTimeStep(ha,getDimensions(rho)); // precalculate, since ha gets forwarded (i.e., potentially moved)

  return Master<RANK,HA,EV,EX,ODE>{FWD(ha),li,FWD(ev),FWD(ex),descr,FWD(rho),ODE{iDt,p.epsRel,p.epsAbs}};
}


} // master


/// Runs the master equation from the density operator `rho`
/**
 * Without an observer the run stops by itself in the steady state, if `--autoStopRepetition` asks for that
 * (trajectory::AutostopHandlerGeneric). An observer, called with each temporal data point that is streamed, takes the
 * place of this.
 */
template <template<typename> class OE, size_t RANK, typename HA, typename EV, typename EX, typename DO, typename... AH>
requires ( sizeof...(AH)<=1 )
void run(HA&& ha, const Liouvillian<RANK>& li, EV&& ev, EX&& ex, const json::object& descr, DO&& rho, trajectory::Pars<master::Pars>& p, AH&&... observer)
{
  run(master::make<OE>(FWD(ha),li,FWD(ev),FWD(ex),descr,FWD(rho),p),p,FWD(observer)...);
}


} // quantumtrajectory


template <size_t RANK, typename HA, typename EV, typename EX, typename OE>
struct cppqedutils::trajectory::MakeSerializationMetadata<quantumtrajectory::Master<RANK,HA,EV,EX,OE>>
{
  static auto _() {return SerializationMetadata{"CArray","Master",2*RANK};}
};
