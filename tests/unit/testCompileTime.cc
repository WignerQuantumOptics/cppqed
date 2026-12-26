// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
// What the type system refuses (#103, #104, #57). v2 tested this with programs that had to fail to compile
// (Testing/compilefail: an inconsistent composite, a wrong number of subscripts). Here each misuse is a static_assert
// on the constraint that refuses it, so this file passes by compiling, and names the misuse that got through if it doesn’t.
#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "Qbit.h"
#include "QuantumJumpMonteCarlo.h"

#include "pcg_random.hpp"

namespace {

using namespace cppqedutils; using namespace quantumdata; using namespace quantumdynamics; using namespace quantumtrajectory;


// ─── A view of a state is indexed with as many indices as its rank ───────────────────────────────────────────────────
// (An owner forwards its indices to its view, so there a wrong number is an error as well, but not one that a concept sees.)

template <typename V, typename... I> concept indexable = requires (V v, I... i) { v(i...); };

static_assert( indexable<StateVectorConstView<1>,size_t>);
static_assert(!indexable<StateVectorConstView<1>,size_t,size_t>);

static_assert( indexable<StateVectorConstView<2>,size_t,size_t>);
static_assert(!indexable<StateVectorConstView<2>,size_t>);
static_assert(!indexable<StateVectorConstView<2>,size_t,size_t,size_t>);

static_assert( indexable<StateVectorView<3>,size_t,size_t,size_t>);
static_assert(!indexable<StateVectorView<3>,size_t,size_t>);

// a density operator of one subsystem has a row and a column index
static_assert( indexable<DensityOperatorConstView<1>,size_t,size_t>);
static_assert(!indexable<DensityOperatorConstView<1>,size_t>);

// the direct product of states adds their ranks
static_assert(std::same_as<decltype(std::declval<StateVector<1>>() % std::declval<StateVector<2>>()),StateVector<3>>);


// ─── A term of a Hamiltonian has the rank of the system ──────────────────────────────────────────────────────────────

using ModeH=decltype(mode::hamiltonian(1,dcomp{},0.,dcomp{}));
using QbitH=decltype(qbit::fullH(dcomp{},dcomp{}));
using CouplingH=decltype(jaynescummings::hamiltonian<0,1>(1,dcomp{},UnaryDiagonalPropagator{},UnaryDiagonalPropagator{}));

// the forms that the subsystems return, in a picture, are Hamiltonians of the same rank
static_assert( hamiltonian<InteractionPictureTerm<1>,1>);
static_assert(!hamiltonian<InteractionPictureTerm<1>,2>);
static_assert( hamiltonian<InteractionPictureTerm<2>,2>);
static_assert( hamiltonian<qbit::Hamiltonian,1>);
static_assert(!hamiltonian<qbit::Hamiltonian,2>);

static_assert( hamiltonian<ModeH,1>);
static_assert(!hamiltonian<ModeH,2>);
static_assert( hamiltonian<QbitH,1>);
static_assert(!hamiltonian<QbitH,2>);
static_assert( hamiltonian<CouplingH,2>);
static_assert(!hamiltonian<CouplingH,1>);
static_assert(!hamiltonian<CouplingH,3>);

// and so has every term of a composite, to any depth
static_assert( hamiltonian<hana::tuple<CouplingH,CouplingH>,2>);
static_assert(!hamiltonian<hana::tuple<CouplingH,ModeH>,2>);
static_assert( hamiltonian<hana::tuple<CouplingH,hana::tuple<CouplingH,CouplingH>>,2>);
static_assert(!hamiltonian<hana::tuple<CouplingH,hana::tuple<CouplingH,QbitH>>,2>);

// the same for expectation values
using ModeEV=decltype(mode::expectationValues);

static_assert( expectation_values<ModeEV,1>);
static_assert(!expectation_values<ModeEV,2>);
static_assert(!expectation_values<hana::tuple<ModeEV,ModeEV>,2>);


// ─── The axes of a subsystem within a system: at least one, fewer than the rank, each below the rank, none twice (#104) ─

template <size_t RANK, size_t... ra> concept broadcaster_exists = requires { typename Broadcaster<RANK,ra...>; };

static_assert( broadcaster_exists<2,0>);
static_assert( broadcaster_exists<3,2>);
static_assert( broadcaster_exists<3,0,2>);
static_assert( broadcaster_exists<3,2,0>);    // any order
static_assert(!broadcaster_exists<3>);        // no axis
static_assert(!broadcaster_exists<3,0,1,2>);  // all of them: nothing left to broadcast over
static_assert(!broadcaster_exists<3,3>);      // an axis that the system doesn’t have
static_assert(!broadcaster_exists<3,1,1>);    // an axis twice
static_assert(!broadcaster_exists<4,0,2,0>);

// slicing refuses the same
template <auto axes, size_t RANK> concept sliceable = requires (StateVectorView<RANK> psi) { sliceRange<axes>(psi); };

static_assert( sliceable<retainedAxes<0,2>,3>);
static_assert(!sliceable<retainedAxes<1,1>,3>);
static_assert(!sliceable<retainedAxes<3>,3>);


// ─── A Broadcaster lifts only what has the rank of its subsystem ─────────────────────────────────────────────────────

template <typename B, typename S> concept lifts = requires (B b, S s) { b(std::move(s)); };

static_assert( lifts<Broadcaster<3,2>,ModeH>);
static_assert(!lifts<Broadcaster<3,2>,CouplingH>);
static_assert( lifts<Broadcaster<3,0,2>,CouplingH>);
static_assert(!lifts<Broadcaster<3,0,2>,ModeH>);

static_assert( lifts<Broadcaster<3,1>,Liouvillian<1>>);
static_assert(!lifts<Broadcaster<3,1>,Liouvillian<2>>);
static_assert( lifts<Broadcaster<3,1>,Lindblad<1>>);
static_assert(!lifts<Broadcaster<3,0,1>,Lindblad<1>>);

static_assert( lifts<Broadcaster<2,1>,ModeEV>);
static_assert(!lifts<Broadcaster<3,0,1>,ModeEV>);


// ─── An exact propagator has the rank of the system, and so has every propagator of a composite ──────────────────────

using NoPropagator=decltype(exact_propagator_ns::noOp);
using LiftedPropagator=decltype(std::declval<Broadcaster<2,1>>()(UnaryDiagonalPropagator{}));

static_assert( exact_propagator<UnaryDiagonalPropagator,1>);
static_assert(!exact_propagator<UnaryDiagonalPropagator,2>);
static_assert( exact_propagator<NoPropagator,1> && exact_propagator<NoPropagator,3>);
static_assert( exact_propagator<LiftedPropagator,2>);
static_assert(!exact_propagator<LiftedPropagator,1>);
static_assert( exact_propagator<hana::tuple<LiftedPropagator,LiftedPropagator>,2>);
static_assert(!exact_propagator<hana::tuple<LiftedPropagator,UnaryDiagonalPropagator>,2>);

// a Hamiltonian is not a propagator, and the other way round: the Broadcaster tells them apart
static_assert(!exact_propagator<ModeH,1> && !exact_propagator<InteractionPictureTerm<1>,1> && !exact_propagator<qbit::Hamiltonian,1>);
static_assert(!hamiltonian<UnaryDiagonalPropagator,1> && !expectation_values<UnaryDiagonalPropagator,1>);

static_assert( lifts<Broadcaster<3,2>,UnaryDiagonalPropagator>);
static_assert(!lifts<Broadcaster<3,0,2>,UnaryDiagonalPropagator>);


// ─── A trajectory exists only for a Hamiltonian, expectation values and a propagator of its rank ─────────────────────

template <size_t RANK, typename HA, typename EV, typename EX=NoPropagator>
concept trajectory_exists = requires { typename QuantumJumpMonteCarlo<qjmc::Algorithm::integrating,RANK,HA,EV,EX,ODE_EngineBoost<StorageType>,pcg64>; };

static_assert( trajectory_exists<1,ModeH,ModeEV>);
static_assert(!trajectory_exists<2,ModeH,ModeEV>);
static_assert(!trajectory_exists<2,CouplingH,ModeEV>);
static_assert(!trajectory_exists<1,CouplingH,ModeEV>);
static_assert( trajectory_exists<2,hana::tuple<CouplingH,CouplingH>,hana::tuple<>>);
static_assert( trajectory_exists<1,ModeH,ModeEV,UnaryDiagonalPropagator>);
static_assert(!trajectory_exists<2,hana::tuple<CouplingH,CouplingH>,hana::tuple<>,UnaryDiagonalPropagator>);
static_assert( trajectory_exists<2,hana::tuple<CouplingH,CouplingH>,hana::tuple<>,hana::tuple<LiftedPropagator,LiftedPropagator>>);

// ─── run() takes one observer, or none (then the parameters decide on autostop) ───────────────────────────────────────

using TrajectoryPars=trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating,pcg64>>;

template <typename... OBSERVER>
concept runs_with = requires (ModeH& ha, const Liouvillian<1>& li, ModeEV& ev, UnaryDiagonalPropagator& ex, const json::object& descr, StateVector<1> psi, TrajectoryPars& p, OBSERVER... observer) {
  quantumtrajectory::run<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,descr,std::move(psi),p,observer...); };

using Observer=decltype(trajectory::observerNoOp);

static_assert( runs_with<>);
static_assert( runs_with<Observer>);
static_assert(!runs_with<Observer,Observer>);

} // anonymous
