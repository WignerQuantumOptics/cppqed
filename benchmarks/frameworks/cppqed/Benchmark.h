// Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
/// \file
/// What the executables of the framework benchmarks share (#80): one system under each kind of evolution, the time
/// that the evolution took, and the system written out as matrices, for the other frameworks to be compared with.
/**
 * An executable of the benchmark is an executable like those of `examples/`: parameters, subsystems, composition.
 * Where an example ends in `quantumtrajectory::run`, these end in `benchmark::evolve`, which does one of four things
 * with what the system is made of (`--evol`):
 * - `qjmc`: a quantum-jump trajectory;
 * - `master`: the master equation from the same pure state;
 * - `nojump`: the Schrödinger equation with the non-Hermitian Hamiltonian, which is what a trajectory integrates
 *   between two jumps. The norm decays, and the streamed values are not divided by it: the first of them is the
 *   squared norm (`normEV`), for whoever reads the output to divide by;
 * - with `--dumpOperators FILE` nothing is evolved: the non-Hermitian Hamiltonian, the jump operators and the initial
 *   state are written to FILE as matrices, element by element (the system has to be in the Schrödinger picture).
 *
 * The time of the evolution is measured here, around the construction of the trajectory and its run, and written
 * after the output as a line `# BENCHMARK: {…}`. The other frameworks are timed the same way: around the call of
 * the solver, without the start of the process and without the construction of the operators.
 *
 * One thing is not the same by itself. A solution of another framework is timed in a process that has been busy for
 * seconds; a run of an executable is a process of its own, and may start on a core that has been idle. Such a core
 * can be at a low clock frequency, which is raised only after some milliseconds of load (on the cloud machine, a
 * virtual one, the first ten milliseconds or so ran at 60% of the speed). So with `--spin SECONDS` the core is kept
 * busy for that long before the clock is started (`warmUpCore`), and the line says how much faster the end of that
 * was than its beginning.
 */
#pragma once

#include "Master.h"
#include "QuantumJumpMonteCarlo.h"
#include "Schrödinger.h"

#include "Pars.h"
#include "pcg_random.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>


namespace benchmark {

using namespace cppqedutils; using namespace quantumdata; using namespace quantumdynamics; using namespace quantumtrajectory;


/// The parameters of a quantum-jump trajectory hold those of the other two kinds of evolution: the ODE engine and the run
using TrajectoryPars = trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating,pcg64>>;


struct Pars
{
  std::string evol, dumpOperators, dumpState, initState;
  double spin;

  /// The option parser keeps the addresses of the members (#50)
  Pars(const Pars&) = delete; Pars& operator=(const Pars&) = delete;

  Pars(popl::OptionParser& op)
  {
    using ::parameters::_;
    add(op,"Benchmark",
      _("evol","what is integrated: qjmc (a quantum-jump trajectory), master (the master equation) or nojump (the Schrödinger equation with the non-Hermitian Hamiltonian)","qjmc",evol),
      _("dumpOperators","instead of a run: write the non-Hermitian Hamiltonian, the jump operators and the initial state to this file as matrices","",dumpOperators),
      _("dumpState","qjmc and nojump: write the state at the end of the run to this file, normalized (raw: real and imaginary part of each amplitude as doubles, axis 0 fastest)","",dumpState),
      _("initState","read the initial state from this file (raw, as --dumpState writes it) instead of the one that the parameters describe","",initState),
      _("spin","seconds for which the core is kept busy before the evolution is timed, so that a core that was idle is at its full clock frequency by then (0: not at all)",0.,spin));
  }

};


/// The trace of ρ: 1 for a trajectory and for the master equation, the squared norm of the state for `nojump`
/**
 * A value of one subsystem, like all the streamed values: the partial trace over the other subsystems leaves the
 * reduced density operator of this one, whose trace is that of the whole.
 */
inline constexpr auto normEV = [] (lazy_density_operator<1> auto rho)
{
  double res=0;
  for (size_t n=0; n<rho.extents[0]; ++n) res+=_(rho,n);
  return hana::make_tuple(slv<"norm">(res));
};


/// ⟨k⟩, ⟨k²⟩ and ⟨e^{2iKx}⟩ of a particle on a momentum grid of spacing 1
/**
 * Particle’s own expectation values have the moments of the position, which take a double sum over the grid at each
 * output. These three are single sums, and are what every framework of the comparison calculates. e^{2iKx} raises the
 * momentum by 2, so its expectation value is Σ_j ρ_{j,j+2}; for a mode function cos Kx, ⟨cos²Kx⟩ is ½ + ½ of its real part.
 */
inline constexpr auto particleEV = [] (lazy_density_operator<1> auto rho)
{
  const size_t dim=rho.extents[0];
  double k=0, kk=0; dcomp e2=0;
  for (size_t j=0; j<dim; ++j) {
    const double kj=double(j)-double(dim)/2, p=_(rho,j);
    k+=kj*p; kk+=kj*kj*p;
    if (j+2<dim) e2+=_(rho,j,j+2);
  }
  return hana::make_tuple(slv<"momentum">(k),slv<"momentum square">(kk),slv<"exp(2iKx)">(e2));
};


/// The amplitudes of a state, normalized, as they are in memory, the index of axis 0 the fast one: real and imaginary part of each, as doubles
/**
 * Along a trajectory the norm of the state decays between jumps. A state on its own is an initial condition for
 * whoever reads the file, so it is written with the norm 1.
 */
template <size_t RANK>
void writeState(const std::string& fileName, const StateVector<RANK>& psi)
{
  std::vector<dcomp> data(psi.dataStorage().begin(),psi.dataStorage().end());
  const double normOfState=norm(psi);
  for (dcomp& v : data) v/=normOfState;
  std::ofstream os{fileName,std::ios::binary};
  os.write(reinterpret_cast<const char*>(data.data()),std::streamsize(data.size()*sizeof(dcomp)));
  if (!os) throw std::runtime_error("benchmark: cannot write the state to "+fileName);
}


template <size_t RANK>
void readState(const std::string& fileName, StateVector<RANK>& psi)
{
  auto& data{psi.dataStorage()};
  const auto expected=data.size()*sizeof(dcomp);
  std::error_code ec;
  if (const auto found=std::filesystem::file_size(fileName,ec); ec || found!=expected)
    throw std::runtime_error("benchmark: "+fileName+" is not a state of this system ("+std::to_string(expected)+" bytes expected"
                             +(ec ? ", and the file cannot be read)" : ", "+std::to_string(found)+" found)"));
  std::ifstream is{fileName,std::ios::binary};
  is.read(reinterpret_cast<char*>(data.data()),std::streamsize(expected));
  if (!is) throw std::runtime_error("benchmark: cannot read the state from "+fileName);
}


/// The system as matrices: K = −iH − ½ΣJ†J, which the Hamiltonian adds to dψ/dt, each jump operator J, and the normalized initial state
/**
 * Each matrix comes column by column from the images of the basis states, so it is what the framework applies,
 * whatever it is composed of. The index of axis 0 is the fast one, in the rows, the columns and the state.
 *
 * `ha` has to be in the Schrödinger picture (τ = 0 is given, where the pictures coincide, but what the propagator
 * took is not in `ha`).
 *
 * The file is text: a first line that names the format, `dims RANK d0 d1 …`, then `K NNZ`, a `J NNZ label` for each
 * jump and `psi DIM`, each followed by its lines `row column real imaginary` (for the state: `real imaginary`), and `end`.
 */
template <size_t RANK>
void dumpOperators(const std::string& fileName, const auto& ha, const Liouvillian<RANK>& li, const StateVector<RANK>& psi)
{
  std::ofstream os{fileName};
  if (!os) throw std::runtime_error("benchmark: cannot write to "+fileName);
  os<<std::setprecision(17);

  const auto extents{psi.extents};
  const size_t dim=psi.dataStorage().size();

  os<<"cppqed-frameworks-benchmark operators 1\ndims "<<RANK;
  for (size_t e : extents) os<<' '<<e;
  os<<'\n';

  // A matrix from the images of the basis states. The head of a section has the number of its elements, which is
  // known only after them, so they go through a buffer
  const auto section = [&] (const std::string& name, const std::string& label, const auto& image) {
    std::ostringstream buffer; buffer<<std::setprecision(17);
    size_t count=0;
    for (size_t j=0; j<dim; ++j) {
      StateVector<RANK> basisState{extents,zeroInit};
      basisState.dataStorage()[j]=1.;
      const StateVector<RANK> column{image(std::move(basisState))};
      for (size_t i=0; i<dim; ++i) if (const dcomp v=column.dataStorage()[i]; v!=0.) {
        buffer<<i<<' '<<j<<' '<<v.real()<<' '<<v.imag()<<'\n';
        ++count;
      }
    }
    os<<name<<' '<<count<<(label.empty() ? "" : " ")<<label<<'\n'<<buffer.str();
  };

  section("K","",[&] (StateVector<RANK> in) {
    StateVector<RANK> out{extents,zeroInit};
    applyHamiltonian<RANK>(ha,0.,in,out.mutableView(),0.);
    return out;
  });

  for (const Lindblad<RANK>& l : li)
    section("J",l.label,[&] (StateVector<RANK> in) {applyJump<RANK>(l.jump,0.,in.mutableView()); return in;});

  const double normOfState=norm(psi);
  os<<"psi "<<dim<<'\n';
  for (const dcomp v : psi.dataStorage()) os<<v.real()/normOfState<<' '<<v.imag()/normOfState<<'\n';
  os<<"end\n";

  if (!os) throw std::runtime_error("benchmark: writing to "+fileName+" failed");
}


/// The operators are written out in the Schrödinger picture: with a part of the Hamiltonian in an exact propagator, `ha` is not the whole of it
inline void requireSchrödingerPicture(const Pars& pb, std::initializer_list<std::string> pictures)
{
  if (pb.dumpOperators.empty()) return;
  for (const std::string& p : pictures)
    if (p!="Sch") throw std::invalid_argument("--dumpOperators needs every subsystem in the Schrödinger picture (--picture… Sch): one is in "+p);
}


/// Keeps the core busy for `seconds`, and returns how much faster the last tenth of that time was than the first
/**
 * The work is reading the clock, counted in the first and in the last tenth of the time. On a core that was at its
 * full clock frequency all along the ratio is 1; where the frequency was raised underway, it is the ratio of the two.
 */
inline double warmUpCore(double seconds)
{
  using clock=std::chrono::steady_clock;
  if (!(seconds>0.)) return 1.;
  const auto start=clock::now();
  const double window=seconds/10.;
  size_t first=0, last=0;
  for (double t=0.; t<seconds; t=std::chrono::duration<double>(clock::now()-start).count()) {
    if (t<window) ++first;
    else if (t>=seconds-window) ++last;
  }
  return first ? double(last)/double(first) : 1.;
}


/// One of the evolutions of the system that `ha`, `li`, `ev` and `ex` make, from `psi`, or its operators written out
/**
 * `ex` is the exact propagator in whose picture `ha` is. The time is that of constructing the trajectory and running
 * it, in seconds: what the solver call of another framework takes.
 */
template <size_t RANK>
void evolve(const Pars& pb, const auto& ha, const Liouvillian<RANK>& li, const auto& ev, const auto& ex, const json::object& descr,
            StateVector<RANK> psi, const TrajectoryPars& pt)
{
  if (!pb.initState.empty()) readState(pb.initState,psi);

  if (!pb.dumpOperators.empty()) {
    dumpOperators<RANK>(pb.dumpOperators,ha,li,psi);
    return;
  }

  const double spedUp=warmUpCore(pb.spin);

  const auto start=std::chrono::steady_clock::now();

  if (pb.evol=="qjmc") {
    auto traj{qjmc::make<qjmc::Algorithm::integrating,ODE_EngineBoost>(ha,li,ev,ex,descr,std::move(psi),pt)};
    run(traj,pt,trajectory::observerNoOp);
    if (!pb.dumpState.empty()) writeState(pb.dumpState,traj.psi);
  }
  else if (pb.evol=="master") {
    auto traj{master::make<ODE_EngineBoost>(ha,li,ev,ex,descr,DensityOperator<RANK>{psi},pt)};
    run(traj,pt,trajectory::observerNoOp);
  }
  else if (pb.evol=="nojump") {
    auto traj{schrödinger::make<ODE_EngineBoost>(ha,ev,ex,descr,std::move(psi),pt)};
    run(traj,pt,trajectory::observerNoOp);
    if (!pb.dumpState.empty()) writeState(pb.dumpState,traj.psi);
  }
  else throw std::invalid_argument("--evol "+pb.evol+": the choices are qjmc, master and nojump");

  const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  std::cout<<"# BENCHMARK: "<<json::object{{"evol",pb.evol},{"seconds",seconds},{"spin",pb.spin},{"spedUp",spedUp}}<<std::endl;
}

} // benchmark
