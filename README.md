# C++QED v3

[![CI](https://github.com/WignerQuantumOptics/cppqed/actions/workflows/ci.yml/badge.svg)](https://github.com/WignerQuantumOptics/cppqed/actions/workflows/ci.yml)
[![Documentation](https://img.shields.io/badge/docs-github.io-blue)](https://wignerquantumoptics.github.io/cppqed/)
[![License](https://img.shields.io/badge/license-BSL--1.0-green)](LICENSE.txt)

**A C++23 framework for high-performance simulation of open quantum dynamics**

C++QED is a framework for simulating open quantum systems — quantum-jump Monte Carlo (QJMC) trajectories and the Lindblad master equation — targeting production-scale runs on HPC/HTC clusters. It is the successor to C++QED v2, rewritten in a modern C++20 functional style while preserving the core performance principle: **compile-time resolution of the full tensor-product structure of the Hilbert space**.

📖 **[Developer Guide](https://wignerquantumoptics.github.io/cppqed/)** — narrative documentation, design rationale, and a file reference.

---

## Who is this for?

C++QED occupies a different niche from QuTiP or QuantumOptics.jl:

| | QuTiP / QuantumOptics.jl | C++QED v3 |
|---|---|---|
| **Interface** | Interactive notebook / REPL | Compiled executable |
| **Workflow** | Prototype → explore → iterate | Define system → compile → deploy |
| **Execution** | Single workstation | Command-line, batch jobs, HPC/HTC clusters |
| **Parameter sweep** | Python/Julia loop | Cluster job array |
| **State** | In-memory, session-based | Checkpointed, resumable, serialized |
| **Output** | Inline plots | Structured, streamable data files |

If you are exploring a new system interactively, use QuTiP. If you are running thousands of trajectories in a parameter study on a cluster, C++QED is the right tool.

---

## Key features

- **Compile-time tensor product structure.** The `RANK` (number of subsystems) and the axes retained in any partial operation are non-type template parameters, resolved entirely at compile time. You pay the compilation cost once; every trajectory runs at full speed.
- **C++20 concepts and Boost.Hana sequences** replace the v2 template metaprogramming maze. Composite system Hamiltonians are heterogeneous Hana tuples; composition is recursive and zero-overhead.
- **Multi-diagonal sparse operators.** The generators of quantum-optical dynamics (ladder, number, Kerr, two-photon drive, Jaynes–Cummings coupling) are multi-diagonal in the Fock basis; the unitaries they generate (displacement, squeezing) are not. `MultiDiagonal` is closed under composition, direct product, and Hermitian conjugation, with exact offset arithmetic.
- **Unified trajectory driver.** A single `run()` function handles checkpointing, the continuation of a finished run, adaptive output density, and structured JSON logging. A killed job that is resubmitted goes on from its last saved state (`--sdf`); without one it stops with an error instead of starting over. (Not there yet: autostopping at steady state is broken.)
- **QJMC ensemble parallelism.** The natural HTC model: submit N independent single-trajectory jobs; average in post-processing. `pcg64` provides provably independent parallel streams. For a system whose density operator fits in memory, `--nTraj N` runs the ensemble in one process and streams its average; the streams of random numbers are numbered so that both ways give the same trajectories.
- **Interaction picture with a continuous reset.** The free evolution of each subsystem, its detuning and its decay, is propagated exactly, and the ODE integrates only the terms that move quanta, with coefficients updated diagonal by diagonal. After every step the state is back in the Schrödinger picture, so the factors of a decaying propagator never accumulate. An explicit integrator's step is then no longer bound by the fastest free frequency of the truncated space, which grows with the cutoff. At equal accuracy, a driven mode takes the same number of right-hand-side evaluations at a cutoff of 32 as at 1024, where the Schrödinger picture takes 35 times more and 35 times as long, and a mode that only decays takes hundreds of times fewer ([measurements](benchmarks/picture/README.md)). It is an option for each subsystem (`--picture`), because a small, strongly driven system can be faster in the Schrödinger picture, by up to 2.7 times in the same measurements.
- **Master equation.** Lindblad master equation on full density operators, using the same `H/i` convention and non-Hermitian picture as QJMC — state-vector operations are broadcast directly over density operator indices, so a system written for trajectories runs under the master equation unchanged (`examples/jc_master.cc`), in the interaction picture as well. It is tested against an independent integration with dense matrices, against closed formulas, and against ensembles of trajectories.

---

## Library structure

The `MultiDiagonal` sparse operator library lives in its own repository: **[cppqed-multidiagonal](https://github.com/WignerQuantumOptics/cppqed-multidiagonal)**. It is a standalone, physics-agnostic C++ library for multi-diagonal sparse operators over tensor-product Hilbert spaces, together with the strided arrays they act on. C++QED fetches it at a pinned commit, or uses an installed copy (see [Building](#building)).

```
cppqed-multidiagonal/           Standalone header-only library (separate repo), included as <multidiagonal/…>
  MultiArray.h                    Strided N-dimensional array and its views
  MultiDiagonal.h                 Operators closed under composition, direct product, Hermitian conjugation

CPPQEDutils/                    Generic scaffolding
  SliceIterator.h                 Compile-time axis slicing
  ODE.h                           Adaptive ODE engine (Boost.Odeint / RKCK54)
  Trajectory.h                    run() driver: streaming, checkpointing
  StochasticTrajectory.h          Ensemble: trajectories averaged in one process
  Pars.h                          Command-line / JSON parameter machinery

CPPQEDcore/
  quantumdata/                  StateVector, DensityOperator, LazyDensityOperator (lazy pure/mixed state)
  quantumoperator/              SparseMatrix (MultiDiagonal comes from the library)
  quantumtrajectory/            QJMC, the master equation, the Schrödinger equation
  quantumdynamics/              Hamiltonian, Liouvillian, ExactPropagator, ExpectationValues,
                                Composite.h (Broadcaster: lifts subsystems to full tensor-product rank)

CPPQEDelements/
  subsystems/Mode.{h,cc}        Harmonic oscillator (Kerr, drive, decay)
  subsystems/Qbit.{h,cc}        Two-level system
  subsystems/MultiLevel.{h,cc}  N levels with drives and decays between pairs of them (an atom or ion of any level scheme)
  subsystems/Spin.{h,cc}        Spin operators
  subsystems/Particle.{h,cc}    Motional degree of freedom in momentum space, with exact kinetic propagation
  interactions/JaynesCummings.h Cavity–atom coupling, of two levels or of a list of pairs of levels
  interactions/ParticleCavity.{h,cc}  A moving particle and the modes of a cavity

examples/
  jc_qjmc.cc                    Jaynes-Cummings QJMC example executable
  jc_master.cc                  The same under the master equation
  mode_qjmc.cc                  A single mode
  lambda_qjmc.cc                A three-level atom in a cavity
  particle_cavity_qjmc.cc       A particle moving along the axis of a cavity
  ca40_cavity_qjmc.cc           A ⁴⁰Ca⁺ ion in a trap and a cavity: eight levels, phonons, and a cavity mode

tests/                          Unit tests and physics tests (Catch2), regression tests of jc_qjmc
```

---

## Examples

### Jaynes-Cummings QJMC

The canonical composite system: a two-level atom coupled to a driven, lossy cavity mode. This is the verified working example as of 2026-04 (source: [`examples/jc_qjmc.cc`](examples/jc_qjmc.cc)).

```cpp
#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "Qbit.h"
#include "QuantumJumpMonteCarlo.h"
#include "Pars.h"
#include "pcg_random.hpp"

using namespace cppqedutils; using namespace quantumdata;
using namespace quantumtrajectory; using namespace quantumdynamics;

int main(int argc, const char* argv[])
{
  auto op = optionParser();
  trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating, pcg64>> pt{op};
  qbit::Pars pq{op, "q"};
  mode::Pars pm{op, "m"};
  double g;
  add(op, parameters::_("g", "Jaynes-Cummings coupling", 1., g));
  parse(op, argc, argv);

  StateVector<2> psi{ qbit::init(pq) % mode::init(pm) };

  Broadcaster<2,0> bQ{psi.extents};
  Broadcaster<2,1> bM{psi.extents};
  // each Hamiltonian comes with the exact propagator in whose picture it is
  auto [cutoffQ, haQ, liQ, evQ, exQ, descrQ] = qbit::make(pq);
  auto [cutoffM, haM, liM, evM, exM, descrM] = mode::make(pm);

  auto ha = hana::make_tuple(bQ(haQ), bM(haM),
                              jaynescummings::hamiltonian<0,1>(pm.cutoff, g, exQ, exM));
  auto li = bQ(liQ);
  for (auto& l : bM(liM)) li.push_back(std::move(l));

  quantumtrajectory::run<qjmc::Algorithm::integrating, ODE_EngineBoost>(
    ha, li, hana::make_tuple(bQ(evQ), bM(evM)), hana::make_tuple(bQ(exQ), bM(exM)),
    json::object{{"system","Jaynes-Cummings"},{"qubit",descrQ},{"mode",descrM},{"g",g}},
    std::move(psi), pt);
}
```

Run it from bash as:

```bash
./jc_qjmc --T 500 --Dt 1 --o results/probe.out --gamma_mq 0.1 --kappam 0.1 --cutoffm 30 --g 5.0 --etam 10.
```

`--Dt` streams at intervals of simulated time. Without it, the output comes after every tenth ODE step (`--dc`, denser where the dynamics is fast). The qubit's decay rate is `--gamma_mq`; `--help` lists all options, and an option it doesn't list stops the run.

By default the run is in the interaction picture: the detunings and the decay of the two subsystems are propagated exactly, and the ODE integrates what is left, the drive and the coupling. `--pictureq` and `--picturem` choose for each subsystem between `IP`, `UIP` (only the detuning is propagated exactly) and `Sch` (the Schrödinger picture: the ODE integrates everything). The results are the same; the cost is not, see [Key features](#key-features). In dc mode the picture shows in how dense the output is, since that follows the steps of the ODE.

The same system under the master equation is `examples/jc_master.cc`. It differs in three lines: the parameters are `trajectory::Pars<master::Pars>`, the state is `DensityOperator<2>{psi}`, and the call is `quantumtrajectory::run<ODE_EngineBoost>(…)`. Its default picture is `UIP`, which suits the master equation better. The density operator has the square of the state vector's size, so this is for small cutoffs:

```bash
./jc_master --T 20 --Dt 0.1 --o results/master.out --gamma_mq 0.1 --kappam 0.1 --cutoffm 20 --g 5.0 --etam 1.
```


### Photon blockade breakdown (driven-dissipative Jaynes-Cummings model)

![Example trajectories for the photon-blockade breakdown](exampleTrajectories.png)

The photon-blockade breakdown is a dissipative quantum phase transition of the strongly driven, strongly coupled Jaynes-Cummings model: as the drive amplitude increases, the cavity-atom system switches from a quantum (blockaded, low-photon-number) to a classical (unblocked, high-photon-number) regime. Finite-size scaling of this transition and its experimental observation have been studied with C++QED v2 simulations; the driven-dissipative Jaynes-Cummings model in v3 targets the same physics.

**Related publications:**
- Vukics et al., *Finite-size scaling of the photon-blockade breakdown dissipative quantum phase transition*, **Quantum** 3, 150 (2019). [DOI: 10.22331/q-2019-06-03-150](https://doi.org/10.22331/q-2019-06-03-150)
- Fink et al., *Observation of the Photon-Blockade Breakdown Phase Transition*, **Phys. Rev. X** 7, 011012 (2017). [DOI: 10.1103/PhysRevX.7.011012](https://doi.org/10.1103/PhysRevX.7.011012)
- Sett et al., *Emergent Macroscopic Bistability Induced by a Single Superconducting Qubit*, **PRX Quantum** 5, 010327 (2024). [DOI: 10.1103/PRXQuantum.5.010327](https://doi.org/10.1103/PRXQuantum.5.010327)

---

## Building

**Requirements:** C++23 compiler (GCC ≥ 13 or Clang ≥ 18), CMake ≥ 3.24, Boost ≥ 1.83 (JSON, Serialization; plus the header-only Iostreams, Odeint and Hana), Eigen ≥ 3.4. CMake fetches [cppqed-multidiagonal](https://github.com/WignerQuantumOptics/cppqed-multidiagonal), popl, pcg-cpp, and Xoshiro-cpp at pinned commits (FetchContent) during configuration.

```bash
git clone https://github.com/WignerQuantumOptics/cppqed.git
cd cppqed
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j$(nproc)
ctest --test-dir build
```

Without network access (e.g. on cluster compute nodes), configure once where the network is available, copy the fetched sources from `build/_deps/*-src`, and point CMake at them: `-DFETCHCONTENT_FULLY_DISCONNECTED=ON -DFETCHCONTENT_SOURCE_DIR_CPPQED-MULTIDIAGONAL=… -DFETCHCONTENT_SOURCE_DIR_POPL=… -DFETCHCONTENT_SOURCE_DIR_PCG-CPP=… -DFETCHCONTENT_SOURCE_DIR_XOSHIRO-CPP=…`, plus `-DFETCHCONTENT_SOURCE_DIR_CATCH2=…` for the tests (or `-DBUILD_TESTING=OFF`). An installed cppqed-multidiagonal 0.6.x is used instead of the fetched one when CMake finds it (while the library is at 0.x, only the same minor version is accepted).

**Instruction set.** On x86-64 the framework is built for `x86-64-v3` (AVX2 and FMA: Intel since 2013, AMD since about 2015) by default. That makes its vectorized kernels 1.4–1.7× faster than the x86-64 baseline (measured on one machine). Executables check the processor at startup and stop with a message where it doesn't support the level. For older processors use `-DCPPQED_ARCH=x86-64-v2`, or `-DCPPQED_ARCH=` for the compiler's default. `-DCPPQED_ARCH=native` tunes for the build host, so use it only where the compute nodes are the same.

**Subnormal numbers.** Executables flush subnormal numbers, those below 2.2e-308 in magnitude, to zero from their start, and a run says so in its intro. Amplitudes that decay towards zero pass through that range, where arithmetic is several times slower, by a factor that depends on the processor: an evaluation of the right-hand side was measured up to 20× slower on an Intel processor and 1.9× on an AMD one ([measurements](benchmarks/picture/README.md)). So without flushing, the same run takes several times longer on one node than on another. Results change only where an amplitude is below 2.2e-308. An executable that needs the gradual underflow of IEEE 754 calls `cppqedutils::flushSubnormals(false)` at the start of its `main`. This is implemented for x86-64 and AArch64 (not yet run on the latter).

**Memory allocator.** On systems with transparent huge pages set to `always` (`/sys/kernel/mm/transparent_hugepage/enabled`, the default on RHEL-family systems), glibc's allocator places equal-sized arrays allocated back to back almost exactly a multiple of 1 MiB apart when their size is a multiple of 1 MiB. That slows a run down by about 20%, and the kernels by up to 3×. jemalloc avoids this by starting large allocations at varying offsets within a page. CMake links an installed jemalloc into the executables when pkg-config finds it (`-DCPPQED_JEMALLOC=AUTO`, the default; `ON` requires it, `OFF` skips it). Without it, run with `LD_PRELOAD=/path/to/libjemalloc.so.2`, or keep the run off huge pages.

On Windows, [WSL2](https://learn.microsoft.com/en-us/windows/wsl/) with Ubuntu 24.04 is the recommended environment.

---

## Papers

### C++QED v2 (predecessor)

The physics and algorithmic foundations of the framework are described in the v2 papers. v3 preserves the core methods while modernizing the implementation:

- A. Vukics, H. Ritsch, *C++QED: an object-oriented framework for wave-function simulations of cavity QED systems*, **Eur. Phys. J. D** 44, 585 (2007). [DOI: 10.1140/epjd/e2007-00210-x](https://doi.org/10.1140/epjd/e2007-00210-x)
- A. Vukics, *C++QEDv2: The multi-array concept and compile-time algorithms in the definition of composite quantum systems*, **Comput. Phys. Commun.** 183, 1381 (2012). [DOI: 10.1016/j.cpc.2012.01.004](https://doi.org/10.1016/j.cpc.2012.01.004)
- R. Sandner, A. Vukics, *C++QEDv2 Milestone 10: A C++/Python application-programming framework for simulating open quantum dynamics*, **Comput. Phys. Commun.** 185, 2380–2382 (2014). [ScienceDirect](https://www.sciencedirect.com/science/article/pii/S0010465514001349)
- M. Kornyik, A. Vukics, *The Monte Carlo wave-function method: A robust adaptive algorithm and a study in convergence*, **Comput. Phys. Commun.** 238, 88–101 (2019). [DOI: 10.1016/j.cpc.2018.12.015](https://doi.org/10.1016/j.cpc.2018.12.015)

- [An introductory talk](https://youtu.be/yunR73LNJ1M) given at GPU Day 2019

### C++QED v3 (in preparation)

Two papers are in preparation for *SciPost Physics Codebases*:

- **Paper 1 — [cppqed-multidiagonal](https://github.com/WignerQuantumOptics/cppqed-multidiagonal)**: a standalone C++ library for multi-diagonal sparse operators over tensor-product Hilbert spaces; algebraically closed under composition, direct product, and Hermitian conjugation.
- **Paper 2 — C++QED v3**: the full framework; C++20 concepts + Boost.Hana replacing v2 TMP, with continuous interaction-picture reset, parallel-safe PRNG, and HPC/HTC production workflow.

---

## Status

C++QED v3 is under active development. The Jaynes-Cummings example runs as a quantum-jump trajectory (`jc_qjmc`) and under the master equation (`jc_master`). CI checks the trajectory against a stored reference, and both against analytic results and against each other. Both run in the interaction picture or in the Schrödinger picture, with the same results. A multilevel atom, whose driven, decaying and cavity-coupled transitions are given on the command line, runs with a cavity (`lambda_qjmc`), and is checked against Raman transitions, the dark state and the master equation; `ca40_cavity_qjmc` is a ⁴⁰Ca⁺ ion with the phonons of its motion in a trap and a cavity mode. A particle moving along a cavity runs as well (`particle_cavity_qjmc`): the motional degree of freedom in momentum space, whose kinetic energy the exact propagator takes, checked against free propagation, oscillation in a lattice, and the limits of a heavy atom and of a fixed photon number. An ensemble of trajectories runs in one process with `--nTraj`, checked against its trajectories run one by one and against the master equation, and a run stops by itself in its steady state with `--autoStopRepetition`. v2's stepwise QJMC algorithm is not ported. Open items are tracked in the [issue tracker](https://github.com/WignerQuantumOptics/cppqed/issues) and described in the [Developer Guide](https://wignerquantumoptics.github.io/cppqed/) (§7).

---

## License

Distributed under the [Boost Software License, Version 1.0](LICENSE.txt).

## Authors

András Vukics — Wigner Research Centre for Physics, Budapest
