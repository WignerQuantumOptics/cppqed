---
layout: default
title: Developer Guide
nav_order: 1
---

# C++QED v3 — Developer Onboarding Guide

*April 2026; last revised November 2026*

---

## 1. Project Overview

C++QED is a framework for simulating open quantum dynamics, originally developed by András Vukics. Version 3 (v3) is a rewrite of v2, transitioning from a heavily templated object-oriented style to a modern C++20-aided functional style, while preserving the core performance advantage: compile-time resolution of quantum system structure.

The framework is organized into three main libraries:

- **CPPQEDutils** — generic scaffolding (slicing, ODE engine, trajectory driver, stochastic ensemble); the arrays themselves come from the standalone library [cppqed-multidiagonal](https://github.com/WignerQuantumOptics/cppqed-multidiagonal)
- **CPPQEDcore** — quantum-specific layers (`quantumdata`, `quantumoperator`, `quantumtrajectory`, `quantumdynamics`)
- **CPPQEDelements** — concrete physical systems (SubSystems) and interactions

### 1.1 Design Intent: Production, Not Prototyping

C++QED is explicitly **not** designed for interactive prototyping (Jupyter notebooks, REPL sessions). It occupies a different niche from QuTiP or QuantumOptics.jl: **production-scale simulations** run as compiled executables, submitted as batch jobs on HPC/HTC infrastructure, often as large parameter studies with thousands of independent runs.

|  | QuTiP / QuantumOptics.jl | C++QED v3 |
|---|---|---|
| **Interface** | Interactive notebook / REPL | Compiled executable |
| **Workflow** | Prototype → explore → iterate | Define system → compile → deploy |
| **Execution** | Single workstation, interactive | Command-line, batch jobs, HPC/HTC clusters |
| **Parallelism** | Typically manual | QJMC ensemble trivially parallelizable as independent jobs |
| **Parameter sweep** | Python/Julia loop | Cluster job array, one executable invocation per parameter point |
| **State** | In-memory, session-based | Checkpointed, resumable, serialized |
| **Output** | Inline plots | Structured data files, streamable |

This intent is expressed at every level of the design:
- The **highest-level user interface is an API for writing executables** — `Pars` structs + `run()`, not a scripting interface
- The **command-line parameter machinery** (`Pars.h`) is designed for `--option value` invocation, making job array submission trivial
- The **`run()` function** handles checkpointing, resumption, autostopping, and structured logging — all essential for long HPC jobs
- The **compile-time tensor product structure** means you pay the compilation cost once, then run efficiently many times — the right trade-off for production use
- **QJMC ensemble parallelism** in HTC: the natural model is submitting N independent single-trajectory jobs (`nTraj=0`) and averaging results in post-processing. `--nTraj N` runs an ensemble in one process instead, one trajectory after the other, and streams the expectation values in the density operator of the ensemble, which it forms at each output: for systems whose density operator fits in memory (§3.5)

C++QED targets the regime where interactive frameworks break down: Hilbert spaces with millions of dimensions, parameter studies requiring thousands of runs, and trajectories requiring days of compute time on cluster nodes.

---

## 2. Core Design Principles

### 2.1 Compile-Time Philosophy

The single most important design principle: everything known at compile time must be processed at compile time. Since one top-level executable simulates one fixed physical system, the tensor product structure — the number of subsystems and their axis assignments — is fully known at compile time. This means:

- Retained/dummy axis sets are non-type template parameters (NTTPs), not runtime values
- Slice ranks are compile-time constants
- Hamiltonian composition is a compile-time Hana sequence, not a runtime list
- ODE mode (DC vs DT, T vs NDT) is a template parameter of `run()`

This is not micro-optimization. For Hilbert spaces with millions of dimensions (a practical target), compile-time index arithmetic is what makes the problem tractable. Python/QuTiP frameworks cannot reach this regime efficiently due to runtime reshape/transpose overhead.

> **Note:** Hilbert space *dimensions* are currently runtime values (`Extents<R>`), even for systems whose dimension is structurally fixed (qubits, qutrits). A design for promoting leading dimensions to compile-time NTTPs is under consideration — see section 10.

### 2.2 Functional Style

v3 replaces class hierarchies with free functions constrained by C++20 concepts. There is no Composite base class — composition is done functionally. Operations are algorithms parameterized by `retainedAxes`, acting on plain `MultiArrayView`s.

### 2.3 Value vs Reference Semantics

`MultiArrayView` is a non-owning view (like `std::span`), passed by value. `MultiArray` owns its data and is move-only. `LazyDensityOperator` is a view as well, and is passed by value. The `passByValue_v` trait records the split for the array types: `true` for `MultiArrayView`, `false` for `MultiArray`, `StateVector` and `DensityOperator` (`LDO` has no specialization).

---

## 3. CPPQEDutils — Scaffolding Layer

### 3.1 MultiArray.h (from cppqed-multidiagonal)

The fundamental data structure. It lives in the library, as `<multidiagonal/MultiArray.h>`, and is described here because everything in CPPQEDutils builds on it. A rank-R strided array where the mapping from multi-index to flat storage is:

```
position = offset + sum_{k=0}^{R-1} stride_k * index_k
```

| Type | Description |
|---|---|
| `MultiArrayView<T,R>` | Non-owning view over `std::span<T>`. Passed by value. Pointer-like const semantics. |
| `MultiArray<T,R>` | Owns data via `std::vector<T>`. Move-only. Value-like const semantics. Derived from `MultiArrayConstView<T,R>`. |

Key operations: `operator()(multi-index)`, `Placeholder`-based slicing for `RANK==2`, JSON serialization, Boost.Serialization support.

**Known issues:**
- `assignTo` naming is counterintuitive (copies source into `*this`)
- `zeroInit` uses `T(0.)` — should be `T{}` for generality
- `Placeholder` slicing only implemented for `RANK==2`, needs variadic generalization
- TODO comment identifies a cleaner `MultiArrayBase<StorageType>` design

### 3.2 SliceIterator.h

The core mechanism for acting on subsystems. Given a rank-R array and a compile-time set of retained axes (e.g. `retainedAxes<0,2>` in a rank-4 array):

- `filterIn<retainedAxes>(extents/strides)` — projects onto retained axes
- `filterOut<retainedAxes>(extents/strides)` — projects onto dummy axes
- `calculateSlicesOffsets` — precomputes all flat storage offsets for dummy index combinations (paid once at initialization), in memory order: first dummy axis fastest, so that consecutive slices are adjacent in storage (#90)
- `sliceRange<retainedAxes>(mav)` — returns a lazy range of `MultiArrayView`s of rank `|retainedAxes|`
- `SliceRangeOwning` / `SliceRangeReferencing` — owns or references the offset vector respectively
- `transpose` — special case where `|retainedAxes| == RANK`

**Note on `SliceRangeOwning`:** it stores a `std::vector<size_t>` of offsets and initializes `b_` (a `SliceIterator`) with `offsets_.begin()` in the member initializer list. This is safe as long as the class stays move-only (as it is now): a defaulted move transfers the vector's buffer, so `b_` keeps pointing at valid storage — the same reason `MultiArray` move construction is safe. Making the class copyable with a defaulted copy would leave `b_` pointing into the source's vector.

**Open items:**
- `broadcastFor` — stub, intended as the high-level functional primitive for applying a function across matching slices of multiple arrays simultaneously
- `MultiIndexRange` — attempt to make `incrementMultiIndex` a proper `std::ranges::range`; currently satisfies `std::input_iterator` but not `std::ranges::range`

> Any future extension carrying compile-time extent information through `sliceRange` must respect the transposition constraint described in section 10.4 — the static prefix of the result depends on the *order* of `retainedAxes`, not just their set.

### 3.3 ODE.h

Adaptive ODE engine wrapping Boost.Odeint. Provides the free function `step(engine, deltaT, system, time, state)` that the `ode::engine` concept requires. A trajectory builds its own two-argument `step(traj, deltaT)`, the one the `adaptive_steppable` concept asks for, on top of it.

| Type | Description |
|---|---|
| `ode::system<T,State>` | C++20 concept: callable `(stateIn, stateOut, time) -> void` |
| `ode::controlled_stepper<T,State>` | C++20 concept wrapping Boost.Odeint controlled stepper |
| `ode::Base<CES>` | CRTP-free base providing `step()`, `getDtDid()`, `logIntro()`, `logOutro()`, `stateIO()` |
| `ODE_EngineBoost<StateType>` | Concrete instantiation with RKCK54 stepper |
| `StepperDescriptor<S>` | Extensibility point: template variable specializations register stepper names |

Notable: `nextDtTryCorrectionFactor` patches a subtle numerical issue where tiny completion steps would corrupt the adaptive stepsize controller.

Three safeguards of `step()` and `ode::Base`:
- After every step the state is checked to be finite, and the integration stops with an error otherwise. Boost.Odeint's error control accepts a step with NaN in it (no comparison with NaN holds), so a run would otherwise stream NaNs to its end.
- A step in the direction opposite to the previous one tries the size of that one; if no step was done yet, it turns the initial trial step around.
- “First same as last” steppers (e.g. Dormand–Prince 5) are refused at compile time (`ode::non_fsal_stepper`): they keep the last derivative of a step for the next one, and the trajectories change the state in between (a quantum jump, renormalization, the return from the interaction picture).

### 3.4 Trajectory.h

Generic time-evolution driver, entirely decoupled from physics. Concept hierarchy:

```
time_keeper              has getTime()
  adaptive_time_keeper     + getDtDid()
    adaptive_steppable       + step(traj, deltaT) -> LogTree
    uniform_step             + logIntro(), logOutro(), advance(traj, deltaT), temporalDataPoint(traj)
      adaptive                 uniform_step + adaptive_steppable
```

`uniform_step` does not require `step()`: an `Ensemble` advances its trajectories but has no single step of its own, so it has no dc mode. It streams at intervals of time (by default at the default `--Dt`), and `--dc` on its command line stops the run. The free function `advance` supplies `advance()` for everything that is `adaptive_steppable`.

The `run()` function template is the primary user-facing entry point. All mode selection (`RLT`, `SFT`) is via template parameters — zero branching overhead in the hot loop.

#### 3.4.1 User-Facing Capabilities of `run()`

**Run length** — mutually exclusive; `NDt` takes precedence over `T`, and selects Dt mode:

| Parameter | Effect |
|---|---|
| `--T value` | Run until absolute simulation time T |
| `--NDt N` | Run for exactly N streaming intervals. The intervals count from the start of the trajectory, so a run resubmitted with the same arguments, finished or killed, ends at the same time; to go on, give a larger N |

**Streaming frequency** — mutually exclusive. In Dt mode the trajectory is streamed at the multiples of Dt, each calculated as k·Dt and not by adding Dt up, so that rounding errors don't collect (`0.1` added up ten times falls short of `1.0`). A run ends at `T`, or at the multiple of Dt that `T` is within rounding of; a run stopped at such a time and continued gives, bit for bit, the data lines and the final log of a run that was never stopped. The default is dc mode with `--dc 10`. Giving `--Dt` or `--NDt` selects Dt mode (an explicit `--dc 0` is no longer needed, but still works). A nonzero `--dc` given together with `--Dt` or `--NDt` is a contradiction, and stops the run:

| Parameter | Effect |
|---|---|
| `--Dt value` | Stream every Dt simulated time units |
| `--dc N` | Stream every N ODE steps — denser output when dynamics are fast, sparse when slow; adaptive output density |

**Output destination:**

| Parameter | Effect |
|---|---|
| `--o filename` | Stream to file (appending); automatic continuation detection |
| (empty) | Stream to stdout |

**State serialization / checkpointing:**

| Parameter | Effect |
|---|---|
| `--sdf N` | Save state every N streaming events |
| `--initialFileName f` | Load initial state from file `f` |
| (automatic) | If output file exists and is non-empty, `.state` file is read and run resumes — no special flag needed (§3.4.2 says what is not safe yet) |

State files are uncompressed binary archives (bzip2 compression was removed in May 2026). Each archive is self-contained with `SerializationMetadata` (typeID, trajectoryID, rank, protocolVersion) — prevents silent corruption from loading a wrong state file. `ARRAY_ONLY` mode allows loading raw array data (e.g. from NumPy) without full trajectory metadata.

**Output control** (`--streamSwitch`, four digits, default `1011`). The value is parsed as a `std::bitset` string, so bit 0 is the **rightmost** digit. From left to right, as `--help` lists them, the digits are: initial-state serialization, in-trajectory log, outro, intro. The default `1011` means initial-state serialization on, in-trajectory log off, outro on, intro on.

| Bit | Effect |
|---|---|
| 0 | Write introduction: full command line, version, whether subnormal numbers are flushed to zero (§3.6), system parameters as JSON, column key |
| 1 | Write outro: ODE step counts, failed steps, derivative calls |
| 2 | Write in-trajectory log (ODE step events) |
| 3 | Serialize initial state before first step |

**Output precision:** `--precision N` — number of significant digits.

**Autostopping** ([#60](https://github.com/WignerQuantumOptics/cppqed/issues/60)). A run stops by itself when what it streams doesn't change any more, if asked to:

| Parameter | Effect |
|---|---|
| `--autoStopRepetition N` | The run stops at the first streamed line that agrees with each of the N lines before it (0, the default: never) |
| `--autoStopEpsilonRel` | The relative tolerance of that agreement |
| `--autoStopEpsilonAbs` | The absolute tolerance, for values around zero |

Two lines agree if each of their values does: $|a-b|\le\varepsilon_\text{abs}+\varepsilon_\text{rel}\max(|a|,|b|)$, a complex value compared as a complex number, so that a part of it that is zero up to noise doesn't count on its own (`agreeTDP`). The whole window of N lines is compared, not its average: a value that oscillates passes through its average twice in a period, and a line that happens to fall there would stop the run. (v2 compared with the average.)

- The stopped run says `# Stopping criterion has been reached`, writes its outro and saves its state, as a run that reached `--T`. Resubmitted, it continues from that state, and stops again as soon as it has the lines to tell, N+1 of them.
- What "doesn't change" means depends on what is streamed and how often. Lines close in time agree without any steady state, so this is for Dt mode, with an interval over which the system would change. The tolerances of the ODE engine have to be tighter than those of the stop, or its errors keep the lines apart.
- The master equation and the average of an ensemble come to rest in their steady state (the latter up to its fluctuations, which the tolerance has to allow for). A single quantum-jump trajectory does only where it has no more jumps to make.
- An observer given to `run()` takes the place of autostop (§3.4.3).

#### 3.4.2 HPC/HTC Production Workflow

A typical production run: compile once, submit a job array where each job varies `--o jobN.out` and some physical parameters. Each job streams data to its own file and writes its state to `jobN.out.state`: when the run ends, and with `--sdf N` also at every Nth output. A run that ended normally is continued by resubmitting it with a larger `--T`. A job killed mid-run can be resubmitted as it is when it saved its state on the way (`--sdf N`): the output is usually ahead of the last saved state, so the run cuts it back to the line of that state (found by its time and timestep, hence with the same `--precision`) and computes the rest again, which gives the data lines of an uninterrupted run. With the default `--sdf 0` a killed job leaves no state, and the resubmitted run stops with an error instead of starting again from t = 0 and appending: remove the output to start over. It stops likewise when the state doesn't belong to the output. A new run starts a new `.state` file. Whenever a run stops for such a reason (also contradictory or unknown options, an initial state without norm, a state that is no longer finite), the executable prints the reason alone on the standard error and exits with code 1, without a core dump: an exception that nothing catches is turned into that by a terminate handler of the framework (`UncaughtException.cc`), so no `main` has to do it. Once autostopping is restored (§7.1), it will terminate the job cleanly at steady state without a wall-time kill. For QJMC parameter studies, each job runs with `nTraj=0` (single trajectory); post-processing averages results across jobs.

The introduction written by `streamSwitch[0]` records the full command line and all system parameters — every output file is fully self-documenting for reproducibility.

#### 3.4.3 Internal Structure Notes

- `advance(traj, deltaT)` drives the trajectory for exactly `deltaT` by repeatedly calling `step()` — the loop handles the final partial step correctly
- `CommentingStream` prefixes log lines with `#`, interleaving data and logs in the same file while keeping them distinguishable
- `returnStreamedArray=true` accumulates all streamed TDPs into a returned `DataStream` — enables programmatic use of `run()` beyond pure file I/O
- The `observer` callback receives each TDP at streaming time. Without one, `run()` makes an `AutostopHandlerGeneric` from the parameters, which does nothing unless `--autoStopRepetition` is set. An observer given explicitly takes its place: `trajectory::observerNoOp` for a run that must not stop by itself, or one of your own for e.g. online analysis. It ends the run by throwing `StoppingCriterionReachedException`

**Open items:**
- TODO at line 349: unify observer, datastreamer, TDP calculation, `DataStream` return, and state streaming into a single `OBSERVER` concept
- `Read/WriteState` and `readViaSStream/writeViaSStream` will be partially superseded by the planned serialization modernization: array data moves to HDF5, small binary state (ODE/RNG) stays binary, metadata moves to JSON/HDF5 attributes — binary precision for continuation is a hard requirement that rules out JSON for state data

### 3.5 StochasticTrajectory.h

Physics-agnostic, lives in CPPQEDutils. Defines `ParsStochastic` (`--nTraj`, on top of the parameters of the random number generator) and the `Ensemble` class ([#59](https://github.com/WignerQuantumOptics/cppqed/issues/59)).

`Ensemble<SingleTrajectory, TDP_Calculator>` is a set of trajectories with a function that says what to stream of them. It is itself a `uniform_step`, so it is passed to `run()` like a single trajectory:

- `advance(e, deltaT)` advances every trajectory by the same interval, one after the other. Its log has what each trajectory logged underway (its jumps), under the index of the trajectory.
- `temporalDataPoint(e)` is `tdpCalculator(time, trajs)`: what makes an average is up to the trajectories and the calculator. Between two outputs nothing is averaged.
- The state file has the number of trajectories and then the state of each, with its random number engine and its log, so an ensemble continues bit for bit like a single trajectory. A state continues an ensemble of the same size only.
- The intro has the number of trajectories and the intro of the first one, the outro that of every trajectory, in their order.
- An initial condition that is an array on its own (`--initialFileName`) is that of every trajectory.

The convention for averaging is one free function, `addToAverage(trajectory, result, weight)`. A quantum-jump trajectory adds $w\,|\psi\rangle\langle\psi|/\|\psi\|^2$ to a density operator; the `Ensemble` has the function as well, and passes the call on to its trajectories with the weight divided among them. So an ensemble of ensembles is averaged like the trajectories in it, without the averages in between ever being formed. (This replaced the traits class `AverageTrajectories` and the types `EnsembleAverageResult` and `EnsembleAverageElement`.)

**Streams of random numbers.** Trajectory `i` of an ensemble of `nTraj` in the run `--prngStream p` takes the stream `p·nTraj + i` (`randomutils::streamOrdinal`, the one place where ordinals become streams). Runs with different `--prngStream` and the same `--nTraj` share no stream, so the tasks of a job array are numbered one after the other, with ensembles as with single trajectories. A single trajectory is an ensemble of one: its stream is `--prngStream` itself. The intro of a run has the ordinal of the stream of its (first) trajectory.


### 3.6 Subnormals.h

Every executable that links the framework flushes subnormal numbers, those below $2.2\times10^{-308}$ in magnitude, to zero, from before its `main` ([#105](https://github.com/WignerQuantumOptics/cppqed/issues/105)).

**Why.** Amplitudes that decay towards zero pass through that range, and arithmetic on such numbers is several times slower:
- the upper levels of a mode that decays fall as $e^{-n\kappa t}$, and stay near the bottom of the range for the rest of a long run;
- at a large cutoff a band of levels is there all the time: with one photon, the coherent amplitude $\alpha^n/\sqrt{n!}$ is below $10^{-308}$ from about the 300th level on.

How much slower depends on the processor. For a mode decaying to the vacuum, an evaluation of the right-hand side took 10 to 20 times longer on an Intel processor of the 12th generation and up to 1.9 times on an AMD one of the Zen 2 generation; for a driven mode at a cutoff of 1024 in the interaction picture, 1.9 and 1.05 times (`benchmarks/picture/`). So without flushing, the speed of a run depends on the node it lands on, in a way that its user cannot see.

**What changes.** Results differ only where an amplitude is below $2.2\times10^{-308}$: such a value is zero instead of a number with fewer digits. In a run of a decaying mode, flushed and not, the steps of the ODE engine were the same throughout, and the streamed values the same to all 17 digits down to $\langle a\rangle\approx10^{-261}$; at $10^{-304}$ they differed in the sixth digit, and below that one run streams zero and the other numbers of $10^{-322}$. A continued run stays bit-exact, since the setting is the same before and after.

**How.** `Subnormals.cc` in `CPPQEDutils` sets it when the library is loaded, so no `main` has to: on x86-64 the FTZ and DAZ bits of the MXCSR register (results and operands), on AArch64 the FZ bit of FPCR. The AArch64 branch compiles but has not been run on such a machine; elsewhere nothing is set.

| | |
|---|---|
| `flushSubnormals(bool flush=true)` | sets or, with `false`, lifts it for the calling thread. An executable that needs the gradual underflow of IEEE 754 calls it with `false` at the start of its `main` |
| `subnormalsAreFlushed()` | whether it holds, both for results and for operands; found by calculating, so it is right on any architecture. `run()` writes it into the intro: `# Subnormal numbers are flushed to zero` |

The setting belongs to the thread, and a thread inherits it from the one that starts it, so trajectories that run in parallel have it too. Calls that save and restore the floating-point environment keep it; `fesetenv(FE_DFL_ENV)` undoes it.

---

## 4. CPPQEDcore — Quantum Layer

### 4.1 Folder Structure

| Folder | Contents |
|---|---|
| `quantumdata` | Quantum state representations: `StateVector`, `DensityOperator`, `LazyDensityOperator` |
| `quantumoperator` | `SparseMatrix`, a general sparse operator. `MultiDiagonal` comes from cppqed-multidiagonal (§4.3) |
| `quantumtrajectory` | Trajectory types, each satisfying `adaptive`: QJMC, `Master` (§4.4.2) and `Schrödinger` (a closed system: a Hamiltonian and expectation values, no Liouvillian) |
| `quantumdynamics` | Physical system descriptors: `Hamiltonian`, `Liouvillian`, `ExactPropagator`, `ExpectationValues` |

### 4.2 quantumdata: LazyDensityOperator.h

The `LazyDensityOperator` (LDO) abstraction provides a unified interface for quantum averages from either a pure state (`StateVector`) or a mixed state (`DensityOperator`), without constructing the full density matrix in the pure case.

Implementation:

```cpp
template <template<size_t> typename TAG, size_t RANK>
struct LDO : MultiArrayConstView<dcomp, multiArrayRank_v<TAG<RANK>>>
```

- `TAG = StateVector`: underlying rank is `RANK`, indexing `_(psi,i,j)` computes `psi(i)*conj(psi(j))` on the fly
- `TAG = DensityOperator`: underlying rank is `2*RANK`, indexing `_(rho,i,j)` reads `rho(concatenate(i,j))` from storage
- `lazy_density_operator` concept checks that `_(t,i,j)->dcomp` and `_(t,i)->double` are well-formed

`partialTrace`: for `StateVector`, slices over dummy axes of the rank-R array. For `DensityOperator`, uses `extendedAxes` to slice only the diagonal in the dummy indices. Both accumulate via `fold_left_first` over a transformed `sliceRange`. Laziness is resolved entirely at compile time — no virtual dispatch, no type erasure.

### 4.3 quantumoperator: MultiDiagonal (from cppqed-multidiagonal)

`MultiDiagonal<RANK>` comes from the standalone library [cppqed-multidiagonal](https://github.com/WignerQuantumOptics/cppqed-multidiagonal), included as `<multidiagonal/MultiDiagonal.h>` and fetched at a pinned commit (§9). It is a sparse matrix representation storing an arbitrary set of diagonals, designed to replace the v2 `Tridiagonal` class. The key design motivation: `Tridiagonal` is not closed under composition (product of two tridiagonals is pentadiagonal in general), whereas `MultiDiagonal` is closed — composition produces new diagonals at all pairwise sums of offsets.

Data structure:

```cpp
using Offsets  = std::array<ptrdiff_t,RANK>;  // signed offset per axis: + upper, − lower, 0 main
using Diagonal = MultiArray<dcomp,RANK>;      // the actual diagonal values
std::map<Offsets, Diagonal> diagonals;        // ordered: deterministic accumulation order
```

The key of a diagonal is the number of quanta it moves along each axis. A diagonal at offset $d$ on an axis of dimension $N$ has length $N-|d|$ along that axis, stored as `d[k] = A(k+d⁻, k+d⁺)`. Subsystem operators are built from single diagonals, `multidiagonal::diagonal(offset, values)`, combined by `+`, `*` (composition) and `%` (direct product) (library #15, #30), e.g. `md::diagonal(+1, v)` for the ladder operator $a$; σ⁺ = |1⟩⟨0| is the **lower** diagonal, offset −1.

Operations:
- `operator()` — application with accumulate semantics: `dpsidt += A psi`, iterating over each diagonal's valid index range
- `operator*` — composition $AB$, rank-general: offsets add per axis; colliding offset pairs accumulate into the same diagonal
- `operator%` — direct product $A\otimes B$: concatenates the `Offsets` arrays, takes `directProduct` of the `Diagonal` arrays
- `c * A` — scalar multiplication. `*` and `%` share multiplicative precedence and bind more tightly than `+` (library #30, v0.6.0; before, composition was `|` and the direct product `*`)
- `operator+=` / `-=` — addition: new diagonals may appear; existing ones accumulate element-wise
- `hermitianConjugate()` — negates all offsets and conjugates the diagonal values
- `twoTimesRealPartOf` / `twoITimesImagPartOf` — A + A† = 2 Re A (Hermitian) and A − A† = 2i Im A (anti-Hermitian)
- `multidiagonal::identity(dim)` — constructs identity operator
- `calculateAndCheckDimensions` — derives and validates Hilbert space dimension from diagonal extents+offsets

**Design decision: `MultiDiagonal` carries no frequency information.**

In v2, `Tridiagonal` fused static operator coefficients with interaction-picture phase rates (`freqs_`), and `propagate(t)` multiplied each element by `exp(freqs * t)` in place. This was necessary because `Tridiagonal` objects were passed between subsystems (via `dynamic_cast` on `particle::Ptr`) and had to carry picture information with them — the canonical example being `expINKX(particle::Ptr, nK)`, which would embed the particle's propagator frequencies into the coupling operator.

In v3 this cross-subsystem coupling is eliminated: the interaction picture is a property of the trajectory, not of individual operators. The exact propagators take the state back to the Schrödinger picture at the trajectory level, after every step (§4.5.2), and the terms left to the ODE engine get their time dependence from a pair of operators kept beside them in the physics layer (§4.5.3). `MultiDiagonal` is therefore a purely structural, time-independent object — the right abstraction boundary, and essential for the standalone library (§7.9).

When interaction-picture phase tabulation is genuinely needed (e.g. for the Particle subsystem, where $e^{inkx}$ couples momentum states with frequency differences $\omega_\text{rec}(k_j^2 - (k_j+n)^2)$), the correct representation is a **separate** `MultiDiagonal<RANK>` carrying the frequency values alongside the coefficient `MultiDiagonal<RANK>`:

```cpp
MultiDiagonal<RANK> alpha;  // static complex coefficients
MultiDiagonal<RANK> freqs;  // same sparsity structure, complex frequency values
```

with `operator()` evaluating `alpha(idx) * exp(freqs(idx) * t)` lazily. Composition of a `(alpha, freqs)` pair follows naturally: `alpha` composes via `operator*`, and `freqs` composes additively ($\delta_\text{result} = \delta_a + \delta_b$, from $e^{\delta_a t} \cdot e^{\delta_b t} = e^{(\delta_a+\delta_b)t}$). This pair lives one level up from `MultiDiagonal`, in the physics layer (CPPQEDelements), not in the mathematical library.

### 4.4 quantumtrajectory layer

A trajectory type satisfies `adaptive` and composes `ode::Base` with physics from `quantumdynamics`. Of the two below, only QJMC compiles at present.

#### 4.4.1 QuantumTrajectory.h

Shared infrastructure:

- `initialTimeStep(h, d)` — estimates a good initial ODE timestep as 0.1 / max|H|psi>| by probing the Hamiltonian with a uniform state
- `TDP_DensityOperator<RANK,EV>` — wraps an `ExpectationValues` functional and calls `calculateExpectationValues` with `LDO<DensityOperator,RANK>`. Not used at present: it carries the outline of the entanglement measures, which are not ported. (An ensemble of quantum-jump trajectories has its calculator in `qjmc::EnsembleAverage`, §4.4.3.)

#### 4.4.2 Master.h

Solves the Lindblad master equation directly on a `DensityOperator<RANK>`.

**Status: works, in every picture.** `Master<RANK,HA,EV,EX,OE>` is built from what a quantum-jump trajectory is built from, `(ha, li, ev, ex)`, by `master::make<OE>(ha, li, ev, ex, descr, rho, p)`, and run by `quantumtrajectory::run<OE>(ha, li, ev, ex, descr, rho, p, observer)`. A system written for trajectories runs under the master equation unchanged: `examples/jc_master.cc` differs from `jc_qjmc.cc` in the parameters, the state and the call. Every Lindblad needs its superoperator; one without stops the run at construction.

Key design insight — **reuse of state-vector operations for density matrix evolution, exploiting the H/i convention** (`master::derivative`):

- **Deterministic part** of Lindblad: applies the Hamiltonian to every column of `ρ` (a column, with the row index running along it, has the shape of a state vector), giving $\frac{H_\text{eff}}{i}\rho$ in `drhodt`, then calls `twoTimesRealPartOfSelf(drhodt)` which computes `X + X†` in place, yielding:

$$-i[H_\text{phys},\rho] - \frac{1}{2}\sum_k\left(J_k^\dagger J_k \rho + \rho J_k^\dagger J_k\right)$$

This is the full Lindblad equation **except** the recycling terms $J_k\rho J_k^\dagger$.

- **Recycling / jump part**: the $J_k\rho J_k^\dagger$ terms are handled separately by the `applySuperoperator` loop over each `Lindblad`. The decomposition exactly mirrors the QJMC split between coherent evolution and quantum jumps.
- The offsets of the columns are a `SliceOffsets<compileTimeOrdinals<RANK>,2*RANK>`, calculated at the first step (`master::Workspace`).

**In the interaction picture** ([#30](https://github.com/WignerQuantumOptics/cppqed/issues/30)) the ODE engine integrates $\rho_I$, with $\rho = U\rho_I U^\dagger$, and the Hamiltonian is in the picture already. The superoperators are not: like the jumps of a trajectory, they are those of the Schrödinger picture whatever the picture, so a subsystem writes them once. `master::derivative` takes $\rho_I$ to the Schrödinger picture, applies them there, and takes the result back: $U^{-1}\big[\sum_k J_k\,(U\rho_I U^\dagger)\,J_k^\dagger\big]U^{-\dagger}$. $U$ is diagonal, so each transformation is an elementwise product, $\rho_{ij}\,u_i u_j^*$, with the factors $u$ obtained by applying the propagator to a state of ones. This costs two passes over $\rho$, where the Hamiltonian costs one for each of its diagonals. Without a propagator (the factors are all 1) nothing of this happens. After a step, $\rho \leftarrow U\rho U^\dagger$ the same way, and the pictures coincide again.

With a propagator that is not unitary the factors are $e^{\mp(\lambda_i+\lambda_j^*)\tau}$: for a mode they span $e^{\pm 2N\kappa\tau}$ over $N$ levels. The reset keeps $\tau$ within a step, but a step is not shortened for their sake: where $2N\kappa$ times the step could approach 700, the range of a double, use the unitary part of the interaction picture (`--picture UIP`). If they do overflow, the run stops with the ODE engine's message about a state that is not finite.

**The trace is conserved by construction, given two consistencies.** The right-hand side has no trace when the anti-Hermitian part of the Hamiltonian is the full $\tfrac12\sum J^\dagger J$ of the jumps as they are truncated (§6.1; the same condition that the integrating QJMC relies on), and each superoperator is $J\rho J^\dagger$ of the same truncated $J$ with the same rate. Mode's superoperators used to get the square root of the rate ([#28](https://github.com/WignerQuantumOptics/cppqed/issues/28)).

**After each ODE step, `ρ` is made Hermitian** (`twoTimesRealPartOfSelf`) **and of trace 1** (`renorm`). The first is essential, not cosmetic: $X + X^\dagger$ equals the Lindblad terms only for a Hermitian $\rho$, and under this shortcut the anti-Hermitian part that rounding creates is not damped but grows exponentially, at the differences of the decay rates of the levels. Before the two are applied, what the step left of either defect is recorded, and the largest of each goes into the outro of the log: `maxNonHermiticity` and `maxTraceDeviation`. In a consistent system both are rounding ($10^{-15}$) in the Schrödinger picture and with a unitary propagator, where the trace is a linear invariant of the equation, which the ODE engine conserves exactly. With a propagator that is not unitary, the trace of $\rho$ is not an invariant of the equation for $\rho_I$, and `maxTraceDeviation` is at the tolerance of the engine. With a superoperator of a wrong rate the trace is off by $10^{-2}$ in a step. So the renormalization cannot hide such a defect: read the outro.

The state file holds `ρ`, the time, the state of the ODE engine and the log, and a run continues from it bit for bit, as a trajectory does (`jc_master_continuation` in the tests).

v2 applied `ρ → UρU†` by applying $U$ to the columns, taking the adjoint, and applying $U$ again, and it kept Master to the unitary part of the picture. v3's port of that ended in a `conj(ρ)` that conjugated the result ([#27](https://github.com/WignerQuantumOptics/cppqed/issues/27)). The elementwise product needs neither the adjoint nor the conjugation.

Tests (`tests/physics/testMaster.cc`): every superoperator against $J\rho J^\dagger$ of its jump, and the right-hand side against the Lindblad equation with dense matrices, to rounding; the solution against the dense reference for a driven qubit, a thermal mode and the Jaynes–Cummings system with four jump operators, to $10^{-10}$; a resonantly driven qubit in the regime of the Mollow triplet against the closed solution of the Bloch equations, whose three rates $-\Gamma/2$ and $-3\Gamma/4 \pm i\sqrt{\Omega^2-\Gamma^2/16}$ are the positions and widths of the three lines; the steady state of the optical Bloch equations; thermal equilibrium; and the Bloch test, in which an ensemble of trajectories follows `Master` within its standard error.

#### 4.4.3 QuantumJumpMonteCarlo.h

Implements single quantum-jump Monte Carlo trajectories. Templated on `qjmc::Algorithm` with two specializations.

`QuantumJumpMonteCarloBase<RANK,HA,EV,EX,OE,RandomEngine>` holds all shared state: `ha`, `li`, `ev`, `ex` (the exact propagator in whose picture `ha` is), `psi`, `oe` (ODE engine), `re` (random engine), logging, serialization, `calculateRates()`, `performJump()`, `addToAverage()` (adds the normalized state to the density operator of an ensemble).
**Choice of random engine — critical for ensemble correctness:**

For parallel QJMC ensemble simulations, `std::mt19937` is **not recommended** — Mersenne Twister is designed for a single sequential stream, and seeding multiple instances with nearby seeds (e.g. `seed+i`) does not guarantee statistical independence between trajectories. Correlated random sequences can introduce systematic bias in ensemble averages.

The correct choice is **`pcg64`** (Permuted Congruential Generator), which supports provably independent parallel streams via a stream parameter. `randomutils::EngineWithParameters<pcg64>` encapsulates this: each trajectory gets its own stream ordinal, `randomutils::streamOrdinal(prngStream, nTraj, i)` (§3.5). `Xoshiro256PlusPlus` is fetched and can be serialized, but it has no `Pars` specialization and no (seed, stream) constructor (its streams come from `jump()`), so it cannot be the engine of a trajectory as it is ([#109](https://github.com/WignerQuantumOptics/cppqed/issues/109)).

`std::mt19937` has no `Pars` specialization in `Random.h` — `pcg64` is the intended production engine.

**`Algorithm::integrating`** (QuTiP-style), the only algorithm:
- Evolves under non-Hermitian $H_\text{eff}/i$ (norm decays continuously, encoding integrated jump probability). A step is a step of the ODE engine in the interaction picture, followed by the exact propagator, which takes the state back to the Schrödinger picture (§4.5.2). Jumps, rates and expectation values are those of the Schrödinger picture
- Samples random threshold `normAt_`; when `normSqr(psi) < normAt_`, a jump occurs
- **The instant of the jump is searched for forward only.** A step that takes the norm below the threshold has gone past the jump. The state from before the step is kept, and shorter steps are tried from it: the secant method on the logarithm of the norm, which decays about exponentially, kept within the bracket by bisection, until the norm is at the threshold within `--normTol`. Two or three tries are typical. Every try starts from an instant known to be before the jump
- The state is never evolved backward in time. Backward, the decay becomes growth: with a step of length $\Delta$, the errors of the amplitudes of level $n$ would be magnified by $e^{n\kappa\Delta}$. In the Schrödinger picture the ODE engine keeps $\Delta$ short, since it has to follow the decay. In the interaction picture the decay is the propagator's business, and nothing does: a mode that only decays takes a single step to its next jump, however far that is
- The step that ends in a jump returns the log of the jump; with the log underway switched on (`--streamSwitch`), every jump has its line in the output, in dc mode with any `dc` and in Dt mode
- The norm is counted from 1: the initial state is normalized when the trajectory is constructed, and its norm goes into the intro as `normOfInitialState` (a truncated coherent state shows there how much the cutoff lost). A state without norm is refused
- The outro has `bisectMaxIter`, the most tries that a jump took, and `maxIterOvershot`, the jumps that were made without reaching the tolerance (after 50 tries; none are expected)

v2's **stepwise** algorithm (Comp. Phys. Comm. 238:88 2019) is not ported to v3 (decided 2026-12), and its code, which no longer compiled, is removed ([#58](https://github.com/WignerQuantumOptics/cppqed/issues/58)). It evolved by one ODE step, renormalized, and decided on a jump from the rates and the step size, with an error proportional to its `dpLimit`.

**Ensembles in one process** ([#59](https://github.com/WignerQuantumOptics/cppqed/issues/59)). `quantumtrajectory::run` makes one with `--nTraj N` (`qjmc::makeEnsemble<a,OE>(ha, li, ev, ex, descr, psi, p)`): N trajectories from the same initial state, which is copied into each, with the streams of random numbers of §3.5.

- What it streams are the expectation values in the density operator of the ensemble (`qjmc::EnsembleAverage`), $\rho=\frac1N\sum_k|\psi_k\rangle\langle\psi_k|/\|\psi_k\|^2$, formed at each output without an intermediate dyad. Each state counts with its own norm, which decays between its jumps. For the streamed values, which are linear in ρ, this is the average of what the trajectories would stream each by itself.
- That takes N·dim² operations at each output and dim² of memory. An ensemble in one process is for a system whose density operator fits in memory, and for an output that is not too dense. Beyond that, run the trajectories as jobs of their own and average what they stream: with the stream ordinals above the two give the same trajectories (`tests/regression/ensemble.py`).
- The trajectories share the system (`qjmc::SharedSystem`: Hamiltonian, expectation values, propagator), which the ensemble owns on the heap if it was made from rvalues, and refers to otherwise, like a single trajectory. The terms of a Hamiltonian in the interaction picture and the propagators cache what they calculated for the last τ (§4.5.2), and calculate again when the next trajectory comes with its own, so one system serves any number of trajectories that take their turns. Trajectories running at once, in threads, would need a copy each.
- Not ported from v2: the histogram of the jumps of an ensemble (`EnsembleLogger`, with its options `--nBins` and `--nJumpsPerBin`, which did nothing in v3 and are gone). The outro has the jumps of every trajectory.


### 4.5 structure layer (→ `quantumdynamics`)

All structure elements are concept-constrained callables, not class instances. Design consistency across the layer:
- **Hamiltonian, ExpectationValues**: compile-time Hana sequences — structure fixed at compile time
- **Liouvillian**: runtime `std::vector` — number of jump operators may vary; `std::join_view` limitations make Hana composition impractical
- **ExactPropagator**: one for each subsystem, lifted by its `Broadcaster`; a composite has the Hana sequence of them

#### 4.5.1 Hamiltonian.h

Recursive compile-time Hana sequences of functionals. Three levels of time dependence:

| Concept | Signature |
|---|---|
| `time_independent_functional` | `H(psi, dpsidt)` |
| `one_time_dependent_functional` | `H(t-t0, psi, dpsidt)` — a term in the interaction picture, whose coefficients depend on the time since the pictures coincided (`InteractionPictureTerm`, §4.5.3) |
| `two_time_dependent_functional` | `H(t, psi, dpsidt, t0)` — a term with a time dependence of its own. It gets `t0` as well, because it has to be in the picture too |

**Important:** the functionals apply $H/i$ to the state vector, not $H$ itself. Furthermore $H$ is **not necessarily Hermitian** — in the QJMC and Master contexts it is the full effective non-Hermitian Hamiltonian $H_\text{eff} = H_\text{phys} - \frac{i}{2}\sum_k J_k^\dagger J_k$, which includes the no-jump backaction from the dissipator. The $H/i$ convention is what makes the algebra click consistently across all trajectory types (pure state, master equation, QJMC).

Similarly, the exact propagator $U$ is **not necessarily unitary** — for Mode with complex frequency $z = \kappa(2n_\text{th}+1) - i\delta$, $U(t) = \text{diag}(1, e^{-zt}, \ldots)$ decays as well as rotates.

`applyHamiltonian` recurses through Hana tuples with `hana::for_each`, dispatching via `if constexpr`. `NoOp` is a zero-overhead sentinel. `vectorize()` constructs an explicit sparse matrix by probing with unit vectors.

**Open item:** `compose()` for interaction-type elements (`H_12` acting on a bipartite system) is declared but not implemented.

#### 4.5.2 ExactPropagator.h

Represents the free evolution operator U of the interaction picture: diagonal in the chosen basis, per-subsystem, and not necessarily unitary. `applyPropagator(ex, t, psi, t0)` **replaces** `|psi>` with `U(t,t0)|psi>` (unlike a Hamiltonian, which **adds** to `d|psi>/dt`); with `t < t0` it applies the inverse. A propagator is a functional `(τ, psi)` or `(t, psi, t0)`, the sentinel `exact_propagator_ns::noOp`, or a Hana sequence of these, to any depth: that is the propagator of a composite.

`UnaryDiagonalPropagator` is the propagator of a subsystem, defined by a `Spectrum` $\lambda$, the complex frequencies of the free evolution: $U(\tau) = \text{diag}(e^{-\lambda_k\tau})$. For a mode $\lambda_n = nz$ with $z = \kappa(2n_\text{th}+1) - i\delta$. The factors are calculated when $\tau$ changes, so a propagator lifted by a `Broadcaster`, which is applied to all the slices of the state with the same $\tau$, calculates them once. An empty spectrum means no free evolution, and a lifted propagator of that kind is not applied at all. The spectrum is public, because an interaction needs the spectra of the subsystems it couples (§4.5.3).

Diagonality is part of the concept. It is what lets the terms left to the ODE keep their diagonals in the picture, and what lets `Master` transform the density operator element by element.

**Which part of the Hamiltonian the propagator takes** is the *picture*, chosen for each subsystem at run time (`--picture<mod>`, the enumeration `Picture`):

| | the propagator takes | left to the ODE engine |
|---|---|---|
| `IP`, the interaction picture (the default, as in v2) | the whole main diagonal of $H/i$: detuning, decay, Kerr term | the terms that move quanta |
| `UIP`, its unitary part | the frequencies: the imaginary part of the diagonal. $U$ is unitary | the decay, and the terms that move quanta |
| `Sch`, the Schrödinger picture | nothing: there is no propagator | the whole Hamiltonian |

Whatever the picture, the Hamiltonian and the propagator together are the same generator, with each part of it in exactly one of the two. The types don't depend on the picture: in `Sch` the spectrum is empty and the terms have no frequencies, at no cost.

**The continuous interaction-picture reset — a key numerical method:**

The Hamiltonian that a trajectory gets is in the interaction picture of its propagator, while expectation values, jump operators, rates and superoperators are those of the Schrödinger picture. After each ODE step from $t_0$ to $t$, `applyPropagator` transforms the state back to the Schrödinger picture via $U(t,t_0)$, and then $t_0 \leftarrow t$. This **continuously resets the interaction picture origin** to the current time. All three trajectory types do it: `QuantumJumpMonteCarlo`, `Master` and `Schrödinger`.

This is not mere bookkeeping — it is the mechanism that prevents numerical blow-up in the non-unitary case. Without resetting, the factors of the picture accumulate over the full simulation time $T$. An amplitude in the interaction picture is $\psi_{I,n} = e^{nz\tau}\psi_n$, so for a cavity mode with decay $\kappa$ and Fock cutoff $N$ the factors on the amplitudes spread over a ratio of $e^{N\kappa T}$ — for $N=100$, $\kappa=10$, $T=10$ this is $e^{10000}$, far beyond double precision. (The matrix elements of an operator carry less: the element between levels $m$ and $n$ acquires $e^{(m-n)z\tau}$, which depends only on the quanta moved — $e^{\pm\kappa T}$ in magnitude for $a^\dagger$ and $a$, whatever the cutoff. That, too, is unbounded in $T$.)

With continuous reset, the same ratio is bounded by $e^{N\kappa\Delta t}$ where $\Delta t$ is the adaptive ODE stepsize. The representation stays well-conditioned throughout, consistent with the physical Fock space truncation assumption.

**What the picture brings, and what it costs.** The ODE engine no longer has to follow the free evolution. In the Schrödinger picture an explicit integrator's step is bounded by the fastest free frequency or decay rate of the *truncated* space, $N|z|$ for a mode of cutoff $N$, whether or not the upper levels are populated; in the interaction picture it is bounded by the terms that are left. Measured end to end, at equal accuracy (`benchmarks/picture/`, [#91](https://github.com/WignerQuantumOptics/cppqed/issues/91)), in evaluations of the right-hand side:
- A mode that only decays takes 20 to 260 times fewer from a cutoff of 32 to 512, and several hundred times fewer when far detuned: the ODE engine has nothing left to integrate.
- A driven mode costs 4 674 to 103 866 evaluations from a cutoff of 32 to 1024 in the Schrödinger picture, and between 2 922 and 2 940 at all of them in the interaction picture, to an accuracy of $10^{-4}$.
- A Jaynes–Cummings system under the master equation, detuned from its drive by 10 to 300 linewidths, takes 1.1 to 8 times fewer.

An evaluation itself costs more in a picture: 1.2 to 1.3 times for a single mode, where the update of the coefficients is that of an operator as large as the state, and 1.25 to 1.4 times under the master equation, for the two transformations of $\rho$ ([#107](https://github.com/WignerQuantumOptics/cppqed/issues/107)). In wall time, on the cloud machine of the benchmark, the driven mode is 1.3 times faster in the interaction picture at a cutoff of 32 and 35 times at 1024, and the master equation breaks even at a detuning between 10 and 30 linewidths.

Where the terms left to the ODE are as fast as what the propagator took, the picture brings nothing, and can cost: the driven mode at a cutoff of 32, followed to $10^{-7}$, takes 2.7 times *longer* in the interaction picture, and breaks even at a cutoff of about 100. Holding a photon number against a detuning takes a drive as strong as the detuning; and a state that is near stationary in the Schrödinger picture, where the two cancel, is not stationary in the interaction picture.

**The decay in the propagator helps a trajectory and hurts the master equation.** For a trajectory `IP` needs up to 3 times fewer evaluations than `UIP` for the driven mode, and 2 to 12 times fewer for free decay. Under the master equation the two take the same time when detuned, and on resonance `IP` takes 3.1 to 3.6 times longer than `UIP` and `Sch`: the density operator of the interaction picture is $\rho_{I,mn} = \rho_{mn}\,e^{(\lambda_m+\lambda_n^*)\tau}$, so with decay in the propagator a stationary $\rho$ becomes one that grows exponentially within a step, and the ODE engine has to follow that. Hence the defaults: `IP` for the subsystems of a trajectory, and `UIP` in `examples/jc_master.cc` (the `Pars` of a subsystem take the default as an argument), as v2 had it.

The picture is an option for these reasons.

#### 4.5.3 InteractionPicture.h

The form of the terms that are left to the ODE engine ([#98](https://github.com/WignerQuantumOptics/cppqed/issues/98)). With $U(\tau) = \text{diag}(e^{-\lambda_k\tau})$, a term $A$ of the Schrödinger picture becomes $U(-\tau)\,A\,U(\tau)$, whose element between the levels $m$ and $n$ is $A_{mn}\,e^{(\lambda_m-\lambda_n)\tau}$: the term keeps its diagonals, and each element gets a factor that depends on the two levels it connects.

`InteractionPictureTerm<RANK>` is the pair that the physics layer keeps, since the operators of the library carry no frequencies: coefficients $\alpha$ and frequencies $f$, two `MultiDiagonal`s with the same diagonals. When it is applied at a new $\tau$, a third operator is written over with $\alpha\,e^{f\tau}$, and then applied.
- Where the frequency is the same along a diagonal (a linear spectrum: a mode, a qubit, a spin), this takes one exponential for the diagonal; otherwise (a Kerr term or kinetic energy in the propagator) one for each element. A diagonal of zero frequency is left alone, and a term without frequencies is applied as it is.
- The update is the work of the operator's size, not of the state's: a term lifted to a composite system is updated once for all the slices, since they come with the same $\tau$.
- As a Hamiltonian it is a `one_time_dependent_functional`: it receives $\tau = t - t_0$.

Two functions are all that a subsystem or an interaction needs; neither writes picture code of its own:
- `interactionPicture(term, spectra, shift)` makes the pair from a term of the Schrödinger picture and the spectra of the propagators, one for each axis of the term (empty where an axis has no free evolution). The frequency of an element is $\sum_s(\lambda^{(s)}_{m_s}-\lambda^{(s)}_{n_s})$, plus `shift` for a term that is part of a larger one.
- `inPicture(H, picture)` splits the Hamiltonian of a subsystem, given as $H/i$ in the Schrödinger picture: it returns the term in its picture form and the `UnaryDiagonalPropagator` of what was taken out of its main diagonal.

A term that the user writes as a functional has to be in the picture as well. The form `H(t, psi, dpsidt, t0)` gets both times for that: its own time dependence is in `t`, and the factors of the picture in `t - t0` (the test of a mode with a second drive, in `tests/physics/testPhysics.cc`, shows it).

The operator written over, and the factors of a propagator, are caches for the last $\tau$: one object must not be applied from several threads at once. Trajectories that run in parallel within a process need a copy each.

#### 4.5.4 Liouvillian.h

Dissipative evolution via Lindblad operators. Each `Lindblad<RANK>` bundles: `label` (string), `jump` (`Jump<RANK>` variant), `rate` (`Rate<RANK>` variant), `superoperator` (`Superoperator<RANK>` variant). All dispatch via `std::visit` with `overload`.

Utilities:
- `rateFromJump` — derives rate as `||J|psi>||^2`, avoiding separate specification
- `superoperatorFromJump` — derives full superoperator action on `rho` from jump operator via `sliceRange` row iteration
- `concatenate` — fold-based composition of multiple `Liouvillian`s into one vector

#### 4.5.5 ExpectationValues.h

Follows the same recursive Hana-sequence pattern as Hamiltonian. Functionals take `lazy_density_operator` (not `StateVectorConstView` directly), so they work identically for pure and mixed states.

| Concept | Signature |
|---|---|
| `time_independent_functional` | `ev(rho) -> temporal_data_point` |
| `time_dependent_functional` | `ev(t, rho) -> temporal_data_point` |

`NoOp` carries a label and returns `hana::make_tuple()` as an empty `temporal_data_point` — systems with no observables participate correctly in data streaming without special-casing.

---

## 5. Parameter Machinery — Pars.h / Pars.cc

The parameter system is built on top of [popl](https://github.com/badaix/popl) and extends it significantly. It plays a central role in the highest-level user interface — every `Pars` struct in the framework uses it.

### 5.1 What popl provides

Basic command-line parsing: register options with names, descriptions, defaults, and bindings, then call `parse()`. popl keeps the address of each bound member, so a `Pars` object can be neither copied nor moved: a copy would be left with its defaults when the command line is parsed. C++QED wraps this in `optionParser()` (which adds `--help` and `--version` switches) and `parse()` (which also records the full command line in `parsedCommandLine` for logging).

### 5.2 What the Framework Adds

**Hierarchical namespacing via `mod`:**

Every `Pars` constructor accepts a `mod` string suffix appended to every option name. So `mode::Pars` constructed with `mod="1"` registers `--cutoff1`, `--delta1`, etc. Two modes in a composite system use `mod="1"` and `mod="2"`, giving `--cutoff1`, `--cutoff2` — no name collisions, no special handling needed.

**Automatic JSON serialization via `to_json_converter`:**

`to_json_converter` is a `std::list<std::function<void(json::object&)>>` accumulating closures — one per parameter, each capturing the option name and a reference to the bound variable. Calling `jsonize()` walks the list and builds a `json::object` of current parameter values. Parameters registered with `noJSON` are excluded — e.g. initial conditions in `mode::Pars` that don't belong in the system descriptor JSON.

**The `_()` helper for tuple-based registration:**

```cpp
_("cutoff", "Fock space cutoff", 10, cutoff)
```
returns a 4-tuple. A `noJSON` variant returns a 5-tuple. These are unpacked by `add_dispatch` via a `multilambda` fold — titles (plain strings), normal parameters, and `noJSON` parameters are all handled uniformly in a single variadic call.

**The result — a single `add(...)` call does three things at once:**
- Registers all options with popl (with `mod` namespacing)
- Wires up JSON serialization for all non-`noJSON` parameters
- Inserts section titles in the `--help` output

### 5.3 Example: mode::Pars

```cpp
struct Pars : ::parameters::JSONizable
{
  size_t cutoff, initFock;
  double delta, omegaKerr, kappa, nTh;
  dcomp eta, init;

  Pars(popl::OptionParser& op, std::string mod="")
  {
    using namespace ::parameters;
    add(mod, op, tjc, "Mode",
        _("cutoff",    "Fock space cutoff",              10,       cutoff),
        _("delta",     "detuning",                       -10.,     delta),
        _("omegaKerr", "Kerr constant",                  0.,       omegaKerr),
        _("eta",       "drive amplitude",                dcomp(0), eta),
        _("kappa",     "decay rate",                     10.,      kappa),
        _("nTh",       "thermal photon number",          0.,       nTh),
        _("initFock",  "Fock state initial condition",   0,        initFock, noJSON),
        _("init",      "Coherent state initial condition", dcomp(0), init,   noJSON)
    );
  }
};
```

- `tjc` is inherited from `JSONizable` — it accumulates the serialization closures
- `"Mode"` is the section title in `--help` output
- `initFock` and `init` use `noJSON` — they control initial conditions but are not part of the system descriptor passed to `make()`
- `make(const Pars& p)` calls `p.jsonize()` to produce the `json::object descr` passed into the tuple

### 5.4 Hierarchical Composition

Since every SubSystem `Pars` struct takes `(popl::OptionParser&, std::string mod)`, and `trajectory::Pars<BASE>` / `ode::Pars<BASE>` take `(popl::OptionParser&)` and chain constructors via the `BASE` template parameter, a composite simulation's full parameter set is assembled by inheritance plus members:

```cpp
using TrajPars = trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating, RandomEngine>>;

struct MyPars : TrajPars
{
  mode::Pars pm;
  qbit::Pars pq;
  MyPars(popl::OptionParser& op)
    : TrajPars{op}, pm{op,"m"}, pq{op,"q"} {}
};
```

A single `parse(op, argc, argv)` call then populates every parameter across all subsystems, with `--cutoffm`, `--deltaq` etc. namespaced automatically.

---

## 6. CPPQEDelements — Physical Systems and Interactions

Concrete physical systems and interactions built on top of CPPQEDcore. Unary systems are called **SubSystems**; interactions are binary (or higher) functionals coupling them. Each SubSystem follows a consistent pattern:

- Operators — as `MultiDiagonal` or direct lambdas
- `hamiltonian(...)` — returns a `hamiltonian<RANK>`-compatible callable or `MultiDiagonal`, applying $H_\text{eff}/i$
- `Liouvillian<RANK>` built from `Lindblad` structs
- `expectationValues` lambda over `lazy_density_operator`
- `make(...)` — returns a plain tuple `(cutoff, hamiltonian, liouvillian, expectationValues, exactPropagator, descr)` — a SubSystem is not an object, it's a tuple of constituents. The Hamiltonian is in the picture of the propagator (§4.5.2): the two belong together, and go to the trajectory together
- `Pars` struct for command-line/JSON parameter parsing
- Initial state constructors

### 6.1 Mode.h / Mode.cc — Harmonic Oscillator (Bosonic Mode)

Quantum harmonic oscillator truncated to Fock space of dimension `cutoff`. The canonical SubSystem.

Operators via `MultiDiagonal` — closure under composition pays off immediately:
```cpp
aOp(cutoff)    // annihilation: superdiagonal with sqrt(n+1)
aDagOp(cutoff) // creation: hermitianConjugateOf(aOp)
nOp(cutoff)    // number: aDagOp * aOp  — composition via operator*
```

Hamiltonian ($H_\text{eff}/i$, complex frequency $z = \kappa(2n_\text{th}+1) - i\delta$):
```cpp
ham -= z * nOp(cutoff);                     // detuning + decay (complex frequency)
ham -= (kappa*nTh) * (a*aDag - aDag*a);     // the rest of ½ΣJ†J at finite temperature
ham += (omegaKerr/1.i) * (aDag*aDag*a*a);  // Kerr nonlinearity a†a†aa
ham += twoITimesImagPartOf(eta*aDag);        // coherent drive H = i(η a† − η* a), so H/i = η a† − η* a
```
The Kerr term `aDag*aDag*a*a` is four chained compositions — impossible with `Tridiagonal`, trivial with `MultiDiagonal`.

The anti-Hermitian part has to be the full $\tfrac12\sum_k J_k^\dagger J_k = \kappa(n_\text{th}+1)\,a^\dagger a + \kappa n_\text{th}\,aa^\dagger$, because the integrating QJMC algorithm relies on $d\lVert\psi\rVert^2/dt = -\sum_k\lVert J_k\psi\rVert^2$. The number operator with $z$ holds the part proportional to $n$; the rest is $\kappa n_\text{th}(aa^\dagger - a^\dagger a)$, which for the truncated operators is $\kappa n_\text{th}$ on every level except the last (the truncated $a^\dagger$ cannot raise it, and the gain rate doesn't count it either).

Lindblads: `photonLoss(kappa, nTh)`, `photonGain(kappa, nTh)` — each bundles jump, rate, and superoperator.

`expectationValues`: computes photon number $\langle\hat{n}\rangle$, $\langle\hat{n}^2\rangle$, and $\langle a\rangle$ via `_(rho,n)` and `_(rho,n,n-1)` — works identically for pure and mixed states via LDO.

Initial states: `coherent(alpha, cutoff)` (with Stirling approximation for high Fock states), `fock(n, dim)`.

`make` returns `(cutoff, hamiltonian, liouvillian, expectationValues, exactPropagator, descr)`. The Hamiltonian above is that of the Schrödinger picture; `make` splits it for the picture (`inPicture`, §4.5.3; `--picture`, default `IP`). In the interaction picture the propagator is $U(\tau) = \text{diag}(e^{-\lambda_n\tau})$ with $\lambda_n = nz$, plus $\kappa n_\text{th}$ below the last level at finite temperature, plus the Kerr term, and the ODE is left with the drive. With a Kerr term the spectrum is not linear, and the frequency of the drive changes along its two diagonals.

### 6.2 Qbit.h / Qbit.cc — Two-Level System

Two-level system (qubit/spin-½). Hilbert space dimension is always 2 — operators implemented as direct lambdas rather than `MultiDiagonal` (overkill for 2×2).

Hamiltonian as composed lambdas:
```cpp
diagonalH(z)      // dpsidt(1) -= z*psi(1)
offDiagonalH(eta) // off-diagonal drive: H = i(η σ+ − η* σ-)
fullH(z, eta, gamma_p) // composition by lambda capture, plus the part of the decay proportional to the identity
```
Here $\tfrac12\sum_k J_k^\dagger J_k = \gamma_-|1\rangle\langle1| + \gamma_+|0\rangle\langle0|$: `diagonalH` holds $z = \gamma_- - \gamma_+ - i\delta$ on level 1, and `gamma_p` adds $\gamma_+$ on both levels. The dephasing adds its $\gamma_\varphi$ on both levels as well.

Lindblads: `loss(gamma_m)`, `gain(gamma_p)`, and `dephasing(gamma_phi)` (`--gamma_phi`).

**Dephasing is a phase flip,** as in v2: the jump operator $\sqrt{2\gamma_\varphi}\,(|0\rangle\langle0|-|1\rangle\langle1|)$. It leaves the populations as they are, on each trajectory, and takes the polarization to zero at the rate $4\gamma_\varphi$. Its rate, $2\gamma_\varphi\|\psi\|^2$, doesn't depend on the state, and $\tfrac12J^\dagger J=\gamma_\varphi$ on both levels, which the Hamiltonian has. (A jump $\propto|1\rangle\langle1|$ would give the same master equation, but a trajectory that a jump takes to the upper level for good: a measurement of the level, not a dephasing.)

`expectationValues`: population of the lower state and polarization $\langle\sigma\rangle = \rho_{10}$, with $\sigma = |0\rangle\langle1|$ the lowering operator. This is the counterpart of the $\langle a\rangle$ that Mode streams as its “ladder operator”, so in a Jaynes–Cummings system the two phases follow the same convention.

`qbit::Hamiltonian` is the Hamiltonian in a picture: what `fullH` is in the Schrödinger picture, with the drive between the two levels multiplied by $e^{\pm(\lambda_1-\lambda_0)\tau}$. Being two by two, it is written out by hand instead of going through `InteractionPictureTerm`; the two factors are calculated when $\tau$ changes, as there. `qbit::hamiltonian(z, eta, gamma_p, picture)` returns it with the propagator, $U(\tau) = \text{diag}(e^{-\gamma_+\tau}, e^{-(z+\gamma_+)\tau})$ in the interaction picture, and `make` returns `(2, hamiltonian, liouvillian, expectationValues, exactPropagator, descr)`.

`multidiagonal` sub-namespace defines `splus`, `sminus`, `sx`, `sy`, `sz` as `MultiDiagonal<1>` — with a TODO to define a leaner `Sigma` sparse type.

### 6.3 MultiLevel.h / MultiLevel.cc — a System of N Levels

An atom or ion of any level scheme: $N$ levels, with coherent drives and decays between pairs of them, and with pairs of them coupled to modes (§6.5). With two levels it is the qubit of §6.2, which the tests check matrix by matrix.

**The frame.** Levels of energies $h_k$, with drives of frequencies $\omega_{ij}$ on some of their transitions, have a Hamiltonian that depends on time. The transformation $U = e^{-it\sum_k\Omega_k|k\rangle\langle k|}$ removes the time dependence if the $\Omega_k$ can be chosen with $\Omega_j-\Omega_i=\omega_{ij}$ on every driven transition (and equal to the frequency of the mode on every transition coupled to one). That is always possible when the driven and coupled transitions form no closed loop, and with loops when the frequencies around each add up to zero. What remains is

$$H = -\sum_k \delta_k\,|k\rangle\langle k| + i\sum_{\text{drives}}\left(\eta\,|j\rangle\langle i| - \eta^*|i\rangle\langle j|\right),\qquad \delta_k=\Omega_k-h_k ,$$

which is what the subsystem implements. For a Λ atom with its two transitions driven at $\omega_{02}$ and $\omega_{12}$: $\Omega_0=h_0$, $\Omega_2=h_0+\omega_{02}$, $\Omega_1=h_0+\omega_{02}-\omega_{12}$, so $\delta_2$ is the detuning of the first drive from its transition, and $\delta_1$ the two-photon (Raman) detuning.

**A transition** is a pair $(i,j)$ with a value. It stands for $\sigma_{ij}=|i\rangle\langle j|$, which takes level $j$ to level $i$:

| | |
|---|---|
| a drive $(i,j,\eta)$ | $H = i(\eta\,\sigma_{ij}^\dagger - \eta^*\sigma_{ij})$, as the drives of Qbit and Mode |
| a decay $(i,j,\gamma)$ | the jump operator $\sqrt{2\gamma}\,\sigma_{ij}$, from level $j$ to level $i$ |
| the dephasing of level $i$, $\gamma$ | a phase flip, as in v2: the jump operator $\sqrt{2\gamma}\,(1-2|i\rangle\langle i|)$. It leaves the populations alone and takes the coherence between level $i$ and every other level to zero at the rate $4\gamma$ |
| a coupling $(i,j,g)$ to a mode (§6.5) | $H = i(g^*\sigma_{ij}a^\dagger - g\,\sigma_{ij}^\dagger a)$ |

For a qubit these are the drive $(0,1,\eta)$, the loss $(0,1,\gamma_-)$, the gain $(1,0,\gamma_+)$, and its dephasing as the phase flip of level 1.

**What is fixed at compile time, and what at run time.**
- *The number of levels is in the type:* `multilevel::make<N>`, `multilevel::Pars<N>`, `multilevel::expectationValues<N>`. It is what the level scheme is, and it has to be known to the compiler already: the subsystem streams one population for each level (`population0`, `population1`, …), and what is streamed is a tuple of labelled values, whose size is part of its type. It is also the dimension of an axis that can get a compile-time extent (§10): `Qbit` with its 2 and `MultiLevel` with its `N` are the subsystems that this is for.
- *Which transitions are driven, decay, or couple to a mode, is given at run time,* as lists (`multilevel::Transitions<T>`, a vector of `{i, j, value}`). v2 had them as compile-time lists of types (`Pump<i,j>`, `Decay<i,j>`), so that a pair of levels without a term cost nothing. It still costs nothing: there is one `Lindblad` for each decay in the list, a coupling is applied between the two rows of the state that belong to its pair, and in the atom’s own Hamiltonian, a `MultiDiagonal<1>`, a drive is one element of a diagonal. What the compiler no longer checks is checked by `make`, which throws for a transition that names a level the system doesn’t have, for a drive, a decay or a coupling on a single level, and for a negative rate.

**Parameters** (`multilevel::Pars<N>`, with the suffix of the subsystem as for the others):

| Option | Value |
|---|---|
| `--deltas` | the detuning of each level, `d0,d1,…`: exactly $N$ numbers |
| `--etas` | the drives, `(i,j,eta),(i,j,eta)…` |
| `--gammas` | the decays, `(i,j,gamma),…` |
| `--gamma_parallel` | the dephasing of each level, `g0,g1,…` (v2's name for it) |
| `--init` | the initial amplitude of each level, `c0,c1,…`, which the trajectory normalizes; the default is level 0 |
| `--picture` | `IP`, `UIP` or `Sch` (§4.5.2) |

A complex value is written as elsewhere, `(re,im)` or a real number: `--etas "(0,2,(6,5)),(1,2,-3)"`. A list without elements is `none`, which is the default. A value that cannot be read as a whole stops the run. In the description of the system that every output file starts with, a transition is `[i,j,value]`.

**Hamiltonian and picture.** `hamiltonian(deltas, drives, decays, dephasing)` is $H/i$ as a `MultiDiagonal<1>`, with $-z_k$ on its main diagonal, $z_k = -i\delta_k + \sum\gamma$ over the decays that leave level $k$, plus the $\gamma$ of every phase flip (whose $J^\dagger J$ is $2\gamma$ on all levels). This is the full $\tfrac12\sum J^\dagger J$ of the jumps, which the quantum-jump algorithm relies on (§4.4.3). `make` passes it through `inPicture` (§4.5.3) and has no picture code of its own: in the interaction picture the propagator takes the detuning and the decay of each level, and since the spectrum of the levels has no regularity, each drive gets a frequency of its own, the difference of its two levels.

`multilevel::sigma(levels, i, j)` is $\sigma_{ij}$ as an operator, `multilevel::level(k, levels)` and `multilevel::init(amplitudes)` are states.

### 6.4 Composite.h — Broadcaster

`Composite.h` lives in `CPPQEDcore/quantumdynamics/`. `Broadcaster<RANK, ra...>` lifts a rank-`|ra|` system descriptor to rank-`RANK` by iterating `sliceRange<retainedAxes>` over the dummy axes. Template parameters `ra...` specify which axes the subsystem occupies in the composite system. This is the key composition primitive for building composite systems from SubSystems.

```cpp
Broadcaster<2,0> bQ{psi.extents};  // qubit on axis 0
Broadcaster<2,1> bM{psi.extents};  // mode on axis 1
```

`Broadcaster` handles all three descriptor types via overloaded `operator()`:

- **Hamiltonian / ExpectationValues** — templated `operator()` with `if constexpr` dispatch: zips `sliceRange<retainedAxes>` over `psi`+`dpsidt` (Hamiltonian) or uses `partialTrace` (ExpectationValues)
- **ExactPropagator** — the same `operator()`: applies the subsystem's propagator to every slice of `psi`, with the same times, so the subsystem's factors are calculated once for the whole state. A propagator known to do nothing (the Schrödinger picture) is not applied. The propagator of the composite is the Hana tuple of the lifted ones: `hana::make_tuple(bQ(exQ), bM(exM))`
- **`Lindblad<RRANK>` → `Lindblad<RANK>`** — dedicated `operator()`:
  - `jump`: iterates `sliceRange<retainedAxes>` over `psi`, applies `applyJump` to each slice
  - `rate`: uses `partialTrace` with `calculateRate` as the per-slice function
  - `superoperator`: zips `sliceRange<extendedAxes<retainedAxes,RANK>>` over both `rho` and `drhodt`, the slices being the blocks of the density operator in the row and column indices of the subsystem
- **`Liouvillian<RRANK>` → `Liouvillian<RANK>`** — transforms each `Lindblad` in the vector via the above

**The offsets of the slices come from the state at hand.** They depend on its strides. A whole state has the strides that follow from its extents, and for these the offsets are calculated once, when the `Broadcaster` is constructed. But when a composite is nested in another one, its Broadcasters are called with slices of the outer state, which have the strides of that larger array. The lifted descriptors therefore ask a `SliceOffsets` object (`SliceIterator.h`) for the offsets of the view they are called with, and it recalculates them only when the extents or strides differ from those of the previous call. `partialTrace` likewise derives its offsets from the view, for state vectors and for density operators (where a slice is diagonal in the dummy indices, so a step along a dummy axis moves by the strides of its row and its column index).

The axes are checked where the type is named ([#104](https://github.com/WignerQuantumOptics/cppqed/issues/104)): at least one, fewer than the rank, each below the rank, none twice, in any order. `Broadcaster<3,1,1>` or `Broadcaster<3,3>` is not a type.

Status: used by the reference executable; tested in `tests/unit/testSlicing.cc` and `tests/unit/testComposite.cc`, the latter in a system of three subsystems and for a composite nested in another one, for all five lifted descriptors; and in `tests/physics/testComposites.cc` in the dynamics of systems of up to four subsystems and against Kronecker matrices, with couplings lifted over two axes that are adjacent, apart, or in descending order. A lifted descriptor holds its own copy of the leaf it was made from (an rvalue is moved in; a move-only owner such as `MultiDiagonal` is copied with `copy()`), so it may outlive the leaf and the Broadcaster: a composite can be returned from the function that builds it.

### 6.5 JaynesCummings.h — Cavity-Atom Interaction

Interaction between a cavity mode and a two-level atom: $H_{JC} = i\left(g^* a^\dagger \sigma_- - g\, a \sigma_+\right)$ (the same phase convention as the drive terms of Mode and Qbit).

```cpp
template <size_t i, size_t j>
auto hamiltonian(size_t cutoff, dcomp g, const UnaryDiagonalPropagator& exLevels, const UnaryDiagonalPropagator& exMode)
```

Template parameters `i`, `j` are the levels coupled, fixed at compile time: 0 and 1 for a qubit, any pair of levels of a larger system on axis 0.

```cpp
auto hamiltonian(size_t levels, size_t cutoff, const multilevel::Transitions<dcomp>& couplings,
                 const UnaryDiagonalPropagator& exLevels, const UnaryDiagonalPropagator& exMode)
```

The same for several pairs of levels of a multilevel system (§6.3), given at run time as a list of $(i,j,g)$: $H = i\sum\left(g^*\sigma_{ij}a^\dagger - g\,\sigma_{ij}^\dagger a\right)$, which v2 called the multilevel Jaynes–Cummings coupling (`MLJC`). Each pair costs what the coupling of a qubit does, and gets the frequency of its two levels from the propagator of the level system. A list with the single pair $(0,1,g)$ is `hamiltonian<0,1>`. `examples/lambda_qjmc.cc` is a three-level atom in a cavity with such a list as a parameter (`--gs`).

Implementation uses `Placeholder` slicing: `psi(i,_)` extracts the rank-1 cavity slice at qubit level `i`, then applies the mode's operator to it.

The coupling moves a quantum in both subsystems, so it lives in the picture of both: it takes the exact propagators of the two, as their `make` returned them. The mode's operators become `InteractionPictureTerm`s with the mode's spectrum, shifted by $\pm(\lambda_j-\lambda_i)$ of the levels (`interactionPicture`, §4.5.3). There is no form without the propagators: with empty ones (the Schrödinger picture) the terms have no frequencies. When qubit and mode are detuned from the drive by the same amount, their frequencies cancel in the coupling, and in the interaction picture it is a constant term.

The interaction is a `one_time_dependent_functional<2>` — slots directly into a Hana tuple with Mode and Qbit Hamiltonians for `applyHamiltonian`.

**Open items:**
- `label()` for the lambda is commented out — ADL doesn't pick it up for lambda types
- A purely binary `MultiDiagonal` design is noted as an alternative — would require `compose()` in `Hamiltonian.h`
- Generalizing `Placeholder` slicing beyond `RANK==2` needed for higher-rank composite systems

### 6.6 Particle.h / ParticleCavity.h — Motional Degree of Freedom

The motional degree of freedom was present in C++QED from its earliest versions, originating in PhD work on mobile atoms in cavity fields. It is a distinguishing feature of the framework: competitors rarely provide first-class support for spatially extended quantum systems. Motion in two dimensions is two such subsystems.

#### Physics and representation

A particle that moves along one axis, in fields that are periodic along it, changes its momentum in units of the wavenumber $K$. It is represented in **momentum space**, on a grid of momentum eigenstates $|k_j\rangle$. Momentum is in units of $\hbar K$ and position in units of $1/K$, so $[x,k]=i$, and the recoil frequency $\omega_\text{rec}=\hbar K^2/2m$ is the kinetic energy of one unit of momentum. In this basis

- the kinetic energy $\omega_\text{rec}k^2$ is diagonal, so the exact propagator has it: $U(\tau) = \text{diag}\bigl(e^{-i\omega_\text{rec}k_j^2\tau}\bigr)$;
- $e^{inKx}$ is a shift of the grid by $n$ points, an operator of a single diagonal.

The interaction picture is essential here: without it the step of the ODE engine is bound by $1/(\omega_\text{rec}k_\text{max}^2)$, which for 64 points ($k_\text{max}=32$) is a thousand times shorter than the recoil time. In the interaction picture a free particle leaves the ODE engine nothing to integrate.

`particle::Spatial{fin, deltaK=1}` is the grid of $2^\text{fin}$ points: $k_j = j\,\Delta k - k_\text{max}$ from $-k_\text{max}$ to $k_\text{max}-\Delta k$, so for $\Delta k=1$ the integers from $-2^{\text{fin}-1}$. The particle then lives on a ring, $x_j = j\,\Delta x - x_\text{max}$ with $x_\text{max}=\pi/\Delta k$, the two grids being the two sides of a discrete Fourier transform. Nothing in the subsystem needs that transform (there is no FFT in v3): the initial states are written in momentum space, and the moments of the position are sums over the momentum grid.

#### Mode functions: the algebra of the functions

`particle::ModeFunction` is a function of the position as a finite Fourier series, $f(x)=\sum_n c_n e^{inKx}$: `expINKX(n)`, `cosNKX(n)`, `sinNKX(n)`, their sums, products and conjugates (`*`, `+`, `conj`, `absSqr`). In a product the wavenumbers add and the coefficients multiply, exactly. This replaces v2's `mfComposition`, an 80-line table for the pairs of $\{\sin,\cos,e^+,e^-\}$ of equal wavenumber: here any two compose.

`particle::op(f, dim)` is the operator of a function on the grid, $c_n$ on the diagonal of offset $-n$. $e^{inKx}|k_j\rangle=|k_{j+n}\rangle$ raises the index, as $\sigma^+$ and $a^\dagger$ do, so in the signed-offset convention (§4.3: positive is upper) it is a **lower** diagonal. At $+n$ it would be $e^{-inKx}$: a cosine would not notice, a sine would change sign, and a running wave would kick the particle the other way, which the tests check with running waves for that reason. The states that a shift would take off the grid are lost.

**The product of two functions is not the product of their operators on a grid** ([#63](https://github.com/WignerQuantumOptics/cppqed/issues/63), decided 2026-12-26). `op(cosNKX(K),dim)*op(cosNKX(K),dim)` has ¼ instead of ½ on the main diagonal for the $K$ outermost states of either end: of the two paths that bring such a state back to itself, the one through a state off the grid is missing. What a Hamiltonian means by $|f(x)|^2$ is the function, so the potentials and the couplings are built from `op` of the product of the functions, which has ½ all along. This is also what v2 had. On a grid that holds the state the two don't differ in any result; the tests of the operators are against the dense matrix of the function.

No frequencies are in these operators: `interactionPicture` gives a term its frequencies from the spectrum of the particle's propagator (§4.5.3). That spectrum is quadratic, so the frequency changes along a diagonal and is tabulated, one exponential for each element. The library's performance page describes a cheaper update for this case, a geometric sequence along the diagonal, to take up if the update shows in a profile.

#### The subsystem

```cpp
auto [dim, ha, li, ev, ex, descr] = particle::make(space, omrec, vClass, f, descr, picture);
```

| | |
|---|---|
| `hamiltonian(space, omrec, vClass, f)` | $H/i$ for $H=\omega_\text{rec}k^2 + V|f(x)|^2$: the kinetic energy, and the potential of a classical field with the mode function $f$. $V<0$ is a field detuned to the red, whose antinodes attract. The potential has its constant part (for a standing wave, $V/2$) |
| Liouvillian | empty: the particle has no jumps of its own. A quantum-jump trajectory needs a jump operator, so a particle alone runs under the Schrödinger equation (`schrödinger::make`) |
| `ExpectationValues{space}` | $\langle k\rangle$, $\langle k^2\rangle$, $\langle x\rangle$, $\langle x^2\rangle$ |
| exact propagator | the kinetic energy (and the constant of the potential). There is no decay, so `IP` and `UIP` are the same |

The streamed moments are linear in the density operator, so an average of trajectories is that of the ensemble; variances are for what evaluates the output. The position is that of the ring, between $\pm x_\text{max}$: it means what it says as long as the particle is localized away from $\pm x_\text{max}$. Its moments take a double sum over the grid at each instant of output, since $P(x_j) = \frac1N\sum_{ab}\rho_{ab}\,e^{i(k_a-k_b)x_j}$: the square of the dimension, which is small beside the steps between two outputs.

**Initial conditions**, written in momentum space:
- `wavePacket(space, x0, k0, sig)`: a Gaussian at $x_0$ with the momentum $k_0$, whose $|\psi(x)|^2$ has the variance $\sigma^2$; in momentum the variance is $1/(4\sigma^2)$, which the grid has to hold.
- `hoState(space, n, x0, sig)`: the $n$-th state of a harmonic oscillator whose ground state is that wave packet.
- `groundStateWidth(omrec, vClass, n)`: the $\sigma$ of the ground state of a well of $V|f|^2$ for a standing wave of wavenumber $n$, $(\omega_\text{rec}/|V|n^2)^{1/4}/\sqrt2$. Near a minimum the potential is $|V|n^2x^2$, a harmonic oscillator of the frequency $2n\sqrt{|V|\omega_\text{rec}}$.

**Parameters** (`particle::Pars`): `--fin`, `--omrec`, `--vClass` (0: no classical field), `--kPart` and `--modePart` (`sin`, `cos`, `plus`, `minus`) for its mode function, `--picture`; and for the initial state `--x0` (in units of $\pi$: the ring is from −1 to 1), `--k0`, `--sig` (0: the width of the ground state of a well), `--hoInitn` (−1: the wave packet).

#### ParticleCavity.h: the couplings to the modes of a cavity

A particle far detuned from the field scatters photons without being excited. The terms are `InteractionPictureTerm`s made by `interactionPicture` from the direct product of a mode's operator and the operator of a function of the position, for the mode on axis 0 and the particle on axis 1; they take the exact propagators of the subsystems they couple.

| | |
|---|---|
| `dispersive(cutoff, dim, uNot, f, exMode, exParticle)` | $H=U_0\,a^\dagger a\,|f(x)|^2$: the particle shifts the mode by where it is, and the photons are a potential for the particle, as deep as there are of them |
| `scattering(cutoff, dim, eta, g, exMode, exParticle)` | $H=\eta\,a^\dagger g(x)+\eta^*a\,g^*(x)$: the particle as a source of the mode. $g=f_\text{mode}^*f_\text{pump}$ is the amplitude with which it scatters a pump photon into the mode where it is |
| `twoModes(cutoff0, cutoff1, dim, chi, g, ex0, ex1, exParticle)` | $H=\chi\,a_0^\dagger a_1\,g(x)+\text{h.c.}$ with $g=f_0^*f_1$, of rank 3 (the modes on the axes 0 and 1, the particle on 2): the two modes of a ring cavity |
| `etaEff(uNot, vClass)` | $\text{sign}(U_0)\sqrt{U_0V}$: the strength of the scattering between two fields that the particle couples to with $U_0$ and $V$ |

These are v2's `ParticleAlongCavity`, `ParticleOrthogonalToCavity` and `ParticleTwoModes` taken apart: a particle that moves along a cavity has `dispersive` with the mode function of the cavity, and `scattering` with $g=f^*$ for a pump across the axis, or $g=f^*f_\text{pump}$ for a classical field along it; one that moves across has `scattering` with $g=f_\text{pump}$. `examples/particle_cavity_qjmc.cc` is the first of these (`particlecavity::Pars`: `--Unot`, `--kCav`, `--modeCav`, `--etaeff`).

Two things differ from v2:
- The dispersive coupling has the constant part of $|f(x)|^2$: for a standing wave the mode is shifted by $U_0/2$ on average. v2 left that to the detuning of the mode.
- In the scattering, the photon of the mode goes with the conjugate of the mode's function, and the pump with its own: a photon scattered into a running wave $e^{iKx}$ takes $K$ from the particle. This is what v2 had for a particle that moves along the cavity; for one that moves across it, along the pump, v2 had the conjugate, which shows only with a running-wave pump.

v2's `dynamic_cast`-based picture-aware coupling (`expINKX(particle::Ptr, …)`), which found out at run time whether the particle carried an exact propagator, is deliberately not reproduced: the interaction picture belongs to the trajectory, and a coupling takes the propagators it is in the picture of.

Not ported: a wave packet defined in momentum space (`isInK` of v2's initial condition), and `deltaK` as a parameter (`Spatial` has it; `Pars` uses 1).

### 6.7 Example: examples/jc_qjmc.cc

A complete, **verified working** highest-level executable (first successfully compiled and run April 2026, when development resumed, on Windows 11 via WSL2/Ubuntu 24.04). Demonstrates the full composition pattern.

```cpp
// axis 0 = qubit, axis 1 = mode

#include "Composite.h"
#include "JaynesCummings.h"
#include "Mode.h"
#include "Qbit.h"
#include "QuantumJumpMonteCarlo.h"
#include "Pars.h"
#include "pcg_random.hpp"

using namespace cppqedutils;
using namespace quantumdata;
using namespace quantumtrajectory;
using namespace quantumdynamics;

int main(int argc, const char* argv[])
{
  auto op = optionParser();

  // All parameters registered into a single op — no custom Pars struct needed
  cppqedutils::trajectory::Pars<qjmc::Pars<qjmc::Algorithm::integrating, pcg64>> pt{op};
  qbit::Pars pq{op, "q"};
  mode::Pars pm{op, "m"};
  double g;
  add(op, parameters::_("g", "Jaynes-Cummings coupling strength", 1., g));

  parse(op, argc, argv);

  // Initial state: rank-2 tensor product psi_ij = psiQ_i * psiM_j
  auto psiQ = qbit::init(pq);
  auto psiM = mode::init(pm);
  StateVector<2> psi{ psiQ % psiM };

  // Broadcasters: lift rank-1 descriptors to rank-2
  Broadcaster<2,0> bQ{psi.extents};  // qubit on axis 0
  Broadcaster<2,1> bM{psi.extents};  // mode on axis 1

  // Unpack subsystem descriptors: each Hamiltonian comes with the exact propagator
  // in whose picture it is (--pictureq, --picturem)
  auto [cutoffQ, haQ, liQ, evQ, exQ, descrQ] = qbit::make(pq);
  auto [cutoffM, haM, liM, evM, exM, descrM] = mode::make(pm);

  // Compose: Hamiltonian as Hana tuple, Liouvillian by manual concatenation
  // (quantumdynamics::concatenate has a constexpr bug with non-constexpr arguments).
  // The coupling is in the picture of both subsystems
  auto ha = hana::make_tuple( bQ(haQ), bM(haM),
                               jaynescummings::hamiltonian<0,1>(pm.cutoff, g, exQ, exM) );
  auto ex = hana::make_tuple( bQ(exQ), bM(exM) );
  auto li = bQ(liQ);
  for (auto& l : bM(liM)) li.push_back(std::move(l));
  auto ev = hana::make_tuple( bQ(evQ), bM(evM) );

  auto descr = json::object{
    {"system","Jaynes-Cummings"}, {"qubit",descrQ}, {"mode",descrM}, {"g",g}
  };

  // a single trajectory, or with --nTraj an ensemble; it stops by itself if --autoStopRepetition asks for that
  quantumtrajectory::run<qjmc::Algorithm::integrating, ODE_EngineBoost>(
    ha, li, ev, ex, descr, std::move(psi), pt);
}
```

**Key observations:**
- The entire composite system is assembled in ~10 lines of substantive code
- `Pars` instances registered directly into `op` — no custom struct needed
- `operator%` builds the rank-2 tensor product initial state from rank-1 subsystem states (the direct product, spelled `%` for states as for operators, #94)
- `Broadcaster` does all axis-embedding; `JaynesCummings` slots in as a third Hana element
- `quantumdynamics::concatenate` bypassed due to constexpr bug — manual `push_back` used instead
- `run()` takes an observer as an optional last argument; without one the parameters decide on autostop
- `pcg64` used throughout for parallel-safe PRNG with independent streams

**Known issues encountered during first compilation (April 2026):**
- `qjmc::Pars` requires two template arguments: `<Algorithm, RandomEngine>`
- `quantumdynamics::concatenate` fails with non-constexpr arguments — see bug in section 7.1

---

## 7. Open Development Threads

### 7.1 Known Bugs

The complete list is the [issue tracker](https://github.com/WignerQuantumOptics/cppqed/issues), where every bug carries a severity label. None that changes results or runs is known at the moment: autostop and the ensembles in one process, the last two of this kind, work again (#60, #59).

### 7.2 High Priority: Unimplemented

Nothing at the moment.

### 7.3 Other Unimplemented / Stub

- `broadcastFor` in `SliceIterator.h` — generic functional primitive for applying `f` across matching slices of multiple arrays
- `compose()` in `Hamiltonian.h` — interaction Hamiltonian composition for binary/composite systems
- `Placeholder` slicing generalization beyond `RANK==2`
- An ensemble initialized from an archive of several arrays, or by sampling a density operator: a single array is the initial condition of every trajectory (`readEnsembleFromArrayOnlyArchive`)

### 7.4 Design Improvements Under Consideration

- `MultiArrayBase<StorageType>` refactor: single template parameterized on storage type instead of inheritance
- `MultiIndexRange` as a proper `std::ranges::range`
- Unification of observer/streamer/state concerns in `Trajectory.h` into a single `OBSERVER` concept
- JSON interface to numpy (may make some Boost.Serialization `Read/WriteState` machinery redundant)
- `Sigma` sparse type for two-level operators, leaner than `MultiDiagonal<1>` for `Qbit`
- Compile-time leading dimensions for `StateVector` / `DensityOperator` — see section 10

### 7.5 Naming Changes and Consistency

- **`structure/` → `quantumdynamics/`** (done 2026-10, together with the switch to cppqed-multidiagonal): the old name was opaque; `quantumdynamics` parallels the other CPPQEDcore folders (`quantumdata`, `quantumoperator`, `quantumtrajectory`) and accurately describes the contents
- **`Free` → `SubSystem`** (directory `CPPQEDelements/subsystems/`, done 2026-10): "Free" has a specific field-theory meaning (quadratic Hamiltonian, exactly solvable) that doesn't hold for all unary systems (e.g. a driven qubit is not strictly free); `SubSystem` is more neutral and descriptive of the software role
- **Acronym casing**: camelcase is the chosen convention throughout, but acronyms are not handled consistently. Recommended rule: **capitalise only the first letter of an acronym** in camelcase contexts (`Qjmc`, `Ode`, `Ldo`, `Tdp`). Cosmetic — defer until the codebase is otherwise stable.

### 7.6 Test Suite

A clean, comprehensive test suite is a prerequisite for both confident development and the SciPost papers. Part of it exists.

#### 7.6.1 What Exists

- **cppqed-multidiagonal** has its own Catch2 v3 suite: the arrays, the complex helpers, and the operator algebra against dense matrices. Its CI runs it in Debug and Release on GCC and Clang, with sanitizers and with a downstream consumer project.
- **C++QED** (`tests/`, run by `ctest` and by CI):
  - `tests/unit/` (target `cppqedTests`, Catch2 v3): the Mode, Qbit and Spin operators against dense matrices; the non-Hermitian Hamiltonians of Mode and Qbit against their jump operators, thermal equilibrium of both along a trajectory, the normalization of the initial state, and the log of the jumps; the `Broadcaster` in a system of three subsystems and nested in another one, and that what it returns owns its leaf; the exact propagator, a term in the interaction picture against $U(-\tau)AU(\tau)$ with dense matrices, the split of a subsystem's Hamiltonian for each picture, and the instant of a quantum jump against its closed formula; the tolerances and the edge cases of the ODE engine, and a driven, damped oscillator followed to 1000 random instants; what the type system refuses, as `static_assert`s on the constraints (the axes of a `Broadcaster`, the rank of every term of a Hamiltonian, the number of indices of a view, the rank of what a trajectory is made from); that the `Pars` objects cannot be copied; the particle: its grids, the algebra of the mode functions and their operators on the grid (also that the square of the truncated $\cos Kx$ is not the truncation of $\cos^2Kx$), its parameters and its initial states; the multilevel system: its lists of transitions as parameters (read whole, written back, refused when malformed), its operators and Hamiltonian against dense matrices, the labels of its populations, and what it refuses; that subnormal numbers are flushed to zero from the start of an executable, also in a thread it starts, and that the query tells when they are not; the slice order, and slicing, broadcasting and `partialTrace` of views with an offset of their own; an ensemble in one process: its density operator against the normalized states, the stream of random numbers of each trajectory and that it evolves to the last digit as it does alone, its state through an archive, an initial condition from an array, its logs, and an ensemble of ensembles against the flat one; autostop, with a trajectory in closed form: when two lines agree, that a run stops at the line the rule gives, that an observer takes its place, and that an oscillation is not taken for a steady state; the framework headers compiled into two translation units, which catches non-inline definitions.
  - `tests/regression/`: `jc_qjmc` against a stored reference trajectory; its continuation from the state file (a killed job resubmitted, a run stopped and continued compared bit for bit with one never stopped, and the cases in which a run must refuse to continue), and the same for `jc_master`; both executables in the interaction picture, its unitary part, the Schrödinger picture and mixed, compared with each other; and the same comparison of the pictures for `lambda_qjmc` and `particle_cavity_qjmc`; an ensemble (`--nTraj`) against its trajectories run one by one with the streams of the mapping, in what is streamed and in the jumps, and its continuation from the state file, bit for bit; `jc_master` stopping by itself in its steady state, the rule checked on the output; that an unknown option stops the run; which streaming mode `--dc`, `--Dt` and `--NDt` select; and that the intro of a run says that subnormal numbers are flushed to zero.

  - `tests/physics/` (in the same binary, tag `[physics]`): physics against analytic results. Trajectories that are deterministic against closed formulas, to 1e-7: a driven, damped mode stays in a coherent state of amplitude $\alpha(t)$; Rabi oscillations of a qubit; the vacuum Rabi oscillation of the Jaynes–Cummings system at $2|g|\sqrt{n+1}$. Ensembles of trajectories against the master equation, to 5 standard errors: a strongly driven, decaying qubit (the regime of the Mollow triplet), a mode going to thermal equilibrium, and Jaynes–Cummings with drive, detunings and losses. The reference (`Physics.h`) integrates the master equation with dense matrices built from the definitions alone, so it shares nothing with the framework's operators, non-Hermitian Hamiltonians or Broadcasters.

    Taken over from the two suites of v2 ([#103](https://github.com/WignerQuantumOptics/cppqed/issues/103)), all deterministic:
    - Subsystems that nothing couples evolve in a composite as each does alone: a qubit in Rabi oscillation beside a mode in a coherent state; a mode, a qubit and a mode; four modes with a cutoff of their own each. This is the dynamics in systems of rank 2, 3 and 4, to 1e-7.
    - A composite as matrices: what its Hamiltonian adds to $d\psi/dt$ is $-iH-\tfrac12\sum J^\dagger J$ of the Kronecker products, and each jump and rate is that of the Kronecker matrix, to rounding (1e-13). For Jaynes–Cummings, for a qubit coupled to two modes (a coupling lifted over the axes 0 and 2), and for two qubits and two modes (a coupling lifted over the axes 2 and 1, in descending order).
    - A Hamiltonian that depends on time: a mode with a second drive at another frequency stays coherent, with a closed formula for its amplitude.
    - The linear regime: a weakly driven qubit obeys the equation of a driven, damped oscillator, and the Jaynes–Cummings system far from saturation that of two coupled ones.
    - The reference itself: the dense master equation takes a mode to the Bose–Einstein distribution.

    The multilevel system and its coupling to a mode ([#101](https://github.com/WignerQuantumOptics/cppqed/issues/101)), with a Λ atom (`testLambdaAtom.cc`):
    - Raman transitions, which v2 had as scripts only: with two drives far from resonance the two ground states are a two-level system with the coupling $\eta_0^*\eta_1/\delta$ and the Rabi frequency $(|\eta_0|^2+|\eta_1|^2)/|\delta|$, to an accuracy that is the population of the excited state and halves when the detuning doubles; and it is `Qbit` with those parameters. With a drive and a mode, $|0,n\rangle$ and $|1,n+1\rangle$ exchange their populations fully at the frequency $2|\eta g|\sqrt{n+1}/|\delta|$.
    - The dark state $\eta_1|0\rangle-\eta_0|1\rangle$: a trajectory started in it never jumps, and the master equation arrives at it from level 0, as a pure state.
    - A Λ atom in a driven, lossy cavity, near resonance and with every decay: an ensemble of trajectories to 5 standard errors, and Master to 1e-7, against the dense reference.
    - Dephasing as a phase flip, for `Qbit` and `MultiLevel` (`testMaster.cc`): under the master equation the coherence between two levels decays at $4(\gamma_i+\gamma_j)$ and the populations stay; on a single trajectory the populations and the size of every coherence stay through the jumps, to rounding.
    - The ⁴⁰Ca⁺ ion of `examples/Ca40InCavity.h` against the formulas of v2's script, as matrices in every picture (`testComposites.cc`).
    - As matrices (`testComposites.cc`): four levels alone, and three levels coupled to two modes through lists, the layout of an ion with its motion and a cavity.

    The motional degree of freedom and its couplings to a cavity ([#63](https://github.com/WignerQuantumOptics/cppqed/issues/63)):
    - On its own (`testParticleMotion.cc`): the operator of a mode function and the Hamiltonian against the definition (the element of $f(x)$ between two momenta is a Fourier coefficient of $f$, taken by quadrature); the streamed moments against $\text{Tr}(\rho\,\cdot)$ with dense operators; a free wave packet against $\langle x\rangle = x_0+2\omega_\text{rec}k_0t$ and the spreading of its width, to 1e-7; a wave packet in a lattice against the evolution with the dense Hamiltonian, and against the harmonic oscillation of the well at $2\sqrt{|V|\omega_\text{rec}}$, whose frequency the anharmonicity lowers by $\sigma^2+x_1^2/4$ to first order.
    - With a cavity (`testParticleCavity.cc`), the two sides of $U_0a^\dagger a|f(x)|^2$. With $n$ photons the particle does what it does in a classical lattice of the depth $U_0n$, to 1e-6. A heavy atom moves along a mode function and the field of a lossy cavity follows: as a source, with $\sin Kx$, $\sin 2Kx$, $\cos Kx$ and the two running waves, which respond differently because the Doppler shift has the sign of the wavenumber; and as a shift of a driven mode. An atom at rest couples two modes, whose amplitudes obey two linear equations at each place the atom may be.
    - The same limit with a driven bad cavity, from the first part of the motion: once the field has built up, the momentum of an atom on the slope of a well grows at the rate of the force of a lattice of the depth $U_0|\eta/\kappa|^2$, which is fitted from the master equation and from the same atom in the classical lattice. A heavy atom that moves couples the two running waves of a ring cavity, the backscattered one Doppler-shifted. And without a cavity (`testParticleMotion.cc`): tunnelling between the two wells of the ring at the splitting of the lowest band.
    - A particle in a driven, lossy cavity with every term, on a grid of 8 momenta: an ensemble of trajectories to 5 standard errors, and Master to 1e-7, against the dense reference.
    - As matrices (`testComposites.cc`): the particle alone, a mode and a particle with the dispersive coupling and a scattering term of two different wavenumbers, and two modes with a particle and the term of rank 3 between them.

    The master equation (`testMaster.cc`, §4.4.2) and the Schrödinger equation of closed systems (Rabi oscillations, with the norm conserved) are tested against the same references and formulas.

    **Every one of these runs in each picture** (§4.5.2), the composite ones also with the subsystems in different pictures, and the matrix tests check that Hamiltonian and propagator together are the same generator whatever the propagator took. An ensemble of a mode that only decays, in the interaction picture, tests the forward-only search for the jump, where a step runs far past it.

    One property of truncated states sets the cutoffs of such tests: a truncated coherent state is an eigenstate of the truncated $a$ except for its top level, which a jump empties, and jumps in quick succession empty one more level each. The cutoff has to leave several levels above those that matter.

Still missing in the physics layer is what later phases bring (§7.6.4). The rest of this section is the plan, with v2's suite as the model.

#### 7.6.2 v2 Test Suite Architecture

The v2 test suite (`Testing/`) used a Python driver (`testdriver.py`, ~700 lines) orchestrating CTest, with configuration-file-driven test descriptions. The following sub-directories existed:

- **`compilefail/`** — tests that should fail to compile *with a specific expected error message*. The `CompileTarget` class invokes CMake to build a target, expects a non-zero return code, and checks that the expected string appears in stdout or stderr. Useful for verifying SFINAE/concept constraints, deleted operations, and invalid template instantiations.
- **`boost/`** — Boost.Test unit tests, compiled and run as standard CTest tests.
- **`run/`** — runs simulation scripts and checks they succeed for all runmodes (`single`, `master`, `ensemble`). Verifies basic executability rather than physics correctness.
- **`continue/`** — runs a simulation, then resumes it from the saved state file with identical arguments, checking that continuation works and output is consistent.
- **`expected/`** — compares simulation output (trajectory data files and binary state files) against stored reference files. The `Verifier` class supports both full trajectory comparison (`verify=full`) and final-outcome-only comparison (`verify=outcome`). Changes in simulation output trigger test failures.
- **`physics/`** — high-level correctness tests: runs a full simulation in a limit where approximate analytic theory applies (Rabi oscillations, free mechanical oscillations, thermal equilibration, etc.) and checks numerical agreement against the analytic prediction. These tests verify *physical correctness*, not just code correctness.

#### 7.6.3 Test Suite for cppqed-multidiagonal

The `physics/` layer belongs entirely to CPPQEDcore and CPPQEDelements — it is out of scope for the standalone `cppqed-multidiagonal` library.

For `cppqed-multidiagonal`, the relevant layers are:

- **Unit tests** — done, in Catch2 v3 rather than v2's Boost.Test:
  - `MultiArray`: construction, indexing, move semantics, JSON round-trip, `copyInit` extent mismatch
  - `MultiDiagonal`: `identity(N) * A == A`, `A * identity(N) == A`, `(A*B)*C == A*(B*C)`, `(A%B)† == A†%B†`, `hermitianConjugateOf(hermitianConjugateOf(A)) == A`, application of `aOp`/`aDagOp`/`nOp` to Fock states against analytic results

- **`compilefail/`** — not yet: a minimal Python script (~50 lines, extracted from v2's `CompileTarget`) for expected-failure-with-message-check tests. Natural targets:
  - Deleted copy constructor/assignment on `MultiArray` and `MultiDiagonal`
  - `consistent<retainedAxes, RANK>` violations in `sliceRange`
  - `scalar` concept violations in `operator*=`

- **`expected/`** (lightweight, JSON-based) — not yet: apply known operators to known Fock states, serialize the result via `toStringJSON`, compare against stored JSON reference files. Plain `diff` suffices — no Python/numpy required. This is the primary justification for retaining JSON serialization in the standalone library.

#### 7.6.4 Test Suite for CPPQEDcore / CPPQEDelements (v3)

The full v2 architecture ports naturally to v3 for the higher layers. Beyond what §7.6.1 lists, still to do:

- **`SliceIterator`**: `filterIn`/`filterOut` on known arrays, `sliceRange` iteration count, `transpose` permutation (the slice order and the offsets are tested)

- **`run/`** and **`continue/`**: verify the trajectory driver, checkpointing, and continuation
- **`expected/`** (full): trajectory output files compared via `numpy.allclose`; binary state files compared via a HDF5 reader once serialization is modernized
- **`physics/`**: Mode, Qbit, Jaynes–Cummings, the multilevel system and the particle with its couplings to a cavity are covered (§7.6.1). Of what v2 tested ([#103](https://github.com/WignerQuantumOptics/cppqed/issues/103)), nothing is left for the particle

Benchmarks (for Paper 2): scaling of walltime with Hilbert space dimension, comparison against QuTiP for equivalent systems — run separately from the correctness suite, not part of CTest.

### 7.7 Planned: API Documentation

Doxygen-style documentation to be added to all headers. Style questions to resolve:
- Pure Doxygen (`/** */` with `\brief`, `\tparam`, `\param`) vs lighter `///` line comments (already used in places)
- Scope: public API only vs internal namespaces (e.g. `slice_iterator`)
- Convention for documenting C++20 concepts, which Doxygen doesn't natively render well

### 7.8 Planned: Build System and Documentation

#### Build system: CMake

Modernized rather than replaced. Done:
- **Target-based CMake**: include directories and dependencies go through `target_*` commands (the warning and `-march` flags are still set globally)
- **FetchContent** for the source dependencies, pinned to full commit SHAs, with offline builds from local copies (README, Building)
- `CMAKE_EXPORT_COMPILE_COMMANDS ON` — required for `clangd` IntelliSense to work correctly through deep template instantiations

Still open:
- **CMake presets** (`CMakePresets.json`) for clean multi-configuration builds and CI

#### Documentation: Doxygen + Awesome + Markdown narrative

Recommended approach (two layers):

**Layer 1 — API reference:** Doxygen with the [Doxygen Awesome](https://jothepro.github.io/doxygen-awesome-css/) CSS theme. Minimal additional setup, modern appearance, integrates with existing `///` comments.

**Layer 2 — Narrative documentation:** Markdown files (hosted via GitHub Pages or ReadTheDocs) covering conceptual explanations that Doxygen cannot express automatically:
- What `hamiltonian<RANK>` means physically (not just syntactically)
- The $H/i$ convention and non-Hermitian picture
- The continuous interaction-picture reset method
- How to define a new SubSystem and compose it into a simulation

Alternative: **Sphinx + Breathe + Exhale** (ingests Doxygen XML, produces better output, used by LLVM/OpenCV) — more setup but substantially better results if documentation becomes a priority for the paper.

#### Development environment

The framework builds cleanly under WSL2 (Ubuntu or Arch Linux) with the standard gcc/clang toolchain, CMake, and VS Code Remote-WSL + CMake Tools + clangd extensions.

### 7.9 Planned: SciPost Physics Codebases Paper 1 — MultiDiagonal Library

A standalone C++ library for multi-diagonal sparse operators over tensor-product Hilbert spaces, extracted from C++QED and published independently.

**Key contributions:**
- Algebraic closure under composition, direct product, Hermitian conjugation, and addition — with exact offset arithmetic
- Composition rule: $\text{offset}_\text{result} = \text{offset}_a + \text{offset}_b$ — the numbers of quanta moved by the two factors simply add up
- Direct product rule: concatenation of offset arrays reflects tensor product structure exactly
- Products of truncated ladder operators are computed exactly in the truncated space (the result equals the truncated dense product, not the textbook commutation relations, which fail at the cutoff)
- Application is $O(N \cdot d)$ where $d$ is the number of diagonals; composition runs over the $d_a \cdot d_b$ pairs of diagonals, each in one pass over the window where the two overlap ($O(N \cdot d_a \cdot d_b)$ at most), and needs no symbolic phase to find the pattern of the result
- In quantum optics, the generators of the dynamics (ladder, number, Kerr, cross-Kerr, two-photon drive, Jaynes–Cummings coupling, $e^{inkx}$) are multi-diagonal in the Fock or momentum basis — the algebra is closed over this physically relevant set. The unitaries they generate (displacement, squeezing) are dense and **not** multi-diagonal
- `MultiDiagonal` is deliberately free of physics-layer concerns — no frequency information, no interaction-picture assumptions (see §4.3)

**Status (2026-11):** the library is standalone ([cppqed-multidiagonal](https://github.com/WignerQuantumOptics/cppqed-multidiagonal), v0.6.0), with signed offsets, a Catch2 suite of the algebraic identities, and a Doxygen site. The manuscript is in draft.

### 7.10 Planned: SciPost Physics Codebases Paper 2 — C++QED v3

The main framework paper, citing Paper 1 for the `MultiDiagonal` component.

**Key contributions / narrative arc:**
1. **Motivation** — v2 achieved compile-time performance for large Hilbert spaces but OO/TMP complexity made it hard to use and extend; C++QED targets a fundamentally different use case from Python/QuTiP — production HPC/HTC batch execution, not interactive prototyping (see section 1.1)
2. **Core contribution** — C++20 concepts + ranges + Hana enables a functional rewrite that preserves the compile-time performance advantage while being far more readable and composable
3. **Key design ideas:** `retainedAxes` as NTTPs and the slice machinery; `LDO` laziness and TAG dispatch; reuse of state-vector operations for density matrix evolution via $H/i$ convention; lazy ensemble averaging chain; unified parameter/JSON machinery; continuous interaction-picture reset as a numerically critical method; first-class MDoF support with exact kinetic propagation; `run()` capabilities (checkpointing, autostopping, adaptive output density); parallel-safe PRNG (`pcg64` with independent stream parameters)
4. **Benchmarks** — against QuTiP, QuantumOptics.jl and Qiskit Dynamics, with the dimension of the Hilbert space
5. **Examples** — in detail, a moving multilevel ion in a trap, coupled to a cavity; in an appendix, the photon-blockade breakdown of the driven Jaynes–Cummings model, and a cavity with moving atoms

**Prerequisites before submission** (the path to them is laid out in [`dev/paper/roadmap.md`](https://github.com/WignerQuantumOptics/cppqed/blob/v3/dev/dev/paper/roadmap.md); tracked in milestone M7 and epic [#97](https://github.com/WignerQuantumOptics/cppqed/issues/97)):
- Paper 1 published (or at least submitted)
- Fix open implementation gaps (§7.2–7.3)
- ~~Particle / MDoF subsystem migrated~~ (§6.6; done 2026-12-26)
- API documentation
- Public repository in clean state with build instructions
- Reproducible benchmark suite

---

## 8. Key Conventions and Idioms

| Idiom | Meaning |
|---|---|
| `dcomp` | Complex double — the primary scalar type throughout |
| `RANK / R` | Number of subsystems / tensor indices (compile-time) |
| `retainedAxes<i...>` | NTTP: compile-time set of axes to retain in slicing |
| `extendedAxes<rA,RANK>` | Concatenation of `retainedAxes` with itself shifted by `RANK` (for density operator diagonal slicing) |
| `Extents<R>` | `std::array<size_t,R>` — shapes and strides |
| `LogTree` | JSON-like tree (`boost::json`) for structured logging |
| `FWD(x)` | Perfect-forwarding macro: `std::forward<decltype(x)>(x)` |
| `hana_sequence<T>` | Concept: T is a Boost.Hana sequence (tuple-like) |
| `passByValue_v<T>` | Trait: `true` for `MultiArrayView`, `false` for the owning `MultiArray`, `StateVector` and `DensityOperator`. `LDO` has no specialization, and is passed by value all the same |
| `multiArrayRank_v<T>` | Trait: the underlying `MultiArray` rank of a quantum type |
| `compileTimeOrdinals<RANK>` | Generates `retainedAxes<0,1,...,RANK-1>` — all axes retained, used e.g. in `superoperatorFromJump` and Master row iteration |
| `slv<"label">(value)` | Labelled value wrapper carrying a string label into `temporal_data_point` for output |
| $H/i$ convention | Functionals apply $H/i$ (not $H$) to state vectors; $H$ is potentially non-Hermitian (includes no-jump backaction in QJMC/Master contexts) |
| `_("opt","desc",default,binding)` | Parameter registration tuple — used in `Pars` constructors to register with popl and JSON simultaneously |
| `noJSON` | Sentinel to exclude a parameter from JSON serialization (e.g. initial conditions) |
| MDoF | Motional degree of freedom — particle moving in a periodic potential; represented in momentum space with exact kinetic propagation |

---

## 9. File Reference

### 9.1 CPPQEDutils
| File | Description |
|---|---|
| `SliceIterator.h` | Compile-time axis slicing and partial trace machinery |
| `ODE.h` | Adaptive ODE engine (Boost.Odeint wrapper) |
| `Trajectory.h` | Generic trajectory run/stream/checkpoint driver |
| `StochasticTrajectory.h` | `ParsStochastic` (`--nTraj`), `Ensemble`, the `addToAverage` convention |
| `Pars.h` / `Pars.cc` | Parameter machinery: popl extension with `mod` namespacing and JSON serialization |
| `Subnormals.h` / `Subnormals.cc` | Subnormal numbers flushed to zero from the start of every executable; the query that the intro of a run reports |

### 9.2 CPPQEDcore / quantumdata
| File | Description |
|---|---|
| `LazyDensityOperator.h` | Lazy pure/mixed state abstraction via TAG-based overloading |

### 9.3 CPPQEDcore / quantumoperator
| File | Description |
|---|---|
| `SparseMatrix.h` / `SparseMatrix.cc` | General sparse operator as a list of `(row, column, value)` triplets, applicable as a Hamiltonian |

`MultiArray.h`, `MultiArrayComplex.h` and `MultiDiagonal.h` (the strided array and the multidiagonal operator algebra, deliberately free of frequency/picture information) come from cppqed-multidiagonal as `<multidiagonal/…>`; `CPPQEDutils/FrameworkTraits.h` adds the framework-only traits on top of `<multidiagonal/Traits.h>`.

### 9.4 CPPQEDcore / quantumtrajectory
| File | Description |
|---|---|
| `QuantumTrajectory.h` | Shared infrastructure: `initialTimeStep`, `TDP_DensityOperator` |
| `Master.h` | Lindblad master equation on `DensityOperator`, reusing state-vector broadcast operations (§4.4.2) |
| `QuantumJumpMonteCarlo.h` | QJMC, the integrating algorithm with its forward-only search for the jump, `makeEnsemble` and the average of an ensemble |

### 9.5 CPPQEDcore / quantumdynamics
| File | Description |
|---|---|
| `Hamiltonian.h` | Recursive compile-time Hamiltonian ($H/i$, non-Hermitian) composition via Hana sequences |
| `ExactPropagator.h` | Per-subsystem diagonal propagator (not necessarily unitary), defined by its spectrum |
| `InteractionPicture.h` | The pictures; a term in the interaction picture as coefficients and frequencies; the split of a subsystem's Hamiltonian |
| `Liouvillian.h` | Runtime vector of Lindblad operators with jump/rate/superoperator variants |
| `ExpectationValues.h` | Recursive Hana-sequence expectation value functionals over `LazyDensityOperator` |
| `Composite.h` | `Broadcaster<RANK,ra...>`: lifts rank-`\|ra\|` SubSystem descriptors to rank-`RANK` via slice iteration |

### 9.6 CPPQEDelements / subsystems
| File | Description |
|---|---|
| `Mode.h` / `Mode.cc` | Harmonic oscillator: `MultiDiagonal` operators, Kerr nonlinearity, coherent drive, photon loss/gain |
| `Qbit.h` / `Qbit.cc` | Two-level system: lambda Hamiltonians, its Hamiltonian in a picture with the propagator, spin-½ operators ($\sigma^\pm$ and $\sigma_{x,y,z}/2$) as `MultiDiagonal` |
| `MultiLevel.h` / `MultiLevel.cc` | A system of $N$ levels ($N$ in the type) with drives and decays between pairs of levels, given at run time as lists of transitions; the populations as expectation values |
| `Spin.h` / `Spin.cc` | Spin $s$: `splus`, `sminus`, `sx`, `sy`, `sz` as `MultiDiagonal` on the index $m+s$ (the Holstein–Primakoff map onto a mode) |
| `Particle.h` / `Particle.cc` | Motional degree of freedom in momentum space: the `Spatial` grid, mode functions as Fourier series with the algebra of functions, the kinetic energy in the exact propagator, a classical potential, wave-packet and oscillator initial states |

### 9.7 CPPQEDelements / interactions
| File | Description |
|---|---|
| `JaynesCummings.h` | Cavity-atom coupling via `Placeholder` slicing: between two levels fixed at compile time (`<i,j>`), or between the pairs of levels of a list given at run time |
| `ParticleCavity.h` / `ParticleCavity.cc` | The couplings of a moving particle to modes: the dispersive coupling, the scattering from a pump into a mode, the scattering between two modes |

### 9.8 examples
| File | Description |
|---|---|
| `jc_qjmc.cc` | Example highest-level executable (target `jc_qjmc`): QJMC simulation of qubit + mode with JC interaction |
| `jc_master.cc` | The same system under the master equation |
| `mode_qjmc.cc` | A single mode as a quantum-jump trajectory: the simplest executable |
| `lambda_qjmc.cc` | A three-level atom in a cavity: the multilevel system, with its driven, decaying and coupled transitions as lists on the command line |
| `particle_cavity_qjmc.cc` | A particle that moves along the axis of a driven, lossy cavity |
| `ca40_cavity_qjmc.cc`, `Ca40InCavity.h` | A ⁴⁰Ca⁺ ion in a trap and a cavity, v2's script `Ca40InCavityWithPhonons`: eight levels, the phonons of the motion, and a cavity mode. The system is in the header, which a test compares with the script's formulas |

---

## 10. Compile-Time Subsystem Dimensions — Design Discussion

*Added April 2026*

### 10.1 Motivation

The framework's central principle is that everything known at compile time should be processed at compile time. `RANK` and `retainedAxes` already satisfy this. Hilbert space dimensions, however, are currently entirely runtime values (`Extents<R>` = `std::array<size_t,R>`), even for systems whose dimension is structurally fixed: a qubit is always dimension 2, a qutrit always 3, a spin-j system always 2j+1.

The concrete gains from encoding fixed dimensions in the type:

- Loop bounds in `calculateSlicesOffsets` over static axes become compile-time constants
- `MultiDiagonal` dimension compatibility becomes a type error rather than a runtime check
- `Broadcaster` over a fully-static subsystem needs no stored extent state — it becomes a pure type
- `StateVector` for small fully-static systems can be stack-allocated with a statically known size
- Operator bodies in `Qbit`, `Mode` etc. gain static bounds checking

The primary use case is structurally fixed systems: qubits, qutrits, natural atoms, spins. Oscillator modes, whose cutoff is a convergence parameter swept across runs, remain runtime.

### 10.2 The Leading-Dimensions Design

Rather than a per-axis static/dynamic tag (which would require combinatorial case-handling in all slice machinery), a cleaner invariant is imposed: **only leading axes may have compile-time extents**.

```cpp
template <size_t RANK, size_t... StaticDims>
struct StateVector { ... };
// sizeof...(StaticDims) <= RANK always
// axes 0 .. sizeof...(StaticDims)-1 : compile-time extents
// axes sizeof...(StaticDims) .. RANK-1 : runtime extents
```

The split point is a single number `N_static = sizeof...(StaticDims)` — no per-axis tag, no sentinel values, no combinatorial case analysis anywhere in the implementation.

The extent accessor unifies both categories:

```cpp
template <size_t RANK, size_t... StaticDims>
struct ExtentsFor {
    static constexpr size_t N_static  = sizeof...(StaticDims);
    static constexpr size_t N_dynamic = RANK - N_static;

    static constexpr std::array<size_t, N_static>  static_extents{StaticDims...};
    std::array<size_t, N_dynamic> dynamic_extents{};   // runtime remainder

    size_t operator[](size_t i) const {
        if constexpr (N_static > 0)
            if (i < N_static) return static_extents[i];
        return dynamic_extents[i - N_static];
    }
};
```

**Backward compatibility:** `StaticDims...` empty recovers exactly `Extents<RANK>` — the current design. Existing code requires no changes; the new parameterization is a pure extension.

### 10.3 Fit with Physical Composition Order

The leading-dimensions invariant maps directly onto natural composition order. Discrete systems with fixed dimensions (qubits, atoms) occupy low axes; oscillator modes with variable cutoffs occupy high axes. In the Jaynes-Cummings example:

```
axis 0 = qubit  (dim 2, always)   ← static prefix
axis 1 = mode   (dim cutoff, ?)   ← dynamic suffix
```

`qbit::init` returns `StateVector<1, 2>`; `mode::init` returns `StateVector<1>`. The tensor product `operator%` concatenates static dim lists:

```
StateVector<1, 2>  ⊗  StateVector<1>  →  StateVector<2, 2>
```

The rule: **compose subsystems in order of decreasing dimension-knowability** — fixed-dimension subsystems first, variable-cutoff modes last. The type system then enforces what was previously only a convention.

### 10.4 The Transposition Constraint

This is the central limitation of the design, arising from the freedom in `retainedAxes`.

`retainedAxes<r0, r1, ..., rk>` can specify axes in any order — the order encodes transposition of the resulting slice. A transposition that moves a dynamic axis into a leading (static-prefix) position of the result, or a static axis out of it, would violate the invariant.

**The precise rule:** the static prefix length of the result equals the length of the longest leading subsequence of the retained axes list that falls entirely within `[0, N_static)`. As soon as a dynamic axis appears in the retained list, the static prefix of the result ends — even if further static axes appear later.

```cpp
constexpr size_t resultStaticPrefix(size_t N_static, /* retainedAxes pack */) {
    size_t count = 0;
    for (size_t r : retainedAxes)
        if (r < N_static) ++count; else break;
    return count;
}
```

Consequences for the actual `retainedAxes` uses in the codebase:

| Use | Retained axes | Result static prefix |
|---|---|---|
| `Broadcaster<2,0>` (qubit) | `{0}` | 1 — static dim preserved ✓ |
| `Broadcaster<2,1>` (mode) | `{1}` | 0 — fully dynamic |
| `compileTimeOrdinals<RANK>` | `{0,1,...,R-1}` in order | `N_static` — fully preserved ✓ |
| `extendedAxes<rA,RANK>` (density op diagonal) | static prefix doubled | preserved if source is ✓ |
| `transpose` (all axes, reordered) | arbitrary permutation | depends on permutation |

A crossed permutation is not a type error — the fallback is well-defined (fully dynamic result) — but the compiler can detect the crossing and emit the correct result type.

### 10.5 Scope of the Benefit

The leading-dimensions design is **not** a global compile-time guarantee that propagates freely through all slice machinery. It is local to:

- **SubSystem-level operations**: operator application, expectation values, and propagators computed directly on rank-1 (or low-rank) subsystem slices
- **Order-preserving slicing** (`retainedAxes` a strictly increasing subsequence of `{0,...,RANK-1}`) — the natural case for subsystem extraction
- **Leading subsystems in `operator%` direct products** — the static prefix accumulates correctly as long as static-dimension subsystems are composed first

The benefit does **not** propagate through:
- Any `Broadcaster` over a dynamic-axis subsystem — that branch becomes fully dynamic immediately
- Any `retainedAxes` permutation that crosses the static/dynamic boundary
- The `transpose` special case, unless the permutation happens to preserve the leading structure

In a typical Jaynes-Cummings simulation, the qubit's `Broadcaster<2,0>` preserves the static prefix; the mode's `Broadcaster<2,1>` does not. The composite `StateVector<2,2>` retains the qubit's static extent in axis 0, but the slice machinery operating on the mode side works in the fully dynamic path regardless.

### 10.6 Relationship to `MultiDiagonal` and `UnaryDiagonalPropagator`

`MultiDiagonal<RANK>` stores diagonal extents as runtime values and validates them in `calculateAndCheckDimensions`. With compile-time dimensions, a `MultiDiagonal<RANK, StaticDims...>` specialization could validate compatibility statically — a natural companion to the `StateVector` extension.

`UnaryDiagonalPropagator` stores its spectrum and its factors as vectors sized at runtime. For `Qbit` they have exactly 2 elements — known at compile time. A `std::array<dcomp, 2>` replacement would be correct and stack-allocated.

### 10.7 Implementation Priority and Sequencing

This is a non-trivial refactor touching `MultiArray.h`, `SliceIterator.h`, `StateVector`, `DensityOperator`, `LDO`, `Broadcaster`, and all SubSystem `make()` / `init()` functions. It should not be attempted until:

1. The open correctness gaps are closed (§7.1 bugs, autostop fix)
2. The test suite is in place (§7.6)

(The `MultiDiagonal` signed-offset refactor, once a third precondition, is done.)

The natural sequencing milestone: coordinate with the acronym-casing decision (§7.5) into a single "type system" release; the `SubSystem` and `quantumdynamics/` renames are already done.

For now, the design intent should be recorded in header comments: `Qbit.h` should note that `Dim=2` is a candidate for NTTP promotion, and `SliceIterator.h` should note the transposition constraint that any future static-dimension scheme must respect.

### 10.8 Summary

| Property | Assessment |
|---|---|
| No per-axis combinatorics | ✓ Single split point `N_static` |
| Backward compatible | ✓ Empty `StaticDims...` = current design |
| Matches physical composition order | ✓ Fixed-dim subsystems on leading axes |
| `operator%` concatenation rule | ✓ Well-defined, enforces convention as type rule |
| Propagates through arbitrary `retainedAxes` | ✗ Transpositions crossing static/dynamic boundary drop to fully dynamic |
| Global compile-time guarantee | ✗ Local to SubSystem level and order-preserving slices |
| Benefit for primary use case (large oscillator) | Indirect — qubit ops gain; mode hot loop unchanged |
| Ready to implement | Not yet — correctness and test prerequisites first |

---

*— end of document —*
