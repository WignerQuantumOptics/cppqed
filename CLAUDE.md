# CLAUDE.md — C++QED v3

C++QED is a framework for simulating open quantum dynamics: quantum-jump Monte Carlo
(QJMC) trajectories, the Lindblad master equation, and ensembles. It targets
**production runs on HPC/HTC clusters**: you compile one executable per physical system
and run it as thousands of job-array tasks.

- It is deliberately *not* an interactive prototyping tool (that is QuTiP's niche).
- v3 rewrites v2's OO/template-metaprogramming design in a C++20 functional style
  (concepts, ranges, Boost.Hana) while keeping v2's performance core: compile-time
  resolution of the tensor-product structure.
- Development resumed in 2026 after a pause in 2023. The first end-to-end executable ran
  in April 2026.

License: BSL-1.0. Developer Guide: `docs/`, published at https://wignerquantumoptics.github.io/cppqed/.

## Repository relationships

- **The array and operator foundations live in a separate repo, `cppqed-multidiagonal`**
  (`Traits.h`, `MultiArray.h`, `MultiArrayComplex.h`, `MultiDiagonal.h`), included as
  `<multidiagonal/X.h>`. The switch-over (epic E-1) was done in 2026-10.
  - Changes to those foundations go to the **library**. If a task needs one, stop and say
    so. That repo has its own CLAUDE.md.
  - `CPPQEDutils/FrameworkTraits.h` holds only framework extras on top of
    `<multidiagonal/Traits.h>`. Never duplicate symbols that the library already defines
    (`passByValue_v`, `ReferenceMF`, …). Include it directly where its symbols are used.
  - `SliceIterator.h` exists only here, in `CPPQEDutils/`, and stays here (#24, decided 2026-12-19).
- Source dependencies come through **FetchContent pinned to full commit SHAs**
  (`CPPQEDutils/CMakeLists.txt`): cppqed-multidiagonal, and the upstream popl, pcg-cpp and
  Xoshiro-cpp. There are no submodules any more.
  - An installed cppqed-multidiagonal 0.6.x is preferred when found (`FIND_PACKAGE_ARGS`).
  - Co-development against a sibling checkout:
    `-DFETCHCONTENT_SOURCE_DIR_CPPQED-MULTIDIAGONAL=../cppqed-multidiagonal`.
  - Bumping a pin: update the SHA (and its date comment); the jc_qjmc regression test
    must still pass.
  - Since the library's v0.5.0, an installed 0.y.z accepts only a request for 0.y
    (cppqed-multidiagonal#9). So a pin to a new minor version also bumps `FIND_PACKAGE_ARGS`.
- Cluster compute nodes have no outbound network, so builds there must work offline with
  system Boost and Eigen: `FETCHCONTENT_FULLY_DISCONNECTED=ON` plus
  `FETCHCONTENT_SOURCE_DIR_<NAME>` for each dependency, pointing at copies of `_deps/*-src`
  from a configured build. Don't introduce dependencies that break offline builds.

## Layout

```
CPPQEDutils/      physics-agnostic scaffolding: ODE.h (Boost.Odeint, RKCK54), Trajectory.h (run()),
                  StochasticTrajectory.h (Ensemble), Pars.h (popl + JSON), Random.h,
                  SliceIterator.h, FrameworkTraits.h, Subnormals.h
CPPQEDcore/
  quantumdata/        StateVector, DensityOperator, LazyDensityOperator (LDO)
  quantumoperator/    SparseMatrix (MultiDiagonal comes from the library)
  quantumtrajectory/  QuantumTrajectory.h, Master.h, QuantumJumpMonteCarlo.h, Schrödinger.h — header-only
  quantumdynamics/    Hamiltonian, Liouvillian, ExactPropagator, InteractionPicture, ExpectationValues,
                      Composite.h (Broadcaster); namespace quantumdynamics
CPPQEDelements/
  subsystems/     Mode, Qbit, Spin, MultiLevel, Particle (the motional degree of freedom)
  interactions/   JaynesCummings.h (two levels fixed at compile time, or a list of pairs of levels at run time),
                  ParticleCavity.h (a moving particle and one or two modes)
examples/         jc_qjmc.cc, the reference executable; jc_master.cc, the same system under the master
                  equation; mode_qjmc.cc, a single mode, the simplest one; lambda_qjmc.cc, a three-level atom
                  in a cavity; particle_cavity_qjmc.cc, a particle moving along a cavity; ca40_cavity_qjmc.cc
                  with Ca40InCavity.h, the ion in a trap and a cavity of v2's script (CMake builds every *.cc
                  here; a new one needs CMake to be run again)
tests/            unit/ and physics/ (Catch2, one binary), regression/ (CTest, Python 3)
benchmarks/       picture/: what the interaction picture brings end to end (#91): driver, raw results, tables;
                  bundle.sh and session.sh carry a timing session to a machine without the repository (the
                  cloud machine: András runs it there, detached, and brings results.tar.gz back)
                  frameworks/: C++QED against QuTiP, QuantumOptics.jl, QuantumToolbox.jl, dynamiqs and Qiskit Dynamics
                  at equal accuracy (#80): the systems (cases.py), their executables (cppqed/, built with
                  CPPQED_FRAMEWORK_BENCHMARKS=ON), a driver for each framework (drivers/), the session (run.py,
                  report.py), and bundle.sh and session.sh, which also installs the frameworks on the machine
```

The reference executable is `examples/jc_qjmc.cc`, target `jc_qjmc` (qubit on axis 0,
mode on axis 1). It shows the whole user-facing API in about 40 lines.

## Build

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Debug -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
cmake --build build --target <executable>
```

- `compile_commands.json` is needed by clangd. Development happens in VS Code on WSL2
  Ubuntu.
- Compile as C++23, which the multidiagonal headers require.
- Expect long template-heavy builds. Build single targets rather than `all` while
  iterating.
- `CPPQED_ARCH` (#93): `-march` level, `x86-64-v3` by default on x86-64, empty elsewhere.
  `CPPQEDutils/InstructionSetCheck.cc` is compiled for the baseline and stops executables
  with a message on processors without the level (checked for `x86-64-v2`…`v4` only).
  AVX2 makes the kernels 1.4–1.7× faster than the baseline (library performance page).
- `CPPQED_JEMALLOC` (AUTO/ON/OFF, cppqed-multidiagonal#26): links an installed jemalloc,
  found with pkg-config, directly into the executables in `examples/`. On transparent huge
  pages glibc's allocator places equal-sized state arrays at a slow distance (about 20% on a
  run); jemalloc avoids it. CI installs it in the build matrix (AUTO path) but not in the
  offline job (fallback path).

## Design principles: preserve these in every change

- **Compile time first.** Everything known at compile time is resolved at compile time:
  - RANK
  - retained/dummy axes (`retainedAxes<i...>` NTTPs)
  - slice ranks
  - Hamiltonian composition (Hana sequences)
  - ODE/streaming modes (template parameters of `run()`)

  Don't turn any of these into runtime values. Hilbert-space *dimensions* are runtime
  (`Extents<R>`) for now. Where a dimension is what the subsystem is, it is in the type all the same: the 2
  of Qbit, and the `N` of `multilevel::make<N>`. These are the axes that get compile-time extents with #65
  (stated by András, 2026-12-26).
- **Functional, not OO.** Use free functions constrained by concepts, and no base-class
  hierarchies.
  - A SubSystem is not an object. `make(pars)` returns a plain tuple
    `(cutoff, hamiltonian, liouvillian, expectationValues, exactPropagator, descr)`. The Hamiltonian is in
    the picture of the propagator: the two belong together, and go to the trajectory together, as
    `(ha, li, ev, ex)`.
- **Views vs owners.** Views are passed by value; owners are move-only. Watch for
  dangling spans/iterators after moves and reallocations.
- **The H/i convention.**
  - Hamiltonian functionals *add* `H/i · ψ` to `dψ/dt`.
  - H is generally **non-Hermitian**: in QJMC and Master contexts it is
    `H_eff = H_phys − (i/2) Σ J†J`.
  - The anti-Hermitian part has to be the *full* ½ΣJ†J of the truncated jumps: the integrating QJMC relies
    on `d‖ψ‖²/dt = −Σ‖Jψ‖²`, and each rate has to be `‖Jψ‖²` (#32). Mode adds `κ n_th (aa† − a†a)` to
    `z·n`, which is `κ n_th` on every level but the last; Qbit adds γ₊ and γ_φ on both levels, MultiLevel
    the γ of every phase flip on all levels.
    `tests/unit/testDissipation.cc` checks this for a subsystem's `make`: add new subsystems to it.
  - Three time-dependence levels: `H(psi,dpsidt)`, `H(t−t0,psi,dpsidt)` (interaction
    picture), and `H(t,psi,dpsidt,t0)`. t0 is the instant at which the interaction picture coincided with
    the Schrödinger picture: the end of the last step.
- **Exact propagators.** These are per-subsystem diagonal propagators U that are **not
  necessarily unitary**. For Mode, `U = diag(1, e^{−zt}, …)` with
  `z = κ(2n_th+1) − iδ`.
  - `applyPropagator` *replaces* ψ by Uψ, whereas Hamiltonians *add*.
  - `UnaryDiagonalPropagator` is defined by its `spectrum` λ: U(τ) = diag(e^{−λ_k τ}). The spectrum is
    public, because interactions need it. Diagonality is part of the concept: the terms keep their
    diagonals in the picture, and Master transforms ρ elementwise.
  - The picture is chosen per subsystem, at run time (`--picture<mod>`, `Picture`): `IP` (the propagator
    takes the whole main diagonal of H/i: frequencies and decay; the default, as in v2), `UIP` (the
    frequencies only: a unitary U), `Sch` (nothing: no propagator). Whatever the picture, Hamiltonian and
    propagator together are the same generator, each part of it exactly once (#58). The types don't depend
    on the picture: in `Sch` the spectrum is empty and the term has no frequencies, at no cost.
  - Which picture is cheaper depends on the system (`benchmarks/picture/`, #91: evaluations at equal
    accuracy, and wall time on the cloud machine). In `Sch` the cost grows with the cutoff (an explicit
    step is bound by N|z|, populated or not), in `IP` it doesn't: a driven mode at a cutoff of 1024 takes
    35× fewer evaluations and is 35× faster, free decay hundreds of times. A drive as strong as the detuning
    leaves the ODE as fast as before: little gained at a small cutoff, and up to 2.7× slower at a tight
    accuracy (break-even at a cutoff of about 100).
  - An evaluation costs 1.2–1.4× as much in a picture (the update of the coefficients; in Master the
    transformations of ρ, #107), so a gain in evaluations below about 1.3 is a loss in time.
  - The decay in the propagator helps a trajectory and hurts the master equation, where a stationary ρ
    becomes `ρ_mn e^{(λ_m+λ_n*)τ}`: on resonance `IP` is 3.1–3.6× slower there, and never faster than `UIP`.
    So the default is `IP`, and an executable of the master equation asks for `UIP`
    (`mode::Pars pm{op,"m","UIP"}`, as in `jc_master.cc`), which is what v2 did.
- **Continuous interaction-picture reset.** This is numerically essential:
  - After every ODE step, the state is transformed back to the Schrödinger picture and
    `t0 ← t`. All three trajectory types do this (QJMC, Master, Schrödinger).
  - Without the reset, the factors of the picture accumulate. The interaction-picture
    amplitudes are `ψ_I,n = e^{nzτ} ψ_n`, so across the Fock levels they spread like
    `e^{NκT}`, which is `e^{10000}` for N=100, κ=10, T=10. (An operator's matrix elements
    acquire only `e^{(m−n)zτ}`: that depends on the quanta moved, not on the cutoff.)
  - With it, the spread stays bounded by `e^{NκΔt}`. Never remove or defer the reset.
- **The instant of a jump is searched for forward only.** A step that takes the norm below its threshold
  has gone past the jump. The state from before the step is kept, and shorter steps are tried from it
  (secant on the logarithm of the norm, kept in the bracket by bisection). Never evolve the state backward:
  with a non-unitary U and a step Δ the errors of level n would be magnified by `e^{nκΔ}`, and in the
  interaction picture nothing keeps Δ short (a mode that only decays takes one step to the next jump).
- **The interaction picture belongs to the trajectory, not to operators.** Operators
  (MultiDiagonal) carry no frequencies.
  - v2's `dynamic_cast`-based picture-aware coupling (`expINKX(particle::Ptr, …)`) is
    deliberately not reproduced.
  - Where phase tabulation is needed, use a separate `(alpha, freqs)` MultiDiagonal pair
    in the physics layer: `InteractionPictureTerm` (`InteractionPicture.h`), which writes α e^{fτ} over a
    third operator when τ changes, and applies that. One exponential per diagonal where the frequency is
    the same along it (a linear spectrum), one per element otherwise (Kerr, kinetic energy).
  - `interactionPicture(term, spectra, shift)` makes the pair from a term of the Schrödinger picture and
    the propagators' spectra, one per axis. `inPicture(H, picture)` splits the Hamiltonian of a subsystem.
    A new subsystem or interaction uses these two; it writes no picture code of its own.
  - An interaction lives in the picture of every subsystem it couples, so it takes their propagators
    (`jaynescummings::hamiltonian<0,1>(cutoff, g, exQ, exM)`), and has no form without them.
  - A term that the user writes by hand has to be in the picture as well: the 4-argument form gets t and
    t0 for that (the test of the bichromatic drive shows how).
  - The terms and propagators cache what they calculated for the last τ. One object must not be applied
    from two threads at once: trajectories that run in parallel need a copy each.
- **Master equation reuses state-vector code.** `Master` is built from the `(ha, li, ev)` of a trajectory.
  - It applies `H_eff/i` to every column of ρ as to a state vector, then `twoTimesRealPartOfSelf` (X + X†),
    to obtain the full Lindblad equation minus the recycling terms (`master::derivative`).
  - The recycling terms `J ρ J†` come from the superoperator loop. Each superoperator has to be JρJ† of the
    jump as it is truncated, with the rate, not its square root (#28). Then, and with the rule on H_eff
    above, the right-hand side has no trace.
  - ρ is re-symmetrized and renormalized after each step. The re-symmetrization is essential, not cosmetic:
    X + X† equals the Lindblad terms only for a Hermitian ρ, and under it the anti-Hermitian part that
    rounding creates is not damped but grows exponentially. (Met in the dense reference of the physics
    tests, 2026-12-20, where the same shortcut took ρ to 1e24 by t = 4.) Never remove or defer it.
  - What a step leaves of the two defects is logged before it is removed (`maxNonHermiticity`,
    `maxTraceDeviation` in the outro): rounding in a consistent system. Keep this record: the
    renormalization would otherwise hide a Hamiltonian or a superoperator that doesn't belong to the jumps.
  - In the interaction picture the superoperators stay those of the Schrödinger picture, like the jumps of
    a trajectory (#30): ρ_I is taken there (ρ_ij u_i u_j*, with u = U·1), they are applied, and the result
    is taken back. After a step, ρ ← UρU† the same way, elementwise. There is no `conj(ρ)` anywhere (#27).
  - With a non-unitary U the trace of ρ is not an invariant of the equation the ODE engine integrates, so
    `maxTraceDeviation` is at the engine's tolerance, not at rounding; and the factors span
    `e^{±2NκΔt}`, so where 2NκΔt could approach 700 use `UIP`.
- **A multilevel system has its number of levels in the type, and its transitions as lists at run time**
  (#101, decided 2026-12-26). `multilevel::make<N>`, `Pars<N>`, `expectationValues<N>` (N populations: a
  streamed tuple has its size in its type); and `Transitions<T>`, a vector of `(i,j,value)`, for the pairs of
  levels that are driven, that decay, and that couple to a mode. Don't turn the lists into types (v2's
  `Pump<i,j>`), nor N into a run-time value.
  - `(i,j)` stands for σ_ij = |i⟩⟨j|, which takes level j to level i. A drive is `H = i(ησ† − η*σ)` (Qbit's and
    Mode's convention), a decay the jump `√(2γ)σ` from j to i, a coupling to a mode
    `H = i(g*σa† − gσ†a)` (`jaynescummings::hamiltonian(levels, cutoff, couplings, exLevels, exMode)`). With
    two levels all of this is Qbit and its Jaynes–Cummings coupling, which is tested: keep the two in step.
  - **Dephasing is a phase flip, as in v2:** the jump `√(2γ)(1 − 2|i⟩⟨i|)` for level i (`--gamma_parallel`, a
    rate for each level; Qbit's `--gamma_phi` is that of level 1). It leaves the populations alone on every
    trajectory, its rate 2γ‖ψ‖² doesn't depend on the state, and ½J†J = γ on all levels. Don't replace it
    by the jump `∝ |i⟩⟨i|`: the master equation is the same at four times the rate, but a trajectory then
    collapses onto the level. A decay `(i,i,γ)` is refused for that reason.
  - A pair that is not in a list costs nothing: one Lindblad for each decay, a coupling applied between the
    two rows of its pair. The system's own Hamiltonian is a `MultiDiagonal<1>` that goes through `inPicture`.
  - What the compiler checked in v2 is checked when the system is made: a level that doesn't exist, a drive
    a decay or a coupling on one level, a negative rate, each throw.
  - As a parameter a list is `(i,j,value),(i,j,value)…` or `none`, and a value for each level `v0,v1,…`. Such
    a parameter is read whole or not at all: its `operator>>` has to leave the stream at its end, or the
    option parser reads a second value from the rest and refuses both.
- **The motional degree of freedom is in momentum space, and its mode functions have the algebra of
  functions** (#63, 2026-12-26). `particle::Spatial{fin}` is a grid of 2^fin momenta in units of ħK (for
  Δk = 1 the integers from −2^(fin−1)); the particle lives on a ring, x between ±π/Δk.
  - The kinetic energy ω_rec k² is diagonal, and is what the exact propagator takes: a quadratic spectrum, so
    the frequency of a term changes along its diagonals (tabulated, one exponential per element). There is no
    decay: `IP` and `UIP` are the same.
  - `particle::ModeFunction` is a finite Fourier series Σ c_n e^{inKx} (`expINKX`, `cosNKX`, `sinNKX`, `*`, `+`,
    `conj`, `absSqr`): in a product the wavenumbers add, exactly. This replaced v2's `mfComposition` table.
  - `op(f, dim)` puts c_n on the diagonal of offset **−n**: e^{inKx} raises the momentum index, like σ⁺ and
    a†, so it is a lower diagonal. At +n it would be e^{−inKx}: a cosine hides that, a sine changes sign, a
    running wave kicks the other way. Tests of a new term need a running wave for that reason.
  - **The product of two functions is not the product of their operators on a grid:**
    `op(cosNKX(K))*op(cosNKX(K))` has ¼ instead of ½ on the main diagonal at the K outermost states of either
    end. A Hamiltonian means the function, so potentials and couplings are built as `op(absSqr(f))` or
    `op(conj(f)*g)`, never as a product of `op`s (decided 2026-12-26; it is what v2 had). The dense reference
    is the multiplication operator of the function (`multiplicationOperator` in `Physics.h`).
  - The particle has no jumps: its Liouvillian is empty, and a quantum-jump trajectory refuses a system
    without a Lindblad. Alone, it runs under the Schrödinger equation.
  - It streams ⟨k⟩, ⟨k²⟩, ⟨x⟩, ⟨x²⟩: all linear in ρ (variances are for what evaluates the output), the position
    that of the ring, by a double sum over the momentum grid at each output. There is no FFT in v3: initial
    states (`wavePacket`, `hoState`) are written in momentum space.
  - `ParticleCavity.h`, for the mode on axis 0 and the particle on axis 1: `dispersive` (U₀ a†a |f(x)|², with
    the constant part of |f|², which v2 left to the mode's detuning), `scattering` (η a† g(x) + h.c., with
    g = f_mode* f_pump: the photon of the mode goes with the conjugate of its mode function, so a photon
    scattered into e^{iKx} takes K from the particle), `twoModes` (χ a₀† a₁ g(x) + h.c., of rank 3). Each
    takes the propagators of what it couples, through `interactionPicture`.
- **LDO abstracts over the state type.** Expectation values take a
  `lazy_density_operator`, so the same functional works for a pure state, a mixed state,
  and an ensemble average.
- **Composition.**
  - `Broadcaster<RANK, ra...>` lifts rank-|ra| descriptors to RANK. What it returns owns a copy of the leaf
    (moved in if an rvalue; `copy()` for a move-only owner), never a reference to it (#37). The axes are
    constrained at the class template: at least one, fewer than RANK, each below RANK, none twice (#104).
  - Hamiltonians and ExpectationValues are recursive Hana sequences, so nesting
    composites works to any depth.
  - The offsets of the slices depend on the strides of the state. A Broadcaster nested in another one
    is called with slices of the outer state, so the lifted descriptors take the offsets from the view at
    hand (`SliceOffsets`, cached per extents and strides; `partialTrace` computes them from the view).
    Never compute slice offsets from the extents alone outside the constructor (#36).
  - Liouvillians are flat `std::vector<Lindblad<RANK>>`; nest them by broadcast plus
    concatenation.
  - Slices come in memory order, first dummy axis fastest, so consecutive slices are
    adjacent in storage (#90). The other order cost every kernel 1.1–2.3×. Keep it,
    including in the submdspan rebuild (#78).
  - The exact propagator of a composite is the Hana tuple of its subsystems' propagators, each lifted by
    its Broadcaster, like the expectation values. A lifted propagator that does nothing is not applied.
- **ODE engine.** After every step the state is checked to be finite, since Boost.Odeint accepts a step
  with NaN in it; FSAL steppers are refused at compile time, because the trajectories change the state
  between steps (jump, renormalization, picture reset) (#49).
- **Subnormal numbers are flushed to zero** (#105), in every executable that links the framework, before its
  `main` (`CPPQEDutils/Subnormals.cc`: the FTZ and DAZ bits of MXCSR on x86-64; the FZ bit of FPCR on AArch64,
  which is compiled but was never run on such a machine).
  - Amplitudes that decay pass through the range below 2.2e-308, where arithmetic is slower by a factor that
    depends on the processor: the upper levels of a mode decaying to the vacuum, and at a large cutoff a band
    of levels around the 300th all the time. An evaluation was 10–20× slower for the decaying mode and 1.9× at
    a cutoff of 1024 on the laptop (Intel), 1.9× and 1.05× on the cloud machine (AMD Zen 2). Without flushing,
    the speed of a run depends on the node it lands on.
  - Results change only where an amplitude is below 2.2e-308. So don't write code or tests that need gradual
    underflow, and don't expect a value below 1e-300 to be reproduced digit for digit.
  - The setting belongs to the thread, and a thread inherits it from the one that starts it (tested). Calls
    that restore a saved floating-point environment keep it; `fesetenv(FE_DFL_ENV)` undoes it, so don't reset
    the environment.
  - A run says in its intro which one holds (`subnormalsAreFlushed()`, found by calculating, not by reading
    the register). An executable that needs IEEE 754 calls `cppqedutils::flushSubnormals(false)` first thing
    in its `main`; there is no build option for it.
- **RNG.** Use `pcg64` with independent stream ordinals for ensembles. **Never use
  `std::mt19937` with seed+i.**
  - One mapping of ordinals to streams (#59): trajectory i of an ensemble of `nTraj` in the run `--prngStream p` takes
    the stream `p·nTraj + i` (`randomutils::streamOrdinal`). Runs with different p and the same `nTraj` share none, so
    the tasks of a job array are numbered one after the other, with ensembles as with single trajectories; a single
    trajectory is an ensemble of one. Don't construct an engine of a trajectory from anything else.
  - Xoshiro256++ cannot be the engine of a trajectory: its streams come from `jump()`, not from a constructor
    argument (#109).
- **An ensemble in one process** (`--nTraj`, #59, 2026-12-26) is trajectories evolved one after the other, with a
  function that says what to stream of them (`trajectory::Ensemble<Single,TDP_Calculator>`).
  - Averaging is one free function, `addToAverage(trajectory, result, weight)`: a quantum-jump trajectory adds
    `weight·|ψ⟩⟨ψ|/‖ψ‖²` (the norm decays between jumps, so each state counts with its own), an Ensemble passes the call
    on with the weight divided among its trajectories. No traits class, no types in the trajectory for it (v2's
    `AverageTrajectories` is gone); an ensemble of ensembles is averaged like the trajectories in it.
  - It streams the expectation values in ρ = Σ|ψ⟩⟨ψ|/(N‖ψ‖²), formed at each output: N·dim² operations and dim² of
    memory. So it is for systems whose density operator fits in memory. The production path for large systems stays
    one job per trajectory, averaged afterwards; with the stream mapping the two give the same trajectories.
  - The trajectories share the system (`qjmc::SharedSystem`), which the ensemble owns on the heap when made from
    rvalues: they hold references, and the ensemble can still be moved. The τ-caches of the terms and propagators are
    recalculated by each trajectory in its turn. **Trajectories in threads would need a copy of the system each.**
  - It has no steps of its own: no dc mode. It streams at intervals of time, and `--dc` on its command line stops the run.
  - The state file has the number of trajectories first; a state continues an ensemble of that size only. Continuation
    is bit-exact as for a single trajectory.
- **Parameters.**
  - `Pars` structs register through `add(mod, op, tjc, "Title", _("name","desc",default,binding), …)`.
  - `mod` suffixes namespace the options (`--cutoffm`, `--deltaq`).
  - An option the executable doesn't know, or an argument without an option, stops the run with exit
    code 1 (#44): a typo must not run a job array with defaults.
  - `noJSON` excludes initial conditions from the system descriptor.
  - popl keeps the address of every bound member, so `Pars` structs are neither copyable nor movable
    (#50): delete the copy operations in every new root of such structs.
- **run() is the production interface.**
  - Options: `--T`/`--NDt`, `--Dt`/`--dc`, `--o`, `--sdf`, `--initialFileName`,
    `--streamSwitch`, `--precision`.
  - In dc mode the output is as dense as the steps of the ODE engine, and those depend on the picture: in
    the interaction picture a system with little left to the ODE takes few steps, and streams few lines.
  - The default is dc mode (`--dc 10`). `--Dt` or `--NDt` on the command line selects Dt mode; with a
    nonzero `--dc` as well, the run stops (#45, `trajectory::Pars::streamingSteps`). In NDt mode the
    intervals count from the start of the trajectory, so resubmitting the same command is idempotent (#47).
  - `--streamSwitch` is a bitset string: bit 0 (intro) is the rightmost digit, and the help text lists the
    digits from left to right (#46).
  - **Autostop** (#60, 2026-12-26): with `--autoStopRepetition N` a run stops at the first streamed line that agrees
    with each of the N lines before it, every value within `epsAbs + epsRel·max(|a|,|b|)`, a complex one compared as
    a complex number (`agreeTDP`, by `hana` recursion over the labelled tuple: no flattening). The window is compared,
    not its average, which is what v2 did: an oscillating value passes through its average twice a period. Keep it so.
  - `run()` takes one observer, or none; without one the parameters make the autostop handler (which does nothing at
    N = 0). An observer given explicitly takes its place; it stops a run by throwing
    `StoppingCriterionReachedException`. Don't reintroduce a defaulted observer argument: template deduction ignores it.
  - Runs continue automatically from `<o>.state`, and every output file documents itself.
  - Keep state files binary-exact; continuation requires full precision.
  - A run that cannot go on throws. Nothing in `main` catches: the terminate handler in
    `CPPQEDutils/UncaughtException.cc` prints the message alone and exits with code 1 (#102). Don't call
    `abort()` or print-and-continue for such cases, and keep messages self-contained.
  - Continuation is bit-exact: a run stopped at a multiple of Dt and continued gives the data lines and the
    final log of a run never stopped (`continuation.py` compares them at 17 digits). Two things carry this.
    In Dt mode the stream instants are the multiples of Dt, each calculated as `k·Dt` (`gridIndex`): never
    add Dt up (#96). And JSON text that holds doubles is parsed with `number_precision::precise` (#95).
  - A run continues when its output exists. It then needs a complete state record, and the output is cut
    back to the data line of that state, found by time and dtDid at `--precision` (#43, #48). Without a
    state, or with one that isn't at a line of the output, the run stops with an error. Never let it fall
    back to the initial condition silently. A new run starts a new state file.

## Current state and known problems

**Ensembles in one process and autostop work** (Phase 4, #59 and #60, 2026-12-26).
**The motional degree of freedom works** (#63, 2026-12-26), with its couplings to one and two modes.
**The multilevel system works** (#101, 2026-12-26), with its coupling to modes, in every picture and trajectory type.
**The interaction picture works** (Phase 3, 2026-12-25), for Mode, Qbit and the Jaynes–Cummings coupling, in
quantum-jump trajectories, the master equation and the Schrödinger equation, and every physics test runs in
all three pictures. **The master equation works** (Phase 2): verified against the dense reference, closed
formulas and ensembles (`tests/physics/testMaster.cc`).

**The benchmarks against other frameworks have no results yet: the session that measures all five frameworks runs on
the cloud machine since the evening of 2026-12-30 (C++QED at 6838880a), its smoke session having passed there** (#80, 2026-12-30; `benchmarks/frameworks/README.md` has the
method and the state). That smoke session: 1640 units of work, none failed; the operators of every framework are
C++QED's, its solutions the reference's, its single trajectories converge, in every system; the first run of the
QuantumToolbox.jl driver, which like that of QuantumOptics.jl was written from the sources and reviewed, Julia not
being installed on the laptop (András's OKs were for QuTiP, Qiskit Dynamics and dynamiqs there, under
`build-frameworks-session/local/`). A first session (QuTiP, QuantumOptics.jl, Qiskit Dynamics; from 2026-12-29) was
given up after a night for two mistakes of the method, which its interim results showed (the first two rules in
bold below); András: “create it completely fresh” (2026-12-30). Rules that the suite settled:
- **Equal accuracy, not equal tolerance.** Each framework runs a ladder of tolerances; the error of a run is measured
  against a reference, and the time quoted is that of the loosest tolerance that reaches the accuracy.
- **The reference of a trajectory is the same trajectory at a tight tolerance** (same seed, same framework): the
  tolerance for an accuracy is the median of what three such trajectories need. Not the evolution between two jumps
  (`--evol nojump`), which was the calibration at first: C++QED is far more accurate than asked between jumps, and
  accurate to the tolerance in the steps that look for the instant of a jump, so it got 1e-2 where the others got
  1e-6, and trajectories that were off by 16 standard errors (the session of 2026-12-29). **A calibration on
  something easier than what is timed flatters whoever is more accurate than asked on the easy part: calibrate on
  the thing itself.**
- **The number of jumps of such a trajectory is compared like a value.** A jump leaves a coherent state as it was, so
  in a damped mode the values say nothing about the instants of the jumps: C++QED in the Schrödinger picture, with
  `--normTol` and the tolerance at 1e-2, had every value within 1e-4 and four jumps in 293 too many (it takes the
  jump as soon as the norm is within `--normTol` of the threshold, which is early more often than late).
- Operators are compared with a tolerance relative to their largest element: an absolute one refused the Kerr mode
  at cutoffs from 256 on in that session (elements of 5e5, rounding of 6e-11). A smoke session now compares the models
  at the largest sizes too. **What only large sizes show has to be tried before the long run, by some cheap means.**
- **A system exists twice, and the two are compared before anything is timed:** as a C++QED executable, and as a model
  in `cases.py` (sums of products of local matrices), from which every other framework builds its operators. A new
  system gets both, and a line in the suites; the drivers have no physics in them, and get none.
- Each framework in its default configuration and in what its documentation recommends; C++QED in its default
  pictures and in the Schrödinger picture.
- **Every solution is timed on a core that is at speed.** A run of C++QED is a process of its own, where the others
  repeat a solution in a process that has been busy for seconds. On the cloud machine a process on a core that was
  idle runs its first ten milliseconds or so at 60% of the speed (the clock frequency): C++QED's solutions under
  10 ms took 1.65 times as long in most processes as in the fastest one, and the same trajectory took either 1 or
  1.65 times its time on the laptop. So the executables keep the core busy for 50 ms before they start their clock
  (`--spin`), and record how much faster the end of that was than its beginning: up to 1.7 times in two processes
  of three in the session that measures, where C++QED's samples are now within 2% of each other. **The samples of
  a timing, not only its median, are to be looked at after a smoke session: two groups of them are a second machine
  state.**
- **Where a default cannot give the accuracy asked for, it is not kept, and the README says so:** dynamiqs computes
  in single precision by default and runs in double here; its two tolerances are equal by default, and on a ladder
  an absolute tolerance as loose as the relative one left its trajectories wrong without a word (the norm decays
  between two jumps), so it gets the ratio of the others (2026-12-29). **For trajectories it is the absolute
  tolerance that decides the accuracy:** look at it first when a framework's trajectories disagree.
- Sessions on different machines compare through C++QED, which is in every session: a framework's time over C++QED's
  in the same session. The Julia frameworks cannot be run on the laptop (no Julia there): their drivers are written
  from the sources, reviewed against them by a second reader, and first run in a smoke session on a cloud machine.
- A ladder is one process of a framework, and a round of timings another: Julia and JAX compile in every process
  what they run. `run.py` tells a driver to end its ladder (a file that the driver looks for) when two runs in a
  row are within a tenth of the tightest accuracy.
- A session measures the problems of all the systems in the order of how much they evolve (the elements of ρ; the
  amplitudes of the trajectories): stopped early, it has every system up to some cost. Times measured on the laptop
  are for trying things out, never for a table.
- A session runs unattended for days, so nothing may end it: whatever goes wrong with a unit of work, in a driver or
  in `run.py`, is recorded as that unit's result (`failed` in the tables) and the next one follows; a value that is
  not a number is an infinite error. A solution over the time limit is not timed again, one over twice the limit is
  stopped, and larger sizes are left out (`> limit`), also untried where the time at the size before, times how much
  more is evolved, is beyond that point. These paths don't show in a smoke session: `test_run.py` has them, with
  drivers that are made up, and a change to them gets its case there.
- Qiskit Dynamics has been unmaintained since October 2025 (last release 0.6.0, repository archived). It is in the
  suite because D4 has it; whether it stays is András's to decide with the first results.

**Where C++QED stands in those benchmarks, and why** (interim, 2027-01-01; epic #118 has the figures, a profile, and an
issue for each cause). It leads where the interaction picture takes a stiff diagonal out of the ODE (the Kerr mode: 6
to 30 times, growing with the size), is 1.5 to 3 times ahead on trajectories of one mode, level on Jaynes–Cummings
trajectories, and behind on several small subsystems (2 to 5 times) and on the master equation elsewhere (1.5 to 4
times). So a general claim of speed does not hold on these numbers; András: without a clear advantage in performance
the papers cannot go to SciPost Physics Codebases (2027-01-01). What comes before the paper is his to decide.
- The kernel of the library is about a fifth of an evaluation. The rest: the ODE stepper's own arithmetic (#111, a
  quarter to a half of a run where the Hamiltonian is cheap), the recycling term of a mode (#110), adding the
  Hermitian conjugate (cppqed-multidiagonal#41), the passes of the picture in Master (#107), a call per slice for the
  terms of small subsystems (#115: 31 ns for three amplitudes), exponentials in the picture (#116), the tries of the
  jump search (#113: a fifth to a third with many jumps, and no more), the order of the integrator (#112).
- **Profile before estimating.** Before the profile the jump search was guessed at 1.5 to 2.5 times and the stepper
  was not on the list; measured, they are 1.25 to 1.5 and the largest single item. The laptop has gprof only: the
  profile was named scopes around the phases, in a scratch copy of the sources.

Known problems:
- The stepwise QJMC algorithm of v2 is **not ported to v3** (decided 2026-12-19); its path is removed (#58).
  Don't reinstate it. `qjmc::Algorithm` has one value.
- Not ported from v2: the histogram of the jumps of an ensemble (`EnsembleLogger`; the outro has every trajectory's
  jumps), and time averaging along a trajectory (#82).
- `quantumdynamics::concatenate` fails with non-constexpr arguments. Concatenate Liouvillians
  manually.
- With a loose `--normTol` a jump is taken early more often than late: 1.4% too many jumps at 1e-2, none at the
  default of 1e-6 (#114). The framework benchmarks count the jumps for this reason.
- Stubs:
  - `compose()` in Hamiltonian.h (interactions across composite boundaries)
  - `broadcastFor`
  - `Placeholder` slicing beyond RANK==2
  - an ensemble initialized from several arrays or by sampling a density operator (one array is the initial
    condition of every trajectory)

## Roadmap: migration from v2, not new features

The target is the C++QED paper (SciPost Physics Codebases, after the cppqed-multidiagonal paper).
`dev/paper/roadmap.md` maps the milestones to what the paper needs, with the decisions D1–D9 (taken
2026-12-19), the phases and their checkpoints; milestone M7 and epic #97 hold what the paper needs beyond M1–M6. Keep it
current when a phase or a decision closes.

1. ~~Interaction-picture propagators through Mode, Qbit~~ (done 2026-12-25), and the particle (2026-12-26).
2. ~~Motional degree of freedom (v2 `Particle`/`ParticleCavity`).~~ Done 2026-12-26 (#63); the design
   principles above have what it settled. Not ported: a wave packet defined in momentum space.
3. ~~Restore autostop, and the ensembles in one process.~~ Done 2026-12-26 (#60, #59).
4. ~~Re-verify the master equation.~~ Done 2026-12-25 (the Bloch test is in `testMaster.cc`).
5. Documentation and tutorials.

Later or under discussion, so **don't start these unasked**:
- renames: acronym casing (#70), `qbit` → `qubit` (#73), and C++QED's side of the library's global names
  (cppqed-multidiagonal#33). All three are decided (2026-12-19), to be applied in one sweep at the freeze
  before the paper's release, not earlier. The structural renames are done.
- compile-time leading subsystem dimensions
- the `OBSERVER` concept unification in Trajectory.h
- HDF5 serialization

## Testing

`ctest --test-dir build` runs everything; CI runs it on every push.
- `tests/unit/` (target `cppqedTests`, Catch2 v3 as in the library, SHA-pinned):
  - dense-matrix checks of the subsystem operators
  - `testSlicing.cc`: slice order, and slicing, broadcasting and `partialTrace` of a view
    with an offset of its own
  - `testDissipation.cc`: the non-Hermitian Hamiltonians of Mode, Qbit and MultiLevel against their jumps and rates
    (#32), thermal equilibrium of both along a trajectory run in memory, the normalization of the
    initial state (#38), and that a step ending in a jump returns its log (#41)
  - `testComposite.cc`: every descriptor a Broadcaster lifts, in a system of three subsystems (#35) and
    for a composite nested in another one (#36), against the leaf applied to slices built by hand; and
    that what is lifted owns its leaf (#37)
  - `testODE.cc`: the relative and the absolute tolerance of the ODE engine, each acting as its own (#31);
    a first step backward, a state that is not finite, and that FSAL steppers are refused (#49); a driven,
    damped oscillator followed to 1000 random instants, where a short interval must leave the trial step
    as it was (#103)
  - `testCompileTime.cc`: what the type system refuses, as `static_assert`s on the constraints, so the file
    passes by compiling (#103, #104): the number of indices of a view, the rank of every term of a
    Hamiltonian, the axes of a Broadcaster and the rank of what it lifts, the rank of what a trajectory is
    made from. A new constraint that users can run into gets its assert here.
  - `testInteractionPicture.cc`: the exact propagator forward and backward, alone and lifted; a term in the
    picture against U(−τ) A U(τ) with dense matrices, for a linear and a quadratic spectrum, on one axis and
    on two; the split of Mode's, Qbit's, MultiLevel's and Particle's Hamiltonian in each picture, each part exactly once (#57, #98);
    and the instant of a jump against −ln(r)/(2κ) (the first random number r from a twin engine), found
    forward only. A new subsystem goes into the test of the split.
  - `testPars.cc`: `Pars` structs can't be copied or moved, and parsing writes into them (#50)
  - `testParticle.cc`: the grids, the algebra of the mode functions, their operators on the grid (e^{inKx}
    raises, on a lower diagonal; the square of the truncated cos is not the truncation of cos²), the
    parameters with a mode function by its name, and the initial states (#63)
  - `testMultiLevel.cc`: the lists of transitions as parameters (read whole, written back, through the option
    parser, into the description; what is malformed is refused), σ_ij and the Hamiltonian against dense
    matrices, the labels of the populations, and what `make` and the coupling refuse (#101)
  - `testSubnormals.cc`: subnormal numbers are flushed to zero from the start, as results and as operands, also
    in a thread started later; switched off, the arithmetic is that of IEEE 754 and the query tells (#105)
  - `testTrajectory.cc`: a log through an archive and back, bit for bit (#95); the multiples of Dt (#96); autostop
    (#60) with a trajectory in closed form: when two lines agree, that a run stops at the line the rule gives, that an
    observer takes the place of autostop and can stop a run, and that an oscillation is not taken for a steady state
  - `testEnsemble.cc` (#59): the density operator of an ensemble against the normalized states; the stream of each
    trajectory, and that it evolves to the last digit as it does alone (the system is shared); an ensemble that owns
    its system, moved; the state through an archive, refused by an ensemble of another size; an initial condition
    from an array; the logs; an ensemble of ensembles against the flat one; an ensemble through `run()`
  - `testHeaders.cc`, compiled twice as two translation units, so a non-inline
    definition in a framework header fails the link (#51). A new framework header is included there. Keep framework headers
    ODR-clean: `inline` or templates only.
- `tests/regression/`: `jc_qjmc` against a stored reference (`compareTrajectory.py`).
  Regenerate the reference only for an intended change of results, and say so in the
  commit message. `continuation.py` emulates a killed job by cutting the files of a finished run, and
  checks that the resubmitted run gives the data lines of an uninterrupted one, and that a run without a
  usable state refuses to continue (#43, #48); it runs for `jc_master` too, and a new trajectory type with
  an executable gets this test (`jc_qjmc_ensemble_continuation` is the one of an ensemble, with `--nTraj 4`).
  `ensemble.py` runs an ensemble and its trajectories one by one with the streams of the mapping, and compares what
  is streamed and the jumps (#59); `autostop.py` runs `jc_master` to its steady state, checks the rule on the output,
  and what a stopped run does when resubmitted (#60). `unknownOptions.py` checks that a misspelt option or a stray
  argument stops the run (#44), and `runControl.py` which streaming mode the options select (#45), the
  digits of `--streamSwitch` (#46), and that every jump is logged underway (#41). A refused run is expected
  to exit with code 1 (#102). `pictures.py` runs an executable in the pictures, also mixed among the
  subsystems, and compares what is streamed and the jumps with the Schrödinger picture, to 1e-7; it runs
  for `jc_qjmc` and `jc_master`, and with `--system` for another system of any number of subsystems:
  `lambda_qjmc`, `particle_cavity_qjmc` and `ca40_cavity_qjmc` (their `--normTol` set tight: the instant of a jump is searched for to that tolerance, which is otherwise
  what limits the agreement of the pictures). `mode_qjmc_subnormals` (a CTest of its own, without Python) checks that the
  intro of a run says that subnormal numbers are flushed (#105).
- Findings ledger: new findings get a GitHub issue; cite `#N` in the test name and the
  commit message. `[!mayfail]` marks a test that documents an open issue, and goes when
  the fix lands.
- `frameworks_models` (CTest, only with `-DCPPQED_FRAMEWORK_BENCHMARKS=ON`; CI has that in the g++-14 Release job):
  every executable of `benchmarks/frameworks/cppqed` writes out what it applies as matrices (`--dumpOperators`), and
  these are compared with the model that the other frameworks are given for the same system (`run.py --models-only`,
  Python alone, half a second). It fails when an element changes its operators or a convention (the sign of a
  detuning, which level is the upper one, a rate), or when an executable and its model in `cases.py` part ways.
  The executables use the trajectories' `make` functions directly (`Benchmark.h`): a change to those signatures has
  to be followed there, which the job that builds them shows.
- `frameworks_session` (CTest, under the same option; `benchmarks/frameworks/test_run.py`, Python alone, seconds): what
  a session does about the time limit, about failures and when it is started again, with made-up drivers and a
  made-up C++QED. When it was written, each rule was broken once to see that its case fails: do the same for a new one.
  CI runs it once more in the job `session-scripts`, on Ubuntu 22.04 with its Python 3.10: that is what the cloud
  machine runs a session with, while the laptop and the other jobs have 3.12 (f-strings may hold more there).

- `tests/physics/` (in the same binary, tag `[physics]`; #52): physics against analytic results.
  - **In every picture.** The deterministic tests loop over `pictures` (`Physics.h`), the composite ones also
    with the subsystems in different pictures: the picture is numerics, and must not show in a result. A
    new test of a system does the same. The ensemble tests run in the default picture, the qubit one in all.
  - A trajectory that is deterministic is compared with a closed formula, to 1e-7: a driven, damped mode
    stays coherent; Rabi oscillations; the vacuum Rabi oscillation at 2|g|√(n+1).
  - An ensemble of trajectories is compared with the master equation, to 5 standard errors: a strongly
    driven, decaying qubit (the regime of the Mollow triplet), a mode going to thermal equilibrium, and
    Jaynes–Cummings with drive, detunings and four jump operators. The last one also as an ensemble in one process
    (#59): what it streams is the average of the same trajectories run one by one, to 1e-12.
  - Taken over from v2's suites (#103, which lists what waits for later phases), all deterministic:
    - `testComposites.cc`: subsystems without coupling evolve as each does alone, at rank 2, 3 and 4; and a
      composite as matrices: Hamiltonian and propagator together against −iH − ½ΣJ†J of Kronecker products
      (`checkPicture`: at the instant where the pictures coincide, and as U⁻¹(K−F)U at other times, also
      negative ones), jumps and rates against J (`matrixOfHamiltonian`, `matrixOfJump`, `onAxis`,
      `freeGenerator`, `factorsOf`), to 1e-13, with couplings lifted over two axes that are adjacent, apart,
      or in descending order
    - a Hamiltonian that depends on time (a mode with a second drive at another frequency); the linear regime
      (a weakly driven qubit as a damped oscillator, Jaynes–Cummings as two coupled ones, `linearRelaxation`);
      the reference itself against the Bose–Einstein distribution
  - A truncated coherent state is an eigenstate of the truncated a except for its top level, which a jump
    empties; jumps in quick succession empty one more level each. So a test that relies on “a jump leaves a
    coherent state as it was” needs several levels above those that matter, or few photons.
  - `Physics.h` has the tools: `sample` and `ensemble` run trajectories in memory, and `MasterEquation`
    integrates the master equation with dense matrices built from the definitions (`lowering`, `kron`),
    independently of the framework's operators, Hamiltonians and Broadcasters. A new subsystem or
    interaction gets an ensemble test against it. When a statistical test is new, run it once with
    several times the trajectories: a real discrepancy grows in units of the standard error.
    The same when its sample changes: of eight sets of 800 streams the Jaynes–Cummings test was beyond 3.8 standard
    errors in two (5.0 in one), through the skewed distribution of ⟨n²⟩ alone, while 6400 and 25600 trajectories
    are at 1.8 and 1.1 (2026-12-26). Don't loosen the bound for such a set: look at how the deviation scales.
  - `testMaster.cc`: every superoperator against JρJ† of its jump (`superoperatorOn`), and Master's
    right-hand side against the Lindblad equation with dense matrices, to 1e-13; its solution against the
    dense reference for the three systems of the ensemble tests, to 1e-7 (measured 1e-10); a resonantly
    driven qubit in the regime of the Mollow triplet against the closed solution of the Bloch equations;
    the steady state of the optical Bloch equations, also as where autostop ends the run (#60); thermal equilibrium;
    the Bloch test (Master, an ensemble, the analytic steady state); and the logged defects of ρ (rounding, or the engine's tolerance
    with a non-unitary propagator). The right-hand side in the interaction picture is checked against
    U⁻¹[L(ρ) − Fρ − ρF†]U⁻† (#30). A new subsystem's superoperators go into the first of these.
    Dephasing as a phase flip, for Qbit and MultiLevel: under Master the coherence between two levels decays
    at 4(γ_i + γ_j) and the populations stay; on a trajectory the populations and the size of every coherence
    stay through the jumps, to rounding; the average of trajectories has Master's polarization.
  - An ensemble of a mode that only decays, in the interaction picture, where nothing is left to the ODE and
    a step runs far past the next jump: the test of the forward-only search for the jump.
  - The Schrödinger equation: Rabi oscillations of closed systems, with the norm conserved.
  - `testLambdaAtom.cc`, the multilevel system and its coupling with a Λ atom (#101):
    - Raman transitions (#103): two drives far from resonance make the two ground states a two-level system
      with the Rabi frequency (|η₀|²+|η₁|²)/|δ|, which is Qbit with the drive η₀η₁*/(iδ) and the detuning
      (|η₀|²−|η₁|²)/δ; a drive and a mode make |0,n⟩ and |1,n+1⟩ one, with the frequency 2|ηg|√(n+1)/|δ|.
      The elimination of the excited state is good to its population, up to 4ε with ε = (|η₀|²+|η₁|²)/δ²: the
      bound is 8ε, and the sharp part is that the deviation halves when δ doubles at the same two-level
      system. The time of such a test goes with 1/ε, so ε is 4e-3.
    - The dark state η₁|0⟩ − η₀|1⟩: a trajectory started in it never jumps; Master arrives at it, as a pure
      state, from level 0.
    - A Λ atom in a driven, lossy cavity near resonance, with every decay and two levels that dephase: an
      ensemble, and Master in every picture, against the dense reference.
    - In `testComposites.cc`: four levels alone as matrices, with two levels Qbit, three levels coupled to
      two modes through lists (the layout of an ion with its motion and a cavity), and a list of one pair
      against `hamiltonian<0,1>`. `Physics.h` has `ketBra`, `levelsHamiltonian` and `levelsJumps` for these.
  - `testParticleMotion.cc`, the particle on its own (#63): the operator of a mode function and the Hamiltonian
    against the definition (Fourier coefficients by quadrature), the streamed moments against dense operators,
    a free wave packet against its closed formulas in every picture (1e-7), and a wave packet in a lattice
    against the evolution with the dense Hamiltonian (`closedEvolution`) and against the oscillation of the
    well at 2√(|V|ω_rec), which the anharmonicity lowers by σ² + x₁²/4 to first order.
  - `testParticleCavity.cc`, the two sides of U₀ a†a |f(x)|² and the scattering terms (#63):
    - with n photons the particle is in a classical lattice of the depth U₀n: the two runs agree to 1e-6
      (the bad-cavity version of this limit needs a κ at which the test would take minutes);
    - a heavy atom moves along a mode function, and the field of a lossy cavity follows: as a source
      (d⟨a⟩/dt = (iδ−κ)⟨a⟩ − iη⟨g(x)⟩ is exact, and ⟨e^{inKx}⟩ of a free Gaussian packet is closed) with
      sin Kx, sin 2Kx, cos Kx and the two running waves, to 5e-3, the deviation going with the square of the
      pump (the recoil); and as a shift of a driven mode, where the reference averages over the classical
      paths of the Wigner function. A reference that takes the mean position alone is off by 4%;
    - an atom at rest (ω_rec = 0) couples two modes: two linear equations at each point of the position
      grid, averaged over where the atom is, to 1e-7. The momentum grid has to hold the kicks: with 32
      points and kicks of 3 the edge showed at 8e-5;
    - a particle in a driven, lossy cavity with every term on a grid of 8 momenta: an ensemble, and Master
      in every picture, against the dense reference.
    - In `testComposites.cc`: the particle alone, a mode and a particle, and two modes and a particle with
      the term of rank 3, as matrices. `Physics.h` has `momentum`, `position`, `multiplicationOperator` and
      `closedEvolution` for these.
    - the driven bad cavity, from the first part of the motion (András, 2026-12-26): a whole oscillation in
      the cavity's lattice would need a κ at which the run takes minutes, so the test fits the rate at which
      the momentum of an atom on the slope of a well grows once the field has built up, from Master and from
      the same atom in the classical lattice of the depth U₀|η/κ|², and compares the two with the force. On
      resonance what the limit leaves out is of the order of (U₀/κ)². **A limit whose full dynamics is too
      long to run can be tested by fitting its beginning.**
    - a heavy atom that moves couples the two running waves of a ring cavity: the reference averages the two
      linear equations of the amplitudes over the classical paths; with the atom at rest it is far off, the
      second mode being on resonance only with the Doppler shift.
  - In `testParticleMotion.cc` also tunnelling between the two wells that V sin²(Kx) has on the ring, at the
    splitting of the two lowest states of the dense Hamiltonian: ⟨x²⟩ goes as sin²(Δt/2).
  - `examples/Ca40InCavity.h`, the ion of v2's script, is compared in `testComposites.cc` with the script's
    formulas typed in once more in v2's conventions (a drive has the other sign there), at small cutoffs, in
    every picture. An example whose system is worth a test has it in a header beside its executable.

Operators are truncated, so compare against the truncated dense result, never against
textbook commutators.

## Style and conventions

- camelCase. Keep established physics abbreviations (`dcomp`, `noInit`). Use `FWD(x)`.
  Use `slv<"label">(v)` for labelled output values.
- Build operators with `quantumoperator::multidiagonal::diagonal(offset, values)` (alias `md`)
  combined by `+`, `*` (composition) and `%` (direct product), as Mode, Qbit and Spin do (library #15;
  spelling #30, library v0.6.0: before, composition was `|` and the direct product `*`). Scalars multiply
  with `*` too. Emplace into `diagonals` only for coefficients that don't factorize over the axes.
- The direct product of states is `psi1 % psi2` too (#94); `*` with a state is only scalar multiplication.
- Doxygen `///` comments. Each file starts with a copyright plus BSL-1.0 line.
- Use physics language in docs and comments ("quanta moved", "phase belongs to the
  diagonal"), not group-theory vocabulary. κ may be set to 1 as the natural unit.
- Be honest about what works. Don't advertise broken features (e.g. autostop) in docs or
  examples.
- Physics facts to keep straight:
  - Generators (a, a†, n, Kerr, two-photon drive, JC coupling, e^{inkx}) are
    multidiagonal.
  - The unitaries they generate (displacement, squeezing) are **not**. The developer
    guide (§7.9) and README state this correctly; keep it that way.
  - A subsystem streams the expectation value of its *lowering* operator as its complex one: ⟨a⟩ for
    Mode, ⟨σ⟩ = ρ₁₀ for Qbit (#39). Keep new subsystems to this, so that phases compare across subsystems.

## Working rules (Wigner Research Centre institutional policy)

- **git, gh, glab:** Claude runs them with András's existing logins and remotes: fetch, pull,
  push, issues, labels, milestones, Project items, and CI runs. Ask first before:
  - force-push or rebases of pushed history
  - adding new remotes
  - changing repository or organization settings
  - deleting issues or other GitHub objects
- **Other network commands** (downloads, configure steps that download) and **package
  installs:** only on explicit request.
- **Out-of-tree files and credentials:** commands that delete or move files outside this
  repo, or that create, change, or reveal keys or tokens (e.g. `gh auth refresh`): show the
  command, explain it, and let András run it.

  Building, testing, and editing inside the repo are fine.
- **Destructive local operations:** ask for confirmation first. This covers `rm -r`,
  `git reset --hard`, and `git clean`.
- **Simulation and research data:** process locally only. No telemetry, and no external
  APIs or services unless explicitly requested.
- **Secrets:** never hardcode them.
- **System safety:** never disable antivirus, firewalls, updates, or the VPN, and never
  change network configuration.
