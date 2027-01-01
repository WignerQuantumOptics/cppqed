# Roadmap: the C++QED paper

The framework paper, the second of the two planned for *SciPost Physics Codebases* (Developer Guide §7.10).
It cites the cppqed-multidiagonal paper (Paper 1) for the operator layer. Written 2026-12-17, while Paper 1
is being finalized.

- **[A]**: András's part (decisions, Overleaf, the journal, installs and host configuration).
- ✔: a checkpoint that must hold before the phase counts as done.
- `#N` is a cppqed issue, `lib#N` a cppqed-multidiagonal issue.
- Tracker: milestones M1–M6 as before, plus **M7 paper**; the paper's epic is #97.

**Status, 2026-12-26:** Phase 0 is decided, and Phases 1, 2 (the master equation) and 3 (the interaction
picture) are done. So are the multilevel system (#101), the one port that the example of the main text waited
for, Phase 5 (the motional degree of freedom, #63) and Phase 4 (ensembles and autostop, #59 and #60), in the
order András set on 2026-12-26. Every port that the paper needs is in; Phase 6 (evidence) is next.

There are no dates here. The order and the dependencies are fixed below; the pace is András's to set
(the organization's *Target date* issue field can carry dates once he does).

## 1. Where things stand

- **Runs:** one executable, `jc_qjmc`: single quantum-jump trajectories of a system of two subsystems, in the
  Schrödinger picture, checked in CI against a stored reference.
- **Doesn't run:** the master equation (it doesn't compile), exact propagators and the interaction picture,
  ensembles within a process, autostop, the stepwise algorithm, the motional degree of freedom, and any
  system of three subsystems (#35).
- **Evidence:** unit tests of the operators and of slicing, and one regression test. There is no physics test
  against an analytic result and no benchmark against another framework. Kernel-level performance is
  measured in the library and belongs to Paper 1.
- **Tracker:** 65 open issues on 2026-12-17 before this roadmap, 4 added with it.

## 2. What the paper has to show

Three things fix the requirements.

1. **The paper's own claims** (Developer Guide §7.10): production runs on clusters; a functional C++20 design
   that keeps compile-time resolution of the tensor-product structure; the master equation through the
   state-vector code; the interaction picture with the continuous reset; ensembles with independent random
   streams; the motional degree of freedom with exact kinetic propagation; `run()` with checkpointing,
   continuation and autostop.
2. **What Paper 1 says of C++QED** (its Sec. 6): quantum-jump trajectories, the master equation and
   ensembles; a `Broadcaster` per term; trajectories that own the interaction picture and update the
   coefficients of a term before applying it; a master equation that reuses the state-vector Hamiltonians.
   Paper 1 states the design. Paper 2 has to state it of code that runs.
3. **The journal's acceptance criteria**, all six required (https://scipost.org/SciPostPhysCodeb/about, read
   2026-12-17): benchmarking tests; at least one example application presented in detail; high-level
   programming standards throughout the source; a userguide that puts the software in context and shows
   what it adds to existing software; a demonstrable need in the community; complete documentation,
   including downloading, installing and running.

| The paper says, or the journal requires | What has to exist | Tracked in |
|---|---|---|
| Trajectories give correct physics | the S1/S2 fixes, physics tests against analytic results | M1: #32, #33, #31, #38, #52 |
| Unattended runs on clusters: checkpoints, continuation, output that documents itself | robust run control, bit-exact continuation | M1: epic #17 (#43–#50), #95, #96 |
| Composite systems of any number of subsystems | the `Broadcaster` fixes | M1: #35, #36, #37 |
| The master equation reuses the state-vector code | Master ported and verified | M2: epic #15 (#26–#29) |
| The interaction picture with the continuous reset | propagators, the picture form of the terms, the end-to-end measurement | M3: epic #18 (#57, #98, #30, #91) |
| Ensembles with independent random streams | `makeEnsemble`, the stream fix | M4: #59 |
| Autostop | | M4: #60 |
| Motional degree of freedom, exact kinetic propagation | | M5: #63 |
| Criterion: benchmarking tests | framework benchmarks against three frameworks (D4), in the repository | M7: #80, #53, #56; M3: #91 |
| Criterion: an example application in detail | the ion in a trap and a cavity, in detail, and two more examples in an appendix (D3); the multilevel system for the ion | M7: #99, #101 |
| Criterion: programming standards throughout the source | no dead code, no stubs, the remaining defects | M7: #54, #62, #55, #61 |
| Criterion: complete documentation | install, run, tutorials, API | M6: #64 |
| Criteria: context, added value, need | the manuscript: v2, QuTiP, QuantumOptics.jl, Qiskit Dynamics; the cluster niche; physics published with v2 | manuscript |

How the journal handles the code (same page):
- The accepted source release is hosted on the journal's own git platform and gets a DOI of its own. A citation
  carries both DOIs, the userguide's and the code release's. A Zenodo DOI is therefore optional (#100).
- The license must comply with the Open Source Definition. BSL-1.0 is OSI-approved, but it wasn't among the
  licenses the page names, and the page says others are considered on request. **Paper 1 meets this question
  first**: check the page and, if needed, ask the editorial administration with its submission. The answer
  holds for this paper.
- Later versions: small fixes go into the repository without a new DOI. A new release without a new
  userguide gets a short refereeing and a new code DOI.

## 3. Scope

**In:** everything in the table above. That is M1–M6 as they stand, plus M7, which since D3 includes the
multilevel system (#101).

**To be placed [A]:** the port to the library's `std::mdspan` views (#20, #75–#78). Since D10 the library that
Paper 1 describes has them, and with D6 C++QED has to be on that library by the freeze, so the port can no longer
stay unscheduled. Where it goes among the phases is not decided.

**Not on the path.** These stay unscheduled, and the paper's outlook mentions them at most:
GPUs, HDF5 (#67), the `OBSERVER` unification (#66), compile-time leading
dimensions (#65), steady-state solvers (#83), spectra (#84), Master integrators that preserve positivity
(#85), the numpy bridge (#86), time averaging (#82), the PRNG study (#81), and the pull-request workflow
(#88).

## 4. Phases

The phases follow the milestones, then evidence, freeze and release, and submission. What depends on what:

- M2 (Master) and M3 (propagators) each need the S1/S2 fixes of M1, and not each other. Only #30 needs both.
- M5 (motional degree of freedom) needs #57 and #98 of M3, and #35 and #36 of M1 for three subsystems.
- The Bloch test (#29, M2) and the convergence test need an ensemble average (#59, M4).
- Benchmarks: trajectories after M1 and #56, Master after M2, the interaction picture after M3.
- The manuscript's sections on concepts need none of this (Phase 8).

The longest chain is M1 → #57 → #98 → #63, so the propagators can start as soon as the S1/S2 items of M1 are
closed.

### Phase 0: Decisions [A] — decided 2026-12-19

- **D1. Authors and acknowledgements.** András alone, as for Paper 1, with Claude's assistance acknowledged.
- **D2. The motional degree of freedom is in the first submission.**
- **D3. Three example applications** (#99), the first in the main text, the other two in an appendix:
  1. a moving multilevel ion in a trap, coupled to a cavity, in detail. It is the most interesting one, and
     the one relevant to experimentalists (v2's ⁴⁰Ca⁺ script: eight levels, a phonon mode for the harmonic
     motion, and a cavity mode). It needs the multilevel system and its coupling ported from v2 (#101, done
     2026-12-26), and three subsystems (#35, #36). The motion is a mode: this example doesn't need the
     motional degree of freedom of D2;
  2. appendix: the photon-blockade breakdown of the driven Jaynes–Cummings model (single trajectories, an
     ensemble, the master equation at a small cutoff, a parameter sweep as a job array);
  3. appendix: a cavity with moving atoms.
- **D4. Benchmarks against QuTiP, QuantumOptics.jl and Qiskit Dynamics**, all three (#80): time to solution at
  equal accuracy against the dimension of the Hilbert space, on the two machines of Paper 1. Paper 1 says its
  comparison "is one of formats […] and not one of frameworks", so this paper is where frameworks are
  compared. The three have to be installed on the benchmark machine **[A]**.
- **D5. The stepwise algorithm is left out of v3.** Its broken path is removed (#58).
- **D6. All three renames:** `qbit` → `qubit` (#73), acronym casing (#70), and the library's names in the
  global namespace (lib#33: `dcomp`, `FWD`, …). C++QED's are applied together at the freeze (Phase 7). lib#33
  changes names that Paper 1's listings use, so it has to land in the library before Paper 1 is submitted.
- **D7. The paper's release is 3.1.0** (tag `v3.1.0`, #100). The tag `3.0.0` of 2022 stays where it is.
- **D8. `SliceIterator.h` stays in C++QED** (#24, closed).
- **D9. The manuscript is on Overleaf.** András starts the project and clones it next to Paper 1's; it starts
  from Paper 1's set-up (SciPost class, zref-clever, minted).
- **D10. Paper 1 describes the library with `std::mdspan` views** (decided 2026-12-30; library pull request
  lib#40, reversing lib#14). C++26 is not required: the library stays C++23, with the Kokkos reference
  implementation of `mdspan` unless the standard library has it with `submdspan`. Static dimensions are mentioned
  in Paper 1 as a possibility only, with the caveat that they are not expected to change the kernels; #65 stays
  off the path. For C++QED this makes the port of its views and slicing (#76–#78) something to place (Sec. 3),
  and brings one more source dependency for offline builds (`FETCHCONTENT_SOURCE_DIR_MDSPAN`).

### Phase 1: Correct trajectories, robust runs (M1) — done 2026-12-20

1. ~~S1: #32 (H_eff misses the identity term), #43 (continuation restarts from t = 0).~~ Done 2026-12-19,
   together with #33, #40 and #48, which the two fixes needed.
2. ~~S2: #31, #35, #36, #44.~~ Done 2026-12-19. With #31 the tolerances act as documented, so every result
   changed within the old tolerance, and the `jc_qjmc` reference was regenerated.
3. S3 and S4: ~~#37–#39, #41, #45–#47, #49, #50~~, and #102, found on the way (done 2026-12-19). With #39 the
   qubit's polarization is ⟨σ⟩, the conjugate of what it was, so the `jc_qjmc` reference was regenerated again.
   Bit-exact continuation followed (#95, #96): a run stopped and continued gives the data lines and the final
   log of a run never stopped.
4. ~~The physics tests (#52): Mode (coherent state, thermal state), Qbit (Rabi oscillations), Jaynes–Cummings
   (vacuum Rabi splitting), the random streams.~~ Done 2026-12-20, in `tests/physics/`: deterministic
   trajectories against closed formulas, and ensembles against the master equation with dense matrices.
   The latter is the reference that Master itself will be tested against in Phase 2.
   #103 lists the tests of the two v2 suites that v3 lacks, by the phase that each needs; eight of them can
   run already.

✔ No S1–S3 issue of M1 is open. The physics tests of Mode, Qbit and Jaynes–Cummings pass in CI. A run killed
and resubmitted gives the same output as an uninterrupted one. All three hold.

### Phase 2: The master equation (M2)

Done 2026-12-25.

1. ~~#26: port `Master.h` to the `(ha, li, ev[, ex])` interface of the trajectories.~~ Ported to
   `(ha, li, ev)`, without a propagator, like the trajectories (the propagator is Phase 3, #30). `Schrödinger.h`
   as well. `examples/jc_master.cc` is the Jaynes–Cummings example under the master equation; it continues
   from its state file bit for bit.
2. ~~#27, #28: the two known defects.~~ With either put back, the tests fail.
3. ~~#29: the Bloch test (Master, trajectory ensemble, analytic steady state).~~ Master agrees with the dense
   reference of Phase 1 to 1e-10 for a driven qubit, a thermal mode and Jaynes–Cummings with four jump
   operators; with the closed solution of the resonant Bloch equations in the regime of the Mollow triplet;
   and with the analytic steady state. An ensemble of 2000 trajectories follows it within 2 standard errors.

✔ The Bloch test passes. Trace and Hermiticity are tested: what each step leaves of the two defects is logged
before it is removed, and is rounding. README and guide no longer call Master unusable. All three hold.

### Phase 3: The interaction picture (M3)

Done 2026-12-26.

1. ~~#57: the `UnaryDiagonalPropagator` bodies, a composite carrying several propagators, the trajectory's
   hook, the reset after every step.~~ A propagator is defined by its spectrum; a composite has the Hana
   tuple of its subsystems' propagators, each lifted by its Broadcaster; all three trajectory types apply it
   and reset the picture after every step. A subsystem's `make` returns the propagator with the Hamiltonian
   that is in its picture, and the picture is an option of each subsystem (`IP`, `UIP`, `Sch`).
   - The trajectory's search for the instant of a jump had to change: with a propagator that is not unitary
     it can only go forward in time, from the state before the step.
   - The stepwise algorithm is removed with this (#58, D5): its code shared the signature that changed.
2. ~~#98: the picture form of the Hamiltonian terms, as `(coefficients, frequencies)` pairs.~~
   `InteractionPictureTerm`, made from a term of the Schrödinger picture and the spectra by one generic
   function, for linear and other spectra. Mode, Qbit and the Jaynes–Cummings coupling use it.
3. ~~#30: Master with a non-unitary U.~~ Neither of the two options: the superoperators stay those of the
   Schrödinger picture, and Master takes ρ there and back around them, elementwise, since U is diagonal. So a
   subsystem writes its superoperators once, as it writes its jumps.
4. ~~#91: what the picture brings end to end, at equal accuracy.~~ `benchmarks/picture/` has the driver, the
   sessions and their tables: steps and evaluations of the right-hand side, the time of an evaluation in each
   picture, and from the two the wall time, measured on the cloud machine (2026-12-25; a session of its own,
   carried there as a bundle, since `bench` is off).
   - In the Schrödinger picture the cost grows with the cutoff, in the interaction picture it doesn't: a
     driven mode takes 35 times fewer evaluations at a cutoff of 1024, a mode that only decays hundreds of
     times fewer, a far-detuned Jaynes–Cummings system up to 8 times.
   - An evaluation costs 1.2 to 1.4 times as much in a picture, so in wall time the driven mode is 35 times
     faster at a cutoff of 1024, and 1.3 times at 32.
   - It is not always a gain. A small system driven as strongly as it is detuned is up to 2.7 times slower
     in the interaction picture at a tight accuracy; and under the master equation the decay in the
     propagator makes it 3.1 to 3.6 times slower on resonance, so there the default is the unitary part.
     **For the paper:** "numerically essential" holds for large cutoffs and for decay, the regime the
     framework is for, and the manuscript should say where it doesn't hold. The picture is an option for
     that reason.
   - Two findings came out of the timing: subnormal numbers slow an evaluation, by an amount that depends on
     the processor (#105: flushed to zero in every executable since 2026-12-26, which is what the wall times
     quoted here hold for), and the master equation's transformation of ρ around the jump terms
     costs a third of an evaluation, which can be avoided for the usual jumps (#107). The paper's figures
     are to be measured again at the freeze, on both machines (#80).

✔ `jc_qjmc` with and without the picture agrees within the ODE tolerance: to 5e-9 at a tolerance of 1e-10,
with the same jumps, and `jc_master` to 9e-12 (`tests/regression/pictures.py`, in CI). The results of #91 are
in the repository. Both hold.

### Phase 4: Ensembles and autostop (M4)

Done 2026-12-26.

~~#59 (if not done in Phase 2) and #60.~~
- An ensemble in one process (`--nTraj`) is trajectories evolved one after the other, which share the system.
  It streams the expectation values in the density operator of the ensemble, formed from the normalized
  states at each output: N·dim² operations, so it is for systems whose density operator fits in memory. The
  job array of single trajectories stays the path for large systems, and the two give the same trajectories:
  trajectory i of the run `--prngStream p` takes the stream p·nTraj + i, which is the one mapping of ordinals
  to streams that #59 asked for.
- Averaging is one free function, `addToAverage`, in place of v2's traits class; an ensemble of ensembles is
  averaged through it like a flat one.
- Autostop compares a streamed line with each of the N lines before it, value by value over the labelled
  tuple, a complex value as a complex number. v2 compared with the average of the window, which an oscillating
  value passes through twice a period; the whole window is compared instead.
- `run()` takes one observer or none; without one the parameters decide on autostop.
- Not ported: the histogram of the jumps of an ensemble (the outro has the jumps of every trajectory). Left
  for later: Xoshiro256++ as the engine of a trajectory (#109), and time averaging along a trajectory (#82), which
  would be an observer that also streams (#66).
- **For the paper:** the convergence of an ensemble to the master equation with 1/√N can now be run in one
  process (the convergence test among the dependencies above waited for this).

✔ An ensemble converges to the master equation's result (a test of #52): the Jaynes–Cummings ensemble of 800
trajectories, in one process, is 1.8 standard errors from the dense reference at most, and equals the average
of its trajectories run one by one to 1e-14. (With 6400 and 25600 trajectories the largest deviation is 1.8
and 1.1 standard errors; a set of 800 can be at 5 through the skewed distribution of ⟨n²⟩ alone.) Autostop has
tests (the rule, a run of the master equation that stops in its steady state, an oscillation that doesn't
stop it), and `run()` needs no explicit `observerNoOp`. Both hold.

### Phase 5: The motional degree of freedom (M5)

Done 2026-12-26.

~~#63: the operators (`e^{inKx}` as a single diagonal, `cos` and `sin` from it by composition), the kinetic
propagator, the initial conditions, and the particle–cavity interactions.~~ The particle is in momentum space,
with the kinetic energy in its exact propagator: the first quadratic spectrum in a subsystem.
- Mode functions are finite Fourier series with the algebra of functions, which replaces v2's table of
  compositions and has no restriction to equal wavenumbers. The open question of #63 is decided by it: the
  square of the truncated `cos` is not the truncation of `cos²` (¼ instead of ½ at the edge of the grid), and
  a Hamiltonian means the function, as v2's did.
- The particle–cavity interactions are three terms: the dispersive coupling, the scattering from a pump into
  a mode, and the scattering between two modes (rank 3). Two things differ from v2, both deliberately: the
  dispersive coupling has the constant part of `|f(x)|²`, and in the scattering the photon of the mode goes
  with the conjugate of its mode function in every configuration.
- Physics tests: free propagation in every picture (1e-7); oscillation in a lattice against the dense
  evolution and against the frequency of the well; a cavity with n photons as a lattice of the depth U₀n; a
  heavy atom that the field of a lossy cavity follows, with sin Kx, sin 2Kx, cos Kx and the two running waves;
  an atom at rest coupling two modes; an ensemble and Master against the dense master equation.
- All of v2's tests of the particle are in (#103), tunnelling and the ring cavity with a moving atom too, and
  the driven bad cavity through a fit of the first part of the motion. **For the paper:** the
  benchmark of the interaction picture can now get its case with a quadratic spectrum (#91's note, #80).

✔ A particle-in-cavity executable is in `examples/` (`particle_cavity_qjmc.cc`), with its tests. Holds.

### Phase 6: Evidence (M7)

1. #56 first: the offsets cache is rebuilt on every call today, which would be measured into every number.
2. Benchmarks kept in the repository the way the library keeps them: a driver, the raw results of each
   session, and a script that generates the paper's tables from them (#80, #53), against the three
   frameworks of D4. The trajectory cases can start after Phase 1, Master after Phase 2, the picture after
   Phase 3.
   - **The suite is written (2026-12-26), in `benchmarks/frameworks/`, and no session has run yet.** Its README has
     the method: the time of a solution at equal *accuracy* (every published comparison found gives the frameworks
     equal tolerances instead), for the master equation and for trajectories, whose tolerance is found on single
     trajectories, each against itself at a tight one (at first on the evolution between two jumps, which was a
     mistake: below); seven systems, among them the two time-evolution cases of QuantumOptics.jl's own
     benchmarks at their parameters; every framework's operators compared with C++QED's, element by element,
     before anything is timed.
   - `bench` is off until the new year, so the first sessions are on the cloud machine: `session.sh` installs the
     three frameworks there, builds, measures and packs. A smoke session comes first. On the laptop it passed
     with QuTiP and Qiskit Dynamics (2026-12-26): their operators are C++QED's, and their solutions the
     reference's, in every system. On the cloud machine it passed with all three (2026-12-29, 767 units of work,
     none failed), which was the first run of the QuantumOptics.jl driver. The session that measures is next.
   - **D4 needs a look:** Qiskit Dynamics was archived in October 2025 (last release 0.6.0, pinned to qiskit 1.3).
     It still installs, and is in the suite. Whether the paper compares with a framework that is no longer
     maintained, or with a maintained one in its place (dynamiqs and QuantumToolbox.jl are the active ones of its
     kind), is to decide with the first results **[A]**.
     - A survey of 2026-12-29 (`reports/Open quantum dynamics framework landscape.md`, untracked) found no stated
       reason for the archival: IBM ended pulse-level control, Qiskit 2.0 removed `qiskit.pulse`, and the one
       maintainer pinned Qiskit instead of following it. It found no code that does what C++QED does, and no
       published comparison that quotes the time at an accuracy reached. Its advice for the set: QuTiP 5,
       QuantumToolbox.jl, QuantumOptics.jl on its matrix and its lazy path, and dynamiqs in double precision in
       place of Qiskit Dynamics.
     - András, 2026-12-29: the suite runs as it is first; the circle of frameworks is extended afterwards. That
       session (QuTiP, QuantumOptics.jl, Qiskit Dynamics) runs on the cloud machine since that day.
     - 2026-12-30: dynamiqs and QuantumToolbox.jl are in the suite, for a session of their own on a second
       machine while the first one runs. dynamiqs is tried on the laptop (in double precision, and with an
       absolute tolerance below the relative one: with its default of equal ones its trajectories were wrong at
       loose tolerances); the QuantumToolbox.jl driver is written from the sources and reviewed, and has its
       first run on that machine. Sessions on two machines compare through C++QED, which is in both.
     - **2026-12-30: the first session is given up, and the suite is to be run from the start, all five
       frameworks in one session** (András: “create it completely fresh”). Its interim results after a night
       showed two mistakes of the method. The tolerance of trajectories came from the evolution between two
       jumps, where C++QED is far more accurate than a whole trajectory of its: it ran at 1e-2 beside the others
       at 1e-5 or 1e-6, and its averages were off by up to 16 standard errors. It now comes from single
       trajectories (values and number of jumps against the same trajectory at 1e-9; the median of three). And
       operators were compared with an absolute tolerance, which refused every model of the Kerr mode at cutoffs
       from 256 on; it is relative now, and a smoke session compares the models at the largest sizes too.
     - 2026-12-30, evening: the smoke session of the new suite passed on the cloud machine with all five
       frameworks (1640 units of work, none failed), QuantumToolbox.jl on its first run. Its timing samples showed
       that a short run of C++QED, a process of its own, starts on a core at a low clock frequency there (up to
       1.65 times slower than the same run on a core that is at speed, which is where the other frameworks are
       timed): the executables now keep the core busy for 50 ms before they start their clock. The session that
       measures is next.
     - **2027-01-01, interim, two days into the session that measures** (#80 has the table): a clear advantage
       on the Kerr mode, where the interaction picture removes a stiff diagonal (6 to 30 times, growing with the
       size); 1.5 to 3 times on trajectories of one mode; level on Jaynes–Cummings trajectories; behind on several
       small subsystems and on the master equation elsewhere. András: without a clear advantage in performance
       the papers cannot go to the journal. A profile the same day gave the causes, each with an issue under the
       epic #118 (#110 to #117, cppqed-multidiagonal#41). **Open [A]:** which of them come before the paper, and
       what the paper claims about speed; and a benchmark system in the regime the interaction picture is for (a
       detuning scanned at a fixed size).
   - Left for later: Hamiltonians that depend on time, the ion of the main text as a benchmark system, memory.
3. The three example applications of D3, with the scripts for their figures (#99). The ion, which the main
   text presents, has its multilevel system since 2026-12-26 (#101): the number of levels in the type, and
   the driven, decaying and mode-coupled transitions as lists given at run time. `examples/lambda_qjmc.cc`, a
   three-level atom in a cavity, is the first executable with it, and `examples/ca40_cavity_qjmc.cc` is the
   ion itself, ported from v2's script (2026-12-26): eight levels, the phonons of the motion, and a cavity
   mode. A test compares its system with the script's formulas. What the paper shows with it, and with what
   parameters, is to decide.

✔ Every number and figure of the manuscript is generated from results in the repository.

### Phase 7: Freeze and release (M6, M7)

1. The renames of D6 (#73, #70, and what lib#33 changes on C++QED's side). Pin a released cppqed-multidiagonal.
2. #54 (dead v2 code), #62 (each stub implemented or removed), #55, #61. (#58, the stepwise algorithm, went
   in Phase 3.)
3. Documentation (#64): installing and running, tried on a clean machine; tutorials; the API. README's
   Status section and the guide's §7 rewritten to what is true then.
4. The release (#100): 3.1.0 (D7), tag `v3.1.0`, `CITATION.cff`.

✔ A fresh clone builds, passes `ctest` and runs the paper's examples from the README alone. No S1–S3 issue is
open. The release contains nothing that doesn't compile or isn't tested.

### Phase 8: The manuscript (in parallel, from now)

The paper describes concepts; the API documentation describes the software. So most sections don't wait for
the code.

1. **Once the Overleaf project exists (D9):** the skeleton, each section with its intent as a comment (as
   Paper 1 started), the bibliography from Paper 1's.
2. **Any time:** the sections on concepts.
   - Introduction: the niche (one executable per system, thousands of tasks), v1 and v2, what v3 changes.
   - Methods: the adaptive quantum-jump algorithm, the master equation through the state-vector code, the
     interaction picture with the continuous reset.
   - Design: the structure resolved at compile time, a subsystem as a tuple of functions, Hamiltonians as
     compile-time sequences, the `Broadcaster`, the lazy density operator. Cite Paper 1 for the operators
     instead of repeating it.
   - Running: `run()`, parameters, checkpoints and continuation, output files, ensembles and random streams,
     job arrays.
   - Elements: mode, qubit, spin, particle; the interactions.
3. **After Phase 6:** verification, benchmarks, the example applications.
4. **Last:** the abstract, the numbers in the introduction, the relation to other frameworks, the outlook.

### Phase 9: Submission [A]

1. Paper 1 is at least on arXiv, so that it can be cited.
2. arXiv, then the journal, as for Paper 1.
3. Refereeing: fixes go through issues as usual; the accepted release is the one the journal hosts.

## 5. Risks

- ~~**The motional degree of freedom is the long pole.**~~ It is in (2026-12-26), and so is Phase 4: no port is
  left. The long items are now the benchmarks against three frameworks and the examples.
- **D3 and D4 widen the path.** The example of the main text, the ion, brought the multilevel system (#101,
  done 2026-12-26), and a third framework to benchmark against means a third set of equivalent models to set up
  and check.
- **The framework benchmarks may not flatter.** Paper 1 found the format "not a large speed-up for every
  application". If the comparison with QuTiP and QuantumOptics.jl is close, the case rests on the workflow:
  runs that are checkpointed, resumable and reproducible on a cluster. Phase 1's robustness items carry that
  case, so they are not optional.
- **Paper 1's refereeing may change the library's interface.** The freeze pins a released library version,
  and the listings follow that version.
