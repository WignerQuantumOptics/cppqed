# Roadmap: the C++QED paper

The framework paper, the second of the two planned for *SciPost Physics Codebases* (Developer Guide §7.10).
It cites the cppqed-multidiagonal paper (Paper 1) for the operator layer. Written 2026-12-17, while Paper 1
is being finalized.

- **[A]**: András's part (decisions, Overleaf, the journal, installs and host configuration).
- ✔: a checkpoint that must hold before the phase counts as done.
- `#N` is a cppqed issue, `lib#N` a cppqed-multidiagonal issue.
- Tracker: milestones M1–M6 as before, plus **M7 paper**; the paper's epic is #97.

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
| Criterion: benchmarking tests | framework benchmarks in the repository | M7: #80, #53, #56; M3: #91 |
| Criterion: an example application in detail | example executables | M7: #99 |
| Criterion: programming standards throughout the source | no dead code, no stubs, the remaining defects | M7: #54, #62, #55, #61 |
| Criterion: complete documentation | install, run, tutorials, API | M6: #64 |
| Criteria: context, added value, need | the manuscript: v2, QuTiP, QuantumOptics.jl; the cluster niche; physics published with v2 | manuscript |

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

**In:** everything in the table above. That is M1–M6 as they stand, plus M7.

**Not on the path.** These stay unscheduled, and the paper's outlook mentions them at most:
`std::mdspan` (#20, #75–#79), GPUs, HDF5 (#67), the `OBSERVER` unification (#66), compile-time leading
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

### Phase 0: Decisions [A]

None of these blocks Phases 1 and 2. Each has a recommendation, and the recorded intent where there is one.

- **D1. Authors and acknowledgements.** Paper 1 has a sole author and acknowledges AI assistance. The v2 papers
  had co-authors, and some build files still carry a v2 co-author's copyright line.
- **D2. Is the motional degree of freedom in the first submission?** Recorded intent: yes (§7.10).
  Recommendation: keep it. It is where the interaction picture matters most (a quadratic spectrum), and
  Paper 1's introduction leans on it. It is also the largest single item on the path (Phase 5).
- **D3. The example application presented in detail.** Recommendation: the photon-blockade breakdown of the
  driven Jaynes–Cummings model. It is physics published with v2 (README), and it needs single trajectories,
  an ensemble, the master equation at a small cutoff, and a parameter sweep as a job array: every part of
  the framework except the particle. A particle in a cavity as a second, shorter example (#99).
- **D4. Benchmarks: against what, and where.** Recorded: QuTiP and QuantumOptics.jl (#80). Recommendation:
  time to solution at equal accuracy against the dimension of the Hilbert space, for a single trajectory,
  an ensemble and the master equation, on the two machines of Paper 1. Paper 1 says its comparison "is one
  of formats […] and not one of frameworks", so this paper is where frameworks are compared. QuTiP and Julia
  have to be installed on the benchmark machine **[A]**.
- **D5. The stepwise algorithm (#58): port it, or leave it out of v3.** Recommendation: decide after #57. If it
  isn't ported, remove the broken path before the release.
- **D6. Renames visible to users, before the listings are written.** `qbit` → `qubit` (#73), acronym casing
  (#70), and the library's names in the global namespace (lib#33: `dcomp`, `FWD`, …), which C++QED's code
  and the paper's listings use throughout. After publication a rename breaks the paper's listings.
  Recommendation: decide the three together and apply them at the freeze (Phase 7).
- **D7. The version and tag of the paper's release** (#100). The tag `3.0.0` has existed since 2022-04-05, on
  a prototype commit, without a GitHub release. Recommendation: rename it to `3.0.0-prototype` (this
  rewrites a pushed tag, so it needs András's OK) and release the paper's version as `v3.0.0`. Otherwise
  the paper's release is `v3.1.0`.
- **D8. Where `SliceIterator.h` lives** (#24). Paper 1 describes slicing as C++QED's. Recommendation: close
  #24 with "stays in C++QED".
- **D9. The manuscript's home.** A new Overleaf project **[A]**, cloned next to Paper 1's, starting from Paper
  1's set-up (SciPost class, zref-clever, minted).

### Phase 1: Correct trajectories, robust runs (M1)

1. S1: #32 (H_eff misses the identity term), #43 (continuation restarts from t = 0).
2. S2: #31, #33, #35, #36, #44.
3. S3 and S4: #37, #38, #45–#50, #39–#41; bit-exact continuation (#95, #96).
4. The physics tests grow with each fix (#52): Mode (coherent state, thermal state), Qbit (Rabi
   oscillations), Jaynes–Cummings (vacuum Rabi splitting), the random streams.

✔ No S1–S3 issue of M1 is open. The physics tests of Mode, Qbit and Jaynes–Cummings pass in CI. A run killed
and resubmitted gives the same output as an uninterrupted one.

### Phase 2: The master equation (M2)

1. #26: port `Master.h` to the `(ha, li, ev[, ex])` interface of the trajectories.
2. #27, #28: the two known defects.
3. #29: the Bloch test (Master, trajectory ensemble, analytic steady state). It needs an ensemble average:
   bring #59 forward from M4, or average independent runs in post-processing, as cluster runs do.

✔ The Bloch test passes. Trace and Hermiticity are tested. README and guide no longer call Master unusable.

### Phase 3: The interaction picture (M3)

1. #57: the `UnaryDiagonalPropagator` bodies, a composite carrying several propagators, the trajectory's hook,
   the reset after every step.
2. #98: the picture form of the Hamiltonian terms, as `(coefficients, frequencies)` pairs. This was not in
   the tracker: #57 covers the propagators, not the terms left in the ODE.
3. #30: Master with a non-unitary U (the picture factors in the superoperators, or the unitary part only).
4. #91: what the picture brings end to end, in steps, evaluations and run time at fixed accuracy. This is the
   evidence for the paper's claim that the method is numerically essential.
5. #58, as D5 decides.

✔ `jc_qjmc` with and without the picture agrees within the ODE tolerance. The results of #91 are in the
repository.

### Phase 4: Ensembles and autostop (M4)

#59 (if not done in Phase 2) and #60.

✔ An ensemble converges to the master equation's result (a test of #52). Autostop has a test, and `run()`
needs no explicit `observerNoOp`.

### Phase 5: The motional degree of freedom (M5)

#63: the operators (`e^{inKx}` as a single diagonal, `cos` and `sin` from it by composition), the kinetic
propagator, the initial conditions, and the particle–cavity interactions. It needs #57 and #98 (the
quadratic spectrum), and #35 and #36 for a particle with two modes. Physics tests: free propagation of a
wave packet (interaction against Schrödinger picture), oscillation in a lattice potential.

✔ A particle-in-cavity executable is in `examples/`, with its tests.

### Phase 6: Evidence (M7)

1. #56 first: the offsets cache is rebuilt on every call today, which would be measured into every number.
2. Benchmarks kept in the repository the way the library keeps them: a driver, the raw results of each
   session, and a script that generates the paper's tables from them (#80, #53). The trajectory cases can
   start after Phase 1, Master after Phase 2, the picture after Phase 3.
3. The example applications of D3, with the scripts for their figures (#99).

✔ Every number and figure of the manuscript is generated from results in the repository.

### Phase 7: Freeze and release (M6, M7)

1. The renames of D6. Pin a released cppqed-multidiagonal.
2. #54 (dead v2 code), #62 (each stub implemented or removed), #55, #61, #24.
3. Documentation (#64): installing and running, tried on a clean machine; tutorials; the API. README's
   Status section and the guide's §7 rewritten to what is true then.
4. The release (#100): version, tag, `CITATION.cff`.

✔ A fresh clone builds, passes `ctest` and runs the paper's examples from the README alone. No S1–S3 issue is
open. The release contains nothing that doesn't compile or isn't tested.

### Phase 8: The manuscript (in parallel, from now)

The paper describes concepts; the API documentation describes the software. So most sections don't wait for
the code.

1. **Now:** the skeleton, each section with its intent as a comment (as Paper 1 started), the bibliography
   from Paper 1's.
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

- **The motional degree of freedom is the long pole.** If it slips, D2 is the question to reopen: a first
  submission without it loses the quadratic-spectrum case and the particle-in-cavity example.
- **The framework benchmarks may not flatter.** Paper 1 found the format "not a large speed-up for every
  application". If the comparison with QuTiP and QuantumOptics.jl is close, the case rests on the workflow:
  runs that are checkpointed, resumable and reproducible on a cluster. Phase 1's robustness items carry that
  case, so they are not optional.
- **Paper 1's refereeing may change the library's interface.** The freeze pins a released library version,
  and the listings follow that version.
