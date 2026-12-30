# C++QED against other frameworks, at equal accuracy

How long does C++QED take for a problem that QuTiP, QuantumOptics.jl, QuantumToolbox.jl, dynamiqs or Qiskit Dynamics
solves as well, when all of them are asked for the same accuracy, and how does that change with the dimension of
the Hilbert space? This
directory has the suite that measures it ([#80](https://github.com/WignerQuantumOptics/cppqed/issues/80)): the
systems, a driver for each framework, the script that runs a session, and the script that makes the tables.

**State, 2026-12-30.** There are no results yet. The session that measures all five frameworks is running on the
cloud machine since the evening of 2026-12-30 (C++QED at 6838880a), after its smoke session passed there; after two
hours it had 1276 units of work, none failed, every model agreeing at every size. A first session, of C++QED against QuTiP, QuantumOptics.jl and Qiskit Dynamics, ran
on the cloud machine from 2026-12-29 (C++QED at e96ef4bf). What it had after a night (2032 units of work) showed two
mistakes of the method, and it was given up for them:
- **Its times of trajectories were not at equal accuracy.** The tolerance of trajectories was taken from the
  evolution between two jumps, where C++QED is far more accurate than a whole trajectory of its: for the tighter
  accuracy it ran at a tolerance of 1e-2 beside the others at 1e-5 or 1e-6. The tolerance is now found on single
  trajectories ("Equal accuracy" has both, with the figures).
- **The Kerr mode had C++QED alone at cutoffs of 256, 512 and 1024.** Operators were compared with an absolute
  tolerance, and a Kerr term at a cutoff of 1024 has elements of 5e5, whose rounding is 6e-11: the models of all
  three frameworks were refused there, though they agree to 1e-16 of the largest element. The tolerance is relative
  now, and a smoke session compares the models at the largest sizes too.

Its times of the master equation and of the evolution between jumps were measured as they are now. All the same,
nothing of it goes into a table: everything is measured again, in one session.

What has been tried, and where:
- **The smoke session on the cloud machine with all five frameworks** (2026-12-30, C++QED at 96beb425; every system
  at its smallest sizes and, for the models, at the largest that are compared; 1640 units of work, none failed; five
  and a half hours, the installs included):
  - the operators of every framework are C++QED's in every system, to 4e-16 of the largest element, the lazy ones
    of QuantumOptics.jl too when written out as sparse matrices;
  - the solutions of the master equation and of the evolution between jumps come to the reference within 3e-9 on
    the short ladders of a smoke session, in every framework and configuration;
  - single trajectories come to themselves at 1e-9 as the tolerance tightens, in all of 378 ladders. At a tolerance
    of 1e-6 the median error is 8e-7 for C++QED, 5e-7 for dynamiqs, 4e-7 for QuantumOptics.jl, 2e-7 for QuTiP and
    6e-8 for QuantumToolbox.jl: so C++QED runs its trajectories at a tolerance a little tighter than the others,
    where the first session had it four decades looser;
  - the averages of 240 ensembles are those of the master equation, or of C++QED's trajectories, within the
    statistical error: the median deviation is 0.14 standard errors, and the largest of a framework 4.0 (dynamiqs
    for a qubit in a cavity, which with eight times the trajectories is within the error: below);
  - **QuantumToolbox.jl 0.52.0** had never run before, and its driver was written from the sources of the package
    without Julia at hand, as that of QuantumOptics.jl had been: both work as written. What the session installed
    for them is in `env/julia` and `env/julia-quantumtoolbox`, and a later session installs exactly that.
  - Two things about the timings there, which the tables of a session don't show (the samples in `results.json` do).
    The first timed solution of a Julia process is some 4 ms slower than the following ones, for either package and
    every kind of problem. A timing is the median of fifteen solutions in three processes where a solution is
    short enough for that to matter, so it does not see these. And a short run of C++QED was slow in most of its
    processes: "What is timed" has what that was taken to be, and what is done about it.
- On the development machine, in smoke sessions that `session.sh` ran from a bundle, with QuTiP, Qiskit Dynamics and
  dynamiqs (Julia is not installed there): the same as above for these three, with the same figures. For dynamiqs
  also the number of jumps with 8192 trajectories: 12.32 ± 0.04 against 12.27 from the master equation for an atom
  in a cavity, 27.16 ± 0.09 against 27.04 for Jaynes–Cummings. What dynamiqs took: double precision, and an absolute
  tolerance below the relative one ("Equal accuracy" has why).
- The reference driver in plain Python agrees with C++QED to 1e-10.
- CI builds the executables and compares their operators with the models (`frameworks_models`), and runs what a
  session does about limits and failures with made-up drivers (`frameworks_session`).

So there are no results here yet: a smoke session is for seeing that everything works, and the times of the
development machine are not for use. Results will be in `results/`, one directory for each session.

## What is compared

Three kinds of problems, on a single core:

| | C++QED | QuTiP | QuantumOptics.jl | QuantumToolbox.jl | dynamiqs | Qiskit Dynamics |
|---|---|---|---|---|---|---|
| the master equation | `Master` | `MESolver` | `timeevolution.master` | `mesolve` | `mesolve` | `Solver` with dissipators |
| a quantum-jump trajectory | `QuantumJumpMonteCarlo` | `MCSolver` | `timeevolution.mcwf` | `mcsolve` | `jssesolve` | — |
| the evolution between two jumps | `Schrödinger` | `SESolver` | `timeevolution.schroedinger` | `sesolve` | `sesolve` | `Solver` |

The third one is the Schrödinger equation with the non-Hermitian Hamiltonian H − (i/2)ΣJ†J. It is what a trajectory
integrates between two jumps, and it is the one problem of a state vector that all of them solve.

The figure of merit is the **time of a solution at a given accuracy**: 1e-4 and 1e-7 for the master equation and the
evolution between jumps, 1e-4 and 1e-6 for trajectories. The published comparisons of such frameworks (the
[benchmarks of QuantumOptics.jl](https://github.com/qojulia/QuantumOptics.jl-benchmarks), those of the
[QuantumToolbox.jl paper](https://doi.org/10.22331/q-2025-09-29-1866)) give every framework the same tolerances
instead, or leave some at their defaults; where the error of a solution is looked at, it is checked or reported,
and never what the time is quoted at (a survey of 2026-12-29 found no comparison that does that). Equal tolerances
compare the frameworks at accuracies that differ, because the integrators differ: C++QED's Cash–Karp 5(4) bounds
the largest error of an element, the Dormand–Prince and Verner pairs of the others a root mean square over the
elements, and QuTiP's default is a multistep method. In the ODE community the method here is the work-precision
diagram.

## The same system in every framework

A system exists in two forms (`cases.py`):

1. the command line of its C++QED executable (`cppqed/`), which builds it from the framework's elements, as an
   executable of `examples/` does;
2. a **model**: the Hamiltonian, the jump operators, the observables and the initial state, each a sum of products of
   small matrices, one factor for a subsystem at most.

The driver of a framework builds its operators from the model with the framework's own tensor products
(`qutip.tensor`; `tensor`, `LazyTensor` and `LazySum` in QuantumOptics.jl; `tensor` in QuantumToolbox.jl; `dq.tensor`
in dynamiqs; Kronecker products of sparse matrices for Qiskit Dynamics, which has no operators of its own). So a driver has no physics in it, and no conventions to get
wrong: which state of a qubit is the upper one, which factor of a product is the fast index, whether a rate is that of
the amplitude or of the population are all settled once, in the model.

That the two forms are the same system is checked, not assumed. With `--dumpOperators` an executable writes out what
it applies: the matrix that its Hamiltonian adds to dψ/dt, −iH − ½ΣJ†J, each jump operator and the initial state,
column by column from the images of the basis states. **Every driver compares what it built with these, element by
element, before anything is timed** (up to a dimension of 1500; the tolerance is 1e-12, on the scale of the largest
element of an operator where that is above 1). A framework whose model differs is not timed. A smoke session
compares the models also at the largest size at which the session that measures will: large operators have large
elements, and what that does to a comparison shows only there.

`drivers/pyref.py` is a fifth implementation, in plain Python with nothing but its standard library: the operators
from the model, a Dormand–Prince integrator, and each of the three problems. It is not one of the frameworks compared,
and its times mean nothing. It is there so that the models and the procedure can be checked on any machine that has
Python, and so that at the smallest sizes every framework is compared with a solver that shares no code with any of
them.

## Equal accuracy

For the master equation and for the evolution between jumps, for each framework and each of its configurations:

1. **A ladder of tolerances** of its ODE integrator: relative tolerances from 1e-2 to 1e-12, two for each decade. The
   absolute tolerance follows at the ratio that the framework has by default (1e-6 of the relative one in C++QED,
   1e-2 in the others). dynamiqs, whose two defaults are equal, gets 1e-2 as well: between two jumps the norm of
   the state decays, and with an absolute tolerance as loose as the relative one its trajectories were wrong. The ladder is climbed from the loosest tolerance, and ends when two runs in a row are within
   a tenth of the tightest accuracy: the tolerances beyond are the expensive ones, and are not needed.
2. **The error of each run** against a reference: the largest deviation of an observable at one of ten instants,
   relative to the largest size the observable takes where that is above 1 (a photon number of hundreds is compared
   relatively, a population absolutely). The reference is a closed formula where there is one, otherwise C++QED in
   the Schrödinger picture at a tolerance of 1e-13.
3. **The tolerance for an accuracy** is the loosest one of the ladder whose run is within the accuracy, together with
   every tighter run.
4. **The time** is that of this run, measured again: the median over three processes (`--rounds`), each of which
   solves up to five times.

A ladder is one process of a framework, and so is a round of the timings, at the tolerances of both accuracies:
Julia and JAX compile in every process what they run, which is not in any time, but is in the length of a session.

So every framework is free to be as accurate as it is at a given setting: what is compared is what it costs to get
there. A framework that is more accurate than asked at its loosest tolerance (an explicit integrator held back by
stability is) gets the time of that.

**Trajectories.** Two frameworks never draw the same random numbers, so a trajectory of one is no reference for a
trajectory of another. But with its random numbers given, a trajectory is a function of the tolerances, and converges
as they tighten: **its own tightest run is its reference.**

1. For each framework and configuration, three trajectories (three seeds) each get the ladder of tolerances, and each
   run its error against the same trajectory at a relative tolerance of 1e-9: of its values, as above, and of its
   **number of jumps**, which is compared like a value (with fewer than ten thousand jumps, that means as many as
   the reference has).
   The instant of a jump is looked for to the relative tolerance of the run where the framework has a parameter
   for it (`--normTol` in C++QED; `norm_tol` in QuTiP, with `norm_t_tol` a hundredth of it; QuantumOptics.jl and
   QuantumToolbox.jl find it as a root on the interpolant of a step; dynamiqs' `Event` method has to be given a root
   finder, which is at 1e-10 throughout).
2. **The tolerance for an accuracy is the median of what the three trajectories need.** A small difference can decide
   which jump comes next, and a trajectory that parts ways with its reference in that way decides nothing.
3. Trajectories are then run with that tolerance: 64 of them; up to 1024 where that takes no more than two minutes;
   fewer where the time limit doesn't allow 64, but at least 8. The time is that of a trajectory on average.
4. Their averages are compared with the master equation where that was solved, and with the averages of C++QED's
   trajectories elsewhere, in units of the standard error: the tables give the median deviation over the instants
   and the observables, which is below 1 for a sampler that is right, and the largest one. So is the number of jumps
   of a trajectory compared.

A driven, damped mode stays in a coherent state whatever the jumps, so there a single trajectory has a closed formula
as well, and every run of the ladders is compared with that too: the check of the method.

It is also why the jumps are counted. A jump leaves a coherent state as it was, so there the values don't depend on
the instants of the jumps at all, and only their number tells how well these were found. C++QED takes a jump as
soon as the norm is within `--normTol` of its threshold, which is early more often than late: in the Schrödinger
picture at a cutoff of 256, with both tolerances at 1e-2, its trajectories have every value within 1e-4 and four
jumps in 293 too many (23 of 24 trajectories have another number than at 1e-9); at 1e-3 ten of the 24 do, at 1e-4
two, at 1e-5 none. In a system where a jump changes the state, the values say as much as the number.

**Why not the evolution between two jumps.** That problem (the Schrödinger equation with the non-Hermitian
Hamiltonian, from a state that a trajectory reached, until the norm has decayed about tenfold) has a reference, is
solved by every framework, and is measured here like the master equation. The tolerance of the trajectories was at
first taken from it. For QuTiP and QuantumOptics.jl that is nearly the same: a trajectory of theirs is about as
accurate as their evolution between jumps at the same tolerance. For C++QED it is not. Between jumps it is far
more accurate than it is asked to be (in the interaction picture the instants of output bound its steps over so
short a time, in the Schrödinger picture stability does), but the steps that look for the instant of a jump are
accepted at the tolerance, and a whole trajectory is about as accurate as that. In the session of 2026-12-29, for a
driven mode at a cutoff of 256 and a tolerance of 1e-2, C++QED's error between jumps was 4e-7 and that of its
trajectory 1.4e-2. So it was given 1e-2 for both accuracies, where QuantumOptics.jl was given 3e-5 and 1e-6, and its
averages differed from those of the others by 16 standard errors. **The trajectory times of that session are not at
equal accuracy.**

## What is timed

- **The call of the solver**: for C++QED the construction of the trajectory and its run, timed inside the executable
  (`cppqed/Benchmark.h`); for QuTiP the construction of the solver, where it builds the Liouvillian, and its run; for
  QuantumOptics.jl the call of `timeevolution.…`; for QuantumToolbox.jl and dynamiqs the call of the solver function
  (for dynamiqs until the values are there: JAX computes asynchronously); for Qiskit Dynamics the construction of
  the `Solver`, the solution, and the expectation values, which it leaves to the user.
- **Not in it:** the start of a process, the construction of the operators, and whatever a framework compiles when it
  is first called. The last is reported on its own: the first solution of a process for Julia and JAX, and for C++QED
  the time of compiling each executable (`compile-times.txt` of a session). That first solution has every instant of
  output, over a thousandth of the time: what a solver does between two steps is compiled only when it is done.
  dynamiqs compiles for the number of trajectories as well, so an ensemble is solved once before it is timed.
- **One core, one thread.** Every measured process is pinned to the same core, and the thread pools of BLAS, Julia
  and JAX are set to one thread.
- **A core that is at speed.** A solution of another framework is timed in a process that has been busy for seconds;
  a run of C++QED is a process of its own, on a core that was idle a moment before. On the cloud machine such a
  process is slow at first: in the smoke session of 2026-12-30 a solution of C++QED under 10 ms took 1.65 times as
  long in most processes as in the fastest one, one of 40 ms about a tenth longer, and one over a second 1% (the
  other frameworks: within 5% at any length). That is what ten milliseconds at 60% of the speed give, and what a core
  does that is at a low clock frequency until it has been under load for a while. It is not so on the development
  machine. So every run of C++QED keeps its core busy for 50 ms before it starts its clock (`--spin` of the
  executables), and records how much faster the end of that was than its beginning. In the session that measures,
  that was up to 1.7 times in two processes of three (the third found its core at speed); the solutions of C++QED
  in a timing are now within 2% of each other, as those of the others are, and take what the fastest process took
  before.
- **Ten instants of output**, at which every framework evaluates the same observables.
- Subnormal numbers are flushed to zero in C++QED (#105) and in the QuantumOptics.jl driver, as that package's own
  benchmarks do.
- **A time limit** for a single solution (half an hour by default). A solution that takes longer is not timed again,
  one that takes twice as long is stopped, and the framework is left out at the larger sizes: the tables say
  `> limit`. A size is also left out without being tried where the time at the size before, multiplied by how much
  more is evolved (the elements of the density operator, or the amplitudes), is already beyond the point of being
  stopped.

## The systems

κ = 1 is the unit of frequency; decay rates are those of the amplitudes, as everywhere in C++QED.

| system | subsystems | scanned | state vector up to | density operator up to |
|---|---|---|---|---|
| `cavity`: a driven, damped mode | 1 | the cutoff, 32 to 2048 | 2048 | 512 |
| `kerr`: the same with a Kerr nonlinearity | 1 | the cutoff | 2048 | 512 |
| `jaynes-cummings`: a qubit in a driven cavity | 2 | the cutoff, 16 to 2048 | 4096 | 1024 |
| `atoms`: driven three-level atoms in a cavity | 2 to 7 | the number of atoms, 1 to 6 | 8748 | 972 |
| `particle`: a particle moving in a driven cavity | 2 | the momentum grid, 2^5 to 2^10 | 8192 | 1024 |
| `qo-cavity`, `qo-jaynes-cummings` | 1, 2 | the cutoff, to 2000 | 4000 | 640 |

- **The first five grow with what they hold.** In `cavity`, `kerr` and `jaynes-cummings` the drive is set so that the
  photon number is a fixed fraction of the cutoff (an eighth, a quarter); in `particle` the wave packet is as wide in
  momentum as an eighth of the grid's half width. A larger space is then needed, not only paid for.
- **`cavity` has a closed formula**, for the master equation and for a single trajectory.
- **`atoms`** is the system whose dimension grows with the number of subsystems. C++QED has that number in the type,
  so there is an executable for each (`-DATOMS=M`). Each atom is a ladder of three levels that drive and mode couple
  to on both transitions, as for a weakly anharmonic oscillator; the atoms are detuned from one another.
- **`particle`** is the system with a quadratic spectrum: the kinetic energy, which C++QED's interaction picture
  takes out of the ODE, and which bounds the step of every integrator that has it in the ODE.
- **`qo-cavity` and `qo-jaynes-cummings` are the two time-evolution cases of the benchmarks of QuantumOptics.jl**
  (Fig. 6 of [Krämer et al., Comput. Phys. Commun. 227, 109 (2018)](https://doi.org/10.1016/j.cpc.2018.02.004)), with
  their parameters. There the cutoff grows and nothing else does: the levels that the scan adds stay empty. They are
  here because they are the cases that readers know, and because they are the other kind of scan.

`cases.py` has the parameters of each, with the reasons.

## The configurations

A framework is run in more than one configuration, and each is reported: its default, and what its documentation or
its developers recommend for speed. `run.py` lists them (`CONFIGURATIONS`); each driver describes its own at its head.

- **C++QED**: `default`, which is the interaction picture for trajectories and its unitary part for the master
  equation (`benchmarks/picture` has why), and `Sch`, the Schrödinger picture, which shows how much of a result is
  the picture.
- **QuTiP 5.4.0**: the integrators `adams` (the default of the master equation), `vern7` (the default of
  trajectories) and `tsit5`, with the operators stored as CSR; `vern7` with them as `Dia`; and `vern7` with the
  master equation in matrix form instead of as a Liouvillian of the squared dimension.
- **QuantumOptics.jl 1.2.10** on Julia 1.13.5, with its default integrator (Dormand–Prince 5(4)): `sparse` operators
  of the whole space, and `lazy` ones (`LazySum` of `LazyTensor`), which are never formed in the whole space, as
  C++QED's are not. The master equation multiplies ρ by the adjoints of the lazy operators as well: `lazy` leaves
  these to the package, as a user would, and `lazy-adjoints` gives them as lazy operators of sparse factors of their
  own. Which of the two is faster could not be told from the sources.
- **QuantumToolbox.jl 0.52.0** on the same Julia, in a project of its own: the integrators `DP5` (the default of its
  `mesolve` and `mcsolve`) and `Vern7` (that of its `sesolve`), each for all three problems; and for the master
  equation each with `matrix_form`, which keeps ρ as a matrix instead of a vector under a Liouvillian of the squared
  dimension (the default), and which its documentation has for large Hilbert spaces.
- **dynamiqs 0.3.7** on JAX, on the CPU and **in double precision**: its default is single, where an accuracy of 1e-7
  is out of reach. Its default layout of the operators (`dia`: the diagonals that are not zero) with its default
  integrator `Tsit5` and with `Dopri8`, and dense operators with `Tsit5`. Trajectories are its `Event` method, with
  a Newton root finder for the instant of a click, which it has no default for. dynamiqs is made for GPUs and for
  batches of solutions; here it is on one core of a CPU like the others, with all the trajectories of an ensemble
  in one call, which is how it runs them.
- **Qiskit Dynamics 0.6.0**: dense with SciPy's `DOP853` (its default), the same in the rotating frame of the
  diagonal of the Hamiltonian, dense and compiled with JAX, sparse with JAX in the rotating frame (what its
  documentation recommends for larger systems), and sparse with SciPy. It has no trajectories, and its `Solver` takes
  the operators as dense arrays, which bounds the dimension at 4096 here.

**Qiskit Dynamics is no longer maintained:** 0.6.0 (October 2025) is its last release, and its repository was
archived that month. It needs `qiskit` 1.3.0 and is run with the JAX of its time (0.7.2). It is in the suite because
the comparison was decided with it (roadmap, D4); whether it stays is to be decided with the first results.

## Running a session

A session is run by `run.py`, which needs only Python 3.8 and a build of C++QED with
`-DCPPQED_FRAMEWORK_BENCHMARKS=ON`; `report.py` makes the tables.

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DCPPQED_FRAMEWORK_BENCHMARKS=ON && cmake --build build --target frameworkBenchmarks
# C++QED and the reference driver alone, at the smallest sizes: four minutes
python3 benchmarks/frameworks/run.py /tmp/smoke --build build --suite smoke
python3 benchmarks/frameworks/report.py /tmp/smoke/results.json
# only whether the executables and the models are the same systems: half a second (this is the CTest frameworks_models)
python3 benchmarks/frameworks/run.py --models-only --build build
# what a session does about the time limit and about failures, with drivers that are made up (the CTest frameworks_session)
python3 benchmarks/frameworks/test_run.py
```

The other frameworks are given with `--drivers`, a file that says how each is started. On a benchmark machine
`session.sh` does all of it: it installs the frameworks into a directory of its own without root (uv with a Python
of its own and an environment for each of QuTiP, Qiskit Dynamics and dynamiqs; Julia with a project for each of
QuantumOptics.jl and QuantumToolbox.jl; `env/` has the versions), builds, measures, and packs.
The machine doesn't need the repository, only a bundle:

```bash
# here: the sources at the commit that is checked out, the dependencies at their pins, and session.sh
# (--committed if the working tree has changes that are not for the session; --worktree to try out uncommitted ones)
benchmarks/frameworks/bundle.sh build-frameworks-session/cppqed-frameworks-session.tar.gz
scp build-frameworks-session/cppqed-frameworks-session.tar.gz <machine>:

# there
tar xzf cppqed-frameworks-session.tar.gz && cd cppqed-frameworks-session
./session.sh check            # seconds: tools, room, whether the servers of the installs answer; configures the build
./session.sh start --smoke    # returns at once; installs (half an hour), builds, runs every system at its smallest sizes:
                              # an hour, and a few more with QuantumOptics.jl (Julia compiles in each of its processes)
./session.sh status           # as often as you like; in the end it says FINISHED
./session.sh stop             # if it has to be: start goes on from where it was
# … results-smoke.tar.gz is looked at before the real session is started:
./session.sh start            # the measurements: days; ./session.sh pack gives what there is so far
```

- The session works detached: it goes on if the connection drops.
- **The smoke session comes first.** It runs every system at its smallest sizes with every framework and every kind
  of problem, and its tables show at once what doesn't work: a model that differs, a driver that fails, an average of
  trajectories that is off.
- A session that was stopped goes on where it was when it is started again: every unit of work has a file of its
  own, and is not done again.
- The problems of all the systems are measured in the order of how much they evolve (the elements of the density
  operator; the amplitudes of the state vector times the number of trajectories), so what takes long comes last, and
  a session that is still running has every system up to some cost: `./session.sh pack` packs what there is, with its
  tables, as `results-so-far.tar.gz`.
- A framework that cannot be installed is left out, and the session goes on with the others. So is one that fails:
  its units of work say why (the end of the driver's output; all of it is in `work/`), and the tables say `failed`.
  Whatever goes wrong with one unit of work, in a driver or in `run.py` itself, is recorded as its result, and the
  next one follows.
- **Times compare within a session.** Frameworks that were measured in different sessions, or on different machines,
  are compared through C++QED, which is in every session (it makes the references): the tables give the time of
  each framework over C++QED's in the same session. Two virtual machines of one kind are still two machines.
- A directory is of one bundle. A later bundle (a corrected driver, say) is unpacked elsewhere, and can use what
  the earlier one installed: `ln -s <the earlier directory>/env env` in the new one, before `./session.sh check`.
- `session.sh` has the options at its head: the core, the label of the machine, the time limit, a subset of the
  frameworks or of the systems.

What a session leaves, and packs:

| | |
|---|---|
| `results.json` | everything, and what `report.py` reads |
| `REPORT.md` | the tables |
| `units/<system>/<size>/…json` | the result of each unit of work: a ladder with the values and the error of each run, a timing, an ensemble of trajectories |
| `work/…` | the model, the job and the output of each call of a driver |
| `env/` | what was installed: the packages of the two Python environments, Julia's manifest, the logs of the installs |
| `build.txt`, `compile-times.txt`, `session.log` | the build of C++QED, the time of compiling each executable, the log |

## The files

| | |
|---|---|
| `cases.py` | the systems: parameters, C++QED command lines, models, and the sizes of the suites |
| `run.py` | a session: models, references, ladders, timings, trajectories |
| `report.py` | the tables of a session |
| `test_run.py` | what `run.py` does about the time limit, failures and restarts, tried with drivers that are made up: a smoke session never gets there |
| `cppqed/` | the executables, and `Benchmark.h`, which they share: the kinds of evolution, the timing, the operators written out |
| `drivers/protocol.py` | what a driver is given and what it returns |
| `drivers/pyref.py` | the reference driver in plain Python |
| `drivers/qutip_driver.py`, `dynamiqs_driver.py`, `qiskit_dynamics_driver.py` | the frameworks in Python; `matrices.py` has the model as SciPy matrices for them |
| `drivers/quantumoptics_driver.jl`, `quantumtoolbox_driver.jl` | the frameworks in Julia; `protocol.jl` has what the two share |
| `env/` | what `session.sh` installs: the versions, and every package of the installs that were tried: `*.lock` for the two Python environments, `julia/` (project and manifest) for Julia, from the smoke session on the cloud machine |
| `bundle.sh`, `session.sh` | a session on a machine without the repository |

## Not in the suite

- **Hamiltonians that depend on time** in the frame of the model (pulses), which are what Qiskit Dynamics is for.
- **Several trajectories at once.** Each framework runs its trajectories one after the other on one core.
- **The ion of the paper's example** (`examples/ca40_cavity_qjmc.cc`): a model of its eight levels has to be written
  first.
- **Memory.** Only time is measured.
