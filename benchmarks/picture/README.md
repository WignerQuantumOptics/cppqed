# What the interaction picture brings end to end

The exact propagators take the free evolution of the subsystems, their detunings and their decay, out of the
ODE (Developer Guide §4.5.2). This directory measures what that is worth for a whole run
([#91](https://github.com/WignerQuantumOptics/cppqed/issues/91)): the cost of a run in the Schrödinger picture
(`Sch`), in the unitary part of the interaction picture (`UIP`, the propagator takes the detunings) and in
the interaction picture (`IP`, the detunings and the decay), **at equal accuracy**.

- `run.py` runs the executables of `examples/` over a ladder of tolerances of the ODE engine (1e-3 to 1e-10,
  two for each decade) and records for every run its error against a reference, the steps of the engine and
  the evaluations of the right-hand side. With `--timings` it also measures the time of an evaluation in each
  picture.
- `report.py` prints the tables. The cost of a picture at an accuracy is that of the cheapest run of the
  ladder whose error is within it.
- `results/` has the raw results of each session, and the tables made from them.
- `bundle.sh` and `session.sh` are for a timing session on a machine that has neither this repository nor
  network.

```bash
python3 benchmarks/picture/run.py <build directory> benchmarks/picture/results/<session>.json --label "<machine>"
python3 benchmarks/picture/report.py benchmarks/picture/results/<session>.json 1e-4 1e-7
```

Evaluations of the right-hand side are what a run spends its time on, and neither they nor the steps depend
on the machine. What an evaluation costs does, and it is not the same in the three pictures.

## The time of an evaluation

With `--timings`, on a quiet machine: what a run takes beyond the start of its process, divided by its
evaluations. It holds everything that a run does for an evaluation: the update of the coefficients in the
picture, the right-hand side, the ODE engine's own arithmetic, and per step the propagator, the norm, and the
copy of the state that the search for a jump needs. Under the master equation it holds the two transformations
of ρ around the jump terms.

- **The start of a process** takes about 10 ms, more than many runs of the ladder. So it is measured, for every
  case and picture, with a run of no length, and subtracted; and the run for the timing is made long, its time
  T extended until it takes half a second beyond the start.
- **Medians** over five processes (`--rounds`), each pinned to one core (`--core`). A star in a table marks a
  time whose processes span more than 10% of their median.
- **Not resolved**, a dash in the tables: where the evaluations don't grow with T. A mode that only decays, in
  the interaction picture, takes a step to each instant of output and no more.
- The wall time at equal accuracy is then the evaluations at that accuracy times the time of one.

**Subnormal numbers.** Amplitudes that decay towards zero pass through the range below 2e-308, where
arithmetic is many times slower. This happens to the upper levels of a mode that decays, in a long run, and to
a band of levels around the 300th of a driven mode all the time (with one photon, α^n/√n! is below 1e-308
from there on). The executables flush such numbers to zero from their start
([#105](https://github.com/WignerQuantumOptics/cppqed/issues/105), Developer Guide §3.6), and say so in the
intro of a run, which `run.py` records. `keepSubnormals.c` makes a small library that, preloaded, has them
kept, and `run.py --preload` runs a session with it: the two sessions side by side show what subnormal numbers
would cost (see the results below).

### A timing session on another machine

The reference machines have no checkout of this repository, and the cloud machine is reached through a
connection that drops. So the session is a bundle that is carried there, and a script that works detached:

```bash
# here: the sources at the commit that is checked out, the dependencies at their pins, and session.sh
benchmarks/picture/bundle.sh build-picture-session/cppqed-picture-session.tar.gz
scp build-picture-session/cppqed-picture-session.tar.gz <machine>:

# there
tar xzf cppqed-picture-session.tar.gz && cd cppqed-picture-session
./session.sh check     # seconds: compiler, CMake, Boost, Eigen, Python, taskset; configures the build
./session.sh start     # returns at once; the session goes on if the connection drops
./session.sh status    # as often as you like; in the end it says FINISHED

# here again
scp <machine>:cppqed-picture-session/results.tar.gz .
```

`session.sh` builds the two executables without network (minutes), runs the session as built and once more
with subnormal numbers kept (under an hour together), and packs the raw results, the tables, the ratio of the
two sessions, its log and the description of the build. Its options (`--core`, `--label`, `--rounds`, `--jobs`), and where it
looks for the toolchain, are at its head. It never overwrites results.

## The cases

- **A driven, damped mode** as a quantum-jump trajectory (`mode_qjmc`), from the vacuum, κ = 1. The drive is
  set for one photon in the steady state at any detuning δ, which takes a drive as strong as the detuning.
  The state stays coherent, so the reference is a closed formula, whenever the jumps come.
- **A mode decaying freely** from a coherent state of four photons, the same way.
- **The Jaynes–Cummings system under the master equation** (`jc_master`), which is deterministic: qubit and
  mode resonant with each other, detuned by δ from the drive on the mode, κ = γ = 1, coupling g. The
  reference is the run in the Schrödinger picture at a tolerance of 1e-13.

## Results

Two machines so far:
- the development laptop (GCC 13), counts only:
  [tables](results/2026-12-25-development-laptop.md), [raw](results/2026-12-25-development-laptop.json);
- the cloud machine `zen2-vm` (16 virtual cores of an AMD EPYC of the Zen 2 generation under KVM, GCC 16.2,
  Boost 1.92, Eigen 5.0.1; [build](results/2026-12-25-zen2-vm-build.txt)), counts and timings, pinned to one
  core, medians of five processes. Two sessions, from before the executables flushed subnormal numbers by
  themselves (commit `b72e0430`):
  - with subnormal numbers flushed to zero by a preloaded library, which set what the executables set now:
    [tables](results/2026-12-25-zen2-vm-flushed.md), [raw](results/2026-12-25-zen2-vm-flushed.json). **The
    times quoted below are from this session**;
  - as built then, with subnormal numbers kept: [tables](results/2026-12-25-zen2-vm.md),
    [raw](results/2026-12-25-zen2-vm.json);
  - and the second over the first: [what subnormal numbers cost](results/2026-12-25-zen2-vm-subnormals.md).

The counts agree between the two machines and compilers: 139 of 144 cost figures are the same, the rest
within 1.3%. The timing runs on the cloud machine agree among their five processes within 3.5%, nine in ten within 1.6%.

### Evaluations at equal accuracy

Evaluations in the Schrödinger picture divided by those in the interaction picture:

| | to an accuracy of 1e-4 | to 1e-7 |
|---|---|---|
| free decay, δ = −10, cutoff 32 / 128 / 512 | 20 / 81 / 257 | 33 / 81 / 259 |
| free decay, cutoff 64, δ = 0 / −100 | 3.3 / 561 | 3.3 / 674 |
| driven mode, δ = −10, cutoff 32 / 64 / 128 / 256 / 512 / 1024 | 1.6 / 2.9 / 5.3 / 9.9 / 19 / 35 | 0.44 / 0.78 / 1.4 / 2.7 / 5.0 / 9.6 |
| driven mode, cutoff 64, δ = 0 / −1 / −100 / −1000 | 1.1 / 1.8 / 3.5 / 2.8 | 0.81 / 0.88 / 0.90 / 0.67 |
| Jaynes–Cummings (master), cutoff 12, g = 5, δ = 0 / −10 / −30 / −100 / −300 | 0.45 / 1.1 / 2.2 / 4.4 / 8.1 | 0.39 / 1.1 / 2.3 / 4.3 / 5.3 |
| Jaynes–Cummings (master), δ = −30, g = 5, cutoff 6 / 12 / 24 | 1.3 / 2.2 / 4.2 | 2.4 / 2.3 / 2.7 |

### The time of an evaluation

On `zen2-vm`, the time of an evaluation in a picture over that in the Schrödinger picture:

| | UIP | IP |
|---|---|---|
| a driven mode, detuned, cutoff 32 to 512 | 1.28 to 1.33 | 1.21 to 1.27 |
| a driven mode, cutoff 1024 | 1.08 | 1.01 |
| a driven mode on resonance (δ = 0), cutoff 64 | 1.00 | 1.36 |
| a mode decaying freely, δ = −10, cutoff 32 to 512 | 1.32 to 1.47 | not resolved |
| Jaynes–Cummings under the master equation, detuned, cutoff 6 to 24 | 1.34 to 1.41 | 1.25 to 1.35 |
| the same on resonance, cutoff 12 | 1.00 | 1.38 |

In absolute terms an evaluation of the single mode takes 0.39 µs at a cutoff of 32 and 10.7 µs at 1024 in the
Schrödinger picture, and one of the master equation 5.7 µs, 16 µs and 54 µs at cutoffs of 6, 12 and 24.

### Wall time at equal accuracy

The two together, on `zen2-vm`: evaluations times the time of one, in the Schrödinger picture divided by the
same in the interaction picture.

| | to an accuracy of 1e-4 | to 1e-7 |
|---|---|---|
| driven mode, δ = −10, cutoff 32 / 64 / 128 / 256 / 512 / 1024 | 1.3 / 2.4 / 4.3 / 8.1 / 15 / 35 | 0.37 / 0.64 / 1.2 / 2.2 / 4.2 / 9.5 |
| driven mode, cutoff 64, δ = 0 / −1 / −100 / −1000 | 0.82 / 1.4 / 2.9 / 2.2 | 0.59 / 0.69 / 0.73 / 0.55 |
| Jaynes–Cummings (master), cutoff 12, g = 5, δ = 0 / −10 / −30 / −100 / −300 | 0.32 / 0.84 / 1.7 / 3.4 / 6.2 | 0.28 / 0.90 / 1.8 / 3.3 / 4.1 |
| the same in the unitary part of the picture (`UIP`) | 1.00 / 0.80 / 1.6 / 3.3 / 5.9 | 1.00 / 0.86 / 1.7 / 3.1 / 3.9 |
| Jaynes–Cummings (master), δ = −30, g = 5, cutoff 6 / 12 / 24 | 1.0 / 1.7 / 3.1 | 1.9 / 1.8 / 2.0 |

For the mode that decays freely the interaction picture's run takes no time that could be measured (222
evaluations, however long the run). In `UIP` it is 6 to 13 times faster than the Schrödinger picture at
δ = −10, and 170 to 200 times at δ = −100.

### What subnormal numbers cost

The executables flush subnormal numbers to zero, so this is what is avoided: the time of an evaluation with
subnormal numbers kept over that with them flushed to zero, on `zen2-vm`:

| | Sch | UIP | IP |
|---|---|---|---|
| driven mode, cutoff up to 512 | 1.00 to 1.02 | 0.99 to 1.00 | 1.00 to 1.01 |
| driven mode, cutoff 1024 | 1.00 | 1.04 | 1.05 |
| a mode decaying to the vacuum, in a long run | 1.16 to 1.91 | 1.17 to 1.22 | not resolved |
| Jaynes–Cummings under the master equation | 0.99 to 1.01 | 0.99 to 1.00 | 0.99 to 1.00 |

On the development laptop, an Intel processor of the 12th generation, the same runs gave 10 for the mode
decaying to the vacuum (1.8 µs against 0.17 µs, cutoff 32) and 1.9 for the driven mode at a cutoff of 1024 in
the interaction picture (13 µs against 6.8 µs). That machine is too noisy for figures to quote, but not by
such factors: what a subnormal number costs depends on the processor, and Intel's cost far more than this AMD's.
Hence the flushing ([#105](https://github.com/WignerQuantumOptics/cppqed/issues/105)). With it built in, on
the same laptop (2026-12-26): the decaying mode in a run ten times as long, where more of the time is spent
among subnormal numbers, takes 0.14 µs for an evaluation, and 2.7 µs with them kept, 20 times more; the
driven mode at a cutoff of 1024, 6.7 µs and 13 µs. The results of the two runs are the same to 17 digits
wherever the amplitudes are above 1e-261, and the steps of the ODE engine are the same throughout.

## Reading them

- **In the Schrödinger picture the cost grows with the cutoff, in the interaction picture it doesn't.** An
  explicit integrator's step is bounded by the fastest free frequency or decay rate of the truncated space,
  N|z| for a mode of cutoff N, whether or not the upper levels are populated. The driven mode takes 4 674 to
  103 866 evaluations from a cutoff of 32 to 1024 in the Schrödinger picture, and 2 922 to 2 940 in the
  interaction picture, to an accuracy of 1e-4. In wall time that is 1.3 times faster at 32 and 35 times at 1024.
- **Where the propagator takes everything, the gain is the largest.** A mode that only decays leaves the ODE
  engine nothing to integrate: 27 steps at any cutoff and detuning, which are the steps to the ten instants of
  output and the tries for the instants of the three jumps.
- **An evaluation costs a fifth to two fifths more in a picture.** For a single mode this is the update of
  the coefficients, of an operator as large as the state: 1.2 to 1.3 times when driven, up to 1.5 times
  when it only decays. Under the master equation it is
  the two transformations of ρ around the jump terms: 1.25 to 1.4 times
  ([#107](https://github.com/WignerQuantumOptics/cppqed/issues/107)). The unitary part costs a little more
  than the whole, because the decay stays in the term as one more diagonal to apply. Where the propagator
  takes nothing (`UIP` on resonance) it costs nothing.
- **So a gain in evaluations below about 1.3 is a loss in time.** The Jaynes–Cummings system detuned by 10
  linewidths needs 1.06 to 1.16 times fewer evaluations in a picture, and takes 1.1 to 1.25 times longer.
  From 30 linewidths on the picture wins: 1.5 to 1.8 times at 30, 3 to 6 times at 100 and 300.
- **A strong drive is as fast as what the propagator took.** To hold one photon against a detuning δ the
  drive has to be about |δ|, and then the ODE in the interaction picture has rates of the same size as the
  free evolution it got rid of. At a small cutoff little is gained, and at a tight accuracy the interaction
  picture is slower, 2.7 times at a cutoff of 32 (0.37 in the table), breaking even at a cutoff of about 100:
  the Schrödinger picture, whose steps are bounded by stability, is more accurate than asked at no extra
  cost, and a state that is near stationary there, where drive and detuning cancel, is not stationary in the
  interaction picture.
- **The decay in the propagator helps a trajectory and hurts the master equation.**
  - For the driven mode, `IP` needs up to 3 times fewer evaluations than `UIP` at an accuracy of 1e-4 (2 940
    against 8 736 at a cutoff of 1024), and for free decay 2 to 12 times fewer.
  - Under the master equation `UIP` and `IP` take the same time when detuned, and on resonance `IP` takes 3.1
    to 3.6 times longer than the other two (0.32 and 0.28 in the table), which are then the same. A density
    operator in the interaction picture is ρ_I,mn = ρ_mn e^{(λ_m+λ_n*)τ}: with decay in the propagator, a
    stationary ρ becomes one that grows exponentially within a step, at up to twice the fastest decay rate,
    and the ODE engine has to follow that.
  - So `jc_master` defaults to `UIP`, as v2 did for the master equation, and `jc_qjmc` to `IP`.
- **The picture is an option for these reasons** (`--picture` of each subsystem: `IP`, `UIP`, `Sch`). The
  results don't depend on it (`tests/regression/pictures.py`).

## Still to measure

- The same on an Intel machine (`bench`), also with subnormal numbers kept, where they cost more.
- A quantum-jump trajectory of the Jaynes–Cummings system with many jumps. It has no reference to be accurate
  against, since a small difference decides which jump comes next; at the default tolerances and on
  resonance (κ = γ = 1, g = 5, cutoff 12, T = 3) the three pictures take 361 to 363 steps.
- A quadratic spectrum, with the motional degree of freedom
  ([#63](https://github.com/WignerQuantumOptics/cppqed/issues/63)).
