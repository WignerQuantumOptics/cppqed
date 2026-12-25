# What the interaction picture brings end to end

The exact propagators take the free evolution of the subsystems, their detunings and their decay, out of the
ODE (Developer Guide §4.5.2). This directory measures what that is worth for a whole run
([#91](https://github.com/WignerQuantumOptics/cppqed/issues/91)): the cost of a run in the Schrödinger picture
(`Sch`), in the unitary part of the interaction picture (`UIP`, the propagator takes the detunings) and in
the interaction picture (`IP`, the detunings and the decay), **at equal accuracy**.

- `run.py` runs the executables of `examples/` over a ladder of tolerances of the ODE engine (1e-3 to 1e-10,
  two for each decade) and records for every run its error against a reference, the steps of the engine and
  the evaluations of the right-hand side.
- `report.py` prints the tables. The cost of a picture at an accuracy is that of the cheapest run of the
  ladder whose error is within it.
- `results/` has the raw results of each session, and the tables made from them.

```bash
python3 benchmarks/picture/run.py <build directory> benchmarks/picture/results/<session>.json --label "<machine>"
python3 benchmarks/picture/report.py benchmarks/picture/results/<session>.json 1e-4 1e-7
```

Evaluations of the right-hand side are what a run spends its time on, and neither they nor the steps depend
on the machine. Wall times do. `run.py --timings` records them for quotation, on a quiet reference machine;
no such session has been run yet, so the per-evaluation cost of the picture, the update of the coefficients
before a term is applied, is not in these tables. The library measured it for single terms: at most 2% where
a term is applied slice by slice to a larger state, and up to 3 times the application where the operator is as
large as the state, as for a single mode
([performance page](https://github.com/WignerQuantumOptics/cppqed-multidiagonal/blob/main/benchmarks/performance.md)).

## The cases

- **A driven, damped mode** as a quantum-jump trajectory (`mode_qjmc`), from the vacuum, κ = 1. The drive is
  set for one photon in the steady state at any detuning δ, which takes a drive as strong as the detuning.
  The state stays coherent, so the reference is a closed formula, whenever the jumps come.
- **A mode decaying freely** from a coherent state of four photons, the same way.
- **The Jaynes–Cummings system under the master equation** (`jc_master`), which is deterministic: qubit and
  mode resonant with each other, detuned by δ from the drive on the mode, κ = γ = 1, coupling g. The
  reference is the run in the Schrödinger picture at a tolerance of 1e-13.

## Results

Session of 2026-12-25: [results/2026-12-25-development-laptop.md](results/2026-12-25-development-laptop.md),
from [results/2026-12-25-development-laptop.json](results/2026-12-25-development-laptop.json).
Evaluations in the Schrödinger picture divided by those in the interaction picture:

| | to an accuracy of 1e-4 | to 1e-7 |
|---|---|---|
| free decay, δ = −10, cutoff 32 / 128 / 512 | 20 / 81 / 257 | 33 / 81 / 259 |
| free decay, cutoff 64, δ = 0 / −100 | 3.3 / 561 | 3.3 / 674 |
| driven mode, δ = −10, cutoff 32 / 64 / 128 / 256 / 512 / 1024 | 1.6 / 2.9 / 5.3 / 9.9 / 19 / 35 | 0.44 / 0.78 / 1.4 / 2.7 / 5.0 / 9.6 |
| driven mode, cutoff 64, δ = 0 / −1 / −100 / −1000 | 1.1 / 1.8 / 3.5 / 2.8 | 0.81 / 0.88 / 0.90 / 0.67 |
| Jaynes–Cummings (master), cutoff 12, g = 5, δ = 0 / −10 / −30 / −100 / −300 | 0.45 / 1.1 / 2.2 / 4.4 / 8.1 | 0.39 / 1.1 / 2.3 / 4.3 / 5.3 |
| Jaynes–Cummings (master), δ = −30, g = 5, cutoff 6 / 12 / 24 | 1.3 / 2.2 / 4.2 | 2.4 / 2.3 / 2.7 |

## Reading them

- **In the Schrödinger picture the cost grows with the cutoff, in the interaction picture it doesn't.** An
  explicit integrator's step is bounded by the fastest free frequency or decay rate of the truncated space,
  N|z| for a mode of cutoff N, whether or not the upper levels are populated. The driven mode takes 4 674 to
  103 866 evaluations from a cutoff of 32 to 1024 in the Schrödinger picture, and 2 922 to 2 940 in the
  interaction picture, to an accuracy of 1e-4.
- **Where the propagator takes everything, the gain is the largest.** A mode that only decays leaves the ODE
  engine nothing to integrate: 27 steps at any cutoff and detuning, which are the steps to the ten instants of
  output and the tries for the instants of the three jumps.
- **A strong drive is as fast as what the propagator took.** To hold one photon against a detuning δ the
  drive has to be about |δ|, and then the ODE in the interaction picture has rates of the same size as the
  free evolution it got rid of. At a small cutoff nothing is gained, and at a tight accuracy the interaction
  picture costs more, up to 2.3 times at a cutoff of 32 (0.44 in the table): the Schrödinger picture, whose
  steps are bounded by stability, is more accurate than asked at no extra cost, and a state that is near
  stationary there, where drive and detuning cancel, is not stationary in the interaction picture.
- **The decay in the propagator helps a trajectory and hurts the master equation.**
  - For the driven mode, `IP` needs up to 3 times fewer evaluations than `UIP` at an accuracy of 1e-4 (2 940
    against 8 736 at a cutoff of 1024), and for free decay 2 to 12 times fewer.
  - Under the master equation `UIP` and `IP` cost the same when detuned, and on resonance `IP` costs 2.2 to
    2.6 times more than the other two (0.45 and 0.39 in the table), which are then the same. A density
    operator in the interaction picture is ρ_I,mn = ρ_mn e^{(λ_m+λ_n*)τ}: with decay in the propagator, a
    stationary ρ becomes one that grows exponentially within a step, at up to twice the fastest decay rate,
    and the ODE engine has to follow that.
  - So `jc_master` defaults to `UIP`, as v2 did for the master equation, and `jc_qjmc` to `IP`.
- **The picture is an option for these reasons** (`--picture` of each subsystem: `IP`, `UIP`, `Sch`). The
  results don't depend on it (`tests/regression/pictures.py`).

## Still to measure

- Wall times on a reference machine (`--timings`), and from them the cost of an evaluation in each picture.
- A quantum-jump trajectory of the Jaynes–Cummings system with many jumps. It has no reference to be accurate
  against, since a small difference decides which jump comes next; at the default tolerances and on
  resonance (κ = γ = 1, g = 5, cutoff 12, T = 3) the three pictures take 361 to 363 steps.
- A quadratic spectrum, with the motional degree of freedom
  ([#63](https://github.com/WignerQuantumOptics/cppqed/issues/63)).
