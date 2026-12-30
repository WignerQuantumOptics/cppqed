#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""C++QED against other frameworks, at equal accuracy (#80): the driver of a session.

usage: run.py OUT --build BUILD_DIR [--drivers FILE.json] [--suite full|smoke] [--frameworks LIST] [--systems LIST]
              [--problems LIST] [--core C] [--rounds N] [--label TEXT] [--commit SHA] [--time-limit SECONDS]
       run.py OUT --collect
       run.py --models-only --build BUILD_DIR [--suite full|smoke]

  OUT           the directory of the session. A unit of work that has its result there is not done again, so a session
                that was stopped goes on where it was when run.py is started again with the same arguments
  BUILD_DIR     a build of C++QED with -DCPPQED_FRAMEWORK_BENCHMARKS=ON
  --drivers     how each of the other frameworks is started: {"qutip": [command, …], …}; the job and the result file are
                appended to the command (drivers/protocol.py). A framework that is not there is left out. Without the
                option, only C++QED and the reference driver run
  --suite       smoke: every system at its smallest sizes with every kind of problem, to see that everything works
  --frameworks  of those that can run: cppqed, pyref (the reference driver in plain Python, small sizes only), and
                those of --drivers; --systems: of cases.suite
  --core        the core that every measured process is pinned to
  --rounds      processes per timing, whose median is taken (default 3)
  --problems    of master, nojump, trajectories (default: all three). With trajectories and without master, the
                reference of the master equation is still calculated at the small sizes, where it takes seconds: the
                averages of the trajectories are compared with it
  --time-limit  seconds that a single solution may take (default 1800); see below
  --collect     only put the results of the units together into OUT/results.json
  --models-only no session: every system of the suite, at the sizes where operators are compared, against the model that
                the other frameworks are given, with the reference driver. Seconds; the exit code is 1 if a model
                differs. This is the test to run after a change to an element or to an executable of the benchmark

Only the standard library is used, so this runs wherever Python 3 does.

What is measured, for each system of cases.suite at each of its sizes:

1. Models. The C++QED executable writes its operators out, and every framework's driver compares the operators it
   built from the model with them (sizes up to CHECK_DIMENSION). A framework whose model differs is not timed. A smoke
   session compares them also at the largest size at which the full suite does.

2. The master equation, on the sizes of the density operator. For each framework and each of its configurations:
   - a ladder of tolerances of its ODE integrator, and for every run of it the error against the reference: a closed
     formula where there is one, otherwise C++QED in the Schrödinger picture at the tightest tolerance. The error is
     the largest deviation of an observable at an instant of output, relative to the largest size that the
     observable takes if that is above 1. The ladder goes from the loosest tolerance on, and ends when two runs in
     a row are within a tenth of the tightest accuracy: the tolerances beyond are the expensive ones, and not needed.
     A ladder is one process of the framework;
   - for each accuracy of ACCURACIES, the loosest tolerance of the ladder whose run is within it, timed with
     --rounds processes, each of which solves at the tolerances of all the accuracies.

3. The evolution between two jumps, on the sizes of the state vector: the Schrödinger equation with the non-Hermitian
   Hamiltonian ("nojump"), from a state that a trajectory reached, over a time in which the norm decays about
   tenfold. It has a reference, and is measured like the master equation: the one problem of a state vector that
   every framework solves.

4. Quantum-jump trajectories, on the same sizes. Two frameworks never draw the same random numbers, so a trajectory of
   one is no reference for a trajectory of another. But with its random numbers given, a trajectory of a framework
   is a function of the tolerances, and converges as they tighten: its own tightest run is its reference.
   - For each framework and configuration, CALIBRATION_SEEDS trajectories each get a ladder of tolerances (the
     instant of a jump is looked for to the relative tolerance where there is a parameter for it), and each run its
     error against the same trajectory at TRAJECTORY_REFERENCE: of its values, and of its number of jumps. The
     tolerance for an accuracy is the median of what these trajectories need: one that parts ways with its reference
     (a jump that goes the other way) decides nothing.
   - Then trajectories are run with that tolerance: TRAJECTORIES of them, more where they are cheap, fewer where the
     time limit doesn't allow as many. The time is that of a trajectory on average. Their averages are compared with
     the master equation where that was solved, and with the averages of C++QED's trajectories elsewhere, in units
     of the standard error.
   - A driven mode stays in a coherent state whatever the jumps, so there a trajectory has a closed formula too, and
     each run of the ladders is compared with that as well: the check of the method.
   (The tolerance of trajectories was at first that which gives the accuracy between two jumps. An integrator that
   is more accurate than asked between jumps, and accurate to the tolerance where it looks for the instant of a jump,
   gets far too loose a tolerance that way: C++QED did, in the session of 2026-12-29.)

A solution that takes longer than --time-limit ends its ladder: the tighter tolerances are left out, and so are the
larger sizes of that framework and configuration for that kind of problem. A solution that does not end within
PATIENCE times the limit is stopped. And a size is left out without being tried where that is what would happen: a
solution evolves more there than at the size before (elements of the density operator or amplitudes, over the time
of the evolution), and takes about as many times longer, or more where the equation gets stiffer with the size.

A run of C++QED is a process of its own, where a solution of another framework is timed in a process that has been
busy for seconds. On a machine whose idle cores drop to a low clock frequency that makes every short run of C++QED
slow (the cloud machine: the first ten milliseconds or so at 60% of the speed), so its executables keep the core
busy for SPIN seconds before they start their clock, and say how much faster the end of that was than its beginning
(core_sped_up in the stats of a run).

The order: the models of every system first; then the problems of all the systems by how much they evolve: the elements
of the density operator for the master equation, the amplitudes of the state vector times TRAJECTORIES for
trajectories. So what takes long comes last, a session that is stopped early has every system up to some cost, and
`run.py OUT --collect` with report.py gives its tables at any time.
"""
import json
import math
import os
import platform
import statistics
import subprocess
import sys
import time
import traceback

import cases

HERE = os.path.dirname(os.path.abspath(__file__))

ACCURACIES = [1e-4, 1e-7]                # of the master equation and of the evolution between jumps
TRAJECTORY_ACCURACIES = [1e-4, 1e-6]     # at which trajectories are run
LADDER = [10 ** (-k / 2) for k in range(4, 25)]  # relative tolerances 1e-2 … 1e-12, two for each decade
SMOKE_LADDER = LADDER[::4]               # in a smoke session: one for every second decade
PYREF_LADDER = [1e-4, 1e-6, 1e-8, 1e-10]  # the reference driver is slow, and is there for its results
INTERVALS = 10                           # the observables are compared at this many instants after the start
CHECK_DIMENSION = 1500                   # up to this dimension the operators are compared as matrices
PYREF_DIMENSION = {'master': 24, 'nojump': 200, 'trajectories': 80}  # what plain Python can do in reasonable time
TRAJECTORIES = 64                        # of a framework at a size, if the time limit allows; fewer than
FEWEST_TRAJECTORIES = 8                  # this many are not run at all
MOST_TRAJECTORIES = 1024                 # where they are cheap there are more of them, up to this many,
ENSEMBLE_SECONDS = 120.                  # as long as they take no longer than this together (in a smoke session, a sixth)
REFERENCE_TOLERANCE = (1e-13, 1e-19)
SMALL_MASTER = 128                       # up to this dimension the reference of the master equation takes seconds
CALIBRATION_SEEDS = [1, 2, 3]            # the trajectories on which the tolerance of trajectories is found
TRAJECTORY_REFERENCE = 1e-9              # the relative tolerance at which such a trajectory is its own reference
SPIN = 0.05                              # seconds for which a C++QED process keeps its core busy before it starts its clock (below)
PATIENCE = 2                             # a solution that takes this many times the time limit is stopped
START_PATIENCE = 3600.                   # seconds that a driver has for its first sign of life: a framework may have to compile itself when first loaded

# Relative to the relative tolerance, the absolute one is where each framework has it by default. Not so for dynamiqs,
# whose defaults are equal (1e-6 both): on a ladder that makes the loose rungs useless for trajectories, where the norm
# of the state decays between two jumps and an absolute tolerance of 1e-2 is no tolerance at all (a single trajectory
# of the driven mode: an error of 9 with Dopri8 at 1e-2 and 1e-2, without a word; of 8e-5 at 1e-2 and 1e-4). So it gets
# the ratio that the others have by default.
ATOL_RATIO = {'cppqed': 1e-6, 'qutip': 1e-2, 'quantumoptics': 1e-2, 'qiskit-dynamics': 1e-2, 'pyref': 1e-2, 'dynamiqs': 1e-2, 'quantumtoolbox': 1e-2}

# The configurations of each framework. C++QED's are pictures; those of the others go to their drivers as they are
# (each driver describes its own at its head). A configuration may be restricted: to kinds of problems, to composite
# systems (min_subsystems), to a dimension (max_dimension).
CONFIGURATIONS = {
    'cppqed': [{'name': 'default', 'picture': {'master': 'UIP', 'nojump': 'IP', 'trajectories': 'IP'}},
               {'name': 'Sch', 'picture': {'master': 'Sch', 'nojump': 'Sch', 'trajectories': 'Sch'}}],
    'pyref': [{'name': 'dopri5'}],
    # adams is the default integrator of the master and the Schrödinger equation, vern7 that of trajectories
    'qutip': [{'name': 'adams', 'method': 'adams', 'format': 'csr', 'problems': ['master']},
              {'name': 'vern7', 'method': 'vern7', 'format': 'csr'},
              {'name': 'tsit5', 'method': 'tsit5', 'format': 'csr'},
              {'name': 'vern7-dia', 'method': 'vern7', 'format': 'dia'},
              {'name': 'vern7-matrix', 'method': 'vern7', 'format': 'csr', 'matrix_form': True, 'problems': ['master']}],
    # lazy: for the master equation with the adjoints that QuantumOptics.jl makes itself; lazy-adjoints: with those given to it
    'quantumoptics': [{'name': 'sparse', 'operators': 'sparse'},
                      {'name': 'lazy', 'operators': 'lazy', 'min_subsystems': 2},
                      {'name': 'lazy-adjoints', 'operators': 'lazy', 'adjoints': 'sparse', 'min_subsystems': 2, 'problems': ['master']}],
    # no trajectories; and the Solver takes its operators as dense arrays, which bounds the dimension
    'qiskit-dynamics': [{'name': 'numpy', 'method': 'DOP853', 'problems': ['master', 'nojump'], 'max_dimension': 4096},
                        {'name': 'numpy-frame', 'method': 'DOP853', 'frame': True, 'problems': ['master', 'nojump'], 'max_dimension': 4096},
                        {'name': 'jax', 'array_library': 'jax', 'method': 'jax_odeint', 'jit': True, 'problems': ['master', 'nojump'], 'max_dimension': 4096},
                        {'name': 'jax-sparse-frame', 'array_library': 'jax_sparse', 'method': 'jax_odeint', 'jit': True, 'frame': True,
                         'problems': ['master', 'nojump'], 'max_dimension': 4096},
                        {'name': 'scipy-sparse', 'array_library': 'scipy_sparse', 'method': 'DOP853', 'problems': ['master', 'nojump'], 'max_dimension': 4096}],
    # dia is the default layout of dynamiqs, Tsit5 its default integrator; dense operators bound the dimension
    'dynamiqs': [{'name': 'dia', 'layout': 'dia', 'method': 'Tsit5'},
                 {'name': 'dia-dopri8', 'layout': 'dia', 'method': 'Dopri8'},
                 {'name': 'dense', 'layout': 'dense', 'method': 'Tsit5', 'max_dimension': 4096}],
    # DP5 is the default integrator of its mesolve and mcsolve, Vern7 that of its sesolve; by default the master equation
    # has ρ as a vector and the Liouvillian as a matrix of the squared dimension, with matrix_form ρ stays a matrix
    'quantumtoolbox': [{'name': 'dp5', 'alg': 'DP5'},
                       {'name': 'vern7', 'alg': 'Vern7'},
                       {'name': 'dp5-matrix', 'alg': 'DP5', 'matrix_form': True, 'problems': ['master']},
                       {'name': 'vern7-matrix', 'alg': 'Vern7', 'matrix_form': True, 'problems': ['master']}],
}


def log(*words):
    print(time.strftime('%F %T'), *words, flush=True)


def read_json(path):
    with open(path) as f:
        return json.load(f)


def write_json(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + '.part', 'w') as f:
        json.dump(data, f)
    os.replace(path + '.part', path)


# ── errors ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def normalized(values):
    """The values of a state that is not normalized: the norm, and the others divided by it (not a number where the norm is zero)."""
    return [[row[0]] + [v / row[0] if row[0] else float('nan') for v in row[1:]] for row in values]


def error_of(values, reference, relative_first=False):
    """The largest deviation from the reference after the first instant, each observable on the scale of its largest size if that is above 1.

    relative_first: the first column is a norm that decays, and is compared relative to itself.
    Infinite if the values are not those of the reference in number, or if one of them is not a number.
    """
    if len(values) != len(reference) or any(len(a) != len(b) for a, b in zip(values, reference)):
        return float('inf')
    scales = [max(1., *(abs(row[j]) for row in reference)) for j in range(len(reference[0]))]
    res = 0.
    try:
        for row, ref in zip(values[1:], reference[1:]):
            for j, (a, b) in enumerate(zip(row, ref)):
                deviation = abs(a - b) / (abs(b) if relative_first and j == 0 else scales[j])
                if not deviation < float('inf'):  # also what is not a number, which max() would pass over
                    return float('inf')
                res = max(res, deviation)
    except (TypeError, ZeroDivisionError):
        return float('inf')
    return res


# ── the session ───────────────────────────────────────────────────────────────────────────────────────────────────────

class Session:
    def __init__(self, out, build, drivers, core, rounds, time_limit, smoke):
        self.out, self.build, self.core, self.rounds, self.time_limit, self.smoke = out, build, core, rounds, time_limit, smoke
        self.drivers = {'pyref': [sys.executable, os.path.join(HERE, 'drivers', 'pyref.py')], **drivers}
        self.runner = ['taskset', '-c', str(core)] if core is not None else []
        # one thread everywhere: the comparison is of single cores
        self.environment = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1',
                                VECLIB_MAXIMUM_THREADS='1', JULIA_NUM_THREADS='1', JAX_PLATFORMS='cpu', NPROC='1',
                                XLA_FLAGS='--xla_cpu_multi_thread_eigen=false')
        # the drivers run with the library path that session.sh found, without that of C++QED's toolchain
        self.driver_environment = dict(self.environment)
        if (original := os.environ.get('SESSION_ORIGINAL_LD_LIBRARY_PATH')) is not None:
            self.driver_environment.pop('LD_LIBRARY_PATH', None)
            if original:
                self.driver_environment['LD_LIBRARY_PATH'] = original
        self.over = {}  # (framework, configuration, problem, system) -> the size from which on it is left out, and why
        self.before = {}  # (framework, configuration, problem, system) -> (seconds of a solution, how much it evolved) at the last size
        self.silent = {}  # framework -> how many times in a row its driver gave no sign of life; at the second it is given up

    def path(self, case, *names):
        return os.path.join(self.out, 'units', case.system, str(case.size), *names)

    def work(self, case, name):
        path = os.path.join(self.out, 'work', case.system, str(case.size), name)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        return path

    def unit(self, case, name, make):
        """The result of a unit of work: read if it is there, made and written otherwise."""
        path = self.path(case, name + '.json')
        if os.path.exists(path):
            return read_json(path)
        log(' ', case.name, name)
        start = time.time()
        try:
            result = make()
        except Exception as e:  # recorded as the result of the unit: what goes wrong with one must not end the session
            result = {'failure': f'run.py: {type(e).__name__}: {e}', 'traceback': traceback.format_exc()[-3000:]}
            log('    FAILED:', result['failure'])
        result['wall_seconds'] = time.time() - start
        write_json(path, result)
        return result

    # ── C++QED ────────────────────────────────────────────────────────────────────────────────────────────────────────

    def executable(self, case):
        return os.path.join(self.build, 'benchmarks', 'frameworks', 'cppqed', case.executable)

    def cppqed(self, case, evol, picture, T, intervals, rtol, atol, extra=(), timeout=None):
        """A run of the executable: the values at the instants of output, its own time of the evolution, and its logs."""
        command = [*self.runner, self.executable(case), *case.args, *case.picture_args(picture), '--evol', evol,
                   '--Dt', repr(T / intervals), '--NDt', str(intervals), '--precision', '17',
                   '--epsRel', repr(rtol), '--epsAbs', repr(atol), '--spin', repr(SPIN), *map(str, extra)]
        try:
            done = subprocess.run(command, capture_output=True, text=True, env=self.environment, timeout=timeout)
        except subprocess.TimeoutExpired:
            return {'error': f'no result after {timeout:.0f} s', 'over_limit': True}
        if done.returncode:
            return {'error': done.stderr.strip()[-1000:] or f'exit code {done.returncode}'}
        values, outro, seconds = [], None, None
        for line in done.stdout.splitlines():
            if line.startswith('# OUTRO: '):
                outro = json.loads(line[len('# OUTRO: '):])
            elif line.startswith('# BENCHMARK: '):
                timed = json.loads(line[len('# BENCHMARK: '):])
                seconds = timed['seconds']
            elif line.strip() and not line.startswith('#'):
                row = []
                for token in line.split()[2:]:  # after the time and the size of the last step
                    row += [float(x) for x in token.strip('()').split(',')]
                values.append(row)
        if outro is None or seconds is None or len(values) != intervals + 1:
            return {'error': f'the output is not that of a whole run ({len(values)} lines of data)'}
        ode = outro['ODE_Engine']
        stats = {'steps': ode['nSteps'], 'failed_steps': ode['nFailedSteps'], 'evaluations': ode['nDerivsCalls'],
                 'core_sped_up': timed.get('spedUp')}  # during the spin before the clock was started: 1 on a core that was not idle
        if 'QJMC' in outro:
            stats['jumps'] = len(outro['QJMC']['Jump trajectory'])
            stats['norm_overshoots'] = outro['QJMC']['maxIterOvershot']['times']
        if 'Master' in outro:
            stats['max_trace_deviation'] = outro['Master']['maxTraceDeviation']
        return {'seconds': seconds, 'values': values, 'stats': stats}

    def cppqed_runs(self, case, evol, picture, T, runs, extra=(), enough=None):
        """What a driver does with a job, for C++QED: a process for each run and repeat. enough(result) -> whether to leave the remaining runs."""
        result = {'framework': 'cppqed', 'problem': evol, 'runs': [], 'finished': True}
        over = None
        for run in runs:
            if enough is not None and enough(result):
                break
            entry = {'rtol': run['rtol'], 'atol': run['atol']}
            if over is not None:
                result['runs'].append({**entry, 'skipped': f'a run before this took {over:.0f} s, over the limit of {self.time_limit:.0f} s'})
                continue
            seconds, last = [], None
            more = [*extra, *(['--prngStream', run['seeds'][0]] if run.get('seeds') else []), *(['--normTol', repr(run['norm_tol'])] if 'norm_tol' in run else [])]
            for _ in range(run.get('repeats', 1)):
                last = self.cppqed(case, evol, picture, T, INTERVALS, run['rtol'], run['atol'], more, timeout=PATIENCE * self.time_limit)
                if 'error' in last:
                    break
                seconds.append(last['seconds'])
                if last['seconds'] > self.time_limit:
                    over = last['seconds']
                    break
            if 'error' in last:
                result['runs'].append({**entry, 'error': last['error'], **({'over_limit': True} if last.get('over_limit') else {})})
                if last.get('over_limit'):
                    over = PATIENCE * self.time_limit
            else:
                result['runs'].append({**entry, 'seconds': seconds, 'values': last['values'], 'stats': last['stats']})
        return result

    def cppqed_trajectories(self, case, picture, T, run):
        """Trajectories with the stream ordinals of the seeds, a process each: their mean, as a driver returns it."""
        rows, jumps, seconds, sped_up = [], [], [], []
        for seed in run['seeds']:
            one = self.cppqed(case, 'qjmc', picture, T, INTERVALS, run['rtol'], run['atol'],
                              ['--prngStream', seed, '--normTol', repr(run['norm_tol'])], timeout=PATIENCE * self.time_limit)
            if 'error' in one:
                return {'rtol': run['rtol'], 'atol': run['atol'], 'error': one['error'], **({'over_limit': True} if one.get('over_limit') else {})}
            rows.append(one['values'])
            jumps.append(one['stats']['jumps'])
            seconds.append(one['seconds'])
            if isinstance(one['stats'].get('core_sped_up'), (int, float)):
                sped_up.append(one['stats']['core_sped_up'])
        n = len(rows)
        mean = [[statistics.fmean(r[k][j] for r in rows) for j in range(len(rows[0][k]))] for k in range(len(rows[0]))]
        sem = [[statistics.stdev(r[k][j] for r in rows) / math.sqrt(n) if n > 1 else 0. for j in range(len(rows[0][k]))] for k in range(len(rows[0]))]
        return {'rtol': run['rtol'], 'atol': run['atol'], 'norm_tol': run['norm_tol'], 'seconds': [sum(seconds)], 'seconds_each': seconds,
                'values': mean, 'sem': sem, 'trajectories': n, 'jumps': statistics.fmean(jumps),
                'jumps_sem': statistics.stdev(jumps) / math.sqrt(n) if n > 1 else 0.,
                **({'core_sped_up_median': statistics.median(sped_up), 'core_sped_up_largest': max(sped_up)} if sped_up else {})}

    # ── the other frameworks ──────────────────────────────────────────────────────────────────────────────────────────

    def driver(self, case, framework, configuration, problem, T, runs, tag, psi0=None, operators=None, intervals=INTERVALS, enough=None):
        """A job for a driver, and its result. A driver that fails or is stopped leaves the runs it had done.

        enough(result so far) -> whether the remaining runs can be left: the driver is then told to end, with a file
        that it looks for before every run. So a ladder is one process, which matters where a process compiles
        what it runs (Julia, JAX), and still ends when it has what is needed.
        """
        if self.silent.get(framework, 0) >= 2:  # an hour was waited for it twice: every further call would be another
            return {'framework': framework, 'runs': [], 'failure': f'not run: the driver of {framework} gave no sign of life, twice in a row'}
        stem = self.work(case, f'{framework}.{configuration["name"]}.{tag}')
        job = {'model': self.model(case), 'operators': operators, 'problem': problem, 'psi0': psi0,
               'times': [k * (T / intervals) for k in range(intervals + 1)], 'config': configuration, 'runs': runs,
               'time_limit': self.time_limit, 'warmup': True, 'stop': stem + '.stop'}
        write_json(stem + '.job.json', job)
        for left in ('.result.json', '.stop'):
            if os.path.exists(stem + left):
                os.remove(stem + left)
        # A driver writes its result again after every run. One that has written nothing for PATIENCE times the limit of a
        # solution (and the time of starting up) is at a solution that doesn't end, and is stopped
        patience = 600 + PATIENCE * self.time_limit
        started = time.time()
        with open(stem + '.log', 'w') as output:
            process = subprocess.Popen([*self.runner, *self.drivers[framework], stem + '.job.json', stem + '.result.json'],
                                       stdout=output, stderr=subprocess.STDOUT, env=self.driver_environment)
            seen = None
            while True:
                try:
                    code = process.wait(timeout=.5)
                    failure = f'exit code {code}' if code else None
                    break
                except subprocess.TimeoutExpired:
                    written = os.path.exists(stem + '.result.json')
                    last = os.path.getmtime(stem + '.result.json') if written else started
                    if time.time() - max(last, started) > (patience if written else max(patience, START_PATIENCE)):
                        process.kill()
                        process.wait()
                        failure = (f'stopped: no solution within {patience:.0f} s' if written else
                                   f'the driver gave no sign of life within {max(patience, START_PATIENCE):.0f} s')
                        break
                    if enough is not None and last != seen and last != started and not os.path.exists(stem + '.stop'):
                        seen = last
                        if enough(read_json(stem + '.result.json')):
                            open(stem + '.stop', 'w').close()
        self.silent[framework] = 0 if os.path.exists(stem + '.result.json') or not failure or failure.startswith('exit code') else self.silent.get(framework, 0) + 1
        result = read_json(stem + '.result.json') if os.path.exists(stem + '.result.json') else {'framework': framework, 'runs': []}
        if failure or not result.get('finished'):
            with open(stem + '.log') as f:
                result['failure'] = f'{failure or "the driver did not finish"}: … {f.read()[-1500:]}'
        return result

    def model(self, case):
        path = self.work(case, 'model.json')
        if not os.path.exists(path):
            write_json(path, case.model.json())
        return path

    def configurations(self, framework, problem, case):
        """Those of the framework that solve this kind of problem at this size."""
        res = []
        for configuration in CONFIGURATIONS[framework]:
            if problem not in configuration.get('problems', ['master', 'nojump', 'trajectories']):
                continue
            if framework == 'pyref' and case.model.dimension > PYREF_DIMENSION[problem]:
                continue
            if len(case.model.dims) < configuration.get('min_subsystems', 1) or case.model.dimension > configuration.get('max_dimension', math.inf):
                continue
            res.append(configuration)
        return res

    def left_out(self, framework, configuration, problem, case):
        """Why a framework is not run at this size, if a smaller one took too long."""
        return self.over.get((framework, configuration['name'], problem, case.system))

    def leave_out_from(self, framework, configuration, problem, case, why, failed=False):
        """From this size on: because of the time that a solution takes, or after a failure, which the tables tell apart by how the text begins.

        `why` may be what a unit of an earlier start of the session said, which has all of this in it already.
        """
        if not why.startswith(('left out from', 'not run from')):
            why = (f'not run from the size {case.size} on, after a failure: ' if failed else f'left out from the size {case.size} on: ') + why
        self.over.setdefault((framework, configuration['name'], problem, case.system), why)

    def took(self, framework, configuration, problem, case, seconds, amount):
        """What a solution took at this size, and how much it evolved: remembered for the next size."""
        self.before[framework, configuration['name'], problem, case.system] = (seconds, amount)

    def foresee(self, framework, configuration, problem, case, amount, allowed):
        """Leaves this size out, without trying, if a solution would be stopped anyway: at PATIENCE times what is allowed.

        It evolves `amount` here (elements or amplitudes, times the time of the evolution). Where the arithmetic is what
        takes the time, a solution takes as many times longer than at the size before as it evolves more, and more than
        that where the equation gets stiffer with the size. Where something else takes the time (the overhead of a
        step), a solution is far from any limit. So the estimate is a low one; and only what it puts beyond the
        point of being stopped is left out, the rest is tried.
        """
        before = self.before.get((framework, configuration['name'], problem, case.system))
        if before is not None and before[0] * amount / before[1] > PATIENCE * allowed:
            self.leave_out_from(framework, configuration, problem, case,
                                f'at the size before, a solution took {before[0]:.3g} s, and here {amount / before[1]:.3g} times as much is evolved')


def ladder_runs(s, framework):
    ladder = PYREF_LADDER if framework == 'pyref' else SMOKE_LADDER if s.smoke else LADDER
    return [{'rtol': rtol, 'atol': rtol * ATOL_RATIO[framework], 'repeats': 1} for rtol in ladder]


def with_errors(result, reference, relative_first=False):
    """The error of every run of a result against the reference; for a state that is not normalized, of the normalized values."""
    for run in result.get('runs', []):
        if 'values' in run:
            run['error'] = error_of(normalized(run['values']) if relative_first else run['values'], reference, relative_first)
    return result


def ladder(s, framework, run, reference, relative_first, accuracies):
    """A ladder of tolerances from the loosest on, each run with its error: run(runs, tag, enough) -> the result of a driver.

    The tightest tolerances are the most expensive runs of a ladder, and are not needed once the ladder has reached
    the tightest accuracy asked for. So it ends when two runs in a row are within a tenth of that accuracy; and, as
    always, when a run is over the time limit.
    """
    runs = ladder_runs(s, framework)
    within = min(accuracies) / 10

    def enough(result):
        solved = [r for r in with_errors(result, reference, relative_first).get('runs', []) if 'values' in r]
        return len(solved) >= 2 and all(r['error'] <= within for r in solved[-2:])

    result = with_errors(run(runs, 'ladder', enough), reference, relative_first)
    if len(result.get('runs', [])) < len(runs) and not result.get('failure') and enough(result):
        result['ended'] = f'two runs in a row are within {within:g}: the tighter tolerances of the ladder are not needed'
    if any(r['seconds'][-1] > s.time_limit for r in result.get('runs', []) if r.get('seconds')):
        result['over_limit'] = True  # for the tables: what is not there for this reason
    return result


def chosen(result, accuracy):
    """The loosest tolerance whose run is within the accuracy, with every tighter one that ran within it too: (index, run)."""
    runs = result.get('runs', [])
    for k, run in enumerate(runs):
        tighter = [r for r in runs[k:] if 'error' in r and 'values' in r]
        if 'values' in run and run['error'] <= accuracy and all(r['error'] <= accuracy for r in tighter):
            return k, run
    return None, None


# ── the stages of a case ──────────────────────────────────────────────────────────────────────────────────────────────

def check_models(s, case, frameworks):
    """The operators of every framework against those that the executable writes out."""
    if case.model.dimension > CHECK_DIMENSION:
        return
    operators = s.work(case, 'operators.txt')
    if not os.path.exists(operators):
        done = subprocess.run([s.executable(case), *case.args, *case.picture_args('Sch'), '--dumpOperators', operators], capture_output=True, text=True)
        if done.returncode:
            raise RuntimeError(f'{case.executable} cannot write its operators: {done.stderr.strip()[-500:]}')
    for framework in frameworks:
        if framework == 'cppqed' or (framework == 'pyref' and case.model.dimension > max(PYREF_DIMENSION.values())):
            continue
        for configuration in CONFIGURATIONS[framework]:
            if len(case.model.dims) < configuration.get('min_subsystems', 1) or case.model.dimension > configuration.get('max_dimension', math.inf):
                continue
            result = s.unit(case, f'{framework}.{configuration["name"]}.check',
                            lambda: s.driver(case, framework, configuration, 'check', case.T, [], 'check', operators=operators))
            if not (result.get('check') or {}).get('ok'):
                log(f'    the model of {framework} ({configuration["name"]}) differs from C++QED or could not be built:',
                    json.dumps(result.get('check') or result.get('failure', ''))[:400])


def model_is_right(s, case, framework, configuration):
    """Whether the comparison of the operators passed at this size; at sizes where they are not compared, at every smaller one."""
    path = s.path(case, f'{framework}.{configuration["name"]}.check.json')
    if os.path.exists(path):
        return bool((read_json(path).get('check') or {}).get('ok'))
    directory = os.path.join(s.out, 'units', case.system)
    checks = [os.path.join(directory, size, f'{framework}.{configuration["name"]}.check.json') for size in os.listdir(directory)] if os.path.isdir(directory) else []
    checks = [read_json(p) for p in checks if os.path.exists(p)]
    return bool(checks) and all((c.get('check') or {}).get('ok') for c in checks)


def solve_ladder(s, case, framework, configuration, problem, T, tag, reference, psi0=None, relative_first=False):
    """The ladder of a framework for a deterministic problem, each run with its error, and for each accuracy the timing of the tolerance chosen."""
    name = f'{framework}.{configuration["name"]}.{tag}'
    amount = case.model.dimension ** (2 if problem == 'master' else 1) * T  # what a solution evolves
    if not os.path.exists(s.path(case, name + '.ladder.json')):
        s.foresee(framework, configuration, problem, case, amount, s.time_limit)
    if (why := s.left_out(framework, configuration, problem, case)) is not None:
        return s.unit(case, name + '.ladder', lambda: {'framework': framework, 'runs': [], 'left_out': why})

    def run(runs, what, enough=None):
        if framework == 'cppqed':
            extra = ['--initState', psi0] if psi0 else []
            return s.cppqed_runs(case, problem, configuration['picture'][problem], T, runs, extra, enough)
        return s.driver(case, framework, configuration, problem, T, runs, f'{tag}.{what}', psi0=psi0, enough=enough)

    rungs = s.unit(case, name + '.ladder', lambda: ladder(s, framework, run, reference, relative_first, ACCURACIES))
    solved = [r for r in rungs.get('runs', []) if 'values' in r]
    failure = rungs.get('failure', '')
    if rungs.get('left_out'):  # a unit of an earlier start of the session
        s.leave_out_from(framework, configuration, problem, case, rungs['left_out'])
    elif (failure.startswith('stopped') or (solved and solved[0]['seconds'][-1] > s.time_limit)
          or (not solved and any('skipped' in r for r in rungs.get('runs', [])))):
        s.leave_out_from(framework, configuration, problem, case, (failure or 'the loosest tolerance took longer than the limit')[:200])
    elif not solved:  # nothing was solved, and not for the time it takes
        error = next((r['error'] for r in rungs.get('runs', []) if isinstance(r.get('error'), str)), 'no solution')
        s.leave_out_from(framework, configuration, problem, case, (failure or error)[:200], failed=True)
    if solved:
        s.took(framework, configuration, problem, case, solved[0]['seconds'][-1], amount)

    # The time at each accuracy: the tolerance chosen for it, solved again. The tolerances of all the accuracies are one
    # job, so that a round is one process (which compiles once where a process compiles)
    # (a solution that took longer than the limit is not solved again: the tables have it as over the limit)
    at = {accuracy: chosen(rungs, accuracy)[1] for accuracy in ACCURACIES}
    at = {accuracy: run_ for accuracy, run_ in at.items() if run_ is not None and run_['seconds'][-1] <= s.time_limit}
    if not at or framework == 'pyref':  # the reference driver is there for its results: its times mean nothing
        return rungs
    tolerances = {run_['rtol']: run_ for run_ in at.values()}
    runs = [{'rtol': r['rtol'], 'atol': r['atol'], 'repeats': max(1, min(5, int(2. / max(r['seconds'][-1], 1e-3))))} for r in tolerances.values()]

    def timings():
        rounds = [with_errors(run(runs, f'timings-{r}'), reference, relative_first) for r in range(s.rounds)]
        of = lambda rtol, key: [x for r in rounds for one in r.get('runs', []) if one.get('rtol') == rtol
                                for x in (one.get(key) if isinstance(one.get(key), list) else [one[key]] if key in one else [])]
        per = {}
        for accuracy, run_ in at.items():
            seconds = of(run_['rtol'], 'seconds')
            per[f'{accuracy:g}'] = {'rtol': run_['rtol'], 'atol': run_['atol'], 'error': run_['error'], 'seconds': seconds,
                                    'median': statistics.median(seconds) if seconds else None, 'stats': run_.get('stats'),
                                    'compilation': of(run_['rtol'], 'seconds_compilation_and_first_solution')}
        return {'framework': framework, 'accuracies': per, 'first_call': [r.get('seconds_first_call') for r in rounds],
                'failures': [r['failure'][-300:] for r in rounds if r.get('failure')], 'state': machine_state(s.core)}

    s.unit(case, name + '.timings', timings)
    return rungs


def master_reference(s, case):
    """What every solution of the master equation is compared with: a closed formula where there is one, otherwise C++QED in the Schrödinger picture."""
    T = case.T
    if case.closed:
        return s.unit(case, 'reference.master', lambda: {'kind': 'closed formula', 'values': [case.closed(k * (T / INTERVALS)) for k in range(INTERVALS + 1)]})
    return s.unit(case, 'reference.master', lambda: {'kind': 'C++QED in the Schrödinger picture at the tightest tolerance',
                                                    **s.cppqed(case, 'master', 'Sch', T, INTERVALS, *REFERENCE_TOLERANCE)})


def master_equation(s, case, frameworks):
    """Stage 2 of the head of this file, for one case."""
    T = case.T
    reference = master_reference(s, case)
    if 'values' not in reference:
        log('    no reference for the master equation:', reference.get('error'))
        return
    for framework in frameworks:
        for configuration in s.configurations(framework, 'master', case):
            if framework in ('cppqed', 'pyref') or model_is_right(s, case, framework, configuration):
                solve_ladder(s, case, framework, configuration, 'master', T, 'master', reference['values'])


def between_jumps(s, case, frameworks):
    """The evolution between two jumps: the Schrödinger equation with the non-Hermitian Hamiltonian, from a state that a trajectory reached.

    A problem of a state vector with a reference, which every framework solves; over the time in which the norm
    decays about tenfold.
    """
    T = case.T
    state = s.work(case, 'trajectory.state')
    picture = CONFIGURATIONS['cppqed'][0]['picture']['trajectories']

    def reach():
        one = s.cppqed(case, 'qjmc', picture, T, INTERVALS, 1e-8, 1e-14, ['--dumpState', state])
        if 'error' in one:
            return one
        jumps = one['stats']['jumps']
        # the norm decays by a factor of ten in about 2.3 mean waiting times
        window = T if not jumps else float(f'{min(T, 2.3 * T / jumps):.2g}')
        return {'jumps': jumps, 'window': window, 'values': one['values']}

    reached = s.unit(case, 'reference.trajectory-state', reach)
    if 'window' not in reached:
        log('    no trajectory to take a state from:', reached.get('error'))
        return None
    if not os.path.exists(state):  # the unit is there from an earlier start, the state was not kept
        s.cppqed(case, 'qjmc', picture, T, INTERVALS, 1e-8, 1e-14, ['--dumpState', state])
    window = reached['window']
    reference = s.unit(case, 'reference.nojump', lambda: {'kind': 'C++QED in the Schrödinger picture at the tightest tolerance', 'window': window,
                       **s.cppqed(case, 'nojump', 'Sch', window, INTERVALS, *REFERENCE_TOLERANCE, ['--initState', state])})
    if 'values' not in reference:
        log('    no reference for the evolution between jumps:', reference.get('error'))
        return None
    for framework in frameworks:
        for configuration in s.configurations(framework, 'nojump', case):
            if framework in ('cppqed', 'pyref') or model_is_right(s, case, framework, configuration):
                solve_ladder(s, case, framework, configuration, 'nojump', window, 'nojump', normalized(reference['values']), psi0=state, relative_first=True)
    return window


def jumps_of(run):
    """The number of jumps of a trajectory, or their mean over an ensemble, wherever a result has it: a driver's run, or C++QED's."""
    return run['jumps'] if 'jumps' in run else (run.get('stats') or {}).get('jumps')


def trajectory_ladder(s, case, framework, configuration, seed, closed):
    """The trajectory of one seed on the ladder of tolerances: each run with its error against the same trajectory at TRAJECTORY_REFERENCE.

    With given random numbers a trajectory is a function of the tolerances, and converges as they tighten: its
    tightest run is its reference. The evolution between two jumps cannot stand in for this. An integrator may be
    far more accurate than it is asked to be between jumps (held back by stability, or by the instants of output) and
    still accurate only to the tolerance in the steps that look for the instant of a jump: C++QED is. The instant of
    a jump is looked for to the relative tolerance of each run, where a framework has a parameter for it.

    The jumps are part of a trajectory, so their number is compared like a value: relative to that of the reference.
    With fewer jumps than the inverse of the accuracy, that is to have the same number. Where a jump changes the state,
    the values say as much. Where it does not (a coherent state in a damped mode), the values do not depend on the
    instants of the jumps at all, and their number is all that tells how well these were found: C++QED at a tolerance
    of 1e-2 had every value within 1e-4 there, and one jump in sixty too many.

    The reference comes first. Then the ladder from the loosest tolerance on, which ends when two runs in a row are
    within a tenth of the tightest accuracy; and at once if an ensemble is out of the question at this size.
    closed: the values of the closed formula where there is one, to which each run is compared as well.
    """
    T = case.T
    allowed = s.time_limit / FEWEST_TRAJECTORIES
    within = min(TRAJECTORY_ACCURACIES) / 10
    runs = [{'rtol': TRAJECTORY_REFERENCE, 'atol': TRAJECTORY_REFERENCE * ATOL_RATIO[framework], 'repeats': 1},
            *[r for r in ladder_runs(s, framework) if r['rtol'] > 2 * TRAJECTORY_REFERENCE]]
    runs = [{**r, 'seeds': [seed], 'norm_tol': r['rtol']} for r in runs]

    def with_errors_against_itself(result):
        done = result.get('runs', [])
        if done and 'values' in done[0]:
            for r in done[1:]:
                if 'values' in r:
                    r['error_of_the_values'] = error_of(r['values'], done[0]['values'])
                    mine, its = jumps_of(r), jumps_of(done[0])
                    if mine is None or its is None:
                        r['error_of_the_jumps'], r['jumps_not_compared'] = 0., True
                    else:
                        r['error_of_the_jumps'] = abs(mine - its) / max(1., abs(its)) if math.isfinite(mine) and math.isfinite(its) else math.inf
                    r['error'] = max(r['error_of_the_values'], r['error_of_the_jumps'])
                    if closed is not None:
                        r['error_against_the_closed_formula'] = error_of(r['values'], closed)
        return result

    def hopeless(done):
        if done and 'values' not in done[0]:
            return ('the trajectory at the reference tolerance did not end within the patience of the session' if done[0].get('over_limit') else
                    'the trajectory at the reference tolerance failed')
        if any('skipped' in r for r in done) and not any('values' in r for r in done[1:]):
            return 'the trajectory at the reference tolerance took longer than the limit'
        solved = [r for r in done[1:] if 'values' in r]
        if solved and solved[0]['seconds'][-1] > allowed:
            return f'a trajectory takes {solved[0]["seconds"][-1]:.0f} s at the loosest tolerance: fewer than {FEWEST_TRAJECTORIES} within the limit'
        return None

    def enough(result):
        done = with_errors_against_itself(result).get('runs', [])
        solved = [r for r in done[1:] if 'values' in r]
        return hopeless(done) is not None or (len(solved) >= 2 and all(r['error'] <= within for r in solved[-2:]))

    if framework == 'cppqed':
        result = s.cppqed_runs(case, 'qjmc', configuration['picture']['trajectories'], T, runs, enough=enough)
    else:
        result = s.driver(case, framework, configuration, 'trajectories', T, runs, f'calibration-{seed}', enough=enough)
    done = with_errors_against_itself(result).get('runs', [])
    why = hopeless(done)
    if result.get('failure', '').startswith('stopped') or (why is not None and 'failed' not in why):
        result['too_slow'] = why or 'a trajectory does not end within the patience of the session'
    elif why is not None:
        result['no_reference'] = (str(done[0].get('error')) if done else result.get('failure', ''))[:300]
    result['reference_run'] = done[0] if done else None
    result['runs'] = done[1:] if done and 'values' in done[0] else []  # without a reference a run has no error
    return result


def tolerance_of_trajectories(calibrations, accuracy):
    """The run whose tolerances the trajectories of an ensemble get: of what each calibration trajectory needs for the accuracy, the median.

    So one trajectory that parts ways with its reference (a jump that goes the other way: a small difference can
    decide that) decides nothing.
    """
    needed = sorted((index if index is not None else math.inf, k) for k, c in enumerate(calibrations) for index in [chosen(c, accuracy)[0]])
    if not needed:
        return None
    index, k = needed[len(needed) // 2]
    return None if index == math.inf else calibrations[k]['runs'][index]


def trajectories(s, case, frameworks):
    """Stage 3 of the head of this file, for one case."""
    T = case.T
    closed = [case.closed(k * (T / INTERVALS)) for k in range(INTERVALS + 1)] if case.closed else None
    for framework in frameworks:
        for configuration in s.configurations(framework, 'trajectories', case):
            name = f'{framework}.{configuration["name"]}'
            if not (framework in ('cppqed', 'pyref') or model_is_right(s, case, framework, configuration)):
                continue
            first = s.path(case, f'{name}.trajectories-{TRAJECTORY_ACCURACIES[0]:g}.json')
            if os.path.exists(first):  # a session that was started again: what it left out stays out
                before = read_json(first)
                if before.get('too_slow') or before.get('left_out', '').startswith(('left out from', 'not run from')):
                    s.leave_out_from(framework, configuration, 'trajectories', case, before['left_out'])
            else:  # fewer than FEWEST_TRAJECTORIES within the limit, judged from the size before: not tried
                s.foresee(framework, configuration, 'trajectories', case, case.model.dimension * T, s.time_limit / FEWEST_TRAJECTORIES)

            # the tolerance of the trajectories: from single ones
            calibrations = []
            for seed in CALIBRATION_SEEDS:
                if s.left_out(framework, configuration, 'trajectories', case) is not None:
                    break
                calibration = s.unit(case, f'{name}.calibration-{seed}.ladder', lambda: trajectory_ladder(s, case, framework, configuration, seed, closed))
                calibrations.append(calibration)
                if calibration.get('too_slow'):  # also when the unit is read after a restart
                    s.leave_out_from(framework, configuration, 'trajectories', case, calibration['too_slow'])

            for accuracy in TRAJECTORY_ACCURACIES:
                at = tolerance_of_trajectories(calibrations, accuracy)

                def run(seeds):
                    one = {'rtol': at['rtol'], 'atol': at['atol'], 'norm_tol': at['rtol'], 'seeds': seeds, 'repeats': 1}
                    if framework == 'cppqed':
                        return s.cppqed_trajectories(case, configuration['picture']['trajectories'], T, one)
                    result = s.driver(case, framework, configuration, 'trajectories', T, [one], f'trajectories-{accuracy:g}-{len(seeds)}')
                    return result['runs'][0] if result.get('runs') else {'error': result.get('failure', 'no result')}

                def ensemble():
                    if (why := s.left_out(framework, configuration, 'trajectories', case)) is not None:
                        return {'framework': framework, 'accuracy': accuracy, 'left_out': why}
                    if at is None:
                        return {'framework': framework, 'accuracy': accuracy, 'left_out': 'no tolerance of the ladder gives single trajectories this accuracy'}
                    pilot = run([1, 2])
                    if 'seconds' not in pilot:
                        res = {'framework': framework, 'accuracy': accuracy, **pilot}
                        if pilot.get('over_limit') or str(pilot.get('error', '')).startswith('stopped'):  # they did not end
                            res.update(too_slow=True, left_out=f'a trajectory takes longer than {PATIENCE} times the limit')
                        return res
                    each = max(pilot['seconds'][-1] / 2, 1e-9)
                    # at least TRAJECTORIES of them if the time limit allows; more, for the statistics, while they are cheap
                    cheap = 0 if framework == 'pyref' else int((ENSEMBLE_SECONDS / 6 if s.smoke else ENSEMBLE_SECONDS) / each)
                    count = min(max(TRAJECTORIES, min(MOST_TRAJECTORIES, cheap)), int(s.time_limit / each))
                    if count < FEWEST_TRAJECTORIES:
                        return {'framework': framework, 'accuracy': accuracy, 'seconds_each': each, 'pilot': pilot, 'too_slow': True,
                                'left_out': f'a trajectory takes {each:.0f} s: fewer than {FEWEST_TRAJECTORIES} within the limit'}
                    result = run(list(range(1, count + 1)))
                    if 'seconds' in result:
                        result['seconds_each_mean'] = result['seconds'][-1] / result['trajectories']
                    return {'framework': framework, 'accuracy': accuracy, 'tolerance_from': f'single trajectories, each against itself at {TRAJECTORY_REFERENCE:g}',
                            **result, 'state': machine_state(s.core)}

                done = s.unit(case, f'{name}.trajectories-{accuracy:g}', ensemble)
                if done.get('too_slow') or done.get('left_out', '').startswith(('left out from', 'not run from')):  # also when the unit is read after a restart
                    s.leave_out_from(framework, configuration, 'trajectories', case, done['left_out'])
                if accuracy == TRAJECTORY_ACCURACIES[0] and 'seconds_each_mean' in done:  # the cheaper accuracy: it bounds both
                    s.took(framework, configuration, 'trajectories', case, done['seconds_each_mean'], case.model.dimension * T)


# ── the machine ───────────────────────────────────────────────────────────────────────────────────────────────────────

def machine_state(core):
    res = {'time': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}
    try:
        with open('/proc/loadavg') as f:
            res['load_average'] = ' '.join(f.read().split()[:3])
        if core is not None:
            with open('/proc/stat') as f:
                res['steal_ticks'] = next(int(l.split()[8]) for l in f if l.split()[0] == f'cpu{core}')
    except (OSError, StopIteration, IndexError):
        pass
    return res


def machine_description():
    res = {'machine': platform.machine(), 'system': f'{platform.system()} {platform.release()}'}
    try:
        lscpu = subprocess.run(['lscpu'], capture_output=True, text=True).stdout
        wanted = ('Model name', 'CPU(s)', 'Thread(s) per core', 'Core(s) per socket', 'Socket(s)', 'L1d cache', 'L2 cache', 'L3 cache',
                  'Hypervisor vendor', 'Virtualization type')
        res['lscpu'] = {k.strip(): v.strip() for k, _, v in (l.partition(':') for l in lscpu.splitlines()) if k.strip() in wanted}
        with open('/proc/meminfo') as f:
            res['memory'] = next(l.split(':')[1].strip() for l in f if l.startswith('MemTotal'))
    except OSError:
        pass
    return res


# ── the whole ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def collect(out):
    """Everything that the units left, in one file: what report.py reads."""
    units = {}
    root = os.path.join(out, 'units')
    for directory, _, files in sorted(os.walk(root)):
        for name in sorted(files):
            if name.endswith('.json'):
                system, size = os.path.relpath(directory, root).split(os.sep)
                units.setdefault(system, {}).setdefault(size, {})[name[:-len('.json')]] = read_json(os.path.join(directory, name))
    session = read_json(os.path.join(out, 'session.json'))
    write_json(os.path.join(out, 'results.json'), {**session, 'units': units})
    return os.path.join(out, 'results.json')


def models_only(build, suite_name):
    """The operators of every executable against its model, in a directory that is removed afterwards: True if all agree."""
    import tempfile
    agree = True
    with tempfile.TemporaryDirectory() as out:
        s = Session(out, build, {}, None, 1, 300., True)
        for system in cases.suite(suite_name):
            seen = set()
            for case in system['vector'] + system['matrix']:
                if case.size in seen or case.model.dimension > min(CHECK_DIMENSION, max(PYREF_DIMENSION.values())):
                    continue
                seen.add(case.size)
                operators = s.work(case, 'operators.txt')
                done = subprocess.run([s.executable(case), *case.args, *case.picture_args('Sch'), '--dumpOperators', operators], capture_output=True, text=True)
                if done.returncode:
                    check = {'ok': False, 'why': done.stderr.strip()[-300:] or f'exit code {done.returncode}'}
                else:
                    result = s.driver(case, 'pyref', CONFIGURATIONS['pyref'][0], 'check', case.T, [], 'check', operators=operators)
                    check = result.get('check') or {'ok': False, 'why': result.get('failure', 'no result')}
                agree &= bool(check.get('ok'))
                if 'K' in check:
                    print(f"{case.name:28s} {str(case.model.dims):24s} {'agrees' if check['ok'] else 'DIFFERS'}: the largest deviation of an element is "
                          f"{check['K']:.1e} in K, {max(check['J'], default=0.):.1e} in the jump operators ({len(check['J'])}), {check['psi0']:.1e} in the state")
                else:
                    print(f"{case.name:28s} {str(case.model.dims):24s} FAILED: {check.get('why')}")
    return agree


def option(args, name, default=None):
    return args[args.index(name) + 1] if name in args else default


def main():
    args = sys.argv[1:]
    valued = ('--build', '--drivers', '--suite', '--frameworks', '--systems', '--problems', '--core', '--rounds', '--label', '--commit', '--time-limit')
    positional = [a for i, a in enumerate(args) if not a.startswith('--') and (i == 0 or args[i - 1] not in valued)]
    if '--models-only' in args:
        if '--build' not in args or positional:
            sys.exit(__doc__)
        sys.exit(0 if models_only(os.path.abspath(option(args, '--build')), option(args, '--suite', 'smoke')) else 1)
    if len(positional) != 1:
        sys.exit(__doc__)
    out = os.path.abspath(positional[0])
    if '--collect' in args:
        print(collect(out))
        return
    build = option(args, '--build')
    if build is None:
        sys.exit(__doc__)
    suite_name = option(args, '--suite', 'full')
    drivers = read_json(option(args, '--drivers')) if '--drivers' in args else {}
    core = option(args, '--core')
    s = Session(out, os.path.abspath(build), drivers, core, int(option(args, '--rounds', 3)), float(option(args, '--time-limit', 1800)), suite_name == 'smoke')
    if s.runner and subprocess.run([*s.runner, 'true']).returncode:
        sys.exit(f'cannot pin to core {core}')

    available = ['cppqed', *s.drivers]
    frameworks = option(args, '--frameworks', ','.join(available)).split(',')
    if unknown := [f for f in frameworks if f not in available]:
        sys.exit(f'no such framework here: {", ".join(unknown)} (there are: {", ".join(available)})')
    if 'cppqed' not in frameworks:
        sys.exit('C++QED makes the references: it cannot be left out')
    systems = cases.suite(suite_name)
    if '--systems' in args:
        wanted = option(args, '--systems').split(',')
        if unknown := [w for w in wanted if w not in [x['system'] for x in systems]]:
            sys.exit(f'no such system: {", ".join(unknown)}')
        systems = [x for x in systems if x['system'] in wanted]

    problems = option(args, '--problems', 'master,nojump,trajectories').split(',')
    if unknown := [p for p in problems if p not in ('master', 'nojump', 'trajectories')]:
        sys.exit(f'no such problem: {", ".join(unknown)} (there are: master, nojump, trajectories)')

    commit = option(args, '--commit')
    if commit is None:
        commit = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True, cwd=HERE).stdout.strip()
        if subprocess.run(['git', 'status', '--porcelain', '--untracked-files=no'], capture_output=True, text=True, cwd=HERE).stdout.strip():
            commit += '-dirty'

    session_file = os.path.join(out, 'session.json')
    session = read_json(session_file) if os.path.exists(session_file) else {
        'label': option(args, '--label', ''), 'suite': suite_name, 'commit': commit, 'date': time.strftime('%Y-%m-%d'), 'core': core,
        'rounds': s.rounds, 'time_limit': s.time_limit, 'frameworks': frameworks, 'configurations': {f: CONFIGURATIONS[f] for f in frameworks},
        'accuracies': ACCURACIES, 'trajectory_accuracies': TRAJECTORY_ACCURACIES, 'ladder': LADDER, 'atol_ratio': ATOL_RATIO, 'problems': problems,
        'systems': [{**{k: x[k] for k in ('system', 'scanned', 'title')},
                     'dimensions': {str(case.size): case.model.dimension for case in x['vector'] + x['matrix']}} for x in systems],
        **machine_description(), 'starts': []}
    if session['commit'] != commit or session['suite'] != suite_name:
        sys.exit(f'{out} holds a session of the suite {session["suite"]} at the commit {session["commit"]}: another one needs a directory of its own')
    session['starts'].append(machine_state(core))
    write_json(session_file, session)

    # The models first, of every system. Then the problems of all the systems in the order of how much they evolve: the
    # elements of the density operator, or the amplitudes of the trajectories. What takes long comes last, and a session
    # that is stopped early has every system up to some cost. (The sizes of a system stay in their order, which leaving
    # out the larger ones relies on.)
    def stage(what, do):
        """What goes wrong in one stage must not end the session: it is logged, kept in session.json, and the next stage follows."""
        try:
            do()
        except Exception as e:
            log(f'FAILED: {what}: {type(e).__name__}: {e}\n' + traceback.format_exc())
            session.setdefault('errors', []).append({'stage': what, 'error': f'{type(e).__name__}: {e}', 'traceback': traceback.format_exc()[-3000:]})
            write_json(session_file, session)

    def vector_stage(case, system):
        if 'nojump' in problems:
            between_jumps(s, case, frameworks)
        if 'trajectories' in problems:
            if 'master' not in problems and case.model.dimension <= SMALL_MASTER:  # for the averages of the trajectories to be compared with
                for matrix_case in system['matrix']:
                    if matrix_case.size == case.size:
                        master_reference(s, matrix_case)
            trajectories(s, case, frameworks)

    for system in systems:
        for case in {c.size: c for c in system['vector'] + system['matrix']}.values():
            stage(f'the models of {case.name}', lambda: check_models(s, case, frameworks))
    if suite_name == 'smoke':
        # Also at the largest size at which the session that measures compares them. Large operators have large elements,
        # and whatever that does to a comparison has to show before that session, not in it: a model that is refused
        # there leaves its framework out. (The first session had an absolute tolerance, and lost a system's upper sizes.)
        of_this_session = {x['system'] for x in systems}
        for system in cases.suite('full'):
            compared = [c for c in system['vector'] + system['matrix'] if c.model.dimension <= CHECK_DIMENSION]
            if system['system'] in of_this_session and compared:
                case = max(compared, key=lambda c: c.model.dimension)
                stage(f'the models of {case.name}, the largest that are compared', lambda: check_models(s, case, frameworks))
    stages = [(case.model.dimension ** 2, 'matrix', system, case) for system in systems for case in system['matrix'] if 'master' in problems]
    stages += [(case.model.dimension * TRAJECTORIES, 'vector', system, case) for system in systems for case in system['vector']
               if 'nojump' in problems or 'trajectories' in problems]
    for _, kind, system, case in sorted(stages, key=lambda x: x[0]):
        if kind == 'matrix':
            log(f"{system['title']}: the master equation, size {case.size}")
            stage(f'the master equation of {case.name}', lambda: master_equation(s, case, frameworks))
        else:
            log(f"{system['title']}: trajectories, size {case.size}")
            stage(f'the trajectories of {case.name}', lambda: vector_stage(case, system))

    session['ends'] = session.get('ends', []) + [machine_state(core)]
    write_json(session_file, session)
    if session.get('errors'):
        log(f"{len(session['errors'])} stages FAILED in run.py itself (see above, and errors in session.json): the rest is complete")
    log('written', collect(out))


if __name__ == '__main__':
    main()
