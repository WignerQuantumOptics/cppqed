# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""What run.py and the drivers of the frameworks agree on (#80). Standard library only.

A driver is a program `driver JOB.json RESULT.json` that solves one problem of one system with one framework, at
a list of tolerances, and times each solution. run.py writes the job and reads the result.

The job:
  model       file of the system (cases.Model.json): dims, local operators, H, c_ops, e_ops, psi0
  operators   file that the C++QED executable wrote with --dumpOperators, or null. If given, the driver compares the
              operators and the initial state that it built with it, and reports the largest deviations
  problem     "check": only that comparison
              "master": the master equation from the pure initial state
              "nojump": dψ/dt = (-iH - ½ΣJ†J)ψ, what a trajectory integrates between two jumps; the state is not
                        normalized, and neither are the values
              "trajectories": quantum-jump trajectories, one for each seed; the values are their mean
  psi0        file of an initial state (raw doubles: real and imaginary part of each amplitude, axis 0 fastest), or
              null for the product state of the model
  times       the instants at which the observables are evaluated, the first of them 0
  config      what the framework is asked to use: its integrator, its operator format, …
  runs        a list of {rtol, atol, repeats, …}; for trajectories also {seeds, norm_tol}
  time_limit  seconds; after a solution that took longer, the remaining runs are skipped
  stop        a file: if it exists before a run, that run and the remaining ones are left, without a word in the result
              (run.py makes it when the runs so far are all it needs, so that a ladder can be one process and still end early)
  warmup      whether to solve once before timing (the just-in-time compilation of Julia and of JAX)

The result, written again after every run, so that a driver that is killed leaves what it had:
  framework, versions, config, threads
  check       {K, J: [...], psi0, ok} with the largest deviation of each operator from the C++QED one: of an element,
              on the scale of the largest element of the operator where that is above 1
  seconds_setup       building the operators
  seconds_first_call  the warm-up solution
  runs        for each run of the job, in its order: {rtol, atol, seconds: [one for each repeat], values, …},
              or {skipped: why}, or {error: message}
              values: for each instant the observables in the order of e_ops, a complex one as two numbers
              trajectories: values is the mean, and there are sem (its standard error), jumps and jumps_sem
              (the mean number of jumps of a trajectory), trajectories
  finished    true at the end
"""
import array
import json
import os
import sys
import time

# How far an operator may be from the C++QED one, element by element, on the scale of its largest element where that
# is above 1. (It was an absolute tolerance at first: a Kerr term at a cutoff of 1024 has elements of 5e5, and
# rounding alone was 6e-11 then.)
CHECK_TOLERANCE = 1e-12


def read_job(path):
    with open(path) as f:
        job = json.load(f)
    with open(job['model']) as f:
        job['model'] = json.load(f)
    return job


class Result:
    """The result file, rewritten atomically whenever something is added."""

    def __init__(self, path, framework, job):
        self.path = path
        self.data = {'framework': framework, 'config': job.get('config', {}), 'problem': job['problem'], 'runs': [], 'finished': False}

    def update(self, **entries):
        self.data.update(entries)
        self.write()

    def add_run(self, run):
        self.data['runs'].append(run)
        self.write()

    def write(self):
        with open(self.path + '.part', 'w') as f:
            json.dump(self.data, f)
        os.replace(self.path + '.part', self.path)

    def finish(self):
        self.update(finished=True)


def read_operators(path):
    """The file of --dumpOperators: {'dims', 'K': {(row, column): value}, 'J': [(label, {…})], 'psi': [amplitudes]}."""
    with open(path) as f:
        lines = f.read().splitlines()
    if not lines or lines[0] != 'cppqed-frameworks-benchmark operators 1':
        raise ValueError(f'{path} is not a file of operators')
    res = {'J': []}
    k = 1
    while k < len(lines):
        head = lines[k].split(None, 2)
        k += 1
        if head[0] == 'dims':
            res['dims'] = [int(d) for d in lines[k - 1].split()[2:]]
        elif head[0] in ('K', 'J'):
            count = int(head[1])
            matrix = {}
            for line in lines[k:k + count]:
                i, j, re, im = line.split()
                matrix[int(i), int(j)] = complex(float(re), float(im))
            k += count
            if head[0] == 'K':
                res['K'] = matrix
            else:
                res['J'].append((head[2] if len(head) > 2 else '', matrix))
        elif head[0] == 'psi':
            count = int(head[1])
            res['psi'] = [complex(*map(float, line.split())) for line in lines[k:k + count]]
            k += count
        elif head[0] == 'end':
            return res
        else:
            raise ValueError(f'{path}: unexpected line {lines[k - 1]!r}')
    raise ValueError(f'{path} is cut short')


def read_state(path, dimension):
    """A raw state as a list of complex numbers."""
    data = array.array('d')
    with open(path, 'rb') as f:
        data.frombytes(f.read())
    if len(data) != 2 * dimension:
        raise ValueError(f'{path} holds {len(data) // 2} amplitudes, not {dimension}')
    return [complex(data[2 * i], data[2 * i + 1]) for i in range(dimension)]


def flatten(values, model):
    """The expectation values of e_ops as the numbers of the output: a complex one as two."""
    res = []
    for v, e in zip(values, model['e_ops']):
        v = complex(v)
        res += [v.real, v.imag] if e['complex'] else [v.real]
    return res


def timed_runs(job, result, solve, prepare=None):
    """The runs of a job: solve(run) -> the entries of the result besides the time. A run that fails is recorded and the next one tried.

    prepare(run), if given, is called before the solutions of a run are timed, for what a framework compiles for a
    run (JAX, for each tolerance); what it returns goes into the result of the run as well.
    """
    limit = job.get('time_limit')
    over = None
    for run in job['runs']:
        if job.get('stop') and os.path.exists(job['stop']):  # run.py has what it needs: the remaining runs are left
            break
        entry = {k: run[k] for k in ('rtol', 'atol') if k in run}
        if over is not None:
            result.add_run({**entry, 'skipped': f'a run before this took {over:.0f} s, over the limit of {limit:.0f} s'})
            continue
        try:
            if prepare is not None:
                entry.update(prepare(run) or {})
            seconds = []
            for _ in range(run.get('repeats', 1)):
                start = time.perf_counter()
                solved = solve(run)
                seconds.append(time.perf_counter() - start)
                if limit and seconds[-1] > limit:
                    over = seconds[-1]
                    break
            result.add_run({**entry, 'seconds': seconds, **solved})
        except Exception as e:  # recorded: one failing tolerance must not lose the others
            result.add_run({**entry, 'error': f'{type(e).__name__}: {e}'[:2000]})


def main(framework, run_job):
    """The command line of a driver. run_job(job, result) does the work."""
    if len(sys.argv) != 3:
        sys.exit(f'usage: {os.path.basename(sys.argv[0])} JOB.json RESULT.json')
    job = read_job(sys.argv[1])
    result = Result(sys.argv[2], framework, job)
    result.write()
    run_job(job, result)
    result.finish()
