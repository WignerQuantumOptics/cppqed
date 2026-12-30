#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The dynamiqs driver of the framework benchmarks (#80).

usage: dynamiqs_driver.py JOB.json RESULT.json        (protocol.py describes the two files)

Written for dynamiqs 0.3.7 (options as keyword arguments, dq.method, jssesolve), which computes with JAX.

The configuration of a job:
  layout    how the operators are stored: dia (only the diagonals that are not zero: the default of dynamiqs) or dense
  method    the ODE integrator: Tsit5 (the default), Dopri5, Dopri8

- **Double precision.** dynamiqs computes in single precision by default, where an accuracy of 1e-7 is out of
  reach whatever the tolerance. It is set to double here (dq.set_precision), which is what its documentation offers
  for that, and what the benchmarks of the QuantumToolbox.jl paper do with it.
- The operators are dynamiqs' tensor products of the model's local operators. dq.tensor has the last factor as the
  fast index, like numpy.kron, so the factor of axis 0 comes last.
- The master equation is solved in the matrix form, which is the default (vectorized=False).
- For the evolution between jumps sesolve is given the non-Hermitian Hamiltonian: it checks nothing and normalizes
  nothing, so the values are those of the state as it is, and the norm is one of them.
- Trajectories are jssesolve with the Event method: all of them in one call, which is how dynamiqs runs trajectories
  (it vectorizes over their random keys). Event has no default for how the instant of a click is found: it gets a
  root finder (Newton, as in dynamiqs' own tests), with one tolerance in every run, 1e-10, whatever the job asks
  for the instant of a jump: another root finder is another compilation, and a tighter one costs Newton an
  iteration. The random keys are split from one key, made of the first seed of the run.
- The tolerances are those of the job. run.py gives an absolute tolerance of a hundredth of the relative one, not
  the equal ones that dynamiqs has by default: with those, a loose relative tolerance leaves trajectories wrong
  (the root finder then fails, or it does not and the result is wrong all the same).

What is timed is the call of the solver until its values are there (JAX computes asynchronously). JAX compiles a
solver when it is first called with arrays of given shapes:
- for the master equation and the evolution between jumps, the first solution of a process, which is not counted
  (seconds_first_call), has the shapes of all the later ones: it is over a thousandth of the time, with as many
  instants of output. Tolerances are data, not shapes: a ladder compiles once;
- for trajectories the shapes include their number, so the first run of a process with a given number of
  trajectories is solved once before it is timed (seconds_compilation_and_first_solution): not counted either, but
  it doubles what an ensemble takes. A ladder of single trajectories compiles once.
"""
import platform
import time

import numpy as np

import diffrax
import jax
import jax.tree_util as jtu
import optimistix as optx

import dynamiqs as dq

import matrices
import protocol

MAX_STEPS = 2 ** 31 - 2  # of the integrator: never the limit (its default of 100000 raises an error where it is reached)
MOST_CLICKS = 10_000     # that a trajectory may have (the default of jssesolve): beyond it dynamiqs stops a trajectory without a word
CLICK_TOLERANCE = 1e-10  # of the root finder for the instant of a click, in every run


def run_job(job, result):
    model, config, times = job['model'], job['config'], np.array(job['times'], dtype=float)
    dq.set_precision('double')  # before any array is made
    dq.set_device('cpu')
    dq.set_layout(config.get('layout', 'dia'))
    dq.set_progress_meter(False)
    layout = {'dia': dq.dia, 'dense': dq.dense}[config.get('layout', 'dia')]
    dims = [int(d) for d in model['dims']]
    axes = range(len(dims))
    whole = tuple(reversed(dims))  # the dimensions in the order of the factors

    start = time.perf_counter()
    small = {name: dq.asqarray(np.asarray(matrices.local(model, name).toarray(), dtype=np.complex128), dims=(dims[model['local'][name]['axis']],), layout=layout)
             for name in model['local']}
    identities = [dq.eye(d, layout=layout) for d in dims]

    def operator(terms):
        total = None
        for (re, im), names in terms:
            on = {model['local'][name]['axis']: small[name] for name in names}
            term = complex(re, im) * dq.tensor(*[on.get(axis, identities[axis]) for axis in reversed(axes)])
            total = term if total is None else total + term
        return total

    def ket(amplitudes, dimensions):  # a state is dense whatever the layout of the operators
        return dq.asqarray(np.asarray(amplitudes, dtype=np.complex128).reshape(-1, 1), dims=tuple(dimensions), layout=dq.dense)

    H = operator(model['H'])
    c_ops = [operator(c['terms']) for c in model['c_ops']]
    e_ops = [operator(e['terms']) for e in model['e_ops']]
    product = dq.tensor(*[ket([complex(re, im) for re, im in model['psi0'][axis]], (dims[axis],)) for axis in reversed(axes)])
    psi0 = ket(matrices.read_state(job['psi0'], int(np.prod(dims))), whole) if job.get('psi0') else product
    # what a trajectory integrates between two jumps
    Hnh = H
    for c in c_ops:
        Hnh = Hnh - .5j * (c.dag() @ c)

    result.update(versions={'dynamiqs': dq.__version__, 'jax': jax.__version__, 'diffrax': diffrax.__version__, 'optimistix': optx.__version__,
                            'numpy': np.__version__, 'python': platform.python_version()},
                  seconds_setup=time.perf_counter() - start,
                  data_types={'H': type(H).__name__, 'psi0': type(psi0).__name__, 'dtype': str(H.dtype), 'devices': str(jax.devices())})

    if job.get('operators'):
        result.update(check=matrices.check(model, H.to_numpy(), [c.to_numpy() for c in c_ops], product.to_numpy().ravel(), job['operators']))
    if job['problem'] == 'check':
        return

    def integrator(run):
        return getattr(dq.method, config.get('method', 'Tsit5'))(rtol=run['rtol'], atol=run['atol'], max_steps=MAX_STEPS)

    def values_of(expects):  # for each instant the observables, from an array (observable, instant)
        expects = np.asarray(expects)  # here the values are waited for
        return [protocol.flatten(list(expects[:, k]), model) for k in range(expects.shape[1])]

    def master(run, times):
        return {'values': values_of(dq.mesolve(H, c_ops, psi0, times, exp_ops=e_ops, method=integrator(run), save_states=False).expects)}

    def nojump(run, times):
        return {'values': values_of(dq.sesolve(Hnh, psi0, times, exp_ops=e_ops, method=integrator(run), save_states=False).expects)}

    # One root finder for every run of the process: dynamiqs compiles anew for another one, tolerances included
    finder = optx.Newton(CLICK_TOLERANCE, CLICK_TOLERANCE, jtu.Partial(optx.rms_norm))

    def trajectories(run, times):
        seeds = [int(seed) for seed in run['seeds']]
        keys = jax.random.split(jax.random.key(seeds[0]), len(seeds))
        solved = dq.jssesolve(H, c_ops, psi0, times, keys, exp_ops=e_ops, method=dq.method.Event(noclick_method=integrator(run), root_finder=finder),
                              save_states=False, nmaxclick=MOST_CLICKS)
        expects = np.asarray(solved.expects)             # (trajectory, observable, instant), of normalized states
        clicks = np.asarray(solved.nclicks).sum(axis=-1)  # of each trajectory, over the jump operators
        if clicks.max() >= MOST_CLICKS:
            raise RuntimeError(f'a trajectory reached the {MOST_CLICKS} clicks that it may have: it was not followed to the end')
        each = [[protocol.flatten(list(expects[n, :, k]), model) for k in range(len(times))] for n in range(len(seeds))]
        return matrices.ensemble(each, clicks)

    if job['problem'] == 'trajectories':
        compiled = set()  # the numbers of trajectories that this process has solved for

        def compile_for(run):
            if len(run['seeds']) in compiled:
                return {}
            begin = time.perf_counter()
            trajectories(run, times)
            compiled.add(len(run['seeds']))
            return {'seconds_compilation_and_first_solution': time.perf_counter() - begin}

        protocol.timed_runs(job, result, lambda run: trajectories(run, times), prepare=compile_for)
        return

    solve = {'master': master, 'nojump': nojump}[job['problem']]
    if job.get('warmup') and job['runs']:
        start = time.perf_counter()
        solve(job['runs'][0], times * 1e-3)  # the shapes of the solutions that follow
        result.update(seconds_first_call=time.perf_counter() - start)
    protocol.timed_runs(job, result, lambda run: solve(run, times))


if __name__ == '__main__':
    protocol.main('dynamiqs', run_job)
