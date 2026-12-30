#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The QuTiP driver of the framework benchmarks (#80).

usage: qutip_driver.py JOB.json RESULT.json        (protocol.py describes the two files)

Written for QuTiP 5.4 (the class interface of the solvers, keyword-only options).

The configuration of a job:
  method        the ODE integrator: adams (the default of mesolve and sesolve), vern7 (the default of mcsolve), tsit5, …
  format        the storage of the operators: csr or dia
  matrix_form   master equation only: integrate ρ as a matrix (options["matrix_form"]) instead of with the Liouvillian
                as a matrix of the squared dimension, which is the default

What is timed is the construction of the solver and its run, as for every framework: the operators are built before.
For the master equation the construction is where QuTiP builds the Liouvillian.

- The operators are QuTiP's tensor products of the model's local operators. QuTiP has the last factor of a tensor
  product as the fast index, so the factor of axis 0 comes last.
- The master equation is left with QuTiP's normalization of the output (normalize_output, on by default), as C++QED
  normalizes ρ after every step; for the evolution between jumps it is switched off, since there the norm is a result.
- Trajectories run one after the other in the process (map: serial). norm_tol is what the job gives for the run (the
  relative tolerance of its integrator), norm_t_tol a hundredth of it (the ratio of QuTiP's defaults, 1e-4 and
  1e-6), and norm_steps 100 instead of 5, so that the search can get there.
"""
import platform
import time

import numpy as np
import scipy

import qutip

import matrices
import protocol

NSTEPS = 2 ** 31 - 2  # of the integrator between two instants of output: never the limit


def run_job(job, result):
    model, config, times = job['model'], job['config'], np.array(job['times'], dtype=float)
    dims, form = model['dims'], config.get('format', 'csr')
    axes = range(len(dims))

    start = time.perf_counter()
    small = {name: qutip.Qobj(matrices.local(model, name)) for name in model['local']}
    identities = [qutip.qeye(d, dtype='csr') for d in dims]

    def operator(terms):
        total = None
        for (re, im), names in terms:
            on = {model['local'][name]['axis']: small[name] for name in names}
            term = complex(re, im) * qutip.tensor(*[on.get(axis, identities[axis]) for axis in reversed(axes)])
            total = term if total is None else total + term
        return total.to(form)

    H = operator(model['H'])
    c_ops = [operator(c['terms']) for c in model['c_ops']]
    e_ops = [operator(e['terms']) for e in model['e_ops']]
    product = qutip.tensor(*[qutip.Qobj(np.array([complex(re, im) for re, im in model['psi0'][axis]])) for axis in reversed(axes)])
    psi0 = qutip.Qobj(matrices.read_state(job['psi0'], product.shape[0]), dims=product.dims) if job.get('psi0') else product
    # what a trajectory integrates between two jumps
    Hnh = H
    for c in c_ops:
        Hnh = Hnh - .5j * (c.dag() * c)
    Hnh = Hnh.to(form)

    result.update(versions={'qutip': qutip.__version__, 'numpy': np.__version__, 'scipy': scipy.__version__, 'python': platform.python_version()},
                  seconds_setup=time.perf_counter() - start, data_types={'H': type(H.data).__name__, 'psi0': type(psi0.data).__name__})

    if job.get('operators'):
        result.update(check=matrices.check(model, H.full(), [c.full() for c in c_ops], product.full().ravel(), job['operators']))
    if job['problem'] == 'check':
        return

    def options(run, **more):
        return {'method': config['method'], 'atol': run['atol'], 'rtol': run['rtol'], 'nsteps': NSTEPS, 'progress_bar': '', 'store_states': False, **more}

    def values_of(expect):  # for each instant the observables, from an array of the instants for each observable
        return [protocol.flatten([e[k] for e in expect], model) for k in range(len(expect[0]))]

    def master(run, times):
        more = {'matrix_form': True} if config.get('matrix_form') else {}
        solver = qutip.MESolver(H, c_ops, options=options(run, **more))
        return {'values': values_of(solver.run(qutip.ket2dm(psi0), times, e_ops=e_ops).expect)}

    def nojump(run, times):
        solver = qutip.SESolver(Hnh, options=options(run, normalize_output=False))
        return {'values': values_of(solver.run(psi0, times, e_ops=e_ops).expect)}

    def trajectories(run, times):
        norm_tol = run.get('norm_tol', 1e-4)
        solver = qutip.MCSolver(H, c_ops, options=options(run, map='serial', keep_runs_results=True, norm_tol=norm_tol, norm_t_tol=norm_tol * 1e-2, norm_steps=100))
        seeds = [int(seed) for seed in run['seeds']]
        solved = solver.run(psi0, times, ntraj=len(seeds), e_ops=e_ops, seeds=seeds)
        runs = [np.asarray(e) for e in solved.runs_expect]  # for each observable (trajectory, instant)
        each = [[protocol.flatten([e[n][k] for e in runs], model) for k in range(len(times))] for n in range(len(seeds))]
        return matrices.ensemble(each, [len(c) for c in solved.col_times])

    solve = {'master': master, 'nojump': nojump, 'trajectories': trajectories}[job['problem']]
    if job.get('warmup') and job['runs']:
        start = time.perf_counter()
        solve({**job['runs'][0], 'seeds': job['runs'][0].get('seeds', [0])[:1]}, np.array([0., times[1] * 1e-3]))
        result.update(seconds_first_call=time.perf_counter() - start)
    protocol.timed_runs(job, result, lambda run: solve(run, times))


if __name__ == '__main__':
    protocol.main('qutip', run_job)
