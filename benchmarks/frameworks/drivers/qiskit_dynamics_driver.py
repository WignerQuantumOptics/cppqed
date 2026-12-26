#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The Qiskit Dynamics driver of the framework benchmarks (#80).

usage: qiskit_dynamics_driver.py JOB.json RESULT.json        (protocol.py describes the two files)

Written for Qiskit Dynamics 0.6.0, its last release (the repository was archived in October 2025), with qiskit 1.3.0
and, for the JAX configurations, jax 0.7.2.

Qiskit Dynamics solves the Schrödinger and the Lindblad equation; it has no quantum-jump trajectories. It has no
operators of its own either: a model is given as arrays, here the model's matrices (matrices.py). Its Solver wants
them dense whatever it stores them as, which bounds the dimension that it can be given.

The configuration of a job:
  array_library   how the Solver stores and applies the operators: numpy (dense, the default), jax (dense, compiled),
                  jax_sparse, scipy_sparse
  method          the ODE integrator: DOP853 (the default: SciPy's, of order 8), RK45 (SciPy's Dormand-Prince 5(4)),
                  jax_odeint (JAX's Dormand-Prince 5(4))
  frame           true: the rotating frame of the diagonal of the Hamiltonian, which is what the documentation
                  recommends with sparse operators, and the counterpart of the unitary part of C++QED's interaction
                  picture (a frame is unitary here: it cannot take the decay)
  jit             true: the solution is compiled with jax.jit, as the documentation does. The tolerances are fixed
                  at compilation, so every run is compiled, and its first solution is not counted

What is timed is the construction of the Solver, the solution, taking the states out of the rotating frame, and the
expectation values, which the Solver doesn't calculate: it returns the states at the instants of output.

- The master equation is solved in the matrix form (vectorized=False, the default).
- For the evolution between jumps the Hamiltonian is not Hermitian, so its validation is switched off.
- scipy_sparse rounds the operators to 10 decimals (the Solver's `decimals`): an error of that size is the model's.
"""
import platform
import time

import numpy as np
import scipy

import matrices
import protocol


def run_job(job, result):
    model, config, times = job['model'], job['config'], np.array(job['times'], dtype=float)
    library, method = config.get('array_library'), config.get('method', 'DOP853')
    uses_jax = (library or '').startswith('jax') or method.startswith('jax') or config.get('jit')
    try:  # double precision, before anything makes a JAX array; without JAX only the configurations that need it fail
        import jax
        jax.config.update('jax_enable_x64', True)
    except ImportError:
        if uses_jax:
            raise
    import qiskit
    import qiskit_dynamics
    from qiskit_dynamics import Solver

    start = time.perf_counter()
    H = matrices.full(model, model['H'])
    c_ops = [matrices.full(model, c['terms']) for c in model['c_ops']]
    e_ops = [matrices.full(model, e['terms']) for e in model['e_ops']]
    product = matrices.product_state(model)
    psi0 = matrices.read_state(job['psi0'], product.size) if job.get('psi0') else product
    Hnh = (1j * matrices.generator(H, c_ops)).tocsr()  # H - (i/2)ΣJ†J
    # the Solver takes dense arrays
    dense = {'H': H.toarray(), 'Hnh': Hnh.toarray(), 'c_ops': [c.toarray() for c in c_ops]}
    versions = {'qiskit-dynamics': qiskit_dynamics.__version__, 'qiskit': qiskit.__version__, 'numpy': np.__version__, 'scipy': scipy.__version__,
                'python': platform.python_version()}
    if uses_jax:
        versions['jax'] = jax.__version__
    result.update(versions=versions, seconds_setup=time.perf_counter() - start)

    if job.get('operators'):
        result.update(check=matrices.check(model, H, c_ops, product, job['operators']))
    if job['problem'] == 'check':
        return

    kind = job['problem']
    if kind not in ('master', 'nojump'):
        raise ValueError(f'Qiskit Dynamics has no solver for {kind}')

    def expectations(states, instants):
        """For each instant the expectation values, of the density matrices or of the state vectors that the Solver returned."""
        values = []
        for y in states:
            y = np.asarray(y)
            if kind == 'master':  # Tr(ρO) = Σ O_ij ρ_ji
                values.append(protocol.flatten([O.multiply(y.T).sum() for O in e_ops], model))
            else:
                values.append(protocol.flatten([np.vdot(y, O @ y) for O in e_ops], model))
        return values

    def make_solver():
        more = {}
        if library:
            more['array_library'] = library
        if config.get('frame'):
            more['rotating_frame'] = np.real(np.diag(dense['H'])).copy()
        if kind == 'master':
            return Solver(static_hamiltonian=dense['H'], static_dissipators=dense['c_ops'], **more)
        return Solver(static_hamiltonian=dense['Hnh'], validate=False, **more)

    y0 = np.outer(psi0, psi0.conj()) if kind == 'master' else np.array(psi0, dtype=complex)

    def out_of_frame(solver, states, instants):
        if not config.get('frame'):
            return states
        frame = solver.model.rotating_frame
        if kind == 'master':
            return [frame.operator_out_of_frame(t, np.asarray(y)) for t, y in zip(instants, states)]
        return [frame.state_out_of_frame(t, np.asarray(y)) for t, y in zip(instants, states)]

    def solve(run, instants):
        solver = make_solver()
        solved = solver.solve(t_span=[float(instants[0]), float(instants[-1])], y0=y0, t_eval=instants, method=method, atol=run['atol'], rtol=run['rtol'])
        return {'values': expectations(out_of_frame(solver, solved.y, instants), instants)}

    # A compiled configuration: the tolerances are fixed when JAX compiles, so each run has a compilation of its own,
    # which is done, with a first solution, before the run is timed
    compiled = {}

    def compile_for(run):
        solver = make_solver()
        span = [float(times[0]), float(times[-1])]
        function = jax.jit(lambda y: solver.solve(t_span=span, y0=y, t_eval=times, method=method, atol=run['atol'], rtol=run['rtol']).y)
        begin = time.perf_counter()
        function(y0).block_until_ready()
        compiled.update(solver=solver, function=function)
        return {'seconds_compilation_and_first_solution': time.perf_counter() - begin}

    def solve_compiled(run):
        states = compiled['function'](y0).block_until_ready()
        return {'values': expectations(out_of_frame(compiled['solver'], np.asarray(states), times), times)}

    if config.get('jit'):
        protocol.timed_runs(job, result, solve_compiled, prepare=compile_for)
        return
    if job.get('warmup') and job['runs']:
        start = time.perf_counter()
        solve(job['runs'][0], np.array([0., times[1] * 1e-3]))
        result.update(seconds_first_call=time.perf_counter() - start)
    protocol.timed_runs(job, result, lambda run: solve(run, times))


if __name__ == '__main__':
    protocol.main('qiskit-dynamics', run_job)
