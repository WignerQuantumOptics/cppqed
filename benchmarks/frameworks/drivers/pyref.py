#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The reference driver of the framework benchmarks (#80): every problem of the protocol in plain Python.

usage: pyref.py JOB.json RESULT.json        (protocol.py describes the two files)

It is not one of the frameworks that are compared, and its times mean nothing. It is here for three things:
- it builds the operators from the model with nothing but the definitions, so its comparison with the operators that
  the C++QED executable wrote out checks the model against C++QED on any machine that has Python;
- it solves the problems independently of every framework (a Dormand-Prince 5(4) integrator written out below), at
  sizes of a few dozen levels, which is what the smoke session compares all the others with;
- it shows what a driver has to do.

The operators are sparse, a list of rows, each a list of (column, value).
"""
import math
import random

import protocol


# ── operators from the model ──────────────────────────────────────────────────────────────────────────────────────────

def full_operator(model, terms):
    """Σ coefficient × the product of the local operators of a term, as a list of {column: value} for each row.

    The flat index has the index of axis 0 as its fast one.
    """
    dims = model['dims']
    strides = [1]
    for d in dims[:-1]:
        strides.append(strides[-1] * d)
    rows = [{} for _ in range(math.prod(dims))]
    for (re, im), names in terms:
        factors = {model['local'][name]['axis']: model['local'][name]['entries'] for name in names}
        assert len(factors) == len(names), f'two operators of a term on the same axis: {names}'
        # the elements of the product on the axes that have a factor …
        elements = [(0, 0, complex(re, im))]
        for axis, entries in factors.items():
            elements = [(r + i * strides[axis], c + j * strides[axis], v * complex(x, y)) for r, c, v in elements for i, j, x, y in entries]
        # … for every state of the axes that have none
        offsets = [0]
        for axis, d in enumerate(dims):
            if axis not in factors:
                offsets = [o + i * strides[axis] for o in offsets for i in range(d)]
        for r, c, v in elements:
            for o in offsets:
                rows[r + o][c + o] = rows[r + o].get(c + o, 0) + v
    return rows


def adjoint(a):
    res = [{} for _ in a]
    for i, row in enumerate(a):
        for j, v in row.items():
            res[j][i] = v.conjugate()
    return res


def matmul(a, b):
    res = []
    for row in a:
        acc = {}
        for k, u in row.items():
            for j, v in b[k].items():
                acc[j] = acc.get(j, 0) + u * v
        res.append(acc)
    return res


def packed(a):
    """For applying: the rows as lists of pairs."""
    return [list(row.items()) for row in a]


def apply(a, x):
    return [sum(v * x[j] for j, v in row) for row in a]


class System:
    def __init__(self, model):
        self.model = model
        self.dimension = math.prod(model['dims'])
        self.H = full_operator(model, model['H'])
        self.J = [full_operator(model, c['terms']) for c in model['c_ops']]
        # K = -iH - ½ΣJ†J
        self.K = [{j: -1j * v for j, v in row.items()} for row in self.H]
        for J in self.J:
            for i, row in enumerate(matmul(adjoint(J), J)):
                for j, v in row.items():
                    self.K[i][j] = self.K[i].get(j, 0) - .5 * v
        self.e_ops = [packed(full_operator(model, e['terms'])) for e in model['e_ops']]
        psi = [1.]
        for amplitudes in model['psi0']:  # axis 0 fastest: each further axis is the slower index
            psi = [complex(re, im) * v for re, im in amplitudes for v in psi]
        self.psi0 = psi

    def check(self, path):
        """The largest deviation of each operator from the one that C++QED wrote out: of an element, on the scale of the largest one where that is above 1."""
        reference = protocol.read_operators(path)
        if reference['dims'] != self.model['dims']:
            return {'ok': False, 'why': f"dimensions {reference['dims']} in the file, {self.model['dims']} in the model"}

        def deviation(rows, matrix):
            mine = {(i, j): v for i, row in enumerate(rows) for j, v in row.items()}
            scale = max(1., max((abs(v) for v in matrix.values()), default=0.))
            return max((abs(mine.get(ij, 0) - matrix.get(ij, 0)) for ij in mine.keys() | matrix.keys()), default=0.) / scale

        res = {'K': deviation(self.K, reference['K']), 'J': [], 'labels': [label for label, _ in reference['J']],
               'psi0': max(abs(a - b) for a, b in zip(self.psi0, reference['psi']))}
        if len(reference['J']) != len(self.J):
            return {**res, 'ok': False, 'why': f"{len(reference['J'])} jump operators in the file, {len(self.J)} in the model"}
        res['J'] = [deviation(J, matrix) for J, (_, matrix) in zip(self.J, reference['J'])]
        res['ok'] = max([res['K'], res['psi0'], *res['J']]) <= protocol.CHECK_TOLERANCE
        return res


# ── an integrator: Dormand-Prince 5(4), adaptive ──────────────────────────────────────────────────────────────────────

A = [[], [1 / 5], [3 / 40, 9 / 40], [44 / 45, -56 / 15, 32 / 9], [19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729],
     [9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656], [35 / 384, 0., 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84]]
E = [71 / 57600, 0., -71 / 16695, 71 / 1920, -17253 / 339200, 22 / 525, -1 / 40]  # the fifth-order weights minus the fourth-order ones


def rk_step(f, y, h):
    """One step of the size h: the new y, and the estimate of its error."""
    k = [f(y)]
    for a in A[1:]:
        k.append(f([yi + h * sum(c * kj[i] for c, kj in zip(a, k) if c) for i, yi in enumerate(y)]))
    new = [yi + h * sum(c * kj[i] for c, kj in zip(A[6], k) if c) for i, yi in enumerate(y)]
    error = [h * sum(c * kj[i] for c, kj in zip(E, k) if c) for i in range(len(y))]
    return new, error


class Integrator:
    def __init__(self, f, rtol, atol):
        self.f, self.rtol, self.atol, self.h, self.steps = f, rtol, atol, None, 0

    def step(self, y, limit):
        """An accepted step of at most `limit`: the new y and the size of the step. The trial size of the next step is kept."""
        h = min(self.h or limit, limit)
        while True:
            new, error = rk_step(self.f, y, h)
            norm = math.sqrt(sum((abs(e) / (self.atol + self.rtol * max(abs(a), abs(b)))) ** 2 for e, a, b in zip(error, y, new)) / len(y))
            factor = min(5., max(.2, .9 * norm ** -.2)) if norm > 0 else 5.
            if norm <= 1.:
                self.steps += 1
                # a step that was cut for the limit says nothing about the size that the tolerance allows
                self.h = max(self.h or 0., h * factor) if h == limit else h * factor
                return new, h
            h *= factor

    def advance(self, y, t, target):
        while t < target:
            y, h = self.step(y, target - t)
            t = target if target - (t + h) < 1e-14 * max(1., abs(target)) else t + h
        return y


# ── the three problems ────────────────────────────────────────────────────────────────────────────────────────────────

def expectations(e_ops, psi):
    return [sum(a.conjugate() * b for a, b in zip(psi, apply(op, psi))) for op in e_ops]


def nojump(system, psi, times, rtol, atol):
    K = packed(system.K)
    integrator = Integrator(lambda y: apply(K, y), rtol, atol)
    values = [protocol.flatten(expectations(system.e_ops, psi), system.model)]
    for t0, t1 in zip(times, times[1:]):
        psi = integrator.advance(psi, t0, t1)
        values.append(protocol.flatten(expectations(system.e_ops, psi), system.model))
    return {'values': values, 'stats': {'steps': integrator.steps}}


def master(system, psi, times, rtol, atol):
    """dρ/dt = Kρ + ρK† + ΣJρJ†, with ρ as the list of its rows one after the other."""
    D = system.dimension
    K = packed(system.K)
    Js = [packed(J) for J in system.J]

    def left(a, rho):   # aρ
        res = []
        for row in a:
            acc = [0j] * D
            for k, v in row:
                base = k * D
                for j in range(D):
                    acc[j] += v * rho[base + j]
            res += acc
        return res

    def right(rho, a):  # ρa†
        return [sum(rho[i * D + k] * v.conjugate() for k, v in row) for i in range(D) for row in a]

    def f(rho):
        res = [x + y for x, y in zip(left(K, rho), right(rho, K))]
        for J in Js:
            res = [x + y for x, y in zip(res, right(left(J, rho), J))]
        return res

    def values_of(rho):  # Tr(ρO) = Σ_ij ρ_ij O_ji
        return protocol.flatten([sum(v * rho[i * D + j] for j, row in enumerate(op) for i, v in row) for op in system.e_ops], system.model)

    rho = [a * b.conjugate() for a in psi for b in psi]
    integrator = Integrator(f, rtol, atol)
    values = [values_of(rho)]
    for t0, t1 in zip(times, times[1:]):
        rho = integrator.advance(rho, t0, t1)
        values.append(values_of(rho))
    return {'values': values, 'stats': {'steps': integrator.steps}}


def trajectory(system, psi, times, rtol, atol, norm_tol, rng):
    """A quantum-jump trajectory with the integrating algorithm: the norm decays to a random threshold, where a jump comes.

    A step that takes the norm below the threshold is repeated from its start with a shorter size, by bisection,
    until the norm is at the threshold within norm_tol.
    """
    K = packed(system.K)
    Js = [packed(J) for J in system.J]
    f = lambda y: apply(K, y)
    integrator = Integrator(f, rtol, atol)
    normSqr = lambda y: sum(abs(v) ** 2 for v in y)
    values, jumps, t, threshold = [], 0, times[0], rng.random()

    def record():
        n = normSqr(psi)
        values.append(protocol.flatten([v / n for v in expectations(system.e_ops, psi)], system.model))

    record()
    for target in times[1:]:
        while t < target:
            new, h = integrator.step(psi, target - t)
            if normSqr(new) > threshold + norm_tol:
                psi, t = new, (target if target - (t + h) < 1e-14 * max(1., abs(target)) else t + h)
                continue
            lo, hi = 0., h  # the jump is within this step
            for _ in range(60):
                if abs(normSqr(new) - threshold) < norm_tol:
                    break
                h = (lo + hi) / 2
                new, _ = rk_step(f, psi, h)
                if normSqr(new) > threshold:
                    lo = h
                else:
                    hi = h
            psi, t = new, t + h
            images = [apply(J, psi) for J in Js]
            rates = [normSqr(image) for image in images]
            pick = rng.random() * sum(rates)
            which = 0
            while which + 1 < len(rates) and pick >= rates[which]:
                pick -= rates[which]
                which += 1
            norm = math.sqrt(rates[which])
            psi = [v / norm for v in images[which]]
            jumps += 1
            threshold = rng.random()
        record()
    return values, jumps


def trajectories(system, psi, times, run):
    total, squares, jumps = None, None, []
    for seed in run['seeds']:
        values, n = trajectory(system, list(psi), times, run['rtol'], run['atol'], run.get('norm_tol', 1e-6), random.Random(seed))
        jumps.append(n)
        if total is None:
            total = [[0.] * len(row) for row in values]
            squares = [[0.] * len(row) for row in values]
        for k, row in enumerate(values):
            for j, v in enumerate(row):
                total[k][j] += v
                squares[k][j] += v * v
    n = len(run['seeds'])
    mean = [[v / n for v in row] for row in total]
    sem = [[math.sqrt(max(0., s / n - m * m) / max(n - 1, 1)) for s, m in zip(srow, mrow)] for srow, mrow in zip(squares, mean)]
    jm = sum(jumps) / n
    return {'values': mean, 'sem': sem, 'trajectories': n, 'jumps': jm,
            'jumps_sem': math.sqrt(max(0., sum(j * j for j in jumps) / n - jm * jm) / max(n - 1, 1))}


def run_job(job, result):
    import platform
    import time
    start = time.perf_counter()
    system = System(job['model'])
    result.update(versions={'python': platform.python_version()}, threads=1, seconds_setup=time.perf_counter() - start)
    if job.get('operators'):
        result.update(check=system.check(job['operators']))
    if job['problem'] == 'check':
        return
    psi = protocol.read_state(job['psi0'], system.dimension) if job.get('psi0') else system.psi0
    times = job['times']
    solve = {'nojump': lambda run: nojump(system, psi, times, run['rtol'], run['atol']),
             'master': lambda run: master(system, psi, times, run['rtol'], run['atol']),
             'trajectories': lambda run: trajectories(system, psi, times, run)}[job['problem']]
    protocol.timed_runs(job, result, solve)


if __name__ == '__main__':
    protocol.main('pyref', run_job)
