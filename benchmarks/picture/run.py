#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""What the interaction picture brings end to end (#91): the driver.

usage: run.py BUILD_DIR OUTPUT.json [--label TEXT] [--timings] [--quick]

Runs the executables of examples/ (from BUILD_DIR/examples) in the Schrödinger picture (Sch), in the unitary part of
the interaction picture (UIP) and in the interaction picture (IP), each over a ladder of tolerances of the ODE engine,
and records for every run the error against a reference, the steps of the ODE engine, the evaluations of the
right-hand side, and the wall time. report.py turns OUTPUT.json into tables: the cost of each picture at equal accuracy.

The cases:
- mode:   a damped, detuned mode as a quantum-jump trajectory (mode_qjmc). The state stays coherent, so the reference
          is a closed formula, whenever the jumps come. Swept over the cutoff and over the detuning.
          - driven: from the vacuum, with the drive set for one photon in the steady state at any detuning, which
            takes a drive as strong as the detuning; the amplitude overshoots to twice its steady value on the way.
          - free:   no drive, from a coherent state of four photons, which decays.
- jc:     the Jaynes-Cummings system under the master equation (jc_master), which is deterministic. The reference is the
          run in the Schrödinger picture at the tightest tolerance. Swept over the detuning of the qubit and the mode
          from the drive, and over the coupling.

Steps and evaluations don't depend on the machine. Wall times do: record them for quotation only with --timings, on a
quiet reference machine (then every run is repeated three times, and the shortest time kept).
"""
import cmath
import json
import math
import os
import platform
import subprocess
import sys
import time

PICTURES = ['Sch', 'UIP', 'IP']

# relative tolerances 1e-3 … 1e-10, two for each decade; the absolute one follows it at 1e-6 of it, as with the defaults
LADDER = [10 ** (-k / 2) for k in range(6, 21)]


def numbers(line):
    res = []
    for tok in line.split():
        if tok.startswith('('):
            re_, im = tok.strip('()').split(',')
            res += [float(re_), float(im)]
        else:
            res.append(float(tok))
    return res


def run(executable, args, repeat):
    """The data lines as numbers, the outro, and the shortest wall time of `repeat` runs."""
    best = math.inf
    for _ in range(repeat):
        start = time.perf_counter()
        result = subprocess.run([executable, *map(str, args)], capture_output=True, text=True)
        best = min(best, time.perf_counter() - start)
        if result.returncode:
            return None, {'error': result.stderr.strip()[-300:]}, best
    lines = result.stdout.splitlines()
    data = [numbers(l) for l in lines if l.strip() and not l.startswith('#')]
    outro = next(json.loads(l[len('# OUTRO: '):]) for l in lines if l.startswith('# OUTRO: '))
    return data, outro, best


def record(data, outro, seconds, error):
    ode = outro['ODE_Engine']
    res = {'error': error, 'steps': ode['nSteps'], 'failedSteps': ode['nFailedSteps'], 'evaluations': ode['nDerivsCalls'], 'seconds': seconds}
    if 'QJMC' in outro:
        res['jumps'] = len(outro['QJMC']['Jump trajectory'])
        res['searchIterations'] = outro['QJMC']['bisectMaxIter']
    if 'Master' in outro:
        res['maxTraceDeviation'] = outro['Master']['maxTraceDeviation']
    return res


def tolerances(epsRel):
    return ['--epsRel', f'{epsRel:.3e}', '--epsAbs', f'{epsRel * 1e-6:.3e}']


def mode_cases(quick):
    """kappa = 1."""
    cases = [{'kind': 'driven', 'cutoff': n, 'delta': -10.} for n in ([32, 128] if quick else [32, 64, 128, 256, 512, 1024])]
    cases += [{'kind': 'driven', 'cutoff': 64, 'delta': d} for d in ([-100.] if quick else [0., -1., -100., -1000.])]
    cases += [{'kind': 'free', 'cutoff': n, 'delta': -10.} for n in ([32] if quick else [32, 128, 512])]
    cases += [{'kind': 'free', 'cutoff': 64, 'delta': d} for d in ([] if quick else [0., -100.])]
    return cases


def run_mode(build, case, ladder, repeat):
    T, Dt, kappa = 5., .5, 1.
    z = complex(kappa, -case['delta'])
    eta, alpha0 = (z, 0.) if case['kind'] == 'driven' else (0., 2.)  # driven: α_ss = η/z = 1
    system = ['--cutoff', case['cutoff'], '--delta', case['delta'], '--kappa', kappa, '--eta', f'({eta.real},{eta.imag})',
              '--init', f'({alpha0},0)', '--T', T, '--dc', 0, '--Dt', Dt, '--precision', 14]
    res = {}
    for picture in PICTURES:
        res[picture] = []
        for epsRel in ladder:
            data, outro, seconds = run(os.path.join(build, 'examples', 'mode_qjmc'), [*system, '--picture', picture, *tolerances(epsRel)], repeat)
            if data is None:
                res[picture].append({'epsRel': epsRel, **outro})
                continue
            error = 0.
            for t, _, n, _, re_, im in data:
                alpha = eta / z * (1 - cmath.exp(-z * t)) + alpha0 * cmath.exp(-z * t)
                error = max(error, abs(complex(re_, im) - alpha), abs(n - abs(alpha) ** 2))
            res[picture].append({'epsRel': epsRel, **record(data, outro, seconds, error)})
    return res


def jc_cases(quick):
    """kappa = gamma = 1. Qubit and mode are resonant with each other, and detuned from the drive by delta."""
    cases = [{'cutoff': 12, 'delta': d, 'g': 5.} for d in ([-30.] if quick else [0., -10., -30., -100., -300.])]
    cases += [{'cutoff': 12, 'delta': -30., 'g': g} for g in ([] if quick else [1., 20.])]
    cases += [{'cutoff': n, 'delta': -30., 'g': 5.} for n in ([] if quick else [6, 24])]
    return cases


def run_jc(build, case, ladder, repeat):
    T, Dt = 3., .25
    # a weak drive on the mode: a few tenths of a photon at most, so that the cutoff is no issue
    system = ['--cutoffm', case['cutoff'], '--deltam', case['delta'], '--deltaq', case['delta'], '--g', case['g'],
              '--kappam', 1, '--gamma_mq', 1, '--etam', 3, '--initq', '(0.6,0.3)',
              '--T', T, '--dc', 0, '--Dt', Dt, '--precision', 14]
    executable = os.path.join(build, 'examples', 'jc_master')
    reference, outro, _ = run(executable, [*system, '--pictureq', 'Sch', '--picturem', 'Sch', '--epsRel', 1e-13, '--epsAbs', 1e-19], 1)
    if reference is None:
        return {'failed': outro}
    res = {}
    for picture in PICTURES:
        res[picture] = []
        for epsRel in ladder:
            data, outro, seconds = run(executable, [*system, '--pictureq', picture, '--picturem', picture, *tolerances(epsRel)], repeat)
            if data is None:
                res[picture].append({'epsRel': epsRel, **outro})
                continue
            error = max(abs(a - b) for d, r in zip(data, reference) for a, b in zip(d[2:], r[2:]))
            res[picture].append({'epsRel': epsRel, **record(data, outro, seconds, error)})
    return res


def main():
    args = sys.argv[1:]
    quick, timings = '--quick' in args, '--timings' in args
    label = args[args.index('--label') + 1] if '--label' in args else ''
    positional = [a for i, a in enumerate(args) if not a.startswith('--') and (i == 0 or args[i - 1] != '--label')]
    build, output = positional
    ladder = LADDER[2::4] if quick else LADDER
    repeat = 3 if timings else 1

    commit = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True, cwd=os.path.dirname(os.path.abspath(__file__))).stdout.strip()
    dirty = bool(subprocess.run(['git', 'status', '--porcelain', '--untracked-files=no'], capture_output=True, text=True, cwd=os.path.dirname(os.path.abspath(__file__))).stdout.strip())

    results = {'label': label, 'timings': timings, 'commit': commit + ('-dirty' if dirty else ''),
               'machine': platform.machine(), 'system': platform.system(), 'date': time.strftime('%Y-%m-%d'), 'cases': []}

    for case in mode_cases(quick):
        print('mode', case, flush=True)
        results['cases'].append({'system': 'mode ' + case['kind'], **case, 'runs': run_mode(build, case, ladder, repeat)})
    for case in jc_cases(quick):
        print('jc', case, flush=True)
        results['cases'].append({'system': 'jc', **case, 'runs': run_jc(build, case, ladder, repeat)})

    with open(output, 'w') as f:
        json.dump(results, f, indent=1)
    print(f'written {output}')


if __name__ == '__main__':
    main()
