#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""What the interaction picture brings end to end (#91): the driver.

usage: run.py BUILD_DIR OUTPUT.json [--label TEXT] [--timings] [--core C] [--rounds N] [--preload LIBRARY]
              [--commit SHA] [--quick]

Runs the executables of examples/ (from BUILD_DIR/examples) in the Schrödinger picture (Sch), in the unitary part of
the interaction picture (UIP) and in the interaction picture (IP). report.py turns OUTPUT.json into tables.

Two things are measured.

1. Counts, always: each picture over a ladder of tolerances of the ODE engine, and for every run its error against a
   reference, the steps of the engine and the evaluations of the right-hand side. From these, the cost of a picture at
   equal accuracy. They don't depend on the machine, only slightly on the compiler.

2. The time of an evaluation in each picture, with --timings, on a quiet machine: what a run takes, beyond what the
   process takes to start, divided by its evaluations. So it holds everything that a run does for an evaluation: the
   update of the coefficients in the picture, the right-hand side, the engine's own arithmetic, and per step the
   propagator, the norm and the copy of the state that the search for a jump needs.
   - A process takes about 10 ms to start, more than many runs of the ladder take. So the runs for the timing are
     made long: the time T of the run is extended until it takes half a second beyond the start, at the default
     tolerance. Where the evaluations don't grow with T (a mode that only decays, in the interaction picture: a
     step to each instant of output, and no more), the time of an evaluation cannot be resolved, and is left out.
   - Each figure is the median over --rounds processes (default 5), the time of the start as well, which is measured
     for every case and picture with a run of no length. --core pins every process to a core (taskset).
   - The state of the machine goes into the output: its processor, its load, and the time that a hypervisor took
     from the pinned core (steal), at the start and at the end.
   - Subnormal numbers. Amplitudes that decay towards zero pass through the range below 2e-308, where arithmetic is
     many times slower: the upper levels of a mode that decays, in a long run, and a band of levels around the 300th
     of a driven mode all the time. C++QED's executables flush such numbers to zero (#105) and say so in the intro
     of a run, which goes into the output. With --preload LIBRARY the processes run with that library preloaded
     (LD_PRELOAD): keepSubnormals.c beside this file makes one that has subnormal numbers kept, for a second
     session that shows what they would cost.

The cases:
- mode:   a damped, detuned mode as a quantum-jump trajectory (mode_qjmc). The state stays coherent, so the reference
          is a closed formula, whenever the jumps come. Swept over the cutoff and over the detuning.
          - driven: from the vacuum, with the drive set for one photon in the steady state at any detuning, which
            takes a drive as strong as the detuning; the amplitude overshoots to twice its steady value on the way.
          - free:   no drive, from a coherent state of four photons, which decays.
- jc:     the Jaynes-Cummings system under the master equation (jc_master), which is deterministic. The reference is the
          run in the Schrödinger picture at the tightest tolerance. Swept over the detuning of the qubit and the mode
          from the drive, and over the coupling.
"""
import cmath
import json
import math
import os
import platform
import statistics
import subprocess
import sys
import time

PICTURES = ['Sch', 'UIP', 'IP']

# relative tolerances 1e-3 … 1e-10, two for each decade; the absolute one follows it at 1e-6 of it, as with the defaults
LADDER = [10 ** (-k / 2) for k in range(6, 21)]

TARGET = 0.5        # seconds that a run for the timing has to take beyond the start of its process
LONGEST = 20000.    # times the length of the run of the counts, at most (a mode that has decayed takes few evaluations)

runner = []         # taskset -c C, with --core
environment = None  # with LD_PRELOAD, with --preload


def numbers(line):
    res = []
    for tok in line.split():
        if tok.startswith('('):
            re_, im = tok.strip('()').split(',')
            res += [float(re_), float(im)]
        else:
            res.append(float(tok))
    return res


def run(executable, args):
    """The data lines as numbers, the outro, and the wall time of the process."""
    start = time.perf_counter()
    result = subprocess.run([*runner, executable, *map(str, args)], capture_output=True, text=True, env=environment)
    seconds = time.perf_counter() - start
    if result.returncode:
        return None, {'error': result.stderr.strip()[-300:]}, seconds
    lines = result.stdout.splitlines()
    data = [numbers(l) for l in lines if l.strip() and not l.startswith('#')]
    outro = next(json.loads(l[len('# OUTRO: '):]) for l in lines if l.startswith('# OUTRO: '))
    return data, outro, seconds


def record(outro, error):
    ode = outro['ODE_Engine']
    res = {'error': error, 'steps': ode['nSteps'], 'failedSteps': ode['nFailedSteps'], 'evaluations': ode['nDerivsCalls']}
    if 'QJMC' in outro:
        res['jumps'] = len(outro['QJMC']['Jump trajectory'])
        res['searchIterations'] = outro['QJMC']['bisectMaxIter']
    if 'Master' in outro:
        res['maxTraceDeviation'] = outro['Master']['maxTraceDeviation']
    return res


def tolerances(epsRel):
    return ['--epsRel', f'{epsRel:.3e}', '--epsAbs', f'{epsRel * 1e-6:.3e}']


# ── the systems: the executable, its arguments for a picture and a length of the run, and the error of a run ──────────

class Mode:
    """kappa = 1."""
    T, Dt, kappa = 5., .5, 1.

    def __init__(self, build, case):
        self.executable = os.path.join(build, 'examples', 'mode_qjmc')
        self.case = case
        self.z = complex(self.kappa, -case['delta'])
        self.eta, self.alpha0 = (self.z, 0.) if case['kind'] == 'driven' else (0., 2.)  # driven: α_ss = η/z = 1

    def args(self, picture, T, Dt):
        return ['--cutoff', self.case['cutoff'], '--delta', self.case['delta'], '--kappa', self.kappa,
                '--eta', f'({self.eta.real},{self.eta.imag})', '--init', f'({self.alpha0},0)',
                '--T', T, '--dc', 0, '--Dt', Dt, '--precision', 14, '--picture', picture]

    def prepare(self):
        return None

    def error(self, data):
        res = 0.
        for t, _, n, _, re_, im in data:
            alpha = self.eta / self.z * (1 - cmath.exp(-self.z * t)) + self.alpha0 * cmath.exp(-self.z * t)
            res = max(res, abs(complex(re_, im) - alpha), abs(n - abs(alpha) ** 2))
        return res


class JaynesCummings:
    """kappa = gamma = 1. Qubit and mode are resonant with each other, and detuned from the drive by delta.
    A weak drive on the mode: a few tenths of a photon at most, so that the cutoff is no issue."""
    T, Dt = 3., .25

    def __init__(self, build, case):
        self.executable = os.path.join(build, 'examples', 'jc_master')
        self.case = case
        self.reference = None

    def args(self, picture, T, Dt):
        return ['--cutoffm', self.case['cutoff'], '--deltam', self.case['delta'], '--deltaq', self.case['delta'], '--g', self.case['g'],
                '--kappam', 1, '--gamma_mq', 1, '--etam', 3, '--initq', '(0.6,0.3)',
                '--T', T, '--dc', 0, '--Dt', Dt, '--precision', 14, '--pictureq', picture, '--picturem', picture]

    def prepare(self):
        self.reference, outro, _ = run(self.executable, [*self.args('Sch', self.T, self.Dt), '--epsRel', 1e-13, '--epsAbs', 1e-19])
        return None if self.reference is not None else outro

    def error(self, data):
        return max(abs(a - b) for d, r in zip(data, self.reference) for a, b in zip(d[2:], r[2:]))


def mode_cases(quick):
    cases = [{'kind': 'driven', 'cutoff': n, 'delta': -10.} for n in ([32, 128] if quick else [32, 64, 128, 256, 512, 1024])]
    cases += [{'kind': 'driven', 'cutoff': 64, 'delta': d} for d in ([-100.] if quick else [0., -1., -100., -1000.])]
    cases += [{'kind': 'free', 'cutoff': n, 'delta': -10.} for n in ([32] if quick else [32, 128, 512])]
    cases += [{'kind': 'free', 'cutoff': 64, 'delta': d} for d in ([] if quick else [0., -100.])]
    return cases


def jc_cases(quick):
    cases = [{'cutoff': 12, 'delta': d, 'g': 5.} for d in ([-30.] if quick else [0., -10., -30., -100., -300.])]
    cases += [{'cutoff': 12, 'delta': -30., 'g': g} for g in ([] if quick else [1., 20.])]
    cases += [{'cutoff': n, 'delta': -30., 'g': 5.} for n in ([] if quick else [6, 24])]
    return cases


# ── the two measurements ───────────────────────────────────────────────────────────────────────────────────────────────

def counts(system, ladder):
    res = {}
    for picture in PICTURES:
        res[picture] = []
        for epsRel in ladder:
            data, outro, _ = run(system.executable, [*system.args(picture, system.T, system.Dt), *tolerances(epsRel)])
            res[picture].append({'epsRel': epsRel, **(outro if data is None else record(outro, system.error(data)))})
    return res


def timing(system, rounds):
    """For each picture: the time of an evaluation, from a run long enough to resolve it."""
    res = {}
    for picture in PICTURES:
        # what the process takes without a run: T is a thousandth of a time unit
        starts = [run(system.executable, system.args(picture, 1e-3, 1e-3))[2] for _ in range(rounds)]
        start = statistics.median(starts)

        # the length of the run: from the run of the counts, extended until it takes long enough
        T = system.T
        while True:
            data, outro, seconds = run(system.executable, system.args(picture, T, T / 10))
            if data is None or seconds - start >= TARGET or T >= LONGEST * system.T:
                break
            T *= min(max(2., 1.2 * TARGET / max(seconds - start, 1e-4)), 50.)
        if data is None:
            res[picture] = outro
            continue

        times, evaluations = [seconds], outro['ODE_Engine']['nDerivsCalls']
        for _ in range(rounds - 1):
            times.append(run(system.executable, system.args(picture, T, T / 10))[2])
        # report.py makes the time of an evaluation of these, and decides whether the run resolves it
        res[picture] = {'T': T, 'evaluations': evaluations, 'steps': outro['ODE_Engine']['nSteps'],
                        'seconds': statistics.median(times), 'secondsOfStart': start,
                        'spread': (max(times) - min(times)) / statistics.median(times),
                        'spreadOfStart': (max(starts) - min(starts)) / start}
    return res


def subnormals(build):
    """What the intro of a run says of subnormal numbers: 'flushed' or 'kept'; None for an executable from before #105."""
    result = subprocess.run([*runner, os.path.join(build, 'examples', 'mode_qjmc'), '--T', '0'], capture_output=True, text=True, env=environment)
    for line in result.stdout.splitlines():
        if line.startswith('# Subnormal numbers are '):
            return 'kept' if ' not ' in line else 'flushed'
    return None


def machine_state(core):
    res = {'time': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}
    try:
        with open('/proc/loadavg') as f:
            res['loadAverage'] = ' '.join(f.read().split()[:3])
        if core is not None:
            with open('/proc/stat') as f:
                res['stealTicks'] = next(int(l.split()[8]) for l in f if l.split()[0] == f'cpu{core}')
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
    except OSError:
        pass
    return res


def option(args, name, default=None):
    return args[args.index(name) + 1] if name in args else default


def main():
    args = sys.argv[1:]
    valued = ('--label', '--core', '--rounds', '--commit', '--preload')
    positional = [a for i, a in enumerate(args) if not a.startswith('--') and (i == 0 or args[i - 1] not in valued)]
    if len(positional) != 2:
        sys.exit(__doc__)
    build, output = positional
    quick, timings = '--quick' in args, '--timings' in args
    core, rounds = option(args, '--core'), int(option(args, '--rounds', 5))
    if os.path.exists(output):
        sys.exit(f'{output} exists: results are never overwritten')
    if core is not None:
        runner.extend(['taskset', '-c', core])
        if subprocess.run([*runner, 'true']).returncode:
            sys.exit(f'cannot pin to core {core}')
    elif timings:
        print('run.py: note: --timings without --core: the processes are not pinned', file=sys.stderr)
    preload = option(args, '--preload')
    if preload is not None:
        preload = os.path.abspath(preload)
        if not os.path.isfile(preload):
            sys.exit(f'--preload: no such file: {preload}')
        global environment
        environment = dict(os.environ, LD_PRELOAD=preload)

    here = os.path.dirname(os.path.abspath(__file__))
    commit = option(args, '--commit')
    if commit is None:
        commit = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True, cwd=here).stdout.strip()
        if subprocess.run(['git', 'status', '--porcelain', '--untracked-files=no'], capture_output=True, text=True, cwd=here).stdout.strip():
            commit += '-dirty'

    results = {'label': option(args, '--label', ''), 'timings': timings, 'commit': commit, 'date': time.strftime('%Y-%m-%d'),
               'core': core, 'rounds': rounds if timings else None, 'preload': os.path.basename(preload) if preload else None,
               'subnormals': subnormals(build), **machine_description(), 'stateAtStart': machine_state(core), 'cases': []}
    ladder = LADDER[2::4] if quick else LADDER

    for name, cases, System in [('mode', mode_cases(quick), Mode), ('jc', jc_cases(quick), JaynesCummings)]:
        for case in cases:
            print(time.strftime('%H:%M:%S'), name, case, flush=True)
            system = System(build, case)
            entry = {'system': name + (' ' + case['kind'] if 'kind' in case else ''), **case}
            failed = system.prepare()
            if failed is not None:
                entry['runs'] = {'failed': failed}
            else:
                entry['runs'] = counts(system, ladder)
                if timings:
                    entry['timing'] = timing(system, rounds)
            results['cases'].append(entry)

    results['stateAtEnd'] = machine_state(core)
    with open(output, 'w') as f:
        json.dump(results, f, indent=1)
    print(f'written {output}')


if __name__ == '__main__':
    main()
