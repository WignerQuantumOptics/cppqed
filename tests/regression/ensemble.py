#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""An ensemble of trajectories in one process, --nTraj (#59).

usage: ensemble.py EXECUTABLE

- average:      what an ensemble streams is the average of what its trajectories stream when each is run by itself,
                as a job array would run them: trajectory i of the run --prngStream p with --nTraj N is the single
                trajectory --prngStream p·N+i. Its outro has the jumps of each of them.
- disjoint:     runs with consecutive --prngStream and the same --nTraj share no stream of random numbers.
- intervals:    an ensemble has no steps of its own to count, so it streams at intervals of time, also by default;
                --dc on its command line stops the run.
- log_underway: with the log underway switched on, every jump of every trajectory has its line.
"""
import json
import os
import subprocess
import sys
import tempfile

SYSTEM = '--etam 2 --kappam 1 --deltam 0 --deltaq 0 --g 1 --gamma_mq 1 --cutoffm 20'.split()
TOLERANCE = 1e-11  # at --precision 14


def run(executable, *args):
    return subprocess.run([executable, *SYSTEM, *args], capture_output=True, text=True)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def numbers(line):
    res = []
    for tok in line.split():
        if tok.startswith('('):
            re_, im = tok.strip('()').split(',')
            res += [float(re_), float(im)]
        else:
            res.append(float(tok))
    return res


def parse(output):
    """The streamed values without the step size, the intro and the outro."""
    lines = output.splitlines()
    data = [numbers(l) for l in lines if l.strip() and not l.startswith('#')]
    intro = next(json.loads(l[2:]) for l in lines if l.startswith('# {'))
    outro = next(json.loads(l[len('# OUTRO: '):]) for l in lines if l.startswith('# OUTRO: '))
    return [[d[0], *d[2:]] for d in data], intro, outro


def stream_of(intro_of_trajectory):
    return intro_of_trajectory['Quantum-Jump Monte Carlo']['randomEngine']['PCG64']['streamOrdo']


def average(executable):
    n, ordinal = 6, 2
    common = ['--dc', '0', '--Dt', '0.25', '--T', '3', '--precision', '14']
    result = run(executable, *common, '--nTraj', str(n), '--prngStream', str(ordinal))
    check(result.returncode == 0, f'the ensemble failed:\n{result.stderr}')
    data, intro, outro = parse(result.stdout)

    check(intro['Ensemble']['trajectories'] == n, f"the intro has {intro['Ensemble']} for the ensemble")
    check(stream_of(intro['Trajectory 0']) == ordinal * n, f"the first trajectory has the stream {stream_of(intro['Trajectory 0'])}, expected {ordinal * n}")
    check(len(outro['Ensemble']) == n, f"the outro has {len(outro['Ensemble'])} trajectories")
    check([d[0] for d in data] == [0.25 * k for k in range(13)], f'times {[d[0] for d in data]}')

    mean, jumps = [[0.] * (len(data[0]) - 1) for _ in data], 0
    for i in range(n):
        single = run(executable, *common, '--prngStream', str(ordinal * n + i))
        check(single.returncode == 0, f'trajectory {i} by itself failed:\n{single.stderr}')
        single_data, single_intro, single_outro = parse(single.stdout)
        check(stream_of(single_intro) == ordinal * n + i, 'a single trajectory does not have the stream of its --prngStream')
        check(single_outro['QJMC']['Jump trajectory'] == outro['Ensemble'][i]['QJMC']['Jump trajectory'],
              f'trajectory {i} has other jumps in the ensemble than by itself')
        jumps += len(single_outro['QJMC']['Jump trajectory'])
        for k, d in enumerate(single_data):
            for j, v in enumerate(d[1:]):
                mean[k][j] += v / n

    worst = max(abs(m - v) for ms, d in zip(mean, data) for m, v in zip(ms, d[1:]))
    check(worst < TOLERANCE, f'the ensemble differs from the average of its trajectories by {worst:.2e}')
    check(jumps > 3 * n, f'only {jumps} jumps: the case tests little')


def disjoint(executable):
    n, streams = 4, []
    for ordinal in (0, 1, 2):
        result = run(executable, '--Dt', '0.5', '--T', '0.5', '--nTraj', str(n), '--prngStream', str(ordinal))
        check(result.returncode == 0, f'the ensemble with --prngStream {ordinal} failed:\n{result.stderr}')
        first = stream_of(parse(result.stdout)[1]['Trajectory 0'])
        streams += range(first, first + n)
    check(streams == list(range(3 * n)), f'the streams of three consecutive runs of {n} trajectories: {streams}')


def intervals(executable):
    result = run(executable, '--nTraj', '3', '--T', '0.3')
    check(result.returncode == 0, f'the ensemble with the default options failed:\n{result.stderr}')
    times = [d[0] for d in parse(result.stdout)[0]]
    check(times == [0, 0.1, 0.2, 0.3], f'by default an ensemble streams at the default interval 0.1: times {times}')

    result = run(executable, '--nTraj', '3', '--T', '1', '--dc', '5')
    check(result.returncode == 1, f'--dc 5 for an ensemble: exit code {result.returncode}, expected 1 (#102)')
    check('--dc' in result.stderr and '--Dt' in result.stderr and 'terminate called' not in result.stderr, f'unexpected message:\n{result.stderr}')
    check(not [l for l in result.stdout.splitlines() if l.strip() and not l.startswith('#')], 'the refused run produced data')

    # zero is not dc mode: the regression tests pass it together with --Dt
    check(run(executable, '--nTraj', '3', '--T', '0.5', '--dc', '0', '--Dt', '0.25').returncode == 0, '--dc 0 --Dt 0.25 for an ensemble failed')


def log_underway(executable):
    n = 5
    result = run(executable, '--nTraj', str(n), '--Dt', '0.25', '--T', '4', '--streamSwitch', '1111')
    check(result.returncode == 0, f'the ensemble failed:\n{result.stderr}')
    lines = result.stdout.splitlines()
    outro = parse(result.stdout)[2]
    jumps = [len(t['QJMC']['Jump trajectory']) for t in outro['Ensemble']]
    logged = [0] * n
    for l in lines:
        if l.startswith('# {"trajectories"'):
            for index, log in json.loads(l[2:])['trajectories'].items():
                logged[int(index)] += sum('jump' in step for step in log['advance'])
    check(sum(jumps) > 2 * n, f'only {sum(jumps)} jumps: the case tests little')
    check(logged == jumps, f'jumps logged underway for each trajectory: {logged}; in the outro: {jumps}')


def main():
    executable = os.path.abspath(sys.argv[1])
    failed = 0
    for scenario in (average, disjoint, intervals, log_underway):
        with tempfile.TemporaryDirectory() as directory:
            os.chdir(directory)
            try:
                scenario(executable)
                print(f'{scenario.__name__}: passed')
            except AssertionError as e:
                failed += 1
                print(f'{scenario.__name__}: FAILED\n{e}', file=sys.stderr)
            finally:
                os.chdir('/')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
