#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""A run that stops by itself when what it streams doesn't change any more, --autoStopRepetition (#60).

usage: autostop.py EXECUTABLE

The executable is one of the master equation, which goes to a steady state.

- stops:       with a repetition of N the run ends at the first line that agrees with each of the N before it, long
               before --T, says so, writes its outro, and saves its state.
- by_default:  without the option the run goes to --T.
- resubmitted: the stopped run continues from its state when resubmitted, as any run does, and stops again as soon as
               it has the lines to tell: N+1 of them.
"""
import os
import subprocess
import sys
import tempfile

# the ODE engine has to be more accurate than the tolerance of the stop, or its errors keep the lines apart
SYSTEM = '--etam 1 --kappam 1 --deltam 0 --deltaq 0 --g 1 --gamma_mq 1 --cutoffm 8 --dc 0 --epsRel 1e-10 --epsAbs 1e-13'.split()
N, REL, ABS = 3, 1e-6, 1e-10
AUTOSTOP = ['--autoStopRepetition', str(N), '--autoStopEpsilonRel', str(REL), '--autoStopEpsilonAbs', str(ABS)]
MESSAGE = '# Stopping criterion has been reached'


def run(executable, T, *more, Dt=0.5):
    return subprocess.run([executable, *SYSTEM, '--Dt', str(Dt), '--T', str(T), '--o', 'out', '--precision', '12', *more], capture_output=True, text=True)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def lines():
    with open('out') as f:
        return f.read().splitlines()


def values(line):
    """The streamed values of a data line, a complex one as such, without the time and the step size."""
    return [complex(*map(float, tok.strip('()').split(','))) if tok.startswith('(') else float(tok) for tok in line.split()[2:]]


def data():
    return [l for l in lines() if l.strip() and not l.startswith('#')]


def agree(a, b):
    return all(abs(x - y) <= ABS + REL * max(abs(x), abs(y)) for x, y in zip(values(a), values(b)))


def records(name='out.state'):
    """The number of complete records of a state file: a length as text, then that many bytes."""
    with open(name, 'rb') as f:
        content = f.read()
    n = pos = 0
    while pos < len(content):
        digits = 0
        while pos + digits < len(content) and chr(content[pos + digits]).isdigit():
            digits += 1
        if not digits or pos + digits + int(content[pos:pos + digits]) > len(content):
            break
        pos += digits + int(content[pos:pos + digits])
        n += 1
    return n


def stops(executable):
    result = run(executable, 1000, *AUTOSTOP)
    check(result.returncode == 0, f'the run failed:\n{result.stderr}')
    d = data()
    end = float(d[-1].split()[0])
    check(5 < end < 100, f'the run to T = 1000 ended at {end}: a steady state within 1e-6 is expected between 5 and 100')

    # the rule, on the output: the last line agrees with the N before it, and the one before it did not yet
    check(all(agree(d[-1 - k], d[-1]) for k in range(1, N + 1)), 'the last line does not agree with the lines before it')
    check(not all(agree(d[-2 - k], d[-2]) for k in range(1, N + 1)), 'the run could have stopped a line earlier')

    text = lines()
    check(sum(l == MESSAGE for l in text) == 1, 'the run does not say that it stopped by itself')
    check(text[-1].startswith('# OUTRO: ') and text[-2] == MESSAGE, 'the message and the outro do not close the output')
    check(records() == 1, f'{records()} states saved, 1 expected')


def by_default(executable):
    check(run(executable, 30).returncode == 0, 'the run failed')
    check(float(data()[-1].split()[0]) == 30 and MESSAGE not in lines(), 'without --autoStopRepetition the run did not go to its end')
    os.remove('out'), os.remove('out.state')
    # a repetition of zero is the default, whatever the tolerances
    check(run(executable, 30, '--autoStopRepetition', '0', '--autoStopEpsilonRel', '1').returncode == 0, 'the run failed')
    check(float(data()[-1].split()[0]) == 30 and MESSAGE not in lines(), 'with --autoStopRepetition 0 the run did not go to its end')


def resubmitted(executable):
    check(run(executable, 1000, *AUTOSTOP).returncode == 0, 'the run failed')
    first = data()
    check(run(executable, 1000, *AUTOSTOP).returncode == 0, 'the resubmitted run failed')
    second = data()
    check(second[:len(first)] == first, 'the resubmitted run changed the lines it found')
    check(len(second) == len(first) + N + 1, f'the resubmitted run added {len(second) - len(first)} lines, expected {N + 1}')
    check(sum(l == MESSAGE for l in lines()) == 2 and records() == 2, 'two stops and two states expected')


def main():
    executable = os.path.abspath(sys.argv[1])
    failed = 0
    for scenario in (stops, by_default, resubmitted):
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
