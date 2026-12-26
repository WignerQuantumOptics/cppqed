#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The picture must not show in the results (#57, #98, #30).

usage: pictures.py EXECUTABLE [OPTION VALUE]...
       pictures.py EXECUTABLE --system 'OPTION VALUE ...' MOD:NAME MOD:NAME [OPTION VALUE]...

Runs a system of two subsystems in the interaction picture (IP), in its unitary part (UIP), in the Schrödinger picture
(Sch), and with the two subsystems in different ones, and compares what is streamed, and the jumps if there are
any (a trajectory; the master equation has none), with the run in the Schrödinger picture. The runs differ in what the
exact propagators take and what is left to the ODE engine, so they agree to the tolerance of the engine, which is set
tight here.

The system is the Jaynes-Cummings one below, of whose options the given ones are replaced. With --system it is another
one: its options, and for each of its two subsystems the suffix of its options and its name in the description of the
system (for a three-level atom in a cavity: a:atom m:mode).

Also: the picture is recorded in the description of the system, and a picture that doesn't exist stops the run.
"""
import json
import math
import subprocess
import sys

SYSTEM = ('--etam 2 --kappam 1 --deltam -5 --deltaq -8 --g 1 --gamma_mq 1 --cutoffm 20 --initq (0.4,0.3) '
          '--dc 0 --Dt 0.25 --T 4 --epsRel 1e-10 --epsAbs 1e-13 --precision 12').split()
SUBSYSTEMS = [('q', 'qubit'), ('m', 'mode')]  # the suffix of the options of each subsystem, and its name in the description
TOLERANCE = 1e-7

PICTURES = [('IP', 'IP'), ('UIP', 'UIP'), ('IP', 'Sch'), ('Sch', 'UIP')]


def run(executable, first, second):
    return subprocess.run([executable, *SYSTEM, '--picture' + SUBSYSTEMS[0][0], first, '--picture' + SUBSYSTEMS[1][0], second],
                          capture_output=True, text=True)


def recorded(intro):
    """The pictures of the two subsystems as the description of the system has them."""
    return tuple(intro['system'][name]['picture'] for _, name in SUBSYSTEMS)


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
    """The streamed values without the step size, which differs between the pictures; the intro and the outro."""
    lines = output.splitlines()
    data = [numbers(l) for l in lines if l.strip() and not l.startswith('#')]
    intro = next(json.loads(l[2:]) for l in lines if l.startswith('# {'))
    outro = next(json.loads(l[len('# OUTRO: '):]) for l in lines if l.startswith('# OUTRO: '))
    return [[d[0], *d[2:]] for d in data], intro, outro


def main():
    executable, args = sys.argv[1], sys.argv[2:]
    if args and args[0] == '--system':
        SYSTEM[:] = args[1].split()
        SUBSYSTEMS[:] = [tuple(a.split(':')) for a in args[2:4]]
        args = args[4:]
    for option, value in zip(args[::2], args[1::2]):
        SYSTEM[SYSTEM.index(option) + 1] = value

    errors = []

    result = run(executable, 'Sch', 'Sch')
    if result.returncode:
        print(f'the run in the Schrödinger picture failed:\n{result.stderr}', file=sys.stderr)
        return 1
    reference, intro, outro = parse(result.stdout)
    jumps = outro.get('QJMC', {}).get('Jump trajectory')
    steps = {('Sch', 'Sch'): outro['ODE_Engine']['nSteps']}
    if recorded(intro) != ('Sch', 'Sch'):
        errors.append('the picture is not recorded in the description of the system')

    for qubit, mode in PICTURES:  # the first subsystem and the second: for Jaynes-Cummings, the qubit and the mode
        result = run(executable, qubit, mode)
        if result.returncode:
            errors.append(f'{qubit}/{mode}: the run failed:\n{result.stderr}')
            continue
        data, intro, outro = parse(result.stdout)
        steps[(qubit, mode)] = outro['ODE_Engine']['nSteps']
        if recorded(intro) != (qubit, mode):
            errors.append(f'{qubit}/{mode}: the picture is not recorded in the description of the system')
        if len(data) != len(reference):
            errors.append(f'{qubit}/{mode}: {len(data)} data lines, {len(reference)} in the Schrödinger picture')
            continue
        deviation = max(abs(a - b) for d, r in zip(data, reference) for a, b in zip(d, r))
        if not deviation < TOLERANCE:
            errors.append(f'{qubit}/{mode}: the streamed values differ from those of the Schrödinger picture by {deviation:.2e}')
        if jumps is not None:
            other = outro['QJMC']['Jump trajectory']
            if [j[1] for j in other] != [j[1] for j in jumps]:
                errors.append(f'{qubit}/{mode}: other jumps than in the Schrödinger picture:\n  {other}\n  {jumps}')
            elif not all(math.isclose(a[0], b[0], abs_tol=10 * TOLERANCE) for a, b in zip(other, jumps)):
                errors.append(f'{qubit}/{mode}: the jumps come at other times than in the Schrödinger picture:\n  {other}\n  {jumps}')
        print(f'{qubit}/{mode}: agrees with Sch/Sch to {deviation:.1e}')

    if jumps is not None and not jumps:
        errors.append('the trajectory has no jump: nothing was compared of them')

    result = run(executable, 'IP', 'Heisenberg')
    if result.returncode != 1 or 'Unknown picture' not in result.stderr:
        errors.append(f'a picture that does not exist: exit code {result.returncode}, message:\n{result.stderr}')

    print('ODE steps: ' + ', '.join(f'{q}/{m} {n}' for (q, m), n in steps.items()))
    for e in errors:
        print(e, file=sys.stderr)
    return 1 if errors else 0


if __name__ == '__main__':
    sys.exit(main())
