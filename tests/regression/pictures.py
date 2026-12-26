#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The picture must not show in the results (#57, #98, #30).

usage: pictures.py EXECUTABLE [OPTION VALUE]...
       pictures.py EXECUTABLE --system 'OPTION VALUE ...' MOD:NAME MOD:NAME [MOD:NAME ...]

Runs a system of several subsystems in the interaction picture (IP), in its unitary part (UIP), in the Schrödinger
picture (Sch), and with the subsystems in different ones, and compares what is streamed, and the jumps if there are
any (a trajectory; the master equation has none), with the run in the Schrödinger picture. The runs differ in what the
exact propagators take and what is left to the ODE engine, so they agree to the tolerance of the engine, which is set
tight here.

The system is the Jaynes-Cummings one below, of whose options the given ones are replaced. With --system it is another
one: its options, and for each of its subsystems the suffix of its options and its name in the description of the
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

def pictures():
    """All the subsystems in the picture, all in its unitary part, and two ways of having them in different ones."""
    n = len(SUBSYSTEMS)
    return [('IP',) * n, ('UIP',) * n, tuple(['IP', 'Sch', 'UIP'][k % 3] for k in range(n)), tuple(['Sch', 'UIP', 'IP'][k % 3] for k in range(n))]


def run(executable, chosen):
    """`chosen` has a picture for each subsystem."""
    options = [o for (mod, _), picture in zip(SUBSYSTEMS, chosen) for o in ('--picture' + mod, picture)]
    return subprocess.run([executable, *SYSTEM, *options], capture_output=True, text=True)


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
        SUBSYSTEMS[:] = [tuple(a.split(':')) for a in args[2:]]
        args = []
    for option, value in zip(args[::2], args[1::2]):
        SYSTEM[SYSTEM.index(option) + 1] = value

    errors = []
    schrödinger = ('Sch',) * len(SUBSYSTEMS)
    name = '/'.join

    result = run(executable, schrödinger)
    if result.returncode:
        print(f'the run in the Schrödinger picture failed:\n{result.stderr}', file=sys.stderr)
        return 1
    reference, intro, outro = parse(result.stdout)
    jumps = outro.get('QJMC', {}).get('Jump trajectory')
    steps = {schrödinger: outro['ODE_Engine']['nSteps']}
    if recorded(intro) != schrödinger:
        errors.append('the picture is not recorded in the description of the system')

    for chosen in pictures():
        result = run(executable, chosen)
        if result.returncode:
            errors.append(f'{name(chosen)}: the run failed:\n{result.stderr}')
            continue
        data, intro, outro = parse(result.stdout)
        steps[chosen] = outro['ODE_Engine']['nSteps']
        if recorded(intro) != chosen:
            errors.append(f'{name(chosen)}: the picture is not recorded in the description of the system')
        if len(data) != len(reference):
            errors.append(f'{name(chosen)}: {len(data)} data lines, {len(reference)} in the Schrödinger picture')
            continue
        deviation = max(abs(a - b) for d, r in zip(data, reference) for a, b in zip(d, r))
        if not deviation < TOLERANCE:
            errors.append(f'{name(chosen)}: the streamed values differ from those of the Schrödinger picture by {deviation:.2e}')
        if jumps is not None:
            other = outro['QJMC']['Jump trajectory']
            if [j[1] for j in other] != [j[1] for j in jumps]:
                errors.append(f'{name(chosen)}: other jumps than in the Schrödinger picture:\n  {other}\n  {jumps}')
            elif not all(math.isclose(a[0], b[0], abs_tol=10 * TOLERANCE) for a, b in zip(other, jumps)):
                errors.append(f'{name(chosen)}: the jumps come at other times than in the Schrödinger picture:\n  {other}\n  {jumps}')
        print(f'{name(chosen)}: agrees with {name(schrödinger)} to {deviation:.1e}')

    if jumps is not None and not jumps:
        errors.append('the trajectory has no jump: nothing was compared of them')

    result = run(executable, ('IP',) * (len(SUBSYSTEMS) - 1) + ('Heisenberg',))
    if result.returncode != 1 or 'Unknown picture' not in result.stderr:
        errors.append(f'a picture that does not exist: exit code {result.returncode}, message:\n{result.stderr}')

    print('ODE steps: ' + ', '.join(f'{name(c)} {n}' for c, n in steps.items()))
    for e in errors:
        print(e, file=sys.stderr)
    return 1 if errors else 0


if __name__ == '__main__':
    sys.exit(main())
