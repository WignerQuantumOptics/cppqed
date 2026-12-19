#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""Which streaming mode the options select (#45), the order of the digits of --streamSwitch (#46), and the log of the jumps (#41).

usage: runControl.py EXECUTABLE

--dc has a nonzero default. An interval given with --Dt or --NDt must select Dt mode all the same, and given together
with a nonzero --dc it is a contradiction that stops the run.
"""
import json
import os
import subprocess
import sys
import tempfile

SYSTEM = '--etam 2 --kappam 1 --deltam 0 --deltaq 0 --g 1 --gamma_mq 1 --cutoffm 20'.split()
GRID = [0, 0.25, 0.5, 0.75, 1]


def run(executable, *args):
    return subprocess.run([executable, *SYSTEM, '--o', 'out', *args], capture_output=True, text=True)


def lines(name='out'):
    with open(name) as f:
        return f.read().splitlines()


def times():
    return [float(l.split()[0]) for l in lines() if l.strip() and not l.startswith('#')]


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


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def dt_selects_dt_mode(executable):
    check(run(executable, '--T', '1', '--Dt', '0.25').returncode == 0, 'the run with --Dt failed')
    check(times() == GRID, f'--Dt 0.25 without --dc: times {times()}')


def ndt_selects_dt_mode(executable):
    check(run(executable, '--NDt', '4', '--Dt', '0.25').returncode == 0, 'the run with --NDt failed')
    check(times() == GRID, f'--NDt 4 --Dt 0.25 without --dc: times {times()}')


def dc_zero_as_before(executable):
    check(run(executable, '--T', '1', '--dc', '0', '--Dt', '0.25').returncode == 0, 'the run with --dc 0 --Dt failed')
    check(times() == GRID, f'--dc 0 --Dt 0.25: times {times()}')


def dc_mode_by_default(executable):
    check(run(executable, '--T', '1').returncode == 0, 'the run with the defaults failed')
    by_default = times()
    os.remove('out'), os.remove('out.state')
    check(run(executable, '--T', '1', '--dc', '10').returncode == 0, 'the run with --dc 10 failed')
    check(times() == by_default and by_default != GRID, 'the default is not --dc 10')


def dc_with_dt_is_refused(executable):
    for interval in (['--Dt', '0.25'], ['--NDt', '4']):
        result = run(executable, '--T', '1', '--dc', '5', *interval)
        check(result.returncode == 1, f"--dc 5 with {' '.join(interval)}: exit code {result.returncode}, expected 1 (#102)")
        check('--dc' in result.stderr and '--Dt' in result.stderr and 'terminate called' not in result.stderr, f'unexpected message:\n{result.stderr}')
        check(not os.path.exists('out') or not times(), 'the refused run produced data')


def stream_switch_digits(executable):
    result = subprocess.run([executable, '--help'], capture_output=True, text=True)
    text = ' '.join((result.stdout + result.stderr).split())
    described = text[text.index('--streamSwitch'):]
    order = [described.index(word) for word in ('1st state', 'log', 'outro', 'intro')]
    check(order == sorted(order), 'the help text does not list the digits of --streamSwitch from left to right')

    def has(switch):
        for name in ('out', 'out.state'):
            if os.path.exists(name):
                os.remove(name)
        check(run(executable, '--T', '1', '--Dt', '0.25', '--sdf', '2', '--streamSwitch', switch).returncode == 0, f'the run with {switch} failed')
        text = lines()
        return (records(), any(l.startswith('# Key to data') for l in text), any(l.startswith('# OUTRO') for l in text))

    check(has('1111') == (3, True, True), f"1111: {has('1111')}")                 # states at t = 0, 0.5, 1
    check(has('0111') == (2, True, True), 'the leftmost digit must switch off the first state')
    check(has('1101') == (3, True, False), 'the third digit must switch off the outro')
    check(has('1110') == (3, False, True), 'the rightmost digit must switch off the intro')


def jumps_are_logged(executable):
    """With the log underway switched on, every jump of the outro has its line, in dc mode with any dc and in Dt mode."""
    for mode in (['--dc', '1'], ['--dc', '5'], ['--Dt', '0.25']):
        for name in ('out', 'out.state'):
            if os.path.exists(name):
                os.remove(name)
        check(run(executable, '--T', '5', '--streamSwitch', '1111', *mode).returncode == 0, f"the run with {' '.join(mode)} failed")
        text = lines()
        outro = json.loads([l for l in text if l.startswith('# OUTRO: ')][0][len('# OUTRO: '):])
        jumps = len(outro['QJMC']['Jump trajectory'])
        logged = sum(l.count('"jump"') for l in text if l.startswith('#') and not l.startswith('# OUTRO: '))
        check(jumps > 3, f"only {jumps} jumps with {' '.join(mode)}: the case tests nothing")
        check(logged == jumps, f"{' '.join(mode)}: {logged} jumps logged underway, {jumps} in the outro")


def main():
    executable = os.path.abspath(sys.argv[1])
    failed = 0
    for scenario in (dt_selects_dt_mode, ndt_selects_dt_mode, dc_zero_as_before, dc_mode_by_default, dc_with_dt_is_refused, stream_switch_digits,
                     jumps_are_logged):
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
