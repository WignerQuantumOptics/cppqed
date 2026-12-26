#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""Continuation of a run from its state file (#43, #47, #48, #95, #96).

usage: continuation.py EXECUTABLE [OPTION VALUE]...

The options replace those of the system below, or are added to them: the master equation, whose state has the square
of the size, is tested with a smaller cutoff, and an ensemble of trajectories in one process with --nTraj (#59).

A run continues an earlier one when its trajectory file exists. The scenarios:

- killed:        a job killed between two checkpoints leaves an output that is ahead of the last saved state, and a
                 state record cut short. Resubmitted, it has to give the data lines of an uninterrupted run.
- no_state:      output without a saved state (a job killed with --sdf 0): the run must stop with an error instead
                 of starting again from t = 0 and appending.
- foreign_state: a state that doesn't belong to the output: the same.
- stale_state:   a new run must not keep the state records an earlier run left under the same name.
- ndt:           in NDt mode the intervals count from the start of the trajectory: a run resubmitted with the same
                 arguments, finished or killed, ends at the same time.
- stopped:       a run stopped at a time T and continued gives, bit for bit, the data lines and the final log of a run
                 that was never stopped; and a run doesn't end in a step of rounding size.

A kill is emulated by cutting the files of a finished run, so the test is deterministic.
"""
import os
import shutil
import subprocess
import sys
import tempfile

SYSTEM = '--etam 2 --kappam 1 --deltam 0 --deltaq 0 --g 1 --gamma_mq 1 --cutoffm 20 --dc 0'.split()


def run(executable, name, T, *more, Dt=0.1):
    """Runs up to time T with the output NAME, in the current directory."""
    return subprocess.run([executable, *SYSTEM, '--Dt', str(Dt), '--T', str(T), '--o', name, *more], capture_output=True, text=True)


def refused(result, message):
    """A run that refuses to start says why, and no more, and exits with code 1 (#102)."""
    check(result.returncode == 1, f'exit code {result.returncode} of a run that must refuse to start, expected 1')
    check(message in result.stderr and 'terminate called' not in result.stderr, f'unexpected message:\n{result.stderr}')


def read(name):
    with open(name, 'rb') as f:
        return f.read()


def write(name, content):
    with open(name, 'wb') as f:
        f.write(content)


def data_lines(name):
    return [l for l in read(name).decode().splitlines() if l.strip() and not l.startswith('#')]


def times(name):
    return [float(l.split()[0]) for l in data_lines(name)]


def records(name):
    """The complete records of a state file, as (start, end) byte positions: a length as text, then that many bytes."""
    content, res, pos = read(name), [], 0
    while pos < len(content):
        digits = 0
        while pos + digits < len(content) and chr(content[pos + digits]).isdigit():
            digits += 1
        if not digits:
            break
        end = pos + digits + int(content[pos:pos + digits])
        if end > len(content):
            break
        res.append((pos, end))
        pos = end
    return res


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def killed(executable):
    T, sdf = 2, ['--sdf', '2']
    check(run(executable, 'ref', T, *sdf).returncode == 0, 'the uninterrupted run failed')
    reference = data_lines('ref')
    check(len(reference) == 21 and len(records('ref.state')) == 11, 'unexpected reference: 21 data lines and 11 states expected')

    # the job dies while it writes the line of t = 1.4; its last complete checkpoint is the sixth, at t = 1,
    # and the seventh (t = 1.2) is cut short, as a write buffer flushed in the middle of a record leaves it
    shutil.copy('ref', 'k')
    shutil.copy('ref.state', 'k.state')
    recs = records('k.state')
    write('k.state', read('k.state')[:(recs[6][0] + recs[6][1]) // 2])
    output = read('k')
    line14 = output.index(b'\n1.4 ') + 1
    write('k', output[:line14 + 9])
    check(times('k')[-2:] == [1.3, 1.4] and not read('k').endswith(b'\n'), 'the kill was not emulated as intended')

    result = run(executable, 'k', T, *sdf)
    check(result.returncode == 0, f'the resubmitted run failed:\n{result.stderr}')
    got = data_lines('k')
    check(got == reference, 'the resubmitted run differs from the uninterrupted one:\n' + '\n'.join(
        f'  got {g}\n  ref {r}' for g, r in zip(got, reference) if g != r) + f'\n  {len(got)} lines, reference {len(reference)}')
    check(outro('k') == outro('ref'), f"the final logs differ:\n  got {outro('k')}\n  ref {outro('ref')}")
    check(b'# Continuing from time 1 up to time 2 (the output had reached time 1.4' in read('k'), 'no note on what was computed again')
    recs = records('k.state')
    check(len(recs) == 11 and recs[-1][1] == os.path.getsize('k.state'), f'{len(recs)} complete states after the continuation, 11 expected')


def no_state(executable):
    check(run(executable, 'a', 1).returncode == 0, 'the first run failed')
    write('a.state', b'')
    before = read('a')
    result = run(executable, 'a', 2)
    refused(result, 'no complete state')
    check(read('a') == before, 'the refused run changed the output')


def foreign_state(executable):
    check(run(executable, 'd', 1).returncode == 0 and run(executable, 'e', 0.73).returncode == 0, 'the first runs failed')
    shutil.copy('e.state', 'd.state')
    before = read('d')
    result = run(executable, 'd', 2)
    refused(result, 'no data line at that time')
    check(read('d') == before, 'the refused run changed the output')


def stale_state(executable):
    Dt = 0.25
    check(run(executable, 'c', 1, Dt=Dt).returncode == 0, 'the first run failed')
    os.remove('c')  # the output is removed to start again, the state file is forgotten
    check(run(executable, 'c', 0.5, Dt=Dt).returncode == 0, 'the new run failed')
    check(len(records('c.state')) == 1, f"{len(records('c.state'))} states after a new run to its end, 1 expected")
    result = run(executable, 'c', 1, Dt=Dt)
    check(result.returncode == 0, f'the continuation failed:\n{result.stderr}')
    check(times('c') == [0, 0.25, 0.5, 0.75, 1], f"times {times('c')}, expected 0, 0.25, 0.5, 0.75, 1")
    check(len(records('c.state')) == 2, f"{len(records('c.state'))} states after the continuation, 2 expected")


def ndt(executable):
    args = ['--NDt', '8', '--sdf', '2']
    check(run(executable, 'ref', 0, *args, Dt=0.25).returncode == 0, 'the uninterrupted run failed')
    reference = data_lines('ref')
    check(times('ref') == [0.25 * k for k in range(9)] and len(records('ref.state')) == 5, 'unexpected reference: 8 intervals and 5 states expected')

    # resubmitted when finished: nothing is left to do
    before = read('ref')
    check(run(executable, 'ref', 0, *args, Dt=0.25).returncode == 0, 'the finished run, resubmitted, failed')
    check(read('ref') == before, 'the finished run went on when resubmitted with the same arguments')

    # killed while writing the line of t = 1.5, with its last complete state at t = 1 (the third one)
    shutil.copy('ref', 'k')
    shutil.copy('ref.state', 'k.state')
    recs = records('k.state')
    write('k.state', read('k.state')[:(recs[3][0] + recs[3][1]) // 2])
    output = read('k')
    write('k', output[:output.index(b'\n1.5 ') + 10])
    result = run(executable, 'k', 0, *args, Dt=0.25)
    check(result.returncode == 0, f'the resubmitted run failed:\n{result.stderr}')
    check(data_lines('k') == reference, f"the resubmitted run ends at {times('k')[-1]} with {len(data_lines('k'))} lines; the uninterrupted one at 2 with 9")


def outro(name):
    """The last OUTRO line: the log of the jumps and the counters of the ODE engine."""
    return [l for l in read(name).decode().splitlines() if l.startswith('# OUTRO: ')][-1]


def stopped(executable):
    digits = ['--precision', '17']  # every double in full
    check(run(executable, 'ref', 4, *digits).returncode == 0, 'the uninterrupted run failed')
    check(run(executable, 's', 2, *digits).returncode == 0 and run(executable, 's', 4, *digits).returncode == 0, 'the stopped run or its continuation failed')

    got, reference = data_lines('s'), data_lines('ref')
    check(got == reference, 'the continued run differs from the uninterrupted one:\n' + '\n'.join(
        f'  got {g}\n  ref {r}' for g, r in list(zip(got, reference))[:60] if g != r)[:1500] + f'\n  {len(got)} lines, reference {len(reference)}')
    check(outro('s') == outro('ref'), f"the final logs differ:\n  got {outro('s')}\n  ref {outro('ref')}")
    check(len(reference) == 41, f'{len(reference)} data lines up to T = 4 with Dt = 0.1, expected 41')

    # ten times 0.1 added up fall short of 1: there used to be a step of 1e-16 at the end, and a second line at t = 1
    check(run(executable, 'one', 1).returncode == 0, 'the run to T = 1 failed')
    check(times('one') == [k / 10 for k in range(11)], f"times {times('one')} with Dt = 0.1 up to T = 1")


def main():
    executable = os.path.abspath(sys.argv[1])
    for option, value in zip(sys.argv[2::2], sys.argv[3::2]):
        if option in SYSTEM:
            SYSTEM[SYSTEM.index(option) + 1] = value
        else:
            SYSTEM.extend([option, value])
    failed = 0
    for scenario in (killed, no_state, foreign_state, stale_state, ndt, stopped):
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
