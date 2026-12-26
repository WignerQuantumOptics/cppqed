#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""C++QED against other frameworks, at equal accuracy (#80): the tables of a session.

usage: report.py OUT/results.json        prints Markdown

For each system: whether the models of the frameworks are that of C++QED; the time of the master equation and of the
evolution between jumps at each accuracy, for each framework and configuration against the size; the time of a
trajectory, with how its averages compare; and what a first call costs. run.py describes how each of these is measured.

In a table of times:
  a time      the median over the processes and repeats of the session; * if they span more than 10% of it
  —           the framework doesn't reach this accuracy with any tolerance of the ladder
  > limit     a solution took longer than the time limit of the session, here or at a smaller size
  failed      the framework stopped with an error (the result of the unit has it)
  (blank)     not run: the model differs from C++QED's, or the framework doesn't do this kind of problem

Only the standard library is used.
"""
import json
import math
import sys


def seconds(t):
    if t is None:
        return ''
    for unit, factor in (('s', 1.), ('ms', 1e3), ('µs', 1e6)):
        if t * factor >= 1 or unit == 'µs':
            return f'{t * factor:.3g} {unit}'


def table(head, rows):
    out = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
    out += ['| ' + ' | '.join(str(c) for c in row) + ' |' for row in rows]
    return '\n'.join(out) + '\n'


def sizes_of(units):
    return sorted(units, key=lambda s: float(s))


def names_of(units, suffix):
    """The frameworks and configurations that have a unit of this kind at some size, C++QED first: [(framework, configuration)]"""
    found = []
    for size in units.values():
        for name in size:
            if name.endswith(suffix):
                pair = tuple(name[:-len(suffix)].split('.', 2)[:2])
                if pair not in found and pair[0] != 'reference':
                    found.append(pair)
    return sorted(found, key=lambda p: (p[0] != 'cppqed', p))


def timing_cell(units, framework, configuration, problem, accuracy):
    """The time at an accuracy as text, and as a number where there is one."""
    stem = f'{framework}.{configuration}.{problem}'
    ladder = units.get(stem + '.ladder')
    if ladder is None:
        return '', None
    timing = units.get(f'{stem}.timing-{accuracy:g}')
    if timing and timing.get('median'):
        spread = (max(timing['seconds']) - min(timing['seconds'])) / timing['median']
        return seconds(timing['median']) + ('*' if spread > .1 else ''), timing['median']
    if ladder.get('left_out') or ladder.get('failure', '').startswith('stopped') or any('skipped' in r for r in ladder.get('runs', [])):
        return '> limit', None
    if not any('values' in r for r in ladder.get('runs', [])):
        return 'failed', None
    return '—', None


def closest_table(units, sizes, problem, dimension):
    """How close each ladder comes to the reference: the dynamics of every framework is that of the reference if these are small."""
    rows = []
    for framework, configuration in names_of(units, f'.{problem}.ladder'):
        row = [f'{framework} ({configuration})']
        for size in sizes:
            ladder = units.get(size, {}).get(f'{framework}.{configuration}.{problem}.ladder')
            errors = [r['error'] for r in (ladder or {}).get('runs', []) if 'values' in r]
            row.append('' if ladder is None else f'{min(errors):.1e}' if errors else 'failed' if not ladder.get('left_out') else '> limit')
        rows.append(row)
    return ('The smallest error on the ladder of each, against the reference: that the frameworks solve the same problem shows here.\n\n'
            + table(['', *[f'{size} ({dimension(size)})' for size in sizes]], rows) + '\n')


def times_tables(units, sizes, problem, accuracies, dimension):
    out = closest_table(units, sizes, problem, dimension)
    names = [name for name in names_of(units, f'.{problem}.ladder') if name[0] != 'pyref']  # the reference driver is not timed
    head = ['', *[f'{size} ({dimension(size)})' for size in sizes]]
    for accuracy in accuracies:
        rows, numbers = [], {}
        for framework, configuration in names:
            cells = [timing_cell(units.get(size, {}), framework, configuration, problem, accuracy) for size in sizes]
            numbers[framework, configuration] = [number for _, number in cells]
            rows.append([f'{framework} ({configuration})', *[text for text, _ in cells]])
        out += f'To an accuracy of {accuracy:g}:\n\n' + table(head, rows) + '\n'
        # the best configuration of each framework over C++QED's default
        base = numbers.get(('cppqed', 'default'))
        if base:
            ratios = []
            for framework in dict.fromkeys(f for f, _ in names if f != 'cppqed'):
                row = [f'{framework}, its fastest configuration']
                for k in range(len(sizes)):
                    best = min((numbers[f, c][k] for f, c in names if f == framework and numbers[f, c][k]), default=None)
                    row.append(f'{best / base[k]:.3g}' if best and base[k] else '')
                ratios.append(row)
            if ('cppqed', 'Sch') in numbers:
                ratios.append(['C++QED in the Schrödinger picture', *[f'{t / b:.3g}' if t and b else '' for t, b in zip(numbers['cppqed', 'Sch'], base)]])
            if ratios:
                out += 'The same over the time of C++QED (default):\n\n' + table(head, ratios) + '\n'
    return out


def deviation_in_errors(result, reference, reference_sem, accuracy):
    """The largest deviation of the averages of trajectories from a reference, in units of the standard error.

    The standard error of the sample is not the whole of the unit. Where no trajectory of the sample has jumped yet,
    or a value hardly fluctuates (the norm; every value of a mode that stays coherent), it is zero or far too small:
    - what the sample cannot see is an event rarer than one in its size, which moves a mean by up to its scale over
      the number of trajectories;
    - the errors of a trajectory add up along it: a hundred times the accuracy between jumps.
    The unit is the three together. For a sampler that is right the figure is a few: it is the largest of about a
    hundred comparisons, and with a few dozen trajectories up to 5 or 6 where a value has rare, large contributions
    (the square of a thermal photon number). For one that is off by a fixed amount it grows with the square root of
    the number of trajectories, so a figure in doubt is settled by more of them.
    """
    worst = 0.
    values, sem = result['values'], result['sem']
    scales = [max(1., *(abs(row[j]) for row in reference)) for j in range(len(reference[0]))]
    floor = max(100 * accuracy, 1 / result['trajectories'])
    for k in range(1, len(values)):
        for j in range(len(values[k])):
            error = math.sqrt(sem[k][j] ** 2 + (reference_sem[k][j] if reference_sem else 0.) ** 2 + (floor * scales[j]) ** 2)
            worst = max(worst, abs(values[k][j] - reference[k][j]) / error)
    return worst


def trajectory_tables(units, sizes, accuracies, dimension):
    out = ''
    head = ['', *[f'{size} ({dimension(size)})' for size in sizes]]
    for accuracy in accuracies:
        suffix = f'.trajectories-{accuracy:g}'
        names = names_of(units, suffix)
        times, jumps, agreement = [], [], []
        for framework, configuration in names:
            t_row, j_row, a_row = [f'{framework} ({configuration})'], [f'{framework} ({configuration})'], [f'{framework} ({configuration})']
            for size in sizes:
                here = units.get(size, {})
                u = here.get(f'{framework}.{configuration}{suffix}')
                if u is None:
                    t_row.append(''), j_row.append(''), a_row.append('')
                elif 'seconds_each_mean' not in u:
                    t_row.append('> limit' if 'takes' in u.get('left_out', '') or 'left out from' in u.get('left_out', '') else '—' if 'left_out' in u else 'failed')
                    j_row.append(''), a_row.append('')
                else:
                    t_row.append(f"{seconds(u['seconds_each_mean'])} ({u['trajectories']})")
                    j_row.append(f"{u['jumps']:.4g} ± {u['jumps_sem']:.2g}")
                    master = here.get('reference.master')
                    own = here.get(f'cppqed.default{suffix}')
                    if master and 'values' in master:
                        a_row.append(f"{deviation_in_errors(u, master['values'], None, accuracy):.2g} (master)")
                    elif own and 'values' in own and framework != 'cppqed':
                        a_row.append(f"{deviation_in_errors(u, own['values'], own['sem'], accuracy):.2g} (C++QED)")
                    else:
                        a_row.append('')
            times.append(t_row), jumps.append(j_row), agreement.append(a_row)
        if not names:
            continue
        out += (f'With the tolerance that gives an accuracy of {accuracy:g} between jumps: the time of a trajectory (and how many were run):\n\n'
                + table(head, times) + '\nThe jumps of a trajectory, on average:\n\n' + table(head, jumps)
                + '\nThe largest deviation of an average from the master equation, or from the average of C++QED’s trajectories, in standard errors:\n\n'
                + table(head, agreement) + '\n')
    return out


def single_trajectory_table(units, sizes, accuracies, dimension):
    names = names_of(units, '.single-trajectory.ladder')
    if not names:
        return ''
    out = ''
    head = ['', *[f'{size} ({dimension(size)})' for size in sizes]]
    for accuracy in accuracies:
        rows = []
        for framework, configuration in names:
            row = [f'{framework} ({configuration})']
            for size in sizes:
                ladder = units.get(size, {}).get(f'{framework}.{configuration}.single-trajectory.ladder')
                runs = [r for r in (ladder or {}).get('runs', []) if 'values' in r]
                within = [k for k, r in enumerate(runs) if r['error'] <= accuracy and all(x['error'] <= accuracy for x in runs[k:])]
                row.append('' if ladder is None else f"{seconds(runs[within[0]]['seconds'][-1])} at {runs[within[0]]['rtol']:.0e}" if within else '—')
            rows.append(row)
        out += f'A single trajectory against the closed formula, to an accuracy of {accuracy:g} (one run, and the tolerance it takes):\n\n' + table(head, rows) + '\n'
    return out


def models_table(units, sizes):
    names = names_of(units, '.check')
    if not names:
        return ''
    rows = []
    for framework, configuration in names:
        row = [f'{framework} ({configuration})']
        for size in sizes:
            u = units.get(size, {}).get(f'{framework}.{configuration}.check')
            check = (u or {}).get('check')
            if u is None:
                row.append('')
            elif not check:
                row.append('failed')
            elif 'K' not in check:
                row.append(check.get('why', 'differs'))
            else:
                row.append(f"{max([check['K'], check['psi0'], *check['J']]):.1e}" + ('' if check['ok'] else ' DIFFERS'))
        rows.append(row)
    return ('The largest deviation of an element of the non-Hermitian Hamiltonian, of a jump operator or of the initial state from C++QED’s:\n\n'
            + table(['', *sizes], rows) + '\n')


def first_calls(results):
    """What the first solution of a process took beyond a later one is not in the times: here is how much it is."""
    found = {}
    for system in results['units'].values():
        for size in system.values():
            for name, u in size.items():
                for t in u.get('first_call', []) if isinstance(u.get('first_call'), list) else []:
                    if t:
                        found.setdefault(u['framework'], []).append(t)
    if not found:
        return ''
    rows = [[framework, seconds(min(ts)), seconds(sorted(ts)[len(ts) // 2]), seconds(max(ts))] for framework, ts in sorted(found.items())]
    return ('## The first solution of a process\n\nNot in any time above: the solution that a driver makes before the timed ones, over a thousandth of '
            'the first interval of output (a whole trajectory for trajectories). It holds the just-in-time compilation of Julia and of JAX. '
            'C++QED has none of it, and is compiled beforehand instead (the build log of the session has the time of that).\n\n'
            + table(['', 'shortest', 'median', 'longest'], rows) + '\n')


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    with open(sys.argv[1]) as f:
        results = json.load(f)

    print(f"# C++QED against other frameworks: {results.get('label') or 'a session'}, {results['date']}\n")
    print(f"- suite `{results['suite']}`, C++QED at `{results['commit']}`")
    lscpu = results.get('lscpu', {})
    print(f"- machine: {lscpu.get('Model name', results.get('machine'))}, {lscpu.get('CPU(s)', '?')} CPUs, {results.get('memory', '?')} of memory, {results.get('system')}")
    print(f"- every measured process pinned to core {results['core']}; {results['rounds']} processes for a timing; a solution may take {results['time_limit']:g} s")
    versions = {}
    for system in results['units'].values():
        for size in system.values():
            for u in size.values():
                if isinstance(u.get('versions'), dict):
                    versions.setdefault(u['framework'], u['versions'])
    for framework, v in sorted(versions.items()):
        print(f"- {framework}: " + ', '.join(f'{k} {x}' for k, x in v.items()))
    print()
    print('Times are medians (* where the processes span more than 10%); — the accuracy is not reached; > limit: over the time limit; '
          'failed: an error; blank: not run. report.py and run.py say how each figure is measured.\n')

    for described in results['systems']:
        system = described['system']
        units = results['units'].get(system)
        if not units:
            continue
        sizes = sizes_of(units)
        dims = described.get('dimensions', {})
        dimension = lambda size: dims.get(size, '?')
        print(f"## {described['title']}\n")
        print(f"Scanned: {described['scanned']} (with the dimension of the state vector in parentheses).\n")
        print('### The models\n')
        print(models_table(units, sizes) or 'Not compared.\n')
        matrix = [s for s in sizes if 'reference.master' in units[s]]
        if matrix:
            print('### The master equation\n')
            print(times_tables(units, matrix, 'master', results['accuracies'], dimension))
        vector = [s for s in sizes if 'reference.nojump' in units[s]]
        if vector:
            print('### The evolution between jumps\n')
            print('The Schrödinger equation with the non-Hermitian Hamiltonian, from a state that a trajectory reached, until its norm has decayed '
                  'about tenfold. The tolerances of the trajectories are calibrated on this.\n')
            print(times_tables(units, vector, 'nojump', results['accuracies'], dimension))
            print('### Quantum-jump trajectories\n')
            print(trajectory_tables(units, vector, results['trajectory_accuracies'], dimension))
            print(single_trajectory_table(units, vector, results['trajectory_accuracies'], dimension))
    print(first_calls(results))


if __name__ == '__main__':
    main()
