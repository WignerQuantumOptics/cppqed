#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""C++QED against other frameworks, at equal accuracy (#80): the tables of a session.

usage: report.py OUT/results.json        prints Markdown

For each system: whether the models of the frameworks are that of C++QED; the time of the master equation and of the
evolution between jumps at each accuracy, for each framework and configuration against the size; the tolerance that
single trajectories need for each accuracy, and the time of a trajectory at it, with how the averages compare; and
what a first call costs. run.py describes how each of these is measured.

In a table of times:
  a time      the median over the processes and repeats of the session; * if they span more than 10% of it
  —           the framework doesn't reach this accuracy with any tolerance of the ladder
  > limit     a solution took longer than the time limit of the session, here or at a smaller size, or was bound to,
              from the time it took at the size before and how much more it evolves here (run.py: foresee)
  failed      the framework stopped with an error, here or at a smaller size (the result of the unit has it)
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
    timing = (units.get(stem + '.timings') or {}).get('accuracies', {}).get(f'{accuracy:g}')
    if timing and timing.get('median'):
        spread = (max(timing['seconds']) - min(timing['seconds'])) / timing['median']
        return seconds(timing['median']) + ('*' if spread > .1 else ''), timing['median']
    if ladder.get('left_out', '').startswith('not run from'):  # after a failure at a smaller size
        return 'failed', None
    if (ladder.get('left_out') or ladder.get('over_limit') or ladder.get('failure', '').startswith('stopped')
            or any('skipped' in r for r in ladder.get('runs', []))):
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
            why = (ladder or {}).get('left_out', '')
            row.append('' if ladder is None else f'{min(errors):.1e}' if errors else 'failed' if not why or why.startswith('not run from') else '> limit')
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
    The unit is the three together. Returned are the median of the deviations over the instants and the observables,
    and the largest one.
    - For a sampler that is right the median is below 1 (0.7 where the standard error is the whole of the unit).
    - The largest one is the largest of about a hundred, so a few; with a few dozen trajectories it can be 5 to 8
      where a value has rare, large contributions (the square of a thermal photon number: seen with 64 trajectories
      of a sampler that 2000 trajectories showed to be right). It is settled by more trajectories: for a sampler
      that is off by a fixed amount, both figures grow with the square root of their number.
    """
    deviations = []
    values, sem = result['values'], result['sem']
    scales = [max(1., *(abs(row[j]) for row in reference)) for j in range(len(reference[0]))]
    floor = max(100 * accuracy, 1 / result['trajectories'])
    for k in range(1, len(values)):
        for j in range(len(values[k])):
            error = math.sqrt(sem[k][j] ** 2 + (reference_sem[k][j] if reference_sem else 0.) ** 2 + (floor * scales[j]) ** 2)
            deviations.append(abs(values[k][j] - reference[k][j]) / error)
    deviations.sort()
    return deviations[len(deviations) // 2], deviations[-1]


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
                    why = u.get('left_out', '')
                    t_row.append('failed' if why.startswith('not run from') else '> limit' if 'takes' in why or 'left out from' in why else '—' if why else 'failed')
                    j_row.append(''), a_row.append('')
                else:
                    t_row.append(f"{seconds(u['seconds_each_mean'])} ({u['trajectories']})")
                    j_row.append(f"{u['jumps']:.4g} ± {u['jumps_sem']:.2g}")
                    master = here.get('reference.master')
                    own = here.get(f'cppqed.default{suffix}')
                    if master and 'values' in master:
                        a_row.append('{:.2g} / {:.2g} (master)'.format(*deviation_in_errors(u, master['values'], None, accuracy)))
                    elif own and 'values' in own and framework != 'cppqed':
                        a_row.append('{:.2g} / {:.2g} (C++QED)'.format(*deviation_in_errors(u, own['values'], own['sem'], accuracy)))
                    else:
                        a_row.append('')
            times.append(t_row), jumps.append(j_row), agreement.append(a_row)
        if not names:
            continue
        calibrated = any(name.endswith('.ladder') and '.calibration-' in name for size in units.values() for name in size)
        out += ((f'With the tolerance at which single trajectories have an accuracy of {accuracy:g}' if calibrated else
                 f'With the tolerance that gives an accuracy of {accuracy:g} between jumps (which is not the accuracy of the trajectories: a session '
                 'before 2026-12-30, whose times of trajectories are not at equal accuracy)') + ': the time of a trajectory (and how many were run):\n\n'
                + table(head, times) + '\nThe jumps of a trajectory, on average:\n\n' + table(head, jumps)
                + '\nThe deviation of the averages from the master equation, or from the averages of C++QED’s trajectories, in standard errors: '
                  'the median over the instants and the observables / the largest:\n\n'
                + table(head, agreement) + '\n')
    return out


def needed_run(ladder, accuracy):
    """The loosest run of a ladder that is within the accuracy, with every tighter one that ran within it too: (index, run), or (None, None)."""
    runs = (ladder or {}).get('runs', [])
    solved = lambda r: 'values' in r and isinstance(r.get('error'), (int, float))
    for k, run in enumerate(runs):
        if solved(run) and run['error'] <= accuracy and all(r['error'] <= accuracy for r in runs[k:] if solved(r)):
            return k, run
    return None, None


def calibration_tables(units, sizes, accuracies, dimension):
    """The tolerance that the trajectories of each framework are run at: what single trajectories need, each against itself."""
    names = names_of(units, '.calibration-1.ladder')
    if not names:
        return ''
    out = ''
    head = ['', *[f'{size} ({dimension(size)})' for size in sizes]]
    for accuracy in accuracies:
        rows, reference, trajectories, closed = [], None, 0, False
        for framework, configuration in names:
            row = [f'{framework} ({configuration})']
            for size in sizes:
                here = units.get(size, {})
                ladders = [u for name, u in sorted(here.items()) if name.startswith(f'{framework}.{configuration}.calibration-') and name.endswith('.ladder')]
                if not ladders:
                    row.append('')
                    continue
                trajectories = max(trajectories, len(ladders))
                reference = next((u['reference_run']['rtol'] for u in ladders if u.get('reference_run')), reference)
                needed = sorted((k if k is not None else math.inf, i) for i, u in enumerate(ladders) for k in [needed_run(u, accuracy)[0]])
                k, i = needed[len(needed) // 2]
                if k == math.inf:
                    row.append('> limit' if any(u.get('too_slow') or u.get('left_out') for u in ladders) else 'failed' if any(u.get('no_reference') or u.get('failure') for u in ladders) else '—')
                    continue
                run = ladders[i]['runs'][k]
                against = run.get('error_against_the_closed_formula')
                closed |= against is not None
                row.append(f"{run['rtol']:.0e}" + (f' ({against:.0e})' if against is not None else ''))
            rows.append(row)
        out += (f'The tolerance at which a single trajectory is within {accuracy:g} of itself at a tolerance of {reference or "?"} (its values, and '
                f'its number of jumps): the median of what '
                f'{trajectories} trajectories need' + ('; in parentheses how far that trajectory is from the closed formula' if closed else '')
                + '. The ensembles below are run with it.\n\n' + table(head, rows) + '\n')
    return out


def single_trajectory_table(units, sizes, accuracies, dimension):
    """Of sessions before 2026-12-30, where the tolerance of trajectories was that of the evolution between jumps, and a single trajectory was only looked at."""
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
    rows, lazy = [], False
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
                # lazy operators: how far their sparse form is from the operators compared, if the driver could make it
                lazy |= 'lazy' in check or 'lazy_not_compared' in check
                row.append(f"{max([check['K'], check['psi0'], *check['J'], check.get('lazy', 0.)]):.1e}" + ('' if check['ok'] else ' DIFFERS')
                           + (' (the lazy forms were not compared)' if 'lazy_not_compared' in check else ''))
        rows.append(row)
    return ('The largest deviation of an element of the non-Hermitian Hamiltonian, of a jump operator or of the initial state from C++QED’s, '
            'on the scale of the largest element of the operator where that is above 1'
            + (' (for lazy operators, which are not matrices, also of their sparse form from the matrices compared)' if lazy else '') + ':\n\n'
            + table(['', *sizes], rows) + '\n')


def first_calls(results):
    """What a process does before its timed solutions is not in the times: here is how long it takes."""
    first, compiled = {}, {}
    for system in results['units'].values():
        for size in system.values():
            for u in size.values():
                for t in u.get('first_call') or []:
                    if t:
                        first.setdefault(u['framework'], []).append(t)
                for timing in (u.get('accuracies') or {}).values():
                    for t in timing.get('compilation') or []:
                        compiled.setdefault(u['framework'], []).append(t)
    out = ''
    if first:
        rows = [[framework, seconds(min(ts)), seconds(sorted(ts)[len(ts) // 2]), seconds(max(ts))] for framework, ts in sorted(first.items())]
        out += ('## The first solution of a process\n\nNot in any time above: the solution that a driver makes before the timed ones, over a thousandth of '
                'the first interval of output (a whole trajectory for trajectories). For Julia it holds the just-in-time compilation. '
                'C++QED has none of it, and is compiled beforehand instead (`compile-times.txt` of a session has the time of that).\n\n'
                + table(['', 'shortest', 'median', 'longest'], rows) + '\n')
    if compiled:
        rows = [[framework, seconds(min(ts)), seconds(sorted(ts)[len(ts) // 2]), seconds(max(ts))] for framework, ts in sorted(compiled.items())]
        out += ('What JAX compiles is for one pair of tolerances, so the compiled configurations do it before every timed run, together with a first '
                'solution: not in any time above either.\n\n' + table(['', 'shortest', 'median', 'longest'], rows) + '\n')
    return out


PROBLEMS = {'master': 'the master equation', 'nojump': 'the evolution between jumps', 'trajectories': 'quantum-jump trajectories'}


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
    problems = results.get('problems') or list(PROBLEMS)
    if set(problems) != set(PROBLEMS):
        print('- **of the problems, only ' + ' and '.join(PROBLEMS[p] for p in PROBLEMS if p in problems) + '**')
    versions = {}
    for system in results['units'].values():
        for size in system.values():
            for u in size.values():
                if isinstance(u.get('versions'), dict):
                    versions.setdefault(u['framework'], u['versions'])
    for framework, v in sorted(versions.items()):
        print(f"- {framework}: " + ', '.join(f'{k} {x}' for k, x in v.items()))
    if results.get('errors'):
        print(f"\n**{len(results['errors'])} stages of the session failed in run.py itself** (`errors` in results.json has them): "
              + '; '.join(e['stage'] for e in results['errors'][:10]))
    print()
    print('Times are medians (* where the processes span more than 10%); — the accuracy is not reached; > limit: over the time limit, '
          'or bound to be, from the time at the size before; '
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
        # A session of some of the problems (run.py --problems) has a heading only over what it measured. The reference of
        # the master equation is there without that problem too, at the sizes where averages of trajectories are compared with it.
        matrix = [s for s in sizes if 'reference.master' in units[s]]
        if matrix and 'master' in problems:
            print('### The master equation\n')
            print(times_tables(units, matrix, 'master', results['accuracies'], dimension))
        between = [s for s in sizes if 'reference.nojump' in units[s]]
        if between and 'nojump' in problems:
            print('### The evolution between jumps\n')
            print('The Schrödinger equation with the non-Hermitian Hamiltonian, from a state that a trajectory reached, until its norm has decayed '
                  'about tenfold.\n')
            print(times_tables(units, between, 'nojump', results['accuracies'], dimension))
        vector = [s for s in sizes if any('.calibration-' in name or '.trajectories-' in name or name.endswith('.single-trajectory.ladder') for name in units[s])]
        if vector and 'trajectories' in problems:
            print('### Quantum-jump trajectories\n')
            print(calibration_tables(units, vector, results['trajectory_accuracies'], dimension))
            print(trajectory_tables(units, vector, results['trajectory_accuracies'], dimension))
            print(single_trajectory_table(units, vector, results['trajectory_accuracies'], dimension))
    print(first_calls(results))


if __name__ == '__main__':
    main()
