#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""What the interaction picture brings end to end (#91): the tables.

usage: report.py RESULTS.json [ACCURACY ...]

Prints Markdown tables from a results file of run.py. For each case and picture, the cost at an accuracy is that of the
cheapest run of the tolerance ladder whose error against the reference is within it: evaluations of the right-hand
side, which is what a run spends its time on, and steps of the ODE engine. The accuracies default to 1e-4 and 1e-7.
Wall times are printed only for a session recorded with --timings.
"""
import json
import sys

PICTURES = ['Sch', 'UIP', 'IP']


def cheapest(runs, accuracy):
    within = [r for r in runs if 'evaluations' in r and r['error'] <= accuracy]
    return min(within, key=lambda r: r['evaluations']) if within else None


def cell(run, key):
    return '—' if run is None else f"{run[key]:,}".replace(',', ' ')


def ratio(a, b):
    return '—' if a is None or b is None else f"{a['evaluations'] / b['evaluations']:.2f}"


def table(cases, parameters, accuracy, timings):
    head = [*parameters] + [f'{p} evaluations' for p in PICTURES] + [f'{p} steps' for p in PICTURES] + ['Sch ÷ UIP', 'Sch ÷ IP']
    if timings:
        head += [f'{p} µs per evaluation' for p in PICTURES]
    lines = ['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)]
    for case in cases:
        best = {p: cheapest(case['runs'].get(p, []), accuracy) for p in PICTURES}
        row = [f"{case[k]:g}" for k in parameters]
        row += [cell(best[p], 'evaluations') for p in PICTURES] + [cell(best[p], 'steps') for p in PICTURES]
        row += [ratio(best['Sch'], best['UIP']), ratio(best['Sch'], best['IP'])]
        if timings:
            row += ['—' if best[p] is None else f"{1e6 * best[p]['seconds'] / best[p]['evaluations']:.2f}" for p in PICTURES]
        lines.append('| ' + ' | '.join(row) + ' |')
    return '\n'.join(lines)


def main():
    with open(sys.argv[1]) as f:
        results = json.load(f)
    accuracies = [float(a) for a in sys.argv[2:]] or [1e-4, 1e-7]
    timings = results.get('timings', False)

    print(f"Session: {results['date']}, commit `{results['commit'][:8]}{'-dirty' if results['commit'].endswith('dirty') else ''}`"
          + (f", {results['label']}" if results['label'] else '') + ('' if timings else '; wall times not recorded for quotation') + '.\n')

    for system, title, parameters in [('mode driven', 'A driven, damped mode (`mode_qjmc`), one photon in the steady state', ['cutoff', 'delta']),
                                      ('mode free', 'A mode decaying from four photons, without a drive (`mode_qjmc`)', ['cutoff', 'delta']),
                                      ('jc', 'Jaynes–Cummings under the master equation (`jc_master`)', ['cutoff', 'delta', 'g'])]:
        cases = [c for c in results['cases'] if c['system'] == system and 'failed' not in c['runs']]
        for accuracy in accuracies:
            print(f'**{title}, to an accuracy of {accuracy:g}**\n')
            print(table(cases, parameters, accuracy, timings) + '\n')


if __name__ == '__main__':
    main()
