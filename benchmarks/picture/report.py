#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""What the interaction picture brings end to end (#91): the tables.

usage: report.py RESULTS.json [ACCURACY ...]

Prints Markdown tables from a results file of run.py. The accuracies default to 1e-4 and 1e-7.

- Counts: for each case and picture, the cost at an accuracy is that of the cheapest run of the tolerance ladder whose
  error against the reference is within it: evaluations of the right-hand side, and steps of the ODE engine.
- For a session recorded with --timings: the time of an evaluation in each picture, and from the two the wall time at
  equal accuracy, evaluations times the time of one. A star marks a time whose processes span more than 10% of their
  median; a dash, one that the run could not resolve.
"""
import json
import sys

PICTURES = ['Sch', 'UIP', 'IP']

SYSTEMS = [('mode driven', 'A driven, damped mode (`mode_qjmc`), one photon in the steady state', ['cutoff', 'delta']),
           ('mode free', 'A mode decaying from four photons, without a drive (`mode_qjmc`)', ['cutoff', 'delta']),
           ('jc', 'Jaynes–Cummings under the master equation (`jc_master`)', ['cutoff', 'delta', 'g'])]


def cheapest(runs, accuracy):
    within = [r for r in runs if 'evaluations' in r and r['error'] <= accuracy]
    return min(within, key=lambda r: r['evaluations']) if within else None


def number(n):
    return f'{n:,}'.replace(',', ' ')


def markdown(head, rows):
    return '\n'.join(['| ' + ' | '.join(head) + ' |', '|' + '---|' * len(head)] + ['| ' + ' | '.join(r) + ' |' for r in rows])


def counts_table(cases, parameters, accuracy):
    head = [*parameters] + [f'{p} evaluations' for p in PICTURES] + [f'{p} steps' for p in PICTURES] + ['Sch ÷ UIP', 'Sch ÷ IP']
    rows = []
    for case in cases:
        best = {p: cheapest(case['runs'].get(p, []), accuracy) for p in PICTURES}
        row = [f'{case[k]:g}' for k in parameters]
        row += ['—' if best[p] is None else number(best[p]['evaluations']) for p in PICTURES]
        row += ['—' if best[p] is None else number(best[p]['steps']) for p in PICTURES]
        row += ['—' if best['Sch'] is None or best[p] is None else f"{best['Sch']['evaluations'] / best[p]['evaluations']:.2f}" for p in ('UIP', 'IP')]
        rows.append(row)
    return markdown(head, rows)


def microseconds(case, picture):
    return case.get('timing', {}).get(picture, {}).get('microsecondsPerEvaluation')


def timing_table(cases, parameters):
    head = [*parameters] + [f'{p}, µs' for p in PICTURES] + ['UIP ÷ Sch', 'IP ÷ Sch']
    rows = []
    for case in cases:
        t = {p: microseconds(case, p) for p in PICTURES}
        star = {p: '*' if case.get('timing', {}).get(p, {}).get('spread', 0) > .1 else '' for p in PICTURES}
        row = [f'{case[k]:g}' for k in parameters]
        row += ['—' if t[p] is None else f'{t[p]:.3g}{star[p]}' for p in PICTURES]
        row += ['—' if t['Sch'] is None or t[p] is None else f"{t[p] / t['Sch']:.2f}" for p in ('UIP', 'IP')]
        rows.append(row)
    return markdown(head, rows)


def wall_table(cases, parameters, accuracies):
    head = [*parameters] + [f'Sch ÷ {p}, to {a:g}' for a in accuracies for p in ('UIP', 'IP')]
    rows = []
    for case in cases:
        row = [f'{case[k]:g}' for k in parameters]
        for accuracy in accuracies:
            best = {p: cheapest(case['runs'].get(p, []), accuracy) for p in PICTURES}
            t = {p: microseconds(case, p) for p in PICTURES}
            for p in ('UIP', 'IP'):
                known = best['Sch'] is not None and best[p] is not None and t['Sch'] is not None and t[p] is not None
                row.append(f"{best['Sch']['evaluations'] * t['Sch'] / (best[p]['evaluations'] * t[p]):.2f}" if known else '—')
        rows.append(row)
    return markdown(head, rows)


def main():
    with open(sys.argv[1]) as f:
        results = json.load(f)
    accuracies = [float(a) for a in sys.argv[2:]] or [1e-4, 1e-7]
    timings = results.get('timings', False)

    print(f"Session: {results['date']}, commit `{results['commit'][:8]}{'-dirty' if results['commit'].endswith('dirty') else ''}`"
          + (f", {results['label']}" if results['label'] else '') + ('' if timings else '; wall times not recorded for quotation')
          + (f"; every process with `{results['preload']}` preloaded" if results.get('preload') else '') + '.\n')

    if 'lscpu' in results:
        print('```')
        for k, v in results['lscpu'].items():
            print(f'{k + ":":22}{v}')
        print(f"{'system:':22}{results.get('system', '')}")
        if timings:
            print(f"{'pinning:':22}{'core ' + results['core'] if results.get('core') else 'none'}")
            print(f"{'processes per time:':22}{results['rounds']}")
        for name in ('stateAtStart', 'stateAtEnd'):
            state = results.get(name, {})
            print(f"{name + ':':22}{state.get('time', '')}, load average {state.get('loadAverage', '?')}"
                  + (f", steal ticks of the core {state['stealTicks']}" if 'stealTicks' in state else ''))
        print('```\n')

    for system, title, parameters in SYSTEMS:
        cases = [c for c in results['cases'] if c['system'] == system and 'failed' not in c['runs']]
        if not cases:
            continue
        print(f'## {title}\n')
        for accuracy in accuracies:
            print(f'**Evaluations and steps, to an accuracy of {accuracy:g}**\n')
            print(counts_table(cases, parameters, accuracy) + '\n')
        if timings:
            print('**The time of an evaluation**\n')
            print(timing_table(cases, parameters) + '\n')
            print('**Wall time at equal accuracy: evaluations times the time of one**\n')
            print(wall_table(cases, parameters, accuracies) + '\n')


if __name__ == '__main__':
    main()
