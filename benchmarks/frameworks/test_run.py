#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""The parts of a session that a smoke session never reaches (#80): the time limit, failures, and going on after them.

usage: test_run.py          seconds; the exit code is 1 if something is not as expected (CTest: frameworks_session)

A session runs unattended for days, so run.py has to survive whatever a driver does, and must not wait for what
cannot be solved in time. None of that happens with small systems and frameworks that work. Here run.py meets
drivers that are made up: solutions of a given length, failures, a driver that says nothing. Nothing is built and
no framework is needed: C++QED is made up as well. Only the standard library is used.

A change to how run.py treats the time limit, a failure or a restart gets its case here.
"""
import contextlib
import io
import os
import sys
import tempfile
import time

import cases
import report
import run

FULL = {x['system']: x for x in cases.suite('full')}
SMOKE = {x['system']: x for x in cases.suite('smoke')}
REFERENCE = [[0., 1.]] * (run.INTERVALS + 1)          # what every made-up solution of the master equation gives
DECAYING = [[1., 0., 1.]] * (run.INTERVALS + 1)       # and of the evolution between jumps: a norm first, which is not zero


def quietly(do, *args):
    """run.py logs every unit of work: not here."""
    with contextlib.redirect_stdout(io.StringIO()):
        return do(*args)


def made_up_cppqed(seconds=.01, fail=None):
    def cppqed(case, evol, picture, T, intervals, rtol, atol, extra=(), timeout=None):
        if fail is not None and (error := fail(case, evol, picture, timeout)):
            return error
        if '--dumpState' in extra:
            open(extra[list(extra).index('--dumpState') + 1], 'w').close()
        return {'seconds': seconds, 'values': DECAYING if evol == 'nojump' else REFERENCE,
                'stats': {'steps': 1, 'failed_steps': 0, 'evaluations': 6, 'jumps': 4}}
    return cppqed


def made_up_driver(calls, seconds=lambda case, problem: .01, respond=None):
    """A driver that solves everything exactly, in a given time; respond(case, configuration, problem, runs, tag) may answer instead."""
    def driver(case, framework, configuration, problem, T, runs, tag, psi0=None, operators=None, intervals=run.INTERVALS, enough=None):
        calls.append((case.size, framework, configuration['name'], problem, tag))
        if respond is not None and (answer := respond(case, configuration, problem, runs, tag)) is not None:
            return answer
        took = seconds(case, problem)
        if problem == 'trajectories':
            one = runs[0]
            n = len(one['seeds'])
            return {'framework': framework, 'finished': True, 'runs': [{'rtol': one['rtol'], 'atol': one['atol'], 'seconds': [took * n], 'trajectories': n,
                                                                       'values': REFERENCE, 'sem': REFERENCE, 'jumps': 1., 'jumps_sem': .1}]}
        some = runs[:3] if tag.endswith('ladder') else runs  # as if run.py had ended the ladder
        return {'framework': framework, 'finished': True, 'seconds_first_call': .1,
                'runs': [{'rtol': r['rtol'], 'atol': r['atol'], 'seconds': [took] * r.get('repeats', 1),
                          'values': DECAYING if problem == 'nojump' else REFERENCE} for r in some]}
    return driver


def session(out, calls, limit=1800., **made_up):
    s = run.Session(out, '/nowhere', {'qutip': ['false'], 'quantumoptics': ['false']}, None, 1, limit, False)
    s.driver = made_up_driver(calls, **{k: v for k, v in made_up.items() if k in ('seconds', 'respond')})
    s.cppqed = made_up_cppqed(**{k[len('cppqed_'):]: v for k, v in made_up.items() if k.startswith('cppqed_')})
    return s


def models_agree(s, sizes, framework):
    for case in sizes:
        for configuration in run.CONFIGURATIONS[framework]:
            run.write_json(s.path(case, f'{framework}.{configuration["name"]}.check.json'), {'check': {'ok': True}})


def units_of(out, system):
    units, root = {}, os.path.join(out, 'units', system)
    for size in os.listdir(root):
        for name in os.listdir(os.path.join(root, size)):
            units.setdefault(size, {})[name[:-len('.json')]] = run.read_json(os.path.join(root, size, name))
    return units


@contextlib.contextmanager
def only(framework, *names):
    """The configurations of a framework that a case is about."""
    all_of_them = run.CONFIGURATIONS[framework]
    run.CONFIGURATIONS[framework] = [c for c in all_of_them if c['name'] in names]
    try:
        yield
    finally:
        run.CONFIGURATIONS[framework] = all_of_them


# ── the cases ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def errors():
    """The error of a run: what is not a number, or is missing, is not accurate."""
    nan, inf = float('nan'), float('inf')
    ref = [[1., 2.], [1., 2.], [1., 2.]]
    assert run.error_of([[1., 2.], [1., 2.], [1., 2.]], ref) == 0.
    assert run.error_of([[9., 9.], [1., 2.], [1., 2.]], ref) == 0., 'the first instant is the initial condition'
    assert abs(run.error_of([[1., 2.], [1., 2.5], [1., 2.]], ref) - .25) < 1e-15, 'on the scale of the largest size of the observable'
    assert abs(run.error_of([[1., 2.], [1.5, 2.], [1., 2.]], ref) - .5) < 1e-15, 'absolutely where that size is not above 1'
    for bad in (nan, inf, None):
        assert run.error_of([[1., 2.], [1., bad], [1., 2.]], ref) == inf, f'{bad} is not a value'
        assert run.error_of([[1., 2.], [1., 2.], [bad, 2.]], ref) == inf, f'{bad} is not a value'
    assert run.error_of([[1., 2.], [1., 2.]], ref) == inf, 'fewer instants'
    assert run.error_of([[1., 2.], [1.], [1., 2.]], ref) == inf, 'fewer observables'
    assert run.error_of(run.normalized([[2., 4.], [2., 4.], [2., 4.]]), [[2., 2.], [2., 2.], [2., 2.]], True) == 0., 'a state that is not normalized'
    assert run.error_of(run.normalized([[1., 2.], [0., 2.], [1., 2.]]), ref, True) == inf, 'a norm of zero'


def choice():
    """The tolerance for an accuracy: the loosest one within it, with every tighter run within it as well."""
    rungs = lambda errors: {'runs': [{'rtol': 10. ** -k, 'values': [], 'error': e} if e is not None else {'rtol': 10. ** -k, 'error': 'it failed'}
                                     for k, e in enumerate(errors, 2)]}
    assert run.chosen(rungs([1e-3, 1e-5, 1e-6, 1e-9]), 1e-4)[0] == 1
    assert run.chosen(rungs([1e-3, 1e-5, 1e-3, 1e-9]), 1e-4)[0] == 3, 'a tighter run that is not within the accuracy: the one before was luck'
    assert run.chosen(rungs([1e-3, 1e-5, None, 1e-9]), 1e-4)[0] == 1, 'a run that failed says nothing'
    assert run.chosen(rungs([1e-3, 1e-5]), 1e-7) == (None, None), 'the accuracy is not reached'
    assert run.chosen(rungs([1e-9]), 1e-4)[0] == 0, 'more accurate than asked at the loosest tolerance'


def a_ladder_ends():
    """A ladder ends when two runs in a row are within a tenth of the tightest accuracy: the tolerances beyond are the expensive ones."""
    with tempfile.TemporaryDirectory() as out:
        s = session(out, [])
        asked = []

        def cppqed(case, evol, picture, T, intervals, rtol, atol, extra=(), timeout=None):
            asked.append(rtol)
            off = rtol * 1e-3  # this integrator is a thousand times as accurate as it is asked to be
            return {'seconds': .01, 'values': [[0., 1. + off]] * (intervals + 1), 'stats': {}}

        s.cppqed = cppqed
        case = FULL['kerr']['matrix'][0]
        result = run.ladder(s, 'cppqed', lambda runs, tag, enough: s.cppqed_runs(case, 'master', 'Sch', case.T, runs, (), enough), REFERENCE, False, [1e-4, 1e-7])
        within = [r['error'] <= 1e-8 for r in result['runs']]
        assert within[-2:] == [True, True] and not any(within[:-2]), within
        assert len(asked) < len(run.LADDER) and 'ended' in result, 'the rest of the ladder is not run'
        assert run.chosen(result, 1e-4)[1]['rtol'] == run.LADDER[0] and run.chosen(result, 1e-7)[1]['rtol'] < 1e-4


def a_size_that_cannot_be_done():
    """The master equation: a size is left out without being tried where the time at the size before puts a solution beyond the point of being stopped."""
    sizes = FULL['kerr']['matrix']  # the elements of the density operator grow fourfold from one to the next
    for at_256, tried_at_512 in ((1000., False),   # 4000 s foreseen, beyond 2 × 1800: not tried
                                 (800., True)):    # 3200 s foreseen: tried, and it takes 5000 s
        times = {32: 1., 64: 10., 128: 100., 256: at_256, 512: 5000.}
        with tempfile.TemporaryDirectory() as out, only('qutip', 'vern7'):
            calls = []
            s = session(out, calls, seconds=lambda case, problem: times[case.size])
            models_agree(s, sizes, 'qutip')
            for case in sizes:
                quietly(run.master_equation, s, case, ['qutip'])
            assert (512 in {size for size, *_ in calls}) == tried_at_512, (at_256, calls)
            units = units_of(out, 'kerr')
            cells = [report.timing_cell(units[str(case.size)], 'qutip', 'vern7', 'master', 1e-4)[0] for case in sizes]
            assert cells[-1] == '> limit' and '> limit' not in cells[:-1], cells
            if tried_at_512:  # over the limit: measured once, and not timed again
                assert units['512']['qutip.vern7.master.ladder'].get('over_limit') and 'qutip.vern7.master.timings' not in units['512']
            else:
                assert units['512']['qutip.vern7.master.ladder']['left_out'].startswith('left out from the size 512 on')
            # started again, the session runs nothing again, and leaves out what it left out
            again = []
            s2 = session(out, again, seconds=lambda case, problem: times[case.size])
            for case in sizes:
                quietly(run.master_equation, s2, case, ['qutip'])
            assert not again and set(s2.over) == set(s.over), (again, s2.over, s.over)


def trajectories_that_cannot_be_done():
    """Trajectories: fewer than FEWEST_TRAJECTORIES within the limit, as judged from the size before, are not tried."""
    sizes = FULL['atoms']['vector']  # the amplitudes grow threefold
    each = {1: .1, 2: 1., 3: 20., 4: 200.}  # with 5 atoms 600 s are foreseen: beyond 2 × 1800 / 8
    with tempfile.TemporaryDirectory() as out, only('qutip', 'vern7'):
        calls = []
        s = session(out, calls, seconds=lambda case, problem: each[case.size] if problem == 'trajectories' else .01)
        models_agree(s, sizes, 'qutip')

        def all_sizes(s):
            for case in sizes:
                if quietly(run.between_jumps, s, case, ['qutip']) is not None:
                    quietly(run.trajectories, s, case, ['qutip'])

        all_sizes(s)
        assert sorted({size for size, _, _, problem, _ in calls if problem == 'trajectories'}) == [1, 2, 3, 4], calls
        units = units_of(out, 'atoms')
        assert units['4']['qutip.vern7.trajectories-0.0001']['trajectories'] == 9, 'as many as the limit allows: 1800 s / 200 s'
        for accuracy in ('0.0001', '1e-06'):
            for size in ('5', '6'):
                assert units[size][f'qutip.vern7.trajectories-{accuracy}']['left_out'].startswith('left out from the size 5 on'), (size, accuracy)
        table = report.trajectory_tables(units, report.sizes_of(units), [1e-4], lambda size: '?')
        assert table.count('> limit') == 2 and 'failed' not in table, table
        again = []
        s2 = session(out, again, seconds=lambda case, problem: each[case.size])
        all_sizes(s2)
        assert not again and set(s2.over) == set(s.over), (again, s2.over)


def trajectories_that_do_not_end():
    """Trajectories that are stopped (a driver by run.py, C++QED by its timeout) leave the larger sizes out, like those that are too slow."""
    small, large = SMOKE['jaynes-cummings']['vector'][:2]
    stopped = lambda case, configuration, problem, runs, tag: (
        {'framework': 'qutip', 'runs': [], 'failure': 'stopped: no solution within 4200 s: … the log'} if problem == 'trajectories' else None)
    timed_out = lambda case, evol, picture, timeout: {'error': f'no result after {timeout:.0f} s', 'over_limit': True} if evol == 'qjmc' and timeout else None
    with tempfile.TemporaryDirectory() as out, only('qutip', 'vern7'), only('cppqed', 'default'):
        calls = []
        s = session(out, calls, respond=stopped)
        models_agree(s, (small, large), 'qutip')
        cppqed = s.cppqed  # the trajectory that the state is taken from ends; those of the ensemble do not
        asked = []

        def all_sizes(s):
            for case in (small, large):
                s.cppqed = cppqed
                window = quietly(run.between_jumps, s, case, ['cppqed', 'qutip'])
                s.cppqed = lambda case, evol, *a, timeout=None, **k: asked.append(case.size) or made_up_cppqed(fail=timed_out)(case, evol, *a, timeout=timeout, **k)
                if window is not None:
                    quietly(run.trajectories, s, case, ['cppqed', 'qutip'])

        all_sizes(s)
        assert [c for c in calls if c[3] == 'trajectories'] == [(small.size, 'qutip', 'vern7', 'trajectories', 'trajectories-0.0001-2')], calls
        assert asked == [small.size], 'C++QED: one trajectory that did not end, and no more'
        units = units_of(out, 'jaynes-cummings')
        for name in ('cppqed.default', 'qutip.vern7'):
            assert units[str(small.size)][f'{name}.trajectories-0.0001'].get('too_slow')
            for size, accuracy in ((small.size, '1e-06'), (large.size, '0.0001'), (large.size, '1e-06')):
                assert units[str(size)][f'{name}.trajectories-{accuracy}']['left_out'].startswith(f'left out from the size {small.size} on'), (name, size)
        table = report.trajectory_tables(units, report.sizes_of(units), [1e-4, 1e-6], lambda size: '?')
        assert table.count('> limit') == 8 and 'failed' not in table, table
        before = (len(calls), len(asked))
        s2 = session(out, calls, respond=stopped)
        cppqed = s2.cppqed
        all_sizes(s2)
        assert (len(calls), len(asked)) == before and set(s2.over) == set(s.over), 'started again: nothing is run again'


def failures():
    """A driver that stops, one whose every run fails, and an answer that run.py stumbles over: each is recorded, the others go on, and the tables say failed."""
    sizes = FULL['jaynes-cummings']['matrix'][:2]

    def respond(case, configuration, problem, runs, tag):
        if configuration['name'] == 'sparse':  # the driver stops with an error before any run
            return {'framework': 'quantumoptics', 'runs': [], 'failure': 'exit code 1: … FAILED: MethodError: no method matching …'}
        if configuration['name'] == 'lazy':    # something that run.py did not expect of a driver
            raise KeyError('what run.py did not expect')
        return {'framework': 'quantumoptics', 'finished': True, 'runs': [{'rtol': r['rtol'], 'atol': r['atol'], 'error': 'DimensionMismatch'} for r in runs]}

    with tempfile.TemporaryDirectory() as out:
        calls = []
        s = session(out, calls, respond=respond)
        models_agree(s, sizes, 'quantumoptics')
        for case in sizes:
            quietly(run.master_equation, s, case, ['quantumoptics'])
        assert [(size, name) for size, _, name, _, _ in calls] == [(sizes[0].size, name) for name in ('sparse', 'lazy', 'lazy-adjoints')], calls
        units = units_of(out, 'jaynes-cummings')
        first, second = units[str(sizes[0].size)], units[str(sizes[1].size)]
        assert first['quantumoptics.lazy.master.ladder']['failure'].startswith('run.py: KeyError') and 'traceback' in first['quantumoptics.lazy.master.ladder']
        for name, why in (('sparse', 'exit code 1'), ('lazy', 'run.py: KeyError'), ('lazy-adjoints', 'DimensionMismatch')):
            assert second[f'quantumoptics.{name}.master.ladder']['left_out'].startswith(f'not run from the size {sizes[0].size} on, after a failure: {why}'), name
        table = report.times_tables(units, report.sizes_of(units), 'master', [1e-4], lambda size: '?')
        assert table.count('failed') == 12 and '> limit' not in table, table

    # a solution that is not a number is solved, and is not accurate: the accuracy is not reached
    with tempfile.TemporaryDirectory() as out, only('qutip', 'vern7'):
        blown_up = lambda case, configuration, problem, runs, tag: {'framework': 'qutip', 'finished': True, 'runs': [
            {'rtol': r['rtol'], 'atol': r['atol'], 'seconds': [.01], 'values': [[float('nan'), float('nan')]] * (run.INTERVALS + 1)} for r in runs[:3]]}
        s = session(out, [], respond=blown_up)
        models_agree(s, sizes[:1], 'qutip')
        quietly(run.master_equation, s, sizes[0], ['qutip'])
        units = units_of(out, 'jaynes-cummings')[str(sizes[0].size)]
        assert all(r['error'] == float('inf') for r in units['qutip.vern7.master.ladder']['runs']) and 'qutip.vern7.master.timings' not in units
        assert report.timing_cell(units, 'qutip', 'vern7', 'master', 1e-4)[0] == '—'


def a_silent_driver():
    """A driver that gives no sign of life is stopped; after the second time in a row its framework is given up. One that exits with an error is not."""
    case = SMOKE['cavity']['vector'][0]
    start_patience, run.START_PATIENCE = run.START_PATIENCE, 1.
    try:
        with tempfile.TemporaryDirectory() as out:
            # a limit below zero makes the patience of this session a second: 600 s + PATIENCE × the limit
            s = run.Session(out, '/nowhere', {'sleeper': ['sh', '-c', 'exec sleep 60', 'driver'], 'crasher': ['false']}, None, 1, (1. - 600.) / run.PATIENCE, True)
            for k in range(4):
                start = time.time()
                result = s.driver(case, 'sleeper', {'name': 'x'}, 'check', 1., [], f'test-{k}')
                if k < 2:
                    assert time.time() - start > .9 and result['failure'].startswith('the driver gave no sign of life'), result
                else:
                    assert time.time() - start < .5 and result['failure'].startswith('not run: the driver of sleeper'), result
            for k in range(3):
                assert s.driver(case, 'crasher', {'name': 'x'}, 'check', 1., [], f'test-{k}')['failure'].startswith('exit code 1')
            assert s.silent == {'sleeper': 2, 'crasher': 0}, s.silent
    finally:
        run.START_PATIENCE = start_patience


def a_whole_session():
    """run.py from its command line to results.json and the tables, with a build that is not there: the stages that need it fail, and the session goes on."""
    cppqed, driver, argv = run.Session.cppqed, run.Session.driver, sys.argv
    calls = []
    run.Session.cppqed = staticmethod(made_up_cppqed())
    run.Session.driver = staticmethod(made_up_driver(calls))
    try:
        with tempfile.TemporaryDirectory() as out:
            sys.argv = ['run.py', out, '--build', '/nowhere', '--suite', 'smoke', '--systems', 'kerr,jaynes-cummings', '--frameworks', 'cppqed,pyref',
                        '--rounds', '1', '--commit', 'made-up', '--label', 'test']
            log = io.StringIO()
            with contextlib.redirect_stdout(log):
                run.main()
            results = run.read_json(os.path.join(out, 'results.json'))
            # the operators of an executable that is not there cannot be compared: one stage for each size, each recorded
            assert len(results['errors']) == 3 and all(e['stage'].startswith('the models of') and 'traceback' in e for e in results['errors']), results['errors']
            assert 'FAILED: the models of kerr-16' in log.getvalue() and '3 stages FAILED' in log.getvalue()
            # and the rest was done: ladders, timings and trajectories of C++QED, ladders of the reference driver
            kerr = results['units']['kerr']['16']
            for name in ('reference.master', 'cppqed.default.master.ladder', 'cppqed.default.master.timings', 'cppqed.Sch.nojump.ladder',
                         'cppqed.default.trajectories-0.0001', 'pyref.dopri5.master.ladder', 'pyref.dopri5.trajectories-1e-06'):
                assert name in kerr, (name, sorted(kerr))
            assert 'pyref.dopri5.master.timings' not in kerr, 'the reference driver is not timed'
            assert kerr['cppqed.default.trajectories-0.0001']['trajectories'] == run.MOST_TRAJECTORIES, 'as many as there may be where they are cheap'
            sys.argv = ['report.py', os.path.join(out, 'results.json')]
            tables = io.StringIO()
            with contextlib.redirect_stdout(tables):
                report.main()
            assert '3 stages of the session failed in run.py itself' in tables.getvalue() and '### The master equation' in tables.getvalue()
            # started again with the same command, it does nothing again but the stages that failed
            sys.argv = ['run.py', out, '--build', '/nowhere', '--suite', 'smoke', '--systems', 'kerr,jaynes-cummings', '--frameworks', 'cppqed,pyref',
                        '--rounds', '1', '--commit', 'made-up', '--label', 'test']
            before = len(calls)
            with contextlib.redirect_stdout(io.StringIO()):
                run.main()
            assert len(calls) == before, 'no driver is started again'
    finally:
        run.Session.cppqed, run.Session.driver, sys.argv = cppqed, driver, argv


def main():
    failed = 0
    for case in (errors, choice, a_ladder_ends, a_size_that_cannot_be_done, trajectories_that_cannot_be_done, trajectories_that_do_not_end,
                 failures, a_silent_driver, a_whole_session):
        try:
            case()
            print(f'as expected: {case.__doc__.splitlines()[0]}')
        except Exception as e:
            failed += 1
            import traceback
            print(f'NOT AS EXPECTED: {case.__name__}: {type(e).__name__}: {e}\n{traceback.format_exc()}')
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
