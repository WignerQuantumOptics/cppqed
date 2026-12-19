#!/usr/bin/env python3
# Copyright András Vukics 2026. Distributed under the Boost Software License, Version 1.0. (See accompanying file LICENSE.txt)
"""An option that the executable doesn't know, or an argument that belongs to no option, must stop the run (#44).

usage: unknownOptions.py EXECUTABLE

A misspelt option in a job array would otherwise run every task with the default of the parameter it was meant for.
"""
import os
import subprocess
import sys
import tempfile


def refused(executable, args, *named):
    with tempfile.TemporaryDirectory() as directory:
        result = subprocess.run([executable, '--T', '0.1', '--o', 'out', *args], capture_output=True, text=True, cwd=directory)
        errors = []
        if result.returncode != 1:
            errors.append(f'exit code {result.returncode}, expected 1')
        errors += [f'{n} is not named in the message' for n in named if n not in result.stderr]
        if result.stdout or os.listdir(directory):
            errors.append('the run produced output')
    print(' '.join(args) + ': ' + ('FAILED: ' + '; '.join(errors) + '\n' + result.stderr if errors else 'refused'))
    return not errors


def main():
    executable = os.path.abspath(sys.argv[1])
    ok = [refused(executable, ['--kapam', '2'], '--kapam'),            # a misspelt --kappam, and its value left over
          refused(executable, ['--kappam', '2', 'stray'], 'stray'),    # an argument that belongs to no option
          refused(executable, ['--cutofm=12'], '--cutofm')]
    with tempfile.TemporaryDirectory() as directory:                   # and the options it knows still run
        known = subprocess.run([executable, '--T', '0.1', '--kappam', '2', '--deltam', '-1'], capture_output=True, text=True, cwd=directory)
    print('known options: ' + ('run' if known.returncode == 0 else f'FAILED\n{known.stderr}'))
    return 0 if all(ok) and known.returncode == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
