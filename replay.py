import os
import shutil
import subprocess
import sys
from pathlib import Path


sizes = [72, 85, 100, 110, 130, 150, 161, 218, 250, 400]
starts = {72: 1854, 85: 1893, 100: 2887, 130: 189, 150: 779, 161: 306, 400: 263}
restarts = {85: [6507, 6750], 161: [3084, 3213, 3303, 3309, 3327, 6231, 8727],
            218: [8206, 9132]}
reduced = {110: 23411, 250: 39108}
chains = {85: [(1, 3896)], 110: [(4, 1603)], 161: [(1, 3613), (2, 10456)],
          218: [(1, 2201), (10, 1653)], 250: [(3, 3877)]}


def replay(size):
    workspace = Path('scratch') / f'run-{size}'
    workspace.mkdir(parents=True, exist_ok=False)
    executable = Path('search').resolve()

    def run(start, offset, iterations=1, suffix=''):
        environment = dict(os.environ, START=str(start), OFFSET=str(offset), FROM=suffix)
        subprocess.run([executable, str(iterations), str(sizes.index(size))],
                       env=environment, cwd=workspace, check=True)

    suffix = ''
    if size in starts:
        run(starts[size], 0)
    for start in restarts.get(size, []):
        run(start, 3000)
    if size in reduced:
        run(reduced[size], 100000)
        suffix = '-100'
    for tag, iterations in chains.get(size, []):
        run(0, -tag, iterations, suffix)
        suffix = f'-{tag}'
    result = workspace / 'scratch' / f'{size}{suffix}'
    if size == 161:
        subprocess.run([sys.executable, '-B', Path('modes.py').resolve(), result.resolve()],
                       cwd=workspace, check=True)
        subprocess.run([Path('modes').resolve(), '1977', '71', '161'], cwd=workspace, check=True)
        result = workspace / 'scratch' / '161.m71'
    destination = Path('scratch/rebuilt') / str(size)
    destination.parent.mkdir(exist_ok=True)
    shutil.copyfile(result, destination)
    identical = destination.read_bytes() == (Path('checkpoints') / str(size)).read_bytes()
    print(size, 'identical' if identical else 'different trajectory', flush=True)


if __name__ == '__main__':
    for size in (list(map(int, sys.argv[1:])) or sizes):
        replay(size)
