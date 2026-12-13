import os
import subprocess
import sys
from tempfile import TemporaryDirectory

from certify import certify
from polish import Path, json, np, polish, refine


def screen(paths):
    checker = Path(os.environ['CHECKER']).resolve(strict=True)
    retained = json.loads(Path('submission/tammes.json').read_text())
    bounds = {key: certify(points)['upper'] for key, points in retained.items()}
    for path in paths:
        points = np.loadtxt(path)
        key = str(len(points))
        if points.shape != (int(key), 3) or not np.isfinite(points).all():
            raise ValueError(path)
        candidate = refine(polish(points))
        upper = certify(candidate)['upper']
        print(path, upper, flush=True)
        if upper >= bounds[key]:
            continue
        with TemporaryDirectory(dir='scratch') as directory:
            trial = dict(retained, **{key: candidate})
            payload = json.dumps(trial, separators=(',', ':')) + '\n'
            Path(directory, 'tammes.json').write_text(payload)
            output = subprocess.check_output([sys.executable, '-B', checker, directory], text=True)
            result = json.loads(output.splitlines()[-1])
            if not result['valid']:
                raise ValueError(output)
            print(result['milestone'], result['score'], result['instances'][key]['status'], flush=True)
            bounds[key] = upper
            retained = trial
            Path('scratch/candidate.json').write_text(payload)
            Path('scratch/candidate.txt').write_text(output)


if __name__ == '__main__':
    screen(sys.argv[1:])
