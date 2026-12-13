import json
import os
import sys
from decimal import Decimal, getcontext
from pathlib import Path

for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[variable] = '1'
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

getcontext().prec = 52


def normalize(points):
    return points / np.linalg.norm(points, axis=1, keepdims=True)


def peak(points):
    return np.triu(points @ points.T, 1).max()


def polish(points):
    points = normalize(points)
    count = len(points)
    radius = 0.002
    best = peak(points)
    for iteration in range(90):
        dots = points @ points.T
        first, second = np.where(np.triu(dots, 1) > best - 5 * radius)
        axes = np.eye(3)[np.argmin(abs(points), axis=1)]
        tangent = normalize(np.cross(points, axes))
        basis = np.stack((tangent, np.cross(points, tangent)), axis=1)
        columns = np.column_stack((2 * first, 2 * first + 1, 2 * second,
                                   2 * second + 1, np.full(len(first), 2 * count)))
        values = np.column_stack((np.einsum('ijk,ik->ij', basis[first], points[second]),
                                  np.einsum('ijk,ik->ij', basis[second], points[first]),
                                  -np.ones(len(first))))
        matrix = csr_matrix((values.ravel(), columns.ravel(), np.arange(len(first)+1)*5),
                            shape=(len(first), 2 * count + 1))
        result = linprog(np.r_[np.zeros(2*count), 1.], matrix,
                         (best - dots[first, second])/radius,
                         bounds=[(-1, 1)]*(2*count) + [(None, None)], method='highs')
        if not result.success:
            break
        motion = np.einsum('ij,ijk->ik', result.x[:-1].reshape(count, 2), basis)
        trial = normalize(points + radius * motion)
        value = peak(trial)
        if value < best:
            points, best = trial, value
        else:
            radius *= 0.25
        if radius < 1e-12 or abs(result.fun)*radius < 2e-16:
            break
    return points


def refine(points):
    count = len(points)
    dots = points @ points.T
    first, second = np.where(np.triu(dots, 1) > peak(points) - 1e-10)
    precise = np.array([[Decimal.from_float(coord) for coord in row] for row in points])
    for iteration in range(4):
        lengths = np.sqrt((precise * precise).sum(axis=1))
        precise /= lengths[:, None]
        if iteration == 3:
            break
        points = precise.astype(float)
        tangent = normalize(np.cross(points, np.eye(3)[np.argmin(abs(points), axis=1)]))
        basis = np.stack((tangent, np.cross(points, tangent)), axis=1)
        matrix = np.zeros((len(first), 2*count+1))
        rows = np.arange(len(first))
        for left, right in ((first, second), (second, first)):
            for axis in (0, 1):
                matrix[rows, 2*left+axis] = (basis[left, axis] * points[right]).sum(axis=1)
        matrix[:, -1] = -1
        contacts = (precise[first] * precise[second]).sum(axis=1)
        residual = (contacts[0] - contacts).astype(float)
        step = np.linalg.lstsq(matrix, residual, rcond=1e-11)[0]
        motion = np.einsum('ij,ijk->ik', step[:-1].reshape(count, 2), basis)
        precise += np.array([[Decimal.from_float(coord) for coord in row] for row in motion])
    return [[format(coord, '.25f') for coord in row] for row in precise]


if __name__ == '__main__':
    destination = Path('submission/tammes.json')
    data = {}
    directory = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('checkpoints')
    for source in sorted(directory.glob('[0-9]*'), key=lambda entry: int(entry.name)):
        initial = np.loadtxt(source)
        final = polish(initial)
        key = source.name
        print(key, peak(initial), peak(final), flush=True)
        data[key] = refine(final)
    destination.write_text(json.dumps(data, separators=(',', ':')) + '\n')
