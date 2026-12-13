import json
from collections import Counter
from itertools import combinations
from math import isqrt
from pathlib import Path


def dot(left, right):
    return sum(first * second for first, second in zip(left, right))


def certify(points):
    vectors = [[int(value.replace('.', '')) for value in row] for row in points]
    if not all(len(value.split('.')[1]) == 25 for row in points for value in row):
        raise ValueError("Expected 25 fractional digits for every coordinate")
    norms = [dot(vec, vec) for vec in vectors]
    if min(norms) <= 0:
        raise ValueError("Found zero-norm point vector")
    scale = 10**32
    near = 10**10
    peak = 0
    pairs = []
    for first, second in combinations(range(len(points)), 2):
        product = dot(vectors[first], vectors[second])
        if product <= 0:
            continue
        square = product**2
        norm = norms[first] * norms[second]
        if square * scale**2 < (max(0, peak-near-1))**2 * norm:
            continue
        lower = isqrt(square * scale**2 // norm)
        peak = max(peak, lower)
        pairs.append((lower, first, second, square, norm))
    graph, exact = [], []
    degree = [0] * len(points)
    for lower, first, second, square, norm in pairs:
        if peak - lower > near:
            continue
        if peak - lower >= near:
            raise ValueError("Ambiguous pair on the contact threshold boundary")
        graph.append((first, second))
        degree[first] += 1
        degree[second] += 1
        if lower == peak:
            if not exact or square * denominator > numerator * norm:
                exact = []
                numerator, denominator = square, norm
            if square * denominator == numerator * norm:
                exact.append((first, second))
    if peak <= near:
        raise ValueError("Unexpectedly small maximum cosine")
    return dict(upper=f'0.{peak+1:032d}', maximizers=exact,
                degrees=dict(sorted(Counter(degree).items())), edges=graph)


if __name__ == '__main__':
    data = json.loads(Path('submission/tammes.json').read_text())
    certificates = {}
    for key, points in data.items():
        if len(points) != int(key):
            raise ValueError(f"Expected {key} points, found {len(points)}")
        result = certify(points)
        certificates[key] = result
        print(key, result['upper'], result['maximizers'], len(result['edges']), result['degrees'])
    Path('contacts.json').write_text(json.dumps(certificates, separators=(',', ':')) + '\n')
