import sys

from polish import Path, json, np, normalize, peak, polish, refine


def modes(points):
    count = len(points)
    dots = points @ points.T
    first, second = np.where(np.triu(dots, 1) > peak(points) - 1e-10)
    tangent = normalize(np.cross(points, np.eye(3)[np.argmin(abs(points), axis=1)]))
    basis = np.stack((tangent, np.cross(points, tangent)), axis=1)
    matrix = np.zeros((len(first), 2 * count))
    rows = np.arange(len(first))
    for left, right in ((first, second), (second, first)):
        for axis in (0, 1):
            matrix[rows, 2 * left + axis] = (basis[left, axis] * points[right]).sum(axis=1)
    left, values, right = np.linalg.svd(matrix, full_matrices=False)
    rank = (values > 1e-10).sum()
    inverse = (left[:, :rank] / values[:rank]) @ right[:rank]
    fields = np.vstack([right[rank-32:rank][::-1], -normalize(inverse)])
    return np.einsum('ijk,lij->lik', basis, fields.reshape(-1, count, 2))


def prepare(points):
    fields = modes(points)
    np.savetxt(f'scratch/modes-{len(points)}', np.vstack([points, fields.reshape(-1, 3)]))


if __name__ == '__main__':
    Path('scratch').mkdir(exist_ok=True)
    if len(sys.argv) == 2:
        prepare(np.array(refine(polish(np.loadtxt(sys.argv[1]))), dtype=float))
    else:
        data = json.loads(Path('submission/tammes.json').read_text())
        for size in (72, 85, 100, 110, 130, 150, 161, 218):
            prepare(np.array(data[str(size)], dtype=float))
