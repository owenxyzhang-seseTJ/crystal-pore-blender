from collections import defaultdict

import numpy as np
from scipy.ndimage import label


def periodic_components(mask):
    if np.asarray(mask).ndim != 3:
        raise ValueError("Periodic connectivity needs a three-dimensional mask.")
    local, n = label(mask)
    parent = np.arange(n + 1)
    weight = np.zeros((n + 1, 3), int)
    cycles = defaultdict(list)

    def find(i):
        if parent[i] == i:
            return i, weight[i]
        path = []
        root = i
        while parent[root] != root:
            path.append(root)
            root = int(parent[root])
        accumulated = np.zeros(3, int)
        for node in reversed(path):
            accumulated = weight[node] + accumulated
            parent[node] = root
            weight[node] = accumulated
        return root, weight[i].copy()

    for axis in range(3):
        first = np.take(local, 0, axis)
        last = np.take(local, -1, axis)
        good = (first > 0) & (last > 0)
        # Integer encoding preserves the lexicographic union order, including repeated seams.
        keys = last[good].astype(np.int64) * (n + 1) + first[good]
        pairs = (divmod(int(key), n + 1) for key in np.unique(keys))
        shift = np.eye(3, dtype=int)[axis]
        for a, b in pairs:
            ra, wa = find(int(a))
            rb, wb = find(int(b))
            if ra == rb:
                cycle = wb - wa - shift
                if cycle.any():
                    cycles[ra].append(cycle.tolist())
            else:
                parent[rb] = ra
                weight[rb] = shift + wa - wb
                cycles[ra].extend(cycles[rb])
    groups = defaultdict(list)
    for i in range(1, n + 1):
        groups[find(i)[0]].append(i)
    sizes = np.bincount(local.ravel(), minlength=n + 1)
    components = []
    percolating = np.zeros(n + 1, dtype=bool)
    for root, ids in sorted(groups.items()):
        winding = sorted(set(map(tuple, cycles.get(root, ()))))
        axes = []
        if winding:
            vectors = np.asarray(winding)
            for axis in range(3):
                target = np.eye(3)[axis]
                solution = np.linalg.lstsq(vectors.T, target, rcond=None)[0]
                if np.linalg.norm(vectors.T @ solution - target) < 1e-7:
                    axes.append(axis)
            percolating[ids] = True
        components.append(
            {
                "root": int(root),
                "local_labels": ids,
                "voxels": int(sum(sizes[i] for i in ids)),
                "winding_vectors": [list(v) for v in winding],
                "independent_pure_lattice_axes": axes,
                "percolates": bool(winding),
                "dimension": int(np.linalg.matrix_rank(winding)) if winding else 0,
            }
        )
    return local, percolating[local], components
