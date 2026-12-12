"""Integer incremental hull and shell equilibrium audit from coordinates alone."""

import sys
from collections import defaultdict
from itertools import permutations
from math import isqrt
from pathlib import Path


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def diff(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    x, y, z = a
    i, j, k = b
    return y * k - z * j, z * i - x * k, x * j - y * i


def cycle(i, j, k):
    return (i, j), (j, k), (k, i)


def hull(p):
    """Add each point against the previous outward-oriented hull."""

    def normal(i, j, k):
        return cross(diff(p[j], p[i]), diff(p[k], p[i]))

    faces = {}
    for i, j, k, l in permutations(range(4)):
        if i == min(i, j, k) and dot(normal(i, j, k), diff(p[l], p[i])) < 0:
            faces[i, j, k] = normal(i, j, k)
    require(len(faces) == 4, "starting simplex")
    for h in range(4, len(p)):
        rim = set()
        for f, n in list(faces.items()):
            side = dot(n, diff(p[h], p[f[0]]))
            require(side != 0, "coplanar insertion")
            if side > 0:
                del faces[f]
                for i, j in cycle(*f):
                    if (j, i) in rim:
                        rim.remove((j, i))
                    else:
                        rim.add((i, j))
        require(rim, "non-extreme point")
        for i, j in rim:
            faces[i, j, h] = normal(i, j, h)
    v = len(p)
    require(len(faces) == 2 * v - 4, "triangle count")
    edges = defaultdict(dict)
    for f, n in faces.items():
        t = dot(n, p[f[0]])
        require(all(dot(n, x) < t for i, x in enumerate(p) if i not in f), "support")
        for i, j in cycle(*f):
            edges[min(i, j), max(i, j)][i] = n
    require(
        len(edges) == 3 * v - 6
        and all(set(names) == set(e) for e, names in edges.items()),
        "incidences",
    )
    return faces, edges


def separation(p, faces):
    # For every triangle enclose its doubled area on a grid of step
    # 2^-120. M/R encloses the mass centroid before division.
    lower = [0] * 4
    upper = [0] * 4
    for f, n in faces.items():
        w = isqrt(dot(n, n) << 240)
        for k, x in enumerate([sum(p[i][k] for i in f) for k in range(3)] + [3]):
            lower[k] += w * x + min(x, 0)
            upper[k] += w * x + max(x, 0)
    require(lower[3] > 0, "area")

    def sign(v, a):
        """Return the sign of v dot (a-g), rejecting all ties."""
        lo = hi = 0
        for x, l, u in zip((*(-t for t in v), dot(v, a)), lower, upper, strict=True):
            lo += x * (l if x >= 0 else u)
            hi += x * (u if x >= 0 else l)
        require(lo > 0 or hi < 0, "unresolved sign")
        return 1 if lo > 0 else -1

    return sign


def coefficient(a, b):
    """First Gram-inverse row on (a,b), scaled by the positive determinant."""
    s, t = dot(b, b), dot(a, b)
    return tuple(s * x - t * y for x, y in zip(a, b, strict=True))


def verify(points, expected=(658, 331, 987, 1, 0, 1)):
    require(
        len(points) >= 4
        and all(len(x) == 3 and all(type(q) is int for q in x) for x in points),
        "integer rows",
    )
    p = list(map(tuple, points))
    require(len(p) == len(set(p)), "repetition")
    faces, edges = hull(p)
    sign = separation(p, faces)
    stable = []
    for f in faces:
        bary = []
        for i, j in cycle(*f):
            k = next(z for z in f if z not in (i, j))
            # The projected point has positive coordinate at j if
            # the first coefficient of g-p_i on these edges is positive.
            a = coefficient(diff(p[j], p[i]), diff(p[k], p[i]))
            bary.append(sign(a, p[i]) < 0)
        if all(bary):
            stable.append(sorted(f))
    unstable = []
    for i, x in enumerate(p):
        if all(sign(diff(x, y), x) > 0 for j, y in enumerate(p) if j != i):
            unstable.append(i)
    saddles = []
    for (i, j), normals in edges.items():
        n, m = normals.values()
        # Require both endpoint constraints and both coefficients on
        # incident normals. Those normals annihilate the edge direction.
        tests = (
            sign(diff(p[i], p[j]), p[i]),
            sign(diff(p[j], p[i]), p[j]),
            sign(coefficient(n, m), p[i]),
            sign(coefficient(m, n), p[i]),
        )
        if min(tests) > 0:
            saddles.append((i, j))
    result = (len(faces), len(p), len(edges), len(stable), len(saddles), len(unstable))
    require(result == expected, ("counts", result, stable, saddles, unstable))
    require(len(stable) + len(unstable) == len(saddles) + 2, "Morse count")
    print("independent F V E S H U", *result, "stable", stable, "unstable", unstable)
    return result


if __name__ == "__main__":
    path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else Path(__file__).resolve().parents[1] / "data/mono331.xyz"
    )
    verify([tuple(map(int, row.split())) for row in path.read_text().splitlines()])
