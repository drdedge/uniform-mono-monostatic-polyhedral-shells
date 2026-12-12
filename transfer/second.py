"""Independent integer shell reader. Nothing in the incidence file is trusted."""

import json
import lzma
from collections import defaultdict
from itertools import combinations, pairwise
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 144


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def intersection(planes, row):
    # Intersect three independent planes using their adjugate, keeping
    # a positive common denominator. Coefficients are unnormalized.
    a, b, c = (planes[i] for i in row)
    u, v, w = cross(b, c), cross(c, a), cross(a, b)
    d = dot(a, u)
    require(d != 0, "singular triple")
    x = [a[3] * i + b[3] * j + c[3] * k for i, j, k in zip(u, v, w)]
    g = gcd(d, *x) * (1 if d > 0 else -1)
    p = tuple(t // g for t in (*x, d))
    require(all(dot(n, p) == n[3] * p[3] for n in (a, b, c)), "incidence")
    return p


def tree(points):
    # The bounding box contains all its rational points. Its only use
    # is to skip groups that are strictly interior to a given halfspace.
    def build(items):
        lo = tuple(map(min, zip(*(p for p, i in items))))
        hi = tuple(v + 1 for v in map(max, zip(*(p for p, i in items))))
        if len(items) <= 8:
            return lo + hi, tuple(i for p, i in items), None
        axis = max(range(3), key=lambda k: hi[k] - lo[k])
        items.sort(key=lambda t: t[0][axis])
        m = len(items) // 2
        return lo + hi, build(items[:m]), build(items[m:])

    return build(
        [(tuple(x * GRID // v[3] for x in v[:3]), i) for i, v in enumerate(points)]
    )


def support(points, planes, active):
    root = tree(points)
    for n, indices in zip(planes, active, strict=True):
        a, b, c, d = n
        i, j, k = 3 * (a > 0), 1 + 3 * (b > 0), 2 + 3 * (c > 0)
        h = d * GRID
        pending = [root]
        on = set()
        while pending:
            box, left, right = pending.pop()
            if a * box[i] + b * box[j] + c * box[k] < h:
                continue
            if right is not None:
                pending.extend((left, right))
                continue
            for t in left:
                x, y, z, e = points[t]
                margin = d * e - a * x - b * y - c * z
                require(margin >= 0, "vertex beyond plane")
                if margin == 0:
                    on.add(t)
        require(on == indices, "wrong support set")


def parse(A, T):
    require(
        type(A) is list
        and type(T) is list
        and len(A) >= 4
        and len(T) == 2 * len(A) - 4,
        "Euler counts",
    )
    require(
        all(
            type(n) is list
            and len(n) == 4
            and all(type(x) is int for x in n)
            and n[3] > 0
            for n in A
        ),
        "plane",
    )
    active = [set() for _ in A]
    edges = defaultdict(list)
    points = []
    for i, r in enumerate(T):
        require(
            type(r) is list
            and len(r) == 3
            and all(type(x) is int and 0 <= x < len(A) for x in r)
            and len(set(r)) == 3,
            "triple",
        )
        points.append(intersection(A, r))
        for f in r:
            active[f].add(i)
        for e in combinations(sorted(r), 2):
            edges[e].append(i)
    require(len(set(points)) == len(T), "duplicate point")
    require(all(len(inc) >= 3 for inc in active), "unused plane")
    require(all(len(pair) == 2 for pair in edges.values()), "incomplete edge")
    support(points, A, active)
    # The origin is strictly feasible. Each listed vertex is simple,
    # with an entire edge along each of its three plane pairs.
    # Normals at the two ends cut out a bounded segment on that line.
    # The connected 1-skeleton of a pointed polyhedron therefore has no
    # missing vertices or unbounded edges.
    links = [defaultdict(list) for _ in A]
    neighbors = [set() for _ in T]
    for faces, (i, j) in edges.items():
        for f in faces:
            links[f][i].append(j)
            links[f][j].append(i)
        neighbors[i].add(j)
        neighbors[j].add(i)
    stack = [0]
    seen = set()
    while stack:
        i = stack.pop()
        if i not in seen:
            seen.add(i)
            stack.extend(neighbors[i])
    require(len(seen) == len(T) and all(len(x) == 3 for x in neighbors), "vertex graph")
    polygons = []
    for f, (n, graph) in enumerate(zip(A, links)):
        require(
            set(graph) == active[f] and all(len(set(x)) == 2 for x in graph.values()),
            "face graph",
        )
        v = min(graph)
        cycle = [v, graph[v][0]]
        while len(cycle) < len(graph):
            i, j = graph[cycle[-1]]
            cycle.append(j if i == cycle[-2] else i)
        require(set(cycle) == active[f] and v in graph[cycle[-1]], "face walk")
        polygons.append(cycle)
    return points, edges, polygons


def delta(a, b):
    return tuple(a[i] * b[3] - b[i] * a[3] for i in range(3))


def mass(points, A, polygons):
    # Integer enclosures for twice mass times GRID and six times
    # the vector first moment times GRID. Fan triangles have homogeneous
    # coordinates, so no rational sums over the whole boundary are needed.
    lower = [0] * 4
    upper = [0] * 4
    for n, cycle in zip(A, polygons, strict=True):
        a = points[cycle[0]]
        orientation = 0
        for i, j in pairwise(cycle[1:]):
            b, c = points[i], points[j]
            u = cross(delta(b, a), delta(c, a))
            s = dot(u, n)
            require(s and s * orientation >= 0, "inconsistent triangle")
            orientation = s
            d = a[3] * b[3] * c[3]
            lo = isqrt(dot(u, u) * GRID**2) // (d * a[3])
            hi = lo + 1
            lower[3] += 3 * lo
            upper[3] += 3 * hi
            for k in range(3):
                t = a[k] * b[3] * c[3] + b[k] * c[3] * a[3] + c[k] * a[3] * b[3]
                low, high = sorted((t * lo, t * hi))
                lower[k] += low // d
                upper[k] -= (-high) // d
    require(lower[3] > 0, "area")
    return lower, upper


def volume(points, polygons):
    """Enclose (24 times first moment, 24 times volume) in grid units."""
    lo, hi = [0] * 4, [0] * 4
    for cycle in polygons:
        a = points[cycle[0]]
        for i, j in pairwise(cycle[1:]):
            b, c = points[i], points[j]
            weight = abs(dot(a, cross(b, c))) * GRID
            require(weight > 0, "zero cone volume")
            d = a[3] * b[3] * c[3]
            for k in range(3):
                num = weight * sum(x[k] * (d // x[3]) for x in (a, b, c))
                lo[k] += num // (d * d)
                hi[k] -= -num // (d * d)
            lo[3] += 4 * weight // d
            hi[3] -= -4 * weight // d
    require(lo[3] > 0, "volume")
    return lo, hi


def classify(A, points, edges, box):
    lower, upper = box

    def positive(vec, const):
        # Sign of vec dot G + const, without dividing by the total mass.
        lo = hi = 0
        for c, a, b in zip((*vec, const), lower, upper):
            u, v = c * a, c * b
            lo += min(u, v)
            hi += max(u, v)
        require(lo > 0 or hi < 0, "ambiguous sign")
        return lo > 0

    def inward(f, g):
        # Plane g's slack at the projection of G onto f.
        p, q = A[f], A[g]
        a, b = dot(p, p), dot(p, q)
        return positive([b * p[k] - a * q[k] for k in range(3)], a * q[3] - b * p[3])

    def endpoint(i, j):
        # The sign of (p_i-G) dot (p_i-p_j).
        p = points[i]
        u = delta(p, points[j])
        return positive([-x * p[3] for x in u], dot(p, u))

    stable = set(range(len(A)))
    unstable = set(range(len(points)))
    saddles = []
    for (f, g), (i, j) in edges.items():
        signs = inward(f, g), inward(g, f), endpoint(i, j), endpoint(j, i)
        for flags, k, ok in zip(
            (stable, stable, unstable, unstable), (f, g, i, j), signs
        ):
            if not ok:
                flags.discard(k)
        if all(signs):
            saddles.append((i, j))
    require(len(stable) - len(saddles) + len(unstable) == 2, "Euler index")
    return sorted(stable), saddles, sorted(unstable)


def read():
    return json.loads(lzma.decompress((HERE.parent / "data/shell.xz").read_bytes()))


if __name__ == "__main__":
    A, T = read()
    points, edges, polygons = parse(A, T)
    S, H, U = classify(A, points, edges, mass(points, A, polygons))
    print(
        "Second reader V E F",
        len(T),
        3 * len(T) // 2,
        len(A),
        "stable",
        S,
        "saddle",
        H,
        "unstable",
        U,
    )
    require((len(S), len(H), len(U)) == (1, 0, 1), "unexpected equilibria")
