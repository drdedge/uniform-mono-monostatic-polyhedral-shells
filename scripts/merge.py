"""Select near-coplanar adjacent triangles and recover exact integer supports.

This is an optional numerical experiment. The resulting candidates must pass
the exact reader in polygon.py and a second reconstruction in polygons.py.
"""

from argparse import ArgumentParser
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path

import numpy as np

from polygon import audit, cross, dot
from sq import graph, metrics, read, solver


def families(x, eps=2e-6):
    i, j, _, _, face, neighbor = G = graph(x)
    _, _, b, c, p = metrics(x, G)
    rev = np.argsort(i * len(x) + j)[
        np.searchsorted(np.sort(i * len(x) + j), j * len(x) + i)
    ]
    h = np.minimum(c, c[rev])
    groups = {t: {t} for t in range(len(p))}
    trig = i.reshape(-1, 3)

    @lru_cache(None)
    def cached(group):
        return set(trig[list(group)].ravel())

    def sites(group):
        return cached(tuple(sorted(group)))

    cut = []
    for t in np.argsort(h):
        if h[t] > eps:
            break
        t = t if i[t] < j[t] else rev[t]
        if min(abs(b[t]), abs(b[rev[t]])) < 1e-5:
            continue
        A, B = groups[face[t]], groups[neighbor[t]]
        if A == B:
            continue
        C = A | B
        if len(sites(C)) != len(C) + 2:
            continue
        others = [u for u, v in groups.items() if u == min(v) and u not in C]
        if any(len(sites(C) & sites(groups[u])) > 2 for u in others):
            continue
        # Degree <=3 in the incidence hypergraph of nonsimplicial faces.
        supports = np.zeros(len(x), dtype=int)
        for u in others:
            if len(groups[u]) > 1:
                supports[list(sites(groups[u]))] += 1
        if max(supports[list(sites(C))]) >= 3:
            continue
        # two distinct planes must intersect along a common edge or common vertex
        if any(
            len(sites(C) & sites(groups[u])) == 2
            and not np.any(np.isin(face, list(C)) & np.isin(neighbor, list(groups[u])))
            for u in others
        ):
            continue
        for f in C:
            groups[f] = C
        cut.append(int(t))
    return cut


def bezout(a, b):
    if not b:
        return (1 if a > 0 else -1), 0
    i, j = bezout(b, a % b)
    return j, i - j * (a // b)


def near(x, k):
    return ((x + k // 2) // k) * k


def recover(x, groups):
    planes = []
    members = [[] for _ in x]
    for group in groups:
        data = x[list(group)]
        n = np.linalg.svd(data - data.mean(axis=0))[2][-1]
        a = tuple(map(int, np.rint(n * 1e13)))
        for u in group:
            members[u].append(len(planes))
        planes.append((a, None))
    for t, p in enumerate(members):
        if len(p) == 1:
            a = planes[p[0]][0]
            e = min(range(3), key=lambda j: abs(a[j]))
            p.append(len(planes))
            planes.append((tuple(int(j == e) for j in range(3)), None))
    # For two planes take the gcd of the cross product components.
    # For three, arrange integral Cramer solutions.
    alignment = [1] * len(planes)
    for p in members:
        if len(p) == 3:
            a, b, c = [planes[u][0] for u in p]
            k = abs(dot(c, cross(a, b)))
            for u in p:
                alignment[u] = lcm(k, alignment[u])
        if len(p) == 2:
            a, b = p
            k = gcd(*cross(planes[a][0], planes[b][0]))
            for u in p:
                alignment[u] = lcm(k, alignment[u])
    digits = len(str(max(alignment)))
    print("digits", digits)
    scale = 10 ** max(42, digits + 10)

    def scaled(v):
        i, j = float(v).as_integer_ratio()
        return i * scale // j

    target = [tuple(map(scaled, p)) for p in x]
    for t, group in enumerate(groups):
        a, d = planes[t]
        planes[t] = (a, sum(dot(a, target[u]) for u in group) // len(group))
    for t, p in enumerate(members):
        if p and p[-1] >= len(groups):
            a, d = planes[p[-1]]
            planes[p[-1]] = (a, dot(a, target[t]))
    planes = [(a, near(d, k)) for (a, d), k in zip(planes, alignment)]
    out = []
    for q, p in zip(target, members):
        if not p:
            out.append(q)
            continue
        if len(p) == 3:
            (a, d), (b, f), (c, h) = [planes[u] for u in p]
            k = dot(c, cross(a, b))
            z = tuple(
                (d * t + f * u + h * v) // k
                for t, u, v in zip(cross(b, c), cross(c, a), cross(a, b))
            )
            if not all(dot(planes[i][0], z) == planes[i][1] for i in p):
                raise ArithmeticError("plane membership")
            out.append(z)
            continue
        (a, d), (b, f) = [planes[u] for u in p]
        # Choose a lattice point on the line, then slide along its direction.
        h = cross(a, b)
        k = gcd(*h)
        i, j = bezout(*h[:2])
        r, s = bezout(gcd(*h[:2]), h[2])
        w = (r * i, r * j, s)
        if not (dot(h, w) == k):
            raise ArithmeticError("lattice recovery")
        y = cross(tuple((d * v - f * u) // k for u, v in zip(a, b)), w)
        delta = dot(q, h) - dot(y, h)
        t = (delta + dot(h, h) // 2) // dot(h, h)
        z = tuple(u + t * v for u, v in zip(y, h))
        if not (dot(a, z) == d and dot(b, z) == f):
            raise ArithmeticError("lattice recovery")
        out.append(z)
    print(
        "recovery shift",
        np.max(np.abs(np.array([[v / scale for v in p] for p in out]) - x)),
    )
    return out


def make(x):
    """Try batches of diagonals. Bisect failed batches down to singletons."""
    i, _, _, _, face, neighbor = graph(x)
    triangles = i.reshape(-1, 3)
    candidates = families(x, 0.002)
    picked = []

    def fit(cuts):
        return solver(x, 9, goal=2e-6, reg=3.0, cut=cuts, convex=5e-7, verbose=False)

    def add(batch):
        if not batch:
            return
        y = fit(picked + batch)
        if np.max(abs(y - x)) > 0:
            picked.extend(batch)
        elif len(batch) > 1:
            add(batch[: len(batch) // 2])
            add(batch[len(batch) // 2 :])

    add(candidates[:115])
    for t in range(115, len(candidates), 15):
        add(candidates[t : t + 15])
    groups = {j: {j} for j in range(len(triangles))}
    for edge in picked:
        merged = groups[face[edge]] | groups[neighbor[edge]]
        for q in merged:
            groups[q] = merged
    sites = [
        set(triangles[list(v)].ravel())
        for j, v in groups.items()
        if min(v) == j and len(v) > 1
    ]
    vertices = recover(fit(picked), sites)
    hints = triangles.tolist()
    audit(vertices, hints)
    return vertices, hints


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("seed", choices=["small259.xyz", "small260.xyz"])
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir()
    vertices, hints = make(
        read(Path(__file__).resolve().parents[1] / "data" / args.seed)
    )
    for extension, rows in [("xyz", vertices), ("tri", hints)]:
        with (args.directory / f"candidate.{extension}").open("x") as output:
            for row in rows:
                print(*row, file=output)
