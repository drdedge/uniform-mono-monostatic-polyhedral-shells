"""Exact polygonal shell audit using only integer arithmetic.

Usage: python3 -IBS polygon.py shape.xyz shape.tri
"""

import sys
from collections import Counter
from itertools import pairwise
from math import isqrt
from pathlib import Path


def check(test, msg):
    if not test:
        raise ValueError(msg)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def rows(path):
    triples = [
        tuple(map(int, row.split())) for row in Path(path).read_text().splitlines()
    ]
    check(
        all(len(v) == 3 for v in triples) and len(set(triples)) == len(triples),
        "triples",
    )
    return triples


def hull(p, hints):
    # The hints select supporting planes only. Group by exact equality sets.
    facets = {}
    ids = set(range(len(p)))
    for i, j, k in hints:
        check({i, j, k} <= ids, "indices")
        n = cross(sub(p[j], p[i]), sub(p[k], p[i]))
        h = dot(n, p[i])
        sides = [dot(n, y) - h for y in p]
        check(min(sides) < 0 == max(sides), "strict half-space or orientation")
        f = tuple(t for t, v in enumerate(sides) if not v)
        facets[f] = n
    oriented = {}
    faces = {}
    for f, n in facets.items():
        # Each directed boundary edge has all other sites strictly to its left.
        succ = {}
        for i in f:
            for j in f:
                if j == i:
                    continue
                u = cross(n, sub(p[j], p[i]))
                if all(dot(u, sub(p[t], p[i])) > 0 for t in f if t not in (i, j)):
                    check(i not in succ and (i, j) not in oriented, "ambiguous edge")
                    succ[i] = j
                    oriented[i, j] = n
        check(set(succ) == set(f), "non-extreme point")
        cycle = [f[0]]
        for _ in f[1:]:
            cycle.append(succ[cycle[-1]])
        check(set(cycle) == set(f) and succ[cycle[-1]] == cycle[0], "cycle")
        faces[tuple(cycle)] = n
    check({i for i, j in oriented} == ids, "missing point")
    check(all((j, i) in oriented for i, j in oriented), "missing reverse")
    check(len(p) - len(oriented) // 2 + len(faces) == 2, "Euler")
    return faces, oriented


def signs(p, faces):
    # Fan at the least index of every supporting polygon.
    lo = [0] * 4
    hi = [0] * 4
    for f in faces:
        a = p[f[0]]
        for i, j in pairwise(f[1:]):
            b, c = p[i], p[j]
            n = cross(sub(b, a), sub(c, a))
            w = isqrt(dot(n, n) << 256)
            for h, x in enumerate([sum(row) for row in zip(a, b, c)] + [3]):
                lo[h] += w * x + min(0, x)
                hi[h] += w * x + max(0, x)
    check(lo[-1] > 0, "zero area")

    def positive(v, a):
        # v dot (a-g), with denominator cleared
        row = tuple(-t for t in v) + (dot(v, a),)
        l = sum(t * (u if t >= 0 else z) for t, u, z in zip(row, lo, hi))
        h = sum(t * (z if t >= 0 else u) for t, u, z in zip(row, lo, hi))
        check(l > 0 or h < 0, "indeterminate")
        return l > 0

    return positive


def coefficient(n, m):
    return tuple(dot(m, m) * a - dot(m, n) * b for a, b in zip(n, m))


def audit(p, hints, apex=None):
    faces, edges = hull(p, hints)
    pos = signs(p, faces)
    stable = []
    unstable = []
    saddles = []
    for f, n in faces.items():
        check(pos(n, p[f[0]]), "interior")
        outside = [
            pos(cross(n, sub(p[j], p[i])), p[i]) for i, j in zip(f, f[1:] + f[:1])
        ]
        if not any(outside):
            stable.append(tuple(sorted(f)))
    for i, a in enumerate(p):
        flags = [pos(sub(a, p[j]), a) for u, j in edges if u == i]
        if all(flags):
            unstable.append(i)
    for (i, j), n in edges.items():
        if i < j:
            m = edges[j, i]
            a, b = p[i], p[j]
            if all(
                [
                    pos(sub(a, b), a),
                    pos(sub(b, a), b),
                    pos(coefficient(n, m), a),
                    pos(coefficient(m, n), a),
                ]
            ):
                saddles.append((i, j))
    print(
        "V E F",
        len(p),
        len(edges) // 2,
        len(faces),
        "arities",
        dict(sorted(Counter(map(len, faces)).items())),
    )
    print("S H U", stable, saddles, unstable)
    check((len(stable), len(saddles), len(unstable)) == (1, 0, 1), "signature")
    if apex is not None:
        check(stable == [(13, 81, apex)] and unstable == [apex], "polygon labels")


if __name__ == "__main__":
    audit(rows(sys.argv[1]), rows(sys.argv[2]))
