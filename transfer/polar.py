"""Counterexample to polarizing about the solid centroid and using uniform area."""

import runpy
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
path = runpy.run_path(str(HERE / "homotopy.py"))
add, mul, need, R = [path[k] for k in ("add", "mul", "need", "GRID")]


def ratio(a, b):
    need(b[0] > 0, "nonpositive divisor")
    vals = [R * x // y for x in a for y in b]
    return min(vals), max(vals) + 1


def diff(x, y):
    return x[0] - y[1], x[1] - y[0]


def sub(a, b):
    return [diff(x, y) for x, y in zip(a, b, strict=True)]


def dot(a, b):
    x, y, z = map(mul, a, b)
    return add(add(x, y), z)


def cross(a, b):
    return [diff(mul(a[i], b[j]), mul(a[j], b[i])) for i, j in ((1, 2), (2, 0), (0, 1))]


def polar(planes, triples):
    rows = [p + [p[3]] for p in planes]
    verts, tri, _ = path["hull"](rows, triples)
    mass, moment = path["moments"](rows, verts, tri)
    # Take t=0. Intervals contain R times the exact volume centroid.
    center = [ratio(x[0], mass[1][0]) for x in moment[1]]
    sites = []
    for a, b, c, d in planes:
        n = [(x, x) for x in (a, b, c)]
        h = diff((R * d, R * d), dot(n, center))
        sites.append([ratio((x * R, x * R), h) for x in (a, b, c)])
    total = (0, 0)
    first = [(0, 0)] * 3
    for i, j, k in triples:
        p, q, r = sites[i], sites[j], sites[k]
        w = cross(sub(q, p), sub(r, p))
        lo, hi = dot(w, w)
        need(lo > 0, "degenerate polar triangle")
        mass = isqrt(lo), isqrt(hi) + 1
        total = add(total, mass)
        for s in range(3):
            first[s] = add(first[s], mul(mass, add(p[s], add(q[s], r[s]))))
    # Area weights are scaled by R², first moments by 3R³.
    g = [ratio(x, (3 * R * total[0], 3 * R * total[1])) for x in first]
    return [
        i
        for i, p in enumerate(sites)
        if all(dot(sub(p, g), sub(p, q))[0] > 0 for j, q in enumerate(sites) if i != j)
    ]


if __name__ == "__main__":
    models = runpy.run_path(str(HERE / "models.py"))
    for name in ("granaria112", "oceanswave188"):
        planes, triples = models["count_large"](name)
        found = polar(planes, triples)
        need(
            len(found) >= {"granaria112": 65, "oceanswave188": 101}[name],
            "missing counterexample",
        )
        print(
            name, "polar shell, at least", len(found), "unstable, including", found[:2]
        )
