"""Exact certificate for an entire interval of changing mass and support."""

import json
import lzma
from collections import defaultdict
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 128


def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]


def cross(x, y):
    a, b, c = x[:3]
    i, j, k = y[:3]
    return b * k - c * j, c * i - a * k, a * j - b * i


def hull(rows, triples):
    """Two polyhedra with the same fan. Coordinates have a common denominator per vertex."""
    need(len(triples) == 2 * len(rows) - 4, "Euler")
    need(
        all(
            len(r) == 5 and min(r[3:]) > 0 and all(type(x) is int for x in r)
            for r in rows
        ),
        "plane data",
    )
    rays = set()
    for row in rows:
        size = gcd(*row[:3])
        need(size > 0, "zero normal")
        rays.add(tuple(x // size for x in row[:3]))
    need(len(rays) == len(rows), "duplicate ray")
    opp = {}
    hits = 0
    points = []
    for v, t in enumerate(triples):
        need(
            len(t) == 3 and all(type(i) is int and 0 <= i < len(rows) for i in t),
            "triple",
        )
        i, j, k = t
        if dot(rows[i], cross(rows[j], rows[k])) < 0:
            j, k = k, j
        a, b, c = rows[i], rows[j], rows[k]
        cols = cross(b, c), cross(c, a), cross(a, b)
        det = dot(a, cols[0])
        need(det > 0, "singular")
        ray = [dot(w, (11, 17, 7019)) for w in cols]
        need(0 not in ray, "nongeneric direction")
        hits += min(ray) > 0
        points.append(
            (
                det,
                [
                    tuple(a[s] * x + b[s] * y + c[s] * z for x, y, z in zip(*cols))
                    for s in (3, 4)
                ],
            )
        )
        for u, w, r in ((i, j, k), (j, k, i), (k, i, j)):
            need((u, w) not in opp, "repeated directed pair")
            opp[u, w] = v, r
    need(hits == 1, "fan multiplicity")
    walks = [{} for _ in rows]
    for (i, j), (v, _) in opp.items():
        need((j, i) in opp, "twin")
        u, k = opp[j, i]
        det, p = points[v]
        need(all(dot(rows[k], p[s]) < rows[k][3 + s] * det for s in (0, 1)), "fan wall")
        # In positive order (i,j,k) the third plane bounds the high end
        # in direction n_i x n_j, hence the boundary on i runs u -> v.
        need(u not in walks[i], "two successors")
        walks[i][u] = v
    triangles = []
    for i, walk in enumerate(walks):
        need(len(walk) >= 3, "facet missing")
        first = v = next(iter(walk))
        for _ in range(len(walk)):
            need(v in walk, "bad cycle")
            u = walk.pop(v)
            if first not in (v, u):
                triangles.append((i, first, v, u))
            v = u
        need(v == first and not walk, "cycle")
    return points, triangles, opp


# Homogeneous coefficient arrays in increasing powers of t, with the
# remaining degree carried by (1-t). No binomial factors are suppressed.
def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def mul(a, b):
    vals = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(vals), max(vals)


def conv(a, b):
    c = [(0, 0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] = add(c[i + j], mul(x, y))
    return c


def moments(rows, points, triangles):
    # (twice area, six times volume) and their first moments, scaled by GRID.
    mass = [[(0, 0)] * (h + 1) for h in (2, 3)]
    mom = [[[(0, 0)] * (h + 2) for _ in range(3)] for h in (2, 3)]
    for i, u, v, w in triangles:
        n = rows[i]
        aa, a = points[u]
        bb, b = points[v]
        cc, c = points[w]
        e = [tuple(aa * y - bb * x for x, y in zip(a[s], b[s])) for s in (0, 1)]
        f = [tuple(aa * z - cc * x for x, z in zip(a[s], c[s])) for s in (0, 1)]
        den = dot(n, n) * aa**2 * bb * cc
        num = [
            dot(n, cross(e[0], f[0])),
            dot(n, cross(e[0], f[1])) + dot(n, cross(e[1], f[0])),
            dot(n, cross(e[1], f[1])),
        ]
        need(num[0] > 0 and num[2] > 0, "orientation")
        length = isqrt(dot(n, n) * GRID**2)
        area = [
            (
                min(x * length, x * (length + 1)) // den,
                max(x * length, x * (length + 1)) // den + 1,
            )
            for x in num
        ]
        volume = [
            ((x * GRID) // den, (x * GRID) // den + 1)
            for x in (
                num[0] * n[3],
                num[1] * n[3] + num[0] * n[4],
                num[2] * n[3] + num[1] * n[4],
                num[2] * n[4],
            )
        ]
        for m, coeffs in enumerate((area, volume)):
            for j, q in enumerate(coeffs):
                mass[m][j] = add(mass[m][j], q)
                for k in range(3):
                    for s in (0, 1):
                        z = a[s][k] * bb * cc + b[s][k] * aa * cc + c[s][k] * aa * bb
                        d = (3 + m) * aa * bb * cc
                        term = (
                            min(z * q[0], z * q[1]) // d,
                            max(z * q[0], z * q[1]) // d + 1,
                        )
                        mom[m][k][j + s] = add(mom[m][k][j + s], term)
    return mass, mom


def controls(mass, mom):
    area, volume = mass
    weight = conv(area, volume)
    g = []
    for k in range(3):
        p = conv(mom[1][k], area) + [(0, 0)]
        q = [(0, 0)] + conv(mom[0][k], volume)
        g.append(list(map(add, p, q)))
    # Degree seven. Elevate weight*x(t) by multiplying by (1-t)+t.
    # Return coefficients of weight*(1-t), weight*t, and weight*center
    # in this common degree.
    zero = (0, 0)
    left = weight + [zero, zero]
    right = [zero, zero] + weight
    mid = [zero] + weight + [zero]
    return [
        (add(a, b), add(b, c), xyz)
        for a, b, c, xyz in zip(left, mid, right, zip(*g), strict=True)
    ]


def check(rows, points, opp, coeffs, millionths):
    """Signed distances need only one common strict witness per rejected feature."""
    need(len(coeffs) == 8 and all(add(a, b)[0] > 0 for a, b, _ in coeffs), "weights")

    def test(v, direction):
        det, p = points[v]
        offset = [dot(direction, x) for x in p]
        low = high = True
        length = isqrt(dot(direction, direction)) + 1
        for a, b, xyz in coeffs:
            t0 = t1 = 0
            for x, (l, r) in zip(direction, xyz):
                t0 += x * (l if x >= 0 else r)
                t1 += x * (r if x >= 0 else l)
            s0 = s1 = 0
            for x, (l, r) in zip(offset, (a, b)):
                s0 += x * (l if x >= 0 else r)
                s1 += x * (r if x >= 0 else l)
            # Euclidean displacement in millionths of one coordinate unit.
            err = det * length * (a[1] + b[1])
            high &= (det * t0 - s1) * 1000000 > millionths * err
            low &= (s0 - det * t1) * 1000000 > millionths * err
            if not (low or high):
                break
        return 1 if high else -1 if low else 0

    incident = defaultdict(list)
    for (i, _), (v, _) in opp.items():
        incident[i].append(v)
    for i, row in enumerate(rows):
        v = incident[i][0]
        need(test(v, tuple(-x for x in row[:3])) == 1, "interior")

    facets = defaultdict(list)
    vertices = defaultdict(list)
    edges = defaultdict(list)
    for (i, j), (v, _) in opp.items():
        u, _ = opp[j, i]
        e = cross(rows[i], rows[j])
        endpoint = test(u, e)
        inward = test(u, cross(rows[i], e))
        vertices[u].append(endpoint)
        facets[i].append(inward)
        edges[min(u, v), max(u, v)].extend((endpoint, inward))

    def roots(data):
        return sorted(k for k, signs in data.items() if -1 not in signs)

    need(
        len(facets) == len(rows)
        and len(vertices) == len(points)
        and len(edges) * 2 == len(opp),
        "coverage",
    )
    need(
        roots(facets) == [0] and roots(vertices) == [2651] and roots(edges) == [],
        "unblocked feature",
    )
    need(min(facets[0] + vertices[2651]) == 1, "roots")
    print("V E F", len(vertices), len(edges), len(facets))
    print(
        f"all t in [0,1], displacement <= {millionths}/1000000, stable [0], saddles [], unstable [2651]"
    )


def main():
    target, triples = json.loads(
        lzma.decompress((HERE.parent / "data/shell.xz").read_bytes())
    )

    for name, radius in (("supports.txt", 10), ("joint.txt", 1320)):
        supports = map(int, (HERE / name).read_text().splitlines())
        rows = [
            r[:3] + [h, r[3] if name == "supports.txt" else h]
            for r, h in zip(target, supports, strict=True)
        ]
        need(len(rows) == 8368, "row count")
        points, triangles, opp = hull(rows, triples)
        n, d = (5, 4) if name == "supports.txt" else (9, 8)
        need(
            all(
                d * d * dot(p, p) < n * n * det * det
                for det, pair in points
                for p in pair
            ),
            "radius",
        )
        mass, mom = moments(rows, points, triangles)
        coeffs = controls(mass, mom)
        print(name, flush=True)
        check(rows, points, opp, coeffs, radius)
        if name == "joint.txt":
            # t=1 uses the highest-degree coefficient in t alone.
            norm_sq = sum(max(x[-1][0] ** 2, x[-1][1] ** 2) for x in mom[0])
            need(
                mass[0][-1][0] > 0 and 10**6 * norm_sq < mass[0][-1][0] ** 2,
                "shell centroid bound",
            )
            print("nominal shell centroid norm < 1/1000")

    # The endpoints alone cannot certify a polynomial. Corrupt a middle
    # coefficient and also challenge the fan and the radius separately.
    altered = list(coeffs)
    a, b, _ = altered[3]
    altered[3] = (a, b, [(5 * (a[1] + b[1]),) * 2] * 3)
    for task, reason in (
        (lambda: hull(rows, [triples[1]] + triples[1:]), "repeated directed pair"),
        (lambda: check(rows, points, opp, altered, 0), "interior"),
        (lambda: check(rows, points, opp, coeffs, 3000000), "interior"),
    ):
        try:
            task()
        except ArithmeticError as error:
            need(str(error) == reason, "wrong rejection")
        else:
            raise ArithmeticError("accepted bad certificate")
    print("rejected duplicate cone, corrupted middle coefficient, excessive radius")


if __name__ == "__main__":
    main()
