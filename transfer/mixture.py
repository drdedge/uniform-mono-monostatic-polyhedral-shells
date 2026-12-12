"""Second proof for the fixed polyhedron supporting both mass laws.

Use the older bounding-box support audit, direct tetrahedron determinants
and planar slack tests. No polynomial paths or normal-fan covering argument.
"""

import runpy
from collections import defaultdict
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
second = runpy.run_path(str(HERE / "second.py"))
dot, delta, require = (second[k] for k in ("dot", "delta", "require"))


def audit(path, radius):
    planes, triples = second["read"]()
    offsets = map(int, path.read_text().splitlines())
    planes = [n[:3] + [d] for n, d in zip(planes, offsets, strict=True)]
    points, edges, polygons = second["parse"](planes, triples)
    boxes = [
        second["volume"](points, polygons),
        second["mass"](points, planes, polygons),
    ]
    for low, high in boxes:
        print(
            "centre box in 1e-12 units",
            [
                (
                    min(x * 10**12 // y for x in pair for y in (low[3], high[3])),
                    max(x * 10**12 // y for x in pair for y in (low[3], high[3])) + 1,
                )
                for pair in zip(low[:3], high[:3])
            ],
        )

    def test(vec, const):
        """One strict sign over the whole segment plus a Euclidean ball."""
        size = isqrt(dot(vec, vec)) + 1
        signs = set()
        for lo, hi in boxes:
            bounds = [sorted((x * a, x * b)) for x, a, b in zip((*vec, const), lo, hi)]
            l, h = map(sum, zip(*bounds))
            error = radius * size * hi[3]
            signs.add(1 if 10**6 * l > error else -1 if -(10**6) * h > error else 0)
        return signs.pop() if len(signs) == 1 else 0

    for a, b, c, d in planes:
        require(test((-a, -b, -c), d) == 1, "interiority")

    def face(f, g):
        # Slack in plane g at the orthogonal projection onto plane f.
        p, q = planes[f], planes[g]
        a, b = dot(p, p), dot(p, q)
        return test([b * p[k] - a * q[k] for k in range(3)], a * q[3] - b * p[3])

    def vertex(i, j):
        p = points[i]
        u = delta(p, points[j])
        return test([-x * p[3] for x in u], dot(p, u))

    votes = defaultdict(list)
    for (f, g), (i, j) in edges.items():
        flags = face(f, g), face(g, f), vertex(i, j), vertex(j, i)
        for key, sign in zip([("S", f), ("S", g), ("U", i), ("U", j)], flags):
            votes[key].append(sign)
        require(-1 in flags, ("unblocked edge", i, j))
    roots = {("S", 0), ("U", 2651)}
    require(
        len(votes) == len(planes) + len(points) and roots <= votes.keys(), "coverage"
    )
    for key, signs in votes.items():
        require(min(signs) == (1 if key in roots else -1), key)
    print(
        path.name,
        len(points),
        len(edges),
        len(planes),
        sorted(roots),
        "no saddles, segment + ball of radius",
        radius,
        "/ 1000000",
    )


if __name__ == "__main__":
    audit(HERE / "joint.txt", 1320)
