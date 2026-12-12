"""Independent support errors on the simultaneous shape, in world units."""

import json
import lzma
import runpy
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "homotopy.py"))
dot, cross, need, R = [reader[k] for k in ("dot", "cross", "need", "GRID")]
SCALE = 10**15


def main():
    target, triples = json.loads(
        lzma.decompress((HERE.parent / "data/shell.xz").read_bytes())
    )
    heights = map(int, (HERE / "joint.txt").read_text().splitlines())
    rows = [r[:3] + [h, h] for r, h in zip(target, heights, strict=True)]
    points, _, opp = reader["hull"](rows, triples)

    def norm(x):
        return isqrt(dot(x, x) * R**2)

    lengths = [norm(row) for row in rows]
    need(
        all(100 * r[3] * R > 89 * (s + 1) for r, s in zip(rows, lengths, strict=True)),
        "inner ball",
    )
    # Nominal inner and outer balls plus the shell centroid bound in
    # homotopy.py are the numerical inputs to the finite-wall corollary.
    cols = []
    for (det, pair), (i, j, k) in zip(points, triples, strict=True):
        p = pair[0]
        need(64 * dot(p, p) < 81 * det**2, "outer ball")
        a, b, c = rows[i], rows[j], rows[k]
        cof = [(i, cross(b, c)), (j, cross(c, a)), (k, cross(a, b))]
        # Absolute values remove the possible reversal of all three columns.
        bound = sum((norm(x) + 1) * (lengths[f] + 1) for f, x in cof)
        need(bound < 12000 * R**2 * det, "vertex sensitivity")
        cols.append(cof)

    bounds = []
    for (i, j), (v, _) in opp.items():
        _, m = opp[j, i]
        det, pair = points[v]
        slack = det * rows[m][3] - dot(rows[m], pair[0])
        weights = [(m, det)] + [(f, abs(dot(rows[m], x))) for f, x in cols[v]]
        lo = sum(q * lengths[f] for f, q in weights)
        hi = lo + sum(q for _, q in weights)
        num = SCALE * R * slack
        bounds.append(((num - 1) // hi, num // lo + 1, v, m))

    low = min(x[0] for x in bounds)
    _, high, v, m = min(bounds, key=lambda x: x[1])
    need(high == low + 1 and low >= 10000000, "fan radius")
    need((12000 + 18) * high < 320 * SCALE // 10**6, "remaining margin")
    print("nominal inner radius > 89/100, outer radius < 9/8")
    print("fan loss in", (low, high), "times 10^-15, vertex", v, "plane", m)
    print(
        "through the lower bound: unchanged incidence, both laws and all mixtures, residual centre radius 1/1000"
    )


if __name__ == "__main__":
    main()
