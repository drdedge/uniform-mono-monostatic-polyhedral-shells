"""Independent polygonal check from coordinates alone, with fixed-shape radius."""

import runpy
import sys
from collections import Counter
from itertools import pairwise
from pathlib import Path

b = runpy.run_path(str(Path(__file__).with_name("bounds.py")))
sub, cross, dot, require = (b[x] for x in ("sub", "cross", "dot", "require"))


def facet(p, i, j):
    # Find the support on one side of a proposed edge. A failed pivot
    # is harmless since every accepted polygon is fully checked below.
    a = p[i]
    e = sub(p[j], a)
    normal = None
    for h, x in enumerate(p):
        if h not in (i, j) and (normal is None or dot(normal, sub(x, a)) > 0):
            normal = cross(e, sub(x, a))
    require(normal != (0, 0, 0), "collinear triple")
    side = [dot(normal, sub(x, a)) for x in p]
    if max(side) > 0:
        return None
    require(min(side) < 0, "dimension")
    on = [k for k, d in enumerate(side) if d == 0]
    # Find the unique directed boundary successor at each point.
    nxt = {}
    for u in on:
        for v in on:
            if u == v:
                continue
            m = cross(normal, sub(p[v], p[u]))
            if all(dot(m, sub(p[w], p[u])) > 0 for w in on if w != u and w != v):
                require(u not in nxt, "two successors")
                nxt[u] = v
    if nxt.get(i) != j:
        return None
    f = [i]
    while len(f) < len(on):
        require(f[-1] in nxt and nxt[f[-1]] not in f, "invalid polygon")
        f.append(nxt[f[-1]])
    require(nxt.get(f[-1]) == i, "open polygon")
    return tuple(f), normal


class PolygonShell(b["Shell"]):
    @staticmethod
    def boundary(p):
        i = p.index(min(p))
        seed = next(
            (q for j in range(len(p)) if i != j and (q := facet(p, i, j))), None
        )
        require(seed is not None, "no starting edge")
        faces, seen, todo = {}, set(), [seed]
        while todo:
            f, n = todo.pop()
            faces[f] = n
            for i, j in zip(f, f[1:] + f[:1]):
                require((i, j) not in seen, "duplicate side")
                seen.add((i, j))
            # A pending facet might already be reached via a different edge.
            # Keep just a single copy, keyed by its unordered vertex set.
            for i, j in zip(f, f[1:] + f[:1]):
                if (j, i) in seen:
                    continue
                other = facet(p, j, i)
                require(other is not None, "missing neighbour")
                if not any(set(other[0]) == set(g) for g, _ in todo):
                    todo.append(other)
        require({i for i, j in seen} == set(range(len(p))), "non-extreme input")
        require(all((j, i) in seen for i, j in seen), "open boundary")
        edges = sorted((i, j) for i, j in seen if i < j)
        require(len(p) - len(edges) + len(faces) == 2, "Euler")
        return faces, edges

    def triangles(self):
        for f in self.faces:
            i = f[0]
            for j, k in pairwise(f[1:]):
                yield (
                    (i, j, k),
                    cross(sub(self.p[j], self.p[i]), sub(self.p[k], self.p[i])),
                )


def audit(path, apex=None):
    s = PolygonShell(b["read"](path))
    counts = len(s.p), len(s.edges), len(s.faces)
    print(Path(path).name, counts, sorted(Counter(map(len, s.faces)).items()))
    features = s.signature()
    require(b["mono"](features), "wrong signature")
    if apex is not None:
        require(features == [("S", 13, 81, apex), ("U", apex)], "polygon labels")
    result = s.fixed()
    print(features, "fixed, units of 10^-15 D", result)
    return counts, result[:2]


if __name__ == "__main__":
    for path in sys.argv[1:]:
        audit(path)
    if len(sys.argv) == 1:
        for faces, vertices, numerator in [
            (375, 260, 818920045),
            (376, 259, 824152415),
        ]:
            path = Path(__file__).resolve().parents[1] / "data" / f"poly{faces}.xyz"
            require(
                audit(path, vertices - 1)
                == ((vertices, 633, faces), (numerator, numerator + 1)),
                "unexpected polygon data",
            )
