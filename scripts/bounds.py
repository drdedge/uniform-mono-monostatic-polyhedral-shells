"""Rigorous bounds for fixed-shape shifts and simultaneous vertex errors.

The only shared geometry code is the earlier incremental integer hull and
vector arithmetic. See TOLERANCE.md for the polynomial error estimates.
"""

import runpy
import sys
from collections import defaultdict
from itertools import combinations
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
geo = runpy.run_path(str(HERE / "independent.py"))
sub, dot, cross, hull, require = (
    geo[k] for k in ("diff", "dot", "cross", "hull", "require")
)
GRID = 10**15
SCALE = 10**20


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(a, k):
    return tuple(x * k for x in a)


def up(a, b):
    return -(-a // b)


def length(a):
    return isqrt(sum(x * x for x in a)) + 1


def read(path):
    pts = [tuple(map(int, row.split())) for row in Path(path).read_text().splitlines()]
    require(len(set(pts)) == len(pts) >= 4 and all(len(v) == 3 for v in pts), "rows")
    return [scale(v, SCALE) for v in pts]


class Shell:
    def __init__(self, p):
        self.p = p
        self.faces, self.edges = self.boundary(p)
        self.D2 = max(dot(d, d) for x, y in combinations(p, 2) for d in [sub(x, y)])
        self.D = isqrt(self.D2) + 1
        self.area = 0
        self.data = []
        moment = (0, 0, 0)
        for f, n in self.triangles():
            a, b, c = (p[i] for i in f)
            s = add(a, add(b, c))
            w = isqrt(dot(n, n))
            require(w > 0, "flat face")
            self.area += w
            moment = add(moment, scale(s, w))
            self.data.append((f, n, s, w))
        self.q = tuple(m // (3 * self.area) for m in moment)
        self.err = 2 + up(len(self.data) * self.D, self.area)

    @staticmethod
    def boundary(p):
        faces, edges = hull(p)
        return faces, edges.keys()

    def triangles(self):
        return self.faces.items()

    def flags(self, shift=(0, 0, 0)):
        """For every feature list the affine strict inequalities it requires."""
        g = add(self.q, shift)
        tests = defaultdict(list)
        for f, n in self.faces.items():
            require(dot(sub(self.p[f[0]], g), n) > length(n) * self.err, "exterior")
            for i, j in zip(f, f[1:] + f[:1]):
                e = sub(self.p[j], self.p[i])
                for feat, v in [(("U", i), e), (("S", *sorted(f)), cross(n, e))]:
                    value = dot(sub(g, self.p[i]), v)
                    require(abs(value) > length(v) * self.err, "tie")
                    row = (value, v)
                    tests[feat].append(row)
                    tests["H", min(i, j), max(i, j)].append(row)
        require(all(len(tests["H", i, j]) == 4 for i, j in self.edges), "edge tests")
        return tests

    def signature(self, shift=(0, 0, 0)):
        return sorted(
            key
            for key, rows in self.flags(shift).items()
            if all(x > 0 for x, v in rows)
        )

    def fixed(self, include_shift=False):
        # To gain an inactive feature, ALL its negative inequalities must flip.
        bounds = []
        for key, rows in self.flags().items():

            def distance(row):
                x, v = row
                d = abs(x) - self.err * length(v)
                return isqrt(((GRID * d) ** 2 - 1) // (self.D2 * dot(v, v)))

            negative = [row for row in rows if row[0] < 0]
            limiting = (
                max(negative, key=distance) if negative else min(rows, key=distance)
            )
            bounds.append((distance(limiting), key, limiting))
        lower, key, (value, v) = min(bounds)
        for f, n in self.faces.items():
            gap = dot(n, sub(self.p[f[0]], self.q)) - self.err * length(n)
            require(gap * GRID > lower * self.D * length(n), "interiority")
        # Step just beyond the corresponding affine wall and reclassify.
        sign = 1 if value < 0 else -1
        for extra in (1, 2, 10, 100, 1000):
            upper = lower + extra
            shift = tuple(
                sign
                * x
                * (1000000 * upper - 1)
                * self.D
                // (1000000 * GRID * length(v))
                for x in v
            )
            require(dot(shift, shift) * GRID**2 < upper**2 * self.D2, "shift")
            after = self.signature(shift)
            if not mono(after):
                result = (lower, upper, key, after)
                return (*result, shift) if include_shift else result
        return lower, None, key, None

    def centroid_error(self, r):
        require(all(len(f) == 3 for f in self.faces), "simplicial only")
        # Integral approximation to the unnormalised centroid Jacobian at q.
        total_error = remainder = 0
        jac = [[0] * 9 for _ in self.p]
        for f, n, s, w in self.data:
            t = sub(s, scale(self.q, 3))
            perimeter = rounding = 0
            for k, i in enumerate(f):
                side = sub(self.p[f[k - 2]], self.p[f[k - 1]])
                perimeter += length(side)
                grad = tuple(x // w for x in cross(side, n))
                rounding += 2 + up(length(side), w)
                for h in range(9):
                    j, l = divmod(h, 3)
                    jac[i][h] += t[j] * grad[l] + (w if j == l else 0)
            dw = perimeter * r + 4 * r**2
            total_error += dw
            nonlinear = 4 * r**2 + up(dw**2, 2 * w)
            remainder += length(t) * (nonlinear + rounding * r) + 3 * r * (1 + dw)
        mass = self.area - total_error
        require(mass > 0, "no mass bound")
        baseline = 3 * self.err * (self.area + len(self.faces))
        h = up(baseline + r * sum(map(length, jac)) + remainder, 3 * mass)
        residual = baseline + remainder + 3 * h * (total_error + len(self.faces))
        return h, jac, residual

    def endpoint_gradient(self, i, j, jac):
        """Numerator of endpoint differential after allowing the centroid to move."""
        e = sub(self.p[j], self.p[i])
        z = sub(self.q, self.p[i])
        result = []
        for k, block in enumerate(jac):
            v = tuple(dot(e, block[l::3]) for l in range(3))
            if k == i:
                v = sub(v, scale(add(e, z), 3 * self.area))
            if k == j:
                v = add(v, scale(z, 3 * self.area))
            result.append(v)
        return result

    def adverse(self, i, j, units):
        """Test one integer realization close to the differential's steepest ascent."""
        _, jac, _ = self.centroid_error(0)
        delta = [
            tuple(
                x * (1000 * units - 1) * self.D // (1000 * GRID * length(v)) for x in v
            )
            for v in self.endpoint_gradient(i, j, jac)
        ]
        require(
            all(dot(d, d) * GRID**2 < units**2 * self.D2 for d in delta), "error size"
        )
        changed = Shell([add(x, d) for x, d in zip(self.p, delta, strict=True)])
        return changed

    def certify(self, units):
        """Closed product of balls, each radius units*D/GRID. Reject on doubt."""
        require(all(len(f) == 3 for f in self.faces), "simplicial only")
        require(type(units) is int and units >= 0, "radius")
        r = up(units * self.D, GRID)
        h, jac, residual = self.centroid_error(r)
        for f, n, s, w in self.data:
            a, b, c = (self.p[i] for i in f)
            x, y = sub(b, a), sub(c, a)
            perimeter = length(x) + length(y) + length(sub(c, b))
            dn = perimeter * r + 4 * r**2
            require(dn < w, "area variation")
            coarse = self.D * dn + 2 * r * (w + 1 + dn)
            for j, d in enumerate(self.p):
                if j in f:
                    continue
                z = sub(d, a)
                gap = -dot(n, z)
                if gap > coarse:
                    continue
                # A sharper first-order bound using all four gradients.
                slope = (
                    w
                    + 1
                    + length(cross(x, z))
                    + length(cross(y, z))
                    + length(cross(sub(d, b), sub(d, c)))
                )
                tail = 4 * r**2 * (length(x) + length(y) + length(z) + 2 * r)
                require(gap > r * slope + tail, ("support", f, j))
            for i, j, k in (f, f[1:] + f[:1], f[2:] + f[:2]):
                a, b, c = self.p[i], self.p[j], self.p[k]
                e, z = sub(b, a), sub(self.q, a)
                # Endpoint test e dot z.
                loss = 2 * r * length(z) + (length(e) + 2 * r) * (r + h)
                if abs(dot(z, e)) <= loss:
                    slope = sum(map(length, self.endpoint_gradient(i, j, jac)))
                    loss = 2 * r * (r + h) + up(
                        r * slope + residual * length(e), 3 * self.area
                    )
                    require(abs(dot(z, e)) > loss, ("endpoint", i, j))
                # Side test n dot (e cross z).
                t = cross(e, z)
                ga = add(cross(sub(b, c), t), cross(sub(b, self.q), n))
                gb = add(cross(sub(c, a), t), cross(z, n))
                gc = cross(sub(a, b), t)
                gg = cross(n, e)
                linear = r * (length(ga) + length(gb) + length(gc)) + h * length(gg)
                dt = 2 * r * length(z) + (length(e) + 2 * r) * (r + h)
                tail = 4 * r**2 * length(t) + 2 * r * (r + h) * (w + 1) + dn * dt
                require(abs(dot(n, t)) > linear + tail, ("side", i, j, k))
        return h


def mono(features):
    return [k[0] for k in features] == ["S", "U"]


def probe(shell):
    lo, hi = 0, 1
    while True:
        try:
            shell.certify(hi)
        except ArithmeticError:
            break
        lo, hi = hi, 2 * hi
    while hi > lo + 1:
        mid = (lo + hi) // 2
        try:
            shell.certify(mid)
            lo = mid
        except ArithmeticError:
            hi = mid
    try:
        shell.certify(hi)
    except ArithmeticError as exc:
        return lo, str(exc)


if __name__ == "__main__":
    for path in sys.argv[1:]:
        shell = Shell(read(path))
        print(path, shell.signature(), shell.fixed(), flush=True)
        print("vertex radius and first inconclusive test", probe(shell), flush=True)
