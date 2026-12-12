"""Integer proof reader for uniform triangular shells. Python 3.9+, no imports from the project."""
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
from sys import argv

CONTROL = '3022d9b24e20c4b4748b867888c9a2236e9dc7d1aa669b4eb0e026f9695482c8'
K = 10**24  # unit for normalized separations


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parse(data):
    p = [tuple(map(int, row.split())) for row in data.decode('ascii').splitlines()]
    require(len(p) == len(set(p)) >= 4 and all(len(a) == 3 for a in p), 'invalid points')
    return p


def sub(a, b):
    return a[0]-b[0], a[1]-b[1], a[2]-b[2]


def mul(k, a):
    return k*a[0], k*a[1], k*a[2]


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w-z*v, z*u-x*w, x*v-y*u


def norm2(a):
    return dot(a, a)


def hull(p):
    # Rotate a plane around each proposed edge i < j. Only keep outward
    # facets whose least label is i. Every triangle has one such start.
    faces = {}
    for i, a in enumerate(p):
        rays = [sub(x, a) for x in p]
        for j in range(i+1, len(p)):
            d = rays[j]
            k, n = None, (0, 0, 0)
            for l, v in enumerate(rays):
                if l != i and l != j and (k is None or dot(n, v) > 0):
                    k, n = l, cross(d, v)
            if k > i and all(dot(n, v) < 0 for l, v in enumerate(rays) if l not in (i, j, k)):
                faces[i, j, k] = n
    require(len(faces) == 2*len(p)-4, 'incomplete simplicial hull')
    return faces


def audit(p, shift=(0, 0, 0), divisor=1, faces=None):
    if faces is None:
        faces = hull(p)
    diameter2 = max(norm2(sub(a, b)) for a, b in combinations(p, 2))
    mass, moment = 0, (0, 0, 0)
    for (i, j, k), n in faces.items():
        m = isqrt(norm2(n) << 128)  # floor(2^64 times double area)
        mass += m
        moment = sub(moment, mul(-m, tuple(map(sum, zip(p[i], p[j], p[k])))))
    # G differs from moment/(3*mass) by < diameter * len(faces)/mass.
    require(divisor > 0, 'bad shift')
    offset = sub(mul(divisor, moment), mul(-3*mass, shift))
    den = 3*mass*divisor
    rays = [sub(offset, mul(den, x)) for x in p]
    error = K*len(faces)//mass + 1
    distances = {}
    # Component enclosures in the input units, rounded down and up at 10^-15.
    scale = 10**15
    extra = scale * len(faces) * (1+isqrt(diameter2)) // mass + 1
    print('center times 10^15 in', [(scale*x//den-extra, scale*x//den+1+extra) for x in offset])

    def positive(v, i, label):
        # Sign of v dot (shifted centroid - p[i]).
        z = dot(v, rays[i])
        dist = isqrt((K*z)**2 // (den**2 * diameter2 * norm2(v))) - error
        require(dist > 0, 'unresolved sign')
        distances[label] = dist
        return z > 0

    stable, inward, endpoint = [], {}, {}
    for (i, j, k), n in faces.items():
        require(not positive(n, i, (i, j, k)), 'exterior center')
        cycle = (i, j), (j, k), (k, i)
        for a, b in cycle:
            e = sub(p[b], p[a])
            require((a, b) not in inward, 'repeated directed edge')
            inward[a, b] = positive(cross(n, e), a, ("in", a, b))
            endpoint[a, b] = positive(e, a, ("end", a, b))
        if all(inward[edge] for edge in cycle):
            stable.append(tuple(sorted((i, j, k))))
    edges = [(i, j) for i, j in inward if i < j]
    require(all((j, i) in inward for i, j in inward), 'unpaired edge')
    saddle = [(i, j) for i, j in edges
              if inward[i, j] and inward[j, i] and endpoint[i, j] and endpoint[j, i]]
    blocked = {i for i, j in endpoint if not endpoint[i, j]}
    unstable = [i for i in range(len(p)) if i not in blocked]
    features = sorted(stable), sorted(saddle), unstable
    print('V E F:', len(p), len(edges), len(faces))
    print('S H U:', *map(len, features), 'features:', features)
    radius = min(distances[f] for f in faces)
    print('centered inradius/D >', radius, '/', K)
    first = min(distances, key=distances.get)
    lower = distances.pop(first)
    upper = lower + 2*error + 1
    print('strict tests:', 1+len(distances), 'separation/D >', lower, '/', K)
    rest = min(distances.values())
    if upper < rest:
        print('nearest wall:', first, 'distance/D <', upper, '/', K,
              'all others >', rest, '/', K)
    else:
        first = None
    return features, endpoint, first, lower, upper, rest, diameter2, radius


def verify(path, control=False):
    data = path.read_bytes()
    print(path.name, sha256(data).hexdigest())
    require(not control or sha256(data).hexdigest() == CONTROL, 'changed control')
    p = parse(data)
    faces = hull(p)
    features, signs, first, margin, upper, rest, d2, radius = audit(p, faces=faces)
    require(tuple(map(len, features)) == (1, 0, 1), 'wrong signature')
    if control:
        require(features == ([(13, 82, 268)], [], [268]), 'wrong control features')
        require(first == ('end', 31, 33) and not signs[31, 33], 'wrong nearest wall')
        require(197488562643055016 <= margin < upper <= 197488562643055019, 'weak bounds')
        require(rest >= 218804333502724690, 'second wall')
        require(radius >= 224*K//1000 and 442*K**2 < 10**10 * margin * radius,
                'wall thickness bound')
        shift = mul(147366559702430976321, sub(p[33], p[31]))
        require(norm2(shift)*10**30 < d2*(197488563*10**25)**2, 'excessive shift')
        print('shifted center:')
        changed, after, *_ = audit(p, shift, 10**25, faces)
        require([e for e in signs if signs[e] != after[e]] == [(31, 33)], 'endpoint changes')
        require(changed == ([(13, 82, 268)], [(31, 33)], [31, 268]), 'wrong shifted features')
    print('PASS')


if __name__ == '__main__':
    if len(argv) == 1:
        verify(Path(__file__).with_name('control.xyz'), control=True)
    for filename in argv[1:]:
        verify(Path(filename))
