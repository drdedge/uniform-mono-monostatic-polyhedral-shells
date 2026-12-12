"""Checks independent of search. Invoke with python3 -IBS tests.py."""
import runpy
from pathlib import Path

here = Path(__file__).parent
v = runpy.run_path(str(here / "verify.py"))
parse, audit, require = (v[f] for f in ("parse", "audit", "require"))


def reject(name, task):
    try:
        task()
    except ValueError as exc:
        print("rejected", name, exc)
        return
    raise RuntimeError(name)


reject("duplicate", lambda: parse(b"0 0 0\n1 0 0\n0 1 0\n0 0 0\n"))
reject("fraction", lambda: parse(b"0 0 0\n1 0 0\n0 1 0\n0 0 0.5\n"))
reject("flat", lambda: audit([(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]))
reject("interior", lambda: audit([(0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 4), (1, 1, 1)]))
tetra = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
reject("exterior", lambda: audit(tetra, (3, 0, 0)))
reject("edge midpoint", lambda: audit(tetra, (1, 0, 0)))
require(tuple(map(len, audit(tetra)[0])) == (4, 6, 4), "regular tetrahedron")
# Orientation reversal, rescaling, large translation and index reversal together.
p = parse((here / "control.xyz").read_bytes())
q = [(7*y + 10**100, 7*x - 10**99, 7*z + 10**115) for x, y, z in reversed(p)]
features, _, first, lower, upper, *_ = audit(q)
require(features == ([(0, 186, 255)], [], [0]), "similarity features")
require(first == ("end", 237, 235), "similarity wall")
require(197488562643055016 <= lower < upper <= 197488562643055019, "similarity distances")
print("PASS")
