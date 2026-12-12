"""Rebuild the table from the coordinates. All numerical discovery is excluded."""

import runpy
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
b = runpy.run_path(str(HERE / "bounds.py"))
v = runpy.run_path(str(HERE.parent / "proof/verify.py"))
require, Shell = b["require"], b["Shell"]

require(b["length"]([0] * 8 + [7]) == 8, "matrix norm")

# file, vertices, fixed-shape lower numerator (upper = lower+1), vertex guarantee
CASES = [
    ("data/small259.xyz", 259, 9069484674, 10000000),
    ("data/small260.xyz", 260, 12413383184, 10000000),
    ("data/small264.xyz", 264, 21752370349, 20000000),
    ("data/geometry260.xyz", 260, 6518968849, 1100000000),
    ("proof/control.xyz", 269, 197488562, 2799227),
    ("data/seed269.xyz", 269, 57146292561, 148457),
    ("data/robust269.xyz", 269, 63494211435, 1000000),
    ("data/robust331.xyz", 331, 512962709475, 193928),
    ("data/geometry269.xyz", 269, 17162353833, 2850000000),
    ("data/geometry331.xyz", 331, 94936036334, 10500000000),
]


# Starting endpoint, neighbour, strict upper numerator, same facets required.
ADVERSE = {
    "proof/control.xyz": (31, 33, 2799228, True),
    "data/geometry260.xyz": (62, 63, 1186973213, True),
    "data/geometry269.xyz": (18, 22, 2929896901, True),
    "data/geometry331.xyz": (11, 2, 10991426320, True),
    "data/robust269.xyz": (68, 69, 906969579, False),
    "data/robust331.xyz": (75, 70, 3784851329, False),
    "data/seed269.xyz": (68, 69, 808502986, False),
    "data/small259.xyz": (43, 42, 140240634, True),
    "data/small260.xyz": (43, 42, 184913626, True),
    "data/small264.xyz": (43, 42, 321344285, True),
}


def compare(shell, features, shift=(0, 0, 0), faces=None):
    grouped = (
        [k[1:] for k in features if k[0] == "S"],
        [k[1:] for k in features if k[0] == "H"],
        [k[1] for k in features if k[0] == "U"],
    )
    if faces is None:
        faces = v["hull"](shell.p)
    require(
        v["audit"](shell.p, shift=shift, faces=faces)[0] == grouped,
        "independent classification",
    )
    return faces


def check(name, count, lower, geom):
    print(name, "units of 10^-15 D", flush=True)
    file = HERE.parent / name
    if name == "proof/control.xyz":
        require(
            v["sha256"](file.read_bytes()).hexdigest() == v["CONTROL"],
            "control mismatch",
        )
    s = Shell(b["read"](file))
    features = s.signature()
    require(len(s.p) == count and b["mono"](features), "wrong size or signature")
    edge = {259: (13, 81), 260: (13, 81), 264: (13, 81), 269: (13, 82), 331: (19, 123)}[
        count
    ]
    require(features == [("S", *edge, count - 1), ("U", count - 1)], "critical labels")
    *result, shift = s.fixed(include_shift=True)
    print("fixed", result)
    require(tuple(result[:2]) == (lower, lower + 1), "fixed-shape bracket")
    s.certify(geom)
    print("closed vertex radius", geom, flush=True)
    faces = compare(s, features)
    print("centre displaced")
    compare(s, result[3], shift, faces)
    b["geo"]["verify"](s.p, (2 * count - 4, count, 3 * count - 6, 1, 0, 1))
    i, j, upper, same = ADVERSE[name]
    perturbed = s.adverse(i, j, upper)
    require((s.faces.keys() == perturbed.faces.keys()) == same, "incidences")
    changed = sorted(features + [("H", min(i, j), max(i, j)), ("U", i)])
    require(perturbed.signature() == changed, "no loss")
    print("adverse vertex radius below", upper, "same facets", same)
    b["geo"]["verify"](perturbed.p, (2 * count - 4, count, 3 * count - 6, 1, 1, 2))
    if name == "proof/control.xyz":
        compare(perturbed, changed)
        try:
            s.certify(geom + 1)
        except ArithmeticError as exc:
            require(exc.args == (("endpoint", 31, 33),), "wrong rejected test")
        else:
            raise ArithmeticError("accepted excessive radius")
    print("PASS", flush=True)


if __name__ == "__main__":
    for spec in CASES:
        if not sys.argv[1:] or spec[0] in sys.argv[1:]:
            check(*spec)
    require(set(sys.argv[1:]) <= {c[0] for c in CASES}, "unknown case")
