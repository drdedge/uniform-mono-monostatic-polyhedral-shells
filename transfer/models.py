"""Area (h=2) and volume (h=3) checks for the two polar counterexamples.

Use the same exact homogeneous vertex, moment and sign primitives as the
independent segment reader. Neither a polar calculation nor a successful
Euler index alone establishes the two original signatures.
"""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "second.py"))
require = reader["require"]
EXPECTED = {
    "granaria112": (112, (30, 88, 60)),
    "oceanswave188": (188, (67, 125, 60)),
}


def check(label, planes, triples):
    facets, shell = EXPECTED[label]
    require(len(planes) == facets, "plane count")
    points, edges, polygons = reader["parse"](planes, triples)
    size = len(points), len(edges), len(planes)
    require(size == (2 * facets - 4, 3 * facets - 6, facets), "incidence counts")
    for h, box, expected in (
        (2, reader["mass"](points, planes, polygons), shell),
        (3, reader["volume"](points, polygons), (1, 0, 1)),
    ):
        result = reader["classify"](planes, points, edges, box)
        counts = tuple(map(len, result))
        require(counts == expected, (label, h, counts))
        print(label, "h", h, "V E F", *size, "S H U", counts, flush=True)


def count_large(label):
    def rows(ext):
        source = HERE.parent / "data" / (label + ext)
        return [list(map(int, s.split())) for s in source.read_text().splitlines()]

    planes, triples = rows(".txt"), rows(".tri")
    check(label, planes, triples)
    try:
        check(label, planes, [triples[1], *triples[1:]])
    except ArithmeticError as error:
        require(error.args == ("duplicate point",), "unexpected rejection")
    else:
        raise ArithmeticError("accepted a repeated vertex")
    return planes, triples
