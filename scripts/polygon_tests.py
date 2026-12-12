"""Positive and rejection controls for the polygonal shell reader."""

import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "polygon.py"))
rows = reader["rows"]
audit = reader["audit"]


def reject(points, hints, message, apex=None):
    try:
        audit(points, hints, apex)
    except ValueError as error:
        if error.args != (message,):
            raise
        print("rejected", message)
    else:
        raise ArithmeticError("unexpected acceptance")


for name in ("poly375", "poly376"):
    points = rows(HERE.parent / "data" / f"{name}.xyz")
    hints = rows(HERE.parent / "data" / f"{name}.tri")
    apex = 259 if name == "poly375" else 258
    audit(points, hints, apex)
    swapped = points.copy()
    swapped[12], swapped[13] = swapped[13], swapped[12]
    swap = {12: 13, 13: 12}
    relabelled = [tuple(swap.get(i, i) for i in tri) for tri in hints]
    reject(swapped, relabelled, "polygon labels", apex)
    reject(points, [hints[0][::-1], *hints[1:]], "strict half-space or orientation")
    reject(points, [h for h in hints if 0 not in h], "missing reverse")
    reject(points, [(-1, 1, 2), *hints[1:]], "indices")
    reject(points + [points[0]], hints, "non-extreme point")

# Exact supporting planes alone cannot establish mono-monostaticity.
tetra = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
reject(tetra, [(0, 1, 2), (0, 2, 3), (0, 3, 1), (1, 3, 2)], "signature")
