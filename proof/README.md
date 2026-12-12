# A uniform mono-monostatic polyhedral shell

The proof input is [control.xyz](control.xyz). It contains exactly
269 integer triples in file order.
The convex hull has 801 edges and 534 facets. With constant mass per
unit area the only stable facet has labels 13, 82 and 268, no edge is
a saddle, and the only unstable vertex is 268. Labels start at zero.

## Minimal replay

Copy just `control.xyz` and [verify.py](verify.py) into one directory.
Python 3.9 or later needs no installed packages or network access.

~~~sh
python3 -IBS verify.py
~~~

Compare with [REPLAY.txt](REPLAY.txt). The no-argument mode checks
the file digest, facets, edges, signs, critical labels, the first loss
under centre displacement, and the inequalities used for the positive
wall thickness bound. The code uses integer arithmetic throughout.
It reconstructs facets by a determinant scan on every candidate edge.
It encloses the surface centroid by bounding the total discarded
mass in a downward rounding of the triangle areas. These steps are
independent of the search and of the earlier readers.

Run `python3 -IBS tests.py` for malformed and non-extreme inputs, an
exterior centre, a tie, a regular tetrahedron and an orientation-reversing
similarity with large translation and reversed indices. For a further
simplicial example run `python3 -IBS verify.py PATH.xyz`. This checks
all vertices, all strict signs and the signature, with no expected
labels or fixed hash. Failure to resolve a sign is inconclusive.
The printed separation covers every local sign. An individual sign
change need not cause a change of signature.

## Manuscript and sources

Read the [paper](../paper/manuscript.pdf), [historical review](HISTORY.md)
and [data attribution](../THIRD_PARTY_LICENSES.md). The release
[build instructions](../README.md#building-the-paper) use the committed
drawing. To regenerate it from this directory, run
`python3 -IBS draw.py > ../paper/views.tex`. The drawing uses floating
point and plays no role in any proof.
