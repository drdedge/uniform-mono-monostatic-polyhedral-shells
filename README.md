# Uniform Mono-Monostatic Polyhedral Shells

**David S. Edgeley** · [ORCID 0009-0005-9120-0802](https://orcid.org/0009-0005-9120-0802) · [v1.0.0](https://github.com/drdedge/uniform-mono-monostatic-polyhedral-shells/releases/tag/v1.0.0) · 12 December 2026

[Paper](paper/manuscript.pdf) · [LaTeX](paper/manuscript.tex) ·
[Reference proof](proof/README.md) · [Literature](proof/HISTORY.md) ·
[Construction](scripts/DISCOVERY.md) · [Vertex errors](TOLERANCE.md) ·
[Transfer theorems](transfer/README.md) · [Expected output](REPLAY.txt)

A convex polyhedron with constant mass per unit area of its boundary can
have exactly one stable equilibrium, one unstable equilibrium and no
others. The reference certificate consists of 269 integer triples.
For the uniform surface centroid the unique stable facet has labels
(13, 82, 268), the unstable vertex is 268 and all 3,738 local tests are
strict. Labels start at zero.

## Verify the results

From the release root use Python 3.12, its standard library and a POSIX
shell. No network, numerical optimiser or installed Python packages are
needed. The first command checks the release files with GNU coreutils.

~~~sh
sha256sum -c SHA256SUMS.txt
python3 -IBS proof/verify.py
sh replay.sh
~~~

For the reference result alone, copy [control.xyz](proof/control.xyz) and
[verify.py](proof/verify.py) to one directory and run
`python3 -IBS verify.py` there. The reader checks the pinned input hash,
constructs the hull and certifies both the nominal and displaced centres.
It ends with `PASS`. The full replay takes several minutes and ends with
`Uniform shell study passed`. Its checks also run with Python optimisation enabled.

## Results

* **Size.** The 259-vertex shell has 376 facets. A different shell has
  260 vertices and 375 facets. Each has 633 edges and gives the upper
  bound $C^2(1,1)\le1266$. Minimality is open.
* **Robustness.** The fixed-shape threshold is about $1.975\times10^{-7}D$
  for the reference hull. Recomputing geometry and area mass under
  vertex motion gives about $2.799\times10^{-9}D$. Equality at the
  first endpoint event gives a degenerate contact. The exhibited
  perturbations just beyond it add a saddle on edge (31,33) and an
  unstable vertex at 31. The separate guarantees cannot be combined.
* **Changing the mass law.** Theorem 7 gives one rational polyhedron
  with 8,368 facets that works for volume, area and every probability
  mixture of the two. The certified centre ball has radius 0.00132
  in input units. Independent parallel displacements of the planes up
  to $10030273/10^{15}$ still allow an additional centre error of 0.001.
* **Scope.** Historical priority and a transformation for every
  mono-monostatic solid remain open.

## Complexity and robustness frontier

Write $D$ for each nominal diameter. The fixed column gives $k$ such
that the first loss under displacement of the centre alone lies in
$[k,k+1)\,10^{-15}D$. The vertex columns give $l,u$ such that every
vertex can move anywhere in its own closed ball of radius $l\,10^{-15}D$,
yet one simultaneous perturbation of maximum length **below**
$u\,10^{-15}D$ breaks the signature. The entire surface is reweighted.
These are exact bounds, not estimates from sampled directions. A dash
means no bound under that error model. A polygon can split under a
tiny independent vertex movement, so the triangular proof does not
apply to those rows.

| Input | V | E | F | Fixed $k$ | Vertex $l$ | Vertex $u$ |
|---|---:|---:|---:|---:|---:|---:|
| [Control](proof/control.xyz) | 269 | 801 | 534 | 197488562 | 2799227 | 2799228 |
| [poly376](data/poly376.xyz) | 259 | 633 | 376 | 824152415 | — | — |
| [poly375](data/poly375.xyz) | 260 | 633 | 375 | 818920045 | — | — |
| [small259](data/small259.xyz) | 259 | 771 | 514 | 9069484674 | 10000000 | 140240634 |
| [small260](data/small260.xyz) | 260 | 774 | 516 | 12413383184 | 10000000 | 184913626 |
| [small264](data/small264.xyz) | 264 | 786 | 524 | 21752370349 | 20000000 | 321344285 |
| [seed269](data/seed269.xyz) | 269 | 801 | 534 | 57146292561 | 148457 | 808502986 |
| [robust269](data/robust269.xyz) | 269 | 801 | 534 | 63494211435 | 1000000 | 906969579 |
| [robust331](data/robust331.xyz) | 331 | 987 | 658 | 512962709475 | 193928 | 3784851329 |
| [geometry260](data/geometry260.xyz) | 260 | 774 | 516 | 6518968849 | 1100000000 | 1186973213 |
| [geometry269](data/geometry269.xyz) | 269 | 801 | 534 | 17162353833 | 2850000000 | 2929896901 |
| [geometry331](data/geometry331.xyz) | 331 | 987 | 658 | 94936036334 | 10500000000 | 10991426320 |

For minimising $V,F$ and maximising **fixed** clearance, the nondominated
integer rows are the two polygonal hulls, the three small hulls, robust269
and robust331. For minimising $V,F$ and maximising the **certified vertex
lower bound** among tested simplicial hulls, the frontier is small259,
geometry260, geometry269 and geometry331. These are sample frontiers.
The lower-bound ranking alone cannot order true geometric radii. At
both 269 and 331 vertices, however, the two optimisations give a
**proved reversal**. The upper geometric bound of each robust hull
is below the corresponding geometry hull's lower bound, while its
fixed-shape radius is larger. Incidence changes are allowed in the
adverse model. They occur for seed269 and both robust hulls. The other
adverse examples preserve the labelled facets.

The 8,368-facet [joint example](transfer/README.md) adds a distinct
size and clearance trade-off. Its guaranteed fixed clearance exceeds
$11/18750$ of diameter, above all the listed fixed upper bounds. The certificate gives a lower bound for that family. [Parallel support errors](transfer/OFFSETS.md)
have their own guarantee in coordinate units. For the joint example a
uniform inward wall up to $0.001$ coordinate units (at least $D/2250$)
also works, or up to $0.0009$ with the stated parallel support errors.
This result uses the changing inner sections of the body.
The manuscript also proves
that the control works as a layer of uniform volume density within
distance $0<t\le4.42\times10^{-8}D$ of its original boundary. This
keeps the outer surface fixed. None of these error models measures
a manufactured object's yield, rolling dynamics or sensitivity to
all errors at once.

## Why the checks are independent

1. [The two-file reader](proof/verify.py) searches for strictly supporting
   triangles by determinant scans. Downward area rounding bounds discarded
   mass. For the control all 3,738 signs separate, and the distance to
   the unique nearest wall is exactly
   $-(p_{33}-p_{31})\cdot(G-p_{31})/\|p_{33}-p_{31}\|$.
   [A second reader](scripts/independent.py) inserts vertices
   incrementally, uses a moment box, barycentric tests, all-vertex
   support and the inverse Gram matrix of the two incident normals.
2. [Table replay](scripts/replay.py) compares the simplicial classifications,
   including independent checks of the displaced centres and adverse
   geometries. [bounds.py](scripts/bounds.py) uses the incremental hull.
   It proves closed error guarantees by polynomial estimates, grouping
   area derivatives at a common vertex. See the [full derivation](TOLERANCE.md).
   Derivatives propose bad perturbations, whose outcome is checked on
   actual integers. The lower-bound calculation is a single implementation
   of the estimates and has no formal proof-assistant certification.
3. [The polygonal reader](scripts/polygon.py) treats the supplied triangles
   as hints and rebuilds complete support sets and extreme corners. It
   tests saddle cones by Gram coefficients. [polygons.py](scripts/polygons.py)
   takes only coordinates, pivots across genuine edges starting at a
   lexicographic extreme point, checks every off-plane vertex and
   reconstructs facets by directed sides. Closed reverse adjacency
   exhausts the connected facet graph. Only the area integral uses fan
   triangles. The two algorithms have separate moment and sign checks.
4. The [path reader](transfer/homotopy.py) verifies cone coverage and
   homogeneous polynomial inequalities over the whole parameter interval.
   [mixture.py](transfer/mixture.py) independently proves the fixed joint result by
   checking all supports via integer bounding boxes, integrating the
   tetrahedra and triangles directly and comparing common exclusions
   on endpoint centroid boxes. The [polar examples](transfer/polar.py)
   rule out both direct substitution and unadjusted centred polarity as
   universal recipes.

## What the transformation result says

For a fixed body, each feature is described by affine inequalities in
the mass centre. If each unwanted feature has a common strict exclusion
at both probability centroids, and every wanted feature passes there,
the whole segment works. The joint witness has different endpoint
centroids and meets this condition with room to spare. For a moving
body, the [degree-seven criterion](transfer/README.md) certifies an
entire support path. A separate [truncation theorem](transfer/TRUNCATIONS.md)
uses second-order changes in surface moments against third-order
changes in volume. It gives local surjectivity of the centroid difference
while preserving strict solid classification, plus a quantitative
condition for making the difference zero. The proof uses Brouwer's
theorem and allows nonsimple vertices. The available neighbourhood
may be too small to reach zero. In particular there is no implication
that every mono-monostatic solid is itself a mono-monostatic shell.

## Building the paper

The source consists of exactly three files in `paper/`. The drawing is
included. No bibliography processor or external graphics conversion is
required. With pdfLaTeX, TikZ, Latin Modern, microtype and the other
packages listed in the preamble, run the following from the release root.

~~~sh
out=$(mktemp -d)
cp paper/*.tex "$out/"
(
  cd "$out"
  export TZ=UTC SOURCE_DATE_EPOCH=1797033600 FORCE_SOURCE_DATE=1
  for pass in 1 2 3; do
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode manuscript.tex || exit 1
  done
)
~~~

The third pass resolves cross-references. Toolchain versions can affect
PDF bytes. To check the illustration, run `python3 -IBS proof/draw.py`
and compare its output with `paper/views.tex`.

## Archives and attribution

Run `python3 -IBS bundle.py /path/to/new.zip` to check the manifest and
export only the listed files. Add `--arxiv /path/to/new.tar.gz` for
the three LaTeX files at the archive root. Use new output names.
The checksum file covers all distributed files except itself.

The [discovery recipes](scripts/DISCOVERY.md) are optional numerical
experiments. They have separate dependencies. Only the recovered integer
data enter the proofs. The [manuscript](paper/manuscript.pdf) records
the author's contributions and the assistance of AI agents.

[Apache-2.0 for code and CC-BY-4.0 for the paper, figures and original
certificates](LICENSE) · [Source revisions and third-party terms](THIRD_PARTY_LICENSES.md)
· [Upstream notice](NOTICE)
