# Size and displacement margins for the uniform shell

For a convex polyhedron with mass equal to area on every boundary patch,
the integer points in [poly375.xyz](../data/poly375.xyz) give **260 vertices, 633
edges and 375 faces**. The points in [poly376.xyz](../data/poly376.xyz) give
**259 vertices, 633 edges and 376 faces**. Both have just one stable face,
one unstable vertex and no saddle edge. In particular the second example
removes 10 vertices, 168 edges and 158 faces relative to the
[269-vertex control](../proof/control.xyz). The vertex improvement is
modest. The larger saving in faces comes from making adjacent triangles
exactly coplanar in a new geometry.

## Observed frontier

Let $r$ be the infimum displacement of an interior mass centre that breaks
the strict signature, keeping the hull fixed, and $D$ the diameter.
Each integer $k$ in the last column means
$k/10^{15}\le r/D < (k+1)/10^{15}$. Among the retained candidates here,
these rows are nondominated for minimising vertices and faces while
maximising $r/D$. Edges are determined by Euler. No claim of global
optimality or lower bound on size follows.

| Integer input | V | E | F | $k$ |
|---|---:|---:|---:|---:|
| [poly375](../data/poly375.xyz) | 260 | 633 | 375 | 818920045 |
| [poly376](../data/poly376.xyz) | 259 | 633 | 376 | 824152415 |
| [small259](../data/small259.xyz) | 259 | 771 | 514 | 9069484674 |
| [small260](../data/small260.xyz) | 260 | 774 | 516 | 12413383184 |
| [small264](../data/small264.xyz) | 264 | 786 | 524 | 21752370349 |
| [robust269](../data/robust269.xyz) | 269 | 801 | 534 | 63494211435 |
| [robust331](../data/robust331.xyz) | 331 | 987 | 658 | 512962709475 |

The reference value is $k=197488562$. At fixed counts the gain exceeds
321-fold. Allowing 331 vertices gives over 2,597 times the reference
radius. [seed269](../data/seed269.xyz), a dominated intermediate with
$k=57146292561$, is retained for the separate vertex-error optimisation.

A displacement changes neither facets nor normals. Moving the vertices
changes both as well as the mass centre. Exact coplanarities may break
under arbitrarily small perturbations, so the polygonal counts have no
positive guarantee against independent vertex errors. The
[geometric bounds](../TOLERANCE.md) address simultaneous motion of
vertices on triangulated shells. They do not model wall thickness,
density variations, contact deformation or manufacturing process errors.

## Proof and verification

All labels start at zero. Run these commands here with Python 3.12 and
its standard library. The first two audits use different hull and saddle
tests. The last two commands cover the triangulated examples.

~~~sh
python3 -IBS polygon_tests.py
python3 -IBS polygons.py
python3 -IBS ../proof/verify.py ../data/small259.xyz ../data/small260.xyz ../data/small264.xyz ../data/seed269.xyz ../data/robust269.xyz ../data/robust331.xyz
python3 -IBS replay.py
~~~

For a single polygonal shell, copy [polygon.py](polygon.py), the integer
points and the matching list of triangle indices to an empty directory.
Run e.g. `python3 -IBS polygon.py poly375.xyz poly375.tri`. Each index
triple merely suggests an oriented plane. The reader checks every
support against every point, requires at least one strict inequality,
and groups the planes by their complete sets of incident vertices.
For each such set it recovers every oriented boundary edge by requiring
the remaining sites of the set strictly to its left, as viewed from
outside. It requires a single cycle through the set, coverage of all
points, a unique reverse edge and Euler's identity. Thus every listed
face is a genuine polygonal facet, all sites are extreme and all facets
are present. Indeed the recovered facets are closed under adjacency,
and the facet graph of the hull is connected. The
[second reader](polygons.py) starts from the coordinates alone and
pivots around the recovered edges.

Fan triangulation from the least label of each polygon gives the area
and first moment. For triangle $abc$ with
$N=(b-a)\times(c-a)$, bound $2^{128}\|N\|$ between
$\lfloor\sqrt{2^{256}N\cdot N}\rfloor$ and the next integer.
Accumulate outward intervals for the weighted sum of $a+b+c$ and three
times the sum of weights. Clear the positive common denominator in each
linear test at the surface centroid $g$. Reject every indeterminate sign.
Only actual edges of the polygons enter the equilibrium tests.

* For the oriented boundary $a\to b$ of a facet with outward normal
  $n$, require $(g-a)\cdot(n\times(b-a))>0$ at every edge for stability.
* A vertex $a$ is unstable exactly when $(a-g)\cdot(a-b)>0$ for each
  neighbouring vertex $b$. The edge rays generate the tangent cone.
* For a saddle, the perpendicular foot must lie strictly between the
  endpoints and the vector from $g$ to that foot must be in the open
  cone of the incident outward normals $n,m$. Its scalar products with
  those normals agree with those of $a-g$. Inverting the two-by-two
  Gram matrix gives the first coefficient sign from
  $(a-g)\cdot(\|m\|^2 n-(n\cdot m)m)$, and the other by interchange.
  The Gram determinant is positive for distinct adjacent facets.

The unique stable triangle is $(13,81,259)$ for poly375 and
$(13,81,258)$ for poly376. The last label is the sole unstable vertex.
The nearest losses in the fixed-shape audit are births of a stable
triangle and a saddle at edges $(54,258)$ and $(13,258)$ respectively.
[Rejection controls](polygon_tests.py) corrupt hints or points and
also check a regular tetrahedron with four stable and four unstable
equilibria and six saddles.

## Numerical search

The starting shapes are the earlier
[269](../proof/control.xyz) and [331](../data/mono331.xyz)
constructions, descended from the polar data of Interne52105110,
magnusbjorklof and Tancredi Schettini Gherardini. See the
[seed notice](../proof/LICENSE-seed) and
[upstream licence](../proof/LICENSE-seeds).


**Increase the displacement margin.** Use the original points divided
by $10^{11}$ and target the origin as surface centroid. For an oriented
triangle $abc$, write $e$ for the unit vector along $b-a$, $n$ for the
outward unit normal and $u=n\times e$. The scores $a\cdot e$ and
$a\cdot u$ obstruct instability of $a$ and stability of the face when
positive. On the vertex graph and the graph of polar facet points
$n/(a\cdot n)$, keep one blocking edge per nonroot site, maximising
the respective score over neighbours of larger norm. The root has the
largest norm. Freeze these choices during each refit.

[The solver](sq.py) maximises a capped lower bound $t$ on the linearised
scores minus a quadratic step penalty. It linearises the full area
centroid, constrains its next estimate to zero and fixes the sum of
squared radii to first order. The opposite vertex $d$ across the edge
gives a local convexity score $(a-d)\cdot n$. Re-evaluate all selected
constraints after stepping. A second pass preserves the signs of *all*
endpoint and inward tests and pushes their absolute values up. This
surrogate can underestimate the actual radius, since several inequalities
can obstruct the same equilibrium. The exact displacement computation
uses the complete features.

**Delete and contract.** Protect the roots and vertices of the stable
triangle. Screen individual deletions by squared negative parts of the best
primal and polar blocking scores after rebuilding the hull. For harder
steps include short-edge midpoint contractions, and rank moves by their
first regularised quadratic-program value. A large predicted improvement
sometimes failed after recomputing the nonlinear conditions. Retry
smaller batches or other moves. [The retained trajectory](discover.py)
records the successful moves with labels updated after each batch.
It removes eight individual sites and contracts two edges, then recovers
integer coordinates by rounding at scale $10^{11}$. The search also
tried compressing the more robust 331-site result. That deletion policy
stalled above 269.

**Merge facets.** [The polygon search](merge.py) ranks edges by the
smaller of the two opposite-point plane gaps. It filters out candidates
near an inward test boundary and restricts the tentative merged faces
to at most three per vertex. It then replaces selected convexity
inequalities by equalities, bisecting failed batches. The successful
selections remove 141 and 138 diagonals respectively from the
260- and 259-site triangulations.

**Recover exact supports.** Fit each merged plane by least squares,
round its unit normal at scale $10^{13}$ and adjust its support. Where
only one merged plane is incident, add an auxiliary coordinate plane
transverse to it. At each triple of planes constrain their three supports
to multiples of the absolute normal determinant, making Cramer's rule
integral. For two normals $a,b$ let $h=a\times b$, and let $k$ be the
gcd of its entries. Require both supports $d,f$ divisible by $k$. Combine
all these divisibility conditions by taking a least common multiple per
plane, then round each target support to the nearest permitted multiple.
With $h\cdot w=k$ from Bézout's identity, the point

$$
y=((d b-f a)/k)\times w
$$

satisfies $a\cdot y=d$, $b\cdot y=f$. Add an integer multiple of $h$
to bring it near the numerical target. Points with no merged face are
rounded down coordinatewise on the same grid. The grid denominators
are $10^{158}$ and $10^{227}$ respectively. Removing the common
denominator is a similarity. Every claimed property is verified again
on these integers.

**Alternative seeds.** The polar sites of the
[granaria and Oceanswave solids](../THIRD_PARTY_LICENSES.md) led
to unsuccessful 112- and 188-site trials. A direct refit demanded large
steps. [A continuation attempt](continuation.py) let the step choose a
fraction of the desired centroid correction at each iteration, with
fixed provisional blockers. At iteration 440 of 450 the centroid norms
were approximately 0.0221 and 0.0156 in seed units, compared with
initial values 0.0240 and 0.0183. The iterates still violated constraints.
These are failures of particular searches and imply no obstruction.

## Optional discovery replay

From this directory use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and
Clarabel 0.11.1. Give the scripts new output directories. The accepted
trajectories regenerated all eight point files and both hint files
byte for byte in the test environment. Other platforms or solver
versions may choose different active constraints or hull orders.
A numerical result always needs the exact readers.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python3 -B discover.py 269 "$out/a"
python3 -B discover.py 331 "$out/b"
python3 -B merge.py small260.xyz "$out/c"
python3 -B merge.py small259.xyz "$out/d"
for path in "$out"/[ab]/*.xyz; do cmp "$path" "../data/$(basename "$path")"; done
for ext in xyz tri; do
    cmp "$out/c/candidate.$ext" "../data/poly375.$ext"
    cmp "$out/d/candidate.$ext" "../data/poly376.$ext"
done
python3 -B continuation.py
~~~

## Vertex-error optimisation

From the release root, with the same solver versions and thread limits,
the following searches regenerate the three geometry inputs. Each
sequential quadratic programme uses a fixed oriented hull and sign
pattern, removes the radial scale direction, and constrains the
linearised surface centroid to zero. Each margin is weighted by the
sum of the Euclidean norms of its three-coordinate gradient blocks.
Add 3 for centre movement in the endpoint and side tests and inflate
the support sensitivities by 15 percent. These weights guide search
only. The proof recomputes all bounds after rounding.

~~~sh
out=$(mktemp -d)
python3 -B scripts/fit_geometry.py data/small260.xyz 350 "$out/260.xyz"
python3 -B scripts/fit_geometry.py data/seed269.xyz 700 "$out/269.xyz"
python3 -B scripts/fit_geometry.py data/robust331.xyz 360 "$out/start331.xyz"
python3 -B scripts/fit_geometry.py "$out/start331.xyz" 180 "$out/331.xyz"
for n in 260 269 331; do cmp "data/geometry$n.xyz" "$out/$n.xyz"; done
~~~
