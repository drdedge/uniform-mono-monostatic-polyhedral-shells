# Passing from volume to surface mass

**One rational polyhedron works for both laws.** It also works throughout
a continuous change of mass law without any change of shape. A second
certificate deforms a solid to a previously known shell while changing
the mass law. Below we give a general fixed-normal criterion, a local
[centroid-matching theorem by vertex truncation](TRUNCATIONS.md), and
counterexamples to direct transfer and polar transfer. We have no
procedure guaranteed to transform *every* strict mono-monostatic solid
into a shell while preserving its equilibrium structure.

## 1. Two certificates

Let $\mu_t(P)$ give mass $1-t$ uniformly to the volume of $P$ and mass
$t$ uniformly to its entire boundary, for $0\le t\le1$. Its centroid is
$G_t=(1-t)g+ts$, where $g,s$ are the respective probability centroids.
All dimensions and displacements below use the units of the stored
plane equations. Take the **first three entries** $n_i$ of each plane
in [shell.xz](../data/shell.xz), in order. For the indicated offsets
$h_i$ intersect the halfspaces $n_i\cdot x\le h_i$. The normals here are
integer and unnormalized. Number vertices by the supplied triples,
starting at zero.

**Theorem 1 (simultaneous witness).** With $h_i$ from [joint.txt](joint.txt)
this is a simple polyhedron with 16,732 vertices, 25,098 edges and 8,368
facets. For every $t$, and every centre in the closed ball of radius
$0.00132$ about $G_t$, facet 0 alone is stable, no edge is a saddle, and
vertex 2651 alone is unstable. The diameter is less than $9/4$, so the
certified fixed-shape radius in diameter units exceeds $11/18750$.
The same result covers arbitrary nonnegative constant bulk and surface
densities, at least one positive, by taking $t$ to be the fraction of
mass on the boundary. The two endpoint centres differ. See
[the independent check](mixture.py), which rebuilds the hull by
bounding support products on boxes, integrates volume using determinants,
and reports the two centroid boxes.

**Theorem 2 (changing shape).** Write $a_i$ for [supports.txt](supports.txt)
and $b_i$ for the fourth entry of the corresponding plane in
[shell.xz](../data/shell.xz). Use $h_i(t)=(1-t)a_i+t b_i$ and
$\mu_t(P(t))$. The same incidence and critical labels persist for every
$t$, including a closed displacement ball of radius $10^{-5}$ about its
own $G_t$. The diameter stays below $5/2$. This is a deformation from a
rational uniform solid to the exact [large shell](../data/shell.xz).
The initial rational solid was fitted to the archived solid seed. It is
specified by these data, without assuming that the upstream coordinates
equal the rational refit. To keep the centre fixed in space throughout, translate
each member by $G_0-G_t$, adding $n_i\cdot(G_0-G_t)$ to its $i$th
support. The actual centroid of the changing mass law then stays at
$G_0$ and all equilibrium tests are identical.

**Theorem 3 (geometry errors for Theorem 1).** Allow each plane to move
independently and in either direction **parallel to itself** by up to
$10030273/10^{15}$ in Euclidean distance. With the resulting uniform
mass distributions recomputed, every mixture still has the stated
signature, even with another $0.001$ displacement of its centre.
The infimum error in this maximum norm at which the labelled normal
fan can change lies strictly between $10030273/10^{15}$ and
$10030274/10^{15}$. Loss of incidence need not cause a change of
equilibrium. Normal rotations and arbitrary vertex errors are outside this error model.
See [proof and certificate](OFFSETS.md).

**Finite wall.** The same shape works with a void inside and uniform
bulk material at all points of depth at most $d$, for every
$0<d\le0.001$. The [wall corollary](OFFSETS.md#a-finite-wall-of-uniform-material)
also allows the stated support errors when $d\le0.0009$.

From this directory, with standard Python 3.12, run

~~~sh
python3 -IBS homotopy.py
python3 -IBS offsets.py
python3 -IBS polar.py
python3 -IBS mixture.py
~~~

[Replay log](REPLAY.txt) · [General vertex cuts](TRUNCATIONS.md) ·
[Support errors](OFFSETS.md) · [Independent endpoint reader](mixture.py)

## 2. A sufficient condition for general polyhedra

At an interior centre $c$ use the following tests. For an oriented edge
from $p$ to $q$ take the endpoint sign of $(c-p)\cdot(q-p)$.
On a face with outward normal $n$ and positively oriented boundary take
the inward sign of $(c-p)\cdot[n\times(q-p)]$. All endpoint signs at a
vertex positive means the radial direction is in the interior of its
normal cone. All inward signs on a face positive means the perpendicular
foot lies in its relative interior. Both endpoint and both incident
inward signs positive at an edge mean the foot on its line lies inside
the segment and its displacement from $c$ is in the open cone of the two
face normals. This follows by resolving the displacement perpendicular
to the line against the two inward directions. These are precisely the
strict unstable, stable and saddle tests. A single negative sign excludes
a feature even if other signs there vanish.

**Fixed-shape criterion.** If each active feature passes all defining
tests at both $g$ and $s$, and each other feature has a *common* strictly
negative test at the two centres, the entire segment is certified.
Add an error ball of radius $r$ if each used sign, including interiority,
has absolute distance to its test plane greater than $r$. This follows
from affinity in $c$. Equality of endpoint counts alone is insufficient
as a proof of a segment, since different exclusions could hold at its
two ends.

**Support-path criterion.** In a fixed simple normal fan interpolate two
positive support vectors linearly. Suppose each endpoint realizes that
fan. Vertices are solutions of three plane equations, hence affine in
$t$, and each edge has fixed direction and positive affine length.
In particular the fan persists. More generally the same argument works
in a nonsimple fan when the extra incidences hold identically and all
nonincidences are strict at both ends. The mixed-centroid test reduces
to finitely many polynomial inequalities of degree at most seven.
A sufficient condition is that every required positive or chosen
negative sign have that strict sign coefficientwise in the basis
$(1-t)^{7-j}t^j$, $0\le j\le7$, after clearing the positive denominator.
One may subdivide the interval and choose different exclusions on
different pieces. For strict classification on a compact path,
sufficiently fine subdivision succeeds in exact real arithmetic. Indeed
each parameter has a neighbourhood with fixed choices and a positive
margin. Use a finite cover and a Lebesgue number, and observe that
normalized Bernstein coefficients on shrinking intervals converge
uniformly to function values by polynomial expansion.

Here is the reduction. Put $A=2\operatorname{area}(\partial P)$,
$B=6\operatorname{vol}(P)$, $M=As$, $N=Bg$. Triangulate each facet
without extra vertices. The oriented doubled area vector of a triangle
is a quadratic polynomial parallel to its fixed outward normal.
Its length is its dot product with the unit normal, so $A,M$ have
degrees at most two and three. Coning from zero gives $B,N$ of degrees
at most three and four. The triangle and cone barycentres are the sum
of the three triangle vertices divided by three and four respectively.
Thus

$$
 AB G_t = (1-t) A N + t B M.
$$

Use fixed test vectors $w$ such as $n_i\times n_j$ and
$n_i\times(n_i\times n_j)$, oriented along the edge and into face
$i$. Test $w\cdot(ABG_t-ABp(t))$, homogenizing each term to degree
seven by factors of $(1-t)+t$. For a displacement ball use the same
test after subtracting $r\|w\|AB$ from the sign-adjusted polynomial.
Strict sign for each coefficient suffices because all basis functions
are nonnegative and at least one is positive. This proves the criterion
without time sampling.

**Proof of Theorems 1 and 2.** [homotopy.py](homotopy.py) implements this
criterion. It verifies distinct normal rays, positive supports and
oriented triples with nonzero determinant. Each directed pair occurs
once and has its reverse, covering across a wall with opposite sides.
Off the walls, the number of cones over a direction is constant by
generic crossings. Coincident wall crossings cancel pair by pair.
One regular ray has count one, hence the cones cover once. Strict slack
against the opposite normal across each wall at both ends proves convexity
of the piecewise linear homogeneous support interpolant. Indeed local
slopes strictly increase on every generic line crossing a wall. By limits,
each linear piece is globally supporting from below. Strict increases
make the maximal linearity regions exactly the proposed cones. This
establishes completeness.
The reader checks each facet cycle and bounds vertex radii at both ends,
which suffices by convexity of the norm. It then applies the coefficient
test above to all vertices, faces, edges and supporting planes.

For clarity, the two entries of a vertex in the reader are endpoint
numerators $p_0,p_1$ with common denominator $d>0$. A coefficient triple
$(a,b,z)$ in the sign calculation encloses one coefficient each of
$(1-t)AB,tAB,ABG_t$, elevated to degree seven. The tested numerator at
this index is $w\cdot(dz-ap_0-bp_1)$, and the displacement allowance is
$r d\|w\|(a+b)$. A common positive scale cancels. Each triangle uses
integer square-root bounds on $\|n_i\|$ at scale $2^{128}$ and directed
integer rounding, including signed middle coefficients. Products and
sums of intervals enclose the true coefficients. The printed checks
include corrupted-input controls. The joint witness is also checked
through the degree-one fixed-shape criterion in [mixture.py](mixture.py).

## 3. Why transfer can fail

Place zero at the solid centroid. Let $A_i,m_i,d_i$ denote true face
area, face centroid, and perpendicular support distance. Coning gives
$\sum_i A_i d_i m_i=0$ and consequently, for every $d>0$,

$$
 s=\frac{\sum_i A_i(d-d_i)m_i}{d\sum_i A_i}.
$$

The bound obtained by summing absolute norms can be compared with a
certified displacement radius about zero. A common $d_i$ makes both
centres coincide, but in this case the concentric insphere also touches
the relative interior of **every** face. Indeed its contact with one
support is strictly behind each distinct other support. This special
case cannot provide a mono-monostatic solid.

Polarization about the solid centroid exchanges stable and unstable
features for a *prescribed* origin. If $x$ is an equilibrium point, the
dual point $x/\|x\|^2$ lies in the dual exposed face by the supporting
inequality. The same argument in reverse gives the correspondence,
with strictness corresponding to relative interior on both sides.
The dimensions of paired faces sum to two. The new area centroid
need not be the prescribed origin.

| Source solid | Original solid $(S,H,U)$ | Same body, area | Polar about $g$, area |
|---|---|---|---|
| granaria, 112 facets | $(1,0,1)$ | $(30,88,60)$ | $U\ge65$ |
| Oceanswave, 188 facets | $(1,0,1)$ | $(67,125,60)$ | $U\ge101$ |

[polar.py](polar.py) replays the [source verification](models.py)
and reconstructs each solid's volume centroid by coning. Its exact
polar vertices are $n_i/(h_i-n_i\cdot g)$, with triangular faces given
by the original simple vertex triples. Rational boxes at scale $2^{128}$
enclose these vertices and the new area centroid $s^*$. A vertex $x$ is
counted only when $(x-s^*)\cdot(x-y)>0$ is certified for **every**
other vertex $y$. These are lower bounds, sufficient for counterexamples.
The result leaves open deliberate deformations after polarity.

## 4. Local methods, refinement and continuation

* Within one fixed fan the discrepancy $W=s-g$ is analytic in admissible
  positive supports. Use coordinates on the support subspace defined
  by all required incidences. At a rank-three differential choose
  three independent derivative columns,
  hold the others fixed and apply the inverse function theorem. This
  yields an open set of discrepancies while preserving strict solid
  classification. Translate back by the change of $g$ for exact volume
  centring. Translation alone has zero derivative on $W$ and scaling
  merely scales $W$. Rank is a genuine assumption. For instance, with
  the six axis-aligned box normals every support change within the fan
  gives another box with $W=0$. A rank test alone gives no bound on
  how far the discrepancy can move before a wall is hit.
* [Asymmetric cuts](TRUNCATIONS.md) supply local surjectivity without
  that rank assumption and an explicit matching condition. Arbitrary
  refinement can add critical features. Triangulating a planar facet
  without bending it changes neither mass nor equilibrium geometry.
  A limiting argument by Hausdorff approximation alone cannot rule out
  additional features, as the vanishing symmetric cube cut illustrates.
* A shadow system of finitely many points moves point $i$ as
  $v_i+t\lambda_i u$ for a common direction $u$. For this definition
  see [M. Meyer and S. Reisner, §1, p. 2](https://arxiv.org/pdf/math/0606305v2#page=2),
  who credit C. A. Rogers and G. C. Shephard, “Some extremal problems
  for convex bodies,” *Mathematika* **5** (1958), 93–102. This includes a
  one-vertex motion, generally non-affine as a deformation of the whole
  body. On a compact strict path of labelled simplicial polytopes one
  may approximate by a finite succession of one-vertex shadow systems.
  Strict support of each triangle off its labels and strict feature
  classification persist on an open set of coordinates and mixture
  parameters. A uniform neighbourhood of the compact path lies there.
  Subdivide until each subarc has smaller coordinate oscillation than
  this tolerance in the maximum norm. Replace an arc by moving one
  vertex at a time between its endpoints and interpolating the mixture
  parameter. Every intermediate configuration remains in the
  neighbourhood. This proves a conditional reduction to elementary
  motions. Nonsimplicial faces can split under an individual motion,
  so this argument is not used for the two simple witnesses.
* With a strict compact path, small simultaneous perturbations of the
  two support vectors and the common ordered normals also work in
  the simple case. The finitely many triple determinants, off-triple
  slacks, and selected tests vary continuously with a positive minimum
  margin. In particular the path criterion defines a nonempty open
  family of transfers. It does not establish connectedness of the
  space of strict realizations.

## 5. Origin of the data

The plane directions come from [tarnhold](https://github.com/lefttosolve2/open-math-agents/pull/218494).
See the [source revisions, changes and licences](../THIRD_PARTY_LICENSES.md)
for this geometry and the granaria and Oceanswave examples.
For Theorem 2 the starting vectors $z_i$ describe a volume-centred refit.
With the final integer normals $n_i$ the refit rounds
$\|n_i\|/\|z_i\|$ to integer offsets. Testing a straight line to the
prior large shell then suggested the path certificate.

For Theorem 1 we sought a common geometry by minimizing
$\|s\|^2+\|g\|^2$ at fixed normal directions. At the volume-centred seed
select the strongest blocking endpoint or side at each nonroot vertex
or face. With unit directions the signed blocking scores relative to zero
and signed edge lengths are linear in the unit-normal supports $h$,
giving a sparse matrix $Q$. Linearize both centroids using the
[derivatives](OFFSETS.md) and solve regularized least-squares subproblems
in $\Delta h$, bounding step sizes and retaining positive linear scores.
Fitting a common zero stalled. To allow distinct centres we used
two sets of score constraints

$$
 Q(h+\Delta h-U(c+D c\,\Delta h))\ge m,\qquad c\in\{g,s\},
$$

where $U$ has unit normals as rows. Lengths are translation invariant.
We used NumPy, SciPy and Clarabel for exploration, reducing steps to
$4\cdot10^{-5}$ to recover positive scores for both centres, then raising
the target margins in stages. The last refits used a $10^{-3}$ support
step limit, target $0.0014$ on blocking scores and $0.0001$ on edge
lengths. We rounded the resulting offsets on the stored integer normals.
Only these integer files enter verification. Neither centroid equality
for this geometry nor optimal robustness is asserted.
