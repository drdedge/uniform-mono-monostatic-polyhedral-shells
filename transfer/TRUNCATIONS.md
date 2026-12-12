# Correcting surface versus volume centroid by vertex cuts

This note gives a local theorem in three dimensions, including at vertices
of degree greater than three. It also gives a quantitative sufficient
condition for a solid to yield a shell with *exactly the same centre* after
a translation. The [simultaneous example](README.md) does not need the
condition and has distinct centres.

## Theorem

Let $P$ be a three-dimensional compact convex polytope with volume
centroid $g$, surface centroid $s$, and discrepancy $W(P)=s-g$. Assume
strict classification at $g$. At every feature, either all its defining
tests are positive, or at least one is strictly negative. The tests are
the facet inward signs, vertex endpoint signs, and all four signs for an
edge, as in the [path theorem](README.md).

**Local control.** In every Hausdorff neighbourhood of $P$ there are truncations,
one small asymmetric cut at each vertex, whose discrepancies fill a
neighbourhood of $W(P)$. Every such truncation in the construction
preserves the solid equilibrium counts, with a unique descendant for
each original equilibrium. After translation one can hold the volume
centroid exactly at $g$. The result also holds with a prescribed reference
centre close enough to $g$ in place of the moving centre in the
classification.

**Matching condition.** For any sizes satisfying the cut and sign
conditions below, if

$$
\|W(P)\| + E(\tau) \le \frac{\tau}{1-\tau}\rho ,
$$

a truncation exists with equal area and volume centroids and the original
solid equilibrium counts. In particular this transforms a strict
mono-monostatic solid satisfying the inequality into a mono-monostatic
uniform shell. If $V_0,E_0,F_0$ are the initial counts, the construction
with all vertices cut has $2E_0,3E_0,F_0+V_0$ vertices, edges and facets.
Every original edge survives shortened, with two new endpoints. Each
vertex adds one face and its degree in new edges.

## 1. Local geometry, including the unstable vertex

Use unit directions $e_j$ pointing away from a vertex $v$ along its
edges in cyclic order, and write $a=v-g$. Choose a unit vector $n_v$ in
the interior of the outer normal cone. The cut retains

$$
 n_v\cdot(x-v)\le -d_v.
$$

For small positive depth the cap vertices are $v+d_v q_j$ with
$q_j=e_j/(-n_v\cdot e_j)$. In fact the vertex figure is a convex polygon
whose adjacent rays share an old facet. Arrange for the numbers
$\alpha_j=a\cdot q_j$ to differ on every adjacent pair. The equality for
one pair excludes a plane of choices of $n_v$, unless both
$a\cdot e_j$ and $a\cdot e_{j+1}$ vanish. In that case $a$ is outward
normal to the shared facet because $g$ is interior. All incident
directions would give $a\cdot e_i\le0$, with some equalities. This is
forbidden by strict classification of $v$. Finitely many planes cannot
exhaust the cone interior.

The following tests are uniform for small depths and centres $c$ close
to $g$.

* The functional $a\cdot q$ on the cap polygon has a unique maximizer
  $q_m$. Every other vertex has a strictly ascending neighbour by
  convexity. The projections of $v+d_v q_j-c$ onto the two oriented cap
  directions retain their limiting signs. Thus only the descendant at
  $q_m$ could be unstable. At that point the remaining outward edge
  direction from the new vertex along the old edge is $e_m$. If the old
  vertex was unstable, all $\alpha_j<0$ and that endpoint is unstable.
  Otherwise $\alpha_m>0$ and it is blocked. This uses the whole polygon,
  regardless of the original vertex degree.
* On every new edge the endpoint derivatives in one consistent direction
  have the same strict sign. The perpendicular foot is outside the edge.
  On the cap face the projected centre stays away from $v$ as $d_v$
  tends to zero since the component of $a$ perpendicular to $n_v$ is
  nonzero. Consequently no cap is stable.
* Old edge lines and the two incident facet planes persist. A strictly
  excluded old edge retains a negative test. An active one retains its
  foot and open normal-cone test in the sense that these conditions stay
  strict. An excluded old facet keeps its excluding side. The projection
  on a stable facet remains interior, away from all cuts.

For clarity, these smallness requirements can be checked without an
unknown continuity constant. Let $D_v$ bound $d_v$ and put
$R_v=D_v\max_j\|q_j\|$. Require depths below every positive
$n_v\cdot(v-w)$ for other vertices $w$, and balls of radii $R_v$ about
distinct vertices disjoint. The removed pieces lie in those balls by
convexity. For a centre error bound $\eta$, require $\eta$ below the
distance to each supporting plane. For old facets and edges retain each
needed positive test or one negative witness with unit direction,
using absolute margin greater than $\eta+\max_v R_v$. This covers movement
of an endpoint as well. Also keep the original stable projections at
distance greater than $R_v+\eta$ from each old vertex $v$. For each new
edge direction $u=(q_{j+1}-q_j)/\|q_{j+1}-q_j\|$, and for $u=e_m$,
require $|a\cdot u|>R_v+\eta$. Require the norm of the tangential
component of $a$ on the cap plane to exceed $R_v+\eta$. The projection
moves tangentially by at most $\eta$ from the limiting projection. All
the required lower bounds are positive before the cuts. In §2 we take
$\eta$ to be a bound on the volume centroid shift.

## 2. Quantitative moment correction

Let $A,B$ be the surface area and volume, with first moments $As,Bg$.
Compute once in the tangent cone at each vertex, with apex as local origin
and depth one. Write $c_v$ for area removed from the sides minus area of
the cap, $b_v$ for the cap first moment minus the removed side first
moment, $k_v$ for removed volume and $u_v$ for the first moment of that
removed volume, both measured in the same local coordinates. Then
$c_v>0$. The vector sum of oriented face areas of the removed pyramid is
zero, and its side normals are not parallel, giving strict triangle
inequality. The scaled pieces are exactly similar at all admissible depths.
Consequently, for the new centres,

$$
 s'-s=\frac{\sum_v[c_v d_v^2(s-v)+b_vd_v^3]}
                 {A-\sum_v c_vd_v^2},\qquad
 g'-g=\frac{\sum_v[k_v d_v^3(g-v)-u_vd_v^4]}
                 {B-\sum_v k_vd_v^3}.
$$

Choose $0<\rho<\operatorname{dist}(s,\partial P)$. For $\|z\|\le\rho$
write $s-z=\sum_v\lambda_v(z)v$ with continuous positive barycentric
weights summing to one. For example, triangulate $P$ using its vertices
and use its continuous piecewise affine nodal weights. To make them
positive, first evaluate at $s-z/(1-\epsilon)$ for sufficiently small
$\epsilon>0$, then mix in weight $\epsilon$ of a fixed strictly positive
representation of $s$. Such a representation exists by interiority,
by mixing in a small multiple of the vertex average.

For $0<\tau<1$ use

$$
 D_v=\sqrt{\tau A/c_v},\qquad d_v=D_v\sqrt{\lambda_v(z)}.
$$

Require $B>\sum_v k_vD_v^3$ and the geometric conditions of §1, using

$$
 \eta=\frac{\sum_v(k_vD_v^3\|g-v\|+\|u_v\|D_v^4)}
                 {B-\sum_v k_vD_v^3},\qquad
 E(\tau)=\eta+\frac{\sum_v\|b_v\|D_v^3}{A(1-\tau)} .
$$

The formulas give

$$
 W(P')=W(P)+Kz+e(z),\qquad K=\tau/(1-\tau),\qquad
 \|e(z)\|\le E(\tau).
$$

For any desired change $y$ with $\|y\|+E(\tau)\le K\rho$, the map
$z\mapsto(y-e(z))/K$ is a continuous self-map of the closed ball.
Brouwer's fixed point theorem gives the desired discrepancy. Since
$E(\tau)=O(\tau^{3/2})$ and $K\rho$ is of order $\tau$, local control
follows. Translation by $g-g'$ keeps the old centre fixed and leaves the
discrepancy unchanged. Setting $y=-W(P)$ proves the matching condition.
This argument supplies no positive lower bound on the allowable
$\tau$ uniform over solids. Iterating local control need not reach zero.

## 3. Two obstructions

**A symmetric cut can fail.** In the cube $[-1,1]^3$ truncate $(1,1,1)$
by $x+y+z\le3-d$ for $0<d<1$. Permutation symmetry puts both centroids
on the diagonal. Its projection onto the cap is the cap centroid, so the
cut adds a stable face. The three cap vertices are all unstable for
sufficiently small $d$. For example, at $(1-d,1,1)$ the radial product
along the surviving old edge is negative and along each outgoing cap edge
is $-d^2$ with unnormalized directions. This excludes arbitrary symmetric
refinement and explains the genericity condition at an unstable vertex.

**Strictness matters.** Take vertices $p=(x,0,0)$, $q=(1,0,0)$,
$r=(0,1,-2)$, $t=(-1,-1,-2)$. The volume centroid is $(x/4,0,-1)$.
At $x=0$ the radial product against $q-p$ at $p$ vanishes, with the
other two strictly negative. Its value $3x(1-x)/4$ switches sign, so the
vertex loses strict instability across the event. Continuity of the
centroid alone cannot protect equilibrium labels.
