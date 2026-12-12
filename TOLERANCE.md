# How far can the vertices move?

Use the nominal diameter $D$. Replace every labelled vertex $p_i$ by
$p_i+u_i$, take the convex hull and **redistribute mass uniformly on its new
boundary**. Let $R$ be the infimum of $\max_i\|u_i\|/D$ for which this no
longer gives a full-dimensional shell with the strict signature $(1,0,1)$.
For the [control](proof/control.xyz),

$$
  2799227\,10^{-15}\ \le R < 2799228\,10^{-15}.
$$

The closed product of balls at the lower endpoint preserves even the
labelled face lattice and all the local signs. The upper example has the
same incidences but an extra saddle at $(31,33)$ and an extra unstable
vertex at 31. Thus even requiring unchanged incidence in the definition
of the adverse examples gives the same bracket. At a diameter of one
metre this amounts to about **2.8 nanometres** per vertex. It is a worst
case over simultaneous errors, with arbitrary directions and correlations.
No claim about random yield, rounding of edges, nonplanar faces, coatings,
uneven density, finite wall thickness or dynamic rolling follows.

## Two different radii

In the fixed-shape problem the mass centre is displaced while all vertices
remain fixed. The proof of the [control](proof/) tracks every sign.
For comparisons across shapes we can sometimes improve on the least
absolute signed distance. Each feature requires several affine forms
$L(g)=v\cdot(g-a)$ to be positive. At an active feature take the minimum
of $|L|/\|v\|$. At an inactive feature take the **maximum over its negative
tests**, since a single strictly negative test suffices to exclude it.
Take the minimum over features. A smaller displacement retains all
active features and excludes the others even if an irrelevant test vanishes.
The reader also checks clearance from the boundary. For an upper bound
it moves along the limiting normal, checks length and interiority and
reclassifies the perturbed centre. A failed search for an upper example
would not establish sharpness.

For moving vertices the tests become nonlinear, even before the change of
surface centroid. The following gives the detailed proof of
[bounds.py](scripts/bounds.py). All vector norms are Euclidean. All arithmetic
in replay uses integers. Multiplication of input coordinates by $10^{20}$
is just a similarity to keep roundoff bounds short. Write $D_+$ for
$1+\lfloor D\rfloor$ in these units. At proposed numerator $k$ use the
larger radius $r=\lceil kD_+/10^{15}\rceil$. All square roots in upper
bounds use the same floor-plus-one convention.

## Preserving the hull

Consider an outward triangle $abc$, $x=b-a$, $y=c-a$, $n=x\times y$,
$w=\|n\|$, $m=\lfloor w\rfloor$, $s=a+b+c$. Let $P$ bound its perimeter.
The linear part of the change in $n$ is the cyclic sum of
$u_a\times(b-c)$. The quadratic term is a cross product of two differences
of errors. Thus $B=Pr+4r^2$ bounds both $\|\Delta n\|$ and $|\Delta w|$.
Require $B<m$. For every other vertex $d$, put $z=d-a$. The strictly
positive gap $-n\cdot z$ must exceed one of the following bounds on its
variation.

* Direct expansion gives $D_+B+2r(m+1+B)$.
* The norms of the four vertex gradients of the determinant are the
  four opposite doubled triangle areas. Multiply their sum by $r$ and
  add $4r^2(\|x\|+\|y\|+\|z\|+2r)$, bounding every term in the
  trilinear expansion with at least two changed columns.

Consequently every original facet remains strictly supporting.
Their count $2V-4$ exhausts the triangulated boundary by Euler's formula.
The perturbed uniform surface centroid is interior because the surface
measure has positive mass away from every supporting plane.

## The moving centroid

Write $F$ for the number of triangles, $W=\sum m$, $q=\lfloor\sum ms/(3W)\rfloor$
componentwise. Replacing $w$ by $m$ discards less than $F$ total weight
from a convex combination of points of diameter at most $D$. Hence
$\|G-q\|\le E=2+\lceil FD_+/W\rceil$, including the last rounding.
Use $t=s-3q$. For the corner $a$ define

$$
 b_a=\left\lfloor\frac{(b-c)\times n}{m}\right\rfloor,
 \qquad C_a=2+\left\lceil\frac{\|b-c\|}{m}\right\rceil .
$$

The exact triangle weight gradient replaces $m$ by $w$ and drops
the floor. Its error is at most $C_a$ by $w-m<1$ and component rounding.
The norm identity

$$
 \Delta w-\frac{n\cdot\Delta n}{w}
 =\frac{\|\Delta n\|^2-(\Delta w)^2}{2w}
$$

shows that $\Delta w-\sum_{a\in T} b_a\cdot u_a$ has absolute value
at most $A_T=4r^2+B^2/(2m)+r\sum_{a\in T} C_a$.
Use outward rounding. Form one matrix per vertex,

$$
 J_a=\sum_{T\ni a}(t b_a^{\mathsf T}+mI).
$$

Let $M'$ be the new total doubled area and $g'$ the new centre. Expanding
$3M'(g'-q)=\sum_T(w+\Delta w)(t+\Delta s)$ gives

$$
 \left\|3M'(g'-q)-\sum_a J_a u_a\right\|\le
 L=3E(W+F)+\sum_T\big(\|t\| A_T+3r(1+B)\big).
$$

The last term bounds $(w-m+\Delta w)\Delta s$.
With $B_*=\sum_T B$ require $W>B_*$. Thus

$$
 h=\left\lceil\frac{L+r\sum_a\|J_a\|_F}{3(W-B_*)}\right\rceil
 \quad\text{bounds }\|g'-q\|,\qquad
 \left\|3W(g'-q)-\sum_a J_a u_a\right\|
 \le L_* = L+3h(F+B_*).
$$

Here the Frobenius norm bounds the operator norm. Grouping derivatives
at a vertex before taking norms retains cancellation across triangles.

## Preserving all equilibrium tests

For each cyclic ordering put $e=b-a$, $z=q-a$, $T=e\times z$.
Compare each absolute nominal test at $q$ to a **strictly smaller**
error bound. The change of either $e\cdot z$ or $T$ is bounded by
$C=2r\|z\|+(\|e\|+2r)(r+h)$, taking the perturbed $z$ from $g'$.
For a close endpoint use the finer bound

$$
 2r(r+h)+\frac{r\sum_i\|v_i\|+L_*\|e\|}{3W},
 \qquad v_i=J_i^\mathsf{T}e+
 3W\big([i=b]z-[i=a](z+e)\big).
$$

This follows by expanding the dot product to first order and charging
the product of the two increments separately. For the side test
$n\cdot T$ the gradients at $a,b,c,q$ respectively are

$$
 (b-c)\times T+(b-q)\times n,\quad
 (c-a)\times T+z\times n,\quad
 (a-b)\times T,\quad n\times e.
$$

Multiply the first three norms by $r$ and the last by $h$, sum, and
add $4r^2\|T\|+2r(r+h)(m+1)+BC$. These terms bound the two quadratic
cross products paired with unchanged factors and the full product of
increments. The tests cover both sides and both endpoints of every edge.

## Constructive upper bound

At $a=31,b=33$, use the same integer vectors $v_i$ above. For
$k=2799228$ take, componentwise,

$$
 u_i=\left\lfloor
 \frac{(1000k-1)D_+\,v_i}
 {1000\cdot10^{15}(1+\lfloor\|v_i\|\rfloor)}
 \right\rfloor.
$$

This is an exact, compact specification of a second integer input.
The derivative only suggests the directions. Replay checks all squared
lengths strictly against $(kD/10^{15})^2$, reconstructs the new hull,
and bounds its actual surface centroid and equilibrium signs afresh.
A second reader also checks the changed signature. Failure of a lower
bound test alone is never treated as an upper bound.
