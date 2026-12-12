# Robustness when every support plane can move

This proves [Theorem 3](README.md). Let $P$ be the simultaneous witness
from [joint.txt](joint.txt). We hold normal directions fixed throughout.
An error of size $\epsilon$ means the inequalities with integer normals
become

$$
 n_i\cdot x\le h_i+\|n_i\|\delta_i,\qquad
 |\delta_i|\le\epsilon.
$$

The $\delta_i$ can have arbitrary signs and correlations. The proof
recomputes the body and its two actual uniform centroids.

## Incidence threshold

At a triple $T=(i,j,k)$ of positive orientation let
$D=\det(n_i,n_j,n_k)>0$, $C_i=n_j\times n_k$ and cyclically. The
corresponding vertex is $p/D$ with $p=\sum_{i\in T}C_i h_i$. Its motion
has norm at most $K_T\epsilon$ where

$$
 K_T=\frac{\sum_{i\in T}\|C_i\|\|n_i\|}{D}.
$$

For a neighbouring triple let $m$ be the opposite plane, outside $T$.
The infimum error to erase its strict slack at the vertex is exactly

$$
 r_{Tm}=\frac{D h_m-n_m\cdot p}
 {D\|n_m\|+\sum_{i\in T}|n_m\cdot C_i|\,\|n_i\|}.
$$

Indeed the slack is affine and independent errors can each take
the minimizing sign. The fan argument of [the path proof](README.md)
requires precisely these strict local inequalities, with unchanged
normals. At the minimum one can make an adjacent pair of vertices
coincide by saturating a wall, with every wall still weakly convex.
The incident triples stay independent. This proves sharpness **for
incidence**, regardless of the ensuing equilibrium counts.

[offsets.py](offsets.py) bounds the norms by integer square roots with
denominator $2^{128}$. It checks $K_T<12000$ and gives

$$
 10030273\cdot10^{-15}<\min_{T,m} r_{Tm}
 <10030274\cdot10^{-15}.
$$

One upper witness is triple number 15863 against plane 8100. As long
as the lower bound is respected, the entire path obtained by scaling
the errors from zero stays in the same fan. The input supports have
perpendicular distances above $3/4$ and vertex radii below $9/8$,
so along the path $P$ contains the ball of radius $r=1/2$ and is
contained in the ball of radius $R=3/2$, both concentric at zero.

## The two moving centroids

Here $A,B$ are the actual surface area and volume and $H_i=h_i/\|n_i\|$
are unit-normal support heights. Write $u_i=n_i/\|n_i\|$. For a shared
edge let $L_{ij}$ be its length, $m_{ij}$ its midpoint, and
$\theta_{ij}\in(0,\pi)$ the angle between the two outward normals.
Let $A_i,f_i$ denote the face area and centroid. With partial derivatives
in $H_i$ we have

$$
 \partial_i B=A_i,\qquad \partial_i (Bg)=A_i f_i,
$$

$$
 \partial_i A=\sum_j L_{ij}\tan(\theta_{ij}/2),\qquad
 \partial_i(As)=A_i u_i+
 \sum_j L_{ij}\tan(\theta_{ij}/2)m_{ij}.
$$

For volume these follow from the slab swept out by facet $i$.
For area, translate this facet by $u_i\,dH_i$. Its edge with $j$
adds a strip of signed width $-\cot(\theta_{ij})\,dH_i$ on the
translated facet and $\csc(\theta_{ij})\,dH_i$ on its neighbour,
by resolving each normal perpendicular to the edge. To first order
these strips have first moment equal to area times the old midpoint,
and the original face translates its moment by $A_i u_i\,dH_i$.
The corner corrections are quadratic. This proves the formulas and
$\partial_i A>0$.

Scaling all heights scales area quadratically and volume cubically.
Thus $\sum_i H_i\partial_i A=2A$ and
$\sum_i H_i\partial_i B=3B$. Since $H_i\ge r$, summing the absolute
changes of the centroid quotients along the straight error path gives

$$
 \|\dot s\|\le \epsilon\left(1+\frac{4R}{r}\right)
 =13\epsilon,\qquad
 \|\dot g\|\le\epsilon\frac{6R}{r}=18\epsilon.
$$

Here each midpoint or facet centroid differs from either centroid by
at most $2R$. Integrating for unit time bounds the motion of every
fixed mass-fraction mixture by $18\epsilon$.

The endpoint and inward unit directions of all tests remain fixed.
Each signed distance therefore changes by at most
$(12000+18)\epsilon$. This is less than $0.00032$ on the certified
range. Subtracting this allowance from the $0.00132$ of Theorem 1
leaves a full $0.001$ for centre displacement, including the interior
test. This proves the result. If actual constant bulk and surface
densities yield a different mixture fraction after deformation,
apply the same argument at that fraction, since the initial bound
is uniform in the fraction.

## A finite wall of uniform material

**Corollary.** In Theorem 1 the same external shape can carry uniform
*volume* density on a wall of any positive inward thickness up to
$1/1000$ in coordinate units, leaving the interior void. This covers
thickness $D/2250$ for diameter $D$. With the independent support
errors allowed in Theorem 3, thickness up to $9/10000$ still works.
Both statements allow an additional centre error of $4/10^5$. The
model keeps the exterior polyhedral and measures depth by Euclidean
distance to the exterior boundary. It is a statement about static
equilibria, without modelling fabrication at joints or elastic response.

Write $K$ for the exterior body, possibly with the stated support
errors. Let $K_z$ be the set of its points of depth at least $z$.
This is precisely the intersection with all unit-normal supports
decreased by $z$, since an inscribed ball must fit behind every plane.
The material occupies $K\setminus K_d$ for wall thickness $d$, up to a volume-null inner surface. Use
$A(z),s(z)$ for the area and surface centroid of $K_z$. The actual
centroid of the wall is

$$
 \frac{\int_0^d A(z)s(z)\,dz}{\int_0^d A(z)\,dz}.
$$

Indeed differentiate volume and first moment of $K_z$ by the slab
formula on each interval of constant incidence and integrate. This
also explains why a single subtraction of two close floating-point
volume centroids is unnecessary.

No fixed inner fan is required. Only finitely many changes can occur.
Each independent triple gives an affine candidate vertex and all its
slacks are affine, leaving finitely many sign events after ignoring
identities. On an interval of constant incidence the strip calculation
above applies directly to the common motion, even if more than three
planes concur. Corners still contribute only second-order corrections.
At transition values, the volumes, areas and their first moments are
continuous. In detail the polyhedra converge by the common positive
inner radius and scaling, and on each translated facet plane the
bounded polygons converge in their planar integrals by dominated
convergence. The other inequalities change continuously and equality
holds only on finitely many lines or for redundant parallel supports.
Here distinct normal rays and the inner ball rule out coincident planes.

For $0\le z\le1/1000$ all $K_z$ have inner radius at least $0.888$
and outer radius at most $1.126$ about zero. This uses the stronger
nominal bounds $0.89$ and $9/8$ checked by [offsets.py](offsets.py),
the vertex sensitivity estimate for the exterior, and nesting.
[homotopy.py](homotopy.py) checks the nominal surface centroid norm
below $0.001$. Hence $\|s(0)\|<0.001001$ even with the support errors.

For the common inward motion the face translation terms in the moment
derivative cancel by $\sum_i A_i u_i=0$. The signed strip weights are
all nonpositive, so $A(z)$ is nonincreasing. The total unsigned strip
weight is at most $2A(z)/0.888$ as above. Equivalently, the sum of
the nonnegative strip coefficients times the respective support
heights is $2A(z)$, by applying the same strip calculation to homothetic
expansion. It follows on each regular interval that

$$
 \|s'(z)\|\le \frac{2(1.126+\|s(z)\|)}{0.888}.
$$

First bound $\|s(z)\|$ by $1.126$, giving $\|s'\|<5.1$. Integration
then gives $\|s(z)\|<0.007$, improving the derivative bound to $2.56$.
The area-weighted mean depth is at most $d/2$ by pairing $z$ with
$d-z$. Thus replacing area mass by wall mass moves the centre by
at most $1.28d$. At $d=0.001$, adding $0.00004$ just uses the
nominal allowance of $0.00132$. With exterior support errors the
combined cost is below $0.000121+1.28(0.0009)+0.00004<0.00132$.
All feature exclusions and the two strict equilibria therefore persist.
