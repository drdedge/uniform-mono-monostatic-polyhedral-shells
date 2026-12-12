# What the literature establishes for a uniform shell

**Assessment on 12 December 2026.** The uniform polyhedral 2-skeleton is
an established mathematical model. The construction under review gives
an explicit affirmative answer to the existence question in that model.
I found no earlier full result for this precise combination in the
sources examined. Priority for existence, for an explicit example and
for an exact certificate are three separate issues. **All three priority
questions remain open in this review.** The safe statement for a paper
is “We exhibit and certify a convex polyhedron with uniform surface
density and exactly one stable and one unstable equilibrium.”

## What would count as prior work?

Look for a full-dimensional convex polyhedron in Euclidean three-space.
Its centre must equal the area-weighted mean of the facet centroids.
A strict example needs one supporting facet foot in its relative
interior, one supporting vertex with radial direction interior to the
normal cone, and no other equilibria. A theorem proving existence could
precede an explicit witness. An explicit example could precede rigorous
verification. An example reported under a different mass law would
also be relevant if its geometry already had the shell property.
This review does not reclassify all known solids.

Terms overlap. “Monostatic” has been used for having one stable
position, or for having one stable **or** one unstable position.
“Unistable” and “monostable” often fix only the stable count.
“Mono-monostatic”, “monomonostatic”, “discrete Gömböc”, “one stable
and one unstable”, “two equilibria” and “class (1,1)” are useful
leads. A *polyhedral* 2-skeleton in three dimensions carries area
measure, whereas a polygonal 2-skeleton is a filled planar figure.
Equal masses at facet centres generally give the wrong weights.
A “dual 0-skeleton” in Bozóki et al. has balance equations on face
vectors. The geometric dual of a point-mass example comes with no
automatic area moment identity. “Uniform shell” can also mean a solid
layer of finite thickness, a smooth body, a flexible structure studied
for buckling or a model of an animal.

## Primary sources and scope

Section and theorem numbers below refer to the linked versions. A
preprint, a repository deposit and a peer-reviewed publication have
different evidentiary status. These citations establish what each
source claims. They are not independent recertifications of its data.

* **Early problem and terminology.** Conway and Guy,
  [*Stability of Polyhedra*](https://doi.org/10.1137/1008075)
  (1966), and the [1969 solutions](https://doi.org/10.1137/1011014)
  are the classical one-stable-face line of inquiry. For these items I
  checked bibliographic records and used the account in
  [Lángi, §1](https://arxiv.org/pdf/2008.02090v3).
  The abstract of [Reshetov (2014)](https://doi.org/10.1142/S0218195914500022)
  defines “unistable” by the stable faces. Schettini Gherardini,
  [§6](https://arxiv.org/pdf/2609.07827v1), reports $(1,1,2)$ for a
  dyadic realisation of this 14-face solid.
* **The two-critical-point problem.** Várkonyi and Domokos,
  [*Static Equilibria of Rigid Bodies*](https://doi.org/10.1007/s00332-005-0691-8)
  and [*Mono-monostatic bodies*](https://doi.org/10.1007/BF02984701)
  (2006), are the background on homogeneous bodies and Arnold’s
  question. I checked publication records and the account in Lángi,
  p. 3. The step from a convex body to an appropriate polyhedron is
  substantive. Arbitrarily fine sampling need not preserve counts.
* **An early density distinction.** Domokos, Kovács, Lángi, Regős and
  Varga, [*Balancing polyhedra*](https://arxiv.org/pdf/1810.05382v3),
  Theorems 2–4 and §5.3, explicitly discuss which bounds extend to
  inhomogeneous bodies. Theorem 2 concerns $S,U\ge 2$. The paper's
  monostatic bounds do not give the shell example.
* **The model itself.** Bozóki, Domokos, Kovács and Regős,
  [preprint §§1.2 and 3.3, Fig. 2(c), Def. 9](https://arxiv.org/pdf/2103.12769v1),
  published under a
  [revised title](https://doi.org/10.1016/j.ijsolstr.2021.111276),
  explicitly include uniform 2-skeletons. The shadowing tests in
  Theorems 2–3 are independent of the mass distribution once a centre
  is specified. Theorem 1 uses equal point masses. Domokos and
  Kovács, [Defs. 1–2, Theorem 1, §§4.1–4.3](https://arxiv.org/pdf/2103.13727v4),
  [published 2023](https://doi.org/10.1080/00029890.2023.2241336),
  define the four mass laws, report a 21-point upper bound for 0-skeletons,
  extend mechanical complexity to skeletons, and analyse an obstruction
  for homogeneous solids. Their equation (12) integrates a volume
  moment. Neither the construction nor this integral proves the
  corresponding assertion for the surface centroid.
* **Bounds that apply and bounds that need new arguments.** Almádi,
  Dawson, Domokos and Regős,
  [*On Equilibria of Tetrahedra*, Theorem 2](https://arxiv.org/pdf/2304.06984v1),
  rule out a tetrahedron admitting both kinds of weighting even
  separately. Thus a mono-monostatic shell needs at least five
  vertices and at least five facets. This is only a baseline.
  Papp, Regős, Domokos and Bozóki,
  [Theorems 3–4](https://arxiv.org/pdf/2302.04252v2), establish
  the sharp 11-vertex threshold for mono-unstable 0-skeletons.
  Area density does not give the equal-weight constraints in that
  proof.
* **Volume existence and certificates.** Lángi,
  [Theorem 2, discussion on p. 3 and definition in §2](https://arxiv.org/pdf/2008.02090v3),
  [published 2022](https://doi.org/10.1112/blms.12579), proves
  existence for homogeneous polyhedra by an approximation theorem.
  The defining integral uses three-dimensional Lebesgue measure.
  Schettini Gherardini, [Theorem 1.1 and §4.4](https://arxiv.org/pdf/2609.07827v1),
  gives a 56,946-facet example with a tetrahedral volume calculation.
  Recent deposited examples include Humeniuk's
  [C622 record](https://doi.org/10.5281/zenodo.23313944) with
  137 facets and Dr.Jo's [114-facet record](https://doi.org/10.5281/zenodo.25061767).
  Both deposit descriptions explicitly use volume centroids.
* **Point masses and wire.** Duncan,
  [*A fourteen-point Gömböc and a mono-monostatic wire frame*](https://doi.org/10.5281/zenodo.24489757),
  deposited 24 November 2026, Theorem 1, §§3–4 and Appendix A,
  gives integer 14-point and 24-vertex wire constructions.
  The paper offers a close methodological precedent for using
  rigorous square-root enclosures and numerical centroid continuation.
  Its continuous measure is edge length.
* **Other uses of “shell” and “hollow”.** The English summary of
  [Domokos et al., project T72146](https://real.mtak.hu/12187/1/72146_ZJ1.pdf)
  describes “monostatic shells” in turtles. This is a biological
  self-righting context. A search hit for “shell” in the preprint
  [*Fourteen Vertices Suffice*](https://doi.org/10.33774/coe-2026-kn3xb)
  likewise includes turtle shells. Its polyhedral verification uses
  a volume integral. Physical constructions in
  [*Building a monostable tetrahedron*](https://arxiv.org/pdf/2506.19244)
  and [*Building monostable Platonic solids*](https://arxiv.org/pdf/2612.06550)
  exploit nonuniform materials.

## Search record and limits

I queried arXiv, OpenAlex, Crossref and Zenodo, followed references
including the [Lángi–Várkonyi survey](https://arxiv.org/pdf/2407.19177)
and checked the cited sections of the open papers. The following
reproducible search leads indicate the coverage. Search services,
rankings and counts change.

| Index and query | Observation in this review |
|---|---|
| [arXiv metadata, exact phrase “mono-monostatic”](https://export.arxiv.org/api/query?search_query=all%3A%22mono-monostatic%22&start=0&max_results=80) | 10 records, including the point-mass papers and the explicit volume construction |
| [OpenAlex, “monostatic” and “2-skeleton”](https://api.openalex.org/works?per_page=50&search=%22monostatic%22%20%222-skeleton%22) | Two matches, the two papers explicitly defining the model above |
| [OpenAlex, “mono-monostatic” and “shell”](https://api.openalex.org/works?per_page=50&search=%22mono-monostatic%22%20%22shell%22) | Nine results including unrelated shell references |
| [Zenodo, “mono-monostatic”](https://zenodo.org/api/records?size=25&q=%22mono-monostatic%22) | 11 records, including the wire, point and solid results |
| [Crossref, “mono-monostatic”](https://api.crossref.org/works?rows=25&query.bibliographic=%22mono-monostatic%22) | Broad matches, many in radar. Mainly useful for confirming identifiers |

Additional searches combined “Gömböc” or “polyhedron” with “hollow”,
“thin shell”, “uniform shell”, “surface density” or “2-skeleton”,
and paired “monostatic” with “homogeneous shell” or “surface centroid”.
I also tried “unistable”, “monomonostatic”, “polyhedral skeleton”,
“monostatische Polyeder” with “Schale”, and public GitHub issue searches
for combinations with “2-skeleton”, “shell” or “surface centroid”.
The seed attribution comes directly from the
[upstream code header](https://github.com/lefttosolve2/open-math-agents/blob/e8b7db65ae880350e52b1772d372d463ba6b4c7d/evidence/physics/fewest-faces-homogeneous-mono-monostatic-polyhedron/Interne52105110-1/run.py).

Only the first ranked pages were screened for broad queries, at most
50 OpenAlex records or 25 Crossref or Zenodo records per query.
Several follow-up OpenAlex searches hit rate limits. One Crossref
query for “homogeneous shell” with “monostatic” returned no usable
response. Incomplete and failed queries have no negative evidentiary
weight. Full-text coverage, non-English terminology, unpublished work,
older theses and recent unindexed deposits remain potential gaps.
No systematic MathSciNet or zbMATH review or author correspondence
was undertaken. An assertion of historical firstness would need more
evidence than these searches provide.

## Robustness and centroid correction

Domokos and Lángi, [Definition 3 and §5](https://arxiv.org/abs/1301.4031v1)
([published article](https://doi.org/10.1112/S0025579313000181)), study
internal robustness by moving the centre. Their three-dimensional
normalisation uses the square root of surface area. Here the length scale is
the nominal diameter, and the second model perturbs all labelled vertices
and recomputes the entire surface measure. Lángi's
[§4.1](https://arxiv.org/abs/2008.02090v3) gives a precedent for local
volume-moment control. The [vertex cuts](../transfer/TRUNCATIONS.md) act
on the difference of the surface and volume centroids.
