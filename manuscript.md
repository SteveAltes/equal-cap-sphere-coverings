# Improved equal-cap coverings of the two-sphere at 157 point counts

[Executive summary](Executive-summary.md) · [Theorem table](results.csv) · [Proof package](Equal-Cap-Sphere-Coverings-Review.zip?raw=1) · [Verification guide](REPRODUCIBILITY.md) · [Self-review](referee-report.md)

Research direction: Steve Altes and Remy Altes. Mathematical research, algorithms, implementation, computations, proofs, exposition and initial review: Perplexity Computer. Working manuscript, 19 December 2026. No independent review.

## Abstract

We exhibit 11 rational configurations and 149 rotationally icosahedral configurations of points on the unit sphere. The 11 unrestricted sets and 146 of the symmetric sets require smaller caps than every entry at their respective counts in the corresponding Hardin–Sloane–Smith covering tables. We give direct witnesses of noncoverage for all 180 previous configurations being compared. At a field radius of 1.49°, the constructions and a classical lower bound place the minimum number of caps between 7,153 and 7,262, inclusive. At a common radius of 1.4497°, a configuration of 7,652 centers covers the entire sphere while the archived configuration of 7,682 centers misses a direction. The upper bounds are computer-assisted proofs for fixed data, not claims of optimality or historical priority.

MSC 2020: 52C17, 52B10, 65G20. Keywords: spherical covering, equal caps, convex hull, icosahedral group, computational certificates, telescope tiling.

## Problem and prior work

Let $S^2=\lbrace x\in\mathbb R^3:\Vert x\Vert _2=1\rbrace$. Write $d(x,y)=\arccos(x\cdot y)$ for angular distance and $C(p,r)=\lbrace x\in S^2:d(x,p)\le r\rbrace$. We use radians in formulas unless a degree sign or an explicit conversion is given. For a set $P$ of $n$ distinct centers define

```math
\rho(P)=\max_{x\in S^2}\min_{p\in P} d(x,p),\qquad R_n=\inf_{|P|=n}\rho(P),\qquad M(r)=\min\lbrace n:R_n\le r\rbrace .
```

Here $n$ is a positive integer and $0\lt r\le\pi$. Compactness gives a finite cover for every positive radius. The maximum exists by continuity and compactness. Minimizing over ordered $n$-tuples also attains the infimum, and duplicate centers can be replaced by new directions without worsening the radius. Write $R_n^I$ for the infimum over sets invariant under the 60 proper rotations of an icosahedron. We require no reflections, prescribed mesh, antipodal constraint or separation. Covering minimizes the worst distance to a center, unlike packing, which maximizes the smallest distance between centers.

The comparison targets are the unrestricted and icosahedral covering tables of R. H. Hardin, N. J. A. Sloane and W. D. Smith (HSS), [maintained by H. Cohn](https://cohn.mit.edu/sloane/) and [archived at MIT](https://hdl.handle.net/1721.1/147004). The maintained page dates the basic unrestricted calculations to 1994 and the rotational calculations to 1994–2000, notes later updates, and rounds covering radii upward. We compare the coordinate files, not merely the upward-rounded text. We checked both tables again on 19 December 2026.

The [original HSS description](https://neilsloane.com/icosahedral.codes/) specifies rotational invariance. The table indices $(i,j)$ describe a further mesh structure with $n=2+10(i^2+ij+j^2)$. We vary this structure. A smaller radius in the symmetry class is not a solution of the optimization problem on a prescribed mesh.

The covering formulation is classical. Compare [Tarnai and Wenninger on geodesic domes](https://www.iri.upc.edu/people/ros/StructuralTopology/ST16/st16-04-a1-ocr.pdf), [Rathbun on algebraic small configurations](https://arxiv.org/html/2008.04441) and [Minimal dispersion on the sphere](https://arxiv.org/html/2505.10929v2) for connections to empty caps and polytopes. Five- and seven-neighbor defects are not new either. [Wales, McKay and Altschuler](https://link.aps.org/doi/10.1103/PhysRevB.79.224115) describe rosettes, including 12-rosette configurations with rotational symmetry at $n=1632$ and 1902, for the different Thomson energy objective. [Roshal et al.](https://arxiv.org/pdf/1401.0370) discuss removing lattice sites near icosahedral vertices. Our claim concerns the specific covering radii and comparisons, not priority for these ideas.

## Finite theorem

Let $U_n$ denote the exact rational in degrees in column `new_strict_upper_deg` of [the theorem table](results.csv) at count $n$. Let $\mathcal S$ be the set of 11 counts in the first table below. Let $\mathcal I$ be the set of 146 counts in rows of `results.csv` labeled `icosahedral` with a positive previous-layout count, and $\mathcal A=\lbrace 7262,7652,7662\rbrace$. The CSV and [data supplement](Equal-Cap-Sphere-Coverings-Review.zip?raw=1) constitute the finite numerical appendix. The directories `cases` and `rotations` specify the new centers. The old sets are in `cases` and `previous`.

**Theorem.** For every $n\in\mathcal S\cup\mathcal I\cup\mathcal A$ the specified $P_n$ has $n$ distinct unit directions, and

```math
(U_n-10^{-9})^\circ \lt \rho(P_n) \lt U_n^\circ .
```

For $n\in\mathcal I\cup\mathcal A$, $P_n$ is invariant under the icosahedral rotation group. Its triangular hull has 72 vertices of degree five, 60 of degree seven and all others of degree six. At each $n\in\mathcal S\cup\mathcal I$, every corresponding archived configuration $Q$ in the stated category satisfies $\rho(Q)\gt L_n^\circ\gt U_n^\circ$, where $L_n$ is `old_strict_lower_deg`. Consequently these are strict improvements of explicit upper bounds for $R_n$ or $R_n^I$, not lower bounds for the optima.

| Centers | Previous radius strictly above | New radius strictly below | Gain strictly above |
|---:|---:|---:|---:|
|85|14.045261787°|14.037532702°|0.007729085°|
|87|13.884970256°|13.878999314°|0.005970942°|
|93|13.425822591°|13.424354398°|0.001468193°|
|95|13.285809688°|13.283536973°|0.002272715°|
|100|12.936097274°|12.933602906°|0.002494368°|
|102|12.806548041°|12.801581536°|0.004966505°|
|106|12.558070478°|12.551008396°|0.007062082°|
|115|12.050931161°|12.049955729°|0.000975432°|
|116|11.988643466°|11.986415371°|0.002228095°|
|120|11.786648642°|11.786384438°|0.000264204°|
|127|11.453523062°|11.453506793°|0.000016269°|

Selected rotational cases follow. The empty comparison entries identify additional designs, not putative records. The 146 matched counts include all 37 distinct counts at or above 7,682 in the [rotational covering table](https://cohn.mit.edu/sloane/), including the 36 counts $30m^2+2$, $16\le m\le51$.

| Centers | Previous radius strictly above | New radius strictly below | Source grid, cut length |
|---:|---:|---:|---:|
|1,572|3.218586200°|3.213671803°|(11,3), 1|
|2,412|2.595513300°|2.587411265°|(11,7), 1|
|3,272|2.226705300°|2.218944693°|(12,9), 1|
|7,262| |1.489005006°|(24,6), 5|
|7,652| |1.449627086°|(19,13), 2|
|7,662| |1.448299725°|(20,12), 3|
|7,682|1.449774500°|1.448186191°|(22,10), 6|
|8,192|1.403881900°|1.400643132°|(21,12), 3|
|18,752|0.927517500°|0.925159163°|(31,19), 6|
|78,032|0.454517600°|0.453947623°|(57,45), 6|

## Proof by supporting planes

### Reduction of a continuum to finitely many tests

For a finite set $A\subset\mathbb R^3$ define its support $h_A(x)=\max_{a\in A}x\cdot a$. For unit centers, monotonicity of cosine on $[0,\pi]$ gives

```math
\cos\rho(P)=\min_{\Vert x\Vert =1} h_P(x).
```

Suppose the origin is interior to $K=\operatorname{conv} A$. The minimum support equals the largest radius of a ball centered at zero contained in $K$. Indeed each supporting half-space bounds this radius above, and their intersection is $K$ by convex separation. Equivalently, using the facet half-space representation of a full-dimensional polytope, for outward normals $u_T$ and positive offsets $b_T$ it equals $\min_T b_T/\Vert u_T\Vert$. These arguments use a centered ball, not the largest ball with an arbitrary center.

To prove completeness, verify $2n-4$ distinct nondegenerate triangles with exactly their three vertices in a supporting plane, every other input strictly behind it, and the origin strictly behind it. One triangle and a point strictly off its plane give dimension three. Each tested triangle is an entire facet. Euler’s formula $v-e+f=2$ and $3f\le 2e$ imply $f\le 2v-4\le2n-4$. Hence there are no other facets, all $n$ inputs are vertices, and all facet inequalities are strict at the origin. This justifies the interior hypothesis. No assumption about the optimizer’s triangulation or a Delaunay routine enters this deduction.

### Rational centers and reference decimals

In `cases/N/centers.txt` a row $(a,b,c,w)$ denotes $(a,b,c)/w$, with $w\gt 0$ and $a^2+b^2+c^2=w^2$. For each triangular facet, take the cross product of two difference vectors after clearing denominators with positive multipliers. Orient the resulting $u$ so $h=u\cdot(a,b,c)\gt 0$ at the first vertex. Check $h w_j\gt w\thinspace u\cdot(a_j,b_j,c_j)$ at every nonincident vertex and equality at the three incident vertices. The exact squared height is

```math
\frac{h^2}{w^2(u\cdot u)}.
```

`verify.py` takes the least such fraction. Old finite decimal triples $q_j$ are treated as rationals, not as exactly unit. If $e=\max_j|\Vert q_j\Vert ^2-1|$, an individual normalization moves a point by $|\Vert q_j\Vert -1|\le e$. The maximum of dot products in any unit direction changes by at most $e$, as does its minimum over directions. We therefore expand the support interval by $e$ before testing the old radius. This argument does not require the old triangulation to stay fixed under normalization.

### Exact rotations and their points

Put $s=\sqrt5,\thinspace \alpha=(s-1)/4,\thinspace \beta=(s+1)/4$. Use [the three HSS generators](https://cohn.mit.edu/sloane/):

```math
(x,y,z)\mapsto(-x,-y,z),\quad (x,y,z)\mapsto(y,z,x),
```

```math
(x,y,z)\mapsto(\alpha x-\beta y+z/2,\thinspace \beta x+y/2+\alpha z,\thinspace -x/2+\alpha y+\beta z).
```

`icosa.py` forms the closure by left multiplication starting at the identity. It represents each entry of four times a matrix by the integer pair $(a,b)$ for $a+bs$. Multiplication and division by four are checked exactly. The generator determinants are one. The program checks orthogonality, all products, order 60, and the orbit of $(2,1+s,0)$: the cyclic coordinate permutations of $(\pm2,\pm(1+s),0)$ up to common scale. These are regular icosahedron vertices. A rotation preserving this solid is determined by the image of a vertex and one of five adjacent vertices, giving at most 60. The computed group is therefore the entire proper rotation group.

Each seed triple denotes its normalized ray and all group images. The single integers 12, 20, 30 respectively denote the orbits of $(2,1+s,0),(1,1,1),(1,0,0)$. Every image of a fixed seed has equal length, so duplicates are exactly equal raw vectors. The code checks the orbit cardinalities and separates all resulting directions as described next. Multiplication of matrices permutes this set exactly. Accordingly a strict supporting triangle and its height transfer to every image. The program enumerates the set of distinct unordered image triples for each representative and verifies disjointness across representatives before counting. It does not assume every face orbit has size 60.

### Integer enclosures for irrational unit directions

Write $Y=A+B\sqrt5\ne0$ for an unnormalized image vector. Set $W=10^{30}, S=10^{80}, t=\lfloor\sqrt{5S^2}\rfloor,\thinspace y=SA+tB,\thinspace m=\lfloor\Vert y\Vert \rfloor$ and $b=\sum_i|B_i|$. Define an integer vector $P=\lfloor Wy/m\rfloor$ componentwise. Let $X=WY/\Vert Y\Vert$ be its exact target.

The program checks $m\gt W(2b+1)$. Since $\Vert y-SY\Vert \le b$ and $|\Vert SY\Vert -m|\lt b+1$, the triangle inequality after adding and subtracting $WSY/m$ gives

```math
\Vert P-X\Vert \lt \sqrt3 + W(2b+1)/m \lt 3.
```

The code verifies that no two proxies lie within distance six, considering all pairs whose first coordinates differ by at most six after sorting. This proves that distinct indices give distinct rays, including across different seeds.

For a candidate triangle use proxies $P_a,P_b,P_c$. Compute $u=(P_b-P_a)\times(P_c-P_a)$, $h=u\cdot P_a$, changing the sign of both if necessary to make $h\gt 0$. Let $u_{\ast}$ be the identically oriented expression using the exact vectors $X$, and let $h_{\ast}=u_{\ast}\cdot X_a$. The two exact edges have norm at most $2W$, and perturbations have norm less than six each. Bilinearity of the cross product bounds the normal error by $24W+36$, so the following looser integers suffice:

```math
E=24W+108,\qquad l=\lfloor\Vert u\Vert \rfloor,\qquad e=WE+3(l+1).
```

For any index $j$, $|u_{\ast}\cdot X_j-u\cdot P_j|\le e$ by Cauchy–Schwarz, splitting off the normal error first. This includes the defining vertex $a$. The checker requires $l\gt E,\thinspace h\gt 2e$, and $u\cdot P_j\lt h-2e$ for all nonincident indices. Hence $u_{\ast}$ is nonzero and the exact plane strictly supports the true set with positive height. Its distance from the origin on the unit scale lies in

```math
\left[\frac{h-e}{W(l+1+E)},\thinspace \frac{h+e}{W(l-E)}\right].
```

Taking minima of the respective endpoints over face orbits encloses the minimum support. Counting all image triples proves completeness by Euler’s inequality above. Since the number of incident faces at a vertex of a simplicial three-polytope equals its degree, a tally over these same triples proves the degree counts. The relation $72-60=12$ is a consistency check, not proof of the tally.

### Why spatial pruning cannot hide a violation

Put $c=h-2e\gt 0$. Every potentially offending proxy $P$ obeys $u\cdot P\ge c,\thinspace \Vert P\Vert \le W+3$. Expanding the square shows

```math
\left\Vert P-\frac{cu}{\Vert u\Vert ^2}\right\Vert ^2 \le (W+3)^2-\frac{c^2}{\Vert u\Vert ^2}.
```

The same is true of $P_a$. If four times the right side is less than the square of the box width, all such $P$ lie within one box width of $P_a$. Integer floor division on each axis therefore puts them in its box or one of 26 adjacent boxes, including for negative coordinates. Otherwise every point is tested. The option `--all-points` always uses the second branch.

### Angular endpoints and missed rays

Let $k$ denote an integer number of billionths of a degree. The arguments of cosine are $k\pi/(180\cdot10^9)$, between zero and $\pi/4$. The identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by the tangent double-angle and subtraction formulas: $\tan(4\arctan(1/5))=120/119$, and subtracting $\arctan(1/239)$ gives tangent one in the first quadrant. The alternating arctangent sums through indices 15 and 16 bound each angle. With the resulting rational bounds for $\pi$, evaluate the cosine polynomial through index 9 at the larger argument and through 10 at the smaller. Terms decrease in size, and cosine decreases on this interval. These rational numbers enclose the true cosine. If the support is above the upper cosine bound at $k$ and below the lower one at $k-1$, the claimed open angular interval follows. All squaring comparisons in the small checker use positive quantities.

Independently, for an old nonzero ray $p$ and an integer witness $v\ne0$, a nonpositive dot product already misses a cap of radius $r\lt 90^\circ$ around $p/\Vert p\Vert$. Otherwise it suffices to prove

```math
(p\cdot v)^2 \lt c_r^2(p\cdot p)(v\cdot v),\qquad 0\lt c_r\le\cos r.
```

`verify.py` checks this directly for every small reference point. `compare.py` expands every rotational reference seed under the exact matrices. The three special decimal markers in the archive denote the exact axes given above. The program also tests every rotation of each literal rounded marker. It rounds a lower cosine enclosure down to a multiple of $10^{-24}$ and checks the inequality in $\mathbb Q(\sqrt5)$. For an expression $a+b\sqrt5$ with opposite-sign terms, comparing $a^2$ with $5b^2$ after noting the signs is exact. Each of the 169 rotational reference files misses its specified witness at its own published radius minus $10^{-7}$ degrees. No claim of an exact old optimum is needed. In particular the witness for the 7,682-point reference is

```math
v=(-278458839545849,\thinspace 878023186625272,\thinspace -389276198125678).
```

### Finite evaluation

From a repository checkout, first run `python3 unpack.py` to restore the fixed inputs. Running `python3 audit.py` then verifies the supplied data using only integer and rational calculations. It checks 2,248 small new facets and 2,248 small old facets. For the 149 larger designs, 62,355 representative triangles give 3,738,220 distinct supporting facets at 1,869,408 points. The comparison phase checks 11 small and 169 large old configurations. It uses all indexed alternatives, computes per-count minima, tests strict inequalities, and reconstructs every CSV field. The successful evaluation and the preceding implications prove the finite theorem, subject to the ordinary trust assumptions for the included program and arithmetic implementation.

## Second proof of the new intervals

The second route does not need supporting planes, Euler’s formula, spatial pruning or the stored face lists. It uses a finite, oriented collection of triangular cones. Consider integer approximants $p_i$ to $D x_i$, with $x_i$ the exact unit centers, $D=10^{24}$ and $\Vert p_i-D x_i\Vert \lt 3$. For a nonzero raw vector $y$ representing $x_i$, the program checks $p_i\cdot y\gt 0$ and

```math
4D^2(p_i\cdot y)^2 \gt (\Vert p_i\Vert ^2+D^2-9)^2\Vert y\Vert ^2.
```

Both unsquared sides are positive, so expanding the distance proves the required error bound. This is a direct algebraic test, not the normalization estimate in the first proof.

The program `mesh_check.py` regenerates the rotation matrices from unit quaternions. Its 60 distinct matrices agree exactly with the first group as an unordered set. It obtains an untrusted set of trial triangles from SciPy, orients each to give positive determinant of its three vectors, and verifies that the total directed boundary is zero edge by edge.

**Closed-mesh lemma.** A nonempty finite collection of nondegenerate triangles with positive determinants and canceling oriented edges has cones that cover every direction. To see this, intersect each closed positive cone with $S^2$. Each is a spherical triangle contained in an open hemisphere. At every point in the relative interior of an edge, a triangle with the reverse directed edge exists. Positive determinants put their third vertices on opposite sides of the common great circle. Their union thus covers a neighborhood of that point. The union of all cones is closed and, off the finite set of vertex directions, also open. The sphere with finitely many points removed is connected, since paths can detour around isolated missing points. There are interior points, hence all nonvertex directions are covered, and closedness adds the vertices.

For any covered direction $x$, a convex combination $z=\sum\lambda_i p_i$ on some triangle is a positive multiple of $x$. Its norm is at least the distance $d_T$ of that triangle’s plane to the origin. Thus $\max_i x\cdot p_i\ge x\cdot z=\Vert z\Vert \ge d_T$, and $\max_i x\cdot x_i\ge(d_T-3)/D$. This proves the upper angular bound without asserting that the mesh is a convex hull. For the lower endpoint the code finds a plane normal $v$ and tests $\max_i p_i\cdot v/\Vert v\Vert +3\lt D\cos r_{\mathrm{lower}}$. Both angular inequalities are checked with outward-rounded 256-bit Arb balls. This second proof reproduced all 160 intervals over 3,740,468 cones.

For a third check on the small cases, `polar.cpp` verifies that four spanning directions have a strictly positive dependency, using alternating minors. This puts zero inside their tetrahedron and bounds the polar $\lbrace z:p_i\cdot z\le1\rbrace$. Its vertices occur among intersections of three independent active planes. The largest squared norm is attained at a vertex by convexity, and its reciprocal equals the squared centered inradius of the original hull by duality. The C++/GMP enumeration tests every triple by Cramer’s rule and all inequalities for feasibility. Over 2,113,846 triples it returned the same eleven exact fractions as the first proof.

## Construction and experiments

For small sets we start from an HSS layout, the [Cambridge Thomson seed at 85](https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/xyz/85.xyz), or a repulsion run. We change selected diagonals, smooth the mesh on the sphere and minimize a surrogate for the largest empty cap. At a facet of height $h_f$ the corresponding cap area fraction times $n$ is $n(1-h_f)/2$. The C++ optimizer minimizes a common ceiling for these values by an augmented Lagrangian and limited-memory quasi-Newton iteration. Small cases also use linearized height equalization. This suggests configurations but provides no local or global optimality guarantee.

With $Q=10^{15}$, round the two stereographic coordinates of a numerical unit point to integers $a,b$ after scaling by $Q$. Choose the hemisphere sign $\sigma$ of its final component. The exact new ray is stored as

```math
\frac{(2aQ,2bQ,\sigma(Q^2-a^2-b^2))}{Q^2+a^2+b^2}.
```

The numerator has squared norm equal to the denominator squared. The use of the nearer chart avoids division by a quantity near zero. Certification starts over on the resulting rationals.

For the larger sets, put a triangular lattice of index $i^2+ij+j^2$ on each icosahedral face, project radially and identify common boundary sites. From each of 12 fivefold sites remove $k$ successive vertices along each of its five straight lattice paths. At a sixfold site, “straight” means taking the neighbor opposite the incoming neighbor in cyclic order. Join the banks of each strip using a consistent diagonal choice, smooth, and optimize. The generator checks disjoint deletions, leaving

```math
n=2+10(i^2+ij+j^2-6k).
```

Group averaging followed by rounding of generic seed rays supplies exact invariance after the group is reapplied. For the 36 tested diagonal sizes, the recipe $(i,j,k)=(m+6,m-6,6)$ gives $30m^2+2$ with the negative turn choice. This is a finite list of successes, not an assertion for arbitrary $m$. A numerical attempt at 7,232 instead gave about 1.49094°, which does not meet the 1.49° target. It is no evidence of impossibility at that count.

`recipes.json`, `construct.py`, `make_icosa.py` and `relax.cpp` specify successful initializations, flips, step schedules, stopping tolerances and rounding. The [reproduction guide](REPRODUCIBILITY.md#recreate-the-searches) gives replay commands. Minor changes on rerunning floating-point optimization are expected. The archived integral data, not a reproducible last digit of an optimization run, define the theorem.

## Consequences for equal circular fields

The [Fejes Tóth covering inequality, stated as Theorem 1.1 by O. R. Musin](https://arxiv.org/html/1604.02776v6), applies to the unit two-sphere covered by $n$ congruent caps, exactly our setting. Each cap has area $2\pi(1-\cos r)$ by integration in polar angle. Comparing the covering density $n(1-\cos r)/2$ with the classical lower bound gives

```math
\cos r\le \frac{1}{\sqrt3}\cot\omega_n,\qquad \omega_n=\frac{n\pi}{6n-12}.
```

For $n\ge4$ the right side increases with $n$. A cover below 90° requires at least four points since the origin must lie in the three-dimensional interior of their hull. At 1.49° the inequality fails at 7,152 and is no longer violated at 7,153. For example, to prove failure, `audit.py` uses a rational lower bound $a$ on $\cos r$ and upper bound $b$ on $\cos\omega_n$ from the alternating series, and verifies $3a^2(1-b^2)\gt b^2$. Reversing the enclosures tests the adjacent count. Together with the new designs this proves

```math
7153\le M(1.49^\circ)\le7262,\qquad 7556\le M(1.4497746^\circ)\le7652.
```

The 7,262-center construction is at most 109 above the true optimum at 1.49°, hence less than 1.53% above it. The lower bound is not new. At 1.449774500° the 7,652-point construction has more than half an arcsecond of margin while the archived 7,682-point layout misses an explicit direction.

If each center moves through at most $\delta$, the covering radius increases by at most $\delta$, by the spherical triangle inequality applied to a previously nearest center. Interchanging the two layouts gives the corresponding lower bound. At any fixed direction the nearest-center distance obeys the same two-sided bound. No independence or randomness assumption on the moves is needed.

In particular, take the comparison radius of 1.4497°. At 7,652 centers the clearance exceeds $3600(1.4497-1.449627086)=0.2624904$ arcsecond. For the archived 7,682 centers the excess distance at the witness exceeds $3600(1.449774500-1.4497)=0.2682$ arcsecond. Both conclusions persist under arbitrary pointing errors of at most 0.26 arcsecond per center. We selected this comparison radius after computing the enclosures. The [local illustration](sky-detail.png) is not used in the proof.

For the separate 1.49° application, 7,262 caps tolerate 3.5 arcseconds of error each. With 100 images of full diameter 25.87°, the new layout tolerates 5 arcseconds each while the old one misses a direction even at perfect aim. The 100-image threshold is chosen after seeing the results, not a hardware specification.

The [SDSS Legacy documentation](https://www.sdss3.org/dr10/algorithms/legacy_tiling.php) specifies a 1.49° radius. [Blanton et al., §2.3.1](https://escholarship.org/uc/item/4h28z76z) describe the 7,682-position grid used as an initial condition for large regions and explain the role of target density. [SDSS-V, §6.3](https://arxiv.org/html/2505.21328v1) describes taking subsets from 7,682- and 18,752-position HSS grids at two observatories. Our inequalities concern whole-sphere angular coverage only. They do not account for fibers, unavailable directions, selection functions, footprint boundaries, cadences, shared sky, or the value of additional overlap.

## Numerical appendix

The [full table](results.csv) gives the 160 individual bounds and the construction parameters. The [original ZIP](Equal-Cap-Sphere-Coverings-Review.zip?raw=1) specifies the exact points, face representatives, reference coordinates, missed directions and complete implementations. All paths in the proof refer to the extracted `sky-coverings/` directory or the equivalent files restored in a checkout. The [reproduction guide](REPRODUCIBILITY.md) separates the exact arithmetical checks from heuristic regeneration and optional external provenance tests.

## Limits and disclosure

This finite construction does not determine $R_n$, prove a new asymptotic bound, solve a full survey-design problem or establish historical priority. The strongest next tests are a separate implementation by another researcher, a check for better unpublished coordinates, and a comparison using actual masked survey footprints. A maintainer may reasonably treat a change of mesh as a different subcategory.

Steve Altes and Remy Altes provided the human research direction. Perplexity Computer performed the literature review, mathematical work, search, coding, computation, proof construction, drafting and adversarial self-review. No human mathematician has independently verified these results. Neither route is a Lean, Coq or Isabelle formalization. The independent algorithms share the mathematical problem, coordinates and author.
