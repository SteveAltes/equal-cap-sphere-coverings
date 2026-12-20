# Covering the sky with fewer pointings

[One-page summary](Executive-summary.md) · [Read the paper](manuscript.md) · [All 160 designs](results.csv) · [Download the proof package](Equal-Cap-Sphere-Coverings-Review.zip?raw=1) · [Reproduce the results](REPRODUCIBILITY.md)

## Executive summary

Imagine a telescope that takes circular photographs of the sky. How many times must you aim it to be sure that even the smallest patch between photographs appears in at least one image?

**At a field radius of 1.4497°, 7,652 pointings cover the whole sky.** At that same radius, the [archived 7,682-point layout](https://cohn.mit.edu/sloane/) misses a patch. The difference comes from rearranging the fields, not simply dropping 30 of them.

![At equal scale, three fields of the old grid leave an orange triangular gap. Three fields of the new layout overlap in a dark teal triangle.](sky-detail.png)

Each panel is just 2.4 arcseconds wide. The left panel centers on a direction the archived grid misses. The right panel shows three fields overlapping at one of the hardest places to cover in the new layout. The panels use different directions but the same scale. The [plot uses the actual coordinates](figure.py), but the [proof](manuscript.md#proof-by-supporting-planes) checks the entire sphere, not an image or a sample of directions.

### What the numbers mean

A layout's **covering radius** is the smallest angular radius that lets its fields reach every direction. Smaller is better. Field sizes below are radii, not diameters.

| Layout | Pointings | Required radius | With 1.4497° fields |
|:--|--:|--:|:--|
| Archived Hardin–Sloane–Smith layout | 7,682 | Greater than 1.449774500° | Misses a direction |
| New layout with 30 fewer pointings | 7,652 | Less than 1.449627086° | Covers every direction |
| New layout at the original count | 7,682 | Less than 1.448186191° | Covers every direction |

The first two conclusions still hold if every pointing is off by up to 0.26 arcsecond, even if the errors line up in the least favorable way. We chose the 1.4497° comparison radius after computing the two bounds. It is not an instrument specification.

### How close can we get at a real telescope's field size?

At the [Sloan Digital Sky Survey Legacy field radius of 1.49°](https://www.sdss3.org/dr10/algorithms/legacy_tiling.php), a different design covers the whole sphere with **7,262 pointings** and tolerates up to 3.5 arcseconds of error per pointing. The [classical Fejes Tóth inequality](https://arxiv.org/html/1604.02776v6) rules out any count below 7,153. Even if the true minimum were exactly 7,153, the new layout would use just 109 more positions, less than 1.53% extra.

That is 420 fewer positions than the [survey's starting grid for large regions](https://escholarship.org/uc/item/4h28z76z). It is **not** evidence that a telescope could have skipped 420 observations. Real surveys also care about target density, fiber assignments, overlap and observing schedules. [SDSS-V, section 6.3](https://arxiv.org/html/2505.21328v1), describes how its two observatories used subsets of the 7,682- and 18,752-position grids. Our work compares whole-sphere geometry at both sizes.

## Equal-cap coverings of the sphere

We compared exact new configurations with the coordinates in [Sloane's tables maintained by Henry Cohn](https://cohn.mit.edu/sloane/), rather than trusting their rounded radii. For every old configuration we exhibit a direction that is too far from every center. For every new configuration we bound the distance to the nearest center over the entire sphere.

| Type | New designs | Archived layouts checked | Counts with strict improvements |
|:--|--:|--:|--:|
| Unrestricted | 11 | 11 | 11 |
| Icosahedral rotations, same counts | 146 | 169 | 146 |
| Additional sky designs | 3 | No same-count entry | Not counted |
| **Total** | **160** | **180** | **157** |

Some counts have more than one archived layout. A count is included only if the new layout beats all entries in the corresponding table at that count. For the larger configurations we preserve all 60 rotations of an icosahedron but allow different pairs of points to be neighbors. The result is not an optimization on the old fixed mesh.

Two computer-assisted arguments reproduce the angular bounds for all 160 configurations. One checks every supporting face of a convex polyhedron. The other builds a separate triangular mesh and checks that no edge leaves a gap. The two implementations share an author. Neither is an independent human review or a formal proof in a proof assistant.

## Check the results

From a fresh checkout, the following commands require only Python 3.10 or later. They do not use the network.

```sh
python3 check_sky.py
python3 audit.py
```

The [first command](check_sky.py) checks the original ZIP, restores 377 data files without overwriting edits, and verifies the telescope examples. The [second](audit.py) checks all 160 designs, 180 reference layouts, 1,870,554 new directions and 3,740,468 triangular faces. If you downloaded only the [original ZIP](Equal-Cap-Sphere-Coverings-Review.zip?raw=1), extract it, enter `sky-coverings/` and run `python3 audit.py` directly.

- **[Proofs and reproducibility package](REPRODUCIBILITY.md):** Exact input formats, optional checks, software versions, optimization recipes and data provenance.
- **[The research manuscript](manuscript.md):** The finite theorem, its two proofs, numerical bounds, construction details and applications.
- **[Results by point count](results.csv):** Every strict comparison and the three unpaired sky designs. Blank benchmark cells indicate no same-count claim.
- **[Example sky coordinates](example-7262.csv):** Rounded Cartesian directions and longitude/latitude, in an arbitrary orientation. The verifiers use the exact inputs in the ZIP instead.
- **[Adversarial self-review](referee-report.md):** Failed searches, possible objections, limitations of the prior-art search and questions for external reviewers.

## Status and credit

Working paper dated December 19, 2026. The comparisons apply to the specified [archived data](https://hdl.handle.net/1721.1/147004). They do not establish global optimality, historical priority or acceptance into a record table. We welcome independent reproduction, corrections and leads to earlier or better configurations.

**Research direction:** Steve Altes and Remy Altes. **Research, mathematics, algorithm design, programming, computations, proofs, figure, writing and initial self-review:** Perplexity Computer. See [AI disclosure and data credits](AI-Disclosure.md) and [citation metadata](CITATION.cff).
