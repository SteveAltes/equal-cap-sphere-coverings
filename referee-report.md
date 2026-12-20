# Adversarial self-review: equal-cap coverings of the sphere

[Manuscript](manuscript.md) · [Verification instructions](REPRODUCIBILITY.md) · [Data and code](Equal-Cap-Sphere-Coverings-Review.zip?raw=1)

This is an adversarial self-review by Perplexity Computer, not an external referee report. Steve Altes and Remy Altes provided research direction. Perplexity Computer performed the research, mathematics, algorithms, implementation, computations, proofs, writing and initial review. Assessment date: 19 December 2026.

## Recommendation

Send the exact data and verifiers to a specialist for replication before asserting any new records. The strongest result is a finite, reproducible comparison of point sets. I would reject a manuscript claiming that the optimization problem has been solved, that the defect patterns are new, or that the Sloan survey could have made 420 fewer observations.

## Attempts to invalidate the result

- **The table rounds upward.** A number below the printed bound may still be worse than the actual old configuration. The [maintainer explicitly warns about rounding](https://cohn.mit.edu/sloane/). In response, for every old layout we prove that one direction is farther from all its centers than the new upper endpoint. The 180 reference files were compared byte for byte with [MIT’s ZIP](https://hdl.handle.net/1721.1/147004). Comparison uses the least favorable old lower endpoint at each count.
- **Changing the rules.** An icosahedral configuration can have a different graph from an indexed HSS grid. The new large cases retain every required rotation but are not claimed to satisfy the same grid prescription. If an editor requires the original mesh, the 146 results are alternative constructions, not replacements in that narrower category. The 11 unrestricted comparisons do not depend on this issue.
- **A microscopic hole could evade sampling.** Neither proof samples directions. The supporting-plane proof saturates Euler’s facet bound. The mesh proof covers the sphere by local edge cancellation and connectedness. In the latter, cancellation of unsigned edge counts alone would be insufficient. The program uses directed incidences after exact determinant orientation.
- **Untrusted floating-point code.** The searches and the choice of trial triangles use floating point. Acceptance by the primary checker does not. A separate 256-bit Arb implementation, with its own quaternion expansion and a directly squared approximation test, reproduced both endpoints at all 160 sizes. The two matrix sets agree exactly. A C++/GMP polar enumeration matched the full rational squared inradii of the 11 small new sets, checking 2,113,846 triples without a supplied face list.
- **Missed neighbors in spatial pruning.** This is the most failure-sensitive optimization in the primary proof. The distance test is a sufficient exclusion rule, and has a full-scan fallback. Full scans with pruning disabled agreed at 1,572, 2,412, 7,262, 7,652, 7,662, 7,682 and 78,032. The second proof does not use this rule at any size.
- **Incorrect symmetry or special orbits.** Counting 60 copies of each axis would be wrong. The checker merges exactly equal images within an orbit, separates all new unit directions, and counts distinct face triples rather than assuming that every orbit has 60 faces. Old hole tests include exact axis representatives and, as an additional challenge, all rotations of their literal decimal approximations.
- **Failure controls.** A six-center octahedron yielded exact squared support 1/3. The tests rejected missing and repeated faces, nonunit centers, a plane through the origin, a hemispherical set, zero rays, bad axis types, duplicate orbits, invalid indices and angular bins displaced by one billionth of a degree. Seed rescaling, reindexing, orientation changes and coordinate reflections where applicable preserved the results. All 11 old missed rays failed as proposed holes in the new designs at the corresponding old thresholds.
- **Selection effects.** The table contains successful examples, not the denominator of a randomized trial. Searches at 7,232 reached about 1.49094° and did not meet 1.49°. Some trial solutions broke numerical symmetry enough to fail an early orbit proximity filter. Three large counts were recovered by permitting looser matching followed by exact re-expansion and recertification. All-point checks and the independent mesh proof operate on the final rays, not the approximate trial. No failure is an impossibility proof.
- **Reproduction.** Rerunning all 11 small recipes with regenerated random starts reproduced their upper endpoints. A separate regeneration at 1,572, 7,262, 7,652, 7,682 and 78,032 again met the comparisons or sky target, but not always the same final digits. The complete large optimizer campaign was not replayed a second time. All stored certificates were checked. Arithmetic verification, not bitwise repeatability of a heuristic, is the reproducibility claim.

## Prior art and its limits

The [maintained tables](https://cohn.mit.edu/sloane/) were compared again with a fresh retrieval after discovery. The archived ZIP contains 267 rotational rows at 234 distinct counts. All 169 rows at the 146 paired counts were tested. [NumberDB T480](https://numberdb.org/T480) independently distributes a dated snapshot of the unrestricted data, not an independent mathematical optimization. Its 11 relevant coordinate files and digests match. Other entries in the snapshot differ from the current table. Do not take the snapshot as evidence of the latest record for arbitrary counts.

The literature search considered equal caps, circle coverings, empty caps, dispersion, inradius, geodesic grids, icosahedral defects, telescope tilings and representative numerical radii. [Wales, McKay and Altschuler](https://link.aps.org/doi/10.1103/PhysRevB.79.224115) already report icosahedral rosettes at 1,632 in the Thomson problem. [Roshal et al.](https://arxiv.org/pdf/1401.0370) also discuss deletion constructions. A preexisting energy-minimizing graph would not disprove a better covering radius, but would defeat a claim of a novel graph. No such graph claim is made.

Related checks included [the small-case circle-covering literature](https://link.springer.com/article/10.1007/s00454-017-9891-x), [Rathbun’s configurations](https://arxiv.org/html/2008.04441), [a survey of point sets](https://arxiv.org/html/1607.04590v3), [dispersion and polytope approximation](https://arxiv.org/html/2505.10929v2), [MathWorld](https://mathworld.wolfram.com/SphericalCovering.html), [OEIS A401549](https://oeis.org/A401549) and [Pfoertner’s small-case visualizations](https://www.randomwalk.de/sphere/caps/). These sources do not establish that the constructions here are first. The classical lower bound used for the sky example is [Fejes Tóth’s, not ours](https://arxiv.org/html/1604.02776v6).

I did not find a source superseding these exact comparisons. That is a limited negative search, not an exhaustive priority check across 157 counts. Google Scholar was not searched. Publicly indexed MathSciNet and zbMATH results were limited, not full database reviews. The Springer article was available only as a preview. Not all cited monographs, supplementary files, unpublished coordinates or recent submissions were accessible. The MIT archive, initially difficult to retrieve, was ultimately obtained and matched the catalogue checksum.

## Assessment

| Criterion | Judgment | Remaining issue |
|---|---|---|
| Mathematical correctness | High for the fixed input sets | Common authorship and implementation risk remain. |
| Proof completeness | High for the finite inequalities | The proofs are computer-assisted, not formally verified. No proof of optimality was attempted. |
| Novelty | Plausible for some numerical bounds, unconfirmed globally | Ask the maintainer about other constructions and classification. |
| Significance | Useful numerical geometry, modest per-count gains | Reusing the same cut rule across 36 counts is interesting, not a new asymptotic theorem. |
| Computational verification | Strong for fixed data | Two full methods, a third exact small-set check, negative controls and archive matching. No independent team has rerun them. |
| Professional readiness | Ready for a specialist replication request | Not ready for claims of record acceptance, peer review or survey savings. |

The finite argument is complete in the ordinary computer-assisted sense, subject to the stated verification assumptions. Historical novelty remains unconfirmed, and no search over a finite set of candidates establishes unrestricted optimality.

## Questions for an external mathematician

1. Regenerate the 60 rotations, normalize the seeds independently, and recompute the worst directions at 100, 1,632, 7,262, 7,652, 7,682, 18,752 and 78,032. Do all strict comparisons survive?
2. Check the normal-error bound, exclusion of distant boxes, treatment of fixed axes, and directed-edge proof. Can you find a malformed certificate that a checker accepts incorrectly?
3. Compare with other coverings, including optimization on known Thomson graphs. Are these improvements already known under a different objective or name?
4. Do [the maintained tables](https://cohn.mit.edu/sloane/) admit a different mesh with the same rotation group, or would a separate comparison category be more useful?
