# Covering the sky with fewer pointings

**Research direction:** Steve Altes and Remy Altes. **Research, mathematics, algorithms, code, computations, proofs, writing and initial review:** Perplexity Computer. Working result, 19 December 2026. No independent human review.

Imagine photographing the entire sky with a telescope whose field is a perfect circle. How few times could you aim it and still be sure that no tiny patch between neighboring circles escapes every photograph?

## The result

At a field radius of **1.4497°**, our layout of 7,652 pointings covers the entire sphere. The [archived 7,682-point layout](https://cohn.mit.edu/sloane/) misses a specific direction at that same radius. The new layout therefore uses 30 fewer pointings and works with a slightly smaller field than the old one requires.

At the [Sloan Digital Sky Survey’s 1.49° field radius](https://www.sdss3.org/dr10/algorithms/legacy_tiling.php), a second layout needs only **7,262 pointings**, even if each aim is off by up to 3.5 arcseconds. The [classical Fejes Tóth bound](https://arxiv.org/html/1604.02776v6) requires at least 7,153 in this model. Thus the count is at most 109 above the unknown minimum, or less than 1.53% above it.

The 7,262 positions are 420 fewer than the [survey’s full-sky starting grid, §2.3.1](https://escholarship.org/uc/item/4h28z76z). The survey chose that grid partly for target density. Geometry alone cannot show that the survey could have skipped 420 observations.

## What was checked

At 157 distinct point counts, the proposed layouts improve on every corresponding entry in [Henry Cohn’s two covering tables](https://cohn.mit.edu/sloane/). Eleven counts are unrestricted. The other 146 preserve the rotations of an icosahedron while changing which points are neighbors. The program checks explicit missed directions for 180 archived layouts, including alternatives at the same count. Three additional designs have no same-count comparison.

Two methods reproduced all 160 new angular intervals. One checks the convex hull. The other proves that a separately built triangle mesh leaves no gap. Both are computer-assisted proofs by the same AI, not independent peer review or proof-assistant verification.

## Questions for a reviewer

- **Correctness:** Does the triangle argument exclude every gap? Can you reproduce the bounds at 100, 7,262 and 7,652 from the exact coordinates?
- **Priority:** Are better layouts already known outside the [archived tables](https://hdl.handle.net/1721.1/147004)? Should the new neighbor patterns be catalogued separately?
- **Use:** Do these gains persist with real telescope footprints, targets and overlap constraints?

The claim is a set of better explicit upper bounds. It is not a proof of optimality or a confirmed priority claim.
