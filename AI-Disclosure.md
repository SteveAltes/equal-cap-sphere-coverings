# Contributions and data credits

## Research roles

Steve Altes and Remy Altes directed the research. Perplexity Computer conducted the literature search, developed the mathematics and algorithms, wrote and ran the programs, constructed the proofs and figure, drafted the paper and accompanying documentation, and performed the initial adversarial self-review. This division of work also applies to the reproduction scripts and GitHub presentation.

The [manuscript](manuscript.md) is a working paper. The [self-review](referee-report.md) is not a report from an independent referee. The two coverage checks use different algorithms and implementations, but both were written by Perplexity Computer and both use the same proposed centers. No independent human or proof-assistant verification is claimed.

## What the computations establish

Floating-point optimization proposes arrangements. It is not the basis for accepting them. The primary verifier uses integer and rational arithmetic, with explicit bounds on algebraic and trigonometric quantities. A separate program uses a closed triangular mesh, exact sign tests and 256-bit Arb enclosures. A third method checks all triples for the eleven small designs using C++ and GMP.

The [plot](sky-detail.png) is a numerical illustration, not a certificate. Its panels are centered at different directions. Neither a telescope nor a sky survey was operated as part of this study.

The bounds compare specified finite configurations. We have not proved that these designs are optimal, that the layouts are the first with these radii, or that the same improvement would hold under a survey's operational constraints.

## Reference configurations and attribution

- **R. H. Hardin, N. J. A. Sloane and W. D. Smith:** The prior icosahedral arrangements are taken from [Tables of spherical codes with icosahedral symmetry](https://neilsloane.com/icosahedral.codes/). The original tables are copyright R. H. Hardin, N. J. A. Sloane and W. D. Smith, 1994, 2000.
- **Henry Cohn:** The [maintained point-configuration tables](https://cohn.mit.edu/sloane/) give the unrestricted and rotational benchmarks. The 11 small and 169 rotational reference files in the package were compared byte for byte with [the archive at MIT](https://hdl.handle.net/1721.1/147004). These reference data are not the work of this project.
- **David J. Wales and Sidika Ulker:** The search at 85 centers used the [Cambridge Cluster Database](https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/table.html) [Thomson configuration](https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/xyz/85.xyz) as a starting point. The energy objective differs from the covering problem.
- **László Fejes Tóth:** The lower bound on the number of caps comes from the classical [covering inequality, Theorem 1.1 in O. R. Musin's account](https://arxiv.org/html/1604.02776v6). The new contribution is the explicit construction and the comparison, not this inequality.

See the [reproduction guide](REPRODUCIBILITY.md#authenticate-the-benchmarks) for the original data sources and validation commands. For reproducible citations, identify the specific GitHub commit or the SHA-256 of the archived package and retain the contribution statement.
