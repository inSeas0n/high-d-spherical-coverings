# Exact Degree-1 Ray-Shooting Certification & Archive Layout

Extended verification specification and repository layout offloaded from [`../README.md`](../README.md).

## Epistemic Scope & 6-Step Exact Certification Guarantee

Every covering $`(D, N)`$ in this archive is certified by an exact integer/rational polar-polytope witness `certs/cov{D}_N{N}_cert.json` paired with its float64 coordinate array `coords/cov{D}_N{N}.npy`. For unit vectors $`u_i = Q_{\mathrm{int}}[i] / \lVert Q_{\mathrm{int}}[i] \rVert_2`$ on $`S^{D-1}`$, the standalone verifier [`verify_coverings.py`](../verify_coverings.py) independently proves using **only Python 3 standard library exact arithmetic** (`int`, `fractions.Fraction`, `math`, `json`, `hashlib`, `struct`, `ast` — zero NumPy, SciPy, Qhull, or `libm` trust):

1. **Exact Integer Geometry & Orientation:** $`D \ge 2`$, positive integer `scale`, strictly positive squared norms $`L_2 \le \lVert Q_{\mathrm{int}}[i] \rVert_2^2 \le U_2`$, distinct facet vertex sets (`n_facets` $`\ge D + 1`$), and positive integer determinant $`\det(A_f) > 0`$ for every facet $`f`$ (strictly rejecting reorientation).
2. **Exact Polar Solve & Global Convexity:** Row-by-row exact Bareiss Gauss–Jordan verification of $`A_f p_f = \det(A_f)\,\mathbf{1}`$ and global polar convexity $`\langle Q_{\mathrm{int}}[j], p_f \rangle \le \det(A_f)`$ across all vertices $`j = 0, \dots, N - 1`$ and all facets $`f`$.
3. **Closed Connected Oriented Manifold:** Every ridge of $`D - 1`$ vertices has exact unsigned multiplicity `2` and exact net signed incidence `0`, and the dual facet adjacency graph is connected.
4. **Exact Topological Degree-1 Ray-Shooting:** The facet-0 centroid ray $`x_0 = \sum_{v \in f_0} Q_{\mathrm{int}}[v]`$ lies strictly outside $`\mathrm{cone}(f)`$ for every other facet $`f \ne 0`$, rigorously ruling out 2-sheeted, 4-sheeted, and higher multi-sheeted branched covers as well as overlapping flat-face retriangulations.
5. **0-Drift Rational Covering & Volume Bounds:** Exact `Fraction` equality against $`\cos^2 \rho(U) \ge 1 / (U_2 \cdot R_{\max}^2)`$ and $`\mathrm{Vol}(\mathrm{conv}(U))^2 \ge (\det_{\mathrm{sum}} / D!)^2 / U_2^D`$, plus a pure-`Fraction` alternating Taylor proof of `rho_deg_ub` (`exact_cos_ub_deg(Fraction(rho_deg_ub))^2 <= cos2_lb`).
6. **Coordinate Parity, Integrity & Negative Tamper Controls:** Pure-stdlib binary `.npy` verification confirming `round(X[i, j] * scale) == Q_int[i][j]` for every coordinate, `SHA256SUMS.txt` full-repository manifest verification, and a built-in 14-case negative tamper suite (including 2-sheet and 4-sheet branched octahedra).

> **Epistemic note:** These certificates prove rigorous upper bounds on the optimal spherical covering radius $`\rho^{\ast}(D, N)`$ (and lower bounds on inscribed convex-hull volume) for the explicit rationalized point configurations in `certs/` and `coords/`. They are constructive covering upper bounds, not global optimality proofs (except for known exact polytopes such as the regular $`(D + 1)`$ simplex and the cross-polytope with $`2D`$ vertices).

## Archive Layout

- `assets/` — Dual-theme Camo-safe hero and certified covering-curve SVGs.
- `verify_coverings.py` — Standalone MIT-licensed zero-dependency exact Degree-1 Ray-Shooting verifier (`--check-sha256` + 14 built-in negative tamper controls).
- `high_d_covering_table.json` — Machine-readable catalog of all 86 certified coverings with exact rational numerators/denominators, facet counts, and SHA-256 digests.
- `certs/` — 86 self-contained `high_d_covering_cert_v1` exact integer/rational JSON certificates (`cov4_N*.json`, `cov5_N*.json`, `cov6_N*.json`).
- `coords/` — 86 corresponding IEEE-754 float64 unit-sphere `.npy` coordinate arrays (`(N, D)` shape).
- `SHA256SUMS.txt` — LF-normalized SHA-256 manifest covering every tracked file in the repository (excluding itself).
- `.github/workflows/ci.yml` — Ubuntu CI running bare stdlib Python 3 verification (`86/86`), external negative-tamper CLI checks, LF/executable-bit checks, and `ruff` linting (`EXE001`).
- `LICENSE`, `LICENSE-MIT`, `LICENSE-DATA-CC0`, `CITATION.cff`, `.zenodo.json`, `codemeta.json`, `.gitattributes`, `.gitignore` — Verbatim SPDX licenses (`MIT` code, `CC0-1.0` data) and archival metadata.
