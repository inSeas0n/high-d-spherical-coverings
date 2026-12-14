<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/hero-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/hero-light.svg">
    <img alt="Higher-Dimensional Spherical Coverings (v1.0.0: 86 exact 0-drift Degree-1 certified coverings spanning 12,385 simplices across S^3, S^4, and S^5)" src="assets/hero-light.svg" width="100%">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/inSeas0n/high-d-spherical-coverings/releases/tag/v1.0.0"><img src="https://img.shields.io/github/v/release/inSeas0n/high-d-spherical-coverings?style=flat-square&color=e5a000&label=Release" alt="Release v1.0.0"></a>
  <a href="https://doi.org/10.5281/zenodo.25108994"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25108994.svg" alt="DOI 10.5281/zenodo.25108994"></a>
  <a href="https://doi.org/10.5281/zenodo.25108993"><img src="https://img.shields.io/badge/Concept_DOI-10.5281%2Fzenodo.25108993-5c6370?style=flat-square" alt="Concept DOI 10.5281/zenodo.25108993"></a>
</p>

<p align="center">
  <a href="https://github.com/inSeas0n/high-d-spherical-coverings/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/inSeas0n/high-d-spherical-coverings/ci.yml?branch=main&style=flat-square&label=CI" alt="Verify High-D Spherical Coverings CI"></a>
  <a href="https://orcid.org/0009-0007-1081-324X"><img src="https://img.shields.io/badge/ORCID-0009--0007--1081--324X-a6ce39?style=flat-square&logo=orcid&logoColor=white" alt="ORCID"></a>
  <a href="https://jordanendres.com"><img src="https://img.shields.io/badge/Research_Site-jordanendres.com-7472fe?style=flat-square" alt="jordanendres.com"></a>
</p>

<p align="center">
  <a href="LICENSE-DATA-CC0"><img src="https://img.shields.io/badge/Data_%26_Certificates-CC0--1.0-30b89b?style=flat-square" alt="Data License: CC0-1.0"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/Code-MIT-3085ff?style=flat-square" alt="Code License: MIT"></a>
  <img src="https://img.shields.io/badge/Exact_Verified-86_Coverings_%C2%B7_12%2C385_Simplices-e5a000?style=flat-square" alt="86 Exact-Verified Coverings and 12,385 Simplices">
</p>

# Higher-Dimensional Spherical Coverings ($S^3$, $S^4$, $S^5$)

**Author:** Jordan D. Endres (Independent Researcher — [jordanendres.com](https://jordanendres.com), [@inSeas0n](https://github.com/inSeas0n), [ORCID `0009-0007-1081-324X`](https://orcid.org/0009-0007-1081-324X), `jdendres93@gmail.com`)<br>
**Release:** [`v1.0.0`](https://github.com/inSeas0n/high-d-spherical-coverings/releases/tag/v1.0.0) (December 11, 2026) · **Version `v1.0.0` DOI:** [`10.5281/zenodo.25108994`](https://doi.org/10.5281/zenodo.25108994) *(Concept: [`10.5281/zenodo.25108993`](https://doi.org/10.5281/zenodo.25108993))* · **Licenses:** [`CC0-1.0`](LICENSE-DATA-CC0) (data, coordinates, certificates) / [`MIT`](LICENSE) (verification code; see also [`LICENSE-MIT`](LICENSE-MIT))

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/coverings-chart-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/coverings-chart-light.svg">
    <img alt="Certified covering radius upper bounds across 86 exact Degree-1 spherical coverings on S^3, S^4, and S^5 spanning 12,385 oriented simplices" src="assets/coverings-chart-light.svg" width="100%">
  </picture>
</p>

---

## Overview

This self-contained archival repository contains **86 exact 0-drift Degree-1 Ray-Shooting certified spherical coverings** spanning **12,385 oriented simplices** across the unit spheres $S^3$ ($D = 4$), $S^4$ ($D = 5$), and $S^5$ ($D = 6$):

| Ambient Dim $D$ | Sphere | Certified Coverings | $N$ Values Covered | Total Oriented Simplices | Covering Radius Upper Bound Range (`cert_deg_ub`) |
| :---: | :---: | :---: | :--- | :---: | :--- |
| **`4`** | $S^3$ | **39** | `5..40, 48, 60, 64` | **4,053** | `28.940811°` (`N=64`) to `75.522488°` (`N=5`) |
| **`5`** | $S^4$ | **28** | `6..32, 40` | **4,272** | `43.953148°` (`N=40`) to `78.463041°` (`N=6`) |
| **`6`** | $S^5$ | **19** | `7..24, 32` | **4,060** | `53.811996°` (`N=32`) to `80.405932°` (`N=7`) |
| **Total** | $S^3, S^4, S^5$ | **86** | **86 configurations** | **12,385** | **86/86 exact rational 0-drift verified** |

### Epistemic Scope & Certification Guarantee

Every covering $(D, N)$ in this archive is certified by an exact integer/rational polar-polytope witness `certs/cov{D}_N{N}_cert.json` paired with its float64 coordinate array `coords/cov{D}_N{N}.npy`. For unit vectors $`u_i = Q_{\mathrm{int}}[i] / \lVert Q_{\mathrm{int}}[i] \rVert_2`$ on $S^{D-1}$, the standalone verifier [`verify_coverings.py`](verify_coverings.py) independently proves using **only Python 3 standard library exact arithmetic** (`int`, `fractions.Fraction`, `math`, `json`, `hashlib`, `struct`, `ast` — zero NumPy, SciPy, Qhull, or `libm` trust):

1. **Exact Integer Geometry & Orientation:** $D \ge 2$, positive integer `scale`, strictly positive squared norms $`L_2 \le \lVert Q_{\mathrm{int}}[i] \rVert_2^2 \le U_2`$, distinct facet vertex sets (`n_facets` $\ge D + 1$), and positive integer determinant $\det(A_f) > 0$ for every facet $f$ (strictly rejecting reorientation).
2. **Exact Polar Solve & Global Convexity:** Row-by-row exact Bareiss Gauss–Jordan verification of $`A_f p_f = \det(A_f)\,\mathbf{1}`$ and global polar convexity $`\langle Q_{\mathrm{int}}[j], p_f \rangle \le \det(A_f)`$ across all vertices $j = 0, \dots, N - 1$ and all facets $f$.
3. **Closed Connected Oriented Manifold:** Every ridge of $D - 1$ vertices has exact unsigned multiplicity `2` and exact net signed incidence `0`, and the dual facet adjacency graph is connected.
4. **Exact Topological Degree-1 Ray-Shooting:** The facet-0 centroid ray $`x_0 = \sum_{v \in f_0} Q_{\mathrm{int}}[v]`$ lies strictly outside $\mathrm{cone}(f)$ for every other facet $f \ne 0$, rigorously ruling out 2-sheeted, 4-sheeted, and higher multi-sheeted branched covers as well as overlapping flat-face retriangulations.
5. **0-Drift Rational Covering & Volume Bounds:** Exact `Fraction` equality against $`\cos^2 \rho(U) \ge 1 / (U_2 \cdot R_{\max}^2)`$ and $`\mathrm{Vol}(\mathrm{conv}(U))^2 \ge (\det_{\mathrm{sum}} / D!)^2 / U_2^D`$, plus a pure-`Fraction` alternating Taylor proof of `rho_deg_ub` (`exact_cos_ub_deg(Fraction(rho_deg_ub))^2 <= cos2_lb`).
6. **Coordinate Parity, Integrity & Negative Tamper Controls:** Pure-stdlib binary `.npy` verification confirming `round(X[i, j] * scale) == Q_int[i][j]` for every coordinate, `SHA256SUMS.txt` full-repository manifest verification, and a built-in 14-case negative tamper suite (including 2-sheet and 4-sheet branched octahedra).

> **Epistemic note:** These certificates prove rigorous upper bounds on the optimal spherical covering radius $\rho^{\ast}(D, N)$ (and lower bounds on inscribed convex-hull volume) for the explicit rationalized point configurations in `certs/` and `coords/`. They are constructive covering upper bounds, not global optimality proofs (except for known exact polytopes such as the regular $(D + 1)$ simplex and the cross-polytope with $2D$ vertices).

---

## Independent Verification (Zero External Dependencies)

Requires only Python 3.10+ standard library (no `numpy`, no `scipy`, no virtual environment needed):

```bash
# Verify all 86 exact rational certificates, 12,385 simplices, .npy parity,
# 14 built-in negative tamper controls, and LF-normalized SHA256SUMS.txt:
python3 verify_coverings.py --check-sha256

# Machine-readable JSON audit report:
python3 verify_coverings.py --check-sha256 --json

# Verify a single certificate and its companion .npy array:
python3 verify_coverings.py --cert certs/cov4_N24_cert.json --npy coords/cov4_N24.npy
```

---

## Archive Layout

- `assets/` — Dual-theme Camo-safe hero and certified covering-curve SVGs.
- `verify_coverings.py` — Standalone MIT-licensed zero-dependency exact Degree-1 Ray-Shooting verifier (`--check-sha256` + 14 built-in negative tamper controls).
- `high_d_covering_table.json` — Machine-readable catalog of all 86 certified coverings with exact rational numerators/denominators, facet counts, and SHA-256 digests.
- `certs/` — 86 self-contained `high_d_covering_cert_v1` exact integer/rational JSON certificates (`cov4_N*.json`, `cov5_N*.json`, `cov6_N*.json`).
- `coords/` — 86 corresponding IEEE-754 float64 unit-sphere `.npy` coordinate arrays (`(N, D)` shape).
- `SHA256SUMS.txt` — LF-normalized SHA-256 manifest covering every tracked file in the repository (excluding itself).
- `.github/workflows/ci.yml` — Ubuntu CI running bare stdlib Python 3 verification (`86/86`), external negative-tamper CLI checks, LF/executable-bit checks, and `ruff` linting (`EXE001`).
- `LICENSE`, `LICENSE-MIT`, `LICENSE-DATA-CC0`, `CITATION.cff`, `.zenodo.json`, `codemeta.json`, `.gitattributes`, `.gitignore` — Verbatim SPDX licenses (`MIT` code, `CC0-1.0` data) and archival metadata.

---

## Complete Catalog of 86 Certified Spherical Coverings

<details>
<summary><strong>D = 4 (S<sup>3</sup>) — 39 Certified Coverings (4,053 Simplices)</strong></summary>

| `N` | Simplices | Certified `cos(rho) >=` | Certified `rho_ub` (deg) | Certificate | Coordinates | Notes |
| :---: | :---: | :---: | :---: | :--- | :--- | :--- |
| `5` | `5` | `0.249999999983` | **`75.522487815°`** | [`cov4_N5_cert.json`](certs/cov4_N5_cert.json) | [`cov4_N5.npy`](coords/cov4_N5.npy) | regular 5-cell (4-simplex): arccos(1/4)=75.522488 deg |
| `6` | `9` | `0.353553390550` | **`69.295188948°`** | [`cov4_N6_cert.json`](certs/cov4_N6_cert.json) | [`cov4_N6.npy`](coords/cov4_N6.npy) |  |
| `7` | `12` | `0.408248290432` | **`65.905157450°`** | [`cov4_N7_cert.json`](certs/cov4_N7_cert.json) | [`cov4_N7.npy`](coords/cov4_N7.npy) |  |
| `8` | `16` | `0.500000000000` | **`60.000000000°`** | [`cov4_N8_cert.json`](certs/cov4_N8_cert.json) | [`cov4_N8.npy`](coords/cov4_N8.npy) | cross-polytope 16-cell: arccos(1/2)=60.000000 deg |
| `9` | `20` | `0.532407395974` | **`57.831742358°`** | [`cov4_N9_cert.json`](certs/cov4_N9_cert.json) | [`cov4_N9.npy`](coords/cov4_N9.npy) |  |
| `10` | `25` | `0.572061402764` | **`55.105900907°`** | [`cov4_N10_cert.json`](certs/cov4_N10_cert.json) | [`cov4_N10.npy`](coords/cov4_N10.npy) |  |
| `11` | `32` | `0.581214284969` | **`54.464005629°`** | [`cov4_N11_cert.json`](certs/cov4_N11_cert.json) | [`cov4_N11.npy`](coords/cov4_N11.npy) |  |
| `12` | `37` | `0.590756230058` | **`53.789309039°`** | [`cov4_N12_cert.json`](certs/cov4_N12_cert.json) | [`cov4_N12.npy`](coords/cov4_N12.npy) |  |
| `13` | `38` | `0.618984920689` | **`51.757954162°`** | [`cov4_N13_cert.json`](certs/cov4_N13_cert.json) | [`cov4_N13.npy`](coords/cov4_N13.npy) |  |
| `14` | `46` | `0.628405393859` | **`51.067426872°`** | [`cov4_N14_cert.json`](certs/cov4_N14_cert.json) | [`cov4_N14.npy`](coords/cov4_N14.npy) |  |
| `15` | `48` | `0.669835212295` | **`47.945652317°`** | [`cov4_N15_cert.json`](certs/cov4_N15_cert.json) | [`cov4_N15.npy`](coords/cov4_N15.npy) |  |
| `16` | `52` | `0.675007524046` | **`47.545265508°`** | [`cov4_N16_cert.json`](certs/cov4_N16_cert.json) | [`cov4_N16.npy`](coords/cov4_N16.npy) | hypercube 8-cell has rho=60.000000 deg; non-cube beats it by >12.4 deg |
| `17` | `57` | `0.688412456697` | **`46.495427929°`** | [`cov4_N17_cert.json`](certs/cov4_N17_cert.json) | [`cov4_N17.npy`](coords/cov4_N17.npy) |  |
| `18` | `62` | `0.700713349423` | **`45.515735821°`** | [`cov4_N18_cert.json`](certs/cov4_N18_cert.json) | [`cov4_N18.npy`](coords/cov4_N18.npy) |  |
| `19` | `67` | `0.711501005465` | **`44.642827147°`** | [`cov4_N19_cert.json`](certs/cov4_N19_cert.json) | [`cov4_N19.npy`](coords/cov4_N19.npy) |  |
| `20` | `72` | `0.714987712485` | **`44.357807836°`** | [`cov4_N20_cert.json`](certs/cov4_N20_cert.json) | [`cov4_N20.npy`](coords/cov4_N20.npy) |  |
| `21` | `79` | `0.738728372743` | **`42.376795191°`** | [`cov4_N21_cert.json`](certs/cov4_N21_cert.json) | [`cov4_N21.npy`](coords/cov4_N21.npy) |  |
| `22` | `82` | `0.750662204313` | **`41.352227329°`** | [`cov4_N22_cert.json`](certs/cov4_N22_cert.json) | [`cov4_N22.npy`](coords/cov4_N22.npy) |  |
| `23` | `88` | `0.753176592016` | **`41.133701537°`** | [`cov4_N23_cert.json`](certs/cov4_N23_cert.json) | [`cov4_N23.npy`](coords/cov4_N23.npy) |  |
| `24` | `94` | `0.757620942118` | **`40.745088083°`** | [`cov4_N24_cert.json`](certs/cov4_N24_cert.json) | [`cov4_N24.npy`](coords/cov4_N24.npy) | regular 24-cell has rho=45.000000 deg; non-24-cell beats it by >4.25 deg |
| `25` | `98` | `0.767488663948` | **`39.871094419°`** | [`cov4_N25_cert.json`](certs/cov4_N25_cert.json) | [`cov4_N25.npy`](coords/cov4_N25.npy) |  |
| `26` | `104` | `0.774370808580` | **`39.251977312°`** | [`cov4_N26_cert.json`](certs/cov4_N26_cert.json) | [`cov4_N26.npy`](coords/cov4_N26.npy) |  |
| `27` | `108` | `0.777397834021` | **`38.977062871°`** | [`cov4_N27_cert.json`](certs/cov4_N27_cert.json) | [`cov4_N27.npy`](coords/cov4_N27.npy) |  |
| `28` | `114` | `0.783666484629` | **`38.402487942°`** | [`cov4_N28_cert.json`](certs/cov4_N28_cert.json) | [`cov4_N28.npy`](coords/cov4_N28.npy) |  |
| `29` | `119` | `0.787885454189` | **`38.011659318°`** | [`cov4_N29_cert.json`](certs/cov4_N29_cert.json) | [`cov4_N29.npy`](coords/cov4_N29.npy) |  |
| `30` | `127` | `0.790612071126` | **`37.757252670°`** | [`cov4_N30_cert.json`](certs/cov4_N30_cert.json) | [`cov4_N30.npy`](coords/cov4_N30.npy) |  |
| `31` | `132` | `0.795660955816` | **`37.282270773°`** | [`cov4_N31_cert.json`](certs/cov4_N31_cert.json) | [`cov4_N31.npy`](coords/cov4_N31.npy) |  |
| `32` | `135` | `0.799192458963` | **`36.946943089°`** | [`cov4_N32_cert.json`](certs/cov4_N32_cert.json) | [`cov4_N32.npy`](coords/cov4_N32.npy) |  |
| `33` | `141` | `0.805141898021` | **`36.376038588°`** | [`cov4_N33_cert.json`](certs/cov4_N33_cert.json) | [`cov4_N33.npy`](coords/cov4_N33.npy) |  |
| `34` | `147` | `0.806908278944` | **`36.205047536°`** | [`cov4_N34_cert.json`](certs/cov4_N34_cert.json) | [`cov4_N34.npy`](coords/cov4_N34.npy) |  |
| `35` | `154` | `0.811250289293` | **`35.781731458°`** | [`cov4_N35_cert.json`](certs/cov4_N35_cert.json) | [`cov4_N35.npy`](coords/cov4_N35.npy) |  |
| `36` | `159` | `0.814299652668` | **`35.481828119°`** | [`cov4_N36_cert.json`](certs/cov4_N36_cert.json) | [`cov4_N36.npy`](coords/cov4_N36.npy) |  |
| `37` | `164` | `0.816547315048` | **`35.259354556°`** | [`cov4_N37_cert.json`](certs/cov4_N37_cert.json) | [`cov4_N37.npy`](coords/cov4_N37.npy) |  |
| `38` | `167` | `0.823120236317` | **`34.601627717°`** | [`cov4_N38_cert.json`](certs/cov4_N38_cert.json) | [`cov4_N38.npy`](coords/cov4_N38.npy) |  |
| `39` | `173` | `0.823524348168` | **`34.560833210°`** | [`cov4_N39_cert.json`](certs/cov4_N39_cert.json) | [`cov4_N39.npy`](coords/cov4_N39.npy) |  |
| `40` | `183` | `0.826215826240` | **`34.288048285°`** | [`cov4_N40_cert.json`](certs/cov4_N40_cert.json) | [`cov4_N40.npy`](coords/cov4_N40.npy) |  |
| `48` | `288` | `0.853553390585` | **`31.399714811°`** | [`cov4_N48_cert.json`](certs/cov4_N48_cert.json) | [`cov4_N48.npy`](coords/cov4_N48.npy) | 2x24-cell / quaternion SO(3) benchmark |
| `60` | `287` | `0.868461527562` | **`29.719651696°`** | [`cov4_N60_cert.json`](certs/cov4_N60_cert.json) | [`cov4_N60.npy`](coords/cov4_N60.npy) | half 600-cell / icosahedral SO(3) benchmark |
| `64` | `312` | `0.875120070217` | **`28.940810917°`** | [`cov4_N64_cert.json`](certs/cov4_N64_cert.json) | [`cov4_N64.npy`](coords/cov4_N64.npy) | 6-bit quaternion SO(3) benchmark |

</details>

<details>
<summary><strong>D = 5 (S<sup>4</sup>) — 28 Certified Coverings (4,272 Simplices)</strong></summary>

| `N` | Simplices | Certified `cos(rho) >=` | Certified `rho_ub` (deg) | Certificate | Coordinates | Notes |
| :---: | :---: | :---: | :---: | :--- | :--- | :--- |
| `6` | `6` | `0.199999999976` | **`78.463040969°`** | [`cov5_N6_cert.json`](certs/cov5_N6_cert.json) | [`cov5_N6.npy`](coords/cov5_N6.npy) | regular 5-simplex: arccos(1/5)=78.463041 deg |
| `7` | `12` | `0.277350098095` | **`73.897886249°`** | [`cov5_N7_cert.json`](certs/cov5_N7_cert.json) | [`cov5_N7.npy`](coords/cov5_N7.npy) |  |
| `8` | `18` | `0.333333333277` | **`70.528779369°`** | [`cov5_N8_cert.json`](certs/cov5_N8_cert.json) | [`cov5_N8.npy`](coords/cov5_N8.npy) |  |
| `9` | `24` | `0.377964472970` | **`67.792345704°`** | [`cov5_N9_cert.json`](certs/cov5_N9_cert.json) | [`cov5_N9.npy`](coords/cov5_N9.npy) |  |
| `10` | `32` | `0.447213595500` | **`63.434948823°`** | [`cov5_N10_cert.json`](certs/cov5_N10_cert.json) | [`cov5_N10.npy`](coords/cov5_N10.npy) | 5D cross-polytope: arccos(1/sqrt(5))=63.434949 deg |
| `11` | `44` | `0.455908873609` | **`62.876571984°`** | [`cov5_N11_cert.json`](certs/cov5_N11_cert.json) | [`cov5_N11.npy`](coords/cov5_N11.npy) |  |
| `12` | `50` | `0.496552970859` | **`60.227792776°`** | [`cov5_N12_cert.json`](certs/cov5_N12_cert.json) | [`cov5_N12.npy`](coords/cov5_N12.npy) |  |
| `13` | `62` | `0.498364334200` | **`60.108155906°`** | [`cov5_N13_cert.json`](certs/cov5_N13_cert.json) | [`cov5_N13.npy`](coords/cov5_N13.npy) |  |
| `14` | `80` | `0.509739686181` | **`59.353508074°`** | [`cov5_N14_cert.json`](certs/cov5_N14_cert.json) | [`cov5_N14.npy`](coords/cov5_N14.npy) |  |
| `15` | `86` | `0.514878129490` | **`59.010690660°`** | [`cov5_N15_cert.json`](certs/cov5_N15_cert.json) | [`cov5_N15.npy`](coords/cov5_N15.npy) |  |
| `16` | `96` | `0.548493079604` | **`56.736306764°`** | [`cov5_N16_cert.json`](certs/cov5_N16_cert.json) | [`cov5_N16.npy`](coords/cov5_N16.npy) |  |
| `17` | `106` | `0.561581245016` | **`55.834777943°`** | [`cov5_N17_cert.json`](certs/cov5_N17_cert.json) | [`cov5_N17.npy`](coords/cov5_N17.npy) |  |
| `18` | `120` | `0.562901623671` | **`55.743297168°`** | [`cov5_N18_cert.json`](certs/cov5_N18_cert.json) | [`cov5_N18.npy`](coords/cov5_N18.npy) |  |
| `19` | `134` | `0.581138533626` | **`54.469339067°`** | [`cov5_N19_cert.json`](certs/cov5_N19_cert.json) | [`cov5_N19.npy`](coords/cov5_N19.npy) |  |
| `20` | `142` | `0.590177339161` | **`53.830406265°`** | [`cov5_N20_cert.json`](certs/cov5_N20_cert.json) | [`cov5_N20.npy`](coords/cov5_N20.npy) |  |
| `21` | `156` | `0.611367027133` | **`52.311586304°`** | [`cov5_N21_cert.json`](certs/cov5_N21_cert.json) | [`cov5_N21.npy`](coords/cov5_N21.npy) |  |
| `22` | `172` | `0.621299856831` | **`51.588880838°`** | [`cov5_N22_cert.json`](certs/cov5_N22_cert.json) | [`cov5_N22.npy`](coords/cov5_N22.npy) |  |
| `23` | `188` | `0.628871136731` | **`51.033113929°`** | [`cov5_N23_cert.json`](certs/cov5_N23_cert.json) | [`cov5_N23.npy`](coords/cov5_N23.npy) |  |
| `24` | `206` | `0.634511018488` | **`50.616272949°`** | [`cov5_N24_cert.json`](certs/cov5_N24_cert.json) | [`cov5_N24.npy`](coords/cov5_N24.npy) |  |
| `25` | `224` | `0.640658111941` | **`50.159089229°`** | [`cov5_N25_cert.json`](certs/cov5_N25_cert.json) | [`cov5_N25.npy`](coords/cov5_N25.npy) |  |
| `26` | `234` | `0.647977990479` | **`49.610676066°`** | [`cov5_N26_cert.json`](certs/cov5_N26_cert.json) | [`cov5_N26.npy`](coords/cov5_N26.npy) |  |
| `27` | `238` | `0.652735763596` | **`49.251814289°`** | [`cov5_N27_cert.json`](certs/cov5_N27_cert.json) | [`cov5_N27.npy`](coords/cov5_N27.npy) |  |
| `28` | `250` | `0.657813886830` | **`48.866640277°`** | [`cov5_N28_cert.json`](certs/cov5_N28_cert.json) | [`cov5_N28.npy`](coords/cov5_N28.npy) |  |
| `29` | `264` | `0.668550296833` | **`48.044725615°`** | [`cov5_N29_cert.json`](certs/cov5_N29_cert.json) | [`cov5_N29.npy`](coords/cov5_N29.npy) |  |
| `30` | `282` | `0.674932654854` | **`47.551079314°`** | [`cov5_N30_cert.json`](certs/cov5_N30_cert.json) | [`cov5_N30.npy`](coords/cov5_N30.npy) |  |
| `31` | `294` | `0.680892792511` | **`47.086551547°`** | [`cov5_N31_cert.json`](certs/cov5_N31_cert.json) | [`cov5_N31.npy`](coords/cov5_N31.npy) |  |
| `32` | `300` | `0.703845671335` | **`45.263637127°`** | [`cov5_N32_cert.json`](certs/cov5_N32_cert.json) | [`cov5_N32.npy`](coords/cov5_N32.npy) | 5-cube has rho=63.434949 deg; optimal covering crushes it |
| `40` | `452` | `0.719907598666` | **`43.953147860°`** | [`cov5_N40_cert.json`](certs/cov5_N40_cert.json) | [`cov5_N40.npy`](coords/cov5_N40.npy) | D5 root polytope benchmark (rho=50.768480 deg) |

</details>

<details>
<summary><strong>D = 6 (S<sup>5</sup>) — 19 Certified Coverings (4,060 Simplices)</strong></summary>

| `N` | Simplices | Certified `cos(rho) >=` | Certified `rho_ub` (deg) | Certificate | Coordinates | Notes |
| :---: | :---: | :---: | :---: | :--- | :--- | :--- |
| `7` | `7` | `0.166666666628` | **`80.405931775°`** | [`cov6_N7_cert.json`](certs/cov6_N7_cert.json) | [`cov6_N7.npy`](coords/cov6_N7.npy) | regular 6-simplex: arccos(1/6)=80.405932 deg |
| `8` | `16` | `0.235702260365` | **`76.366977776°`** | [`cov6_N8_cert.json`](certs/cov6_N8_cert.json) | [`cov6_N8.npy`](coords/cov6_N8.npy) |  |
| `9` | `24` | `0.267261241888` | **`74.498640435°`** | [`cov6_N9_cert.json`](certs/cov6_N9_cert.json) | [`cov6_N9.npy`](coords/cov6_N9.npy) |  |
| `10` | `36` | `0.316227765983` | **`71.565051179°`** | [`cov6_N10_cert.json`](certs/cov6_N10_cert.json) | [`cov6_N10.npy`](coords/cov6_N10.npy) |  |
| `11` | `48` | `0.353553390567` | **`69.295188947°`** | [`cov6_N11_cert.json`](certs/cov6_N11_cert.json) | [`cov6_N11.npy`](coords/cov6_N11.npy) |  |
| `12` | `64` | `0.408248290464` | **`65.905157448°`** | [`cov6_N12_cert.json`](certs/cov6_N12_cert.json) | [`cov6_N12.npy`](coords/cov6_N12.npy) | 6D cross-polytope: arccos(1/sqrt(6))=65.905157 deg |
| `13` | `80` | `0.425325404119` | **`64.828737832°`** | [`cov6_N13_cert.json`](certs/cov6_N13_cert.json) | [`cov6_N13.npy`](coords/cov6_N13.npy) |  |
| `14` | `140` | `0.440958551814` | **`63.834943484°`** | [`cov6_N14_cert.json`](certs/cov6_N14_cert.json) | [`cov6_N14.npy`](coords/cov6_N14.npy) |  |
| `15` | `129` | `0.449406740240` | **`63.294372610°`** | [`cov6_N15_cert.json`](certs/cov6_N15_cert.json) | [`cov6_N15.npy`](coords/cov6_N15.npy) |  |
| `16` | `168` | `0.467510126563` | **`62.127205530°`** | [`cov6_N16_cert.json`](certs/cov6_N16_cert.json) | [`cov6_N16.npy`](coords/cov6_N16.npy) |  |
| `17` | `200` | `0.469968738486` | **`61.967732698°`** | [`cov6_N17_cert.json`](certs/cov6_N17_cert.json) | [`cov6_N17.npy`](coords/cov6_N17.npy) |  |
| `18` | `245` | `0.471405533871` | **`61.874428481°`** | [`cov6_N18_cert.json`](certs/cov6_N18_cert.json) | [`cov6_N18.npy`](coords/cov6_N18.npy) |  |
| `19` | `267` | `0.482789398057` | **`61.132258970°`** | [`cov6_N19_cert.json`](certs/cov6_N19_cert.json) | [`cov6_N19.npy`](coords/cov6_N19.npy) |  |
| `20` | `305` | `0.500125411118` | **`59.991702520°`** | [`cov6_N20_cert.json`](certs/cov6_N20_cert.json) | [`cov6_N20.npy`](coords/cov6_N20.npy) |  |
| `21` | `340` | `0.503968313016` | **`59.737109396°`** | [`cov6_N21_cert.json`](certs/cov6_N21_cert.json) | [`cov6_N21.npy`](coords/cov6_N21.npy) |  |
| `22` | `389` | `0.508538248729` | **`59.433487811°`** | [`cov6_N22_cert.json`](certs/cov6_N22_cert.json) | [`cov6_N22.npy`](coords/cov6_N22.npy) |  |
| `23` | `387` | `0.521066125769` | **`58.596207690°`** | [`cov6_N23_cert.json`](certs/cov6_N23_cert.json) | [`cov6_N23.npy`](coords/cov6_N23.npy) |  |
| `24` | `435` | `0.529175213100` | **`58.050255776°`** | [`cov6_N24_cert.json`](certs/cov6_N24_cert.json) | [`cov6_N24.npy`](coords/cov6_N24.npy) |  |
| `32` | `780` | `0.590436696387` | **`53.811996373°`** | [`cov6_N32_cert.json`](certs/cov6_N32_cert.json) | [`cov6_N32.npy`](coords/cov6_N32.npy) | S^5 32-point high-D covering benchmark |

</details>

---

## Citation & Archival Identifiers

If you use these exact rational spherical covering certificates, `.npy` coordinate arrays, or `verify_coverings.py`, please cite this archival dataset (machine-readable metadata in [`CITATION.cff`](CITATION.cff) and [`codemeta.json`](codemeta.json)):

- **Zenodo `v1.0.0` Version DOI:** [`10.5281/zenodo.25108994`](https://doi.org/10.5281/zenodo.25108994)
- **Zenodo Concept DOI (all versions / latest):** [`10.5281/zenodo.25108993`](https://doi.org/10.5281/zenodo.25108993)
- **GitHub Archival Release:** [`v1.0.0`](https://github.com/inSeas0n/high-d-spherical-coverings/releases/tag/v1.0.0)

```bibtex
@dataset{endres2026highdsphericalcoverings,
  author       = {Endres, Jordan D.},
  title        = {{Eighty-Six Exact-Verified Spherical Coverings of S^3, S^4, and S^5 with Degree-1 Ray-Shooting Rational Certificates}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.25108994},
  url          = {https://doi.org/10.5281/zenodo.25108994}
}
```

## Licensing & Attribution

- **Data, Coordinates & Certificates (`certs/`, `coords/`, `high_d_covering_table.json`, `SHA256SUMS.txt`):** Dedicated to the public domain under [`CC0-1.0`](LICENSE-DATA-CC0).
- **Verification Code (`verify_coverings.py`, `.github/workflows/ci.yml`):** Licensed under the [`MIT`](LICENSE) License ([`LICENSE-MIT`](LICENSE-MIT), `Copyright (c) 2026 Jordan D. Endres`).
- **Author:** Jordan D. Endres (`Independent Researcher`, [jordanendres.com](https://jordanendres.com), [@inSeas0n](https://github.com/inSeas0n), [ORCID `0009-0007-1081-324X`](https://orcid.org/0009-0007-1081-324X), `jdendres93@gmail.com`).
- **AI Assistance Disclosure:** Computational search, certificate engineering, and verification tooling were developed with assistance from **Gemini 4 Neon xHigh**; all mathematical proofs, exact rational certificates, and empirical verification results were independently machine-checked and human-verified by Jordan D. Endres.
- **Affiliation Disclaimer:** This work is independent research by Jordan D. Endres and is not affiliated with, endorsed by, sponsored by, or officially connected to Google LLC, Google DeepMind, or Alphabet Inc. Any references to Gemini or Google products denote third-party tools used or evaluated; all trademarks belong to their respective owners.
