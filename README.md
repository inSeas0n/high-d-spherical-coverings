<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/hero-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/hero-light.svg">
    <img alt="Higher-Dimensional Spherical Coverings (v1.0.0: 86 exact 0-drift Degree-1 certified coverings spanning 12,385 simplices across S^3, S^4, and S^5)" src="assets/hero-light.svg" width="100%">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/inSeas0n/high-d-spherical-coverings/releases/tag/v1.0.0"><img src="https://img.shields.io/github/v/release/inSeas0n/high-d-spherical-coverings?style=flat-square&color=e5a000&label=Release" alt="Release v1.0.0"></a>
  <a href="https://doi.org/10.5281/zenodo.25108994"><img src="https://img.shields.io/badge/v1.0.0_DOI-10.5281%2Fzenodo.25108994-e5a000?style=flat-square" alt="v1.0.0 DOI"></a>
  <a href="https://github.com/inSeas0n/high-d-spherical-coverings/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/inSeas0n/high-d-spherical-coverings/ci.yml?branch=main&style=flat-square&label=CI" alt="CI Status"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT_%2F_CC0--1.0-3085ff?style=flat-square" alt="License: MIT / CC0-1.0"></a>
  <a href="https://jordanendres.com/records#spherical-coverings"><img src="https://img.shields.io/badge/Showcase-jordanendres.com-7472fe?style=flat-square" alt="Interactive Showcase"></a>
</p>

<!-- fleet:constellation:start -->
> **[@inSeas0n Research Constellation](https://github.com/inSeas0n)** · [Pillar I · Geometry](https://jordanendres.com/records) · Related: [`lattice-covering-records`](https://github.com/inSeas0n/lattice-covering-records) · [`spherical-codes-records`](https://github.com/inSeas0n/spherical-codes-records) · [`grassmannian-records`](https://github.com/inSeas0n/grassmannian-records) · [Agent Index](llms.txt) · [All 16 Repos](https://github.com/inSeas0n/inSeas0n/blob/main/docs/CATALOG.md)
<!-- fleet:constellation:end -->

# Higher-Dimensional Spherical Coverings ($`S^3`$, $`S^4`$, $`S^5`$)

This self-contained archival repository provides **86 exact 0-drift Degree-1 Ray-Shooting certified spherical coverings** spanning **12,385 oriented simplices** across the unit spheres $`S^3`$, $`S^4`$, and $`S^5`$. Every covering is independently verified with **zero external dependencies** via a bare-stdlib Python 3 exact rational Bareiss/polar-polytope checker and 14 built-in negative tamper controls (including 2-sheet and 4-sheet branched covers).

| Ambient Dim $`D`$ | Sphere | Certified Coverings | $`N`$ Values Covered | Oriented Simplices | Certified Radius UB Range (`cert_deg_ub`) |
| :---: | :---: | :---: | :--- | :---: | :--- |
| **`4`** | $`S^3`$ | **39** | `5..40, 48, 60, 64` | **4,053** | `28.940811°` (`N=64`) to `75.522488°` (`N=5`) |
| **`5`** | $`S^4`$ | **28** | `6..32, 40` | **4,272** | `43.953148°` (`N=40`) to `78.463041°` (`N=6`) |
| **`6`** | $`S^5`$ | **19** | `7..24, 32` | **4,060** | `53.811996°` (`N=32`) to `80.405932°` (`N=7`) |
| **Total** | $`S^3, S^4, S^5`$ | **86** | **86 configurations** | **12,385** | **86/86 exact rational 0-drift verified** |

> **Epistemic Scope:** Certificates prove rigorous constructive upper bounds on optimal spherical covering radius $`\rho^{\ast}(D, N)`$ (and lower bounds on convex-hull volume) for explicit rationalized point sets — not global optimality proofs outside known exact polytopes.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/coverings-chart-dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/coverings-chart-light.svg">
    <img alt="Certified covering radius upper bounds across 86 exact Degree-1 spherical coverings on S^3, S^4, and S^5 spanning 12,385 oriented simplices" src="assets/coverings-chart-light.svg" width="100%">
  </picture>
</p>

## Quickstart & Independent Verification (Zero Dependencies)

```bash
# 1. Verify all 86 exact rational certs, 12,385 simplices, .npy parity, 14 tamper gates & SHA-256
python3 verify_coverings.py --check-sha256

# 2. Machine-readable JSON audit report
python3 verify_coverings.py --check-sha256 --json

# 3. Verify a single certificate and its companion .npy coordinate array
python3 verify_coverings.py --cert certs/cov4_N24_cert.json --npy coords/cov4_N24.npy
```

## Deep-Dive Documentation

- **[7-Page `CC-BY-4.0` Preprint PDF](https://jordanendres.com/papers/high-d-spherical-coverings.pdf)** ([`paper/main.tex`](paper/main.tex)) — Full v1.0.0 monograph covering exact Bareiss polar polytopes, Degree-1 Ray-Shooting & 86 certs.
- **[`docs/RECORDS.md`](docs/RECORDS.md)** — Complete 86-record catalog across $`S^3`$ (`39`), $`S^4`$ (`28`), and $`S^5`$ (`19`) with exact `cos(rho)` lower bounds, degree upper bounds, and direct certificate/coordinate links.
- **[`docs/METHODOLOGY.md`](docs/METHODOLOGY.md)** — Full 6-step exact Bareiss/polar-polytope & Degree-1 Ray-Shooting proof guarantee, 14-case negative tamper suite, and archive layout.
- **[`llms.txt`](llms.txt) & [`AGENTS.md`](AGENTS.md)** — Machine discovery card (epistemic tiers, DOIs, key paths) and agent verification invariants.
- **Data & Catalog:** [`high_d_covering_table.json`](high_d_covering_table.json) · [`certs/`](certs/) (`86` JSON witnesses) · [`coords/`](coords/) (`86` float64 `.npy` arrays) · [`SHA256SUMS.txt`](SHA256SUMS.txt).

## Citation

**Author:** Jordan D. Endres (Independent Researcher · [jordanendres.com](https://jordanendres.com) · ORCID [`0009-0007-1081-324X`](https://orcid.org/0009-0007-1081-324X) · `jdendres93@gmail.com`)<br>
**DOIs:** `v1.0.0` [`10.5281/zenodo.25108994`](https://doi.org/10.5281/zenodo.25108994) · Concept [`10.5281/zenodo.25108993`](https://doi.org/10.5281/zenodo.25108993) · Metadata: [`CITATION.cff`](CITATION.cff) · [`codemeta.json`](codemeta.json) · [`.zenodo.json`](.zenodo.json)

<details>
<summary><strong>BibTeX (v1.0.0)</strong></summary>

```bibtex
@dataset{endres2026highdsphericalcoverings,
  author       = {Jordan D. Endres},
  title        = {Eighty-Six Exact-Verified Spherical Coverings of S^3, S^4, and S^5 with Degree-1 Ray-Shooting Rational Certificates},
  year         = {2026},
  month        = dec,
  version      = {1.0.0},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25108994},
  url          = {https://doi.org/10.5281/zenodo.25108994}
}
```

</details>

## Licensing & Disclosures

- **Data, Coordinates & Certificates (`certs/`, `coords/`, `high_d_covering_table.json`, `SHA256SUMS.txt`):** Public domain under [`CC0-1.0`](LICENSE-DATA-CC0).
- **Verification Code (`verify_coverings.py`, `.github/workflows/ci.yml`):** Open-source under [`MIT`](LICENSE) ([`LICENSE-MIT`](LICENSE-MIT)).

*AI Assistance Disclosure: Computational search, certificate engineering, and exact verification tooling are developed with AI assistance (**Gemini 4 Neon xHigh**); all mathematical statements, 86 exact rational certificates, and empirical verification results are independently machine-verified and human-reviewed.*

*Affiliation Disclaimer: This work is independent research by Jordan D. Endres and is not affiliated with, endorsed by, sponsored by, or officially connected to Google LLC, Google DeepMind, Alphabet Inc., or Springer Nature / Nature Portfolio. Preprints are self-published independent technical reports; any references to Gemini or Google products denote third-party tools used or evaluated, and all trademarks belong to their respective owners.*
