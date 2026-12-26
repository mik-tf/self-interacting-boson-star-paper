# Turning-curve monotonicity, non-monotonic critical amplitude, and radial stability of four-dimensional self-interacting boson stars

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-26.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25661451.svg)](https://doi.org/10.5281/zenodo.25661451)

(DOI: [10.5281/zenodo.25661451](https://doi.org/10.5281/zenodo.25661451))

A computer-assisted proof for the two-parameter ground-state family of four-dimensional spherically symmetric Colpi-Shapiro-Wasserman (CSW) self-interacting boson stars with potential `U(phi) = phi^2 + (1/2) Lambda phi^4` (`Lambda >= 0`, `sigma_0 > 0`).

## Main results

- **Exact First Law and zero-gap corridor monotonicity (Theorem 1.1):** Every smooth equilibrium family satisfies `dM = omega_0 dN + I_Lambda dLambda` with `I_Lambda > 0`. On the 8-slab uniform-rectangle corridor `[0.2670, 0.2740] x [0, 2]`, `M_sigma > 0` on the left wall, `M_sigma < 0` on the right wall, and `M_Lambda >= 0.02304 > 0` throughout, proving strict growth of `M_max^cor(Lambda)` for every real `Lambda in [0, 2]`. Gap-closure certification (3,061 leaves) locates the unique corridor maximiser at `Lambda in {0, 1, 2}` and proves strict non-monotonicity `sigma_c(0) <= 0.271105 < 0.271571 <= sigma_c(1)` and `sigma_c(2) <= 0.269066 < 0.271571 <= sigma_c(1)`.
- **High-precision turning-point benchmarks and concavity (Theorem 1.2):** Across ten benchmarks `Lambda in {0, 1, 2, 5, 10, 15, 20, 30, 50, 100}`, turning windows and First Law slopes are certified, with strict concavity `M_{sigma,sigma} < 0` on `Lambda <= 20` and normalized peak ratios `M_max(Lambda)/sqrt(Lambda)` descending across the nine positive benchmarks toward the numerical CSW TOV value `0.217533`.
- **Direct radial stability and spectral isolation (Theorem 1.3):** Exact self-adjoint `2x2` Sturm-Liouville reduction, five-component Plucker lift, and degree-3 exterior matrix Riccati closure certify `N_{<0} = 0` sub-critical stability and `N_{<0} = 1` super-critical instability across `Lambda <= 20`, plus turning-point spectral isolation (`N_{<-0.002} = 0`, `N_{<+0.002} = 1`) across `Lambda <= 15`.

## Contents

- `self-interacting-boson-star-paper.pdf` and `paper.md`: the research paper.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`) and figure (`intro/figures/fig1_csw_boost.py`).
- `figures/`: the manuscript figures and `figures/make_figures.py`.
- `code/`: SymPy identity verifier (`code/derive_csw_identities.py`), standalone directed-rounding C99 interval certifier (`code/csw_turning_cert.c`, `code/csw_common.h`, `code/csw_corridor.h`), 28-digit `mpmath` cross-check (`code/mpmath_crosscheck.py`), and verification scripts (`code/replay.sh`, `code/run_cert.sh`).
- `results/`: certified outputs (`results/results_bench.txt`, `results/results_corridor.txt`, `results/results_gap.txt`, `results/results_spot.txt`), audits and cross-checks (`results/derive_csw_identities.txt`, `results/mpmath_crosscheck.txt`, `results/audit_cert.txt`, `results/residual_risk_audit_2026-12-25.txt`), and `results/SHA256SUMS`.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `nm`, and Python 3 (with `sympy` and `mpmath`):

```bash
bash code/replay.sh quick
bash code/replay.sh all
bash code/run_cert.sh
```

`code/replay.sh quick` verifies `results/SHA256SUMS`, runs the 86-identity SymPy script, compiles `code/csw_turning_cert.c` at both `-O0` and `-O2` with strict IEEE-754 flags (`-ffp-contract=off -mno-fma -mno-80387 -fno-builtin`), checks zero FMA/hwsqrt/x87/external math symbols, verifies `-O0 == -O2` byte-identity on benchmarks `Lambda in {0, 1, 2}` and all 8 paired control/sabotage tests, and runs the 28-digit `mpmath` cross-check. `code/replay.sh all` and `code/run_cert.sh` perform the full benchmark, 12-shard gap-closure, and 8-slab corridor certifications and extended `-O0 == -O2` checks.

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
