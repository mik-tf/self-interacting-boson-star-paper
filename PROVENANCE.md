# Provenance

Paper: "Turning-curve monotonicity, non-monotonic critical amplitude, and radial stability of four-dimensional self-interacting boson stars", author Michaël Perreault. Dates are local time (UTC-5). Commits are those of the research repository.

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-25 | Symbolic CAS derivation of 86 zero-residual identities (`code/derive_csw_identities.py`), two-dimensional MVT interval jet infrastructure (`code/csw_common.h`), and turning-corridor witness tables (`code/csw_corridor.h`). | the commits that add this folder |
| 2026-12-25 | Standalone directed-rounding C99 interval certifier (`code/csw_turning_cert.c`, outward-rounded decimal printing via `fesetround`, zero external math functions, zero FMA/hwsqrt/x87), 10 high-precision benchmarks ($\Lambda \in \{0, 1, 2, 5, 10, 15, 20, 30, 50, 100\}$), 8-slab uniform-rectangle corridor $[0.2670, 0.2740] \times [0, 2]$, 12-shard M1 gap-closure uniqueness certification on $[0.2670, 0.2740]$ at $\Lambda \in \{0, 1, 2\}$, direct Plücker plus degree-3 Riccati stability/isolation certifications, 8 paired control plus sabotage tests, and `-O0 == -O2` byte-identity verification on spot, sabotage, $\Lambda \le 50$ benchmarks, and sample gap shard. | the commits that add this folder |
| 2026-12-25 | Manuscript (`paper.md`), companion introduction (`intro/intro.md`), publication figures, literature/news/Zulip/bibliography checks, Round 1 independent review response, Residual-Risk Upgrades 1-3 boundary-hypothesis audit (`results/residual_risk_audit_2026-12-25.txt`, 1,260 boundary points, 0 failures), and reproducible verification suite (`code/replay.sh`, `code/run_cert.sh`, `results/SHA256SUMS`). | the commits that add this folder |

Working records (literature, news, Zulip, and bibliography checks) are kept in the research repository outside any public release file list. The certified program outputs and SHA-256 checksums are in `results/` and `results/SHA256SUMS`.

## Authorship

- Named author: Michaël Perreault, ORCID 0009-0003-0017-7658.
- AI tools were used under the author's direction, as described in the paper (`Claude (Anthropic)` and `Gemini (Google)`). None of them is a named author.
- Prior work by others is cited in the paper.
