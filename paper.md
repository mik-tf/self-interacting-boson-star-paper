---
title: "Turning-curve monotonicity, non-monotonic critical amplitude, and radial stability of four-dimensional self-interacting boson stars"
author: "Michaël Perreault"
description: "A computer-assisted proof of the exact First Law, strict turning-curve mass monotonicity on a zero-gap two-dimensional corridor, critical-amplitude non-monotonicity, and radial linear stability across the turning point for four-dimensional Colpi-Shapiro-Wasserman self-interacting boson stars."
date: "2026-12-27"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Self-interacting four-dimensional boson stars"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We give a computer-assisted proof for four-dimensional spherically symmetric Colpi-Shapiro-Wasserman (CSW) ground-state boson stars with potential $U(\phi) = \phi^2 + \frac{1}{2}\Lambda\phi^4$ ($\Lambda \ge 0$, central amplitude $\sigma_0 > 0$). First, 86 exact zero-residual symbolic identities verify the First Law $dM = \omega_0\,dN + I_\Lambda\,d\Lambda$ with $I_\Lambda > 0$, the self-adjoint $2 \times 2$ Sturm-Liouville pulsation reduction $\mathcal{L}(\sigma_0, \Lambda)$ on nodeless ground states with essential spectrum $[(1-\omega_0)^2/C_\infty, \infty)$ in origin gauge (equivalently $[(1-\omega_0)^2, \infty)$ in physical gauge $H_{\mathrm{phys}} = H/\sqrt{C_\infty}$) for all $\Lambda \ge 0$, its five-component Plücker lift, and the formal algebraic cancellation of all $1/\varepsilon$ singularities and $\Lambda$-terms in the supplied small-amplitude Newtonian and turning-point Wronskian expansions. Second, deterministic directed-rounding C99 interval arithmetic (no external math functions except `libm` `fesetround` for outward-rounded printing with checked return codes and MXCSR FTZ/DAZ verification, zero FMA, zero hardware square-root, zero x87, `-O0 == -O2 == UBSan` byte-identity on benchmarks 0 to 2 and sabotage) certifies an 8-slab corridor $\mathcal{R} = [0.2670, 0.2740] \times [0, 2]$ where $M_\sigma > 0$ on the left wall, $M_\sigma < 0$ on the right wall, and $M_\Lambda \ge 0.02304 > 0$ throughout, proving strict monotonicity of $M_{\max}^{\mathrm{cor}}(\Lambda)$ on $\Lambda \in [0, 2]$, plus a 3,293-leaf gap-closure certificate locating the unique $\sigma_c(\Lambda)$ inside each window at $\Lambda \in \{0, 1, 2\}$. Third, across $\Lambda \in \{0, 1, 2, 5, 10, 15, 20, 30, 50, 100\}$, we certify turning-point enclosures, concavity $M_{\sigma\sigma} < 0$ ($\Lambda \le 20$), critical-amplitude non-monotonicity $\sigma_c(0) \le 0.271105 < 0.271571 \le \sigma_c(1)$ and $\sigma_c(2) \le 0.269066 < 0.271571 \le \sigma_c(1)$, ratios $M_{\max}(\Lambda)/\sqrt{\Lambda}$ descending toward the numerical CSW TOV value $0.217533$, Plücker plus Riccati radial stability ($N_{<0} = 0$ sub-critical) and instability ($N_{<0} = 1$ super-critical) for $\Lambda \le 20$, and coordinate-gauge turning-point spectral isolation ($N_{<-0.002} = 0$, $N_{<+0.002} = 1$) at the exact window midpoints for $\Lambda \le 15$.

**Keywords.** self-interacting boson stars, Colpi-Shapiro-Wasserman model, Einstein-Klein-Gordon equations, First Law, turning curve, radial stability, Sturm-Liouville Morse index, computer-assisted proof.

*Version 1.1, 2026-12-27 (revises Version 1.0.1 of 2026-12-26: supplies explicit weighted-contraction estimates including the metric variables $(A, C)$, graph-normal orientation $\partial_{\tilde{\omega}} G < 0$, radial ground-state monotonicity, and funnel-compatible gluing across equal and differing matching radii in Lemma 2.2; verifies all 7/7 interior slab joins by exact-interface membership with zero-gap $\sigma_0$-coverage and aligns affine point-exit and anchor centers in `csw_common.h` and `csw_turning_cert.c`; restores the asymptotic weight $C_\infty$ distinguishing coordinate-gauge essential spectrum $[(1-\omega_0)^2/C_\infty, \infty)$ and outward-enclosed rational shifts $\pm 1/500$ from physical gauge $H_{\mathrm{phys}} = H/\sqrt{C_\infty}$; restricts (3.1) to nodeless backgrounds, explicitly inherits non-decay in Lemma 4.1(3), supplies the 2D regular-solution-space dimension proof, and states the Morse-index lowest-eigenvalue criterion without inferring $N_{<0}(\sigma_c, \Lambda) = 0$ directly from the midpoint count; includes the degree-10 Taylor remainder in `p_pt` in both spectral forcing paths; zero-initializes unused `J2` slots and result structs; adds CLI validation, `fesetround` return checks, and MXCSR FTZ/DAZ checks; fixes exact midpoint division `/ 2000000` in Table 5; and re-certifies all benchmarks, slabs, and gap shards with `-O0 == -O2 == UBSan` parity). DOI: [10.5281/zenodo.25661451](https://doi.org/10.5281/zenodo.25661451). Preprint. CC BY 4.0.*

# Introduction {#sec.intro}

Static, spherically symmetric, horizonless equilibria of a massive complex scalar field minimally coupled to four-dimensional Einstein gravity were introduced numerically by Kaup [Kau68] and Ruffini and Bonazzola [RB69] for the free-field potential $U(\phi) = \phi^2$. These mini-boson stars attain a maximum ADM mass $M_{\max}(0) \approx 0.633\,M_{\mathrm{Pl}}^2/\mu$ at a critical central amplitude $\sigma_c(0) \approx 0.271058$ in the normalization $\sigma = \sqrt{8\pi}\,|\Phi|$. Colpi, Shapiro, and Wasserman [CSW86] generalized the model by adding a repulsive quartic self-interaction term $\frac{\Lambda}{2}\phi^4$ ($\Lambda \ge 0$), showing numerically that repulsive scalar pressure lifts the maximum mass into the astrophysical Chandrasekhar scaling $M_{\max}(\Lambda) \sim 0.22\,\sqrt{\Lambda}\,M_{\mathrm{Pl}}^2/\mu$ as $\Lambda \to \infty$.

Linear radial ($\ell = 0$) stability of boson stars was investigated numerically and variationally by Friedberg, Lee, and Pang [FLP87], Gleiser [Gle88], Gleiser and Watkins [GW89], Lee and Pang [LP89], Seidel and Suen [SS90], and Kusmartsev, Mielke, and Schunck [Kus91], and surveyed by Jetzer [Jet92] and Liebling and Palenzuela [LP12]. On the analytical side, Bizoń and Wasserman [BW00] proved existence of infinitely many radial mini-boson bound states by shooting, Kain [Kai21] formulated a compact two-field radial pulsation system for general scalar potentials, Chávez Nambo, Diez-Tejedor, Roque, and Sarbach [CDRS24] studied nonrelativistic self-interacting boson stars, and Santos, Benone, and Herdeiro [SBH24] compared radial turning points across bosonic star families numerically. In our prior work [Per26], we established a computer-assisted proof of global radial stability and instability on the non-interacting slice $\Lambda = 0$ across $\sigma_0 \in (0, 0.400]$.

A literature search conducted on 25 December 2026 across arXiv, Crossref, Zenodo, GitHub, Hexagon, general web search, and the static Lean Zulip archive through 25 October 2026 (with OpenAlex returning HTTP 429 rate-limit errors during automated queries, and Google Scholar, MathSciNet, and zbMATH not separately queried) found no prior computer-assisted proof certifying two-parameter turning-curve monotonicity, critical-amplitude non-monotonicity, or direct Sturm-Liouville Morse-index stability for relativistic self-interacting boson stars. The present paper extends the exact analytical and directed-rounding interval architecture of [Per26] from the one-dimensional slice $\Lambda = 0$ to the two-parameter $(\sigma_0, \Lambda)$ Colpi-Shapiro-Wasserman family, establishing three main theorems.

```{=latex}
\begin{theorem}[Exact First Law, zero-gap corridor monotonicity, and critical-amplitude non-monotonicity]\label{thm.corridor}
For every smooth two-parameter family of static, spherically symmetric, exponentially decaying ground-state CSW boson stars with potential $U(\phi) = \phi^2 + \frac{\Lambda}{2}\phi^4$, the ADM mass $M$, conserved Noether particle number $N$, and asymptotic physical frequency $\omega_0 \in (0, 1)$ satisfy the exact First Law
\[dM = \omega_0\,dN + I_\Lambda\,d\Lambda, \qquad I_\Lambda := \frac{H_\infty}{4}\int_0^\infty r^2 \frac{A(r)}{H(r)}\,\phi(r)^4\,dr > 0,\]
where $H_\infty = \lim_{r \to \infty} H(r) = \omega_0/\tilde{\omega} > 0$. Moreover, on the uniform two-dimensional rectangle $\mathcal{R} = [\sigma_L, \sigma_R] \times [0, 2] = [0.2670, 0.2740] \times [0, 2]$, partitioned without gap into eight exact rational slabs $[0.2670, 0.2740] \times [k/4, (k+1)/4]$ ($k = 0, \dots, 7$), ground-state equilibria exist with $\omega_0 < 1$, non-decaying frequency-variation mode $\phi_{\tilde{\omega}}$, strictly negative frequency slope $\partial_{\sigma_0}\omega_0(\sigma_0, \Lambda) < 0$, and strictly positive coupling derivative
\[\partial_\Lambda M(\sigma_0, \Lambda) \ge c_0 := 0.02304 > 0 \qquad \forall (\sigma_0, \Lambda) \in \mathcal{R},\]
together with $\partial_{\sigma_0} M(0.2670, \Lambda) > 0$ on the left wall and $\partial_{\sigma_0} M(0.2740, \Lambda) < 0$ on the right wall for all $\Lambda \in [0, 2]$. Consequently:
\begin{enumerate}[label=(\arabic*)]
\item For every real $\Lambda \in [0, 2]$, the mass function $\sigma_0 \mapsto M(\sigma_0, \Lambda)$ attains its maximum on $[0.2670, 0.2740]$ at an interior turning point $\sigma_c(\Lambda) \in (0.2670, 0.2740)$ satisfying $\partial_{\sigma_0} M(\sigma_c(\Lambda), \Lambda) = 0$.
\item Defining $M_{\max}^{\mathrm{cor}}(\Lambda) := \max_{\sigma_0 \in [0.2670, 0.2740]} M(\sigma_0, \Lambda)$, the corridor maximum mass is strictly increasing on $[0, 2]$ with explicit linear growth bound
\[M_{\max}^{\mathrm{cor}}(\Lambda_2) - M_{\max}^{\mathrm{cor}}(\Lambda_1) \ge c_0\,(\Lambda_2 - \Lambda_1) > 0 \qquad \forall\, 0 \le \Lambda_1 < \Lambda_2 \le 2.\]
\item At each coupling $\Lambda \in \{0, 1, 2\}$, gap-closure certification over $[0.2670, \sigma_L(\Lambda)]$ and $[\sigma_R(\Lambda), 0.2740]$ proves $\partial_{\sigma_0} M(\sigma_0, \Lambda) > 0$ on $[0.2670, \sigma_L(\Lambda)]$ and $\partial_{\sigma_0} M(\sigma_0, \Lambda) < 0$ on $[\sigma_R(\Lambda), 0.2740]$, locating the unique global maximiser $\sigma_c(\Lambda)$ of $M(\cdot, \Lambda)$ on $[0.2670, 0.2740]$ inside $(\sigma_L(\Lambda), \sigma_R(\Lambda))$. In particular, the critical central amplitude $\sigma_c(\Lambda)$ is strictly non-monotonic on $[0, 2]$:
\begin{align*}
\sigma_c(0) &\le 0.271105 < 0.271571 \le \sigma_c(1),\\
\sigma_c(2) &\le 0.269066 < 0.271571 \le \sigma_c(1),
\end{align*}
proving that mild repulsive quartic self-interaction initially raises $\sigma_c$ above $\sigma_c(0)$ before pulling it downward by $\Lambda = 2$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-corridor
label: PROVED
certificate: [results/results_corridor.txt, results/results_gap.txt, results/results_bench.txt, results/derive_csw_identities.txt]
-->

To resolve the turning curve across two full orders of magnitude of the quartic coupling and compare the certified peak masses with the Colpi-Shapiro-Wasserman strong-coupling scaling, we certify ten high-precision benchmark turning windows from $\Lambda = 0$ through $\Lambda = 100$.

```{=latex}
\begin{theorem}[High-precision turning-point benchmarks and concavity]\label{thm.bench}
At each of the ten benchmark couplings $\Lambda \in \{0, 1, 2, 5, 10, 15, 20, 30, 50, 100\}$, there exists an explicit certified rational turning window $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$ (tabulated in Tables~1 and~2) such that $\partial_{\sigma_0} M(\sigma_L, \Lambda) > 0$, $\partial_{\sigma_0} M(\sigma_R, \Lambda) < 0$, $\phi_{\tilde{\omega}}$ is non-decaying, and $\partial_\Lambda M(\sigma_0, \Lambda) > 0$ throughout $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$. Define the local turning-window maximum $M_{\max}(\Lambda) := \max_{\sigma_0 \in [\sigma_L(\Lambda), \sigma_R(\Lambda)]} M(\sigma_0, \Lambda)$; at $\Lambda \in \{0, 1, 2\}$, Theorem~\ref{thm.corridor}(3) implies $M_{\max}(\Lambda) = M_{\max}^{\mathrm{cor}}(\Lambda)$ identically. In addition:
\begin{enumerate}[label=(\arabic*)]
\item For every $\Lambda \in \{0, 1, 2, 5, 10, 15, 20\}$, the mass curve is strictly concave throughout $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$, with $\partial_{\sigma_0}^2 M(\sigma_0, \Lambda) < 0$ and $\partial_{\sigma_0}\omega_0(\sigma_0, \Lambda) < 0$, so the turning point $\sigma_c(\Lambda) \in (\sigma_L(\Lambda), \sigma_R(\Lambda))$ is unique and simple within the window, with outward-rounded certified enclosures for $M_{\max}(\Lambda)$ of width below $5 \times 10^{-7}$, ranging from $[0.63300079, 0.63300089]$ at $\Lambda = 0$ to $[1.14661542, 1.14661590]$ at $\Lambda = 20$.
\item For $\Lambda \in \{30, 50, 100\}$, the outward-rounded certified turning-point maxima satisfy
\begin{align*}
M_{\max}(30) &\in [1.33618714,\; 1.33619261], & M_{\max}(30)/\sqrt{30} &\in [0.243953,\; 0.243955],\\
M_{\max}(50) &\in [1.65221218,\; 1.65222215], & M_{\max}(50)/\sqrt{50} &\in [0.233658,\; 0.233660],\\
M_{\max}(100) &\in [2.25721319,\; 2.25733803], & M_{\max}(100)/\sqrt{100} &\in [0.225721,\; 0.225734].
\end{align*}
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-bench
label: PROVED
certificate: [results/results_bench.txt, results/results_gap.txt]
-->

*Remark (Strong-coupling scaling across the sampled benchmarks).* Across the nine positive benchmark couplings $\Lambda \in \{1, 2, 5, 10, 15, 20, 30, 50, 100\}$ in Table 1, the certified enclosures for $M_{\max}(\Lambda)/\sqrt{\Lambda}$ descend monotonically from $[0.664999, 0.665000]$ at $\Lambda = 1$ to $[0.225721, 0.225734]$ at $\Lambda = 100$, consistent with the numerical Colpi-Shapiro-Wasserman strong-coupling TOV value $0.21753349$ (`results/mpmath_crosscheck.txt`). Because Theorem 1.2 samples discrete couplings up to $\Lambda = 100$, the asymptotic limit $\lim_{\Lambda \to \infty} M_{\max}(\Lambda)/\sqrt{\Lambda}$ and global monotonicity of the ratio for all $\Lambda > 0$ are not proved here.

Our third theorem upgrades the linearized pulsation analysis to arbitrary $\Lambda \ge 0$ and directly certifies radial stability below the turning curve, single-mode instability above it, and spectral isolation across the turning point.

```{=latex}
\begin{theorem}[Self-adjoint CSW pulsation operator, Newtonian desingularization, and certified radial stability]\label{thm.spectral}
For every static spherical nodeless ($\phi > 0$) CSW equilibrium $(\sigma_0, \Lambda)$ with $\sigma_0 > 0$ and $\Lambda \ge 0$, an explicit invertible Liouville map transforms the linearized radial ($\ell = 0$) Einstein-Klein-Gordon equations into a formally self-adjoint $2 \times 2$ Sturm-Liouville system $\mathcal{L}(\sigma_0, \Lambda) v = \Omega_{\mathrm{coord}}^2 H^2 v = \Omega_{\mathrm{phys}}^2 H_{\mathrm{phys}}^2 v$ on $L^2((0,\infty), H^2 dr;\mathbb{C}^2)$ (where $H_{\mathrm{phys}} := H/H_\infty = H/\sqrt{C_\infty} \to 1$ as $r \to \infty$ and $\Omega_{\mathrm{phys}}^2 = C_\infty \Omega_{\mathrm{coord}}^2$) with the following properties:
\begin{enumerate}[label=(\arabic*)]
\item \textbf{Essential spectrum and formal Newtonian desingularization for all $\Lambda \ge 0$.} The essential spectrum is $[(1 - \omega_0)^2/C_\infty, \infty)$ for the origin-gauge operator $H^{-2}\mathcal{L}(\sigma_0, \Lambda)$, and identically $[(1 - \omega_0)^2, \infty)$ for the physical-gauge operator $H_{\mathrm{phys}}^{-2}\mathcal{L}(\sigma_0, \Lambda)$, for every $\Lambda \ge 0$. Under the conformal symplectic rescaling $x = \sqrt{\varepsilon}\,r$ ($\varepsilon = \sigma_0$) applied to the supplied small-amplitude asymptotic expansion, all $1/\varepsilon$ singularities cancel identically, every $\Lambda$-dependent entry of the rescaled Hamiltonian $\hat{H}(x; \varepsilon, \Lambda)$ vanishes at $\varepsilon = 0$ (with leading correction $+3\Lambda\varepsilon f^2$), and the formal asymptotic Riccati equation at $\varepsilon = 0$ reduces identically to the $\Lambda$-independent Newtonian CARE with symmetric stabilizing solution $K_\infty$ (closed-loop spectrum $\{-\hat{\kappa}, -\hat{\kappa}\}$); existence of the $\varepsilon \to 0^+$ limit and uniform differentiable tail error bounds are not proved by these algebraic identities alone.
\item \textbf{Static-tangent zero mode and transverse crossing slope.} Along any smooth ($C^2$) nodeless equilibrium branch $(\sigma_0, \Lambda)$ where the frequency-variation mode $\phi_{\tilde{\omega}}$ is non-decaying (Lemma~\ref{lem.wronskian}), the static-tangent vector $v_{\mathrm{stat}}(\sigma_0, \Lambda)$ solves $\mathcal{L}(\sigma_0, \Lambda) v_{\mathrm{stat}} = 0$ identically, and lies in $L^2$ if and only if $\partial_{\sigma_0} M(\sigma_0, \Lambda) = 0$. At every simple turning point $\sigma_c(\Lambda)$ where $\phi_{\tilde{\omega}}$ is non-decaying, $M_{\sigma\sigma} < 0$, and $\omega_{0,\sigma} < 0$, the zero eigenvalue $\Omega_{\mathrm{coord},*}^2(\sigma_0, \Lambda)$ is simple (spanned solely by $v_0 = v_{\mathrm{stat}}(\sigma_c, \Lambda)$ within the two-dimensional regular solution space) and (assuming differentiable asymptotic tail expansions matching the verified symbolic Wronskian cancellations) crosses zero transversely with negative coordinate-gauge slope
\[\frac{\partial \Omega_{\mathrm{coord},*}^2}{\partial \sigma_0}(\sigma_c, \Lambda) \int_0^\infty H(r)^2 \|v_0(r)\|^2 \, dr = -\frac{M_{\sigma\sigma}(\sigma_c, \Lambda)\,\omega_{0,\sigma}(\sigma_c, \Lambda)}{H_\infty\,\omega_0(\sigma_c, \Lambda)} < 0.\]
\item \textbf{Certified Plücker + Riccati stability, instability, and coordinate-gauge isolation.} At every benchmark coupling $\Lambda \in \{0, 1, 2, 5, 10, 15, 20\}$, direct five-component Plücker integration (enclosing the full degree-10 trajectory remainder in the forcing term) closed by a degree-3 matrix Riccati exterior tail certifies exact gauge-invariant Morse index $N_{<0}(\sigma_{\mathrm{sub}}, \Lambda) = 0$ at an explicit sub-critical anchor $\sigma_{\mathrm{sub}} < \sigma_L(\Lambda)$ and $N_{<0}(\sigma_{\mathrm{sup}}, \Lambda) = 1$ at an explicit super-critical anchor $\sigma_{\mathrm{sup}} > \sigma_R(\Lambda)$ (Table~4). Furthermore, for every $\Lambda \in \{0, 1, 2, 5, 10, 15\}$, shifted Plücker + Riccati certification with outward-enclosed exact rational coordinate-gauge shifts $\lambda_{\mathrm{shift}} \in \mathrm{irat}(\mp 1, 500)$ enclosing $\mp 1/500 = \mp 0.002$ at the exact turning-window midpoint $\bar{\sigma}_c(\Lambda) = (\sigma_L(\Lambda) + \sigma_R(\Lambda))/2$ proves $N_{<-1/500}(\bar{\sigma}_c, \Lambda) = 0$ and $N_{<+1/500}(\bar{\sigma}_c, \Lambda) = 1$, establishing that the unique simple eigenvalue in $[-1/500, +1/500)$ is the lowest eigenvalue $\Omega_{\mathrm{coord},0}^2(\bar{\sigma}_c, \Lambda)$ (no strictly lower modes below $-1/500$) and is isolated from the rest of the spectrum by $\Omega_{\mathrm{coord},1}^2 \ge +1/500$ (equivalently $\Omega_{\mathrm{phys},1}^2 \ge \frac{1}{500} C_\infty > 0$).
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-spectral
label: PROVED
certificate: [results/derive_csw_identities.txt, results/results_bench.txt]
-->

Figure 1 summarizes the global $(\Lambda, \sigma_0)$ phase sheet, the certified uniform-rectangle corridor on $\Lambda \in [0, 2]$ resolving the non-monotonicity peak $\sigma_c(1) > \sigma_c(0), \sigma_c(2)$, the certified Plücker stability/instability anchors across $\Lambda \le 20$, and the monotonic growth of $M_{\max}(\Lambda)$ alongside the sampled benchmark ratios $M_{\max}(\Lambda)/\sqrt{\Lambda}$ descending toward the numerical Colpi-Shapiro-Wasserman strong-coupling TOV value.

![Two-dimensional phase sheet, turning benchmarks, and maximum mass scaling of four-dimensional CSW self-interacting boson stars. Panel (a) shows the ten certified $\sigma_c(\Lambda)$ benchmark enclosures across $\Lambda \in \lbrack 0, 100 \rbrack$ (amber circles) connected by an interpolated turning-curve guide (solid black line) separating schematic sub-critical (blue) and super-critical (red) shading, the certified sub-critical $N_{<0}=0$ (blue circles) and super-critical $N_{<0}=1$ (red squares) Plücker anchors on $\Lambda \le 20$, and an inset zooming onto the certified 8-slab uniform-rectangle corridor $\lbrack 0.2670, 0.2740 \rbrack \times \lbrack 0, 2 \rbrack$ (teal shaded region) displaying the certified bulge $\sigma_c(1) > \sigma_c(0), \sigma_c(2)$. Panel (b) plots the certified maximum ADM mass $M_{\max}(\Lambda)$ (blue circles, left axis) and the normalized ratio $M_{\max}(\Lambda)/\sqrt{\Lambda}$ (teal squares, right axis) descending across the sampled benchmarks toward the numerical CSW strong-coupling TOV value $0.217533$ (dotted amber line).](figures/fig1_csw_turning_curve.pdf)

<!-- audio-description
Two-panel figure. Panel (a) shows the two-dimensional (Lambda, sigma_0) phase diagram for Lambda from 0 to 100 and sigma_0 from 0.02 to 0.335: an interpolated black turning-curve guide joining ten certified amber benchmark circles separates schematic light-blue sub-critical shading (with seven certified blue circular Plucker N<0 = 0 anchors on Lambda <= 20) from schematic light-red super-critical shading (with seven certified red square Plucker N<0 = 1 anchors on Lambda <= 20), and an inset zooms onto the teal 8-slab uniform rectangle [0.2670, 0.2740] x [0, 2] showing error-barred turning-point enclosures at Lambda = 0, 1, and 2 with an arrow highlighting the strict non-monotonicity sigma_c(1) > sigma_c(0), sigma_c(2). Panel (b) plots the certified maximum ADM mass M_max(Lambda) rising from 0.633 at Lambda = 0 to 2.257 at Lambda = 100 on the left blue axis, paired with the normalized ratio M_max(Lambda)/sqrt(Lambda) falling from 0.665 at Lambda = 1 to 0.226 at Lambda = 100 on the right teal axis toward a dotted amber horizontal line at the numerical CSW TOV value 0.217533.
-->

The rest of the paper develops the complete proof. Section 2 states the rational CSW background system, proves the exact First Law, and establishes the exterior Riccati funnel and shooting dichotomy. Section 3 derives the self-adjoint pulsation operator, the five-component Plücker lift, the degree-3 Riccati tail bound, and the $\Lambda$-independent small-amplitude conformal desingularization. Section 4 proves the turning-point Wronskian crossing-slope identity and the uniform-rectangle envelope monotonicity theorem. Section 5 records all certified quantitative enclosures, negative-control sabotage tests, and the proofs of Theorems 1.1 to 1.3.

# Rational Background Equations, First Law, and Exterior Funnel {#sec.bg}

## Purely Rational CSW System and Gauge Conventions {#sec.bg.ode}

We consider a complex scalar field $\Phi(t, r) = (8\pi)^{-1/2}\phi(r)\,e^{-i\tilde{\omega} t}$ minimally coupled to four-dimensional Einstein gravity in spherical symmetry, with line element $ds^2 = -e^{\nu(r)} dt^2 + e^{\lambda(r)} dr^2 + r^2 d\Omega^2$ and quartic self-interaction potential
$$U(\phi) = \phi^2 + \frac{\Lambda}{2}\phi^4, \qquad U'(\phi) = 2\phi\,(1 + \Lambda\phi^2), \qquad \Lambda \ge 0. \tag{2.1}$$
In the rational metric variables $A = e^\lambda$, $C = e^{-\nu}$, $H = e^{(\lambda-\nu)/2} = \sqrt{AC}$, $\phi = \sigma$, and $\psi = \sigma'$ with origin gauge $A(0) = C(0) = H(0) = 1$, $\phi(0) = \sigma_0 > 0$, $\psi(0) = 0$, the Einstein-Klein-Gordon equations take the purely rational form
\begin{align}
A' &= -\frac{A(A-1)}{r} + r A \Bigl(A(\tilde{\omega}^2 C\phi^2 + U(\phi)) + \psi^2\Bigr), \tag{2.2a}\\
C' &= -\frac{C(A-1)}{r} - r C \Bigl(A(\tilde{\omega}^2 C\phi^2 - U(\phi)) + \psi^2\Bigr), \tag{2.2b}\\
H' &= -\left(\frac{A-1}{r} - r A U(\phi)\right) H, \tag{2.2c}\\
\phi' &= \psi, \tag{2.2d}\\
\psi' &= -\left(\frac{2}{r} + \frac{A-1}{r} - r A U(\phi)\right)\psi - A\bigl(\tilde{\omega}^2 C - (1 + \Lambda\phi^2)\bigr)\phi. \tag{2.2e}
\end{align}
Direct differentiation confirms the exact algebraic conservation $(H^2 - AC)' = 0$, covariant energy-momentum conservation $\nabla_\mu T^\mu_r = 0$, and the Misner-Sharp mass law $m'(r) = \frac{1}{2}r^2(\tilde{\omega}^2 C\phi^2 + \psi^2/A + U(\phi))$, where $m(r) = \frac{r}{2}(1 - A(r)^{-1})$. The physical frequency measured by an asymptotic observer is $\omega_0 = \tilde{\omega}\sqrt{C_\infty}$, where $C_\infty = \lim_{r \to \infty} C(r) = \lim_{r \to \infty} C(r)/A(r) \in (0, 1)$, and the conserved Noether particle number is $N = \int_0^\infty r^2 H(r)\,\tilde{\omega}\phi(r)^2\,dr$ (in units of $4\pi$). All 35 entries of the exact $5 \times 5$ state Jacobian $J$, the frequency derivative vector $J_{\tilde{\omega}^2}$, and the coupling derivative vector $J_\Lambda$ used by the interval Taylor and jet integrators are verified to exact zero symbolic residual in `code/derive_csw_identities.py`.

## Exact First Law of Self-Interacting Boson Stars {#sec.bg.firstlaw}

Differentiating the system (2.2) smoothly with respect to both equilibrium parameters $(\sigma_0, \Lambda)$ produces an exact total radial divergence identity linking ADM mass, particle number, and the quartic coupling.

```{=latex}
\begin{lemma}[Exact First Law of CSW boson stars]\label{lem.firstlaw}
Along any $C^1$ variation $(\delta A, \delta C, \delta H, \delta\phi, \delta\psi, \delta\tilde{\omega}, \delta\Lambda)$ of a solution of (2.2), define the boundary flux
\[\mathcal{B}(r) := \frac{r}{2AH}\,\delta A - \frac{r^2}{H}\,\psi\,\delta\phi.\]
Then $\mathcal{B}$ obeys the exact differential identity
\[\frac{d\mathcal{B}}{dr} = \tilde{\omega}\,\delta\bigl(r^2 H\tilde{\omega}\phi^2\bigr) + \frac{1}{4}\,r^2\frac{A}{H}\,\phi^4\,\delta\Lambda. \tag{2.3}\]
In particular, for any smooth family of exponentially decaying ground-state equilibria, integrating (2.3) over $r \in (0, \infty)$ yields
\[dM = \omega_0\,dN + I_\Lambda\,d\Lambda, \qquad I_\Lambda := \frac{H_\infty}{4}\int_0^\infty r^2 \frac{A(r)}{H(r)}\,\phi(r)^4\,dr > 0, \tag{2.4}\]
where $H_\infty = \lim_{r \to \infty} H(r) = \sqrt{C_\infty} = \omega_0/\tilde{\omega} > 0$.
\end{lemma}
```

<!-- statement
id: lem-firstlaw
label: PROVED
certificate: results/derive_csw_identities.txt
-->

```{=latex}
\begin{proof}
Substituting $\delta H = (C\,\delta A + A\,\delta C)/(2H)$ and the linearized variations of (2.2a)-(2.2e) into $d\mathcal{B}/dr$ and reducing powers of $H^2 = AC$ gives exact symbolic cancellation of the residual in (2.3) (verified in \texttt{code/derive\_csw\_identities.py}). At the origin, $\mathcal{B}(r) = O(r^3) \to 0$. As $r \to \infty$ along exponentially decaying equilibria, $A(r) = 1 + 2M/r + O(r^{-2})$ implies $\delta A = 2\,\delta M/r + O(r^{-2})$, $H(r) \to H_\infty = \sqrt{C_\infty} = \omega_0/\tilde{\omega}$, and $r^2 \psi\,\delta\phi \to 0$ exponentially, so $\lim_{r \to \infty}\mathcal{B}(r) = \delta M / H_\infty$. Multiplying the integrated identity by $H_\infty = \omega_0/\tilde{\omega}$ yields (2.4) directly; since $H_\infty, A, H > 0$ and $\phi \not\equiv 0$, $I_\Lambda > 0$ unconditionally.
\end{proof}
```

Two immediate consequences of Lemma 2.1 frame the turning-curve analysis. First, at fixed particle number $N$, $(\partial M/\partial \Lambda)_N = I_\Lambda > 0$, so increasing repulsive self-interaction strictly raises the mass of a fixed-$N$ star (in asymptotic-flatness gauge $H_{\mathrm{phys}} = H/H_\infty$, the integral takes the gauge-invariant form $I_\Lambda = \frac{1}{4}\int_0^\infty r^2 (A/H_{\mathrm{phys}})\phi^4\,dr$). Second, along any slice of fixed $\Lambda$, $\partial_{\sigma_0} M = \omega_0\,\partial_{\sigma_0} N$, so mass and particle-number turning points coincide identically; however, along the turning curve $\sigma_c(\Lambda)$, the total derivative satisfies $dM_{\max}/d\Lambda = \partial_\Lambda M(\sigma_c, \Lambda) = \omega_0\,\partial_\Lambda N(\sigma_c, \Lambda) + I_\Lambda(\sigma_c, \Lambda)$, where the particle-number term $\omega_0\,\partial_\Lambda N$ is not sign-definite from (2.4) alone (for instance, at $\Lambda = 0$, $\omega_0\,\partial_\Lambda N \approx 0.02970$ accounts for over $92\%$ of $dM_{\max}/d\Lambda \approx 0.03215$, while $I_\Lambda \approx 0.00245$). Proving strict monotonicity of $M_{\max}(\Lambda)$ therefore requires direct interval certification of $\partial_\Lambda M(\sigma_0, \Lambda) > 0$ on the two-dimensional turning corridor.

## Exterior CSW Riccati Funnel and Shooting Dichotomy {#sec.bg.funnel}

To enclose the entire infinite tail $r \in [R_*, \infty)$ without truncation error, we transform the Klein-Gordon equation (2.2e) into the scalar Riccati equation for $\rho(r) := \psi(r)/\phi(r)$:
$$\rho' = -\rho^2 - \left(\frac{2}{r} + \frac{A-1}{r} - r A U(\phi)\right)\rho - A\bigl(\tilde{\omega}^2 C - (1 + \Lambda\phi^2)\bigr). \tag{2.5}$$
Following the Wazewski trapping-funnel principle [Waz47] and Lohner's interval Taylor enclosure [Loh87] as extended from [Per26] to $\Lambda \ge 0$, we construct an explicit asymptotic trapping corridor
$$\rho_-(r) \le \rho(r) \le \rho_+(r), \qquad \rho_\pm(r) := -\kappa_\pm + \frac{c_1}{r} + \frac{b_\pm}{r^2}, \qquad r \ge R_*, \tag{2.6}$$
with $\kappa_- > \kappa > \kappa_+ > 0$, where $\kappa = \sqrt{1 - \omega_0^2}$ and $c_1 = -1 + M(2\omega_0^2 - 1)/\kappa$.

```{=latex}
\begin{lemma}[CSW exterior Riccati funnel and shooting dichotomy]\label{lem.funnel}
Fix $(\sigma_0, \Lambda)$ with $\Lambda \ge 0$ and a trial coordinate frequency $\tilde{\omega} > \sqrt{1 + \Lambda\sigma_0^2}$. Suppose that at radius $R_* > 2M_{\mathrm{hi}}$, a strict interval integration satisfies $\phi(r) > 0$ on $[0, R_*]$, $0 < \phi(R_*) \le \phi_{\max} < 0.05$, $\omega_0 < 0.995$, a self-consistent tail bootstrap closes the exterior mass and lapse increments $\Delta m_{\mathrm{tail}}, \Delta\nu_{\mathrm{tail}}$ using the exact quartic energy ratio $1 + \frac{1}{2}\Lambda\phi_{\max}^2$, and the exact algebraic factorization of (2.5) with explicit $\Lambda\phi^2$ and $\frac{1}{2}\Lambda\phi^4$ remainders certifies
\[\rho'_-(r) > \mathrm{RHS}(\rho_-, r) \qquad \text{and} \qquad \rho'_+(r) < \mathrm{RHS}(\rho_+, r) \qquad \forall r \ge R_*.\]
If, moreover, the lower frequency endpoint $\tilde{\omega}_-$ exits the upper fence ($\psi > 0$ while $\phi > 0$, or $\rho > \rho_+$) and the upper frequency endpoint $\tilde{\omega}_+$ exits the lower fence ($\phi < 0$ or $\rho < \rho_-$) at finite radius, then there exists at least one ground-state CSW frequency $\tilde{\omega}_* \in (\tilde{\omega}_-, \tilde{\omega}_+)$ whose solution remains strictly positive and trapped inside $[\rho_-(r), \rho_+(r)]$ for all $r \ge R_*$, decaying exponentially with $|\phi(r)| \le \phi(R_*) e^{-k_{\mathrm{dec}}(r - R_*)}$ ($k_{\mathrm{dec}} = -\sup_{r \ge R_*}\rho_+(r) > 0$). Furthermore, if on a parameter box $B = [\sigma_a, \sigma_b] \times [\Lambda_a, \Lambda_b]$ the certified exterior Grönwall comparison additionally establishes non-decay of the frequency-variation mode $\phi_{\tilde{\omega}}$ at every trapped root inside $[\tilde{\omega}_-, \tilde{\omega}_+]$ ($\phi_{\tilde{\omega}}(R_*) < 0$, $\psi_{\tilde{\omega}}(R_*) < 0$, and $\inf_{r \ge R_*} (-\phi_{\tilde{\omega}}(r)) > 0$ on the trapped exterior orbit), then $\tilde{\omega}_*(\sigma_0, \Lambda) \in (\tilde{\omega}_-, \tilde{\omega}_+)$ is unique for every $(\sigma_0, \Lambda) \in B$ and depends smoothly ($C^\infty$, in particular $C^1$ and $C^2$) on $(\sigma_0, \Lambda)$. Two adjacent certified leaves sharing a face $F$ glue into a single smooth branch ($\tilde{\omega}_{*,1}(p) = \tilde{\omega}_{*,2}(p)$ for every $p \in F$) whenever their certified frequency brackets overlap at every $p \in F$ ($\max(\tilde{\omega}_{1,-}(p), \tilde{\omega}_{2,-}(p)) < \min(\tilde{\omega}_{1,+}(p), \tilde{\omega}_{2,+}(p))$) and either: (a) they share the same matching radius $R_{*,1} = R_{*,2} = R_*$ with nonempty intersection funnel $W_\cap(r) = [\max(\rho_{-,1}(r), \rho_{-,2}(r)), \min(\rho_{+,1}(r), \rho_{+,2}(r))]$ on $[R_*, \infty)$ and certified exit-shot margins keeping each leaf's lower/upper exit strictly away from the other leaf's opposite fence; or (b) one leaf's bracket is strictly contained in the other's ($I_2(p) \subset I_1(p)$ for all $p \in F$, allowing arbitrary $R_{*,1}, R_{*,2} \ge 12$) with certified tail inclusions $M_{\mathrm{hi},2} \le M_{\mathrm{hi},1}$, $c_{\mathrm{inf,lo},2} \ge c_{\mathrm{inf,lo},1}$, $\kappa_{+,1} < \kappa_{\mathrm{lo},2} \le \kappa_{\mathrm{hi},2} < \kappa_{-,1}$, and $(r\phi^2)' < 0$ on $[12, R_{*,2}]$.
\end{lemma}
```

<!-- statement
id: lem-funnel
label: PROVED
certificate: [results/derive_csw_identities.txt, results/results_bench.txt]
-->

```{=latex}
\begin{proof}
The exact factorization of the exterior Riccati operator into powers of $u = 1/r$ is verified symbolically with zero residual in \texttt{code/derive\_csw\_identities.py}. Inside the trapping corridor, $|\phi(r)| \le \phi(R_*) e^{-k_{\mathrm{dec}}(r - R_*)}$, so the additional repulsive CSW terms $+r A (\frac{\Lambda}{2}\phi^4)\rho$ and $+A\Lambda\phi^2$ decay at rates $O(r e^{-4 k_{\mathrm{dec}} r})$ and $O(e^{-2 k_{\mathrm{dec}} r})$, respectively, and are bounded uniformly over $r \in [R_*, \infty)$ by the self-consistent bootstrap conditions $2 k_{\mathrm{dec}} R_* > 1$ and $1.5\,k_{\mathrm{dec}} > \kappa_-$. By Ważewski's topological retract theorem [Waz47], the set of initial frequencies $\tilde{\omega} \in [\tilde{\omega}_-, \tilde{\omega}_+]$ whose trajectories exit strictly through the upper or lower funnel boundaries forms two disjoint open sets $U_+$ and $U_-$; since $[\tilde{\omega}_-, \tilde{\omega}_+]$ is connected and both exit sets are nonempty by the endpoint certifications, the closed trapped set $Z := [\tilde{\omega}_-, \tilde{\omega}_+] \setminus (U_+ \cup U_-)$ is nonempty. Integrating $\phi'/\phi \le -k_{\mathrm{dec}}$ yields exponential decay and confirms the enclosed ADM mass $M \in [m(R_*), m(R_*) + \Delta m_{\mathrm{tail}}]$ and asymptotic lapse factor $C_\infty \in [C(R_*)/A(R_*) e^{-\Delta\nu_{\mathrm{tail}}}, C(R_*)/A(R_*)]$.

\textit{Step 1: Weighted contraction for the unique $C^2$ exterior decaying-branch slope (including metric variables $A, C$).} Fix $(\sigma_0, \Lambda) \in B$ and let $\tilde{\omega}_* \in Z$ be any trapped root with reference orbit $\bar{X}(r) = (\bar{A}, \bar{C}, \bar{\phi}, \bar{\psi})(r)$ on $[R_*, \infty)$. Replace $(A, C, \phi, \psi)$ by the exact coordinates $m(r) := \frac{r}{2}(1 - A^{-1})$, $\gamma(r) := C/A$, $u(r) := r\phi(r)$, and $v(r) := u'(r) = r\psi(r) + \phi(r)$, so $A = (1 - 2m/r)^{-1}$ and $C = \gamma A$. From (2.2a)-(2.2b), the $O(r^{-2})$ Schwarzschild terms cancel identically from both metric derivatives:
\begin{align*}
m' &= \frac{1}{2}\left(\tilde{\omega}^2 C u^2 + A^{-1}(v - u/r)^2 + u^2 + \frac{\Lambda}{2r^2}u^4\right) =: F_m,\\
\gamma' &= -\frac{2\gamma}{r}\Bigl(A^2\tilde{\omega}^2\gamma u^2 + (v - u/r)^2\Bigr) =: F_\gamma,
\end{align*}
while (2.2d)-(2.2e) give $u'' - \kappa_1^2 u = N(r, m, \gamma, u, v)$ with constant $\kappa_1 := \sqrt{1 - \tilde{\omega}^2 \gamma_1} > 0$ ($\gamma_1 := \gamma(R_1)$ at a matching radius $R_1 \ge R_*$ chosen below) and
\[N := \Bigl((A-1) - \tilde{\omega}^2(A^2-1)\gamma - \tilde{\omega}^2(\gamma - \gamma_1)\Bigr)u + \frac{\Lambda A}{r^2}u^3 - \left(\frac{A-1}{r} - \frac{A}{r}u^2 - \frac{\Lambda A}{2r^3}u^4\right)\left(v - \frac{u}{r}\right).\]
Set $\alpha := \frac{1}{2}\min(\kappa_1, k_{\mathrm{dec}}) > 0$ and define the Banach space $\mathcal{X}_\alpha(R_1) := L^\infty([R_1, \infty))^2 \times X_\alpha(R_1)$ with norm $\|(m, \gamma, u, v)\| := \|m\|_\infty + \|\gamma\|_\infty + \|(u, v)\|_\alpha$, where $\|(u, v)\|_\alpha := \sup_{r \ge R_1} e^{\alpha(r - R_1)}(|u(r)| + \kappa_1^{-1}|v(r)|)$. Define the Lyapunov-Perron operator $\mathcal{T} = (\mathcal{T}_m, \mathcal{T}_\gamma, \mathcal{T}_u, \mathcal{T}_v)$ with parameters $(m_1, \gamma_1, u_1, \tilde{\omega}, \Lambda)$ by forward integration for the metric components, $(\mathcal{T}_m, \mathcal{T}_\gamma)(r) := (m_1, \gamma_1) + \int_{R_1}^r (F_m, F_\gamma)(s)\,ds$, and the decaying Dirichlet Green's kernel for $(u, v)$:
\[(\mathcal{T}_u)(r) := u_1 e^{-\kappa_1(r - R_1)} - \frac{1}{2\kappa_1}\int_{R_1}^\infty \bigl(e^{-\kappa_1|r - s|} - e^{-\kappa_1(r + s - 2R_1)}\bigr) N(s)\,ds, \qquad \mathcal{T}_v := (\mathcal{T}_u)'.\]
Writing $(\mathcal{G}f)(r) := -\frac{1}{2\kappa_1}\int_{R_1}^\infty (e^{-\kappa_1|r-s|} - e^{-\kappa_1(r+s-2R_1)}) f(s)\,ds$, direct integration for any forcing $|f(s)| \le F e^{-\alpha(s - R_1)}$ ($0 < \alpha < \kappa_1$) gives $e^{\alpha(r-R_1)}|(\mathcal{G}f)(r)| \le \frac{F}{\kappa_1^2 - \alpha^2}$ and $e^{\alpha(r-R_1)}\kappa_1^{-1}|(\mathcal{G}f)'(r)| \le \frac{F}{\kappa_1^2 - \alpha^2}$ (since $\frac{1}{2}\bigl(\frac{1 - e^{-(\kappa_1-\alpha)x}}{\kappa_1 - \alpha} + \frac{1 + e^{-(\kappa_1-\alpha)x}}{\kappa_1 + \alpha}\bigr) = \frac{\kappa_1 - \alpha e^{-(\kappa_1-\alpha)x}}{\kappa_1^2 - \alpha^2} \le \frac{\kappa_1}{\kappa_1^2 - \alpha^2}$ for $x = r - R_1 \ge 0$), with sum at most $\frac{2F}{\kappa_1^2 - \alpha^2} \le \frac{8}{3\kappa_1^2} F$ (for $\alpha \le \kappa_1/2$). On the reference trapped orbit, $U_1 := \|(\bar{u}, \bar{v})\|_\alpha \le C_0 R_1 e^{-(k_{\mathrm{dec}} - \alpha)(R_1 - R_*)} \to 0$ exponentially as $R_1 \to \infty$. On the closed ball $\overline{B}_\delta(\bar{X}|_{[R_1,\infty)}) \subset \mathcal{X}_\alpha(R_1)$ with $\delta := \max(4 U_1, 4\Delta_{\mathrm{tail}}(R_1))$ (small enough that $1 - 2m/r \ge \frac{1}{2}$ and $\gamma \ge \frac{1}{2}\gamma_1$), every term in $F_m, F_\gamma$ is at least quadratic in $(u, v)$, while $A - 1 = O(R_1^{-1})$, $|\gamma - \gamma_1| = O(U_1^2/(\alpha R_1))$, and $\partial_{(m,\gamma)} N$ carries a factor of $u$. Thus the four Fréchet-derivative blocks of $D\mathcal{T}$ satisfy
\begin{align*}
\left\|\frac{\partial(\mathcal{T}_m, \mathcal{T}_\gamma)}{\partial(m, \gamma)}\right\| &= O\!\left(\frac{U_1^2}{\alpha}\right), &
\left\|\frac{\partial(\mathcal{T}_m, \mathcal{T}_\gamma)}{\partial(u, v)}\right\| &= O\!\left(\frac{U_1}{\alpha}\right),\\
\left\|\frac{\partial(\mathcal{T}_u, \mathcal{T}_v)}{\partial(m, \gamma)}\right\| &= O\!\left(\frac{U_1}{\kappa_1^2}\right), &
\left\|\frac{\partial(\mathcal{T}_u, \mathcal{T}_v)}{\partial(u, v)}\right\| &= O\!\left(\frac{R_1^{-1} + U_1^2/(\alpha R_1)}{\kappa_1^2}\right).
\end{align*}
Choosing $R_1 \ge R_*$ large enough makes $\|D\mathcal{T}\| \le \frac{1}{2}$ on $\overline{B}_\delta(\bar{X}|_{[R_1,\infty)})$. Since $\mathcal{T}$ is smooth ($C^\infty$) in state and parameters, the Banach-space implicit function theorem (uniform contraction principle) yields a unique fixed point $(m, \gamma, u, v)$ in $\overline{B}_\delta(\bar{X}|_{[R_1,\infty)})$ depending $C^\infty$ (hence $C^2$) on $(A_1, C_1, \phi_1, \tilde{\omega}, \Lambda)$ near $\bar{X}(R_1)$, and therefore a unique $C^2$ decaying exterior slope $S^{(R_1)}(A_1, C_1, \phi_1, \tilde{\omega}, \Lambda) := (v(R_1) - \phi_1)/R_1$. Moreover, every orbit trapped in $[\rho_-, \rho_+]$ whose state at $R_1$ lies close to $\bar{X}(R_1)$ satisfies $|u - \bar{u}| + \kappa_1^{-1}|v - \bar{v}| \le 3U_1 e^{-\alpha(r-R_1)}$ and $|m - \bar{m}| + |\gamma - \bar{\gamma}| < \delta$, hence lies in $\overline{B}_\delta(\bar{X}|_{[R_1,\infty)})$ and coincides with this fixed point.

\textit{Step 2: Positive growing mode for increasing initial slope and graph-normal orientation.} Near $\tilde{\omega}_*$, define the $C^2$ matching residual along the regular interior shooting orbit at $r = R_1$:
\[G^{(R_1)}(\tilde{\omega}; \sigma_0, \Lambda) := \psi(R_1; \sigma_0, \Lambda, \tilde{\omega}) - S^{(R_1)}\!\bigl(A(R_1), C(R_1), \phi(R_1), \tilde{\omega}, \Lambda\bigr),\]
whose frequency derivative at fixed $(\sigma_0, \Lambda)$ is the full graph-normal pairing $\partial_{\tilde{\omega}} G^{(R_1)} = \psi_{\tilde{\omega}} - S_A A_{\tilde{\omega}} - S_C C_{\tilde{\omega}} - S_\phi \phi_{\tilde{\omega}} - S_{\tilde{\omega}}$. Let $V^{(R_1)} = (\delta A_V, \delta C_V, \delta\phi_V, \delta\psi_V)$ be the linearized CSW solution on $[R_1, \infty)$ with $\delta\tilde{\omega} = \delta\Lambda = 0$ and initial data $(0, 0, 0, 1)$ at $r = R_1$, and write $g(r) := \delta\phi_V(r)$ (so $g(R_1) = 0, g'(R_1) = 1$). Then $g'' + p(r) g' - q(r) g = \mathcal{F}_{\mathrm{met}}(r)$, where $p(r) = \frac{2}{r} + \frac{\bar{A}-1}{r} - r\bar{A}U(\bar{\phi}) > 0$ and $q(r) = \bar{A}(1 + 3\Lambda\bar{\phi}^2 - \tilde{\omega}_*^2\bar{C}) + r\bar{A}\bar{\psi}U'(\bar{\phi}) \ge q_{\min} > 0$ for all $r \ge R_1$ (for $R_1$ large, since $\bar{A}(1 - \tilde{\omega}_*^2\bar{C}) \to \kappa^2 > 0$ while $r\bar{A}\bar{\psi}U'(\bar{\phi}) = O(r\bar{\phi}^2) \to 0$), while $|\mathcal{F}_{\mathrm{met}}(r)| \le C_6 \bar{\phi}(R_1)\,X_V(r)$ with $X_V := |\delta m_V| + |\delta\gamma_V|$. On any interval $(R_1, r_*]$ where $g > 0$ and $g' > 0$, monotonicity of $g$ gives $\int_{R_1}^r s^2\bar{\phi} g\,ds \le (\int_{R_1}^\infty s^2\bar{\phi}\,ds)g(r)$ and exact integration gives $\int_{R_1}^r s^2|\bar{\psi}|g'\,ds \le (\sup_{s \ge R_1} s^2|\bar{\psi}|)g(r)$. Integrating $|(\delta m_V)'| + |(\delta\gamma_V)'|$ from $R_1$ to $r$ and absorbing the $O(R_1^2\bar{\phi}(R_1)^2)\sup_{[R_1, r]} X_V$ term into the left-hand side (for $R_1$ large) yields $X_V(r) \le C_5 R_1^2 \bar{\phi}(R_1)\,g(r)$ and hence $|\mathcal{F}_{\mathrm{met}}(r)| \le C_7 R_1^2 \bar{\phi}(R_1)^2\,g(r) \le \frac{1}{2}q_{\min}\,g(r)$ for large $R_1$. Thus $\frac{d}{dr}(\mu(r) g'(r)) \ge \frac{1}{2}q_{\min}\mu(r) g(r) > 0$ (where $\mu(r) = \exp\int_{R_1}^r p(s)\,ds \sim (r/R_1)^2$), closing the bootstrap on all of $(R_1, \infty)$ and proving $\delta\phi_V(r) > 0$, $\delta\psi_V(r) > 0$ for all $r > R_1$ with $\lim_{r\to\infty}\delta\phi_V(r) = +\infty$.

Now decompose the frequency-variation trajectory $Y(r) := \partial_{\tilde{\omega}} X(r; \sigma_0, \Lambda, \tilde{\omega}_*)$ at $r = R_1$ as $Y(r) = Y^{\mathrm{stab}}(r) + (\partial_{\tilde{\omega}} G^{(R_1)}(\tilde{\omega}_*))\,V^{(R_1)}(r)$, where $Y^{\mathrm{stab}}$ is the unique decaying tangent solution to the stable manifold $\psi_1 = S^{(R_1)}$ matching $(A_{\tilde{\omega}}, C_{\tilde{\omega}}, \phi_{\tilde{\omega}})(R_1)$ and $\delta\tilde{\omega} = 1$. Since both sides solve the same linear ODE with identical initial data at $R_1$, this identity holds for all $r \ge R_1$. As $r \to \infty$, $\delta\phi^{\mathrm{stab}}(r) \to 0$ and $\delta\phi_V(r) \to +\infty$, whereas the certified exterior Grönwall comparison (\texttt{code/csw\_common.h}) proves $\phi_{\tilde{\omega}}(r; \tilde{\omega}_*) \le -c_{\mathrm{nd}} < 0$ for all $r \ge R_*$. Taking $r \to \infty$ forces the strict graph-normal orientation $\partial_{\tilde{\omega}} G^{(R_1)}(\tilde{\omega}_*) < 0$.

\textit{Step 3: Both local exit signs, global uniqueness, and smoothness on $B$.} For $\tilde{\omega}$ in a small neighborhood $(\tilde{\omega}_* - \varepsilon, \tilde{\omega}_* + \varepsilon)$, let $X^{\mathrm{stab}}(r; \tilde{\omega})$ be the decaying exterior orbit matching $(A, C, \phi)(R_1; \tilde{\omega})$ with slope $S^{(R_1)}$, and set $h(r) := \phi(r; \tilde{\omega}) - \phi^{\mathrm{stab}}(r; \tilde{\omega})$, so $h(R_1) = 0$ and $h'(R_1) = G^{(R_1)}(\tilde{\omega})$. Since $\partial_{\tilde{\omega}} G^{(R_1)}(\tilde{\omega}_*) < 0$, we have $G^{(R_1)}(\tilde{\omega}) > 0$ for $\tilde{\omega} \in (\tilde{\omega}_* - \varepsilon, \tilde{\omega}_*)$ and $G^{(R_1)}(\tilde{\omega}) < 0$ for $\tilde{\omega} \in (\tilde{\omega}_*, \tilde{\omega}_* + \varepsilon)$; in particular $\tilde{\omega} \notin Z$ (so the orbit exits the funnel at some finite radius $r_{\mathrm{exit}} > R_1$). Applying the exact same comparison bootstrap of Step 2 to the mean-value difference ODE for $(h, h', \Delta m, \Delta\gamma)$ on $[R_1, r_{\mathrm{exit}}]$ (where both orbits obey the funnel decay bounds) shows that for $\tilde{\omega} \in (\tilde{\omega}_* - \varepsilon, \tilde{\omega}_*)$ one has $h > 0, h' > 0$ on $(R_1, r_{\mathrm{exit}}]$, whence $\phi(r_{\mathrm{exit}}) > \phi^{\mathrm{stab}}(r_{\mathrm{exit}}) > 0$ and (since $\psi^{\mathrm{stab}} < 0$)
\[\rho(r_{\mathrm{exit}}) = \frac{\psi^{\mathrm{stab}}(r_{\mathrm{exit}}) + h'(r_{\mathrm{exit}})}{\phi(r_{\mathrm{exit}})} > \frac{\psi^{\mathrm{stab}}(r_{\mathrm{exit}})}{\phi^{\mathrm{stab}}(r_{\mathrm{exit}})} = \rho^{\mathrm{stab}}(r_{\mathrm{exit}}) > \rho_-(r_{\mathrm{exit}}),\]
forcing an upper-fence exit ($\tilde{\omega} \in U_+$). Symmetrically, for $\tilde{\omega} \in (\tilde{\omega}_*, \tilde{\omega}_* + \varepsilon)$, one gets $h < 0, h' < 0$ on $(R_1, r_{\mathrm{exit}}]$, so either $\phi(r_{\mathrm{exit}}) \le 0$ or $0 < \phi(r_{\mathrm{exit}}) < \phi^{\mathrm{stab}}(r_{\mathrm{exit}})$ and $\rho(r_{\mathrm{exit}}) < \rho^{\mathrm{stab}}(r_{\mathrm{exit}}) < \rho_+(r_{\mathrm{exit}})$, forcing a lower-fence exit ($\tilde{\omega} \in U_-$). Consequently every root in the compact set $Z$ is isolated, so $Z$ is finite. If $\tilde{\omega}_1 < \tilde{\omega}_2$ were consecutive elements of $Z$, then $(\tilde{\omega}_1, \tilde{\omega}_2) \subset U_- \cup U_+$ would be disconnected by the nonempty disjoint open sets $U_- \cap (\tilde{\omega}_1, \tilde{\omega}_2)$ (containing $(\tilde{\omega}_1, \tilde{\omega}_1 + \varepsilon_1)$) and $U_+ \cap (\tilde{\omega}_1, \tilde{\omega}_2)$ (containing $(\tilde{\omega}_2 - \varepsilon_2, \tilde{\omega}_2)$), a contradiction. Hence $Z = \{\tilde{\omega}_*(\sigma_0, \Lambda)\}$ is a singleton, and the implicit function theorem applied to $G^{(R_1)}(\tilde{\omega}; \sigma_0, \Lambda) = 0$ with $\partial_{\tilde{\omega}} G^{(R_1)} < 0$ yields $C^\infty$ (in particular $C^1$ and $C^2$) dependence on $(\sigma_0, \Lambda) \in B$.

\textit{Step 4: Radial monotonicity of nodeless ground states and gluing across equal or differing matching radii.} First, on any nodeless ground state ($\phi > 0$ on $[0, \infty)$ with $\phi(r) \to 0$) for any $\Lambda \ge 0$, we claim $\psi(r) < 0$ for all $r > 0$. Indeed, $m'(r) > 0$ gives $A(r) > 1$ for all $r > 0$; at any inflection point $\psi(r_0) = \psi'(r_0) = 0$, (2.2e) gives $\tilde{\omega}^2 C(r_0) = 1 + \Lambda\phi(r_0)^2$, whence (2.2b) gives $C'(r_0) = -C(r_0)[(A-1)/r_0 + \frac{\Lambda}{2}r_0 A\phi^4] < 0$ and $\psi''(r_0) = -A\tilde{\omega}^2 C'(r_0)\phi > 0$. Thus any violation of $\psi < 0$ yields an interval $(r_1, r_2)$ on which $\psi > 0$, $\psi(r_2) = 0$, $\psi'(r_2) \le 0$, and $\tilde{\omega}^2 C(r_1) \le 1 + \Lambda\phi(r_1)^2 \le 1 + \Lambda\phi(r_2)^2 \le \tilde{\omega}^2 C(r_2)$. At a maximizer $r_3 \in (r_1, r_2]$ of $C$ on $[r_1, r_2]$, $C'(r_3) \ge 0$ and $A(r_3) > 1$ in (2.2b) force $\tilde{\omega}^2 C(r_3) < 1 + \frac{\Lambda}{2}\phi(r_3)^2 \le 1 + \frac{\Lambda}{2}\phi(r_2)^2$, contradicting $C(r_3) \ge C(r_2)$ for all $\Lambda \ge 0$.

Now let two certified leaves share a face $F$ with overlapping brackets $a(p) := \max(\tilde{\omega}_{1,-}(p), \tilde{\omega}_{2,-}(p)) < \min(\tilde{\omega}_{1,+}(p), \tilde{\omega}_{2,+}(p)) =: b(p)$ for all $p \in F$. In case (a) ($R_{*,1} = R_{*,2} = R_*$), the nonempty intersection funnel $W_\cap(r) = [\max(\rho_{-,1}(r), \rho_{-,2}(r)), \min(\rho_{+,1}(r), \rho_{+,2}(r))]$ is strictly egressing on $[R_*, \infty)$ for all $\tilde{\omega} \in [a(p), b(p)]$, and the certified non-crossing margins (evaluated via two-pass MVT-Picard Riccati step enclosures) ensure that $a(p)$ exits the upper fence of $W_\cap$ without touching $\max(\rho_{-,1}, \rho_{-,2})$ and $b(p)$ exits the lower fence of $W_\cap$ without touching $\min(\rho_{+,1}, \rho_{+,2})$. Ważewski's theorem yields a root in $(a(p), b(p))$ trapped in $W_\cap \subset F_1 \cap F_2$, which by uniqueness in each leaf equals both $\tilde{\omega}_{*,1}(p)$ and $\tilde{\omega}_{*,2}(p)$. In case (b) ($I_2(p) \subset I_1(p)$ with arbitrary $R_{*,1}, R_{*,2} \ge 12$), consider the unique trapped root $\tilde{\omega}_{*,2}(p) \in I_2(p) \subset I_1(p)$ of leaf 2. Because $\tilde{\omega}_{*,2}$ is a ground state, radial monotonicity ($\psi < 0$) gives $0 < \phi(r) \le \phi(R_{*,1}) \le \phi_{\max,1}$ on $[R_{*,1}, \infty)$; certified $(r\phi^2)' < 0$ on $[12, R_{*,2}]$ together with $2k_{\mathrm{dec},2} R_{*,2} > 1$ on $[R_{*,2}, \infty)$ implies $r\phi(r)^2 \le R_{*,1}\phi_{\max,1}^2$ for all $r \ge R_{*,1}$; and the certified tail inclusions $M_{\mathrm{hi},2} \le M_{\mathrm{hi},1}$, $c_{\mathrm{inf,lo},2} \ge c_{\mathrm{inf,lo},1}$, and $\kappa_{+,1} < \kappa_{\mathrm{lo},2} \le \kappa_{\mathrm{hi},2} < \kappa_{-,1}$ imply $m(r) \in M_{\mathrm{iv},1}$, $\gamma(r) \in [c_{\mathrm{inf,lo},1}, c_{R,\mathrm{hi},1}]$, and $\lim_{r\to\infty}\rho(r) = -\kappa_* \in (-\kappa_{-,1}, -\kappa_{+,1})$. Hence $r_1 := \sup\{r \ge R_{*,1} : \rho(r; \tilde{\omega}_{*,2}) \notin (\rho_{-,1}(r), \rho_{+,1}(r))\}$ is finite; if $r_1 \ge R_{*,1}$ existed, entering $(\rho_{-,1}, \rho_{+,1})$ at $r_1$ would contradict leaf 1's strict barrier inequalities $\rho'_{+,1}(r_1) < \mathrm{RHS}(\rho_{+,1}(r_1), r_1)$ or $\rho'_{-,1}(r_1) > \mathrm{RHS}(\rho_{-,1}(r_1), r_1)$. Therefore $\tilde{\omega}_{*,2}(p)$ remains trapped in $F_1$ for all $r \ge R_{*,1}$ and equals $\tilde{\omega}_{*,1}(p)$ by uniqueness in leaf 1.
\end{proof}
```

# Self-Adjoint Pulsation Operator, Plücker Lift, and Newtonian Desingularization {#sec.puls}

## Liouville Reduction and Essential Spectrum for Arbitrary Coupling {#sec.puls.liouville}

Linearizing the time-dependent spherically symmetric Einstein-Klein-Gordon system around a static CSW equilibrium (2.2) with harmonic time dependence $e^{i\Omega t}$ and eliminating the metric perturbations $\delta\lambda$, $\delta\nu$ via the $(t, t)$, $(r, r)$, and $(t, r)$ Einstein constraints extends Kain's two-field reduction [Kai21] cleanly to arbitrary $\Lambda \ge 0$. Applying the exact invertible Liouville map
$$\delta\phi_1 = \frac{v_1}{w_1}, \qquad \zeta = -\frac{q}{w_1}\,v_2, \qquad w_1 := r\,\phi\,H^{-1/2}, \qquad q := \tilde{\omega} H, \tag{3.1}$$
eliminates all first-order diagonal derivatives and casts the radial pulsation problem into a formally self-adjoint $2 \times 2$ Sturm-Liouville system.

```{=latex}
\begin{lemma}[Self-adjoint CSW pulsation operator and essential spectrum]\label{lem.liouville}
On any nodeless ($\phi(r) > 0$) static CSW equilibrium, under the invertible Liouville transformation (3.1), the linearized radial CSW Einstein-Klein-Gordon equations are algebraically equivalent for every $\Lambda \ge 0$ to the formally self-adjoint eigenvalue problem
\[\mathcal{L}(\sigma_0, \Lambda) v := -\frac{d^2 v}{dr^2} + \begin{pmatrix} 0 & -2q \\ 2q & 0 \end{pmatrix}\frac{dv}{dr} + \begin{pmatrix} V_{11} & V_{12} - q' \\ V_{12} + q' & V_{22} \end{pmatrix} v = \Omega_{\mathrm{coord}}^2 H^2 v = \Omega_{\mathrm{phys}}^2 H_{\mathrm{phys}}^2 v, \tag{3.2}\]
where $H_{\mathrm{phys}}(r) := H(r)/\sqrt{C_\infty} \to 1$ as $r \to \infty$, $\Omega_{\mathrm{phys}}^2 = C_\infty \Omega_{\mathrm{coord}}^2$, and $V_{ij} = V_{ij}^{(0)} + \Delta V_{ij}^{(\Lambda)}$ decomposes into the $\Lambda = 0$ potentials of [Per26] plus the explicit quartic corrections
\begin{align}
\Delta V_{11}^{(\Lambda)} &= -\frac{\Lambda A\phi^2}{16}\Bigl(\Lambda r^2 A\phi^6 + 4r^2\tilde{\omega}^2 A C\phi^4 + 4r^2 A\phi^4 - 12 r^2\phi^2\psi^2 \nonumber\\
&\qquad\qquad\quad - 48 r\phi\psi - 4A\phi^2 + 12\phi^2 - 48\Bigr), \tag{3.3a}\\
\Delta V_{12}^{(\Lambda)} &= q\,\Lambda\,r A\phi^4\,(r\phi\psi + 2), \tag{3.3b}\\
\Delta V_{22}^{(\Lambda)} &= \frac{\Lambda A\phi^2}{16}\Bigl(-\Lambda r^2 A\phi^6 + 12r^2\tilde{\omega}^2 A C\phi^4 - 4r^2 A\phi^4 - 4r^2\phi^2\psi^2 \nonumber\\
&\qquad\qquad\quad - 16r\phi\psi + 4A\phi^2 + 4\phi^2 - 16\Bigr). \tag{3.3c}
\end{align}
None of $\Delta V_{11}^{(\Lambda)}, \Delta V_{12}^{(\Lambda)}, \Delta V_{22}^{(\Lambda)}$ contains any $1/r$ or $1/r^2$ singularity at $r = 0$, and every $\Lambda$-term decays exponentially as $O(\phi^2) = O(e^{-2\kappa r})$ as $r \to \infty$. Because $H(r)^2 \to C_\infty \in (0, 1)$ in origin gauge while $H_{\mathrm{phys}}(r)^2 \to 1$ in asymptotic-flatness gauge, the essential spectra satisfy
\[\begin{aligned}
\mathrm{spec}_{\mathrm{ess}}\bigl(H^{-2}\mathcal{L}(\sigma_0, \Lambda)\bigr) &= \left[\frac{(1 - \omega_0)^2}{C_\infty},\; \infty\right),\\
\mathrm{spec}_{\mathrm{ess}}\bigl(H_{\mathrm{phys}}^{-2}\mathcal{L}(\sigma_0, \Lambda)\bigr) &= \bigl[(1 - \omega_0)^2,\; \infty\bigr) \qquad \forall \Lambda \ge 0.
\end{aligned}\tag{3.4}\]
\end{lemma}
```

<!-- statement
id: lem-liouville
label: PROVED
certificate: results/derive_csw_identities.txt
-->

```{=latex}
\begin{proof}
Because $\phi(r) > 0$ on $[0, \infty)$ for nodeless ground states, the Liouville weight $w_1 = r\phi H^{-1/2}$ is strictly positive on $(0, \infty)$, so (3.1) is invertible. All twelve algebraic identities verifying Bianchi/Noether conservation $\mathrm{Im}(\mathrm{KG}) \equiv 0$, diagonal normalization, skew-symmetric first-derivative coupling $\mp 2q$, symmetric potential matching $V_{11}, V_{12} \mp q', V_{22}$, and the asymptotic Fourier-symbol determinant (written in terms of $E := C_\infty \Omega_{\mathrm{coord}}^2 = \Omega_{\mathrm{phys}}^2$, since $H^2 \to C_\infty$ and $q = \tilde{\omega} H \to \omega_0$ as $r \to \infty$)
\begin{align*}
\det&\begin{pmatrix} k^2 + 3\omega_0^2 + 1 - E & -2ik\omega_0 + 2\omega_0\kappa \\ 2ik\omega_0 + 2\omega_0\kappa & k^2 + 1 - \omega_0^2 - E \end{pmatrix} \\
&= \Bigl(E - (\sqrt{k^2+1} - \omega_0)^2\Bigr)\Bigl(E - (\sqrt{k^2+1} + \omega_0)^2\Bigr)
\end{align*}
are checked to exact zero symbolic residual in \texttt{code/derive\_csw\_identities.py}. Because $\Delta V_{ij}^{(\Lambda)}$ is smooth at $r = 0$ and decays exponentially as $r \to \infty$, Weyl's essential-spectrum theorem gives $E \ge \inf_{k \in \mathbb{R}}(\sqrt{k^2+1} - \omega_0)^2 = (1 - \omega_0)^2 > 0$, yielding both gauge forms of (3.4). Note that the C99 certifier applies spectral shifts $\lambda_{\mathrm{shift}} H^2$ in origin gauge (\texttt{puls\_coeffs\_sh} line 342 and \texttt{certify\_riccati\_tail} line 2217 of \texttt{code/csw\_common.h}), corresponding to coordinate-gauge threshold $\Omega_{\mathrm{coord}}^2 = \lambda_{\mathrm{shift}}$ and physical-gauge threshold $\Omega_{\mathrm{phys}}^2 = C_\infty \lambda_{\mathrm{shift}}$.
\end{proof}
```

## Five-Component Plücker Compound Lift and Degree-3 Riccati Obstruction {#sec.puls.plucker}

Rewriting the spectral equation $(\mathcal{L} - \lambda_{\mathrm{shift}} H^2) v = 0$ in first-order Hamiltonian coordinates $(v, p)$ with canonical momentum $p = v' - J_0 q v$ ($J_0 = \bigl(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\bigr)$) gives a $4 \times 4$ Hamiltonian system $Z' = H_4(r) Z$ with symmetric $C$-block $M = V - (q^2 + \lambda_{\mathrm{shift}} H^2) I_2$ and $B = I_2 \succ 0$. For the regular $4 \times 2$ Lagrangian solution frame $Z(r) = \binom{U(r)}{P(r)}$ normalized near $r = 0$ by the Frobenius exponents $(1, 2)$ of $(v_1, v_2)$, the six $2 \times 2$ Plücker minors $y_1 = \det U$, $y_2, y_3, y_4, y_5, y_6 = \det P$ obey a linear $6 \times 6$ compound system with exact symplectic invariant $s_{\mathrm{symp}} = y_2 + y_5 \equiv 0$ and exact Plücker quadric $I_{\mathrm{Plk}} = y_1 y_6 + y_2^2 + y_3 y_4 \equiv 0$ (all verified to zero symbolic residual in `code/derive_csw_identities.py`).

By the Sturm-Liouville Morse-index theorem on $(0, \infty)$ for a positive-definite $B = I_2$, the number of eigenvalues strictly below $\lambda_{\mathrm{shift}}$ equals the total conjugate-point count (sign changes of $y_1(r) = \det U(r)$ on $(0, \infty)$). On $[0, R_*]$, our interval certifier tracks $(y_1, y_2, y_3, y_4, y_6)$ in affine arithmetic (with dynamic rescaling preserving $y_1$'s sign and checking strict transversality $y_1' = y_3 - y_4 < 0$ at every crossing). On the infinite exterior $[R_*, \infty)$, we close the count with zero truncation error by constructing a degree-3 polynomial-in-$u$ ($u = 1/r$) symmetric $2 \times 2$ matrix Riccati super-solution
$$K(u) = K_0 + K_1 u + K_2 u^2 + K_3 u^3, \qquad u \in [0, 1/R_*], \tag{3.5}$$
and verifying strictly in interval arithmetic over 512 subintervals of $[0, 1/R_*]$ that the Riccati residual matrix satisfies $M_{\mathrm{tail}}(u) \succeq m_{\mathrm{tail}} I_2 \succ 0$ and that the gluing matrix at $R_*$ satisfies $R(R_*) + K(1/R_*) \succeq r_K I_2 \succ 0$, where $R(R_*) = P(R_*) U(R_*)^{-1} = y_1^{-1}\bigl(\begin{smallmatrix} -y_4 & y_2 \\ y_2 & y_3 \end{smallmatrix}\bigr)$. Strict positivity of both matrices guarantees zero additional conjugate points on $[R_*, \infty)$.

## Conformal Symplectic Desingularization in the Small-Amplitude Limit {#sec.puls.newton}

In the Newtonian limit $\varepsilon := \sigma_0 \to 0^+$, the boson star radius scales like $\varepsilon^{-1/2}$ while $\phi = O(\varepsilon)$, $A - 1 = O(\varepsilon)$, and $1 - C = O(\varepsilon)$. Rescaling the radial coordinate to $x = \sqrt{\varepsilon}\,r$ and setting $A = 1 + \varepsilon a$, $C = 1 - \varepsilon c$, $\tilde{\omega}^2 = 1 + \varepsilon\gamma$, $\phi = \varepsilon f$, $\psi = \varepsilon^{3/2} g$, and $q = 1 + \varepsilon Q_\varepsilon$, we apply the exact conformal symplectic gauge transformation $\hat{Z} = D_{\mathrm{sc}}^{-1} T_{\mathrm{sh}}^{-1} Z$ of [Per26] to the CSW Hamiltonian $H_4(r; \varepsilon, \Lambda)$.

```{=latex}
\begin{lemma}[Formal $\Lambda$-independent Newtonian desingularization]\label{lem.newton}
Under the rescaling $x = \sqrt{\varepsilon}\,r$ and the exact shear-and-diagonal symplectic transform $T_{\mathrm{sh}}, D_{\mathrm{sc}}$ applied to the supplied small-amplitude asymptotic expansion, the rescaled CSW background ODEs $(da/dx, dc/dx, dg/dx)$ and the rescaled pulsation Hamiltonian $\hat{H}(x; \varepsilon, \Lambda)$ are polynomial in $(\varepsilon, \Lambda)$ down to $\varepsilon = 0$ with no $1/\varepsilon$ pole. Every $\Lambda$-dependent entry of $\hat{H}(x; \varepsilon, \Lambda)$ vanishes identically at $\varepsilon = 0$:
\[\Delta\hat{c}_{11}\big|_{\varepsilon=0} = \Delta\hat{c}_{12}\big|_{\varepsilon=0} = \Delta\hat{c}_{22}\big|_{\varepsilon=0} = 0, \qquad \left.\frac{\partial \Delta\hat{c}_{11}}{\partial \varepsilon}\right|_{\varepsilon=0} = +3\Lambda f(x)^2. \tag{3.6}\]
Consequently, for every fixed $\Lambda \ge 0$, the formal asymptotic continuous algebraic Riccati equation at $\varepsilon = 0$ is independent of $\Lambda$ and admits the explicit symmetric stabilizing solution
\[K_\infty = \begin{pmatrix} 3\hat{\kappa} & \frac{5}{2}\hat{\kappa}^2 \\ \frac{5}{2}\hat{\kappa}^2 & 2\hat{\kappa}^3 \end{pmatrix}, \qquad \hat{\kappa} = \lim_{\varepsilon \to 0^+} \frac{\kappa}{\sqrt{\varepsilon}}, \tag{3.7}\]
with repeated Hurwitz closed-loop eigenvalue $-\hat{\kappa} < 0$ for $\hat{A}_\infty - \hat{B}_\infty K_\infty$ (while $\det K_\infty = -\frac{1}{4}\hat{\kappa}^4 < 0$, reflecting $\hat{C}_\infty \preceq 0$). Note that these symbolic identities establish exact algebraic cancellation for the supplied expansion without independently proving existence of the $\varepsilon \to 0^+$ limit.
\end{lemma}
```

<!-- statement
id: lem-newton
label: PROVED
certificate: results/derive_csw_identities.txt
-->

```{=latex}
\begin{proof}
All eighteen symbolic identities checking the rescaled background ODEs, every block of $\hat{H}(x; \varepsilon, \Lambda)$, vanishing of $\Delta\hat{c}_{11}, \Delta\hat{c}_{12}, \Delta\hat{c}_{22}$ at $\varepsilon = 0$, the leading stiffening $+3\Lambda\varepsilon f^2$, and the four entries of $\hat{C}_\infty + K_\infty \hat{A}_\infty + \hat{A}_\infty^T K_\infty - K_\infty \hat{B}_\infty K_\infty = 0$ are verified to exact zero residual in \texttt{code/derive\_csw\_identities.py}; moreover $\hat{A}_\infty - \hat{B}_\infty K_\infty = \bigl(\begin{smallmatrix} -3\hat{\kappa} & -2\hat{\kappa}^2 \\ 2 & \hat{\kappa} \end{smallmatrix}\bigr)$ has trace $-2\hat{\kappa}$ and determinant $+\hat{\kappa}^2$ (eigenvalues $-\hat{\kappa}, -\hat{\kappa}$).
\end{proof}
```

Notice the physical meaning of the positive sign $+3\Lambda\varepsilon f^2$ in (3.6): repulsive self-interaction adds a strictly positive $O(\varepsilon)$ contribution to the radial stiffness entry $\hat{c}_{11}$, reinforcing small-amplitude stability as $\Lambda$ increases from zero.

# Turning-Point Wronskian Slope and Uniform-Rectangle Envelope Theorem {#sec.turning}

## Static-Tangent Zero Mode and Transverse Crossing Slope {#sec.turning.wronskian}

Differentiating the equilibrium branch $(\sigma_0, \Lambda) \mapsto (A, C, H, \phi, \psi, \tilde{\omega}_*)$ with respect to $\sigma_0$ at fixed $\Lambda$ generates a canonical static-tangent candidate $v_{\mathrm{stat}}(\sigma_0, \Lambda)$ via (3.1).

```{=latex}
\begin{lemma}[Static-tangent zero mode and exact turning-point Wronskian slope]\label{lem.wronskian}
For every $(\sigma_0, \Lambda)$ with $\Lambda \ge 0$ where the ground-state frequency $\tilde{\omega}_*(\sigma_0, \Lambda)$ is differentiable in $\sigma_0$ (guaranteed whenever the frequency-variation mode $\phi_{\tilde{\omega}}$ is non-decaying), the static-tangent vector $v_{\mathrm{stat}}(\sigma_0, \Lambda)$ satisfies $\mathcal{L}(\sigma_0, \Lambda) v_{\mathrm{stat}} = 0$ identically. Furthermore:
\begin{enumerate}[label=(\arabic*)]
\item $v_{\mathrm{stat}}(\sigma_0, \Lambda) \in L^2((0,\infty), H^2 dr; \mathbb{C}^2)$ if and only if $\partial_{\sigma_0} M(\sigma_0, \Lambda) = 0$; when $\partial_{\sigma_0} M \ne 0$, the metric perturbation $\delta\lambda \sim 2(\partial_{\sigma_0} M)/r$ forces $v_{2,\mathrm{stat}}(r)$ to grow exponentially like $e^{+\kappa r}$ as $r \to \infty$.
\item Whenever $\phi_{\tilde{\omega}}$ is non-decaying at a turning point $\sigma_c(\Lambda)$, one has $\dim\ker\mathcal{L}(\sigma_c, \Lambda) = 1$, spanned by $v_0 := v_{\mathrm{stat}}(\sigma_c, \Lambda)$.
\item If, in addition to non-decay of $\phi_{\tilde{\omega}}$ at $\sigma_c(\Lambda)$, $M(\cdot, \Lambda)$ is $C^2$ near $\sigma_c(\Lambda)$ with $M_{\sigma\sigma}(\sigma_c, \Lambda) < 0$ and $\omega_{0,\sigma}(\sigma_c, \Lambda) < 0$ (and the asymptotic tail expansions are differentiable in $\sigma_0$ matching the verified symbolic Wronskian cancellations), then the simple zero eigenvalue $\Omega_{\mathrm{coord},*}^2(\sigma_0, \Lambda)$ crosses zero transversely at $\sigma_c(\Lambda)$ with exact coordinate-gauge derivative
\[\frac{\partial \Omega_{\mathrm{coord},*}^2}{\partial \sigma_0}(\sigma_c, \Lambda) \int_0^\infty H(r)^2 \|v_0(r)\|^2 \, dr = -\frac{M_{\sigma\sigma}(\sigma_c, \Lambda)\,\omega_{0,\sigma}(\sigma_c, \Lambda)}{H_\infty\,\omega_0(\sigma_c, \Lambda)} < 0. \tag{4.1}\]
Moreover, by the Sturm-Liouville Morse-index theorem, the crossing zero mode $\Omega_{\mathrm{coord},*}^2(\sigma_c, \Lambda) = 0$ coincides with the lowest eigenvalue $\Omega_{\mathrm{coord},0}^2(\sigma_c, \Lambda)$ if and only if $N_{<0}(\sigma_c, \Lambda) = 0$ (no conjugate point of $y_1 = \det U$ on $(0, \infty)$); in particular, along any smooth equilibrium branch on $[\sigma_-, \sigma_+]$ with non-decaying $\phi_{\tilde{\omega}}$, $\omega_0 < 1$, initial index $N_{<0}(\sigma_-, \Lambda) = 0$, and sole turning point $\sigma_c(\Lambda) \in (\sigma_-, \sigma_+)$, the classical Harrison-Wheeler / Sturm-Liouville spectral jump from $N_{<0}(\sigma_-, \Lambda) = 0$ to $N_{<0}(\sigma_+, \Lambda) = 1$ occurs uniquely at $\sigma_c(\Lambda)$ with $N_{<0}(\sigma_c, \Lambda) = 0$.
\end{enumerate}
\end{lemma}
```

<!-- statement
id: lem-wronskian
label: PROVED
certificate: results/derive_csw_identities.txt
-->

```{=latex}
\begin{proof}
The static-tangent identities for $W_{\mathrm{expr}}$, $\mathrm{eq}_1(\Omega^2=0)$, and $\mathrm{eq}_2(\Omega^2=0)$ hold identically for all $\Lambda \ge 0$ and for every fixed-$\Lambda$ linear variation $(\delta\sigma_0, \delta\tilde{\omega})$ of the origin-regular IVP (2.2), verified to exact zero symbolic residual in \texttt{code/derive\_csw\_identities.py}. Because $\Lambda\phi^4 = O(e^{-4\kappa r})$ is exponentially subleading compared to the $O(r^{-1})$ gravitational tail $2M/r$, the exterior asymptotic expansion of the Wronskian bracket between the normalized zero mode $v_0$ and the second-variation vector $v_{\sigma}$ exhibits the exact same $O(r^2)$ and $O(r\log r)$ cancellations as at $\Lambda = 0$, leaving the exact finite $r \to \infty$ limit $-M_{\sigma\sigma}\omega_{0,\sigma}/(H_\infty\omega_0)$ (verified to zero symbolic residual in \texttt{code/derive\_csw\_identities.py}).

To prove $\dim\ker\mathcal{L}(\sigma_c, \Lambda) = 1$, examine the four-dimensional solution space of the linear system $\mathcal{L}(\sigma_c, \Lambda) v = 0$ near the regular singular point $r = 0$. From (3.2)-(3.3) (and \texttt{certify\_puls\_origin} in \texttt{code/csw\_common.h}), $V_{11}(r) = O(1)$, $V_{12}(r) = -2\tilde{\omega}/r + O(r)$, and $V_{22}(r) = 2/r^2 + O(1)$ as $r \to 0^+$, so the Frobenius indicial exponents are $\{1, 0\}$ for $v_1$ and $\{2, -1\}$ for $v_2$. The irregular modes ($v_2 \sim r^{-1} \notin L^2(0, 1)$, limit-point at $0$; and $v_1 \sim 1$, which gives $\delta\phi_1 = v_1/(r\phi H^{-1/2}) \sim r^{-1}$ and violates the regularity/Dirichlet condition $v_1(0) = 0$ of the self-adjoint domain) are excluded, leaving an exactly two-dimensional regular solution space spanned by $(v_1, v_2) \sim (r, O(r^4))$ and $(O(r^3), r^2)$. Under (3.1), $v_1 = r H^{-1/2}\delta\phi$ and $v_2 = \frac{H^{-3/2}}{2\tilde{\omega}\phi}(\delta A/A - 2r\psi\,\delta\phi)$. Evaluating the two regular origin variations of (2.2) at fixed $\Lambda$ gives: (i) $v_{\mathrm{stat}}$ ($\delta\phi(0) = 1$), with $v_{1,\mathrm{stat}}(r) = r + O(r^3)$ and $v_{2,\mathrm{stat}}(r) = O(r^2)$; and (ii) the pure frequency variation $v_{\tilde{\omega}}$ ($\delta\phi(0) = 0, \delta\tilde{\omega} = 1$), for which $\delta\phi(r) = -\frac{1}{3}\tilde{\omega}\sigma_0 r^2 + O(r^4)$ and $\delta A(r) = \frac{2}{3}\tilde{\omega}\sigma_0^2 r^2 + O(r^4)$ yield $v_{1,\tilde{\omega}}(r) = -\frac{1}{3}\tilde{\omega}\sigma_0 r^3 + O(r^5)$ and $v_{2,\tilde{\omega}}(r) = \frac{1}{3}\sigma_0 r^2 + O(r^4)$. Their leading Frobenius matrix $\bigl(\begin{smallmatrix} 1 & 0 \\ * & \sigma_0/3 \end{smallmatrix}\bigr)$ has determinant $\sigma_0/3 > 0$, so $\{v_{\mathrm{stat}}, v_{\tilde{\omega}}\}$ spans the entire two-dimensional regular solution space of $\mathcal{L}(\sigma_c, \Lambda)v = 0$. For any $(\sigma_0, \Lambda)$ where $\phi_{\tilde{\omega}}$ is non-decaying, $v_{1,\mathrm{stat}} \in L^2$ (exponentially decaying) while $|\phi_{\tilde{\omega}}(r)| \ge c_{\mathrm{nd}} > 0$ on $[R_*, \infty)$ forces $|v_{1,\tilde{\omega}}(r)| = r H(r)^{-1/2}|\phi_{\tilde{\omega}}(r)| \ge \frac{c_{\mathrm{nd}}}{2\sqrt{H_\infty}}\,r \to +\infty$, so $v_{\tilde{\omega}} \notin L^2$. Thus any $c_1 v_{\mathrm{stat}} + c_2 v_{\tilde{\omega}} \in L^2$ satisfies $c_2 = 0$; by part (1), $\dim\ker\mathcal{L}(\sigma_0, \Lambda) = 1$ (spanned by $v_{\mathrm{stat}}$) when $\partial_{\sigma_0} M(\sigma_0, \Lambda) = 0$, and $\dim\ker\mathcal{L}(\sigma_0, \Lambda) = 0$ when $\partial_{\sigma_0} M(\sigma_0, \Lambda) \ne 0$. At a simple turning point $\sigma_c(\Lambda)$, Green's identity for the self-adjoint operator $\mathcal{L}(\sigma_0, \Lambda)$ then gives (4.1). Simplicity alone does not rule out lower negative eigenvalues (for instance at higher turning points); by the Sturm-Liouville Morse-index theorem, $\Omega_{\mathrm{coord},*}^2(\sigma_c, \Lambda) = 0$ is the lowest eigenvalue $\Omega_{\mathrm{coord},0}^2(\sigma_c, \Lambda)$ if and only if $N_{<0}(\sigma_c, \Lambda) = 0$. Along any smooth branch on $[\sigma_-, \sigma_+]$ with non-decaying $\phi_{\tilde{\omega}}$ and $\omega_0 < 1$ (keeping the essential spectrum bounded away from $0$) whose sole turning point is $\sigma_c(\Lambda)$, no eigenvalue crosses $0$ on $[\sigma_-, \sigma_+] \setminus \{\sigma_c\}$, so $N_{<0}(\sigma_-, \Lambda) = 0$ forces $N_{<0}(\sigma_c, \Lambda) = 0$ and a unique $0 \to 1$ jump at $\sigma_c(\Lambda)$ to $N_{<0}(\sigma_+, \Lambda) = 1$. In our computer-assisted benchmark certifications (Theorem~\ref{thm.spectral}(3)), we directly certify the discrete anchor counts $N_{<0}(\sigma_{\mathrm{sub}}, \Lambda) = 0$ and $N_{<0}(\sigma_{\mathrm{sup}}, \Lambda) = 1$ ($\Lambda \le 20$, Table~4) bracketing the certified turning window $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$ (where $M_\sigma(\sigma_L) > 0$, $M_\sigma(\sigma_R) < 0$, and $M_{\sigma\sigma} < 0$), together with the shifted midpoint isolation counts $N_{<-1/500}(\bar{\sigma}_c, \Lambda) = 0$ and $N_{<+1/500}(\bar{\sigma}_c, \Lambda) = 1$ at the exact tested midpoint $\bar{\sigma}_c(\Lambda) = (\sigma_L(\Lambda) + \sigma_R(\Lambda))/2$ ($\Lambda \le 15$, Table~5); we do not claim that the single-point evaluation at $\bar{\sigma}_c(\Lambda)$ directly certifies $N_{<0}(\sigma_c(\Lambda), \Lambda) = 0$ at $\sigma_c(\Lambda)$ itself without an additional uniform spectral-perturbation bound across $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$ or turning-free branch certification across $[\sigma_{\mathrm{sub}}, \sigma_L(\Lambda)]$.
\end{proof}
```

## Uniform-Rectangle Envelope Monotonicity {#sec.turning.envelope}

To prove strict monotonicity of the corridor maximum mass $M_{\max}^{\mathrm{cor}}(\Lambda)$ across a continuous interval of real couplings without leaving any discrete sampling gap, we certify the two-dimensional parameter rectangle
$$\mathcal{R} = [\sigma_L, \sigma_R] \times [0, 2] = [0.2670, 0.2740] \times [0, 2] \tag{4.2}$$
using a 2D mean-value-theorem (MVT) affine jet integrator (`certify_box2d_mvt` in `code/csw_common.h`). On any rational sub-box $B = [\sigma_a, \sigma_b] \times [\Lambda_a, \Lambda_b]$, the integrator propagates the background state and its exact first-order partial derivatives $(\partial_\sigma, \partial_{\tilde{\omega}}, \partial_\Lambda)$ (and second-order $(\partial_{\sigma\sigma}, \partial_{\sigma\tilde{\omega}}, \partial_{\tilde{\omega}\tilde{\omega}})$ on benchmark windows) around the linear tangent plane $\tilde{\omega} = \tilde{\omega}_{\mathrm{mid}} + s_\sigma (\sigma - \sigma_{\mathrm{mid}}) + s_\Lambda(\Lambda - \Lambda_{\mathrm{mid}}) + \Delta\tilde{\omega}$, closes the exterior tail via Lemma 2.2, certifies non-decay of $\phi_{\tilde{\omega}}$ via an explicit exterior Grönwall comparison, and returns rigorous enclosures for $M$, $\partial_\sigma M$, $\partial_\sigma \omega_0$, and $\partial_\Lambda M$ (plus $\partial_{\sigma\sigma} M$ when requested).

Because the single fixed amplitude interval $[\sigma_L, \sigma_R] = [0.2670, 0.2740]$ satisfies the certified wall signs $\partial_{\sigma_0} M(0.2670, \Lambda) > 0$ and $\partial_{\sigma_0} M(0.2740, \Lambda) < 0$ across all $\Lambda \in [0, 2]$ (and at the three benchmark couplings $\Lambda \in \{0, 1, 2\}$ the outward-rounded turning-point enclosures in Table 1 clear both walls by at least $1.97 \times 10^{-3}$, namely $0.268973 - 0.2670 = 1.973 \times 10^{-3}$ on the left at $\Lambda = 2$ and $0.2740 - 0.271664 = 2.336 \times 10^{-3}$ on the right at $\Lambda = 1$, while the exact tested windows $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$ clear both walls by an extra $10^{-6}$), no stepped-corridor junction matching is required. Figure 2 displays the certified envelope coupling derivative $dM_{\max}/d\Lambda = \partial_\Lambda M(\sigma_c, \Lambda) > 0$ across both the 8-slab corridor on $[0, 2]$ and all ten benchmarks $\Lambda \in \{0, \dots, 100\}$, alongside the certified concavity $M_{\sigma\sigma} < 0$ and frequency slope $\partial_{\sigma_0}\omega_0 < 0$.

![Certified turning-curve coupling derivative, turning-point concavity, and frequency slope across the CSW family. Panel (a) displays the certified enclosures for $dM_{\max}/d\Lambda = \partial_\Lambda M(\sigma_c, \Lambda)$ across all ten benchmark couplings $\Lambda \in \{0, 1, 2, 5, 10, 15, 20, 30, 50, 100\}$ (blue circles) together with the uniform-rectangle 8-slab corridor lower bounds $\inf_{\sigma \in \lbrack 0.2670, 0.2740 \rbrack} M_\Lambda(\sigma, \Lambda)$ on $\Lambda \in \lbrack 0, 2 \rbrack$ (teal horizontal segments). Panel (b) shows the certified turning-window concavity enclosure $M_{\sigma\sigma} < 0$ (amber shaded band and upper bound, left axis) and the certified negative frequency slope $\partial_{\sigma_0}\omega_0 < 0$ (teal dashed squares, right axis) across $\Lambda \in \lbrack 0, 20 \rbrack$.](figures/fig2_corridor_first_law.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots the certified turning-curve coupling derivative dM_max/dLambda against Lambda from 0 to 100, showing blue error-barred points descending smoothly from 0.0322 at Lambda = 0 to 0.0105 at Lambda = 100, all strictly above the dashed zero baseline, with teal horizontal segments on [0, 2] marking the certified lower bounds across the eight uniform-rectangle corridor slabs. Panel (b) covers Lambda from 0 to 20, displaying an amber shaded band for the certified concavity interval M_ss strictly below zero on the left axis (upper bound at or below -1.2995 at every benchmark through Lambda = 20) paired with teal dashed squares for the strictly negative frequency slope d(w0)/dsigma from -0.404 to -0.645 on the right axis.
-->

Both panels in Figure 2 remain bounded strictly away from zero with wide margins throughout their certified domains: the outward-rounded slab-wise lower bounds on $M_\Lambda$ stay at or above $0.02304$ across $\mathcal{R}$, and the outward-rounded turning-point concavity upper bound stays at or below $-1.2995$ at every benchmark through $\Lambda = 20$, ensuring non-degenerate transverse eigenvalue crossing at every simple turning point.

# Certified Quantitative Results and Proofs of Main Theorems {#sec.results}

We first record the certified turning-point enclosures produced by `code/csw_turning_cert.c` across all ten benchmark couplings $\Lambda \in \{0, 1, 2, 5, 10, 15, 20, 30, 50, 100\}$ (archived verbatim in `results/results_bench.txt`). Every turning window $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$ is an exact rational interval (defined by `BENCH_SPECS` $\pm$ `pad_e6_t` in units of $10^{-6}$ in `code/csw_turning_cert.c`, matching the gap-closure endpoints in `results/results_gap.txt` and the exact midpoints $\bar{\sigma}_c = (\sigma_L + \sigma_R)/2$ in Table 5) on which $\partial_\sigma M(\sigma_L, \Lambda) > 0$, $\partial_\sigma M(\sigma_R, \Lambda) < 0$, $\phi_{\tilde{\omega}}$ is non-decaying, and $\partial_\Lambda M > 0$ hold rigorously. Because non-dyadic decimal rationals are enclosed outward in binary64 via `irat(..., 1000000)` and printed outward-rounded to six decimal places (`FE_DOWNWARD` / `FE_UPWARD`), the outward-rounded $\sigma_c(\Lambda)$ enclosures printed in `results/results_bench.txt` widen each tested endpoint by $10^{-6}$. Table 1 distinguishes these exact tested windows $[\sigma_L, \sigma_R]$ from the outward-rounded interval enclosures for $\sigma_c(\Lambda)$, $M_{\max}(\Lambda)$, and $M_{\max}(\Lambda)/\sqrt{\Lambda}$.

| $\Lambda$ | Tested $[\sigma_L, \sigma_R]$ (exact) | Outward $\sigma_c(\Lambda)$ | Outward $M_{\max}(\Lambda)$ | $M_{\max}/\sqrt{\Lambda}$ |
|-----:|----------------------|----------------------|----------------------------|----------------------|
| 0 | $[0.271013, 0.271104]$ | $[0.271012, 0.271105]$ | $[0.63300079, 0.63300089]$ | - |
| 1 | $[0.271572, 0.271663]$ | $[0.271571, 0.271664]$ | $[0.66499975, 0.66499985]$ | $[0.664999, 0.665000]$ |
| 2 | $[0.268974, 0.269065]$ | $[0.268973, 0.269066]$ | $[0.69647569, 0.69647578]$ | $[0.492482, 0.492483]$ |
| 5 | $[0.253199, 0.253280]$ | $[0.253198, 0.253281]$ | $[0.78633677, 0.78633687]$ | $[0.351660, 0.351661]$ |
| 10 | $[0.224481, 0.224562]$ | $[0.224480, 0.224563]$ | $[0.92065348, 0.92065366]$ | $[0.291136, 0.291137]$ |
| 15 | $[0.201468, 0.201549]$ | $[0.201467, 0.201550]$ | $[1.03942710, 1.03942754]$ | $[0.268378, 0.268380]$ |
| 20 | $[0.183649, 0.183730]$ | $[0.183648, 0.183731]$ | $[1.14661542, 1.14661590]$ | $[0.256391, 0.256392]$ |
| 30 | $[0.158156, 0.158287]$ | $[0.158155, 0.158288]$ | $[1.33618714, 1.33619261]$ | $[0.243953, 0.243955]$ |
| 50 | $[0.127980, 0.128111]$ | $[0.127979, 0.128112]$ | $[1.65221218, 1.65222215]$ | $[0.233658, 0.233660]$ |
| 100 | $[0.093406, 0.093757]$ | $[0.093405, 0.093758]$ | $[2.25721319, 2.25733803]$ | $[0.225721, 0.225734]$ |

: Exact rational tested turning windows $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$ (from `BENCH_SPECS` $\pm$ `pad_e6_t` in `code/csw_turning_cert.c`) alongside the outward-rounded certified enclosures for $\sigma_c(\Lambda)$, $M_{\max}(\Lambda)$, and $M_{\max}(\Lambda)/\sqrt{\Lambda}$ printed verbatim in `results/results_bench.txt` (every lower bound rounded via `FE_DOWNWARD`, every upper bound via `FE_UPWARD`).

Across the same ten turning windows, the jet integrator certifies the physical oscillation frequency $\omega_0(\sigma_c)$, its strictly negative amplitude slope $\partial_{\sigma_0}\omega_0 < 0$ (verified across the entire window for $\Lambda \le 50$ and at the midpoint for $\Lambda = 100$), strict concavity $M_{\sigma\sigma} < 0$ on $\Lambda \le 20$, and the strictly positive turning-curve coupling slope $dM_{\max}/d\Lambda = \partial_\Lambda M(\sigma_c, \Lambda) > 0$. Table 2 records these outward-rounded derivative enclosures.

```{=latex}
\needspace{18\baselineskip}
```

| $\Lambda$ | $\omega_0(\sigma_c)$ | $\partial_{\sigma_0}\omega_0$ | $M_{\sigma\sigma}$ | $dM_{\max}/d\Lambda$ |
|-----:|----------------------|--------------------|--------------------|----------------------|
| 0 | $[0.853027, 0.853070]$ | $[-0.4062, -0.4019]$ | $[-6.434, -1.299]$ | $[0.032116, 0.032196]$ |
| 1 | $[0.847971, 0.848013]$ | $[-0.4169, -0.4131]$ | $[-7.262, -2.097]$ | $[0.031750, 0.031817]$ |
| 2 | $[0.844301, 0.844345]$ | $[-0.4291, -0.4249]$ | $[-9.032, -2.249]$ | $[0.031107, 0.031173]$ |
| 5 | $[0.838010, 0.838051]$ | $[-0.4681, -0.4638]$ | $[-13.586, -5.435]$ | $[0.028703, 0.028770]$ |
| 10 | $[0.833709, 0.833755]$ | $[-0.5337, -0.5276]$ | $[-25.423, -10.518]$ | $[0.025120, 0.025192]$ |
| 15 | $[0.831767, 0.831818]$ | $[-0.5964, -0.5847]$ | $[-52.011, -3.727]$ | $[0.022446, 0.022530]$ |
| 20 | $[0.830637, 0.830692]$ | $[-0.6523, -0.6387]$ | $[-72.877, -6.642]$ | $[0.020432, 0.020524]$ |
| 30 | $[0.829302, 0.829411]$ | $[-0.8696, -0.6164]$ | - | $[0.017487, 0.017797]$ |
| 50 | $[0.828007, 0.828134]$ | $[-1.3538, -0.4586]$ | - | $[0.013938, 0.014664]$ |
| 100 | $[0.826579, 0.827037]$ | $[-1.2282, -1.2186]$ | - | $[0.006720, 0.014270]$ |

: Outward-rounded certified frequency, frequency-slope, concavity, and coupling-derivative enclosures across $\Lambda \in \{0, \dots, 100\}$ from `results/results_bench.txt` (at $\Lambda = 100$, $\partial_{\sigma_0}\omega_0$ is certified at the window midpoint).

Beyond the ten discrete benchmark slices, the continuous turning-corridor certification partitions the uniform two-dimensional rectangle $\mathcal{R} = [0.2670, 0.2740] \times [0, 2]$ into eight contiguous exact rational slabs $[0.2670, 0.2740] \times [k/4, (k+1)/4]$ ($k = 0, \dots, 7$; archived in `results/results_corridor.txt`). Across all $16{,}268$ certified leaves, the certifier proves $\partial_\Lambda M \ge 0.02304 > 0$ and $\partial_{\sigma_0}\omega_0 < 0$ everywhere in $\mathcal{R}$, with $\partial_{\sigma_0} M > 0$ on the left wall $\sigma_0 = 0.2670$, $\partial_{\sigma_0} M < 0$ on the right wall $\sigma_0 = 0.2740$, and all $7/7$ interior slab interfaces ($\Lambda \in \{0.25, \dots, 1.75\}$, $118$ overlapping leaf pairs per interface, minimum overlap margin $\ge 9.993 \times 10^{-9}$) passing exact-interface join certification, as summarized in Table 3. On slabs 3 and 4, the outward-rounded upper bounds on $\omega_{0,\sigma}$ ($-5.678 \times 10^{-5}$ and $-5.830 \times 10^{-5}$) are tighter than on adjacent slabs simply because adaptive bisection stops as soon as $\omega_{0,\sigma} < 0$ is certified on each leaf (whereas slabs 5-7 split one level deeper on every interior cell and recover wider margins).

| Slab $k$ | Coupling $[\Lambda_k, \Lambda_{k+1}]$ | Certified leaves ($L+R+C$) | $\inf_{\mathrm{slab}} M_\Lambda$ | $\sup_{\mathrm{slab}} \omega_{0,\sigma}$ |
|------:|-------------------|-----------------------|----------------:|----------------:|
| 0 | $[0.00, 0.25]$ | $200 + 400 + 1000$ | $\ge 0.02455$ | $\le -0.0552$ |
| 1 | $[0.25, 0.50]$ | $200 + 400 + 1000$ | $\ge 0.02405$ | $\le -0.0334$ |
| 2 | $[0.50, 0.75]$ | $200 + 400 + 1000$ | $\ge 0.02339$ | $\le -0.0094$ |
| 3 | $[0.75, 1.00]$ | $200 + 400 + 1200$ | $\ge 0.02311$ | $\le -5.678 \times 10^{-5}$ |
| 4 | $[1.00, 1.25]$ | $200 + 338 + 1911$ | $\ge 0.02304$ | $\le -5.830 \times 10^{-5}$ |
| 5 | $[1.25, 1.50]$ | $200 + 200 + 2000$ | $\ge 0.02582$ | $\le -0.1023$ |
| 6 | $[1.50, 1.75]$ | $200 + 200 + 2000$ | $\ge 0.02535$ | $\le -0.0826$ |
| 7 | $[1.75, 2.00]$ | $219 + 200 + 2000$ | $\ge 0.02484$ | $\le -0.0609$ |

: Outward-rounded zero-gap 8-slab uniform-rectangle turning-corridor certification on $\mathcal{R} = [0.2670, 0.2740] \times [0, 2]$ from `results/results_corridor.txt` (`FE_DOWNWARD` on $\inf M_\Lambda$, `FE_UPWARD` on $\sup \omega_{0,\sigma}$).

To prove that no additional local maximum of $\sigma_0 \mapsto M(\sigma_0, \Lambda)$ exists outside the benchmark windows inside $[0.2670, 0.2740]$ at $\Lambda \in \{0, 1, 2\}$, we run the gap-closure certification mode (`--only-gap`, archived across 12 shards in `results/results_gap.txt`). At each $\Lambda \in \{0, 1, 2\}$, the certifier verifies the exact boundary signs $\partial_{\sigma_0} M(0.2670, \Lambda) > 0$, $\partial_{\sigma_0} M(\sigma_L(\Lambda), \Lambda) > 0$, $\partial_{\sigma_0} M(\sigma_R(\Lambda), \Lambda) < 0$, and $\partial_{\sigma_0} M(0.2740, \Lambda) < 0$, and covers the left gap $[0.2670, \sigma_L(\Lambda)]$ and right gap $[\sigma_R(\Lambda), 0.2740]$ without gap by exact rational leaves on each of which $\phi_{\tilde{\omega}}$ is non-decaying and either the required sign of $\partial_{\sigma_0} M$ holds directly or $\partial_{\sigma_0}^2 M < 0$ holds: $962$ leaves ($488$ left, $474$ right) at $\Lambda = 0$, $1{,}061$ leaves ($574$ left, $487$ right) at $\Lambda = 1$, and $1{,}270$ leaves ($366$ left, $904$ right) at $\Lambda = 2$, totaling $3{,}293$ certified leaves with zero failures. Intra-shard adjacent leaves spanning different $R_*$ levels in `verify_gap_segment_joins` are joined by strict containment of a shared canonical `dw = 2e-10, R = 20.0` anchor bracket via tail-funnel transitivity, matching `code/csw_turning_cert.c`.

Turning to radial linear stability, direct five-component Plücker integration closed by the degree-3 matrix Riccati exterior tail certifies $N_{<0}(\sigma_{\mathrm{sub}}, \Lambda) = 0$ on the sub-critical side and $N_{<0}(\sigma_{\mathrm{sup}}, \Lambda) = 1$ on the super-critical side across all seven couplings $\Lambda \in \{0, 1, 2, 5, 10, 15, 20\}$. Table 4 reports the outward-rounded certified gluing margins $\lambda_{\min}(R+K)$ and exterior coercivity margins $m_{\mathrm{tail}}$ for both branches.

```{=latex}
\needspace{15\baselineskip}
```

| $\Lambda$ | $\sigma_{\mathrm{sub}}$ ($N_{<0}=0$) | Sub-critical $r_K,\; m_{\mathrm{tail}}$ | $\sigma_{\mathrm{sup}}$ ($N_{<0}=1$) | Super-critical $r_K,\; m_{\mathrm{tail}}$ |
|-----:|----------------|-----------------------|----------------|-----------------------|
| 0 | $0.246$ | $\ge 0.0369,\; 0.0032$ | $0.297$ | $\ge 0.0476,\; 0.0070$ |
| 1 | $0.246$ | $\ge 0.0377,\; 0.0038$ | $0.297$ | $\ge 0.0456,\; 0.0078$ |
| 2 | $0.244$ | $\ge 0.0377,\; 0.0041$ | $0.295$ | $\ge 0.0428,\; 0.0085$ |
| 5 | $0.228$ | $\ge 0.0337,\; 0.0036$ | $0.279$ | $\ge 0.0344,\; 0.0090$ |
| 10 | $0.199$ | $\ge 0.0204,\; 0.0010$ | $0.250$ | $\ge 0.0198,\; 0.0076$ |
| 15 | $0.176$ | $\ge 0.0283,\; 0.0003$ | $0.227$ | $\ge 0.0100,\; 0.0049$ |
| 20 | $0.178$ | $\ge 0.0215,\; 0.0006$ | $0.209$ | $\ge 0.0446,\; 0.0029$ |

: Certified Plücker + degree-3 Riccati sub-critical stability ($N_{<0}=0$) and super-critical instability ($N_{<0}=1$) at exact tested rational anchors $\sigma_{\mathrm{sub}}, \sigma_{\mathrm{sup}}$ (`irat(..., 1000)` in `code/csw_turning_cert.c`), with outward-rounded lower bounds $r_K, m_{\mathrm{tail}}$ from `results/results_bench.txt` across $\Lambda \in \{0, 1, 2, 5, 10, 15, 20\}$.

To confirm that no additional negative or near-zero eigenvalue lies close to the crossing mode at the turning curve, we evaluate the shifted Plücker + Riccati operator at $\lambda_{\mathrm{shift}} = -0.002$ and $\lambda_{\mathrm{shift}} = +0.002$ at the turning-window midpoint $\bar{\sigma}_c(\Lambda)$ across $\Lambda \in \{0, 1, 2, 5, 10, 15\}$. Table 5 collects the resulting outward-rounded isolation margins, proving $N_{<-0.002} = 0$ and $N_{<+0.002} = 1$ at every slice.

```{=latex}
\needspace{14\baselineskip}
```

| $\Lambda$ | Midpoint $\bar{\sigma}_c$ | Shift $-0.002$ ($N=0$): $r_K,\; m_{\mathrm{tail}}$ | Shift $+0.002$ ($N=1$): $r_K,\; m_{\mathrm{tail}}$ |
|-----:|--------------|--------------------------|--------------------------|
| 0 | $0.2710585$ | $\ge 0.0643,\; 0.0052$ | $\ge 0.0408,\; 0.0027$ |
| 1 | $0.2716175$ | $\ge 0.0662,\; 0.0060$ | $\ge 0.0439,\; 0.0036$ |
| 2 | $0.2690195$ | $\ge 0.0669,\; 0.0065$ | $\ge 0.0452,\; 0.0040$ |
| 5 | $0.2532395$ | $\ge 0.0648,\; 0.0068$ | $\ge 0.0429,\; 0.0033$ |
| 10 | $0.2245215$ | $\ge 0.0596,\; 0.0064$ | $\ge 0.0364,\; 0.0004$ |
| 15 | $0.2015085$ | $\ge 0.0336,\; 0.0074$ | $\ge 0.0135,\; 0.0008$ |

: Certified coordinate-gauge turning-point spectral isolation ($N_{<-0.002}=0$, $N_{<+0.002}=1$) at the exact tested rational midpoints $\bar{\sigma}_c = (\sigma_L + \sigma_R)/2$ of the exact windows $[\sigma_L, \sigma_R]$ in Table 1 (`irat(sigL_e6 + sigR_e6, 2000000)`), with outward-enclosed rational shifts $\mathrm{irat}(\mp 1, 500)$ and outward-rounded lower bounds $r_K, m_{\mathrm{tail}}$ from `results/results_bench.txt` across $\Lambda \in \{0, 1, 2, 5, 10, 15\}$.

```{=latex}
\needspace{16\baselineskip}
```

Across all seven benchmark couplings in Table 4 and all six couplings in Table 5, every gluing margin $\lambda_{\min}(R(R_*) + K(1/R_*))$ stays at or above $0.0100$, while every exterior Riccati coercivity margin $m_{\mathrm{tail}}$ remains strictly positive ($\ge 3 \times 10^{-4}$). Figure 3 plots these certified spectral margins across both the stability anchors and the shifted turning-point isolation checks on a logarithmic scale.

![Certified positive eigenvalue margins for direct Plücker plus degree-3 Riccati spectral verification. Panel (a) shows the gluing margin $\lambda_{\min}(R+K)$ (solid curves) and exterior tail coercivity margin $\lambda_{\min}(M_{\mathrm{tail}})$ (dashed curves) at all seven sub-critical ($N_{<0}=0$, blue circles) and super-critical ($N_{<0}=1$, red squares) anchors on $\Lambda \in \lbrack 0, 20 \rbrack$. Panel (b) shows the shifted-eigenvalue turning-point isolation margins at $\lambda_{\mathrm{shift}} = -0.002$ ($N_{<-0.002}=0$, teal circles) and $\lambda_{\mathrm{shift}} = +0.002$ ($N_{<+0.002}=1$, amber squares) across $\Lambda \in \lbrack 0, 15 \rbrack$.](figures/fig3_spectral_margins.pdf)

<!-- audio-description
Two-panel logarithmic-scale figure. Panel (a) plots certified positive eigenvalue margins from 1.5e-4 to 1.2e-1 against Lambda from 0 to 20: solid blue circles (sub-critical gluing margin lambda_min(R+K), 0.020 to 0.038) and solid red squares (super-critical gluing margin, 0.010 to 0.048) sit above dashed blue and red curves for the Riccati tail coercivity margins (0.0003 to 0.0090), all strictly positive. Panel (b) plots the turning-point spectral isolation margins for Lambda from 0 to 15, showing teal solid and dashed circles for lambda_shift = -0.002 (N = 0) and amber solid and dashed squares for lambda_shift = +0.002 (N = 1), all strictly positive across the entire range.
-->

Eight paired control and negative-control sabotage tests at production parameters ($\sigma_0$, $\Delta\tilde{\omega}$, $R_*$) verify that the certifier discriminates cleanly between valid and corrupted inputs: every unsabotaged control must pass and every single-mutation sabotage must reject: (1) claiming $N_{<0} = 0$ on super-critical $\Lambda = 10$ ($\sigma_0 = 0.250$, $R_* = 16$, $\Delta\tilde{\omega} = 5 \times 10^{-11}$); (2) claiming $N_{<0} = 1$ on sub-critical $\Lambda = 20$ ($\sigma_0 = 0.178$, $R_* = 20$, $\Delta\tilde{\omega} = 2 \times 10^{-11}$, MVT); (3) dropping the $K_1, K_2, K_3$ Riccati tail terms at $\Lambda = 10$ ($\sigma_0 = 0.250$); (4) shifting the frequency bracket by $+10^{-3}$ at sub-critical $\Lambda = 5$ ($\sigma_0 = 0.228$, $R_* = 16$); (5) breaking self-adjoint symmetry $V_{12}$ by a factor $1.05$ at $\Lambda = 10$ ($\sigma_0 = 0.250$); (6) claiming $M_\sigma > 0$ at the right turning endpoint $\sigma_0 = 0.183730$ for $\Lambda = 20$ ($R_* = 21$); (7) claiming $M_\Lambda < 0$ at $\sigma_0 = 0.224521$ inside the $\Lambda = 10$ turning window ($R_* = 20$); and (8) claiming $N_{<+0.002} = 0$ at $\sigma_0 = 0.224521$ inside the $\Lambda = 10$ turning window ($R_* = 17$, $\Delta\tilde{\omega} = 2 \times 10^{-11}$). All eight controls pass and all eight sabotages are rejected cleanly (`results/results_bench.txt`, `results/results_spot.txt`).

We now assemble the formal proofs of Theorems 1.1, 1.2, and 1.3.

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.corridor}]
The exact First Law $dM = \omega_0\,dN + I_\Lambda\,d\Lambda$ with $I_\Lambda > 0$ is proved in Lemma~\ref{lem.firstlaw}. On the uniform rectangle $\mathcal{R} = [0.2670, 0.2740] \times [0, 2]$, the eight exact rational slabs $[0.2670, 0.2740] \times [k/4, (k+1)/4]$ ($k = 0, \dots, 7$) cover $\mathcal{R}$ without gap. On every leaf of the 8-slab cover (Table~3), Lemma~\ref{lem.funnel} and the 2D MVT jet certification establish ground-state existence, uniqueness, and a single $C^1$ branch across contiguous leaves, together with $\omega_0 < 1$, $\partial_{\sigma_0}\omega_0 < 0$, and $\partial_\Lambda M(\sigma_0, \Lambda) \ge c_0 = 0.02304 > 0$, while the wall certifications establish $\partial_{\sigma_0} M(0.2670, \Lambda) > 0$ and $\partial_{\sigma_0} M(0.2740, \Lambda) < 0$ for every $\Lambda \in [0, 2]$.

For any fixed $\Lambda \in [0, 2]$, the continuous function $\sigma_0 \mapsto M(\sigma_0, \Lambda)$ on the compact interval $[0.2670, 0.2740]$ cannot attain its maximum at either endpoint because $\partial_{\sigma_0} M(0.2670, \Lambda) > 0$ and $\partial_{\sigma_0} M(0.2740, \Lambda) < 0$; hence it attains its maximum at an interior turning point $\sigma_c(\Lambda) \in (0.2670, 0.2740)$ with $\partial_{\sigma_0} M(\sigma_c(\Lambda), \Lambda) = 0$, proving (1). For any $0 \le \Lambda_1 < \Lambda_2 \le 2$, let $\sigma_* := \sigma_c(\Lambda_1) \in (0.2670, 0.2740)$. Because the horizontal segment $\{\sigma_*\} \times [\Lambda_1, \Lambda_2]$ lies entirely inside $\mathcal{R}$, the fundamental theorem of calculus gives
\begin{align*}
M_{\max}^{\mathrm{cor}}(\Lambda_2) &\ge M(\sigma_*, \Lambda_2) = M(\sigma_*, \Lambda_1) + \int_{\Lambda_1}^{\Lambda_2} \partial_\Lambda M(\sigma_*, t)\,dt \\
&\ge M_{\max}^{\mathrm{cor}}(\Lambda_1) + c_0\,(\Lambda_2 - \Lambda_1) > M_{\max}^{\mathrm{cor}}(\Lambda_1),
\end{align*}
proving (2). For (3), fix $\Lambda \in \{0, 1, 2\}$. On the left gap $[0.2670, \sigma_L(\Lambda)]$, the gap-closure certification (\texttt{results/results\_gap.txt}) verifies $\partial_{\sigma_0} M(0.2670, \Lambda) > 0$, $\partial_{\sigma_0} M(\sigma_L(\Lambda), \Lambda) > 0$, and that every $\sigma_0 \in [0.2670, \sigma_L(\Lambda)]$ lies in a certified leaf satisfying either $\partial_{\sigma_0} M(\sigma_0, \Lambda) > 0$ or $\partial_{\sigma_0}^2 M(\sigma_0, \Lambda) < 0$. If $S_L := \{\sigma_0 \in [0.2670, \sigma_L(\Lambda)] : \partial_{\sigma_0} M(\sigma_0, \Lambda) \le 0\}$ were nonempty, then $s_1 := \sup S_L < \sigma_L(\Lambda)$ would satisfy $\partial_{\sigma_0} M(s_1, \Lambda) = 0$ and $\partial_{\sigma_0} M(\sigma_0, \Lambda) > 0$ for all $\sigma_0 \in (s_1, \sigma_L(\Lambda)]$, forcing $\partial_{\sigma_0}^2 M(s_1, \Lambda) \ge 0$ and contradicting $\partial_{\sigma_0}^2 M(s_1, \Lambda) < 0$. Hence $\partial_{\sigma_0} M(\sigma_0, \Lambda) > 0$ for all $\sigma_0 \in [0.2670, \sigma_L(\Lambda)]$. Symmetrically, on $[\sigma_R(\Lambda), 0.2740]$ the certified endpoint signs $\partial_{\sigma_0} M < 0$ and the leaf-wise dichotomy ($\partial_{\sigma_0} M < 0$ or $\partial_{\sigma_0}^2 M < 0$) force $\partial_{\sigma_0} M(\sigma_0, \Lambda) < 0$ everywhere on $[\sigma_R(\Lambda), 0.2740]$ (considering $s_0 := \inf\{\sigma_0 \in [\sigma_R(\Lambda), 0.2740] : \partial_{\sigma_0} M(\sigma_0, \Lambda) \ge 0\} > \sigma_R(\Lambda)$). Combined with strict concavity $\partial_{\sigma_0}^2 M < 0$ throughout $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$ (Table~2), $\sigma_0 \mapsto M(\sigma_0, \Lambda)$ has a unique global maximiser $\sigma_c(\Lambda)$ on $[0.2670, 0.2740]$, and $\sigma_c(\Lambda) \in (\sigma_L(\Lambda), \sigma_R(\Lambda))$. The outward-rounded benchmark enclosures in Table~1 therefore yield $\sigma_c(0) \le 0.271105 < 0.271571 \le \sigma_c(1)$ and $\sigma_c(2) \le 0.269066 < 0.271571 \le \sigma_c(1)$, proving (3).
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.bench}]
At each benchmark coupling $\Lambda \in \{0, 1, 2, 5, 10, 15, 20, 30, 50, 100\}$, the endpoint certifications establish $\partial_{\sigma_0} M(\sigma_L, \Lambda) > 0$ and $\partial_{\sigma_0} M(\sigma_R, \Lambda) < 0$, while the contiguous subinterval cover of $[\sigma_L(\Lambda), \sigma_R(\Lambda)]$ verifies ground-state existence, uniqueness, smoothness (Lemma~\ref{lem.funnel}), and $\partial_\Lambda M > 0$ throughout the window (Tables~1 and~2). At $\Lambda \in \{0, 1, 2\}$, Theorem~\ref{thm.corridor}(3) proves that $\sigma_0 \mapsto M(\sigma_0, \Lambda)$ is strictly increasing on $[0.2670, \sigma_L(\Lambda)]$ and strictly decreasing on $[\sigma_R(\Lambda), 0.2740]$, so the local window maximum $M_{\max}(\Lambda)$ equals $M_{\max}^{\mathrm{cor}}(\Lambda)$ identically. For $\Lambda \in \{0, 1, 2, 5, 10, 15, 20\}$, the second-order jet additionally certifies $\partial_{\sigma_0}^2 M(\sigma_0, \Lambda) < 0$ and $\partial_{\sigma_0}\omega_0(\sigma_0, \Lambda) < 0$ on every subinterval, so $\partial_{\sigma_0} M(\cdot, \Lambda)$ is strictly decreasing and vanishes at a unique simple maximum $\sigma_c(\Lambda) \in (\sigma_L, \sigma_R)$; concavity further sharpens the upper bound on $M_{\max}(\Lambda)$ via $M(\sigma_c) \le M(\sigma_j) + \frac{1}{2} M_\sigma(\sigma_j)^2 / \inf(-M_{\sigma\sigma})$ for $j \in \{L, R\}$. For $\Lambda \in \{30, 50, 100\}$, the maximum over $[\sigma_L, \sigma_R]$ is enclosed from below by $\max(M(\sigma_L), M(\sigma_R))$ and from above by the uniform interval hull across the subinterval partition, yielding the outward-rounded tabulated enclosures for $M_{\max}(\Lambda)$ and $M_{\max}(\Lambda)/\sqrt{\Lambda}$.
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.spectral}]
Part (1) follows from Lemmas~\ref{lem.liouville} and~\ref{lem.newton}. Part (2) is Lemma~\ref{lem.wronskian}. For part (3), at each benchmark coupling $\Lambda \in \{0, 1, 2, 5, 10, 15, 20\}$ and each sub-critical anchor $\sigma_{\mathrm{sub}} < \sigma_L(\Lambda)$ and super-critical anchor $\sigma_{\mathrm{sup}} > \sigma_R(\Lambda)$ listed in Table~4, the five-component Plücker integration certifies $0$ (respectively $1$, strictly transverse with $y_1' = y_3 - y_4 < 0$) zeros of $y_1 = \det U$ on $(0, R_*]$, while the degree-3 matrix Riccati inequality certifies $M_{\mathrm{tail}}(u) \succ 0$ on $[0, 1/R_*]$ and $R(R_*) + K(1/R_*) \succ 0$, ruling out any conjugate point on $[R_*, \infty)$. By the Sturm-Liouville Morse-index theorem, $N_{<0}(\sigma_{\mathrm{sub}}, \Lambda) = 0$ and $N_{<0}(\sigma_{\mathrm{sup}}, \Lambda) = 1$. The identical shifted Plücker + Riccati certification with outward-enclosed exact rational coordinate-gauge shifts $\lambda_{\mathrm{shift}} \in \mathrm{irat}(\mp 1, 500)$ enclosing $\mp 1/500 = \mp 0.002$ at the exact turning-window midpoint $\bar{\sigma}_c(\Lambda) = (\sigma_L(\Lambda) + \sigma_R(\Lambda))/2$ for $\Lambda \in \{0, 1, 2, 5, 10, 15\}$ (Table~5) certifies $N_{<-1/500}(\bar{\sigma}_c, \Lambda) = 0$ and $N_{<+1/500}(\bar{\sigma}_c, \Lambda) = 1$, establishing that the unique simple eigenvalue in $[-1/500, +1/500)$ is the lowest eigenvalue $\Omega_{\mathrm{coord},0}^2(\bar{\sigma}_c, \Lambda)$ and satisfies $\Omega_{\mathrm{coord},1}^2(\bar{\sigma}_c, \Lambda) \ge +1/500$ (equivalently $\Omega_{\mathrm{phys},1}^2(\bar{\sigma}_c, \Lambda) \ge \frac{1}{500}\,C_\infty > 0$).
\end{proof}
```

# Concluding remarks {#sec.concluding}

We have established a rigorous two-parameter analytical and computer-assisted framework for four-dimensional Colpi-Shapiro-Wasserman quartic self-interacting boson stars. Exact symbolic algebra verifies that the First Law $dM = \omega_0\,dN + I_\Lambda\,d\Lambda$ ($I_\Lambda > 0$), the self-adjoint $2 \times 2$ Sturm-Liouville pulsation reduction on nodeless ground states with essential spectrum $[(1-\omega_0)^2/C_\infty, \infty)$ in origin gauge (equivalently $[(1-\omega_0)^2, \infty)$ in physical gauge $H_{\mathrm{phys}} = H/\sqrt{C_\infty}$), the formal $\Lambda$-independent conformal symplectic Newtonian cancellation at $\sigma_0 \to 0^+$, and the turning-point Wronskian slope identity all extend cleanly to arbitrary $\Lambda \ge 0$. Coupling these identities to a deterministic directed-rounding C99 interval certifier proves zero-gap strict monotonicity of $M_{\max}^{\mathrm{cor}}(\Lambda)$ across the entire uniform rectangle $[0.2670, 0.2740] \times [0, 2]$, closes the maximiser gaps across $[0.2670, 0.2740]$ at $\Lambda \in \{0, 1, 2\}$ to prove genuine critical-amplitude non-monotonicity $\sigma_c(0) < \sigma_c(1)$ and $\sigma_c(2) < \sigma_c(1)$, pins ten turning-point benchmarks from $\Lambda = 0$ to $\Lambda = 100$ whose normalized masses $M_{\max}(\Lambda)/\sqrt{\Lambda}$ (for $\Lambda > 0$) descend toward the numerical CSW strong-coupling TOV value $0.217533$, and directly certifies sub-critical radial stability ($N_{<0} = 0$) and super-critical single-mode instability ($N_{<0} = 1$) at benchmarks $\Lambda \le 20$, and coordinate-gauge turning-point spectral isolation at the exact window midpoints for $\Lambda \le 15$.

Three scope boundaries apply to these results. First, Theorems 1.1, 1.2, and 1.3 govern spherically symmetric ($\ell = 0$) linear radial perturbations of the ground-state equilibrium family; non-radial ($\ell \ge 1$) perturbations, excited radial nodes, and nonlinear orbital or asymptotic stability are outside the scope of this work. Second, the continuous zero-gap two-dimensional uniform-rectangle corridor certification covers $\Lambda \in [0, 2]$, while higher couplings $\Lambda \in \{5, 10, 15, 20, 30, 50, 100\}$ are certified at discrete benchmark slices with continuous $\sigma_0$-windows around each turning point. Third, direct Plücker plus Riccati spectral stability and instability are certified through $\Lambda = 20$ (with turning-point spectral isolation certified through $\Lambda = 15$), while $\Lambda \in \{30, 50, 100\}$ certify the turning-point mass, frequency, and First-Law coupling derivative without an accompanying spectral count.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/self-interacting-boson-star-paper (DOI: 10.5281/zenodo.25661451).

The symbolic derivation script, C99 interval certifier, certified outputs, and figure generators accompany this manuscript in the `code/`, `results/`, and `figures/` directories. Verification rests on symbolic algebra, strict IEEE-754 binary64 C99 interval arithmetic with outward-rounded decimal printing, and paired control/sabotage checks.

The symbolic script `code/derive_csw_identities.py` (SymPy) verifies all 86 algebraic identities (background conservation, Jacobians, First Law, self-adjoint pulsation potentials, essential spectrum, Plücker lift, exterior Riccati factorization, conformal Newtonian desingularization, CARE, static-tangent zero mode, and turning-point Wronskian slope) with exact zero residual (`results/derive_csw_identities.txt`). The standalone C99 certifier `code/csw_turning_cert.c` (with headers `code/csw_common.h` and `code/csw_corridor.h`) is compiled with `gcc` under strict IEEE-754 flags:
```bash
-std=c99 -Wall -Wextra -Werror -ffp-contract=off \
  -frounding-math -fno-fast-math -mno-fma -mno-80387 \
  -fno-builtin -lm
```
Interval arithmetic uses explicit x86_64 MXCSR upward rounding (`RC=+inf`, verifying at startup that FTZ/DAZ bits `0x8040` are clear) with negated lower bounds `[-n, h]`, and outward-rounded decimal printing uses C99 `fesetround(FE_DOWNWARD)` for lower bounds and `fesetround(FE_UPWARD)` for upper bounds with checked return values (since glibc `printf` reads the rounding state set by `fesetround`, not MXCSR alone). In v1.1, both spectral forcing paths enclose the full degree-10 Taylor remainder of `p_pt`, all unused `J2` slots and result structs are zero-initialized, CLI shard/index arguments are validated, point exits and anchor brackets use consistent affine/midpoint centers, all 7/7 interior slab joins are verified by exact-interface membership with zero-gap $\sigma_0$-coverage and funnel compatibility, and Table 5 evaluates exact midpoints `(sigL + sigR)/2` with outward-enclosed rational shifts $\mathrm{irat}(\mp 1, 500)$. Machine-code disassembly (`objdump -d`) and undefined-symbol inspection (`nm -u`) confirm zero FMA, zero hardware square-root, zero x87 instructions, and zero external transcendental or algebraic math functions across both `-O0` and `-O2` binaries (`libm` is linked solely for `fesetround`; `results/audit_cert.txt`). Byte-identical `-O0 == -O2 == UBSan` execution is verified on benchmarks $\Lambda \in \{0, 1, 2\}$ and all eight paired control+sabotage tests, and the full v1.1 `-O2` benchmark suite (`results/results_bench.txt`) together with the archived 12-shard gap-closure (`results/results_gap.txt`) and 8-slab corridor (`results/results_corridor.txt`) logs carry SHA-256 digests in `results/SHA256SUMS`. Eight paired control and sabotage tests at production parameters pass every control and reject every corrupted input, and an independent 28-digit `mpmath` script (`code/mpmath_crosscheck.py`, `results/mpmath_crosscheck.txt`) confirms midpoint masses, frequencies, the First Law balance $\partial_\Lambda M = \omega_0\,\partial_\Lambda N + I_\Lambda$, and the numerical CSW TOV value $0.21753349$.

To run the fast spot-check (`SHA256SUMS`, 86 CAS identities, machine-code and symbol audit, `-O0 == -O2` on $\Lambda \in \{0, 1, 2\}$ plus paired sabotage, `mpmath`, and archive diff) or full reproduction:
```bash
bash code/replay.sh quick
bash code/replay.sh all
bash code/run_cert.sh
```
The scripts `figures/make_figures.py` and `intro/figures/fig1_csw_boost.py` read the certified outputs in `results/` to generate all figures.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Monica Colpi, Stuart L. Shapiro, and Ira Wasserman, whose equilibrium formulation in *Boson Stars: Gravitational Equilibria of Self-Interacting Scalar Fields* [CSW86], together with Ben Kain's radial pulsation reduction in *Boson stars and their radial oscillations* [Kai21], is the starting point of the two-parameter stability analysis here.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[BW00]** P. Bizoń and A. Wasserman, *On existence of mini-boson stars*, Commun. Math. Phys. **215** (2000), 357-373, doi:10.1007/s002200000307, arXiv:gr-qc/0002034.

**[CDRS24]** E. Chávez Nambo, A. Diez-Tejedor, A. A. Roque, and O. Sarbach, *Linear stability of nonrelativistic self-interacting boson stars*, Phys. Rev. D **109** (2024), 104011, doi:10.1103/PhysRevD.109.104011, arXiv:2402.07998.

**[CSW86]** M. Colpi, S. L. Shapiro, and I. Wasserman, *Boson Stars: Gravitational Equilibria of Self-Interacting Scalar Fields*, Phys. Rev. Lett. **57** (1986), 2485-2488, doi:10.1103/PhysRevLett.57.2485.

**[FLP87]** R. Friedberg, T. D. Lee, and Y. Pang, *Scalar soliton stars and black holes*, Phys. Rev. D **35** (1987), 3640-3657, doi:10.1103/PhysRevD.35.3640.

**[Gle88]** M. Gleiser, *Stability of boson stars*, Phys. Rev. D **38** (1988), 2376-2385, doi:10.1103/PhysRevD.38.2376.

**[GW89]** M. Gleiser and R. Watkins, *Gravitational stability of scalar matter*, Nucl. Phys. B **319** (1989), 733-746, doi:10.1016/0550-3213(89)90627-5.

**[Jet92]** P. Jetzer, *Boson stars*, Phys. Rept. **220** (1992), 163-227, doi:10.1016/0370-1573(92)90123-H.

**[Kai21]** B. Kain, *Boson stars and their radial oscillations*, Phys. Rev. D **103** (2021), 123003, doi:10.1103/PhysRevD.103.123003, arXiv:2106.01740.

**[Kau68]** D. J. Kaup, *Klein-Gordon Geon*, Phys. Rev. **172** (1968), 1331-1342, doi:10.1103/PhysRev.172.1331.

**[Kus91]** F. V. Kusmartsev, E. W. Mielke, and F. E. Schunck, *Gravitational stability of boson stars*, Phys. Rev. D **43** (1991), 3895-3901, doi:10.1103/PhysRevD.43.3895.

**[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in E. Kaucher, U. Kulisch, and Ch. Ullrich (eds.), *Computer Arithmetic: Scientific Computation and Programming Languages*, B. G. Teubner, Stuttgart, 1987, 255-286.

**[LP12]** S. L. Liebling and C. Palenzuela, *Dynamical Boson Stars*, Living Rev. Relativ. **15** (2012), 6, doi:10.12942/lrr-2012-6, arXiv:1202.5809.

**[LP89]** T. D. Lee and Y. Pang, *Stability of mini-boson stars*, Nucl. Phys. B **315** (1989), 477-516, doi:10.1016/0550-3213(89)90365-9.

**[Per26]** M. Perreault, *Radial stability of four-dimensional mini-boson stars across the Kaup mass*, Zenodo (2026), doi:10.5281/zenodo.25620866.

**[RB69]** R. Ruffini and S. Bonazzola, *Systems of Self-Gravitating Particles in General Relativity and the Concept of an Equation of State*, Phys. Rev. **187** (1969), 1767-1783, doi:10.1103/PhysRev.187.1767.

**[SBH24]** N. M. Santos, C. L. Benone, and C. A. R. Herdeiro, *Radial stability of spherical bosonic stars and critical points*, JCAP **06** (2024), 068, doi:10.1088/1475-7516/2024/06/068, arXiv:2404.07257.

**[SS90]** E. Seidel and W. Suen, *Dynamical evolution of boson stars: Perturbing the ground state*, Phys. Rev. D **42** (1990), 384-403, doi:10.1103/PhysRevD.42.384.

**[Waz47]** T. Ważewski, *Sur un principe topologique de l'examen de l'allure asymptotique des intégrales des équations différentielles ordinaires*, Ann. Soc. Polon. Math. **20** (1947), 279-313.
