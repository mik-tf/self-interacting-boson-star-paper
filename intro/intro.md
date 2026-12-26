---
title: "When Self-Repulsion Makes a Quantum Star Heavier: Turning Curves and Stability of Boson Stars"
author: "Michaël Perreault"
description: "A plain-English companion to the computer-assisted proof of turning-curve monotonicity, critical-amplitude non-monotonicity, and radial stability for four-dimensional Colpi-Shapiro-Wasserman self-interacting boson stars."
date: "2026-12-26"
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
header_title: "When self-repulsion makes a quantum star heavier"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A boson star is a self-gravitating ball of quantum matter held up against its own gravity by wave pressure rather than heat or nuclear burning. Without self-interaction, that balance fails at a modest ceiling called the Kaup mass; switching on even a mild repulsive quartic self-interaction lifts the maximum mass steadily, yet first pushes the critical central field amplitude upward before pulling it down. This plain-English introduction explains the exact First Law, the uniform-rectangle turning corridor, and the radial stability proof of the accompanying research paper *Turning-curve monotonicity, non-monotonic critical amplitude, and radial stability of four-dimensional self-interacting boson stars*.

**Keywords.** self-interacting boson stars, Colpi-Shapiro-Wasserman model, First Law, turning curve, radial stability, computer-assisted proof.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25661451](https://doi.org/10.5281/zenodo.25661451). Preprint. CC BY 4.0.*

# From mini-boson stars to self-interacting stars {#sec.intro}

In Einstein's general relativity, a massive complex scalar field can form a smooth, horizonless, self-gravitating clump known as a boson star. When the bosons interact only through gravity, Kaup [Kau68] and Ruffini and Bonazzola [RB69] found that the equilibrium family reaches a maximum mass of roughly $0.633$ in natural Planck units before turning over. Below that Kaup peak the star oscillates stably when squeezed radially; above the peak it develops a single exponentially growing radial instability mode, as proved globally on the non-interacting slice in [Per26].

In 1986, Colpi, Shapiro, and Wasserman [CSW86] asked what happens when the bosons also repel one another through a quartic potential term $\frac{1}{2}\Lambda\,\phi^4$ with coupling strength $\Lambda \ge 0$. Their numerical calculations showed a dramatic change: repulsive pressure helps support the star against gravity, lifting the maximum mass $M_{\max}(\Lambda)$ all the way into the astrophysical regime, growing like $0.22\,\sqrt{\Lambda}$ at large coupling. Turning these numerical curves and variational arguments into a rigorous, gap-free mathematical proof across two parameters $(\sigma_0, \Lambda)$ requires controlling both the nonlinear gravitational background and the linearized radial oscillation spectrum at the same time.

# Why the maximum mass must strictly climb {#sec.firstlaw}

The analytical starting point of our result is an exact differential conservation identity, the First Law of self-interacting boson stars. Along any smooth two-parameter family of static spherical equilibria parameterized by central field amplitude $\sigma_0$ and quartic coupling $\Lambda$, the total ADM mass $M$, the conserved particle number $N$, and the asymptotic oscillation frequency $\omega_0$ satisfy
$$dM = \omega_0\,dN + I_\Lambda\,d\Lambda, \qquad I_\Lambda = \frac{H_\infty}{4}\int_0^\infty r^2 \frac{A(r)}{H(r)}\,\phi(r)^4\,dr > 0,$$
where $H_\infty = \lim_{r \to \infty} H(r) > 0$. Every factor inside the integral $I_\Lambda$ is strictly positive everywhere inside the star. At fixed particle number $N$, the First Law immediately implies $(\partial M/\partial \Lambda)_N = I_\Lambda > 0$: turning on repulsive self-interaction strictly raises the mass of a star with fixed particle count. Along the turning curve $\sigma_c(\Lambda)$ where $\partial_{\sigma_0} M = 0$, the First Law implies $\partial_{\sigma_0} N = 0$ as well, so mass and particle-number maxima coincide, and by the envelope theorem the peak mass changes at the rate
$$\frac{dM_{\max}}{d\Lambda}(\Lambda) = \partial_\Lambda M(\sigma_c(\Lambda), \Lambda) = \omega_0(\sigma_c, \Lambda)\,\frac{dN_{\max}}{d\Lambda}(\Lambda) + I_\Lambda(\sigma_c, \Lambda).$$

Because the particle-number contribution $\omega_0\,\partial_\Lambda N$ is not guaranteed to be positive by pure algebra alone (at $\Lambda = 0$, it supplies more than 90 percent of the total slope $dM_{\max}/d\Lambda \approx 0.0322$), proving that $M_{\max}(\Lambda)$ climbs without pause requires certifying $\partial_\Lambda M > 0$ directly across the two-dimensional turning corridor. What is even less obvious is how the critical central amplitude $\sigma_c(\Lambda)$ behaves when $\Lambda$ is turned on from zero.

![How repulsive quartic self-interaction lifts the equilibrium mass curve and produces an initial critical-amplitude bulge. Panel (a) shows floating-point ground-state mass curves $M(\sigma_0)$ for $\Lambda = 0, 2, 5, 10, 20$ together with the certified turning-point maxima (filled circles joined by a dashed interpolated guide), separating stable sub-critical stars on the left from unstable super-critical stars on the right. Panel (b) zooms into the certified 8-slab uniform-rectangle corridor $\lbrack 0.2670, 0.2740 \rbrack \times \lbrack 0, 2 \rbrack$ (teal band), where the certified turning-point enclosures and gap-closure proof show that mild repulsion first pushes $\sigma_c(1)$ strictly above $\sigma_c(0)$ before pulling $\sigma_c(2)$ back below $\sigma_c(1)$.](figures/fig1_csw_boost.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots total mass M against central field amplitude sigma_0 from 0.02 to 0.36 for five values of the quartic coupling Lambda = 0 (blue), 2 (teal), 5 (amber), 10 (purple), and 20 (red), showing each curve rising to a marked peak joined by a dashed interpolated guide that climbs from M = 0.633 at Lambda = 0 to M = 1.147 at Lambda = 20 while shifting leftward at larger Lambda, with a callout noting stable stars to the left and unstable stars to the right. Panel (b) zooms onto the certified 8-slab teal corridor [0.2670, 0.2740] x [0, 2] for Lambda from 0 to 2, displaying certified amber turning-point error bars at Lambda = 0, 1, and 2 against a dashed horizontal line at the upper bound of sigma_c(0), visibly demonstrating the strict bulge sigma_c(1) > sigma_c(0) before the curve descends at Lambda = 2.
-->

Figure 1 displays both effects side by side. In panel (a), increasing $\Lambda$ raises the peak mass steadily from $0.633$ at $\Lambda = 0$ to $1.147$ at $\Lambda = 20$ (and past $2.257$ at $\Lambda = 100$). In panel (b), zooming into $\Lambda \in [0, 2]$ reveals a subtle relativistic surprise: turning on mild self-repulsion first makes the star withstand a *higher* central amplitude before tipping over, with outward-rounded certified intervals and gap-closure uniqueness proving $\sigma_c(0) \le 0.271105 < 0.271571 \le \sigma_c(1)$ and $\sigma_c(2) \le 0.269066 < 0.271571 \le \sigma_c(1)$, before the strong-coupling scaling $\sigma_c(\Lambda) \sim 0.967/\sqrt{\Lambda}$ takes over at larger $\Lambda$.

# Checking stability across two parameters {#sec.stability}

Following Gleiser [Gle88], Gleiser and Watkins [GW89], Lee and Pang [LP89], and Kain [Kai21], small spherically symmetric radial perturbations of a self-interacting boson star can be written as a coupled two-field oscillation problem. Using an explicit invertible Liouville map, we transform these linearized Einstein-Klein-Gordon equations into a formally self-adjoint $2 \times 2$ Sturm-Liouville operator $\mathcal{L}(\sigma_0, \Lambda)$ for every $\Lambda \ge 0$. Three exact structural properties hold uniformly in $\Lambda$:

- **Unchanged continuum edge and Newtonian limit:** At spatial infinity, the quartic term decays like $\phi^4 \sim e^{-4\kappa r}$, so the essential spectrum remains $[(1-\omega_0)^2, \infty)$ for all $\Lambda \ge 0$. At small amplitude $\sigma_0 \to 0^+$, our conformal symplectic rescaling removes every $1/\sigma_0$ singularity and shows that all $\Lambda$-dependent terms vanish at $\sigma_0 = 0$, leaving the exact $\Lambda$-independent Newtonian Riccati limit.
- **Exact turning-point slope identity:** Differentiating the equilibrium branch at fixed $\Lambda$ produces an explicit static-tangent zero-mode candidate that is square-integrable if and only if $\partial_{\sigma_0} M = 0$. Whenever $M_{\sigma\sigma} < 0$ and $\partial_{\sigma_0}\omega_0 < 0$ at $\sigma_c(\Lambda)$, the fundamental squared frequency $\Omega_0^2$ crosses zero transversely with negative slope.
- **Rigorous oscillation counting:** To count negative eigenvalues without missing any mode at large radius, we lift the $2 \times 2$ system to a five-component Plücker compound ODE on the Lagrangian Grassmannian and close the infinite exterior $r \in [R_*, \infty)$ with a degree-3 matrix Riccati inequality.

Combining these analytical identities with a deterministic directed-rounding C99 interval certifier, we certify four complementary layers: a continuous 8-slab uniform-rectangle corridor $[0.2670, 0.2740] \times [0, 2]$ proving strict monotonicity of the corridor maximum mass $M_{\max}^{\mathrm{cor}}(\Lambda)$ for every real $\Lambda \in [0, 2]$; a gap-closure certificate over $[0.2670, 0.2740]$ at $\Lambda \in \{0, 1, 2\}$ locating the unique corridor maximiser inside each turning window and proving strict non-monotonicity $\sigma_c(0) < \sigma_c(1)$ and $\sigma_c(2) < \sigma_c(1)$; ten high-precision turning-point benchmarks across $\Lambda \in \{0, 1, 2, 5, 10, 15, 20, 30, 50, 100\}$ verifying strict concavity $M_{\sigma\sigma} < 0$ on $\Lambda \le 20$ and normalized peak masses $M_{\max}(\Lambda)/\sqrt{\Lambda}$ descending across the sampled benchmarks toward the numerical CSW strong-coupling TOV value $0.217533$; and direct Plücker plus Riccati spectral stability ($N_{<0} = 0$ sub-critical) and instability ($N_{<0} = 1$ super-critical) across $\Lambda \in \{0, 1, 2, 5, 10, 15, 20\}$, reinforced by turning-point spectral isolation ($N_{<-0.002} = 0$, $N_{<+0.002} = 1$) across $\Lambda \in \{0, 1, 2, 5, 10, 15\}$.

# Trusting the computer-assisted proof {#sec.trust}

Every algebraic identity behind the background Jacobians, the First Law, the self-adjoint pulsation potentials, the Plücker equations, the small-amplitude conformal desingularization, and the turning-point Wronskian slope is checked symbolically in SymPy with exact zero residual across 86 automated identities. The C99 interval certifier uses strict IEEE-754 binary64 upward rounding with outward-rounded decimal printing via C99 `fesetround`, zero external transcendental or algebraic math functions, zero fused multiply-add instructions, and verified `-O0 == -O2` byte-identity on the spot, paired-sabotage, $\Lambda \le 50$ benchmark, and sample gap-closure runs, while eight paired control and sabotage tests at production parameters confirm that every valid control passes and every corrupted input (false mode counts, dropped exterior-tail terms, shifted frequency brackets, broken symmetry, and wrong derivative signs) is rejected.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Monica Colpi, Stuart L. Shapiro, and Ira Wasserman, whose equilibrium formulation in *Boson Stars: Gravitational Equilibria of Self-Interacting Scalar Fields* [CSW86], together with Ben Kain's radial pulsation reduction in *Boson stars and their radial oscillations* [Kai21], led us to the two-parameter stability framework on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full argument, including every theorem, symbolic derivation, interval enclosure, and reproducibility command, is given in the accompanying research paper *Turning-curve monotonicity, non-monotonic critical amplitude, and radial stability of four-dimensional self-interacting boson stars*.

# References {#sec.refs .unnumbered}

**[CSW86]** M. Colpi, S. L. Shapiro, and I. Wasserman, *Boson Stars: Gravitational Equilibria of Self-Interacting Scalar Fields*, Phys. Rev. Lett. **57** (1986), 2485-2488, doi:10.1103/PhysRevLett.57.2485.

**[Gle88]** M. Gleiser, *Stability of boson stars*, Phys. Rev. D **38** (1988), 2376-2385, doi:10.1103/PhysRevD.38.2376.

**[GW89]** M. Gleiser and R. Watkins, *Gravitational stability of scalar matter*, Nucl. Phys. B **319** (1989), 733-746, doi:10.1016/0550-3213(89)90627-5.

**[Kai21]** B. Kain, *Boson stars and their radial oscillations*, Phys. Rev. D **103** (2021), 123003, doi:10.1103/PhysRevD.103.123003, arXiv:2106.01740.

**[Kau68]** D. J. Kaup, *Klein-Gordon Geon*, Phys. Rev. **172** (1968), 1331-1342, doi:10.1103/PhysRev.172.1331.

**[LP89]** T. D. Lee and Y. Pang, *Stability of mini-boson stars*, Nucl. Phys. B **315** (1989), 477-516, doi:10.1016/0550-3213(89)90365-9.

**[Per26]** M. Perreault, *Radial stability of four-dimensional mini-boson stars across the Kaup mass*, Zenodo (2026), doi:10.5281/zenodo.25620866.

**[RB69]** R. Ruffini and S. Bonazzola, *Systems of Self-Gravitating Particles in General Relativity and the Concept of an Equation of State*, Phys. Rev. **187** (1969), 1767-1783, doi:10.1103/PhysRev.187.1767.
