#!/usr/bin/env python3
"""Generate warm companion figure intro/figures/fig1_csw_boost.pdf (and .png)."""

import re
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


FIG_DIR = Path(__file__).resolve().parent
RESULTS = FIG_DIR.parent.parent / "results"

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.5,
    "axes.labelsize": 10,
    "axes.titlesize": 10.2,
    "legend.fontsize": 7.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def solve_csw_mass_float(phi0: float, lam: float) -> float:
    """Fast floating-point ground-state shooting solver for warm illustration."""
    def shoot(wt):
        wt2 = wt * wt
        def rhs(r, y):
            A, C, phi, psi = y
            if A <= 0 or A > 1e5 or C <= 0 or abs(phi) > 1e4:
                return [0.0, 0.0, 0.0, 0.0]
            p2 = phi * phi
            U = p2 + 0.5 * lam * p2 * p2
            dU = 1.0 + lam * p2
            invr = 1.0 / r
            dA = -A * (A - 1.0) * invr + r * A * (A * (wt2 * C * p2 + U) + psi * psi)
            dC = -C * (A - 1.0) * invr - r * C * (A * (wt2 * C * p2 - U) + psi * psi)
            dpsi = -(2.0 * invr + (A - 1.0) * invr - r * A * U) * psi - A * (wt2 * C - dU) * phi
            return [dA, dC, psi, dpsi]

        r0 = 1e-4
        p2 = phi0 * phi0
        U0 = p2 + 0.5 * lam * p2 * p2
        dU0 = 1.0 + lam * p2
        a2 = (wt2 * p2 + U0) / 3.0
        c2 = -(a2 + wt2 * p2 - U0) / 2.0
        f2 = -(wt2 - dU0) * phi0 / 6.0
        y0 = [1.0 + a2 * r0 * r0, 1.0 + c2 * r0 * r0, phi0 + f2 * r0 * r0, 2.0 * f2 * r0]

        def ev_zero(r, y): return y[2]
        ev_zero.terminal = True; ev_zero.direction = -1
        def ev_turn(r, y): return y[3] if r > 0.2 else -1.0
        ev_turn.terminal = True; ev_turn.direction = 1

        rmax = 32.0 + 1.8 * np.sqrt(lam + 1.0)
        sol = solve_ivp(rhs, (r0, rmax), y0, events=[ev_zero, ev_turn], rtol=1e-8, atol=1e-10, max_step=0.25)
        if len(sol.t_events[0]) > 0:
            return +1, sol
        if len(sol.t_events[1]) > 0:
            return -1, sol
        return (+1 if sol.y[3, -1] < 0.0 else -1), sol

    wmin = np.sqrt(1.0 + lam * phi0 * phi0)
    lo, hi = wmin + 1e-6, wmin + 0.3
    for _ in range(18):
        if shoot(hi)[0] > 0:
            break
        lo = hi
        hi = wmin + 2.0 * (hi - wmin)
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        if shoot(mid)[0] > 0:
            hi = mid
        else:
            lo = mid
    _, sol = shoot(0.5 * (lo + hi))
    r_last = sol.t[-1]
    A_last = sol.y[0, -1]
    return 0.5 * r_last * (1.0 - 1.0 / A_last)


def parse_bench_points(path: Path):
    text = path.read_text(encoding="utf-8")
    pts = {}
    for blk in re.split(r"(?=  Lam =\s*\d+:)", text):
        m = re.match(r"  Lam =\s*(\d+): PASS", blk)
        if not m:
            continue
        lam = int(m.group(1))
        sc = re.search(r"sigma_c\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        mm = re.search(r"M_max\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        pts[lam] = (
            0.5 * (float(sc.group(1)) + float(sc.group(2))),
            0.5 * (float(mm.group(1)) + float(mm.group(2))),
            (float(sc.group(1)), float(sc.group(2))),
        )
    return pts


def main():
    pts = parse_bench_points(RESULTS / "results_bench.txt")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.0))

    # Panel (a): Mass vs central amplitude curves for Lambda = 0, 2, 5, 10, 20
    palette = [
        (0,  "#2563eb", "$\\Lambda = 0$ (mini-boson star)"),
        (2,  "#0d9488", "$\\Lambda = 2$"),
        (5,  "#d97706", "$\\Lambda = 5$"),
        (10, "#9333ea", "$\\Lambda = 10$"),
        (20, "#dc2626", "$\\Lambda = 20$"),
    ]
    for lam, col, lbl in palette:
        smax = 0.34 if lam <= 5 else (0.29 if lam == 10 else 0.25)
        s_grid = np.linspace(0.03, smax, 26)
        ms = [solve_csw_mass_float(s, float(lam)) for s in s_grid]
        ax1.plot(s_grid, ms, color=col, lw=1.6, label=lbl, zorder=3)
        sc, mm, _ = pts[lam]
        ax1.scatter([sc], [mm], color=col, edgecolor="white", s=46, zorder=5)

    # Connect certified peaks with an interpolated guide
    peak_lams = [0, 1, 2, 5, 10, 15, 20]
    ax1.plot([pts[l][0] for l in peak_lams], [pts[l][1] for l in peak_lams],
             color="#111827", lw=1.2, ls="--", zorder=4, label="Interpolated guide through certified peaks")

    ax1.annotate("Stable left,\nunstable right", xy=(pts[20][0], pts[20][1]), xytext=(0.266, 1.09),
                 arrowprops=dict(arrowstyle="->", color="#111827", lw=0.9, shrinkA=0, shrinkB=5),
                 fontsize=8.0, color="#111827",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#f9fafb", ec="#9ca3af", lw=0.6))

    ax1.set_xlim(0.02, 0.36)
    ax1.set_ylim(0.20, 1.24)
    ax1.set_xlabel("Central field amplitude $\\sigma_0$")
    ax1.set_ylabel("Total mass $M$")
    ax1.set_title("(a) Self-repulsion lifts the maximum mass")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.3)

    # Panel (b): Certified mild-repulsion bulge sigma_c(1) > sigma_c(0) inside the 8-slab corridor
    ax2.add_patch(Rectangle((0.0, 0.2670), 2.0, 0.0070, fc="#0d9488", alpha=0.14, ec="#0f766e", lw=1.1,
                            zorder=1, label="Certified 8-slab corridor $[0.2670, 0.2740] \\times [0, 2]$"))
    for k in range(1, 8):
        ax2.axvline(0.25 * k, color="#0f766e", lw=0.5, ls=":", alpha=0.6, zorder=2)

    xs = [0.0, 1.0, 2.0]
    ys = [pts[0][0], pts[1][0], pts[2][0]]
    yerr = [0.5 * (pts[l][2][1] - pts[l][2][0]) for l in (0, 1, 2)]
    ax2.errorbar(xs, ys, yerr=yerr, fmt="o-", color="#b45309", ecolor="#78350f",
                 capsize=4, markersize=5.5, lw=1.7, zorder=4, label="Certified turning-point enclosures")
    ax2.axhline(pts[0][2][1], color="#6b7280", lw=0.9, ls="--", zorder=3, label="Upper bound on $\\sigma_c(0)$")

    ax2.annotate("Mild repulsion first\nraises $\\sigma_c$ above $\\sigma_c(0)$",
                 xy=(1.0, ys[1]), xytext=(0.72, 0.2725),
                 arrowprops=dict(arrowstyle="->", color="#78350f", lw=0.9, shrinkA=0, shrinkB=5),
                 fontsize=8.0, color="#78350f",
                 bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#d97706", lw=0.6))

    ax2.set_xlim(-0.10, 2.10)
    ax2.set_ylim(0.2650, 0.2746)
    ax2.set_xlabel("Self-interaction strength $\\Lambda$")
    ax2.set_ylabel("Critical central amplitude $\\sigma_c(\\Lambda)$")
    ax2.set_title("(b) Surprising initial bulge inside the certified corridor")
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.3)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        out = FIG_DIR / f"fig1_csw_boost.{ext}"
        kwargs = {"bbox_inches": "tight"}
        if ext == "png":
            kwargs["dpi"] = 220
        fig.savefig(out, **kwargs)
        print("Wrote", out)
    plt.close(fig)


if __name__ == "__main__":
    main()
