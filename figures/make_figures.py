#!/usr/bin/env python3
"""Generate publication-grade figures for the self-interacting boson star paper
from certified C99 interval outputs.

Outputs:
  figures/fig1_csw_turning_curve.pdf (and .png)
  figures/fig2_corridor_first_law.pdf (and .png)
  figures/fig3_spectral_margins.pdf (and .png)
"""

import re
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIG_DIR = Path(__file__).resolve().parent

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


def parse_bench(path: Path):
    text = path.read_text(encoding="utf-8")
    blocks = re.split(r"(?=  Lam =\s*\d+:)", text)
    rows = []
    for blk in blocks:
        m = re.match(r"  Lam =\s*(\d+): PASS", blk)
        if not m:
            continue
        lam = int(m.group(1))
        sc = re.search(r"sigma_c\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        mm = re.search(r"M_max\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        w0 = re.search(r"w0\(s_c\)\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        w0s = re.search(r"w0_s(?:\(mid\))?\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        mss = re.search(r"M_ss\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        dml = re.search(r"dM_max/dLam\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        plk = re.search(
            r"Plucker:\s+sub\(([0-9.]+)\)\s+N<0=0\s+\[PASS\s+rk>=([0-9.]+)\s+mt>=([0-9.]+)\]"
            r"\s*\|\s*sup\(([0-9.]+)\)\s+N<0=1\s+\[PASS\s+rk>=([0-9.]+)\s+mt>=([0-9.]+)\]",
            blk,
        )
        iso = re.search(
            r"Isolation\(mid=([0-9.]+)\):\s+N<-0\.002=0\s+\[PASS\s+rk>=([0-9.]+)\s+mt>=([0-9.]+)\]"
            r"\s*\|\s*N<\+0\.002=1\s+\[PASS\s+rk>=([0-9.]+)\s+mt>=([0-9.]+)\]",
            blk,
        )
        row = {
            "lam": lam,
            "sc": (float(sc.group(1)), float(sc.group(2))),
            "M": (float(mm.group(1)), float(mm.group(2))),
            "w0": (float(w0.group(1)), float(w0.group(2))),
            "w0s": (float(w0s.group(1)), float(w0s.group(2))),
            "Mss": (float(mss.group(1)), float(mss.group(2))) if mss else None,
            "dMdL": (float(dml.group(1)), float(dml.group(2))),
            "plk": {
                "s_sub": float(plk.group(1)), "rk_sub": float(plk.group(2)), "mt_sub": float(plk.group(3)),
                "s_sup": float(plk.group(4)), "rk_sup": float(plk.group(5)), "mt_sup": float(plk.group(6)),
            } if plk else None,
            "iso": {
                "mid": float(iso.group(1)),
                "rk_m": float(iso.group(2)), "mt_m": float(iso.group(3)),
                "rk_p": float(iso.group(4)), "mt_p": float(iso.group(5)),
            } if iso else None,
        }
        rows.append(row)
    rows.sort(key=lambda r: r["lam"])
    return rows


def parse_corridor(path: Path):
    text = path.read_text(encoding="utf-8")
    slabs = []
    for m in re.finditer(
        r"slab\[(\d+)\]\s+Lam=\[\s*([0-9.]+),\s*([0-9.]+)\]\s+cor=\[([0-9.]+),([0-9.]+)\]:\s+PASS"
        r"\s*\|\s*leaves=(\d+)\+(\d+)\+(\d+)\s*\|\s*inf\(M_Lam\)>=([0-9.]+)\s+sup\(w0_s\)<=([0-9.eE+-]+)",
        text,
    ):
        slabs.append({
            "idx": int(m.group(1)),
            "L0": float(m.group(2)), "L1": float(m.group(3)),
            "sL": float(m.group(4)), "sR": float(m.group(5)),
            "lL": int(m.group(6)), "lR": int(m.group(7)), "lC": int(m.group(8)),
            "inf_MLam": float(m.group(9)),
            "sup_w0s": float(m.group(10)),
        })
    slabs.sort(key=lambda s: s["idx"])
    return slabs


def save_both(fig, stem: str):
    for ext in ("pdf", "png"):
        out = FIG_DIR / f"{stem}.{ext}"
        kwargs = {"bbox_inches": "tight"}
        if ext == "png":
            kwargs["dpi"] = 220
        fig.savefig(out, **kwargs)
        print("Wrote", out)
    plt.close(fig)


def make_fig1(rows, slabs):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.2))

    # Panel (a): 2D (Lambda, sigma_0) stability phase diagram + zoom inset on [0, 2]
    lams = np.array([r["lam"] for r in rows], dtype=float)
    sc_mid = np.array([0.5 * (r["sc"][0] + r["sc"][1]) for r in rows])

    # Smooth log-spaced interpolation for visual turning curve guide
    l_dense = np.linspace(0.0, 100.0, 400)
    sc_interp = np.interp(l_dense, lams, sc_mid)

    ax1.fill_between(l_dense, 0.0, sc_interp, color="#2563eb", alpha=0.10, zorder=1)
    ax1.fill_between(l_dense, sc_interp, 0.34, color="#dc2626", alpha=0.10, zorder=1)
    ax1.plot(lams, sc_mid, color="#111827", lw=1.6, ls="-", zorder=3, label="Interpolated turning-curve guide")
    ax1.scatter(lams, sc_mid, color="#d97706", edgecolor="#78350f", s=36, zorder=5, label="Certified $\\sigma_c$ benchmarks ($\\Lambda = 0$ to $100$)")

    # Certified Plucker sub/sup anchors
    plk_rows = [r for r in rows if r["plk"] is not None]
    ax1.scatter([r["lam"] for r in plk_rows], [r["plk"]["s_sub"] for r in plk_rows],
                color="#1d4ed8", marker="o", s=30, zorder=5, label="Plücker $N_{<0}=0$ anchors ($\\Lambda \\leq 20$)")
    ax1.scatter([r["lam"] for r in plk_rows], [r["plk"]["s_sup"] for r in plk_rows],
                color="#b91c1c", marker="s", s=30, zorder=5, label="Plücker $N_{<0}=1$ anchors ($\\Lambda \\leq 20$)")

    # Uniform rectangle corridor on [0, 2]
    ax1.add_patch(Rectangle((0.0, 0.2670), 2.0, 0.0070, fc="#0d9488", alpha=0.30, ec="#0f766e", lw=1.1, zorder=4))

    ax1.text(56.0, 0.056, "Schematic sub-critical region\n($N_{<0} = 0$ at $\\Lambda \\leq 20$)", fontsize=7.5, color="#1e40af", ha="center")
    ax1.text(22.0, 0.296, "Schematic super-critical\n($N_{<0} = 1$ at $\\Lambda \\leq 20$)", fontsize=7.2, color="#991b1b", ha="center")

    ax1.set_xlim(-2.0, 103.0)
    ax1.set_ylim(0.02, 0.335)
    ax1.set_xlabel("Quartic self-interaction coupling $\\Lambda$")
    ax1.set_ylabel("Central scalar amplitude $\\sigma_0$")
    ax1.set_title("(a) Two-dimensional phase sheet and turning curve")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.2)

    # Inset zooming on the uniform rectangle [0.2670, 0.2740] x [0, 2] and sigma_c(1) > sigma_c(0)
    ax_in = ax1.inset_axes([0.52, 0.42, 0.45, 0.29])
    ax_in.add_patch(Rectangle((0.0, 0.2670), 2.0, 0.0070, fc="#0d9488", alpha=0.14, ec="#0f766e", lw=1.0, zorder=1))
    for s in slabs[1:]:
        ax_in.axvline(s["L0"], color="#0f766e", lw=0.45, ls=":", alpha=0.65, zorder=2)
    l02 = [r["lam"] for r in rows if r["lam"] <= 2]
    sc02 = [0.5 * (r["sc"][0] + r["sc"][1]) for r in rows if r["lam"] <= 2]
    sc02_err = [0.5 * (r["sc"][1] - r["sc"][0]) for r in rows if r["lam"] <= 2]
    ax_in.errorbar(l02, sc02, yerr=sc02_err, fmt="o-", color="#b45309", ecolor="#78350f",
                   capsize=3, markersize=4.2, lw=1.3, zorder=4)
    ax_in.axhline(rows[0]["sc"][1], color="#6b7280", lw=0.7, ls="--", zorder=3)
    ax_in.annotate("$\\sigma_c(1) > \\sigma_c(0),\\;\\sigma_c(2)$", xy=(1.0, sc02[1]), xytext=(0.90, 0.27255),
                   arrowprops=dict(arrowstyle="->", color="#78350f", lw=0.8, shrinkA=0, shrinkB=3),
                   fontsize=6.9, color="#78350f")
    ax_in.set_xlim(-0.08, 2.08)
    ax_in.set_ylim(0.2666, 0.2744)
    ax_in.set_xticks([0, 0.5, 1.0, 1.5, 2.0])
    ax_in.set_yticks([0.267, 0.271, 0.274])
    ax_in.tick_params(labelsize=6.8)
    ax_in.set_title("8-slab corridor $[0.2670, 0.2740] \\times [0, 2]$", fontsize=7.3, pad=2.5)
    ax_in.grid(True, alpha=0.22, lw=0.5)

    # Panel (b): M_max(Lambda) and M_max(Lambda) / sqrt(Lambda) vs CSW asymptotic limit 0.217533
    m_mid = np.array([0.5 * (r["M"][0] + r["M"][1]) for r in rows])
    ax2.plot(lams, m_mid, "o-", color="#1d4ed8", markersize=4.8, lw=1.7, zorder=4, label="Certified $M_{\\max}(\\Lambda)$")
    ax2.set_xlim(-2.0, 103.0)
    ax2.set_ylim(0.50, 2.45)
    ax2.set_xlabel("Quartic self-interaction coupling $\\Lambda$")
    ax2.set_ylabel("Maximum ADM mass $M_{\\max}(\\Lambda)$", color="#1d4ed8")
    ax2.tick_params(axis="y", labelcolor="#1d4ed8")
    ax2.set_title("(b) Maximum mass growth and CSW asymptotic limit")
    ax2.grid(True, alpha=0.25, lw=0.6)

    ax2r = ax2.twinx()
    pos_rows = [r for r in rows if r["lam"] > 0]
    lp = np.array([r["lam"] for r in pos_rows], dtype=float)
    ratio = np.array([0.5 * (r["M"][0] + r["M"][1]) / np.sqrt(r["lam"]) for r in pos_rows])
    ax2r.plot(lp, ratio, "s--", color="#0f766e", markersize=4.5, lw=1.4, zorder=3, label="Normalized $M_{\\max}(\\Lambda)/\\sqrt{\\Lambda}$")
    ax2r.axhline(0.21753349, color="#b45309", lw=1.2, ls=":", zorder=2, label="CSW TOV value $0.217533$")
    ax2r.set_ylim(0.15, 0.72)
    ax2r.set_ylabel("Normalized mass $M_{\\max}(\\Lambda) / \\sqrt{\\Lambda}$", color="#0f766e")
    ax2r.tick_params(axis="y", labelcolor="#0f766e")

    h1, lb1 = ax2.get_legend_handles_labels()
    h2, lb2 = ax2r.get_legend_handles_labels()
    ax2.legend(h1 + h2, lb1 + lb2, loc="center right", frameon=True, framealpha=0.94, fontsize=7.4)

    fig.tight_layout()
    save_both(fig, "fig1_csw_turning_curve")


def make_fig2(rows, slabs):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.0))

    # Panel (a): Certified dM_max/dLam = I_Lam > 0 across benchmarks and 8 corridor slabs
    lams = np.array([r["lam"] for r in rows], dtype=float)
    dml_lo = np.array([r["dMdL"][0] for r in rows])
    dml_hi = np.array([r["dMdL"][1] for r in rows])
    dml_mid = 0.5 * (dml_lo + dml_hi)
    dml_err = 0.5 * (dml_hi - dml_lo)

    ax1.errorbar(lams, dml_mid, yerr=dml_err, fmt="o-", color="#1d4ed8", ecolor="#1e3a8a",
                 capsize=3, markersize=4.5, lw=1.5, zorder=4, label="Benchmark $dM_{\\max}/d\\Lambda = \\partial_\\Lambda M(\\sigma_c, \\Lambda)$")

    # Overlay uniform-rectangle corridor certified lower bounds on [0, 2]
    for idx, s in enumerate(slabs):
        lbl = "8-slab corridor lower bound $\\inf M_\\Lambda$" if idx == 0 else None
        ax1.plot([s["L0"], s["L1"]], [s["inf_MLam"], s["inf_MLam"]], color="#0f766e", lw=2.4, zorder=5, label=lbl)
    ax1.axhline(0.0, color="#6b7280", lw=0.8, ls="--", zorder=2)

    ax1.set_xlim(-2.0, 103.0)
    ax1.set_ylim(-0.001, 0.0365)
    ax1.set_xlabel("Quartic self-interaction coupling $\\Lambda$")
    ax1.set_ylabel("Mass slope $dM_{\\max}/d\\Lambda$")
    ax1.set_title("(a) Certified coupling derivative $dM_{\\max}/d\\Lambda > 0$")
    ax1.grid(True, alpha=0.25, lw=0.6)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.94, fontsize=7.6)

    # Panel (b): Certified concavity M_ss < 0 (Lambda <= 20) and frequency slope w0_s < 0 (Lambda <= 100)
    conc_rows = [r for r in rows if r["Mss"] is not None]
    lc = np.array([r["lam"] for r in conc_rows], dtype=float)
    mss_lo = np.array([r["Mss"][0] for r in conc_rows])
    mss_hi = np.array([r["Mss"][1] for r in conc_rows])

    ax2.fill_between(lc, mss_lo, mss_hi, color="#d97706", alpha=0.22, zorder=2, label="Certified $M_{\\sigma\\sigma}$ enclosure ($\\Lambda \\leq 20$)")
    ax2.plot(lc, mss_hi, "o-", color="#b45309", markersize=4.5, lw=1.5, zorder=4, label="Certified upper bound $\\sup M_{\\sigma\\sigma} < 0$")
    ax2.axhline(0.0, color="#6b7280", lw=0.9, ls="--", zorder=3)
    ax2.set_xlim(-0.8, 21.0)
    ax2.set_ylim(-78.0, 6.0)
    ax2.set_xlabel("Quartic self-interaction coupling $\\Lambda$")
    ax2.set_ylabel("Second derivative $M_{\\sigma\\sigma}(\\sigma, \\Lambda)$", color="#b45309")
    ax2.tick_params(axis="y", labelcolor="#b45309")
    ax2.set_title("(b) Certified concavity $M_{\\sigma\\sigma} < 0$ and frequency slope")
    ax2.grid(True, alpha=0.25, lw=0.6)

    ax2r = ax2.twinx()
    w0s_lo = np.array([r["w0s"][0] for r in conc_rows])
    w0s_hi = np.array([r["w0s"][1] for r in conc_rows])
    ax2r.plot(lc, 0.5 * (w0s_lo + w0s_hi), "s--", color="#0f766e", markersize=4.3, lw=1.4, zorder=3,
              label="Certified $\\partial_\\sigma \\omega_0 < 0$")
    ax2r.set_ylim(-0.75, 0.05)
    ax2r.set_ylabel("Frequency slope $\\partial_\\sigma \\omega_0(\\sigma_c, \\Lambda)$", color="#0f766e")
    ax2r.tick_params(axis="y", labelcolor="#0f766e")

    h1, lb1 = ax2.get_legend_handles_labels()
    h2, lb2 = ax2r.get_legend_handles_labels()
    ax2.legend(h1 + h2, lb1 + lb2, loc="lower left", frameon=True, framealpha=0.94, fontsize=7.4)

    fig.tight_layout()
    save_both(fig, "fig2_corridor_first_law")


def make_fig3(rows):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.6, 4.0))

    plk = [r for r in rows if r["plk"] is not None]
    lp = np.array([r["lam"] for r in plk], dtype=float)
    rk_sub = np.array([r["plk"]["rk_sub"] for r in plk])
    rk_sup = np.array([r["plk"]["rk_sup"] for r in plk])
    mt_sub = np.array([r["plk"]["mt_sub"] for r in plk])
    mt_sup = np.array([r["plk"]["mt_sup"] for r in plk])

    ax1.semilogy(lp, rk_sub, "o-", color="#1d4ed8", lw=1.6, markersize=5.0, label="Sub-critical ($N_{<0}=0$): $\\lambda_{\\min}(R+K)$")
    ax1.semilogy(lp, rk_sup, "s-", color="#b91c1c", lw=1.6, markersize=5.0, label="Super-critical ($N_{<0}=1$): $\\lambda_{\\min}(R+K)$")
    ax1.semilogy(lp, mt_sub, "o--", color="#2563eb", lw=1.2, markersize=4.2, alpha=0.85, label="Sub-critical: tail $\\lambda_{\\min}(M_{\\mathrm{tail}})$")
    ax1.semilogy(lp, mt_sup, "s--", color="#dc2626", lw=1.2, markersize=4.2, alpha=0.85, label="Super-critical: tail $\\lambda_{\\min}(M_{\\mathrm{tail}})$")
    ax1.set_xlim(-0.8, 21.0)
    ax1.set_ylim(1.5e-4, 1.2e-1)
    ax1.set_xlabel("Quartic self-interaction coupling $\\Lambda$")
    ax1.set_ylabel("Certified positive eigenvalue margin")
    ax1.set_title("(a) Plücker + Riccati stability/instability margins ($\\Lambda \\leq 20$)")
    ax1.grid(True, which="both", alpha=0.25, lw=0.6)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.2)

    iso = [r for r in rows if r["iso"] is not None]
    li = np.array([r["lam"] for r in iso], dtype=float)
    ax2.semilogy(li, [r["iso"]["rk_m"] for r in iso], "o-", color="#0f766e", lw=1.6, markersize=5.0,
                 label="$\\lambda_{\\mathrm{shift}}=-0.002$ ($N=0$): $\\lambda_{\\min}(R+K)$")
    ax2.semilogy(li, [r["iso"]["rk_p"] for r in iso], "s-", color="#b45309", lw=1.6, markersize=5.0,
                 label="$\\lambda_{\\mathrm{shift}}=+0.002$ ($N=1$): $\\lambda_{\\min}(R+K)$")
    ax2.semilogy(li, [r["iso"]["mt_m"] for r in iso], "o--", color="#14b8a6", lw=1.2, markersize=4.2,
                 label="$\\lambda_{\\mathrm{shift}}=-0.002$: tail $\\lambda_{\\min}(M_{\\mathrm{tail}})$")
    ax2.semilogy(li, [r["iso"]["mt_p"] for r in iso], "s--", color="#d97706", lw=1.2, markersize=4.2,
                 label="$\\lambda_{\\mathrm{shift}}=+0.002$: tail $\\lambda_{\\min}(M_{\\mathrm{tail}})$")
    ax2.set_xlim(-0.6, 15.8)
    ax2.set_ylim(2.0e-4, 1.5e-1)
    ax2.set_xlabel("Quartic self-interaction coupling $\\Lambda$")
    ax2.set_ylabel("Certified positive eigenvalue margin")
    ax2.set_title("(b) Turning-point isolation ($N_{<-0.002}=0, N_{<+0.002}=1$)")
    ax2.grid(True, which="both", alpha=0.25, lw=0.6)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.94, fontsize=7.2)

    fig.tight_layout()
    save_both(fig, "fig3_spectral_margins")


def main():
    rows = parse_bench(RESULTS / "results_bench.txt")
    slabs = parse_corridor(RESULTS / "results_corridor.txt")
    assert len(rows) == 10, f"Expected 10 benchmarks, got {len(rows)}"
    assert len(slabs) == 8, f"Expected 8 corridor slabs, got {len(slabs)}"
    make_fig1(rows, slabs)
    make_fig2(rows, slabs)
    make_fig3(rows)


if __name__ == "__main__":
    main()
