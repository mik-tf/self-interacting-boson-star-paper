#!/usr/bin/env python3
"""Independent arbitrary-precision mpmath cross-check for the 4D CSW
self-interacting boson star turning-curve and First Law certifications.

Reads certified intervals from results/results_bench.txt and verifies:
  1. Independent 28-digit mpmath RK4 shooting at each benchmark midpoint
     sigma_bar_c(Lam) agrees with certified C99 M_max(Lam) and w0(sigma_c).
  2. Central finite-difference partial derivatives dM/dLam and dN/dLam at
     Lam in {0, 1, 2, 5, 10} satisfy the exact First Law
       dM/dLam = w0 * (dN/dLam) + I_Lam,
     where I_Lam = (H_inf / 4) * int_0^inf r^2 (A/H) phi^4 dr > 0,
     and dM/dLam lies strictly inside the certified C99 dM_max/dLam interval.
  3. Independent mpmath TOV integration of the strong-coupling CSW equation
     of state rho_bar = 3*p_bar + 2*sqrt(2*p_bar) reproduces the asymptotic
     limit M_max(Lam)/sqrt(Lam) -> 0.21753349.
"""

import re
import sys
from pathlib import Path
import mpmath as mp

ROOT = Path(__file__).resolve().parent.parent
BENCH_PATH = ROOT / "results" / "results_bench.txt"


def parse_bench(path: Path):
    text = path.read_text(encoding="utf-8")
    rows = []
    for blk in re.split(r"(?=  Lam =\s*\d+:)", text):
        m = re.match(r"  Lam =\s*(\d+): PASS", blk)
        if not m:
            continue
        lam = int(m.group(1))
        sc = re.search(r"sigma_c\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        mm = re.search(r"M_max\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        w0 = re.search(r"w0\(s_c\)\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        dml = re.search(r"dM_max/dLam\s+in\s+\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", blk)
        rows.append({
            "lam": lam,
            "sc": (mp.mpf(sc.group(1)), mp.mpf(sc.group(2))),
            "M": (mp.mpf(mm.group(1)), mp.mpf(mm.group(2))),
            "w0": (mp.mpf(w0.group(1)), mp.mpf(w0.group(2))),
            "dMdL": (mp.mpf(dml.group(1)), mp.mpf(dml.group(2))),
        })
    rows.sort(key=lambda r: r["lam"])
    return rows


def shoot_csw(phi0, Lam, wt, rmax, h):
    wt2 = wt * wt
    p2 = phi0 * phi0
    U0 = p2 + mp.mpf("0.5") * Lam * p2 * p2
    dU0 = 1 + Lam * p2
    a2 = (wt2 * p2 + U0) / 3
    c2 = -(a2 + wt2 * p2 - U0) / 2
    f2 = -(wt2 - dU0) * phi0 / 6
    r = mp.mpf("1e-4")
    A = 1 + a2 * r * r
    C = 1 + c2 * r * r
    phi = phi0 + f2 * r * r
    psi = 2 * f2 * r
    I1 = mp.mpf(0)
    N = mp.mpf(0)

    def rhs(r, A, C, phi, psi):
        p2 = phi * phi
        U = p2 + mp.mpf("0.5") * Lam * p2 * p2
        dU = 1 + Lam * p2
        invr = 1 / r
        H = mp.sqrt(A * C)
        dA = -A * (A - 1) * invr + r * A * (A * (wt2 * C * p2 + U) + psi * psi)
        dC = -C * (A - 1) * invr - r * C * (A * (wt2 * C * p2 - U) + psi * psi)
        dpsi = -(2 * invr + (A - 1) * invr - r * A * U) * psi - A * (wt2 * C - dU) * phi
        dI = mp.mpf("0.25") * r * r * (A / H) * p2 * p2
        dN = r * r * H * wt * p2
        return dA, dC, psi, dpsi, dI, dN

    nsteps = int(rmax / float(h))
    for _ in range(nsteps):
        k1 = rhs(r, A, C, phi, psi)
        k2 = rhs(r + h / 2, A + h * k1[0] / 2, C + h * k1[1] / 2, phi + h * k1[2] / 2, psi + h * k1[3] / 2)
        k3 = rhs(r + h / 2, A + h * k2[0] / 2, C + h * k2[1] / 2, phi + h * k2[2] / 2, psi + h * k2[3] / 2)
        k4 = rhs(r + h, A + h * k3[0], C + h * k3[1], phi + h * k3[2], psi + h * k3[3])
        A += h * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6
        C += h * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6
        phi += h * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]) / 6
        psi += h * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3]) / 6
        I1 += h * (k1[4] + 2 * k2[4] + 2 * k3[4] + k4[4]) / 6
        N += h * (k1[5] + 2 * k2[5] + 2 * k3[5] + k4[5]) / 6
        r += h
        if A <= 0 or C <= 0 or abs(phi) > 1e4:
            return (+1, r, A, C, I1, N)
        if phi < 0:
            return (+1, r, A, C, I1, N)
        if r > mp.mpf("0.3") and psi > 0:
            return (-1, r, A, C, I1, N)
    return (+1 if psi < 0 else -1, r, A, C, I1, N)


def solve_ground_state(phi0, Lam, wt_hint=None):
    rmax = 24.0 + 1.6 * float(mp.sqrt(Lam + 1))
    h_coarse = mp.mpf("0.08")
    h_fine = mp.mpf("0.025")
    wmin = mp.sqrt(1 + Lam * phi0 * phi0)
    if wt_hint is not None:
        lo = wt_hint - mp.mpf("0.004")
        if lo < wmin + mp.mpf("1e-7"):
            lo = wmin + mp.mpf("1e-7")
        hi = wt_hint + mp.mpf("0.004")
    else:
        lo = wmin + mp.mpf("1e-5")
        hi = wmin + mp.mpf("0.35")
    for _ in range(20):
        if shoot_csw(phi0, Lam, hi, rmax, h_coarse)[0] > 0:
            break
        lo = hi
        hi = wmin + 2 * (hi - wmin)
    for _ in range(20):
        if shoot_csw(phi0, Lam, lo, rmax, h_coarse)[0] < 0:
            break
        hi = lo
        lo = wmin + (lo - wmin) / 2
    for _ in range(36):
        mid = (lo + hi) / 2
        if shoot_csw(phi0, Lam, mid, rmax, h_coarse)[0] > 0:
            hi = mid
        else:
            lo = mid
    c = (lo + hi) / 2
    lo = c - mp.mpf("1e-5")
    hi = c + mp.mpf("1e-5")
    for _ in range(44):
        mid = (lo + hi) / 2
        if shoot_csw(phi0, Lam, mid, rmax, h_fine)[0] > 0:
            hi = mid
        else:
            lo = mid
    wt = (lo + hi) / 2
    _, r, A, C, I1, N = shoot_csw(phi0, Lam, wt, rmax, h_fine)
    M = mp.mpf("0.5") * r * (1 - 1 / A)
    Hinf = mp.sqrt(C / A)
    w0 = wt * Hinf
    I_Lam = Hinf * I1
    return wt, M, N, w0, Hinf, I_Lam


def csw_tov_mass(p0):
    def R_of_P(P):
        return 3 * P + 2 * mp.sqrt(2 * P) if P > 0 else mp.mpf(0)

    r = mp.mpf("1e-6")
    R0 = R_of_P(p0)
    m = (R0 / 6) * r**3
    P = p0 - (R0 + p0) * (R0 / 6 + p0 / 2) * r**2 / 2
    h = mp.mpf("0.002")
    while P > 0 and r < 10:
        def f(r, m, P):
            R = R_of_P(P)
            return mp.mpf("0.5") * r * r * R, -(R + P) * (m + mp.mpf("0.5") * r**3 * P) / (r * (r - 2 * m))

        k1m, k1p = f(r, m, P)
        if P + h * k1p / 2 <= 0:
            h /= 2
            if h < mp.mpf("1e-13"):
                break
            continue
        k2m, k2p = f(r + h / 2, m + h * k1m / 2, P + h * k1p / 2)
        if P + h * k2p / 2 <= 0:
            h /= 2
            continue
        k3m, k3p = f(r + h / 2, m + h * k2m / 2, P + h * k2p / 2)
        if P + h * k3p <= 0:
            h /= 2
            continue
        k4m, k4p = f(r + h, m + h * k3m, P + h * k3p)
        m += h * (k1m + 2 * k2m + 2 * k3m + k4m) / 6
        P += h * (k1p + 2 * k2p + 2 * k3p + k4p) / 6
        r += h
    return m


def main():
    mp.mp.dps = 28
    rows = parse_bench(BENCH_PATH)
    if len(rows) != 10:
        print(f"ERROR: expected 10 benchmarks, found {len(rows)}", file=sys.stderr)
        sys.exit(1)

    wt_hints = {
        0: mp.mpf("1.243173176"),
        1: mp.mpf("1.263321016"),
        2: mp.mpf("1.279766070"),
        5: mp.mpf("1.313034819"),
        10: mp.mpf("1.340867559"),
        15: mp.mpf("1.354794982"),
        20: mp.mpf("1.362958958"),
        30: mp.mpf("1.371955051"),
        50: mp.mpf("1.379650475"),
        100: mp.mpf("1.385532893"),
    }

    print("=== INDEPENDENT MPMATH (28-DIGIT) CROSS-CHECK ===")
    print("\n[1] Benchmark Midpoints vs Certified C99 Enclosures")
    all_ok = True
    for r in rows:
        lam = r["lam"]
        s_mid = (r["sc"][0] + r["sc"][1]) / 2
        wt, M, N, w0, Hinf, I_Lam = solve_ground_state(s_mid, mp.mpf(lam), wt_hints[lam])
        m_mid = (r["M"][0] + r["M"][1]) / 2
        m_err = abs(M - m_mid)
        ok_w0 = (r["w0"][0] <= w0 <= r["w0"][1])
        ok_M = (M <= r["M"][1] + mp.mpf("1e-7")) and (m_err < mp.mpf("5e-5"))
        status = "PASS" if (ok_w0 and ok_M) else "FAIL"
        if status != "PASS":
            all_ok = False
        print(
            f"  Lam={lam:3d}: {status} | M_mp={mp.nstr(M, 10)} (cert [{mp.nstr(r['M'][0], 9)}, {mp.nstr(r['M'][1], 9)}])"
            f" | w0_mp={mp.nstr(w0, 8)} (in cert={ok_w0}) | I_Lam={mp.nstr(I_Lam, 7)}"
        )

        if lam in (0, 1, 2, 5, 10):
            dL = mp.mpf("1e-4")
            _, Mp, Np, _, _, _ = solve_ground_state(s_mid, mp.mpf(lam) + dL, wt)
            _, Mm, Nm, _, _, _ = solve_ground_state(s_mid, mp.mpf(lam) - dL, wt)
            dMdL = (Mp - Mm) / (2 * dL)
            dNdL = (Np - Nm) / (2 * dL)
            fl_res = abs(dMdL - (w0 * dNdL + I_Lam))
            ok_dM = (r["dMdL"][0] <= dMdL <= r["dMdL"][1])
            ok_fl = (fl_res < mp.mpf("2e-6"))
            if not (ok_dM and ok_fl):
                all_ok = False
            print(
                f"    First Law check: dM/dLam={mp.nstr(dMdL, 8)} (in cert={ok_dM}),"
                f" w0*dN/dLam={mp.nstr(w0 * dNdL, 8)}, I_Lam={mp.nstr(I_Lam, 8)},"
                f" |res|={mp.nstr(fl_res, 4)} [{'PASS' if (ok_dM and ok_fl) else 'FAIL'}]"
            )

    print("\n[2] Strong-Coupling CSW TOV Limit (rho_bar = 3*p_bar + 2*sqrt(2*p_bar))")
    a, b = mp.mpf("0.35"), mp.mpf("0.55")
    gr = (mp.sqrt(5) - 1) / 2
    for _ in range(36):
        c = b - gr * (b - a)
        d = a + gr * (b - a)
        if csw_tov_mass(c) > csw_tov_mass(d):
            b = d
        else:
            a = c
    p_star = (a + b) / 2
    m_tov = csw_tov_mass(p_star)
    ok_tov = abs(m_tov - mp.mpf("0.21753349")) < mp.mpf("5e-7")
    if not ok_tov:
        all_ok = False
    print(f"  p_bar_c = {mp.nstr(p_star, 9)}, M_max_TOV / sqrt(Lam) = {mp.nstr(m_tov, 10)} [{'PASS' if ok_tov else 'FAIL'}]")

    print("\n" + ("ALL MPMATH CROSS-CHECKS PASSED" if all_ok else "MPMATH CROSS-CHECK FAILED"))
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
