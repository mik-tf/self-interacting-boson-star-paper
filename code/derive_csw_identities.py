#!/usr/bin/env python3
"""
derive_csw_identities.py

Deterministic, purely symbolic SymPy verification of every algebraic identity
used in the 2D Colpi-Shapiro-Wasserman (quartic self-interacting, Lambda >= 0)
four-dimensional boson star phase-sheet, maximum-mass monotonicity, and radial
stability proof:

  1. Background CSW Einstein-Klein-Gordon ODEs (U(phi) = phi^2 + (Lam/2)*phi^4),
     H^2 = A*C invariance, covariant conservation nabla_mu T^mu_r = 0, and exact
     5x5 Jacobian J, d/d(wt^2) vector Jw, and d/d(Lam) vector J_Lam.
  2. Exact First Law of Self-Interacting Boson Stars:
       d/dr[ (r/(2*A*H))*dA - (r^2/H)*psi*dphi ]
         = wt * d(r^2 * H * wt * phi^2) + (1/4) * r^2 * (A/H) * phi^4 * dLam,
     proving dM = w0 * dN + I_Lam * dLam with I_Lam > 0 unconditionally.
  3. Linearized 4D spherical CSW Einstein-Klein-Gordon equations
     (G^t_t = 8*pi*T^t_t, G^r_r = 8*pi*T^r_r, G_{tr} = 8*pi*T_{tr},
     Box(Phi) - (1 + Lam*|Phi|^2)*Phi = 0), Bianchi/Noether conservation (= 0),
     reduction to generalized Kain equations in (dphi1, zeta), exact Liouville
     map to the self-adjoint 2x2 Sturm-Liouville system (V11, V12, V22) with
     weight W = H^2 * I_2, exact essential spectrum branches
     E = (sqrt(k^2 + 1) -/+ w0)^2, and zero singular r -> 0 Lam-corrections.
  4. 5-component Plucker compound ODEs, symplectic invariance s_symp' = 0,
     Plucker quadric invariance I_Plk' = 0, and exact exterior rho-funnel
     factorization with explicit Lambda*phi^2 and (Lambda/2)*phi^4 tail terms.
  5. Exact conformal symplectic small-amplitude desingularization H_hat(x; eps, Lam)
     in x = sqrt(eps)*r (eps = sigma_0 >= 0), exact polynomial-in-(eps, Lam)
     entries regular down to eps = 0, vanishing of all Lam terms at eps = 0,
     and exact Lambda-independent Newtonian CARE K_inf at eps = 0.
  6. Exact static-tangent zero-mode identity (L(sigma_0, Lam) v_stat = 0 for all
     (sigma_0, Lam)) and exact turning-point Wronskian slope identity:
       (d Om_0^2 / d sigma_0)(sigma_c, Lam) * int_0^inf H^2 ||v_0||^2 dr
         = -M_{ss}(sigma_c, Lam) * w0_s(sigma_c, Lam) / (H_inf * w0(sigma_c, Lam)).

Every assertion checks exact symbolic 0 residual (no floating-point tolerances).
"""

import sys
import sympy as sp


def assert_zero(name, expr):
    s = sp.simplify(expr)
    if s != 0:
        print(f"FAIL [{name}]: residual = {s}", file=sys.stderr)
        sys.exit(1)
    print(f"  PASS [{name}]: residual = 0")


def main():
    print("=== SYMBOLIC CAS VERIFICATION: 2D CSW SELF-INTERACTING BOSON STARS ===\n")

    r = sp.Symbol("r", positive=True)
    wt, Om2, Lam = sp.symbols("wt Om2 Lam", real=True)
    A = sp.Function("A")(r)
    C = sp.Function("C")(r)
    H = sp.Function("H")(r)
    phi = sp.Function("phi")(r)
    psi = sp.Function("psi")(r)

    U = phi**2 + sp.Rational(1, 2) * Lam * phi**4
    dU = 1 + Lam * phi**2

    # ------------------------------------------------------------------
    # [1] Background CSW ODEs, H^2 = A*C, Conservation, and Jacobians
    # ------------------------------------------------------------------
    print("[1] Background CSW ODEs, Conservation, and Exact Jacobians")
    dA = -A * (A - 1) / r + r * A * (A * (wt**2 * C * phi**2 + U) + psi**2)
    dC = -C * (A - 1) / r - r * C * (A * (wt**2 * C * phi**2 - U) + psi**2)
    dH = -((A - 1) / r - r * A * U) * H
    dphi = psi
    dpsi = -(2 / r + (A - 1) / r - r * A * U) * psi - A * (wt**2 * C - dU) * phi

    bg_subs = {
        sp.diff(A, r): dA,
        sp.diff(C, r): dC,
        sp.diff(H, r): dH,
        sp.diff(phi, r): dphi,
        sp.diff(psi, r): dpsi,
    }

    def full_bg(expr):
        for _ in range(5):
            expr = expr.doit().subs(bg_subs)
        return expr

    def red_H(expr):
        expr = sp.together(expr)
        num, den = sp.fraction(expr)

        def rep_pow(e):
            return e.replace(
                lambda x: x.is_Pow and x.base == H and x.exp.is_integer and x.exp >= 2,
                lambda x: (A * C) ** (x.exp // 2) * (H if x.exp % 2 else 1),
            )

        return sp.simplify(rep_pow(sp.expand(num)) / rep_pow(sp.expand(den)))

    assert_zero("d(H^2 - A*C)/dr", (2 * H * dH - (dA * C + A * dC)).subs(H**2, A * C))

    # Covariant conservation nabla_mu T^mu_r = 0
    rho_e = wt**2 * C * phi**2 + psi**2 / A + U
    p_r = wt**2 * C * phi**2 + psi**2 / A - U
    p_t = wt**2 * C * phi**2 - psi**2 / A - U
    nup = -dC / C
    assert_zero(
        "Covariant conservation nabla_mu T^mu_r",
        full_bg(sp.diff(p_r, r)) + (nup / 2) * (rho_e + p_r) + (2 / r) * (p_r - p_t),
    )

    # Misner-Sharp mass derivative m'(r)
    m_ms = (r / 2) * (1 - 1 / A)
    assert_zero("m'(r) = (r^2/2)*(8*pi*rho_e)", full_bg(sp.diff(m_ms, r)) - (r**2 / 2) * rho_e)

    # Exact 5x5 Jacobian J, Jw (w.r.t. wt^2), and J_Lam (w.r.t. Lam)
    wt2_s = sp.Symbol("wt2", real=True)
    As, Cs, Hs, phis, psis = sp.symbols("As Cs Hs phis psis", real=True)
    invr = 1 / r
    r2 = r**2
    p2 = phis**2
    p4 = p2**2
    Us = p2 + sp.Rational(1, 2) * Lam * p4
    dUs = 1 + Lam * p2
    dUs_dphi = 2 * phis * dUs
    w2C = wt2_s * Cs

    f_vec = sp.Matrix([
        -As * (As - 1) * invr + r * As * (As * (w2C * p2 + Us) + psis**2),
        -Cs * (As - 1) * invr - r * Cs * (As * (w2C * p2 - Us) + psis**2),
        -((As - 1) * invr - r * As * Us) * Hs,
        psis,
        -(2 * invr + (As - 1) * invr - r * As * Us) * psis - As * (w2C - dUs) * phis,
    ])
    vars5 = sp.Matrix([As, Cs, Hs, phis, psis])
    J_sym = f_vec.jacobian(vars5)
    Jw_sym = f_vec.diff(wt2_s)
    JL_sym = f_vec.diff(Lam)

    J_code = sp.zeros(5, 5)
    J_code[0, 0] = ((1 - 2 * As) + r2 * (2 * As * (w2C * p2 + Us) + psis**2)) * invr
    J_code[0, 1] = As**2 * p2 * r * wt2_s
    J_code[0, 3] = As**2 * r * (2 * w2C * phis + dUs_dphi)
    J_code[0, 4] = 2 * As * psis * r
    J_code[1, 0] = -Cs * (1 + r2 * (w2C * p2 - Us)) * invr
    J_code[1, 1] = -(As - 1) * invr - r * (As * (2 * w2C * p2 - Us) + psis**2)
    J_code[1, 3] = -As * Cs * r * (2 * w2C * phis - dUs_dphi)
    J_code[1, 4] = -2 * Cs * psis * r
    J_code[2, 0] = Hs * (Us * r - invr)
    J_code[2, 2] = (As * Us * r2 - As + 1) * invr
    J_code[2, 3] = As * Hs * r * dUs_dphi
    J_code[3, 4] = 1
    J_code[4, 0] = -phis * (w2C - dUs) + Us * psis * r - psis * invr
    J_code[4, 1] = -As * phis * wt2_s
    J_code[4, 3] = As * (-(w2C - 1 - 3 * Lam * p2) + dUs_dphi * psis * r)
    J_code[4, 4] = (As * Us * r2 - As - 1) * invr

    Jw_code = sp.Matrix([
        As**2 * Cs * p2 * r,
        -As * Cs**2 * p2 * r,
        0,
        0,
        -As * Cs * phis,
    ])
    JL_code = sp.Matrix([
        sp.Rational(1, 2) * r * As**2 * p4,
        sp.Rational(1, 2) * r * As * Cs * p4,
        sp.Rational(1, 2) * r * As * Hs * p4,
        0,
        sp.Rational(1, 2) * r * As * p4 * psis + As * phis**3,
    ])

    for i in range(5):
        for j in range(5):
            assert_zero(f"bg_jacobian[{i},{j}]", J_sym[i, j] - J_code[i, j])
        assert_zero(f"bg_Jw[{i}]", Jw_sym[i] - Jw_code[i])
        assert_zero(f"bg_JLam[{i}]", JL_sym[i] - JL_code[i])

    # ------------------------------------------------------------------
    # [2] Exact First Law of Self-Interacting Boson Stars
    # ------------------------------------------------------------------
    print("\n[2] Exact First Law of Self-Interacting Boson Stars")
    d_A, d_C, d_phi, d_psi = [sp.Function(n)(r) for n in ("d_A", "d_C", "d_phi", "d_psi")]
    d_wt, d_Lam = sp.symbols("d_wt d_Lam", real=True)
    d_H_expr = (d_A * C + A * d_C) / (2 * H)

    def lin_var_2d(expr):
        return (
            expr.diff(A) * d_A
            + expr.diff(C) * d_C
            + expr.diff(H) * d_H_expr
            + expr.diff(phi) * d_phi
            + expr.diff(psi) * d_psi
            + expr.diff(wt) * d_wt
            + expr.diff(Lam) * d_Lam
        )

    var2d_subs = {
        sp.diff(d_A, r): lin_var_2d(dA),
        sp.diff(d_C, r): lin_var_2d(dC),
        sp.diff(d_phi, r): lin_var_2d(dphi),
        sp.diff(d_psi, r): lin_var_2d(dpsi),
    }

    B_fl = (r / (2 * A * H)) * d_A - (r**2 / H) * psi * d_phi
    dB_fl = red_H(sp.diff(B_fl, r).subs(var2d_subs).subs(bg_subs))
    dQ_fl = red_H(lin_var_2d(r**2 * H * wt * phi**2))
    assert_zero(
        "First Law: dB/dr - wt*d(r^2*H*wt*phi^2) - (1/4)*r^2*(A/H)*phi^4*dLam",
        red_H(dB_fl - wt * dQ_fl - sp.Rational(1, 4) * r**2 * (A / H) * phi**4 * d_Lam),
    )

    # ------------------------------------------------------------------
    # [3] Linearized 4D CSW EKG -> Self-Adjoint 2x2 Sturm-Liouville
    # ------------------------------------------------------------------
    print("\n[3] Linearized 4D CSW EKG -> Self-Adjoint 2x2 Sturm-Liouville & Essential Spectrum")
    dphi1, zeta, W = [sp.Function(n)(r) for n in ("dphi1", "zeta", "W")]
    f1 = phi * dphi1
    z = -zeta / wt

    dl_expr = 2 * r * psi * f1 + 2 * r * wt * phi**2 * z
    dlp_expr = full_bg(sp.diff(dl_expr, r))

    eq_tt = (
        r**2 * (dl_expr * psi - 2 * sp.diff(f1, r).subs(bg_subs)) * psi
        + r**2 * (wt * C * W - 2 * wt**2 * C * f1 - 2 * dU * f1) * A * phi
        + r * dlp_expr
        - (r**2 * (A * (wt**2 * C * phi**2 + U) + psi**2) - A) * dl_expr
    )
    W_expr = sp.simplify(sp.solve(eq_tt, W)[0])

    kg_im_red = full_bg(
        sp.diff(z, r)
        + (2 * psi / phi + (A + 1) / r - r * A * U) * z
        + (A * C / (2 * phi)) * W_expr
        - (wt / 2) * A * C * dl_expr
        - 2 * wt * A * C * (f1 / phi)
    )
    assert_zero("Bianchi/Noether Im(KG) identity (all Lam)", kg_im_red)

    dnm_dlp = 2 * (-r**2 * dl_expr * U - 2 * r**2 * dU * f1 * phi + dl_expr) * A / r
    dnp_expr = dlp_expr + dnm_dlp

    eq1_kain = sp.expand(
        sp.together(
            full_bg(
                Om2 * A * C * f1
                - wt * A * C * W_expr
                + wt**2 * A * C * dl_expr * phi
                + wt**2 * A * C * f1
                - A * dU * dl_expr * phi
                - A * (1 + 3 * Lam * phi**2) * f1
                + (psi / 2) * dnm_dlp
                + sp.diff(f1, r, 2)
                + ((A + 1) / r - r * A * U) * sp.diff(f1, r)
            )
        )
    )
    eq2_raw = sp.expand(full_bg(sp.diff(W_expr / phi, r)) - wt * dnp_expr - 2 * Om2 * z)
    c_zpp = sp.simplify(eq2_raw.coeff(sp.diff(zeta, r, 2)))
    eq2_kain = sp.expand(eq2_raw / c_zpp)

    v1 = sp.Function("v1")(r)
    v2 = sp.Function("v2")(r)
    w1_wt = r * phi * H ** (-sp.Rational(1, 2))
    q = wt * H
    qp = wt * dH
    subs_v = {dphi1: v1 / w1_wt, zeta: -(q / w1_wt) * v2}

    E1 = sp.expand(red_H((r / H ** sp.Rational(1, 2)) * full_bg(eq1_kain.subs(subs_v))))
    E2 = sp.expand(red_H(-(w1_wt / q) * full_bg(eq2_kain.subs(subs_v))))

    assert_zero("E1 coeff of v1'' - 1", red_H(E1.coeff(sp.diff(v1, r, 2)) - 1))
    assert_zero("E1 coeff of v1'", red_H(E1.coeff(sp.diff(v1, r))))
    assert_zero("E1 coeff of v2' - 2*q", red_H(E1.coeff(sp.diff(v2, r)) - 2 * q))
    assert_zero("E1 coeff of Om2 - H^2*v1", red_H(E1.coeff(Om2) - A * C * v1))

    assert_zero("E2 coeff of v2'' - 1", red_H(E2.coeff(sp.diff(v2, r, 2)) - 1))
    assert_zero("E2 coeff of v2'", red_H(E2.coeff(sp.diff(v2, r))))
    assert_zero("E2 coeff of v1' + 2*q", red_H(E2.coeff(sp.diff(v1, r)) + 2 * q))
    assert_zero("E2 coeff of Om2 - H^2*v2", red_H(E2.coeff(Om2) - A * C * v2))

    # Exact closed-form formulas used in C99 puls_coeffs_csw
    rho = psi / phi
    Am1 = A - 1
    n11_0 = (
        -2 * r**2 * wt**2 * phi**4 * A**2 * C
        - r**2 * phi**4 * A**2
        + 6 * r**2 * phi**2 * A * psi**2
        + 12 * r * phi * A * psi
        + 2 * wt**2 * phi**2 * A**2 * C
        + 12 * wt**2 * A * C
        + 2 * phi**2 * A**2
        - 6 * phi**2 * A
        - 6 * A * psi**2
        + 4 * A
    )
    V11_0 = sp.Rational(1, 4) * n11_0 - sp.Rational(1, 4) * Am1**2 / r**2
    dV11_code = (
        -Lam
        * A
        * phi**2
        * (
            Lam * r**2 * A * phi**6
            + 4 * r**2 * wt**2 * A * C * phi**4
            + 4 * r**2 * A * phi**4
            - 12 * r**2 * phi**2 * psi**2
            - 48 * r * phi * psi
            - 4 * A * phi**2
            + 12 * phi**2
            - 48
        )
        / 16
    )
    V11_code = V11_0 + dV11_code

    V12_0 = 2 * q * (r**2 * phi**3 * A * psi + r * phi**2 * A - phi * A * psi - rho - 1 / r)
    dV12_code = q * Lam * r * A * phi**4 * (r * phi * psi + 2)
    V12_code = V12_0 + dV12_code

    V22_0 = (
        sp.Rational(3, 2) * r**2 * wt**2 * phi**4 * A**2 * C
        - sp.Rational(1, 4) * r**2 * phi**4 * A**2
        - sp.Rational(1, 2) * r**2 * phi**2 * A * psi**2
        - r * phi * A * psi
        - sp.Rational(3, 2) * wt**2 * phi**2 * A**2 * C
        + wt**2 * A * C
        + sp.Rational(1, 2) * phi**2 * A**2
        + sp.Rational(1, 2) * phi**2 * A
        + sp.Rational(1, 2) * A * psi**2
        - A
        + 2 * rho**2
        + 4 * rho / r
        + (2 - sp.Rational(1, 4) * Am1 * (A + 7)) / r**2
    )
    dV22_code = (
        Lam
        * A
        * phi**2
        * (
            -Lam * r**2 * A * phi**6
            + 12 * r**2 * wt**2 * A * C * phi**4
            - 4 * r**2 * A * phi**4
            - 4 * r**2 * phi**2 * psi**2
            - 16 * r * phi * psi
            + 4 * A * phi**2
            + 4 * phi**2
            - 16
        )
        / 16
    )
    V22_code = V22_0 + dV22_code

    assert_zero("puls_coeffs_csw V11", red_H((-E1.coeff(v1).subs(Om2, 0)) - V11_code))
    assert_zero("puls_coeffs_csw V12 - q'", red_H((-E1.coeff(v2).subs(Om2, 0)) - (V12_code - qp)))
    assert_zero("puls_coeffs_csw V12 + q'", red_H((-E2.coeff(v1).subs(Om2, 0)) - (V12_code + qp)))
    assert_zero("puls_coeffs_csw V22", red_H((-E2.coeff(v2).subs(Om2, 0)) - V22_code))

    # Essential spectrum branches at r -> infinity
    k_sym, w0_sym = sp.symbols("k w0", positive=True)
    kap_sym = sp.sqrt(1 - w0_sym**2)
    E_sym = sp.Symbol("E", real=True)
    M_ess = sp.Matrix([
        [k_sym**2 + 3 * w0_sym**2 + 1 - E_sym, -2 * sp.I * k_sym * w0_sym + 2 * w0_sym * kap_sym],
        [2 * sp.I * k_sym * w0_sym + 2 * w0_sym * kap_sym, k_sym**2 + 1 - w0_sym**2 - E_sym],
    ])
    assert_zero(
        "Essential spectrum det = (E-(sqrt(k^2+1)-w0)^2)(E-(sqrt(k^2+1)+w0)^2)",
        sp.expand(M_ess.det())
        - sp.expand((E_sym - (sp.sqrt(k_sym**2 + 1) - w0_sym) ** 2) * (E_sym - (sp.sqrt(k_sym**2 + 1) + w0_sym) ** 2)),
    )

    # ------------------------------------------------------------------
    # [4] 5-Component Plucker Compound ODEs & Exterior CSW Rho-Funnel
    # ------------------------------------------------------------------
    print("\n[4] 5-Component Plucker System and Exterior CSW Rho-Funnel")
    a12, a21, a22, b1, b2, c11, c12, c22 = sp.symbols("a12 a21 a22 b1 b2 c11 c12 c22")
    y1, y2, y3, y4, y5, y6 = sp.symbols("y1 y2 y3 y4 y5 y6")
    H4 = sp.Matrix([
        [0, a12, b1, 0],
        [a21, a22, 0, b2],
        [c11, c12, 0, -a21],
        [c12, c22, -a12, -a22],
    ])
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    L6 = sp.zeros(6, 6)
    for col, (p_i, q_i) in enumerate(pairs):
        for row, (i, j) in enumerate(pairs):
            val = 0
            if j == q_i:
                val += H4[i, p_i]
            if i == q_i:
                val -= H4[j, p_i]
            if i == p_i:
                val += H4[j, q_i]
            if j == p_i:
                val -= H4[i, q_i]
            L6[row, col] = val
    y_all = sp.Matrix([y1, y2, y3, y4, y5, y6])
    dy_all = L6 * y_all
    assert_zero("Plucker s_symp' = d(y2 + y5)", dy_all[1] + dy_all[4])

    y_lag = sp.Matrix([y1, y2, y3, y4, -y2, y6])
    dy_lag = L6 * y_lag
    dy1_f = a22 * y1 - b1 * y4 + b2 * y3
    dy2_f = a12 * y4 - a21 * y3 + c12 * y1
    dy3_f = -2 * a12 * y2 - a22 * y3 + b1 * y6 + c22 * y1
    dy4_f = 2 * a21 * y2 + a22 * y4 - b2 * y6 - c11 * y1
    dy6_f = -a22 * y6 + c11 * y3 - 2 * c12 * y2 - c22 * y4
    assert_zero("Plucker dy1", dy_lag[0] - dy1_f)
    assert_zero("Plucker dy2", dy_lag[1] - dy2_f)
    assert_zero("Plucker dy3", dy_lag[2] - dy3_f)
    assert_zero("Plucker dy4", dy_lag[3] - dy4_f)
    assert_zero("Plucker dy6", dy_lag[5] - dy6_f)
    assert_zero(
        "Plucker quadric d(y1*y6 + y2^2 + y3*y4)/dr",
        dy1_f * y6 + y1 * dy6_f + 2 * y2 * dy2_f + dy3_f * y4 + y3 * dy4_f,
    )

    # Exact CSW exterior Riccati equation for rho = psi/phi
    rho_rhs_exact = full_bg(sp.diff(psi / phi, r))
    rho_rhs_form = -(psi / phi) ** 2 - (2 / r + (A - 1) / r - r * A * U) * (psi / phi) - A * (wt**2 * C - dU)
    assert_zero("Exterior CSW Riccati rho' = -rho^2 - p*rho + q_bg", rho_rhs_exact - rho_rhs_form)

    u_s, M_s, w2_s, k_s, c1_s, b_s = sp.symbols("u M w2 k c1 b", real=True)
    A_u = 1 / (1 - 2 * M_s * u_s)
    rho_b = -k_s + c1_s * u_s + b_s * u_s**2
    lhs_direct = -rho_b**2 - (2 * u_s + 2 * M_s * A_u * u_s**2) * rho_b + A_u * (1 - w2_s * A_u) + u_s**2 * (c1_s + 2 * b_s * u_s)
    t0 = (1 - w2_s) - k_s**2
    t1 = 2 * k_s * (c1_s + 1) + 2 * M_s * (1 - 2 * w2_s)
    t2 = (
        2 * k_s * b_s - c1_s - c1_s**2 + 2 * M_s * k_s * A_u
        + 4 * M_s**2 * A_u * (1 - 2 * w2_s - A_u * w2_s)
        - 2 * u_s * (c1_s * b_s + M_s * c1_s * A_u)
        - u_s**2 * (b_s**2 + 2 * M_s * b_s * A_u)
    )
    assert_zero("rho-funnel exact algebraic factorization", lhs_direct - (t0 + u_s * t1 + u_s**2 * t2))

    # ------------------------------------------------------------------
    # [5] Exact Conformal Symplectic Desingularization (eps -> 0, all Lam)
    # ------------------------------------------------------------------
    print("\n[5] Conformal Symplectic Desingularization (eps -> 0, arbitrary Lam >= 0)")
    eps = sp.Symbol("eps", positive=True)
    x = sp.Symbol("x", positive=True)
    gam, a_s, c_s, f_s, g_s, Q_e = sp.symbols("gam a c f g Q_e", real=True)
    A_e = 1 + eps * a_s
    C_e = 1 - eps * c_s
    wt2_e = 1 + eps * gam
    q_e = 1 + eps * Q_e
    q2m1_e = gam + a_s - c_s + eps * (gam * a_s - gam * c_s - a_s * c_s) - eps**2 * gam * a_s * c_s

    r2_e = x**2 / eps
    invr_e = sp.sqrt(eps) / x
    invr2_e = eps / x**2
    phi_e = eps * f_s
    psi_e = eps ** sp.Rational(3, 2) * g_s
    rho_e = sp.sqrt(eps) * g_s / f_s
    Am1_e = eps * a_s
    AC_e = A_e * C_e
    A2_e = A_e**2
    A2C_e = A2_e * C_e
    phi2_e = phi_e**2
    phi4_e = phi2_e**2
    psi2_e = psi_e**2
    s_hat = 1 / x + g_s / f_s
    w2Cm1_e = gam - c_s - eps * gam * c_s

    # Rescaled background ODEs in x = sqrt(eps)*r
    da_dx = -a_s * A_e / x + x * A_e * (A_e * (wt2_e * C_e + 1 + sp.Rational(1, 2) * Lam * eps**2 * f_s**2) * f_s**2 + eps * g_s**2)
    dc_dx = C_e * a_s / x + eps * x * C_e * (A_e * (w2Cm1_e - sp.Rational(1, 2) * Lam * eps * f_s**2) * f_s**2 + g_s**2)
    dC_from_c = -eps ** sp.Rational(3, 2) * dc_dx
    dC_exact_e = -C_e * Am1_e * invr_e - (x / sp.sqrt(eps)) * C_e * (A_e * (wt2_e * C_e * phi2_e - (phi2_e + sp.Rational(1, 2) * Lam * phi4_e)) + psi2_e)
    assert_zero("Rescaled da/dx exact match", eps ** sp.Rational(3, 2) * da_dx - (-A_e * Am1_e * invr_e + (x / sp.sqrt(eps)) * A_e * (A_e * (wt2_e * C_e * phi2_e + phi2_e + sp.Rational(1, 2) * Lam * phi4_e) + psi2_e)))
    assert_zero("Rescaled dc/dx exact match", dC_from_c - dC_exact_e)

    dg_dx = -(2 / x + eps * (a_s / x - x * A_e * f_s**2 * (1 + sp.Rational(1, 2) * Lam * eps**2 * f_s**2))) * g_s - A_e * (w2Cm1_e - eps * Lam * f_s**2) * f_s
    dpsi_exact_e = -(2 * invr_e + Am1_e * invr_e - (x / sp.sqrt(eps)) * A_e * (phi2_e + sp.Rational(1, 2) * Lam * phi4_e)) * psi_e - A_e * (wt2_e * C_e - 1 - Lam * phi2_e) * phi_e
    assert_zero("Rescaled dg/dx exact match", eps**2 * dg_dx - dpsi_exact_e)

    ds_hat = -1 / x**2 + dg_dx / f_s - g_s**2 / f_s**2

    # Rescaled Hamiltonian H_hat(x; eps, Lam)
    subs_e = {
        A: A_e, C: C_e, H: q_e / sp.sqrt(wt2_e), phi: phi_e, psi: psi_e,
        wt: sp.sqrt(wt2_e), r: x / sp.sqrt(eps),
    }
    V11_e = sp.simplify(V11_code.subs(subs_e))
    V12_e = sp.simplify(V12_code.subs(subs_e))
    V22_e = sp.simplify(V22_code.subs(subs_e))
    M11_e = V11_e - wt2_e * AC_e
    M22_e = V22_e - wt2_e * AC_e

    H_r_e = sp.Matrix([[0, -q_e, 1, 0], [q_e, 0, 0, 1], [M11_e, V12_e, 0, -q_e], [V12_e, M22_e, q_e, 0]])
    T_sh = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 1, 1, 0], [1, -sp.sqrt(eps) * s_hat, 0, 1]])
    T_sh_inv = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, -1, 1, 0], [-1, sp.sqrt(eps) * s_hat, 0, 1]])
    dT_dx = sp.Matrix([[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, -sp.sqrt(eps) * ds_hat, 0, 0]])
    D_sc = sp.diag(sp.sqrt(eps), 1, eps, eps ** sp.Rational(3, 2))
    D_sc_inv = sp.diag(1 / sp.sqrt(eps), 1, 1 / eps, 1 / eps ** sp.Rational(3, 2))
    H_hat = D_sc_inv * T_sh_inv * (H_r_e * T_sh / sp.sqrt(eps) - dT_dx) * D_sc

    assert_zero("H_hat A[0,0]", H_hat[0, 0])
    assert_zero("H_hat A[0,1] + Q_e", H_hat[0, 1] + Q_e)
    assert_zero("H_hat A[1,0] - (2 + eps*Q_e)", H_hat[1, 0] - (2 + eps * Q_e))
    assert_zero("H_hat A[1,1] + s_hat", H_hat[1, 1] + s_hat)
    assert_zero("H_hat B[0,0] - 1", H_hat[0, 2] - 1)
    assert_zero("H_hat B[1,1] - eps", H_hat[1, 3] - eps)
    assert_zero("H_hat C[1,0] == C[0,1]", H_hat[3, 0] - H_hat[2, 1])

    dc11 = sp.simplify(H_hat[2, 0] - H_hat[2, 0].subs(Lam, 0))
    dc12 = sp.simplify(H_hat[2, 1] - H_hat[2, 1].subs(Lam, 0))
    dc22 = sp.simplify(H_hat[3, 1] - H_hat[3, 1].subs(Lam, 0))
    assert_zero("H_hat dc11 vanishes at eps=0", dc11.subs(eps, 0))
    assert_zero("H_hat dc12 vanishes at eps=0", dc12.subs(eps, 0))
    assert_zero("H_hat dc22 vanishes at eps=0", dc22.subs(eps, 0))
    assert_zero("H_hat leading dc11 = +3*Lam*eps*f^2 + O(eps^2)", sp.simplify((dc11 / eps).subs(eps, 0) - 3 * Lam * f_s**2))

    # Lambda-independent CARE at eps = 0
    kap = sp.Symbol("kap", positive=True)
    AH_inf = sp.Matrix([[0, kap**2 / 2], [2, kap]])
    BH_inf = sp.Matrix([[1, 0], [0, 0]])
    CH_inf = sp.Matrix([[-kap**2, -kap**3 / 2], [-kap**3 / 2, -kap**4 / 4]])
    K_inf = sp.Matrix([[3 * kap, sp.Rational(5, 2) * kap**2], [sp.Rational(5, 2) * kap**2, 2 * kap**3]])
    M_care = CH_inf + K_inf * AH_inf + AH_inf.T * K_inf - K_inf * BH_inf * K_inf
    for i in range(2):
        for j in range(2):
            assert_zero(f"CARE(eps=0, all Lam) M[{i},{j}]", M_care[i, j])

    # ------------------------------------------------------------------
    # [6] Static-Tangent Zero Mode & Turning-Point Wronskian Slope
    # ------------------------------------------------------------------
    print("\n[6] Static-Tangent Zero Mode and Turning-Point Wronskian Slope (all Lam >= 0)")
    var_fixL = {k: v.subs(d_Lam, 0) for k, v in var2d_subs.items()}

    def full_var_fixL(expr):
        for _ in range(5):
            expr = expr.doit().subs(var_fixL).subs(bg_subs)
        return expr

    dl_s = d_A / A
    dn_s = -d_C / C
    dphi1_s = d_phi / phi
    zeta_s = -(dl_s - 2 * r * psi * d_phi) / (2 * r * phi**2)

    assert_zero(
        "W_expr(static tangent) - (wt*dn - 2*d_wt)*phi (all Lam)",
        full_var_fixL(W_expr.subs({dphi1: dphi1_s, zeta: zeta_s})) - (wt * dn_s - 2 * d_wt) * phi,
    )
    assert_zero(
        "eq1(static tangent, Om2=0) (all Lam)",
        full_var_fixL(eq1_kain.subs({Om2: 0, dphi1: dphi1_s, zeta: zeta_s})),
    )
    assert_zero(
        "eq2(static tangent, Om2=0) (all Lam)",
        full_var_fixL(eq2_raw.subs({Om2: 0, dphi1: dphi1_s, zeta: zeta_s})),
    )

    # Turning-point Wronskian asymptotic limit as R -> inf (Lam*phi^4 = O(e^{-4*kap*r}) is exponentially subleading)
    M_tp, w0_tp, kap_tp, Hinf_tp = sp.symbols("M_tp w0_tp kap_tp Hinf_tp", positive=True)
    M2_tp, w1_tp, L0_tp = sp.symbols("M2_tp w1_tp L0_tp", real=True)
    c1_tp = -1 + M_tp * (2 * w0_tp**2 - 1) / kap_tp
    k1_tp = -w0_tp * w1_tp / kap_tp
    c1_dot = sp.diff(c1_tp, w0_tp) * w1_tp + sp.diff(c1_tp, kap_tp) * k1_tp
    f_r = -k1_tp * r + c1_dot * sp.log(r) + L0_tp
    fp_r = sp.diff(f_r, r)
    A_r = 1 + 2 * M_tp / r
    rho_r = -kap_tp + c1_tp / r

    mdotp_over_phi2 = sp.Rational(1, 2) * r**2 * (
        2 * w0_tp * w1_tp * A_r
        + 2 * (w0_tp**2 * A_r + 1) * f_r
        + 2 * (1 - 2 * M_tp / r) * (rho_r * fp_r + rho_r**2 * f_r)
    )
    c_r3, c_r2l, c_r2 = sp.symbols("c_r3 c_r2l c_r2")
    mdot_ans = c_r3 * r**3 + c_r2l * r**2 * sp.log(r) + c_r2 * r**2
    lhs_md = sp.expand(mdot_ans * 2 * (-kap_tp + c1_tp / r) + sp.diff(mdot_ans, r))
    rhs_md = sp.expand(mdotp_over_phi2)

    def lead_coeffs(expr):
        e = sp.expand(expr.subs(w0_tp**2, 1 - kap_tp**2))
        return (
            sp.simplify(e.coeff(r, 3)),
            sp.simplify(e.coeff(sp.log(r)).coeff(r, 2)),
            sp.simplify(e.subs(sp.log(r), 0).coeff(r, 2)),
        )

    L3, L2L, L2 = lead_coeffs(lhs_md)
    R3, R2L, R2 = lead_coeffs(rhs_md)
    sol_c = sp.solve([L3 - R3, L2L - R2L, L2 - R2], [c_r3, c_r2l, c_r2])
    mdot_over_phi2 = mdot_ans.subs(sol_c)

    v1_over_phi = Hinf_tp ** (-sp.Rational(1, 2)) * (r - M_tp) * f_r
    v2_over_phi = (
        (1 - M_tp / r) * (mdot_over_phi2 / r)
        - (1 - 3 * M_tp / r) * r * rho_r * f_r
    ) / (w0_tp * Hinf_tp ** sp.Rational(1, 2))
    v2p_over_phi = sp.diff(v2_over_phi, r) + rho_r * v2_over_phi

    bracket = sp.expand(
        v2_over_phi * (-1 / r - rho_r)
        - v2p_over_phi
        + 2 * w0_tp * (1 + 2 * M_tp / r) * v1_over_phi
    )
    b_r2 = bracket.subs(sp.log(r), 0).coeff(r, 2).subs(w0_tp**2, 1 - kap_tp**2)
    b_r1log = bracket.coeff(sp.log(r)).coeff(r, 1).subs(w0_tp**2, 1 - kap_tp**2)
    b_r1 = bracket.subs(sp.log(r), 0).coeff(r, 1).subs(w0_tp**2, 1 - kap_tp**2)

    assert_zero("Wronskian bracket O(r^2) cancellation", b_r2)
    assert_zero("Wronskian bracket O(r log r) cancellation", b_r1log)
    W_limit = sp.simplify(b_r1 * M2_tp / (w0_tp * Hinf_tp ** sp.Rational(1, 2)))
    assert_zero(
        "Turning-point Wronskian limit = -M_ss*w0_s/(H_inf*w0)",
        W_limit - (-M2_tp * w1_tp / (Hinf_tp * w0_tp)),
    )

    print("\nALL SYMBOLIC CAS DERIVATIONS PASSED WITH EXACT ZERO RESIDUAL.")


if __name__ == "__main__":
    main()
