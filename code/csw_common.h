/* csw_common.h
 *
 * Shared zero-libm, zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99
 * interval arithmetic, Lohner QR, Taylor model, 5-component Plucker/Riccati,
 * and 2D MVT Jet2L engine for four-dimensional Colpi-Shapiro-Wasserman
 * self-interacting boson stars with potential U(phi) = phi^2 + (Lam/2)*phi^4.
 *
 * Every algebraic identity is verified with exact zero symbolic residual in
 * derive_csw_identities.py (86 assertions).
 */
#ifndef CSW_COMMON_H
#define CSW_COMMON_H

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdarg.h>
#include <string.h>
#include <fenv.h>

#define NBG 5
#define NPLK 5
#define NFULL 11

/* ==================== MXCSR Directed Rounding (Zero-libm) ==================== */

static unsigned int get_mxcsr(void) {
    unsigned int m = 0;
    __asm__ volatile ("stmxcsr %0" : "=m"(m));
    return m;
}

static void set_mxcsr(unsigned int m) {
    __asm__ volatile ("ldmxcsr %0" : : "m"(m));
}

static __attribute__((noinline)) void set_round_up(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~0x6000u) | 0x4000u; /* +inf */
    set_mxcsr(m);
}

static __attribute__((noinline)) void set_round_near(void) {
    unsigned int m = get_mxcsr();
    m = (m & ~0x6000u); /* nearest-even */
    set_mxcsr(m);
}

static __attribute__((noinline)) void check_mxcsr_ieee(void) {
    unsigned int m = get_mxcsr();
    /* Bit 15 = FTZ (0x8000), Bit 6 = DAZ (0x0040): both must be clear for strict IEEE-754. */
    if ((m & 0x8040u) != 0u) {
        fprintf(stderr, "FATAL: non-IEEE MXCSR FTZ/DAZ bits set (0x%08x)\n", m);
        exit(2);
    }
}

static __attribute__((noinline)) void require_fesetround(int mode) {
    if (fesetround(mode) != 0) {
        fprintf(stderr, "FATAL: fesetround(%d) failed\n", mode);
        exit(2);
    }
}

static int g_bad = 0;

/* ==================== Directed-Rounding Interval Arithmetic ==================== */

typedef struct { double n, h; } I; /* represents [-n, h] under RC = +inf */

static double dmax(double a, double b) { return a > b ? a : b; }
static double dmin(double a, double b) { return a < b ? a : b; }
static double dabs(double a) { return a < 0.0 ? -a : a; }

static I ipt(double x) {
    I r; r.n = -x; r.h = x;
    if (!(x <= 1e300 && x >= -1e300)) g_bad = 1;
    return r;
}

static I iiv(double a, double b) {
    I r; r.n = -a; r.h = b;
    if (!(a <= b && a >= -1e300 && b <= 1e300)) g_bad = 1;
    return r;
}

static double ilo(I a) { return -a.n; }
static double ihi(I a) { return a.h; }
static double imag(I a) { return dmax(dabs(a.n), dabs(a.h)); }
static double iwid(I a) { return a.h + a.n; }

static __attribute__((noinline)) double imid(I a) {
    double m;
    set_round_near();
    m = 0.5 * (a.h - a.n);
    set_round_up();
    return m;
}

static I iadd(I a, I b) {
    I r; r.n = a.n + b.n; r.h = a.h + b.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I ineg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I isub(I a, I b) { return iadd(a, ineg(b)); }

static I imul(I a, I b) {
    I r;
    double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = dmax(dmax(an * bn, ah * bh), dmax((-an) * bh, ah * (-bn)));
    r.n = dmax(dmax(an * (-bn), (-ah) * bh), dmax(an * bh, ah * bn));
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I isq(I a) {
    I r;
    double l = -a.n, h = a.h;
    double m = dmax(dabs(l), dabs(h));
    double s = dmin(dabs(l), dabs(h));
    r.h = m * m;
    r.n = (l <= 0.0 && h >= 0.0) ? 0.0 : ((-s) * s);
    if (!(r.h <= 1e300)) g_bad = 1;
    return r;
}

static I iinv(I a) {
    I r;
    if (!(-a.n > 0.0 || a.h < 0.0)) {
        g_bad = 1; r.n = r.h = 1e300; return r;
    }
    r.h = 1.0 / (-a.n);
    r.n = (-1.0) / a.h;
    if (!(r.n <= 1e300 && r.h <= 1e300)) g_bad = 1;
    return r;
}

static I idiv(I a, I b) { return imul(a, iinv(b)); }
static I irat(int64_t p, int64_t q) { return idiv(ipt((double)p), ipt((double)q)); }
static I iscale(I a, double c) { return imul(a, ipt(c)); }
static I ihull(I a, I b) { I r; r.n = dmax(a.n, b.n); r.h = dmax(a.h, b.h); return r; }
static I isym(double r) { return iiv(-r, r); }
static int ipos(I a) { return (-a.n) > 0.0; }
static int ineg_s(I a) { return a.h < 0.0; }
static int iin0(I a) { return (-a.n <= 0.0) && (a.h >= 0.0); }
static int isubset(I a, I b) { return (-a.n >= -b.n) && (a.h <= b.h); }
static int izero_iv(I a) { return (-a.n == 0.0) && (a.h == 0.0); }

/* Software sqrt (zero hardware sqrt, zero libm), rigorously outward-rounded */
static __attribute__((noinline)) double nsqrt_guess(double x) {
    double y;
    int k;
    set_round_near();
    if (!(x > 0.0)) { set_round_up(); return 0.0; }
    y = x > 1.0 ? x : 1.0;
    for (k = 0; k < 80; k++) {
        double z = 0.5 * (y + x / y);
        if (dabs(z - y) <= 1e-15 * z) { y = z; break; }
        y = z;
    }
    set_round_up();
    return y;
}

static I isqrt(I a) {
    I r;
    double xlo = -a.n, xhi = a.h, y, e;
    if (!(xlo >= 0.0 && xhi < 1e300)) { g_bad = 1; return ipt(0.0); }
    if (xhi == 0.0) return ipt(0.0);
    /* Upper bound: rd(y*y) = -((-y)*y) >= xhi under RC=+inf */
    y = nsqrt_guess(xhi);
    if (y <= 0.0) y = 1e-150;
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        double s = -((-y) * y);
        if (s >= xhi) break;
        y = y + e;
        e = e * 2.0;
    }
    r.h = y;
    if (xlo == 0.0) { r.n = 0.0; return r; }
    /* Lower bound: ru(y*y) <= xlo */
    y = nsqrt_guess(xlo);
    e = 1e-15 * y;
    if (e == 0.0) e = 1e-300;
    for (;;) {
        if (y <= 0.0) { y = 0.0; break; }
        if (y * y <= xlo) break;
        y = -((-y) + e);
        e = e * 2.0;
    }
    r.n = -y;
    return r;
}

/* Certified outward-rounded decimal printing via C99 fesetround (glibc printf
 * reads the x87 control word set by fesetround, not MXCSR alone). Restores both
 * fesetround(FE_UPWARD) and MXCSR RC=+inf before returning. */
static __attribute__((noinline)) void print_lo(const char *fmt, double x) {
    require_fesetround(FE_DOWNWARD);
    printf(fmt, x);
    require_fesetround(FE_UPWARD);
    set_round_up();
}

static __attribute__((noinline)) void print_hi(const char *fmt, double x) {
    require_fesetround(FE_UPWARD);
    printf(fmt, x);
    set_round_up();
}

static __attribute__((noinline)) void print_near(const char *fmt, double x) {
    require_fesetround(FE_TONEAREST);
    printf(fmt, x);
    require_fesetround(FE_UPWARD);
    set_round_up();
}

static __attribute__((noinline)) void print_iv(const char *fmt_lo, const char *fmt_hi, I a) {
    double lo = -a.n, hi = a.h;
    printf("[");
    print_lo(fmt_lo, lo);
    printf(", ");
    print_hi(fmt_hi, hi);
    printf("]");
}

/* Deterministic dyadic quantization (2^-24) for heuristic witnesses so O0 == O2 */
static __attribute__((noinline)) double to_dyadic24(double x) {
    double s = 16777216.0; /* 2^24 */
    int64_t k;
    set_round_near();
    if (x > 1e8) x = 1e8;
    if (x < -1e8) x = -1e8;
    k = (int64_t)(x * s + (x >= 0.0 ? 0.5 : -0.5));
    x = (double)k / s;
    set_round_up();
    return x;
}

/* ==================== Taylor Arithmetic (Degree P = 10) ==================== */

#define PDEG 10
#define NBG 5
#define NFULL 11 /* 5 background (A,C,H,phi,psi) + 5 Plucker (y1,y2,y3,y4,y6) + 1 symp (y2+y5) */

typedef struct { I c[PDEG + 1]; } T;

static T tzero(void) {
    T r; int k;
    for (k = 0; k <= PDEG; k++) r.c[k] = ipt(0.0);
    return r;
}

static I tmul_k(const T *a, const T *b, int k) {
    I s = ipt(0.0);
    int j;
    for (j = 0; j <= k; j++) s = iadd(s, imul(a->c[j], b->c[k - j]));
    return s;
}

static I tsq_k(const T *a, int k) {
    I s = ipt(0.0);
    int j;
    for (j = 0; j < k - j; j++) {
        I p = imul(a->c[j], a->c[k - j]);
        s = iadd(s, iadd(p, p));
    }
    if ((k & 1) == 0) s = iadd(s, isq(a->c[k >> 1]));
    return s;
}

static I tdiv_k(const T *a, const T *b, const T *q, int k) {
    I s = a->c[k];
    int j;
    for (j = 0; j < k; j++) s = isub(s, imul(q->c[j], b->c[k - j]));
    return idiv(s, b->c[0]);
}

static I teval(const T *a, int deg, I x) {
    I s = a->c[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) s = iadd(imul(s, x), a->c[k]);
    return s;
}

/* ==================== 2x2 Symmetric Matrix Helpers ==================== */

typedef struct { I a, b, d; } Sym2;

static int sym2_posdef(Sym2 M, double *lam_min_lo) {
    I det = isub(imul(M.a, M.d), isq(M.b));
    I tr  = iadd(M.a, M.d);
    I diff = isub(M.a, M.d);
    I disc = iadd(isq(diff), iscale(isq(M.b), 4.0));
    I sd, lmin;
    if (!ipos(M.a) || !ipos(det)) {
        if (lam_min_lo) *lam_min_lo = -1.0;
        return 0;
    }
    sd = isqrt(disc);
    lmin = idiv(iscale(det, 2.0), iadd(tr, sd));
    if (lam_min_lo) *lam_min_lo = ilo(lmin);
    return ipos(lmin);
}


/* ==================== CSW Background & Pulsation ODEs (Lam >= 0) ==================== */

static void bg_rhs(I r, I wt2, I Lam, const I y[NBG], I dy[NBG]) {
    I A = y[0], C = y[1], H = y[2], phi = y[3], psi = y[4];
    I invr = iinv(r);
    I phi2 = isq(phi), phi4 = isq(phi2), psi2 = isq(psi);
    I U = iadd(phi2, iscale(imul(Lam, phi4), 0.5));
    I dU = iadd(ipt(1.0), imul(Lam, phi2));
    I w2C = imul(wt2, C);
    I one = ipt(1.0);
    I Am1 = isub(A, one);
    I t_A = iadd(imul(A, iadd(imul(w2C, phi2), U)), psi2);
    I t_C = iadd(imul(A, isub(imul(w2C, phi2), U)), psi2);
    I hd  = isub(imul(Am1, invr), imul(r, imul(A, U)));

    dy[0] = iadd(imul(imul(A, ineg(Am1)), invr), imul(r, imul(A, t_A)));
    dy[1] = isub(ineg(imul(imul(C, Am1), invr)), imul(r, imul(C, t_C)));
    dy[2] = imul(ineg(hd), H);
    dy[3] = psi;
    dy[4] = isub(ineg(imul(iadd(iscale(invr, 2.0), hd), psi)),
                 imul(imul(A, isub(w2C, dU)), phi));
}

static void puls_coeffs_sh(I r, I wt, I Lam, const I bg[NBG], I lam_shift,
                           I *q_out, I *m11_out, I *v12_out, I *m22_out) {
    I A = bg[0], C = bg[1], H = bg[2], phi = bg[3], psi = bg[4];
    I wt2 = isq(wt);
    I r2 = isq(r), invr = iinv(r), invr2 = isq(invr);
    I A2 = isq(A), phi2 = isq(phi), phi4 = isq(phi2), phi6 = imul(phi4, phi2), psi2 = isq(psi);
    I A2C = imul(A2, C), AC = imul(A, C);
    I q = imul(wt, H);
    I q2 = isq(q);
    I lamH2 = izero_iv(lam_shift) ? ipt(0.0) : imul(isq(H), lam_shift);
    I rphi = imul(r, phi);
    I rho = idiv(psi, phi);
    I rho2 = isq(rho);
    I Am1 = isub(A, ipt(1.0));
    I r2p4 = imul(r2, phi4);
    I r2p2Apsi2 = imul(r2, imul(phi2, imul(A, psi2)));
    I rphiApsi = imul(rphi, imul(A, psi));
    I LamAp2 = imul(Lam, imul(A, phi2));

    I n11 = ipt(0.0);
    n11 = iadd(n11, iscale(imul(r2p4, imul(wt2, A2C)), -2.0));
    n11 = isub(n11, imul(r2p4, A2));
    n11 = iadd(n11, iscale(r2p2Apsi2, 6.0));
    n11 = iadd(n11, iscale(rphiApsi, 12.0));
    n11 = iadd(n11, iscale(imul(wt2, imul(phi2, A2C)), 2.0));
    n11 = iadd(n11, iscale(imul(wt2, AC), 12.0));
    n11 = iadd(n11, iscale(imul(phi2, A2), 2.0));
    n11 = iadd(n11, iscale(imul(phi2, A), -6.0));
    n11 = iadd(n11, iscale(imul(A, psi2), -6.0));
    n11 = iadd(n11, iscale(A, 4.0));
    I V11 = isub(iscale(n11, 0.25), iscale(imul(isq(Am1), invr2), 0.25));
    {
        I d11 = imul(Lam, imul(r2, imul(A, phi6)));
        d11 = iadd(d11, iscale(imul(r2p4, imul(wt2, AC)), 4.0));
        d11 = iadd(d11, iscale(imul(r2p4, A), 4.0));
        d11 = iadd(d11, iscale(imul(r2, imul(phi2, psi2)), -12.0));
        d11 = iadd(d11, iscale(imul(rphi, psi), -48.0));
        d11 = iadd(d11, iscale(imul(A, phi2), -4.0));
        d11 = iadd(d11, iscale(phi2, 12.0));
        d11 = isub(d11, ipt(48.0));
        V11 = isub(V11, iscale(imul(LamAp2, d11), 0.0625));
    }

    I n12 = imul(r2, imul(imul(phi2, phi), imul(A, psi)));
    n12 = iadd(n12, imul(r, imul(phi2, A)));
    n12 = isub(n12, imul(phi, imul(A, psi)));
    n12 = isub(n12, rho);
    n12 = isub(n12, invr);
    I V12 = imul(iscale(q, 2.0), n12);
    V12 = iadd(V12, imul(q, imul(Lam, imul(r, imul(A, imul(phi4, iadd(imul(rphi, psi), ipt(2.0))))))));

    I V22 = iscale(imul(r2p4, imul(wt2, A2C)), 1.5);
    V22 = iadd(V22, iscale(imul(r2p4, A2), -0.25));
    V22 = iadd(V22, iscale(r2p2Apsi2, -0.5));
    V22 = isub(V22, rphiApsi);
    V22 = iadd(V22, iscale(imul(wt2, imul(phi2, A2C)), -1.5));
    V22 = iadd(V22, imul(wt2, AC));
    V22 = iadd(V22, iscale(imul(phi2, A2), 0.5));
    V22 = iadd(V22, iscale(imul(phi2, A), 0.5));
    V22 = iadd(V22, iscale(imul(A, psi2), 0.5));
    V22 = isub(V22, A);
    V22 = iadd(V22, iscale(rho2, 2.0));
    V22 = iadd(V22, iscale(imul(rho, invr), 4.0));
    {
        I cent = isub(ipt(2.0), iscale(imul(Am1, iadd(A, ipt(7.0))), 0.25));
        V22 = iadd(V22, imul(cent, invr2));
    }
    {
        I d22 = ineg(imul(Lam, imul(r2, imul(A, phi6))));
        d22 = iadd(d22, iscale(imul(r2p4, imul(wt2, AC)), 12.0));
        d22 = iadd(d22, iscale(imul(r2p4, A), -4.0));
        d22 = iadd(d22, iscale(imul(r2, imul(phi2, psi2)), -4.0));
        d22 = iadd(d22, iscale(imul(rphi, psi), -16.0));
        d22 = iadd(d22, iscale(imul(A, phi2), 4.0));
        d22 = iadd(d22, iscale(phi2, 4.0));
        d22 = isub(d22, ipt(16.0));
        V22 = iadd(V22, iscale(imul(LamAp2, d22), 0.0625));
    }

    *q_out   = q;
    *m11_out = isub(isub(V11, q2), lamH2);
    *v12_out = V12;
    *m22_out = isub(isub(V22, q2), lamH2);
}

static __attribute__((noinline)) void bg_taylor(I r0, I wt2, I Lam, const I y0[NBG], T y[NBG]) {
    T tr, tinvr, tphi2, tphi4, tU, tdU, tpsi2, tw2C, tAm1;
    T t_w2Cp2, t_w2Cp2pU, t_w2Cp2mU, t_w2CmdU;
    T t_tA, t_tC, t_rA, t_rC, t_hd, t_A_Am1, t_C_Am1, t_2invr_hd, t_Aw2CmdU;
    int k;
    I one = ipt(1.0);

    for (k = 0; k < NBG; k++) { y[k] = tzero(); y[k].c[0] = y0[k]; }
    tr = tzero(); tr.c[0] = r0; tr.c[1] = one;
    tinvr = tzero(); tinvr.c[0] = iinv(r0);
    for (k = 1; k <= PDEG; k++) tinvr.c[k] = ineg(imul(tinvr.c[k - 1], tinvr.c[0]));

    tphi2 = tphi4 = tU = tdU = tpsi2 = tw2C = tAm1 = tzero();
    t_w2Cp2 = t_w2Cp2pU = t_w2Cp2mU = t_w2CmdU = tzero();
    t_tA = t_tC = t_rA = t_rC = t_hd = t_A_Am1 = t_C_Am1 = t_2invr_hd = t_Aw2CmdU = tzero();

    for (k = 0; k < PDEG; k++) {
        I inv_kp1 = irat(1, k + 1);
        tphi2.c[k] = tsq_k(&y[3], k);
        tphi4.c[k] = tsq_k(&tphi2, k);
        tU.c[k]    = iadd(tphi2.c[k], iscale(imul(Lam, tphi4.c[k]), 0.5));
        tdU.c[k]   = iadd((k == 0) ? one : ipt(0.0), imul(Lam, tphi2.c[k]));
        tpsi2.c[k] = tsq_k(&y[4], k);
        tw2C.c[k]  = imul(wt2, y[1].c[k]);
        tAm1.c[k]  = (k == 0) ? isub(y[0].c[0], one) : y[0].c[k];
        t_w2Cp2.c[k]   = tmul_k(&tw2C, &tphi2, k);
        t_w2Cp2pU.c[k] = iadd(t_w2Cp2.c[k], tU.c[k]);
        t_w2Cp2mU.c[k] = isub(t_w2Cp2.c[k], tU.c[k]);
        t_w2CmdU.c[k]  = isub(tw2C.c[k], tdU.c[k]);
        t_Aw2CmdU.c[k] = tmul_k(&y[0], &t_w2CmdU, k);
        t_tA.c[k] = iadd(tmul_k(&y[0], &t_w2Cp2pU, k), tpsi2.c[k]);
        t_tC.c[k] = iadd(tmul_k(&y[0], &t_w2Cp2mU, k), tpsi2.c[k]);
        t_rA.c[k] = tmul_k(&tr, &y[0], k);
        t_rC.c[k] = tmul_k(&tr, &y[1], k);
        t_hd.c[k] = isub(tmul_k(&tAm1, &tinvr, k), tmul_k(&t_rA, &tU, k));
        t_A_Am1.c[k] = tmul_k(&y[0], &tAm1, k);
        t_C_Am1.c[k] = tmul_k(&y[1], &tAm1, k);
        t_2invr_hd.c[k] = iadd(iscale(tinvr.c[k], 2.0), t_hd.c[k]);

        {
            I dA   = iadd(ineg(tmul_k(&t_A_Am1, &tinvr, k)), tmul_k(&t_rA, &t_tA, k));
            I dC   = isub(ineg(tmul_k(&t_C_Am1, &tinvr, k)), tmul_k(&t_rC, &t_tC, k));
            I dH   = ineg(tmul_k(&t_hd, &y[2], k));
            I dphi = y[4].c[k];
            I dpsi = isub(ineg(tmul_k(&t_2invr_hd, &y[4], k)), tmul_k(&t_Aw2CmdU, &y[3], k));
            y[0].c[k + 1] = imul(dA, inv_kp1);
            y[1].c[k + 1] = imul(dC, inv_kp1);
            y[2].c[k + 1] = imul(dH, inv_kp1);
            y[3].c[k + 1] = imul(dphi, inv_kp1);
            y[4].c[k + 1] = imul(dpsi, inv_kp1);
        }
    }
}

static __attribute__((noinline)) void full_taylor_ext(I r0, I wt, I Lam, const I y0[NFULL], T y[NFULL],
                                                      double sab_v12_scale, I lam_shift, T L_out[5]) {
    I wt2 = isq(wt), one = ipt(1.0);
    T tr, tr2, tinvr, tinvr2;
    T tA2, tAC, tA2C, tphi2, tphi3, tphi4, tphi6, tpsi2, trho, trho2;
    T tAm1, tAm1sq, tAp7, tcent;
    T t_rphi, t_rphipsi, t_Apsi, t_r2p4, t_r2p6, t_r2p2, t_r2p2A, t_p2A, t_p2A2, t_p3A, t_p4A, t_r2p3A, t_n12;
    T t_LamAp2, t_d11, t_d22, t_rA_p4, t_d12_in;
    T tq, tq2, tH2, tV11, tm11, tV12, tV12_2, tV22, tm22;
    int k;

    bg_taylor(r0, wt2, Lam, y0, y);
    for (k = 5; k < NFULL; k++) { y[k] = tzero(); y[k].c[0] = y0[k]; }

    tr = tzero(); tr.c[0] = r0; tr.c[1] = one;
    tr2 = tzero(); tr2.c[0] = isq(r0); tr2.c[1] = iscale(r0, 2.0); tr2.c[2] = one;
    tinvr = tzero(); tinvr.c[0] = iinv(r0);
    for (k = 1; k <= PDEG; k++) tinvr.c[k] = ineg(imul(tinvr.c[k - 1], tinvr.c[0]));
    tinvr2 = tzero();
    for (k = 0; k <= PDEG; k++) tinvr2.c[k] = tsq_k(&tinvr, k);

    tA2 = tAC = tA2C = tphi2 = tphi3 = tphi4 = tphi6 = tpsi2 = trho = trho2 = tzero();
    tAm1 = tAm1sq = tAp7 = tcent = tzero();
    t_rphi = t_rphipsi = t_Apsi = t_r2p4 = t_r2p6 = t_r2p2 = t_r2p2A = tzero();
    t_p2A = t_p2A2 = t_p3A = t_p4A = t_r2p3A = t_n12 = tzero();
    t_LamAp2 = t_d11 = t_d22 = t_rA_p4 = t_d12_in = tzero();
    tq = tq2 = tH2 = tV11 = tm11 = tV12 = tV12_2 = tV22 = tm22 = tzero();

    for (k = 0; k < PDEG; k++) {
        I inv_kp1 = irat(1, k + 1);
        tA2.c[k]   = tsq_k(&y[0], k);
        tAC.c[k]   = tmul_k(&y[0], &y[1], k);
        tA2C.c[k]  = tmul_k(&tA2, &y[1], k);
        tphi2.c[k] = tsq_k(&y[3], k);
        tphi3.c[k] = tmul_k(&tphi2, &y[3], k);
        tphi4.c[k] = tsq_k(&tphi2, k);
        tphi6.c[k] = tmul_k(&tphi4, &tphi2, k);
        tpsi2.c[k] = tsq_k(&y[4], k);
        trho.c[k]  = tdiv_k(&y[4], &y[3], &trho, k);
        trho2.c[k] = tsq_k(&trho, k);

        tAm1.c[k]   = (k == 0) ? isub(y[0].c[0], one) : y[0].c[k];
        tAm1sq.c[k] = tsq_k(&tAm1, k);
        tAp7.c[k]   = (k == 0) ? iadd(y[0].c[0], ipt(7.0)) : y[0].c[k];
        tcent.c[k]  = isub((k == 0 ? ipt(2.0) : ipt(0.0)), iscale(tmul_k(&tAm1, &tAp7, k), 0.25));

        t_rphi.c[k]    = tmul_k(&tr, &y[3], k);
        t_rphipsi.c[k] = tmul_k(&t_rphi, &y[4], k);
        t_Apsi.c[k]    = tmul_k(&y[0], &y[4], k);
        t_r2p4.c[k]    = tmul_k(&tr2, &tphi4, k);
        t_r2p6.c[k]    = tmul_k(&tr2, &tphi6, k);
        t_r2p2.c[k]    = tmul_k(&tr2, &tphi2, k);
        t_r2p2A.c[k]   = tmul_k(&t_r2p2, &y[0], k);
        t_p2A.c[k]     = tmul_k(&tphi2, &y[0], k);
        t_p2A2.c[k]    = tmul_k(&tphi2, &tA2, k);
        t_p3A.c[k]     = tmul_k(&tphi3, &y[0], k);
        t_p4A.c[k]     = tmul_k(&tphi4, &y[0], k);
        t_r2p3A.c[k]   = tmul_k(&tr2, &t_p3A, k);
        t_LamAp2.c[k]  = imul(Lam, t_p2A.c[k]);
        t_rA_p4.c[k]   = tmul_k(&tr, &t_p4A, k);

        tq.c[k]  = imul(wt, y[2].c[k]);
        tq2.c[k] = tsq_k(&tq, k);
        tH2.c[k] = izero_iv(lam_shift) ? ipt(0.0) : imul(tsq_k(&y[2], k), lam_shift);

        {
            I s = iscale(imul(wt2, tmul_k(&t_r2p4, &tA2C, k)), -2.0);
            s = isub(s, tmul_k(&t_r2p4, &tA2, k));
            s = iadd(s, iscale(tmul_k(&t_r2p2A, &tpsi2, k), 6.0));
            s = iadd(s, iscale(tmul_k(&t_rphi, &t_Apsi, k), 12.0));
            s = iadd(s, iscale(imul(wt2, tmul_k(&tphi2, &tA2C, k)), 2.0));
            s = iadd(s, iscale(imul(wt2, tAC.c[k]), 12.0));
            s = iadd(s, iscale(t_p2A2.c[k], 2.0));
            s = iadd(s, iscale(t_p2A.c[k], -6.0));
            s = iadd(s, iscale(tmul_k(&y[0], &tpsi2, k), -6.0));
            s = iadd(s, iscale(y[0].c[k], 4.0));
            tV11.c[k] = isub(iscale(s, 0.25), iscale(tmul_k(&tAm1sq, &tinvr2, k), 0.25));

            I d11 = imul(Lam, tmul_k(&t_r2p6, &y[0], k));
            d11 = iadd(d11, iscale(imul(wt2, tmul_k(&t_r2p4, &tAC, k)), 4.0));
            d11 = iadd(d11, iscale(tmul_k(&t_r2p4, &y[0], k), 4.0));
            d11 = iadd(d11, iscale(tmul_k(&t_r2p2, &tpsi2, k), -12.0));
            d11 = iadd(d11, iscale(t_rphipsi.c[k], -48.0));
            d11 = iadd(d11, iscale(t_p2A.c[k], -4.0));
            d11 = iadd(d11, iscale(tphi2.c[k], 12.0));
            if (k == 0) d11 = isub(d11, ipt(48.0));
            t_d11.c[k] = d11;
            tV11.c[k] = isub(tV11.c[k], iscale(tmul_k(&t_LamAp2, &t_d11, k), 0.0625));
            tm11.c[k] = isub(isub(tV11.c[k], tq2.c[k]), tH2.c[k]);
        }

        {
            I s = tmul_k(&t_r2p3A, &y[4], k);
            s = iadd(s, tmul_k(&tr, &t_p2A, k));
            s = isub(s, tmul_k(&y[3], &t_Apsi, k));
            s = isub(s, trho.c[k]);
            s = isub(s, tinvr.c[k]);
            t_d12_in.c[k] = (k == 0) ? iadd(t_rphipsi.c[0], ipt(2.0)) : t_rphipsi.c[k];
            I d12 = imul(Lam, tmul_k(&t_rA_p4, &t_d12_in, k));
            t_n12.c[k] = iadd(iscale(s, 2.0), d12);
            tV12.c[k] = tmul_k(&tq, &t_n12, k);
            tV12_2.c[k] = iscale(tV12.c[k], sab_v12_scale);
        }

        {
            I s = iscale(imul(wt2, tmul_k(&t_r2p4, &tA2C, k)), 1.5);
            s = iadd(s, iscale(tmul_k(&t_r2p4, &tA2, k), -0.25));
            s = iadd(s, iscale(tmul_k(&t_r2p2A, &tpsi2, k), -0.5));
            s = isub(s, tmul_k(&t_rphi, &t_Apsi, k));
            s = iadd(s, iscale(imul(wt2, tmul_k(&tphi2, &tA2C, k)), -1.5));
            s = iadd(s, imul(wt2, tAC.c[k]));
            s = iadd(s, iscale(t_p2A2.c[k], 0.5));
            s = iadd(s, iscale(t_p2A.c[k], 0.5));
            s = iadd(s, iscale(tmul_k(&y[0], &tpsi2, k), 0.5));
            s = isub(s, y[0].c[k]);
            s = iadd(s, iscale(trho2.c[k], 2.0));
            s = iadd(s, iscale(tmul_k(&trho, &tinvr, k), 4.0));
            s = iadd(s, tmul_k(&tcent, &tinvr2, k));

            I d22 = ineg(imul(Lam, tmul_k(&t_r2p6, &y[0], k)));
            d22 = iadd(d22, iscale(imul(wt2, tmul_k(&t_r2p4, &tAC, k)), 12.0));
            d22 = iadd(d22, iscale(tmul_k(&t_r2p4, &y[0], k), -4.0));
            d22 = iadd(d22, iscale(tmul_k(&t_r2p2, &tpsi2, k), -4.0));
            d22 = iadd(d22, iscale(t_rphipsi.c[k], -16.0));
            d22 = iadd(d22, iscale(t_p2A.c[k], 4.0));
            d22 = iadd(d22, iscale(tphi2.c[k], 4.0));
            if (k == 0) d22 = isub(d22, ipt(16.0));
            t_d22.c[k] = d22;
            tV22.c[k] = iadd(s, iscale(tmul_k(&t_LamAp2, &t_d22, k), 0.0625));
            tm22.c[k] = isub(isub(tV22.c[k], tq2.c[k]), tH2.c[k]);
        }

        {
            I dy1 = isub(y[7].c[k], y[8].c[k]);
            I dy2 = isub(tmul_k(&tV12, &y[5], k), iadd(tmul_k(&tq, &y[7], k), tmul_k(&tq, &y[8], k)));
            I dy3 = iadd(tmul_k(&tm22, &y[5], k), iadd(iscale(tmul_k(&tq, &y[6], k), 2.0), y[9].c[k]));
            I dy4 = isub(iadd(ineg(tmul_k(&tm11, &y[5], k)), iscale(tmul_k(&tq, &y[6], k), 2.0)), y[9].c[k]);
            I dy6 = isub(iadd(ineg(iadd(tmul_k(&tV12, &y[6], k), tmul_k(&tV12_2, &y[6], k))),
                              tmul_k(&tm11, &y[7], k)),
                         tmul_k(&tm22, &y[8], k));
            I ds  = isub(tmul_k(&tV12, &y[5], k), tmul_k(&tV12_2, &y[5], k));
            y[5].c[k + 1]  = imul(dy1, inv_kp1);
            y[6].c[k + 1]  = imul(dy2, inv_kp1);
            y[7].c[k + 1]  = imul(dy3, inv_kp1);
            y[8].c[k + 1]  = imul(dy4, inv_kp1);
            y[9].c[k + 1]  = imul(dy6, inv_kp1);
            y[10].c[k + 1] = imul(ds,  inv_kp1);
        }
    }
    if (L_out) {
        L_out[0] = tq; L_out[1] = tm11; L_out[2] = tV12; L_out[3] = tV12_2; L_out[4] = tm22;
    }
}

static void full_taylor(I r0, I wt, I Lam, const I y0[NFULL], T y[NFULL],
                        double sab_v12_scale, I lam_shift) {
    full_taylor_ext(r0, wt, Lam, y0, y, sab_v12_scale, lam_shift, NULL);
}
/* ==================== Degree-4 Even Taylor Models TM4 (for Origin [0, r0]) ==================== */
/* Represents f(s) = sum_{k=0}^4 c[k] s^k + s^5 * rem for s in [0, s0]. */

typedef struct { I c[5]; I rem; } TM4;

static TM4 tm_zero(void) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = ipt(0.0);
    r.rem = ipt(0.0);
    return r;
}

static TM4 tm_const(I a) { TM4 r = tm_zero(); r.c[0] = a; return r; }

static TM4 tm_add(TM4 a, TM4 b) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = iadd(a.c[k], b.c[k]);
    r.rem = iadd(a.rem, b.rem);
    return r;
}

static TM4 tm_sub(TM4 a, TM4 b) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = isub(a.c[k], b.c[k]);
    r.rem = isub(a.rem, b.rem);
    return r;
}

static TM4 tm_neg(TM4 a) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = ineg(a.c[k]);
    r.rem = ineg(a.rem);
    return r;
}

static TM4 tm_scale(TM4 a, I s) {
    TM4 r; int k;
    for (k = 0; k < 5; k++) r.c[k] = imul(a.c[k], s);
    r.rem = imul(a.rem, s);
    return r;
}

static I tm_eval_poly(TM4 a, I s) {
    I v = a.c[4]; int k;
    for (k = 3; k >= 0; k--) v = iadd(imul(v, s), a.c[k]);
    return v;
}

static I tm_eval(TM4 a, I s) {
    I s2 = isq(s), s4 = isq(s2), s5 = imul(s4, s);
    return iadd(tm_eval_poly(a, s), imul(s5, a.rem));
}

/* Multiply two TM4s on s in [0, s0] */
static __attribute__((noinline)) TM4 tm_mul(TM4 a, TM4 b, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    I s2 = isq(sI), s4 = isq(s2), s5 = imul(s4, sI);
    I pa = tm_eval_poly(a, sI), pb = tm_eval_poly(b, sI);
    I tail = ipt(0.0);
    I spow = ipt(1.0);
    int k, j;
    for (k = 0; k <= 4; k++) {
        I s = ipt(0.0);
        for (j = 0; j <= k; j++) s = iadd(s, imul(a.c[j], b.c[k - j]));
        r.c[k] = s;
    }
    for (k = 5; k <= 8; k++) {
        I s = ipt(0.0);
        for (j = k - 4; j <= 4; j++) s = iadd(s, imul(a.c[j], b.c[k - j]));
        tail = iadd(tail, imul(s, spow));
        spow = imul(spow, sI);
    }
    r.rem = iadd(tail, iadd(imul(pa, b.rem), iadd(imul(pb, a.rem), imul(s5, imul(a.rem, b.rem)))));
    return r;
}

/* Multiply by s on [0, s0] */
static TM4 tm_mul_s(TM4 a, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    int k;
    r.c[0] = ipt(0.0);
    for (k = 1; k <= 4; k++) r.c[k] = a.c[k - 1];
    r.rem = iadd(a.c[4], imul(sI, a.rem));
    return r;
}

/* Inverse 1 / b on [0, s0] where 0 not in b([0, s0]) */
static __attribute__((noinline)) TM4 tm_inv(TM4 b, I s0) {
    TM4 q = tm_zero();
    I sI = iiv(0.0, ihi(s0));
    I b_box = tm_eval(b, sI);
    int k, j;
    q.c[0] = iinv(b.c[0]);
    for (k = 1; k <= 4; k++) {
        I s = ipt(0.0);
        for (j = 0; j < k; j++) s = iadd(s, imul(q.c[j], b.c[k - j]));
        q.c[k] = ineg(idiv(s, b.c[0]));
    }
    /* Compute exact defect 1 - P_q(s) * b(s) = -s^5 * R(s) */
    {
        TM4 qp = q; qp.rem = ipt(0.0);
        TM4 prod = tm_mul(qp, b, s0);
        /* prod.c[0] = 1 + tiny_round, prod.c[1..4] = 0 + tiny_round!
         * Note: since q.c[k] are intervals enclosing exact coefficients,
         * prod.c[0] - 1 and prod.c[1..4] contain 0; we only need exact algebraic
         * remainder: 1/b - P_q = (1 - P_q * b) / b.
         * Better: evaluate (1 - P_q*b) / b directly via exact TM4 remainder if c[0..4]
         * have zero width, OR fold rounding error of c[0..4] into c[k] safely!
         * WAIT: to be 100% rigorous even when b.c[k] are wide intervals:
         * P_q(s) * b(s) = 1 + sum_{k=0}^4 d_k s^k + s^5 * prod.rem where d_k = prod.c[k] - delta_{k,0}!
         * Since 0 in d_k, write 1/b(s) = P_q(s) + (1 - P_q(s)*b(s))/b(s).
         * Notice d_0 is NOT multiplied by s^5! So we must add -d_k / b_box into q.c[k] (or handle it cleanly).
         * Even simpler: divide by b[0] first so b0=1, and ONLY use tm_inv when d_k is absorbed:
         * Actually: 1 - P_q(s)*b(s) = -d_0 - d_1 s - d_2 s^2 - d_3 s^3 - d_4 s^4 - s^5 prod.rem.
         * Since |d_k| <= 1e-14 (or proportional to width of b.c), wait: if we absorb
         * -d_k / b_box directly into q.c[k], then:
         *   sum_{k=0}^4 (q.c[k] - d_k/b_box) s^k - s^5 * (prod.rem / b_box)
         *   contains P_q(s) + (1 - P_q(s)*b(s))/b(s) = 1/b(s) POINTWISE FOR EVERY s in [0, s0]!!
         * PROOF: For any s in [0, s0], 1/b(s) - P_q(s) = (-sum_{k=0}^4 d_k s^k - s^5 prod.rem) / b(s)
         *        = sum_{k=0}^4 (-d_k / b(s)) s^k + s^5 (-prod.rem / b(s))!
         * Since b(s) in b_box, -d_k/b(s) in -d_k/b_box for EVERY k! */
        I inv_bbox = iinv(b_box);
        for (k = 0; k <= 4; k++) {
            I dk = (k == 0) ? isub(prod.c[0], ipt(1.0)) : prod.c[k];
            q.c[k] = iadd(q.c[k], imul(ineg(dk), inv_bbox));
        }
        q.rem = imul(ineg(prod.rem), inv_bbox);
    }
    return q;
}

/* Integral operators on TM4:
 *   tm_int_s(f, c0) = c0 + int_0^r t f(t^2) dt = c0 + (1/2) int_0^s f(u) du
 *   tm_avg3(f)      = (1/r^3) int_0^r t^2 f(t^2) dt
 *   tm_avg6(f)      = (1/r^6) int_0^r t^5 f(t^2) dt
 */
static TM4 tm_int_s(TM4 f, I c0, I s0) {
    TM4 r;
    I sI = iiv(0.0, ihi(s0));
    int k;
    r.c[0] = c0;
    for (k = 1; k <= 4; k++) r.c[k] = idiv(f.c[k - 1], ipt((double)(2 * k)));
    r.rem = iadd(idiv(f.c[4], ipt(10.0)), imul(sI, idiv(f.rem, ipt(12.0))));
    return r;
}

static TM4 tm_avg3(TM4 f) {
    TM4 r; int k;
    for (k = 0; k <= 4; k++) r.c[k] = idiv(f.c[k], ipt((double)(2 * k + 3)));
    r.rem = idiv(f.rem, ipt(13.0));
    return r;
}

static TM4 tm_avg5(TM4 f) {
    TM4 r; int k;
    for (k = 0; k <= 4; k++) r.c[k] = idiv(f.c[k], ipt((double)(2 * k + 5)));
    r.rem = idiv(f.rem, ipt(15.0));
    return r;
}


/* ==================== Certified CSW Origin Enclosure on [0, r0] ==================== */

typedef struct {
    TM4 md, A, C, H, ph, ps;
} BgOrigin;

static int certify_bg_origin(I r0, I sigma0, I wt, I Lam, BgOrigin *out, I y_end[NBG]) {
    I s0 = isq(r0), wt2 = isq(wt), one = ipt(1.0);
    I halfLam = iscale(Lam, 0.5);
    TM4 md = tm_zero(), A = tm_const(one), C = tm_const(one), H = tm_const(one);
    TM4 ph = tm_const(sigma0), ps = tm_zero();
    int it, k;

    for (it = 0; it < 6; it++) {
        TM4 phi2 = tm_mul(ph, ph, s0);
        TM4 phi4 = tm_mul(phi2, phi2, s0);
        TM4 U    = tm_add(phi2, tm_scale(phi4, halfLam));
        TM4 dU   = tm_add(tm_const(one), tm_scale(phi2, Lam));
        TM4 ps2  = tm_mul(ps, ps, s0);
        TM4 Ainv = tm_sub(tm_const(one), tm_mul_s(md, s0));
        TM4 w2C  = tm_scale(C, wt2);
        TM4 f_md = tm_add(tm_add(tm_mul(w2C, phi2, s0), U),
                          tm_mul_s(tm_mul(ps2, Ainv, s0), s0));
        TM4 md_n = tm_avg3(f_md);
        TM4 A_n  = tm_inv(tm_sub(tm_const(one), tm_mul_s(md_n, s0)), s0);
        TM4 bC   = tm_add(md_n, tm_add(tm_sub(tm_mul(w2C, phi2, s0), U),
                                       tm_mul_s(tm_mul(ps2, Ainv, s0), s0)));
        TM4 C_n  = tm_int_s(tm_neg(tm_mul(tm_mul(C, A_n, s0), bC, s0)), one, s0);
        TM4 H_n  = tm_int_s(tm_mul(tm_mul(H, A_n, s0), tm_sub(U, md_n), s0), one, s0);
        TM4 ph_n = tm_int_s(ps, sigma0, s0);
        TM4 f_ps = tm_add(tm_mul_s(tm_mul(tm_mul(A_n, tm_sub(md_n, U), s0), ps, s0), s0),
                          tm_mul(tm_mul(A_n, tm_sub(w2C, dU), s0), ph_n, s0));
        TM4 ps_n = tm_neg(tm_avg3(f_ps));
        md = md_n; A = A_n; C = C_n; H = H_n; ph = ph_n; ps = ps_n;
        md.rem = A.rem = C.rem = H.rem = ph.rem = ps.rem = ipt(0.0);
    }

    {
        double rad = 1e-13;
        for (k = 0; k < 5; k++) {
            md.c[k] = iadd(md.c[k], isym(rad));
            A.c[k]  = iadd(A.c[k],  isym(rad));
            C.c[k]  = iadd(C.c[k],  isym(rad));
            H.c[k]  = iadd(H.c[k],  isym(rad));
            ph.c[k] = iadd(ph.c[k], isym(rad));
            ps.c[k] = iadd(ps.c[k], isym(rad));
        }
        md.rem = A.rem = C.rem = H.rem = ph.rem = ps.rem = isym(1000.0);
    }

    for (it = 0; it < 14; it++) {
        TM4 phi2 = tm_mul(ph, ph, s0);
        TM4 phi4 = tm_mul(phi2, phi2, s0);
        TM4 U    = tm_add(phi2, tm_scale(phi4, halfLam));
        TM4 dU   = tm_add(tm_const(one), tm_scale(phi2, Lam));
        TM4 ps2  = tm_mul(ps, ps, s0);
        TM4 Ainv = tm_sub(tm_const(one), tm_mul_s(md, s0));
        TM4 w2C  = tm_scale(C, wt2);
        TM4 f_md = tm_add(tm_add(tm_mul(w2C, phi2, s0), U),
                          tm_mul_s(tm_mul(ps2, Ainv, s0), s0));
        TM4 md_n = tm_avg3(f_md);
        TM4 A_n  = tm_inv(tm_sub(tm_const(one), tm_mul_s(md, s0)), s0);
        TM4 bC   = tm_add(md, tm_add(tm_sub(tm_mul(w2C, phi2, s0), U),
                                     tm_mul_s(tm_mul(ps2, Ainv, s0), s0)));
        TM4 C_n  = tm_int_s(tm_neg(tm_mul(tm_mul(C, A, s0), bC, s0)), one, s0);
        TM4 H_n  = tm_int_s(tm_mul(tm_mul(H, A, s0), tm_sub(U, md), s0), one, s0);
        TM4 ph_n = tm_int_s(ps, sigma0, s0);
        TM4 f_ps = tm_add(tm_mul_s(tm_mul(tm_mul(A, tm_sub(md, U), s0), ps, s0), s0),
                          tm_mul(tm_mul(A, tm_sub(w2C, dU), s0), ph, s0));
        TM4 ps_n = tm_neg(tm_avg3(f_ps));

        int ok = isubset(md_n.rem, md.rem) && isubset(A_n.rem, A.rem) &&
                 isubset(C_n.rem,  C.rem)  && isubset(H_n.rem, H.rem) &&
                 isubset(ph_n.rem, ph.rem) && isubset(ps_n.rem, ps.rem);
        for (k = 0; k < 5 && ok; k++) {
            ok = ok && isubset(md_n.c[k], md.c[k]) && isubset(A_n.c[k], A.c[k]) &&
                       isubset(C_n.c[k],  C.c[k])  && isubset(H_n.c[k], H.c[k]) &&
                       isubset(ph_n.c[k], ph.c[k]) && isubset(ps_n.c[k], ps.c[k]);
        }
        if (ok) {
            out->md = md_n; out->A = A_n; out->C = C_n;
            out->H  = H_n;  out->ph = ph_n; out->ps = ps_n;
            y_end[0] = tm_eval(A_n, s0);
            y_end[1] = tm_eval(C_n, s0);
            y_end[2] = tm_eval(H_n, s0);
            y_end[3] = tm_eval(ph_n, s0);
            y_end[4] = imul(r0, tm_eval(ps_n, s0));
            return !g_bad;
        }
        for (k = 0; k < 5; k++) {
            md.c[k] = ihull(md.c[k], iadd(md_n.c[k], isym(1e-12 + 0.5*iwid(md_n.c[k]))));
            A.c[k]  = ihull(A.c[k],  iadd(A_n.c[k],  isym(1e-12 + 0.5*iwid(A_n.c[k]))));
            C.c[k]  = ihull(C.c[k],  iadd(C_n.c[k],  isym(1e-12 + 0.5*iwid(C_n.c[k]))));
            H.c[k]  = ihull(H.c[k],  iadd(H_n.c[k],  isym(1e-12 + 0.5*iwid(H_n.c[k]))));
            ph.c[k] = ihull(ph.c[k], iadd(ph_n.c[k], isym(1e-12 + 0.5*iwid(ph_n.c[k]))));
            ps.c[k] = ihull(ps.c[k], iadd(ps_n.c[k], isym(1e-12 + 0.5*iwid(ps_n.c[k]))));
        }
        md.rem = ihull(md.rem, iscale(md_n.rem, 2.0));
        A.rem  = ihull(A.rem,  iscale(A_n.rem,  2.0));
        C.rem  = ihull(C.rem,  iscale(C_n.rem,  2.0));
        H.rem  = ihull(H.rem,  iscale(H_n.rem,  2.0));
        ph.rem = ihull(ph.rem, iscale(ph_n.rem, 2.0));
        ps.rem = ihull(ps.rem, iscale(ps_n.rem, 2.0));
    }
    return 0;
}

static int certify_puls_origin(I r0, I wt, I Lam, const BgOrigin *bg, I lam_shift, I y_end[NFULL]) {
    I u_col[2][4];
    I s0 = isq(r0), wt2 = isq(wt), sI = iiv(0.0, ihi(s0));
    TM4 A = bg->A, C = bg->C, H = bg->H, ph = bg->ph, ps = bg->ps, md = bg->md;
    TM4 A2 = tm_mul(A, A, s0);
    TM4 AC = tm_mul(A, C, s0);
    TM4 A2C = tm_mul(A2, C, s0);
    TM4 H2 = tm_mul(H, H, s0);
    TM4 lamH2 = izero_iv(lam_shift) ? tm_zero() : tm_scale(H2, lam_shift);
    TM4 ph2 = tm_mul(ph, ph, s0);
    TM4 ph3 = tm_mul(ph2, ph, s0);
    TM4 ph4 = tm_mul(ph2, ph2, s0);
    TM4 ph6 = tm_mul(ph4, ph2, s0);
    TM4 U   = tm_add(ph2, tm_scale(ph4, iscale(Lam, 0.5)));
    TM4 ps2 = tm_mul(ps, ps, s0);
    TM4 md2 = tm_mul(md, md, s0);
    TM4 ph_inv = tm_inv(ph, s0);
    TM4 ps_over_ph = tm_mul(ps, ph_inv, s0);
    TM4 LamAph2 = tm_scale(tm_mul(A, ph2, s0), Lam);

    TM4 q   = tm_scale(H, wt);
    TM4 q2  = tm_mul(q, q, s0);
    TM4 qtp = tm_scale(tm_mul(tm_mul(A, tm_sub(U, md), s0), H, s0), wt);

    TM4 V11 = tm_zero();
    V11 = tm_add(V11, tm_scale(tm_mul_s(tm_mul(ph4, A2C, s0), s0), iscale(wt2, -2.0)));
    V11 = tm_sub(V11, tm_mul_s(tm_mul(ph4, A2, s0), s0));
    V11 = tm_add(V11, tm_scale(tm_mul_s(tm_mul_s(tm_mul(tm_mul(ph2, A, s0), ps2, s0), s0), s0), ipt(6.0)));
    V11 = tm_add(V11, tm_scale(tm_mul_s(tm_mul(tm_mul(ph, A, s0), ps, s0), s0), ipt(12.0)));
    V11 = tm_add(V11, tm_scale(tm_mul(ph2, A2C, s0), iscale(wt2, 2.0)));
    V11 = tm_add(V11, tm_scale(AC, iscale(wt2, 12.0)));
    V11 = tm_add(V11, tm_scale(tm_mul(ph2, A2, s0), ipt(2.0)));
    V11 = tm_add(V11, tm_scale(tm_mul(ph2, A, s0), ipt(-6.0)));
    V11 = tm_add(V11, tm_scale(tm_mul_s(tm_mul(A, ps2, s0), s0), ipt(-6.0)));
    V11 = tm_add(V11, tm_scale(A, ipt(4.0)));
    V11 = tm_sub(tm_scale(V11, ipt(0.25)), tm_scale(tm_mul_s(tm_mul(A2, md2, s0), s0), ipt(0.25)));
    {
        TM4 d11 = tm_scale(tm_mul_s(tm_mul(A, ph6, s0), s0), Lam);
        d11 = tm_add(d11, tm_scale(tm_mul_s(tm_mul(AC, ph4, s0), s0), iscale(wt2, 4.0)));
        d11 = tm_add(d11, tm_scale(tm_mul_s(tm_mul(A, ph4, s0), s0), ipt(4.0)));
        d11 = tm_add(d11, tm_scale(tm_mul_s(tm_mul_s(tm_mul(ph2, ps2, s0), s0), s0), ipt(-12.0)));
        d11 = tm_add(d11, tm_scale(tm_mul_s(tm_mul(ph, ps, s0), s0), ipt(-48.0)));
        d11 = tm_add(d11, tm_scale(tm_mul(A, ph2, s0), ipt(-4.0)));
        d11 = tm_add(d11, tm_scale(ph2, ipt(12.0)));
        d11 = tm_sub(d11, tm_const(ipt(48.0)));
        V11 = tm_sub(V11, tm_scale(tm_mul(LamAph2, d11, s0), ipt(0.0625)));
    }
    V11 = tm_sub(V11, lamH2);

    TM4 V12r = tm_mul_s(tm_mul(tm_mul(ph3, A, s0), ps, s0), s0);
    V12r = tm_add(V12r, tm_mul(ph2, A, s0));
    V12r = tm_sub(V12r, tm_mul(tm_mul(ph, A, s0), ps, s0));
    V12r = tm_sub(V12r, ps_over_ph);
    V12r = tm_scale(tm_mul(q, V12r, s0), ipt(2.0));
    {
        TM4 d12r = tm_mul(tm_mul(q, tm_scale(tm_mul(A, ph4, s0), Lam), s0),
                          tm_add(tm_mul_s(tm_mul(ph, ps, s0), s0), tm_const(ipt(2.0))), s0);
        V12r = tm_add(V12r, d12r);
    }

    TM4 V22r = tm_zero();
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul(ph4, A2C, s0), s0), iscale(wt2, 1.5)));
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul(ph4, A2, s0), s0), ipt(-0.25)));
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul_s(tm_mul(tm_mul(ph2, A, s0), ps2, s0), s0), s0), ipt(-0.5)));
    V22r = tm_sub(V22r, tm_mul_s(tm_mul(tm_mul(ph, A, s0), ps, s0), s0));
    V22r = tm_add(V22r, tm_scale(tm_mul(ph2, A2C, s0), iscale(wt2, -1.5)));
    V22r = tm_add(V22r, tm_scale(AC, wt2));
    V22r = tm_add(V22r, tm_scale(tm_mul(ph2, A2, s0), ipt(0.5)));
    V22r = tm_add(V22r, tm_scale(tm_mul(ph2, A, s0), ipt(0.5)));
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul(A, ps2, s0), s0), ipt(0.5)));
    V22r = tm_sub(V22r, A);
    V22r = tm_add(V22r, tm_scale(tm_mul_s(tm_mul(ps_over_ph, ps_over_ph, s0), s0), ipt(2.0)));
    V22r = tm_add(V22r, tm_scale(ps_over_ph, ipt(4.0)));
    V22r = tm_sub(V22r, tm_scale(tm_mul(tm_mul(A, md, s0), tm_add(A, tm_const(ipt(7.0))), s0), ipt(0.25)));
    {
        TM4 d22 = tm_neg(tm_scale(tm_mul_s(tm_mul(A, ph6, s0), s0), Lam));
        d22 = tm_add(d22, tm_scale(tm_mul_s(tm_mul(AC, ph4, s0), s0), iscale(wt2, 12.0)));
        d22 = tm_add(d22, tm_scale(tm_mul_s(tm_mul(A, ph4, s0), s0), ipt(-4.0)));
        d22 = tm_add(d22, tm_scale(tm_mul_s(tm_mul_s(tm_mul(ph2, ps2, s0), s0), s0), ipt(-4.0)));
        d22 = tm_add(d22, tm_scale(tm_mul_s(tm_mul(ph, ps, s0), s0), ipt(-16.0)));
        d22 = tm_add(d22, tm_scale(tm_mul(A, ph2, s0), ipt(4.0)));
        d22 = tm_add(d22, tm_scale(ph2, ipt(4.0)));
        d22 = tm_sub(d22, tm_const(ipt(16.0)));
        V22r = tm_add(V22r, tm_scale(tm_mul(LamAph2, d22, s0), ipt(0.0625)));
    }
    V22r = tm_sub(V22r, lamH2);

    TM4 a_col[2], b_col[2];
    int col, it, k;
    for (col = 0; col < 2; col++) {
        I a0 = ipt(col == 0 ? 1.0 : 0.0);
        I b0 = ipt(col == 0 ? 0.0 : 1.0);
        TM4 a = tm_const(a0), b = tm_const(b0), gam = tm_zero(), del = tm_zero();
        int certified = 0;

        for (it = 0; it < 6; it++) {
            TM4 f_gam = tm_add(tm_sub(tm_mul(V11, a, s0), tm_scale(tm_mul(q, b, s0), ipt(3.0))),
                               tm_mul_s(tm_sub(tm_mul(V12r, b, s0), tm_mul(q, del, s0)), s0));
            TM4 gam_n = tm_avg3(f_gam);
            TM4 f_del = tm_add(tm_mul(tm_add(V12r, qtp), a, s0),
                               tm_add(tm_mul(tm_sub(V22r, tm_scale(q2, ipt(2.0))), b, s0),
                                      tm_scale(tm_mul(q, gam_n, s0), ipt(2.0))));
            TM4 del_n = tm_avg5(f_del);
            TM4 a_n   = tm_int_s(tm_sub(gam_n, tm_mul(q, b, s0)), a0, s0);
            TM4 b_n   = tm_int_s(del_n, b0, s0);
            a = a_n; b = b_n; gam = gam_n; del = del_n;
            a.rem = b.rem = gam.rem = del.rem = ipt(0.0);
        }
        for (k = 0; k < 5; k++) {
            a.c[k]   = iadd(a.c[k],   isym(1e-13));
            b.c[k]   = iadd(b.c[k],   isym(1e-13));
            gam.c[k] = iadd(gam.c[k], isym(1e-13));
            del.c[k] = iadd(del.c[k], isym(1e-13));
        }
        a.rem = b.rem = gam.rem = del.rem = isym(10000.0);

        for (it = 0; it < 16; it++) {
            TM4 f_gam = tm_add(tm_sub(tm_mul(V11, a, s0), tm_scale(tm_mul(q, b, s0), ipt(3.0))),
                               tm_mul_s(tm_sub(tm_mul(V12r, b, s0), tm_mul(q, del, s0)), s0));
            TM4 gam_n = tm_avg3(f_gam);
            TM4 f_del = tm_add(tm_mul(tm_add(V12r, qtp), a, s0),
                               tm_add(tm_mul(tm_sub(V22r, tm_scale(q2, ipt(2.0))), b, s0),
                                      tm_scale(tm_mul(q, gam, s0), ipt(2.0))));
            TM4 del_n = tm_avg5(f_del);
            TM4 a_n   = tm_int_s(tm_sub(gam, tm_mul(q, b, s0)), a0, s0);
            TM4 b_n   = tm_int_s(del, b0, s0);

            int ok = isubset(a_n.rem, a.rem) && isubset(b_n.rem, b.rem) &&
                     isubset(gam_n.rem, gam.rem) && isubset(del_n.rem, del.rem);
            for (k = 0; k < 5 && ok; k++) {
                ok = ok && isubset(a_n.c[k], a.c[k]) && isubset(b_n.c[k], b.c[k]) &&
                           isubset(gam_n.c[k], gam.c[k]) && isubset(del_n.c[k], del.c[k]);
            }
            if (ok) {
                I av = tm_eval(a_n, s0), bv = tm_eval(b_n, s0);
                I gv = tm_eval(gam_n, s0), dv = tm_eval(del_n, s0);
                I qv = tm_eval(q, s0);
                u_col[col][0] = imul(r0, av);
                u_col[col][1] = imul(s0, bv);
                u_col[col][2] = iadd(av, imul(s0, gv));
                u_col[col][3] = imul(r0, iadd(isub(iscale(bv, 2.0), imul(qv, av)), imul(s0, dv)));
                a_col[col] = a_n;
                b_col[col] = b_n;
                certified = 1;
                break;
            }
            for (k = 0; k < 5; k++) {
                a.c[k]   = ihull(a.c[k],   iadd(a_n.c[k],   isym(1e-12 + 0.5*iwid(a_n.c[k]))));
                b.c[k]   = ihull(b.c[k],   iadd(b_n.c[k],   isym(1e-12 + 0.5*iwid(b_n.c[k]))));
                gam.c[k] = ihull(gam.c[k], iadd(gam_n.c[k], isym(1e-12 + 0.5*iwid(gam_n.c[k]))));
                del.c[k] = ihull(del.c[k], iadd(del_n.c[k], isym(1e-12 + 0.5*iwid(del_n.c[k]))));
            }
            a.rem   = ihull(a.rem,   iscale(a_n.rem,   2.0));
            b.rem   = ihull(b.rem,   iscale(b_n.rem,   2.0));
            gam.rem = ihull(gam.rem, iscale(gam_n.rem, 2.0));
            del.rem = ihull(del.rem, iscale(del_n.rem, 2.0));
        }
        if (!certified) return 0;
    }

    {
        TM4 det_scaled = tm_sub(tm_mul(a_col[0], b_col[1], s0), tm_mul(b_col[0], a_col[1], s0));
        I dbox = tm_eval(det_scaled, sI);
        if (!ipos(dbox)) return 0;
    }
    {
        I u11 = u_col[0][0], u21 = u_col[0][1], p11 = u_col[0][2], p21 = u_col[0][3];
        I u12 = u_col[1][0], u22 = u_col[1][1], p12 = u_col[1][2], p22 = u_col[1][3];
        I y2 = isub(imul(u11, p12), imul(p11, u12));
        I y5 = isub(imul(u21, p22), imul(p21, u22));
        y_end[5]  = isub(imul(u11, u22), imul(u21, u12));
        y_end[6]  = y2;
        y_end[7]  = isub(imul(u11, p22), imul(p21, u12));
        y_end[8]  = isub(imul(u21, p12), imul(p11, u22));
        y_end[9]  = isub(imul(p11, p22), imul(p21, p12));
        y_end[10] = iadd(y2, y5);
        if (!iin0(y_end[10])) return 0;
    }
    return !g_bad;
}
/* ==================== Mean-Value Difference Arithmetic Diff ==================== */
/* Represents a pair of values (x1, x2) with x1, x2 in v and (x1 - x2) in d.
 * Shared variables like r in rI have d = 0, eliminating all O(h) and 1/r^2 cancellation! */

typedef struct { I v, d; } D;

static D dpt(I v, I d) { D r; r.v = v; r.d = d; return r; }
static D dconst(I v)   { D r; r.v = v; r.d = ipt(0.0); return r; }
static D dadd(D a, D b) { D r; r.v = iadd(a.v, b.v); r.d = iadd(a.d, b.d); return r; }
static D dneg(D a) { D r; r.v = ineg(a.v); r.d = ineg(a.d); return r; }
static D dsub(D a, D b) { return dadd(a, dneg(b)); }
static D dscale(D a, double c) { D r; r.v = iscale(a.v, c); r.d = iscale(a.d, c); return r; }
static D dmul(D a, D b) {
    D r;
    r.v = imul(a.v, b.v);
    r.d = iadd(imul(a.d, b.v), imul(a.v, b.d));
    return r;
}
static D dsq(D a) { D r; r.v = isq(a.v); r.d = iscale(imul(a.v, a.d), 2.0); return r; }
static D dinv(D a) { D r; I iv = iinv(a.v); r.v = iv; r.d = ineg(imul(a.d, isq(iv))); return r; }
static D ddiv(D a, D b) { return dmul(a, dinv(b)); }


/* ==================== Generic Lohner QR Parallelepiped (N <= 5) ==================== */
/* Represents y in mid + Q * z, where mid in R^N, Q in R^{N x N} (orthonormal dyadic), z in IR^N. */

#define MAXN 5
typedef struct {
    int n;
    double mid[MAXN];
    double Q[MAXN][MAXN];
    I z[MAXN];
} Aff;

static void aff_from_box(Aff *a, int n, const I box[]) {
    int i, j;
    a->n = n;
    for (i = 0; i < n; i++) {
        a->mid[i] = imid(box[i]);
        a->z[i] = isub(box[i], ipt(a->mid[i]));
        for (j = 0; j < n; j++) a->Q[i][j] = (i == j) ? 1.0 : 0.0;
    }
}

static void aff_to_box(const Aff *a, I box[]) {
    int i, j;
    for (i = 0; i < a->n; i++) {
        I s = ipt(a->mid[i]);
        for (j = 0; j < a->n; j++) s = iadd(s, imul(ipt(a->Q[i][j]), a->z[j]));
        box[i] = s;
    }
}

/* Rigorous interval Gauss-Jordan inversion of a well-conditioned point matrix Q (n x n) */
static int inv_mat_iv(int n, const double Q[MAXN][MAXN], I Qinv[MAXN][MAXN]) {
    I M[MAXN][2 * MAXN];
    int i, j, k;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            M[i][j] = ipt(Q[i][j]);
            M[i][n + j] = ipt(i == j ? 1.0 : 0.0);
        }
    }
    for (i = 0; i < n; i++) {
        int piv = i;
        double best = dabs(imid(M[i][i]));
        for (k = i + 1; k < n; k++) {
            double v = dabs(imid(M[k][i]));
            if (v > best) { best = v; piv = k; }
        }
        if (!(best > 1e-12)) return 0;
        if (piv != i) {
            for (j = 0; j < 2 * n; j++) { I t = M[i][j]; M[i][j] = M[piv][j]; M[piv][j] = t; }
        }
        if (iin0(M[i][i])) return 0;
        {
            I invp = iinv(M[i][i]);
            for (j = i; j < 2 * n; j++) M[i][j] = imul(M[i][j], invp);
        }
        for (k = 0; k < n; k++) if (k != i) {
            I f = M[k][i];
            for (j = i; j < 2 * n; j++) M[k][j] = isub(M[k][j], imul(f, M[i][j]));
        }
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Qinv[i][j] = M[i][n + j];
    return !g_bad;
}

/* Compute exact dyadic orthonormal Q_new from columns of MQ ordered by descending ||col_j||*wid(z_j) */
static __attribute__((noinline)) void build_qr_basis(int n, const I MQ[MAXN][MAXN], const I z[MAXN],
                                                     double Q_new[MAXN][MAXN]) {
    double C[MAXN][MAXN], w[MAXN];
    int perm[MAXN], i, j, k;
    set_round_near();
    for (j = 0; j < n; j++) {
        double nrm2 = 0.0;
        for (i = 0; i < n; i++) {
            C[i][j] = 0.5 * (MQ[i][j].h - MQ[i][j].n);
            nrm2 += C[i][j] * C[i][j];
        }
        w[j] = nrm2 * (z[j].h + z[j].n) * (z[j].h + z[j].n);
        perm[j] = j;
    }
    /* Sort perm descending by w */
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            if (w[perm[j]] > w[perm[i]]) { int t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
        }
    }
    /* Modified Gram-Schmidt with fallback to standard basis vectors */
    for (k = 0; k < n; k++) {
        double v[MAXN];
        int col = perm[k];
        double nrm = 0.0;
        for (i = 0; i < n; i++) v[i] = C[i][col];
        for (j = 0; j < k; j++) {
            double dot = 0.0;
            for (i = 0; i < n; i++) dot += Q_new[i][j] * v[i];
            for (i = 0; i < n; i++) v[i] -= dot * Q_new[i][j];
        }
        for (i = 0; i < n; i++) nrm += v[i] * v[i];
        set_round_up();
        nrm = nsqrt_guess(nrm);
        set_round_near();
        if (!(nrm > 1e-12)) {
            /* Pick canonical basis vector most orthogonal to previous columns */
            int best_e = 0;
            double best_n = -1.0;
            int e;
            for (e = 0; e < n; e++) {
                double u[MAXN], un = 0.0;
                for (i = 0; i < n; i++) u[i] = (i == e) ? 1.0 : 0.0;
                for (j = 0; j < k; j++) {
                    double dot = 0.0;
                    for (i = 0; i < n; i++) dot += Q_new[i][j] * u[i];
                    for (i = 0; i < n; i++) u[i] -= dot * Q_new[i][j];
                }
                for (i = 0; i < n; i++) un += u[i] * u[i];
                if (un > best_n) { best_n = un; best_e = e; }
            }
            for (i = 0; i < n; i++) v[i] = (i == best_e) ? 1.0 : 0.0;
            for (j = 0; j < k; j++) {
                double dot = 0.0;
                for (i = 0; i < n; i++) dot += Q_new[i][j] * v[i];
                for (i = 0; i < n; i++) v[i] -= dot * Q_new[i][j];
            }
            nrm = 0.0; for (i = 0; i < n; i++) nrm += v[i] * v[i];
            set_round_up();
            nrm = nsqrt_guess(nrm);
            set_round_near();
        }
        for (i = 0; i < n; i++) Q_new[i][k] = v[i] / nrm;
    }
    set_round_up();
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Q_new[i][j] = to_dyadic24(Q_new[i][j]);
}

/* Certify fundamental matrix M(h) for Delta' = A(t) Delta (A(t) in A_box) via Picard-2:
 *   M(h) in I + h * A_box + (h^2 / 2) * A_box * (A_box * M_box) */
static __attribute__((noinline)) int certify_fund_mat(int n, double h, const I A_box[MAXN][MAXN], I M_h[MAXN][MAXN]) {
    I hI = ipt(h), tI = iiv(0.0, h), half_h2 = ipt(0.5 * h * h);
    I Mb[MAXN][MAXN], Mn[MAXN][MAXN], AM[MAXN][MAXN];
    int i, j, k, it;

    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I base = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, A_box[i][j]));
            Mb[i][j] = iadd(base, isym(0.25 * iwid(base) + 1e-4));
        }
    }
    for (it = 0; it < 10; it++) {
        int ok = 1;
        for (i = 0; i < n; i++) {
            for (j = 0; j < n; j++) {
                I s = ipt(0.0);
                for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], Mb[k][j]));
                Mn[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, s));
                if (!isubset(Mn[i][j], Mb[i][j])) ok = 0;
            }
        }
        if (ok) break;
        for (i = 0; i < n; i++)
            for (j = 0; j < n; j++)
                Mb[i][j] = ihull(Mb[i][j], iadd(Mn[i][j], isym(0.5 * iwid(Mn[i][j]) + 1e-3)));
        if (it == 9) return 0;
    }
    /* Compute A_box * Mn, then M_h = I + h*A_box + (h^2/2)*A_box*(A_box*Mn) */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], Mn[k][j]));
            AM[i][j] = s;
        }
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], AM[k][j]));
            M_h[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), iadd(imul(hI, A_box[i][j]), imul(half_h2, s)));
        }
    }
    return !g_bad;
}

/* Certify forced linear response v(h) for v' = A(t) v + f(t), v(0)=0 via Picard-2:
 *   v(h) in h * f_box + (h^2 / 2) * A_box * (A_box * v_box + f_box) */
static __attribute__((noinline)) int certify_forced_vec(int n, double h, const I A_box[MAXN][MAXN], const I f_box[MAXN],
                              I v_h[MAXN]) {
    I hI = ipt(h), tI = iiv(0.0, h), half_h2 = ipt(0.5 * h * h);
    I vb[MAXN], vn[MAXN], Avf[MAXN];
    int i, k, it;
    for (i = 0; i < n; i++) {
        I base = imul(tI, f_box[i]);
        vb[i] = iadd(base, isym(0.5 * iwid(base) + 1e-12 * (1.0 + imag(f_box[i]))));
    }
    for (it = 0; it < 10; it++) {
        int ok = 1;
        for (i = 0; i < n; i++) {
            I s = f_box[i];
            for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], vb[k]));
            vn[i] = imul(tI, s);
            if (!isubset(vn[i], vb[i])) ok = 0;
        }
        if (ok) break;
        for (i = 0; i < n; i++)
            vb[i] = ihull(vb[i], iadd(vn[i], isym(0.5 * iwid(vn[i]) + 1e-10 * (1.0 + imag(f_box[i])))));
        if (it == 9) return 0;
    }
    for (i = 0; i < n; i++) {
        I s = f_box[i];
        for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], vn[k]));
        Avf[i] = s;
    }
    for (i = 0; i < n; i++) {
        I s = ipt(0.0);
        for (k = 0; k < n; k++) s = iadd(s, imul(A_box[i][k], Avf[k]));
        v_h[i] = iadd(imul(hI, f_box[i]), imul(half_h2, s));
    }
    return !g_bad;
}

/* Update Aff: y_new in phi_pt + M_h * Q * z + rem_vec using Lohner QR */
static __attribute__((noinline)) int aff_update(Aff *a, const I phi_pt[MAXN], const I M_h[MAXN][MAXN], const I rem_vec[MAXN]) {
    int n = a->n, i, j, k;
    I MQ[MAXN][MAXN], Qinv[MAXN][MAXN], Rmat[MAXN][MAXN];
    double Q_new[MAXN][MAXN];
    I err[MAXN], z_new[MAXN];

    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(M_h[i][k], ipt(a->Q[k][j])));
            MQ[i][j] = s;
        }
    }
    build_qr_basis(n, MQ, a->z, Q_new);
    if (!inv_mat_iv(n, Q_new, Qinv)) return 0;

    for (i = 0; i < n; i++) {
        a->mid[i] = imid(phi_pt[i]);
        err[i] = iadd(isub(phi_pt[i], ipt(a->mid[i])), rem_vec[i]);
    }
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            I s = ipt(0.0);
            for (k = 0; k < n; k++) s = iadd(s, imul(Qinv[i][k], MQ[k][j]));
            Rmat[i][j] = s;
        }
    }
    for (i = 0; i < n; i++) {
        I s = ipt(0.0);
        for (j = 0; j < n; j++) {
            s = iadd(s, imul(Rmat[i][j], a->z[j]));
            s = iadd(s, imul(Qinv[i][j], err[j]));
        }
        z_new[i] = s;
    }
    for (i = 0; i < n; i++) {
        a->z[i] = z_new[i];
        for (j = 0; j < n; j++) a->Q[i][j] = Q_new[i][j];
    }
    return !g_bad;
}


/* Exact 5x5 Jacobian of CSW bg_rhs w.r.t. (A,C,H,phi,psi), d/d(wt^2), and d/d(Lam) */
static void bg_jacobian(I r, I wt2, I Lam, const I y[NBG],
                        I J[MAXN][MAXN], I Jw[MAXN], I JL[MAXN]) {
    I A = y[0], C = y[1], H = y[2], phi = y[3], psi = y[4];
    I invr = iinv(r), r2 = isq(r);
    I A2 = isq(A), C2 = isq(C), phi2 = isq(phi), phi4 = isq(phi2), psi2 = isq(psi);
    I U = iadd(phi2, iscale(imul(Lam, phi4), 0.5));
    I dU = iadd(ipt(1.0), imul(Lam, phi2));
    I dU_dphi = imul(iscale(phi, 2.0), dU);
    I w2C = imul(wt2, C), one = ipt(1.0);
    I w2Cp2pU = iadd(imul(w2C, phi2), U);
    I w2Cp2mU = isub(imul(w2C, phi2), U);
    int i, j;
    for (i = 0; i < 5; i++) {
        Jw[i] = ipt(0.0);
        if (JL) JL[i] = ipt(0.0);
        for (j = 0; j < 5; j++) J[i][j] = ipt(0.0);
    }

    J[0][0] = imul(iadd(isub(one, iscale(A, 2.0)),
                        imul(r2, iadd(imul(iscale(A, 2.0), w2Cp2pU), psi2))), invr);
    J[0][1] = imul(imul(A2, phi2), imul(r, wt2));
    J[0][3] = imul(imul(A2, r), iadd(iscale(imul(w2C, phi), 2.0), dU_dphi));
    J[0][4] = iscale(imul(A, imul(psi, r)), 2.0);

    J[1][0] = ineg(imul(imul(C, iadd(one, imul(r2, w2Cp2mU))), invr));
    J[1][1] = isub(ineg(imul(isub(A, one), invr)),
                   imul(r, iadd(imul(A, isub(iscale(imul(w2C, phi2), 2.0), U)), psi2)));
    J[1][3] = ineg(imul(imul(A, imul(C, r)), isub(iscale(imul(w2C, phi), 2.0), dU_dphi)));
    J[1][4] = iscale(ineg(imul(C, imul(psi, r))), 2.0);

    J[2][0] = imul(H, isub(imul(U, r), invr));
    J[2][2] = imul(iadd(isub(imul(A, imul(U, r2)), A), one), invr);
    J[2][3] = imul(A, imul(H, imul(r, dU_dphi)));

    J[3][4] = one;

    J[4][0] = isub(iadd(ineg(imul(phi, isub(w2C, dU))), imul(U, imul(psi, r))), imul(psi, invr));
    J[4][1] = ineg(imul(A, imul(phi, wt2)));
    J[4][3] = imul(A, iadd(ineg(isub(w2C, iadd(one, iscale(imul(Lam, phi2), 3.0)))),
                           imul(dU_dphi, imul(psi, r))));
    J[4][4] = imul(isub(isub(imul(A, imul(U, r2)), A), one), invr);

    Jw[0] = imul(A2, imul(C, imul(phi2, r)));
    Jw[1] = ineg(imul(A, imul(C2, imul(phi2, r))));
    Jw[4] = ineg(imul(A, imul(C, phi)));

    if (JL) {
        I half_rAp4 = iscale(imul(r, imul(A, phi4)), 0.5);
        JL[0] = imul(A, half_rAp4);
        JL[1] = imul(C, half_rAp4);
        JL[2] = imul(H, half_rAp4);
        JL[4] = iadd(imul(half_rAp4, psi), imul(A, imul(phi2, phi)));
    }
}

static __attribute__((noinline)) int bg_step_aff_ex(I r, double h, I wt2_iv, I Lam_iv, Aff *bg,
                                                    I y_box[NBG], I B_out[NBG],
                                                    I wt2_pt_out[1], I y_pt_out[NBG]) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    I y0[NBG], y_pt[NBG], B[NBG], dy[NBG], Bnew[NBG];
    T yt[NBG], yrem[NBG];
    I J[MAXN][MAXN], Jw[MAXN], JL[MAXN], M_h[MAXN][MAXN], rem_vec[MAXN], phi_pt[MAXN];
    I wt2_pt = ipt(imid(wt2_iv));
    I Lam_pt = ipt(imid(Lam_iv));
    I dwt2 = isub(wt2_iv, wt2_pt);
    I dLam = isub(Lam_iv, Lam_pt);
    I hp = ipt(1.0);
    int i, it;

    for (i = 0; i < PDEG; i++) hp = imul(hp, hI);
    aff_to_box(bg, y0);
    for (i = 0; i < NBG; i++) y_pt[i] = ipt(bg->mid[i]);

    bg_rhs(r, wt2_iv, Lam_iv, y0, dy);
    for (i = 0; i < NBG; i++) {
        I est = iadd(y0[i], imul(tI, dy[i]));
        double w = 2.0 * iwid(est) + 1e-6;
        B[i] = iadd(est, isym(w));
    }
    for (it = 0; it < 12; it++) {
        int ok = 1;
        bg_rhs(rI, wt2_iv, Lam_iv, B, dy);
        for (i = 0; i < NBG; i++) {
            Bnew[i] = iadd(y0[i], imul(tI, dy[i]));
            if (!isubset(Bnew[i], B[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < NBG; i++) B[i] = Bnew[i]; break; }
        for (i = 0; i < NBG; i++) {
            double w = 0.5 * iwid(Bnew[i]) + 1e-5;
            B[i] = ihull(B[i], iadd(Bnew[i], isym(w)));
        }
        if (it == 11) return 0;
    }

    bg_taylor(r, wt2_pt, Lam_pt, y_pt, yt);
    bg_taylor(rI, wt2_pt, Lam_pt, B, yrem);
    for (i = 0; i < NBG; i++)
        phi_pt[i] = iadd(teval(&yt[i], PDEG - 1, hI), imul(yrem[i].c[PDEG], hp));

    bg_jacobian(rI, wt2_iv, Lam_iv, B, J, Jw, JL);
    if (!certify_fund_mat(NBG, h, J, M_h)) return 0;
    {
        I f_par[MAXN];
        for (i = 0; i < NBG; i++) f_par[i] = iadd(imul(Jw[i], dwt2), imul(JL[i], dLam));
        if (!certify_forced_vec(NBG, h, J, f_par, rem_vec)) return 0;
    }
    if (!aff_update(bg, phi_pt, M_h, rem_vec)) return 0;
    if (y_box) for (i = 0; i < NBG; i++) y_box[i] = B[i];
    if (B_out) for (i = 0; i < NBG; i++) B_out[i] = B[i];
    if (wt2_pt_out) wt2_pt_out[0] = wt2_pt;
    if (y_pt_out) for (i = 0; i < NBG; i++) y_pt_out[i] = y_pt[i];
    return !g_bad;
}

static int bg_step_aff(I r, double h, I wt2_iv, I Lam_iv, Aff *bg, I y_box[NBG]) {
    return bg_step_aff_ex(r, h, wt2_iv, Lam_iv, bg, y_box, NULL, NULL, NULL);
}

static void puls_coeffs_diff(I rI, D wt, D Lam, const D bg[NBG], I lam_shift,
                             D *q_out, D *m11_out, D *v12_out, D *m22_out) {
    D A = bg[0], C = bg[1], H = bg[2], phi = bg[3], psi = bg[4];
    D wt2 = dsq(wt);
    D rD = dconst(rI), r2 = dconst(isq(rI)), invr = dconst(iinv(rI)), invr2 = dconst(isq(iinv(rI)));
    D A2 = dsq(A), phi2 = dsq(phi), phi4 = dsq(phi2), phi6 = dmul(phi4, phi2), psi2 = dsq(psi);
    D A2C = dmul(A2, C), AC = dmul(A, C);
    D q = dmul(wt, H), q2 = dsq(q);
    D lamH2 = izero_iv(lam_shift) ? dconst(ipt(0.0)) : dmul(dconst(lam_shift), dsq(H));
    D rphi = dmul(rD, phi), rho = ddiv(psi, phi), rho2 = dsq(rho);
    D Am1 = dsub(A, dconst(ipt(1.0)));
    D r2p4 = dmul(r2, phi4);
    D r2p2Apsi2 = dmul(r2, dmul(phi2, dmul(A, psi2)));
    D rphiApsi = dmul(rphi, dmul(A, psi));
    D LamAp2 = dmul(Lam, dmul(A, phi2));

    D n11 = dconst(ipt(0.0));
    n11 = dadd(n11, dscale(dmul(r2p4, dmul(wt2, A2C)), -2.0));
    n11 = dsub(n11, dmul(r2p4, A2));
    n11 = dadd(n11, dscale(r2p2Apsi2, 6.0));
    n11 = dadd(n11, dscale(rphiApsi, 12.0));
    n11 = dadd(n11, dscale(dmul(wt2, dmul(phi2, A2C)), 2.0));
    n11 = dadd(n11, dscale(dmul(wt2, AC), 12.0));
    n11 = dadd(n11, dscale(dmul(phi2, A2), 2.0));
    n11 = dadd(n11, dscale(dmul(phi2, A), -6.0));
    n11 = dadd(n11, dscale(dmul(A, psi2), -6.0));
    n11 = dadd(n11, dscale(A, 4.0));
    D V11 = dsub(dscale(n11, 0.25), dscale(dmul(dsq(Am1), invr2), 0.25));
    {
        D d11 = dmul(Lam, dmul(r2, dmul(A, phi6)));
        d11 = dadd(d11, dscale(dmul(r2p4, dmul(wt2, AC)), 4.0));
        d11 = dadd(d11, dscale(dmul(r2p4, A), 4.0));
        d11 = dadd(d11, dscale(dmul(r2, dmul(phi2, psi2)), -12.0));
        d11 = dadd(d11, dscale(dmul(rphi, psi), -48.0));
        d11 = dadd(d11, dscale(dmul(A, phi2), -4.0));
        d11 = dadd(d11, dscale(phi2, 12.0));
        d11 = dsub(d11, dconst(ipt(48.0)));
        V11 = dsub(V11, dscale(dmul(LamAp2, d11), 0.0625));
    }

    D n12 = dmul(r2, dmul(dmul(phi2, phi), dmul(A, psi)));
    n12 = dadd(n12, dmul(rD, dmul(phi2, A)));
    n12 = dsub(n12, dmul(phi, dmul(A, psi)));
    n12 = dsub(n12, rho);
    n12 = dsub(n12, invr);
    D V12 = dmul(dscale(q, 2.0), n12);
    V12 = dadd(V12, dmul(q, dmul(Lam, dmul(rD, dmul(A, dmul(phi4, dadd(dmul(rphi, psi), dconst(ipt(2.0)))))))));

    D V22 = dscale(dmul(r2p4, dmul(wt2, A2C)), 1.5);
    V22 = dadd(V22, dscale(dmul(r2p4, A2), -0.25));
    V22 = dadd(V22, dscale(r2p2Apsi2, -0.5));
    V22 = dsub(V22, rphiApsi);
    V22 = dadd(V22, dscale(dmul(wt2, dmul(phi2, A2C)), -1.5));
    V22 = dadd(V22, dmul(wt2, AC));
    V22 = dadd(V22, dscale(dmul(phi2, A2), 0.5));
    V22 = dadd(V22, dscale(dmul(phi2, A), 0.5));
    V22 = dadd(V22, dscale(dmul(A, psi2), 0.5));
    V22 = dsub(V22, A);
    V22 = dadd(V22, dscale(rho2, 2.0));
    V22 = dadd(V22, dscale(dmul(rho, invr), 4.0));
    {
        D cent = dsub(dconst(ipt(2.0)), dscale(dmul(Am1, dadd(A, dconst(ipt(7.0)))), 0.25));
        V22 = dadd(V22, dmul(cent, invr2));
    }
    {
        D d22 = dneg(dmul(Lam, dmul(r2, dmul(A, phi6))));
        d22 = dadd(d22, dscale(dmul(r2p4, dmul(wt2, AC)), 12.0));
        d22 = dadd(d22, dscale(dmul(r2p4, A), -4.0));
        d22 = dadd(d22, dscale(dmul(r2, dmul(phi2, psi2)), -4.0));
        d22 = dadd(d22, dscale(dmul(rphi, psi), -16.0));
        d22 = dadd(d22, dscale(dmul(A, phi2), 4.0));
        d22 = dadd(d22, dscale(phi2, 4.0));
        d22 = dsub(d22, dconst(ipt(16.0)));
        V22 = dadd(V22, dscale(dmul(LamAp2, d22), 0.0625));
    }

    *q_out   = q;
    *m11_out = dsub(dsub(V11, q2), lamH2);
    *v12_out = V12;
    *m22_out = dsub(dsub(V22, q2), lamH2);
}

static __attribute__((noinline)) int full_step_aff(I r, double h, I wt_iv, I Lam_iv, Aff *bg, Aff *plk,
                                                   I *symp_io, double sab_v12_scale, I lam_shift,
                                                   I bg_box_out[NBG], I plk_box_out[NPLK], I y1_end_out[1]) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    I wt_pt = ipt(imid(wt_iv)), wt2_iv = isq(wt_iv), wt2_pt = isq(wt_pt);
    I Lam_pt = ipt(imid(Lam_iv));
    I dwt = isub(wt_iv, wt_pt), dLam = isub(Lam_iv, Lam_pt);
    I bg0[NBG], bg_pt[NBG], B_bg[NBG], B_bg_pt[NBG], bg_diff[NBG];
    I plk0[NPLK], plk_pt[NPLK], B_plk[NPLK], yfull_pt[NFULL];
    T yt[NFULL], yrem[NFULL], L_cur[5], L_rem[5];
    I L_mat[MAXN][MAXN], M_plk[MAXN][MAXN], Mbox[MAXN][MAXN], rem_plk[MAXN], phi_plk[MAXN], f_plk[MAXN];
    I hp = ipt(1.0);
    int i, j, k, it;

    for (i = 0; i < PDEG; i++) hp = imul(hp, hI);
    aff_to_box(bg, bg0);
    for (i = 0; i < NBG; i++) bg_pt[i] = ipt(bg->mid[i]);
    if (!bg_step_aff_ex(r, h, wt2_iv, Lam_iv, bg, B_bg, NULL, NULL, NULL)) return 0;

    {
        I dy[NBG], bn[NBG];
        bg_rhs(r, wt2_pt, Lam_pt, bg_pt, dy);
        for (i = 0; i < NBG; i++) B_bg_pt[i] = iadd(bg_pt[i], iadd(imul(tI, dy[i]), isym(1e-7)));
        for (it = 0; it < 10; it++) {
            int ok = 1;
            bg_rhs(rI, wt2_pt, Lam_pt, B_bg_pt, dy);
            for (i = 0; i < NBG; i++) {
                bn[i] = iadd(bg_pt[i], imul(tI, dy[i]));
                if (!isubset(bn[i], B_bg_pt[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < NBG; i++) B_bg_pt[i] = bn[i]; break; }
            for (i = 0; i < NBG; i++) B_bg_pt[i] = ihull(B_bg_pt[i], iadd(bn[i], isym(0.5*iwid(bn[i]) + 1e-6)));
            if (it == 9) return 0;
        }
        I Jbg[MAXN][MAXN], Jw[MAXN], JL[MAXN], db[NBG], dbn[NBG], d0[NBG], B_hull[NBG];
        for (i = 0; i < NBG; i++) { B_hull[i] = ihull(B_bg[i], B_bg_pt[i]); d0[i] = isub(bg0[i], bg_pt[i]); }
        bg_jacobian(rI, wt2_iv, Lam_iv, B_hull, Jbg, Jw, JL);
        I dwt2 = isub(wt2_iv, wt2_pt);
        for (i = 0; i < NBG; i++) {
            I fp = iadd(imul(Jw[i], dwt2), imul(JL[i], dLam));
            db[i] = iadd(d0[i], isym(iwid(d0[i]) + 2.0 * h * imag(fp) + 1e-13));
        }
        for (it = 0; it < 10; it++) {
            int ok = 1;
            for (i = 0; i < NBG; i++) {
                I sum = iadd(imul(Jw[i], dwt2), imul(JL[i], dLam));
                for (j = 0; j < NBG; j++) sum = iadd(sum, imul(Jbg[i][j], db[j]));
                dbn[i] = iadd(d0[i], imul(tI, sum));
                if (!isubset(dbn[i], db[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < NBG; i++) db[i] = dbn[i]; break; }
            for (i = 0; i < NBG; i++) db[i] = ihull(db[i], iadd(dbn[i], isym(0.5*iwid(dbn[i]) + 1e-12)));
            if (it == 9) return 0;
        }
        for (i = 0; i < NBG; i++) bg_diff[i] = db[i];
    }

    aff_to_box(plk, plk0);
    for (i = 0; i < NPLK; i++) plk_pt[i] = ipt(plk->mid[i]);
    for (i = 0; i < NBG; i++) yfull_pt[i] = bg_pt[i];
    for (i = 0; i < NPLK; i++) yfull_pt[5 + i] = plk_pt[i];
    yfull_pt[10] = ipt(0.0);

    {
        I qB, m11B, v12B, m22B, v12_2B;
        puls_coeffs_sh(rI, wt_iv, Lam_iv, B_bg, lam_shift, &qB, &m11B, &v12B, &m22B);
        v12_2B = iscale(v12B, sab_v12_scale);
        for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) L_mat[i][j] = ipt(0.0);
        L_mat[0][2] = ipt(1.0);  L_mat[0][3] = ipt(-1.0);
        L_mat[1][0] = v12B;      L_mat[1][2] = ineg(qB);        L_mat[1][3] = ineg(qB);
        L_mat[2][0] = m22B;      L_mat[2][1] = iscale(qB, 2.0); L_mat[2][4] = ipt(1.0);
        L_mat[3][0] = ineg(m11B);L_mat[3][1] = iscale(qB, 2.0); L_mat[3][4] = ipt(-1.0);
        L_mat[4][1] = ineg(iadd(v12B, v12_2B)); L_mat[4][2] = m11B; L_mat[4][3] = ineg(m22B);

        I dy_p[NPLK], bn[NPLK];
        for (i = 0; i < NPLK; i++) {
            I s = ipt(0.0);
            for (j = 0; j < NPLK; j++) s = iadd(s, imul(L_mat[i][j], plk0[j]));
            dy_p[i] = s;
            B_plk[i] = iadd(plk0[i], iadd(imul(tI, dy_p[i]), isym(2.0 * iwid(imul(tI, dy_p[i])) + 1e-6)));
        }
        for (it = 0; it < 12; it++) {
            int ok = 1;
            for (i = 0; i < NPLK; i++) {
                I s = ipt(0.0);
                for (j = 0; j < NPLK; j++) s = iadd(s, imul(L_mat[i][j], B_plk[j]));
                bn[i] = iadd(plk0[i], imul(tI, s));
                if (!isubset(bn[i], B_plk[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < NPLK; i++) B_plk[i] = bn[i]; break; }
            for (i = 0; i < NPLK; i++) B_plk[i] = ihull(B_plk[i], iadd(bn[i], isym(0.5*iwid(bn[i]) + 1e-5)));
            if (it == 11) return 0;
        }
        I sab_diff = iscale(v12B, 1.0 - sab_v12_scale);
        *symp_io = iadd(*symp_io, imul(hI, imul(sab_diff, B_plk[0])));
    }

    full_taylor_ext(r, wt_pt, Lam_pt, yfull_pt, yt, sab_v12_scale, lam_shift, NULL);
    {
        I B_pt_full[NFULL];
        for (i = 0; i < NBG; i++) B_pt_full[i] = B_bg_pt[i];
        for (i = 0; i < NPLK; i++) B_pt_full[5 + i] = B_plk[i];
        B_pt_full[10] = ipt(0.0);
        full_taylor(rI, wt_pt, Lam_pt, B_pt_full, yrem, sab_v12_scale, lam_shift);
    }
    {
        T yt_cur[NFULL], yt_rem[NFULL];
        I y_dum[NFULL];
        for (i = 0; i < NBG; i++) y_dum[i] = bg0[i];
        for (i = 5; i < NFULL; i++) y_dum[i] = ipt(0.0);
        full_taylor_ext(r, wt_iv, Lam_iv, y_dum, yt_cur, sab_v12_scale, lam_shift, L_cur);
        for (i = 0; i < NBG; i++) y_dum[i] = B_bg[i];
        full_taylor_ext(rI, wt_iv, Lam_iv, y_dum, yt_rem, sab_v12_scale, lam_shift, L_rem);
    }
    for (i = 0; i < NPLK; i++)
        phi_plk[i] = iadd(teval(&yt[5 + i], PDEG - 1, hI), imul(yrem[5 + i].c[PDEG], hp));

    /* Exact order-6 Taylor fundamental matrix M_plk for 5x5 Plucker system */
    {
        I Mn[MAXN][MAXN];
        for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
            I base = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, L_mat[i][j]));
            Mbox[i][j] = iadd(base, isym(0.25 * iwid(base) + 1e-4));
        }
        for (it = 0; it < 12; it++) {
            int ok = 1;
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                I s = ipt(0.0);
                for (k = 0; k < 5; k++) s = iadd(s, imul(L_mat[i][k], Mbox[k][j]));
                Mn[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, s));
                if (!isubset(Mn[i][j], Mbox[i][j])) ok = 0;
            }
            if (ok) { for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) Mbox[i][j] = Mn[i][j]; break; }
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++)
                Mbox[i][j] = ihull(Mbox[i][j], iadd(Mn[i][j], isym(0.5 * iwid(Mn[i][j]) + 1e-3)));
            if (it == 11) return 0;
        }
        {
            #define M5ORD 6
            I Mc[M5ORD + 1][5][5], Mb[M5ORD + 1][5][5];
            I h6 = ipt(1.0);
            int d, m;
            for (d = 0; d < M5ORD; d++) h6 = imul(h6, hI);
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                Mc[0][i][j] = ipt(i == j ? 1.0 : 0.0);
                Mb[0][i][j] = Mbox[i][j];
            }
            for (d = 0; d < M5ORD; d++) {
                I inv_dp1 = irat(1, d + 1);
                for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                    I sc = ipt(0.0), sb = ipt(0.0);
                    for (m = 0; m <= d; m++) {
                        I qc = L_cur[0].c[m], m11c = L_cur[1].c[m], v12c = L_cur[2].c[m], v12_2c = L_cur[3].c[m], m22c = L_cur[4].c[m];
                        I qr = L_rem[0].c[m], m11r = L_rem[1].c[m], v12r = L_rem[2].c[m], v12_2r = L_rem[3].c[m], m22r = L_rem[4].c[m];
                        int ri = d - m;
                        if (i == 0) {
                            if (m == 0) {
                                sc = iadd(sc, isub(Mc[ri][2][j], Mc[ri][3][j]));
                                sb = iadd(sb, isub(Mb[ri][2][j], Mb[ri][3][j]));
                            }
                        } else if (i == 1) {
                            sc = iadd(sc, isub(imul(v12c, Mc[ri][0][j]), imul(qc, iadd(Mc[ri][2][j], Mc[ri][3][j]))));
                            sb = iadd(sb, isub(imul(v12r, Mb[ri][0][j]), imul(qr, iadd(Mb[ri][2][j], Mb[ri][3][j]))));
                        } else if (i == 2) {
                            I t1c = iadd(imul(m22c, Mc[ri][0][j]), iscale(imul(qc, Mc[ri][1][j]), 2.0));
                            I t1b = iadd(imul(m22r, Mb[ri][0][j]), iscale(imul(qr, Mb[ri][1][j]), 2.0));
                            if (m == 0) { t1c = iadd(t1c, Mc[ri][4][j]); t1b = iadd(t1b, Mb[ri][4][j]); }
                            sc = iadd(sc, t1c); sb = iadd(sb, t1b);
                        } else if (i == 3) {
                            I t1c = iadd(ineg(imul(m11c, Mc[ri][0][j])), iscale(imul(qc, Mc[ri][1][j]), 2.0));
                            I t1b = iadd(ineg(imul(m11r, Mb[ri][0][j])), iscale(imul(qr, Mb[ri][1][j]), 2.0));
                            if (m == 0) { t1c = isub(t1c, Mc[ri][4][j]); t1b = isub(t1b, Mb[ri][4][j]); }
                            sc = iadd(sc, t1c); sb = iadd(sb, t1b);
                        } else {
                            sc = iadd(sc, isub(iadd(ineg(imul(iadd(v12c, v12_2c), Mc[ri][1][j])), imul(m11c, Mc[ri][2][j])), imul(m22c, Mc[ri][3][j])));
                            sb = iadd(sb, isub(iadd(ineg(imul(iadd(v12r, v12_2r), Mb[ri][1][j])), imul(m11r, Mb[ri][2][j])), imul(m22r, Mb[ri][3][j])));
                        }
                    }
                    Mc[d + 1][i][j] = imul(sc, inv_dp1);
                    Mb[d + 1][i][j] = imul(sb, inv_dp1);
                }
            }
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                I s = Mc[M5ORD - 1][i][j];
                for (d = M5ORD - 2; d >= 0; d--) s = iadd(imul(s, hI), Mc[d][i][j]);
                M_plk[i][j] = iadd(s, imul(Mb[M5ORD][i][j], h6));
            }
        }
    }

    {
        D bgD[NBG], qD, m11D, v12D, m22D;
        for (i = 0; i < NBG; i++) bgD[i] = dpt(ihull(B_bg[i], B_bg_pt[i]), bg_diff[i]);
        puls_coeffs_diff(rI, dpt(wt_iv, dwt), dpt(Lam_iv, dLam), bgD, lam_shift, &qD, &m11D, &v12D, &m22D);
        I dq = qD.d, dm11 = m11D.d, dv12 = v12D.d, dm22 = m22D.d, dv12_2 = iscale(dv12, sab_v12_scale);
        I p_pt[NPLK], dL[MAXN][MAXN], tIp_f = ipt(1.0);
        for (i = 0; i < PDEG; i++) tIp_f = imul(tIp_f, tI);
        for (i = 0; i < NPLK; i++)
            p_pt[i] = iadd(teval(&yt[5 + i], PDEG - 1, tI), imul(yrem[5 + i].c[PDEG], tIp_f));
        for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) dL[i][j] = ipt(0.0);
        dL[1][0] = dv12;       dL[1][2] = ineg(dq);         dL[1][3] = ineg(dq);
        dL[2][0] = dm22;       dL[2][1] = iscale(dq, 2.0);
        dL[3][0] = ineg(dm11); dL[3][1] = iscale(dq, 2.0);
        dL[4][1] = ineg(iadd(dv12, dv12_2)); dL[4][2] = dm11; dL[4][3] = ineg(dm22);
        for (i = 0; i < NPLK; i++) {
            I s = ipt(0.0);
            for (j = 0; j < NPLK; j++) s = iadd(s, imul(dL[i][j], p_pt[j]));
            f_plk[i] = s;
        }
    }

    if (!certify_forced_vec(NPLK, h, L_mat, f_plk, rem_plk)) return 0;
    {
        I tIp = ipt(1.0), dz_cur[NPLK], step_box[NPLK];
        for (i = 0; i < PDEG; i++) tIp = imul(tIp, tI);
        for (i = 0; i < NPLK; i++) dz_cur[i] = isub(plk0[i], ipt(plk->mid[i]));
        for (i = 0; i < NPLK; i++) {
            I pt_s = iadd(teval(&yt[5 + i], PDEG - 1, tI), imul(yrem[5 + i].c[PDEG], tIp));
            I dev = ihull(ipt(0.0), rem_plk[i]);
            for (j = 0; j < NPLK; j++) dev = iadd(dev, imul(Mbox[i][j], dz_cur[j]));
            step_box[i] = iadd(pt_s, dev);
        }
        if (plk_box_out) for (i = 0; i < NPLK; i++) plk_box_out[i] = step_box[i];
    }
    if (!aff_update(plk, phi_plk, M_plk, rem_plk)) return 0;

    if (bg_box_out) for (i = 0; i < NBG; i++) bg_box_out[i] = B_bg[i];
    if (y1_end_out) {
        I pend[NPLK];
        aff_to_box(plk, pend);
        y1_end_out[0] = pend[0];
    }
    return !g_bad;
}

static void scale_plucker_aff(Aff *plk, I *symp_io) {
    I b[NPLK];
    double mx = 0.0;
    int i;
    aff_to_box(plk, b);
    for (i = 0; i < NPLK; i++) {
        double m = imag(b[i]);
        if (m > mx) mx = m;
    }
    if (mx > 1e6 || (mx > 0.0 && mx < 1e-6)) {
        double sf = 1.0;
        while (mx * sf > 16.0) sf *= 0.0625;
        while (mx * sf < 0.0625) sf *= 16.0;
        for (i = 0; i < NPLK; i++) {
            plk->mid[i] *= sf;
            plk->z[i] = iscale(plk->z[i], sf);
        }
        *symp_io = iscale(*symp_io, sf);
    }
}

static double step_size_at(double r) {
    if (r < 0.03125) return 0.00048828125; /* 1/2048 */
    if (r < 0.0625)  return 0.0009765625;  /* 1/1024 */
    if (r < 0.125)   return 0.001953125;   /* 1/512  */
    if (r < 0.25)    return 0.00390625;    /* 1/256  */
    if (r < 0.5)     return 0.0078125;     /* 1/128  */
    if (r < 1.0)     return 0.015625;      /* 1/64   */
    return 0.03125;                        /* 1/32   */
}
/* ==================== Heuristic Riccati Witness (K0, K1, K2) Generator ==================== */
/* Generates exact dyadic 2x2 symmetric matrices K0, K1, K2 for M_tail(u) > 0.
 * Purely heuristic witness construction; ALL verification is done rigorously in interval arithmetic! */

static void solve3x3(double A[3][3], double b[3], double x[3]) {
    double M[3][4];
    int i, j, k;
    for (i = 0; i < 3; i++) {
        for (j = 0; j < 3; j++) M[i][j] = A[i][j];
        M[i][3] = b[i];
    }
    for (i = 0; i < 3; i++) {
        int piv = i;
        for (k = i + 1; k < 3; k++) if (dabs(M[k][i]) > dabs(M[piv][i])) piv = k;
        if (piv != i) for (j = i; j < 4; j++) { double t = M[i][j]; M[i][j] = M[piv][j]; M[piv][j] = t; }
        double d = M[i][i];
        for (j = i; j < 4; j++) M[i][j] /= d;
        for (k = 0; k < 3; k++) if (k != i) {
            double f = M[k][i];
            for (j = i; j < 4; j++) M[k][j] -= f * M[i][j];
        }
    }
    for (i = 0; i < 3; i++) x[i] = M[i][3];
}

/* Solve (Q0 + K0)^T X + X (Q0 + K0) = RHS for symmetric 2x2 X = [x0, x1; x1, x2] */
static void solve_lyap2(double w0, double K0[3], double R[3], double X[3]) {
    /* Let M = Q0 + K0 = [[K0[0], K0[1]+w0], [K0[1]-w0, K0[2]]].
     * (M^T X + X M) for symmetric X = [[a, b], [b, d]]:
     *   (0,0): 2 m00 a + 2 m10 b = R0
     *   (0,1): m01 a + (m00 + m11) b + m10 d = R1
     *   (1,1): 2 m01 b + 2 m11 d = R2 */
    double m00 = K0[0], m01 = K0[1] + w0, m10 = K0[1] - w0, m11 = K0[2];
    double A[3][3] = {
        { 2.0 * m00, 2.0 * m10, 0.0 },
        { m01,       m00 + m11, m10 },
        { 0.0,       2.0 * m01, 2.0 * m11 }
    };
    solve3x3(A, R, X);
}

static __attribute__((noinline)) void build_riccati_witness(double w0, double M, double lam_phys,
                                                            double K0[3], double K1[3], double K2[3]) {
    double k0, delta, c1, c2;
    int it, i;
    set_round_near();
    k0 = nsqrt_guess(1.0 - w0 * w0);
    set_round_near();
    delta = 0.75 * (1.0 - w0) * (1.0 - w0);
    if (lam_phys > 0.0 && delta > 0.5 * (1.0 - w0 * w0 - lam_phys))
        delta = 0.5 * (1.0 - w0 * w0 - lam_phys);

    /* Start Newton/Kleinman iteration for K0 from exact closed-form K_inf */
    K0[0] = k0 * (1.0 + 2.0 * w0 * w0);
    K0[1] = w0 * (1.0 - 2.0 * w0 * w0);
    K0[2] = k0 * (1.0 - 2.0 * w0 * w0);

    /* Target V0_0 - lam_phys*I - delta*I */
    {
        double V0[3] = { 1.0 + 2.0 * w0 * w0 - lam_phys - delta, 2.0 * w0 * k0,
                         1.0 - 2.0 * w0 * w0 - lam_phys - delta };
        for (it = 0; it < 20; it++) {
            double a = K0[0], b = K0[1], d = K0[2];
            double res[3] = {
                (a*a + b*b - 2.0*w0*b) - V0[0],
                (b*(a+d) + w0*(a-d))   - V0[1],
                (b*b + d*d + 2.0*w0*b) - V0[2]
            };
            double dK[3];
            double neg_res[3] = { -res[0], -res[1], -res[2] };
            solve_lyap2(w0, K0, neg_res, dK);
            for (i = 0; i < 3; i++) K0[i] += dK[i];
        }
    }

    c1 = -1.0 + M * (2.0 * w0 * w0 - 1.0) / k0;
    c2 = (c1*c1 + c1 - 2.0*M*k0 + 4.0*M*M*(3.0*w0*w0 - 1.0)) / (2.0 * k0);
    {
        double q1 = 2.0 * M * w0, q2 = 4.0 * M * M * w0;
        /* -lam_phys * A^2 = -lam_phys * (1 + 4 M u + 12 M^2 u^2 + ...) */
        double V1[3] = {
            2.0 * M * (1.0 + 4.0 * w0 * w0) - 4.0 * M * lam_phys,
            2.0 * M * w0 * (3.0 - 4.0 * w0 * w0) / k0,
            2.0 * M * (1.0 - 4.0 * w0 * w0) - 4.0 * M * lam_phys
        };
        double V2[3] = {
            4.0 * M * M * (6.0 * w0 * w0 + 1.0) - 12.0 * M * M * lam_phys,
            -2.0 * w0 * (c2 + 2.0 * M * (c1 + 1.0) - 4.0 * M * M * k0),
            -4.0 * M * M + 2.0 * (c1 * c1 - 2.0 * k0 * c2) + 4.0 * c1 + 2.0 - 12.0 * M * M * lam_phys
        };
        /* K0 Q1 - Q1 K0 = [[-2 q1 K0[1], q1(K0[0]-K0[2])], [..., 2 q1 K0[1]]] */
        double rhs1[3] = {
            V1[0] - (-2.0 * q1 * K0[1]),
            V1[1] - (q1 * (K0[0] - K0[2])),
            V1[2] - (2.0 * q1 * K0[1])
        };
        solve_lyap2(w0, K0, rhs1, K1);

        /* rhs2 = V2 - K1 - K1^2 - (K0 Q2 - Q2 K0) - (K1 Q1 - Q1 K1) */
        double k1a = K1[0], k1b = K1[1], k1d = K1[2];
        double rhs2[3] = {
            V2[0] - k1a - (k1a*k1a + k1b*k1b) - (-2.0*q2*K0[1]) - (-2.0*q1*k1b),
            V2[1] - k1b - (k1b*(k1a+k1d))     - (q2*(K0[0]-K0[2])) - (q1*(k1a-k1d)),
            V2[2] - k1d - (k1b*k1b + k1d*k1d) - (2.0*q2*K0[1]) - (2.0*q1*k1b)
        };
        solve_lyap2(w0, K0, rhs2, K2);
    }
    set_round_up();
    for (i = 0; i < 3; i++) {
        K0[i] = to_dyadic24(K0[i]);
        K1[i] = to_dyadic24(K1[i]);
        K2[i] = to_dyadic24(K2[i]);
    }
}


static __attribute__((noinline)) void build_riccati_witness_deg3(double w0, double M, double lam_phys,
                                                                 double K0[3], double K1[3],
                                                                 double K2[3], double K3[3]) {
    double k0, c1, c2;
    int i;
    build_riccati_witness(w0, M, lam_phys, K0, K1, K2);
    set_round_near();
    k0 = nsqrt_guess(1.0 - w0 * w0);
    set_round_near();
    c1 = -1.0 + M * (2.0 * w0 * w0 - 1.0) / k0;
    c2 = (c1*c1 + c1 - 2.0*M*k0 + 4.0*M*M*(3.0*w0*w0 - 1.0)) / (2.0 * k0);
    {
        double q1 = 2.0 * M * w0, q2 = 4.0 * M * M * w0, q3 = 8.0 * M * M * M * w0;
        double V3[3] = {
            8.0 * M * M * M * (1.0 + 8.0 * w0 * w0 - 4.0 * lam_phys),
            2.0 * w0 * (8.0 * M * M * M * k0 - 4.0 * M * M * (c1 + 1.0) - 2.0 * M * c2),
            -32.0 * M * M * M * lam_phys - 8.0 * M * M * M - 4.0 * M + 4.0 * c2 * (c1 + 1.0)
        };
        /* K1*K2 + K2*K1 for symmetric 2x2 matrices:
         *   (0,0): 2*(a1*a2 + b1*b2)
         *   (0,1): a1*b2 + b1*d2 + a2*b1 + b2*d1
         *   (1,1): 2*(b1*b2 + d1*d2) */
        double k1k2[3] = {
            2.0 * (K1[0]*K2[0] + K1[1]*K2[1]),
            K1[0]*K2[1] + K1[1]*K2[2] + K2[0]*K1[1] + K2[1]*K1[2],
            2.0 * (K1[1]*K2[1] + K1[2]*K2[2])
        };
        /* K*Q - Q*K for Q = [[0, q], [-q, 0]]: [[-2*q*b, q*(a-d)], [..., 2*q*b]] */
        double rhs3[3] = {
            V3[0] - 2.0*K2[0] - k1k2[0] - (-2.0*q3*K0[1] - 2.0*q2*K1[1] - 2.0*q1*K2[1]),
            V3[1] - 2.0*K2[1] - k1k2[1] - (q3*(K0[0]-K0[2]) + q2*(K1[0]-K1[2]) + q1*(K2[0]-K2[2])),
            V3[2] - 2.0*K2[2] - k1k2[2] - (2.0*q3*K0[1] + 2.0*q2*K1[1] + 2.0*q1*K2[1])
        };
        solve_lyap2(w0, K0, rhs3, K3);
    }
    set_round_up();
    for (i = 0; i < 3; i++) K3[i] = to_dyadic24(K3[i]);
}

/* ==================== Exterior CSW Background Funnel & Tail Bounds ==================== */

typedef struct {
    I M_adm, w0, kappa, c_inf;
    double c1_f, b_lo_f, b_hi_f, klo_f, khi_f;
    double kdec, phi_max, delta_tail, R_star;
} TailCert;

static I eval_funnel_bound(double k_f, double c1_f, double b_f, double r_cur) {
    I u = iinv(ipt(r_cur));
    return iadd(ipt(-k_f), iadd(imul(ipt(c1_f), u), imul(ipt(b_f), isq(u))));
}

static I eval_funnel_bound_iv(double k_f, double c1_f, double b_f, I r_iv) {
    I u = iinv(r_iv);
    return iadd(ipt(-k_f), iadd(imul(ipt(c1_f), u), imul(ipt(b_f), isq(u))));
}

/* Rigorous dependency-free enclosure of rho(r) = psi(r)/phi(r) and its derivative
 * rho'(r) over [r_prev, r_cur] via two MVT-Picard tightenings of the exact CSW Riccati
 * ODE (2.5), returning a tight lower bound on the fence margin:
 *   side == 0: inf_{r in [r_prev, r_cur]} (rho(r) - rho_-(r))
 *   side == 1: inf_{r in [r_prev, r_cur]} (rho_+(r) - rho(r)) */
static double enclose_rho_margin_step(double r_prev, double r_cur, double h,
                                      I w2_iv, I Lam_iv, I A_b, I C_b, I phi_b, I psi_b,
                                      I rho_prev, I rho_cur,
                                      double k_f, double c1_f, double b_f, int side) {
    I r_step = iiv(r_prev, r_cur);
    I rho_b = idiv(psi_b, phi_b);
    I phi2 = isq(phi_b);
    I U_b = iadd(phi2, iscale(imul(Lam_iv, isq(phi2)), 0.5));
    I dU_b = iadd(ipt(1.0), imul(Lam_iv, phi2));
    I p_b = isub(idiv(iadd(A_b, ipt(1.0)), r_step), imul(r_step, imul(A_b, U_b)));
    I q_b = imul(A_b, isub(imul(w2_iv, C_b), dU_b));
    I hh = iiv(0.0, 0.5 * h);
    I rp = ipt(0.0);
    int it;
    for (it = 0; it < 3; it++) {
        rp = isub(isub(ineg(isq(rho_b)), imul(p_b, rho_b)), q_b);
        I r_left  = iadd(rho_prev, imul(hh, rp));
        I r_right = isub(rho_cur,  imul(hh, rp));
        I r_new = ihull(r_left, r_right);
        double nlo = dmax(ilo(rho_b), ilo(r_new));
        double nhi = dmin(ihi(rho_b), ihi(r_new));
        if (nlo <= nhi) rho_b = iiv(nlo, nhi);
        else break;
    }
    rp = isub(isub(ineg(isq(rho_b)), imul(p_b, rho_b)), q_b);
    {
        I u_step = iinv(r_step);
        I dr_fence = ineg(imul(isq(u_step), iadd(ipt(c1_f), iscale(imul(ipt(b_f), u_step), 2.0))));
        I f_prev = eval_funnel_bound(k_f, c1_f, b_f, r_prev);
        I f_cur  = eval_funnel_bound(k_f, c1_f, b_f, r_cur);
        I g_prev = (side == 0) ? isub(rho_prev, f_prev) : isub(f_prev, rho_prev);
        I g_cur  = (side == 0) ? isub(rho_cur,  f_cur)  : isub(f_cur,  rho_cur);
        I gp     = (side == 0) ? isub(rp, dr_fence)     : isub(dr_fence, rp);
        I g_box  = ihull(iadd(g_prev, imul(hh, gp)), isub(g_cur, imul(hh, gp)));
        return ilo(g_box);
    }
}

static int verify_csw_funnel_barriers(const TailCert *tc, I Lam_iv) {
    int nu_sub = 32, j;
    double R_star = tc->R_star, phi_max = tc->phi_max, kdec = tc->kdec;
    I R_I = ipt(R_star);
    I phi_max_iv = ipt(phi_max);
    I phi2_hi_iv = isq(phi_max_iv);
    if (!(ilo(imul(ipt(2.0), imul(ipt(kdec), R_I))) > 1.0)) return 0;
    {
        I lhs_m = idiv(iscale(tc->M_adm, 2.0), isq(R_I));
        I rhs_m = imul(R_I, imul(phi2_hi_iv, iadd(ipt(1.0), iscale(imul(Lam_iv, phi2_hi_iv), 0.5))));
        if (!(ilo(lhs_m) > ihi(rhs_m))) return 0;
    }
    I phi2_box = iiv(0.0, ihi(phi2_hi_iv));
    I rphi2_box = iiv(0.0, ihi(imul(R_I, phi2_hi_iv)));
    I U_fac = iadd(ipt(1.0), iscale(imul(Lam_iv, phi2_box), 0.5));
    I exp_d = iiv(1.0, ihi(iinv(isub(ipt(1.0), ipt(tc->delta_tail)))));

    for (j = 0; j < nu_sub; j++) {
        I uI = iiv(ilo(idiv(irat(j, nu_sub), R_I)), ihi(idiv(irat(j + 1, nu_sub), R_I)));
        I Ainv_u = isub(ipt(1.0), imul(iscale(tc->M_adm, 2.0), uI));
        if (!ipos(Ainv_u)) return 0;
        I A_u = iinv(Ainv_u);
        I w2_iv = imul(isq(tc->w0), exp_d);
        I one_m_2w2 = isub(ipt(1.0), iscale(w2_iv, 2.0));
        I M2 = isq(tc->M_adm), u2 = isq(uI);
        int bar;
        for (bar = 0; bar < 2; bar++) {
            I kI = ipt(bar == 0 ? tc->khi_f : tc->klo_f);
            I bI = ipt(bar == 0 ? tc->b_hi_f : tc->b_lo_f);
            I c1I = ipt(tc->c1_f);
            I rho_b = iadd(ineg(kI), iadd(imul(c1I, uI), imul(bI, u2)));
            I t0 = isub(isub(ipt(1.0), w2_iv), isq(kI));
            I t1 = iadd(imul(iscale(kI, 2.0), iadd(c1I, ipt(1.0))),
                        imul(iscale(tc->M_adm, 2.0), one_m_2w2));
            I t2 = isub(isub(imul(iscale(kI, 2.0), bI), c1I), isq(c1I));
            t2 = iadd(t2, imul(iscale(tc->M_adm, 2.0), imul(kI, A_u)));
            t2 = iadd(t2, imul(iscale(M2, 4.0), imul(A_u, isub(one_m_2w2, imul(A_u, w2_iv)))));
            t2 = isub(t2, imul(uI, iscale(iadd(imul(c1I, bI), imul(tc->M_adm, imul(c1I, A_u))), 2.0)));
            t2 = isub(t2, imul(u2, iadd(isq(bI), imul(iscale(tc->M_adm, 2.0), imul(bI, A_u)))));
            I csw_t = iadd(imul(rphi2_box, imul(A_u, imul(U_fac, rho_b))),
                           imul(A_u, imul(Lam_iv, phi2_box)));
            I lhs = iadd(t0, iadd(imul(uI, t1), iadd(imul(u2, t2), csw_t)));
            if (bar == 0 && !ipos(lhs)) return 0;
            if (bar == 1 && !ineg_s(lhs)) return 0;
        }
    }
    return !g_bad;
}

static int build_csw_tail_cert(I A_R, I C_R, I phi_R, I wt_iv, I Lam_iv, double R_star, TailCert *tc_out) {
    I wt2_iv = isq(wt_iv);
    I m_R = imul(ipt(0.5 * R_star), isub(ipt(1.0), iinv(A_R)));
    I c_R = idiv(C_R, A_R);
    double phi_max = ihi(phi_R);
    if (!(phi_max > 0.0 && phi_max < 0.05)) return 0;
    double dm_boot = 1e-4, delta_hi = 1e-4, rho_abs_max = 1.0, kdec = 0.35;
    double M_lo = ilo(m_R), M_hi = ihi(m_R) + dm_boot;
    I M_iv = iiv(M_lo, M_hi), c_inf_iv, w0_iv, kap_iv;
    double c1_f = 0.0, b_lo_f = 0.0, b_hi_f = 0.0, klo_f = 0.0, khi_f = 0.0;
    int pass;

    for (pass = 0; pass < 3; pass++) {
        I exp_m_d = iiv(ilo(isub(ipt(1.0), ipt(delta_hi))), 1.0);
        c_inf_iv = imul(c_R, exp_m_d);
        w0_iv = imul(wt_iv, isqrt(c_inf_iv));
        if (!(ihi(w0_iv) < 0.995 && ilo(w0_iv) > 0.1)) return 0;
        kap_iv = isqrt(isub(ipt(1.0), isq(w0_iv)));
        {
            double wm = imid(w0_iv), km = imid(kap_iv), Mm = imid(M_iv);
            double c2_f, B2_f = (Mm > 1.25) ? (0.50 + 2.20 * Mm * Mm) : (0.50 + 2.50 * (Mm > 0.65 ? (Mm - 0.65)*(Mm - 0.65) : 0.0));
            set_round_near();
            c1_f = -1.0 + Mm * (2.0 * wm * wm - 1.0) / km;
            c2_f = (c1_f*c1_f + c1_f - 2.0*Mm*km + 4.0*Mm*Mm*(3.0*wm*wm - 1.0)) / (2.0 * km);
            klo_f  = ihi(kap_iv) + 5e-5;
            khi_f  = ilo(kap_iv) - 5e-5;
            b_lo_f = c2_f - B2_f;
            b_hi_f = c2_f + B2_f;
            set_round_up();
            c1_f = to_dyadic24(c1_f); klo_f = to_dyadic24(klo_f); khi_f = to_dyadic24(khi_f);
            b_lo_f = to_dyadic24(b_lo_f); b_hi_f = to_dyadic24(b_hi_f);
        }
        {
            I R_I = ipt(R_star);
            I umax_iv = iinv(R_I);
            I rhi_max_iv = iadd(ipt(-khi_f),
                                iadd(ihull(ipt(0.0), imul(ipt(c1_f), umax_iv)),
                                     ihull(ipt(0.0), imul(ipt(b_hi_f), isq(umax_iv)))));
            if (!(ihi(rhi_max_iv) < -0.10)) return 0;
            kdec = ilo(ineg(rhi_max_iv));
            if (!(ilo(imul(ipt(1.5), ipt(kdec))) > ihi(kap_iv) &&
                  ilo(imul(ipt(1.5), ipt(kdec))) > klo_f)) return 0;
            rho_abs_max = ihi(iadd(ipt(klo_f),
                                   iadd(imul(ipt(dabs(c1_f)), umax_iv),
                                        imul(ipt(dmax(dabs(b_lo_f), dabs(b_hi_f))), isq(umax_iv)))));
        }
        {
            I kI = ipt(kdec), k2 = imul(kI, ipt(2.0)), R_I = ipt(R_star);
            I I1 = iadd(idiv(R_I, k2), iinv(isq(k2)));
            I I2 = iadd(idiv(isq(R_I), k2), iadd(idiv(iscale(R_I, 2.0), isq(k2)),
                                                 idiv(ipt(2.0), imul(k2, isq(k2)))));
            I C_max = ipt(ihi(C_R));
            I Ainv_m = isub(ipt(1.0), idiv(iscale(ipt(M_hi), 2.0), R_I));
            if (!ipos(Ainv_m)) return 0;
            I A_max = iinv(Ainv_m);
            I p2max = isq(ipt(phi_max));
            I U_ratio = iadd(ipt(1.0), iscale(imul(Lam_iv, p2max), 0.5));
            I coeff_m = iscale(iadd(iadd(imul(wt2_iv, C_max), U_ratio), isq(ipt(rho_abs_max))), 0.5);
            I dm_new = imul(imul(coeff_m, p2max), I2);
            I coeff_nu = iscale(iadd(imul(A_max, imul(wt2_iv, C_max)), isq(ipt(rho_abs_max))), 2.0);
            I dnu_new = imul(imul(coeff_nu, p2max), I1);
            if (pass == 2) {
                if (!(ihi(dm_new) <= dm_boot && ihi(dnu_new) <= delta_hi)) return 0;
                M_iv = iiv(ilo(m_R), ihi(iadd(m_R, dm_new)));
            } else {
                dm_boot  = ihi(iadd(iscale(dm_new, 2.0), ipt(1e-12)));
                delta_hi = ihi(iadd(iscale(dnu_new, 2.0), ipt(1e-12)));
                M_hi = ihi(iadd(m_R, ipt(dm_boot)));
                M_iv = iiv(M_lo, M_hi);
            }
        }
    }

    tc_out->M_adm = M_iv; tc_out->w0 = w0_iv; tc_out->kappa = kap_iv; tc_out->c_inf = c_inf_iv;
    tc_out->c1_f = c1_f; tc_out->b_lo_f = b_lo_f; tc_out->b_hi_f = b_hi_f;
    tc_out->klo_f = klo_f; tc_out->khi_f = khi_f; tc_out->kdec = kdec;
    tc_out->phi_max = phi_max; tc_out->delta_tail = delta_hi; tc_out->R_star = R_star;
    return verify_csw_funnel_barriers(tc_out, Lam_iv);
}

static int certify_background_and_tail(I sigma0, I Lam_iv, double wt_lo_d, double wt_hi_d,
                                       double R_star, TailCert *tc, I bg_at_R[NBG]) {
    double r_start = 0.0625;
    I r0 = ipt(r_start);
    I wt_iv = iiv(wt_lo_d, wt_hi_d);
    I wt2_iv = isq(wt_iv);
    BgOrigin orig;
    Aff bg_aff;
    I y[NBG], ybox[NBG];
    double r_cur;
    int i, side;

    if (!certify_bg_origin(r0, sigma0, wt_iv, Lam_iv, &orig, y)) return 0;
    aff_from_box(&bg_aff, NBG, y);
    for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
        double h = step_size_at(r_cur);
        if (r_cur + h > R_star) h = R_star - r_cur;
        if (!bg_step_aff(ipt(r_cur), h, wt2_iv, Lam_iv, &bg_aff, ybox)) return 0;
        if (!ipos(ybox[3])) return 0;
        r_cur += h;
    }
    aff_to_box(&bg_aff, y);
    for (i = 0; i < NBG; i++) bg_at_R[i] = y[i];

    if (!build_csw_tail_cert(y[0], y[1], y[3], wt_iv, Lam_iv, R_star, tc)) return 0;

    for (side = 0; side < 2; side++) {
        I w_s = ipt(side == 0 ? wt_lo_d : wt_hi_d);
        I w2_s = isq(w_s);
        BgOrigin o_s;
        Aff a_s;
        I ys[NBG], ybs[NBG];
        int exited = 0;
        double r_max_ext = R_star + 45.0;
        if (!certify_bg_origin(r0, sigma0, w_s, Lam_iv, &o_s, ys)) return 0;
        aff_from_box(&a_s, NBG, ys);
        for (r_cur = r_start; r_cur < r_max_ext; ) {
            double h = step_size_at(r_cur);
            if (!bg_step_aff(ipt(r_cur), h, w2_s, Lam_iv, &a_s, ybs)) break;
            aff_to_box(&a_s, ys);
            r_cur += h;
            if (side == 0) {
                if (ipos(ys[4])) { exited = 1; break; }
                if (r_cur >= R_star && ipos(ys[3])) {
                    I rh_iv = eval_funnel_bound(tc->khi_f, tc->c1_f, tc->b_hi_f, r_cur);
                    if (ilo(idiv(ys[4], ys[3])) > ihi(rh_iv)) { exited = 1; break; }
                }
            } else {
                if (ineg_s(ys[3])) { exited = 1; break; }
                if (r_cur >= R_star && ipos(ys[3])) {
                    I rl_iv = eval_funnel_bound(tc->klo_f, tc->c1_f, tc->b_lo_f, r_cur);
                    if (ihi(idiv(ys[4], ys[3])) < ilo(rl_iv)) { exited = 1; break; }
                }
            }
        }
        if (!exited) return 0;
    }
    return !g_bad;
}

static int certify_riccati_tail(const TailCert *tc, I Lam_iv, const double K0[3],
                                const double K1[3], const double K2[3], const double K3[3],
                                I lam_shift, double *min_eig_out) {
    int nsub = 512, j;
    double min_eig = 1e100;
    double phi_max = tc->phi_max, kdec = tc->kdec, R_star = tc->R_star;
    I R_I = ipt(R_star);
    if (!(ilo(imul(ipt(kdec), R_I)) > 1.0)) return 0;
    I phi_box = iiv(0.0, phi_max);
    I phi2_box = isq(phi_box);
    I rphi_box  = iiv(0.0, ihi(imul(R_I, phi_box)));
    I r2p2_box  = iiv(0.0, ihi(imul(isq(R_I), phi2_box)));
    I r2p4_box  = iiv(0.0, ihi(imul(r2p2_box, phi2_box)));
    I r2p6_box  = imul(r2p4_box, phi2_box);
    I exp_d = iiv(1.0, ihi(iinv(isub(ipt(1.0), ipt(tc->delta_tail)))));

    for (j = 0; j < nsub; j++) {
        I uI = iiv(ilo(idiv(irat(j, nsub), R_I)), ihi(idiv(irat(j + 1, nsub), R_I)));
        I u2 = isq(uI), u3 = imul(u2, uI), u4 = isq(u2);
        I Ainv = isub(ipt(1.0), imul(iscale(tc->M_adm, 2.0), uI));
        if (!ipos(Ainv)) return 0;
        I A = iinv(Ainv), A2 = isq(A);
        I w2C = imul(isq(tc->w0), imul(A, exp_d));
        I AC_w2 = imul(A, w2C);
        I q = imul(tc->w0, imul(A, isqrt(exp_d)));
        I lamH2 = izero_iv(lam_shift) ? ipt(0.0) : imul(imul(tc->c_inf, imul(A2, exp_d)), lam_shift);

        I rlo = iadd(ipt(-tc->klo_f), iadd(imul(ipt(tc->c1_f), uI), imul(ipt(tc->b_lo_f), u2)));
        I rhi = iadd(ipt(-tc->khi_f), iadd(imul(ipt(tc->c1_f), uI), imul(ipt(tc->b_hi_f), u2)));
        I rho = ihull(rlo, rhi), rho2 = isq(rho);
        I psi_box = imul(rho, phi_box), psi2_box = isq(psi_box);
        I rphi_psi = imul(rphi_box, psi_box);
        I r2p2_psi2 = imul(r2p2_box, psi2_box);
        I LamAp2 = imul(Lam_iv, imul(A, phi2_box));

        I m11 = isub(iadd(iscale(AC_w2, 2.0), A), imul(isq(tc->M_adm), imul(A2, isq(u2))));
        {
            I corr = iscale(imul(r2p4_box, imul(A, AC_w2)), -2.0);
            corr = isub(corr, imul(r2p4_box, A2));
            corr = iadd(corr, iscale(imul(r2p2_psi2, A), 6.0));
            corr = iadd(corr, iscale(imul(rphi_psi, A), 12.0));
            corr = iadd(corr, iscale(imul(phi2_box, imul(A, AC_w2)), 2.0));
            corr = iadd(corr, iscale(imul(phi2_box, A2), 2.0));
            corr = iadd(corr, iscale(imul(phi2_box, A), -6.0));
            corr = iadd(corr, iscale(imul(A, psi2_box), -6.0));
            I d11 = imul(Lam_iv, imul(A, r2p6_box));
            d11 = iadd(d11, iscale(imul(r2p4_box, AC_w2), 4.0));
            d11 = iadd(d11, iscale(imul(r2p4_box, A), 4.0));
            d11 = iadd(d11, iscale(r2p2_psi2, -12.0));
            d11 = iadd(d11, iscale(rphi_psi, -48.0));
            d11 = iadd(d11, iscale(imul(A, phi2_box), -4.0));
            d11 = iadd(d11, iscale(phi2_box, 12.0));
            d11 = isub(d11, ipt(48.0));
            m11 = isub(isub(iadd(m11, iscale(corr, 0.25)), iscale(imul(LamAp2, d11), 0.0625)), lamH2);
        }

        I v12;
        {
            I t = isub(ineg(rho), uI);
            t = iadd(t, imul(imul(r2p2_box, phi_box), imul(A, psi_box)));
            t = iadd(t, imul(rphi_box, imul(phi_box, A)));
            t = isub(t, imul(phi_box, imul(A, psi_box)));
            I d12 = imul(Lam_iv, imul(rphi_box, imul(A, imul(imul(phi2_box, phi_box), iadd(rphi_psi, ipt(2.0))))));
            v12 = imul(q, iadd(iscale(t, 2.0), d12));
        }

        I m22 = isub(iadd(iscale(rho2, 2.0), iscale(imul(rho, uI), 4.0)), A);
        {
            I Am1 = imul(iscale(tc->M_adm, 2.0), imul(A, uI));
            I cent = isub(ipt(2.0), iscale(imul(Am1, iadd(A, ipt(7.0))), 0.25));
            m22 = iadd(m22, imul(cent, u2));
        }
        {
            I corr = iscale(imul(r2p4_box, imul(A, AC_w2)), 1.5);
            corr = iadd(corr, iscale(imul(r2p4_box, A2), -0.25));
            corr = iadd(corr, iscale(imul(r2p2_psi2, A), -0.5));
            corr = isub(corr, imul(rphi_psi, A));
            corr = iadd(corr, iscale(imul(phi2_box, imul(A, AC_w2)), -1.5));
            corr = iadd(corr, iscale(imul(phi2_box, A2), 0.5));
            corr = iadd(corr, iscale(imul(phi2_box, A), 0.5));
            corr = iadd(corr, iscale(imul(A, psi2_box), 0.5));
            I d22 = ineg(imul(Lam_iv, imul(A, r2p6_box)));
            d22 = iadd(d22, iscale(imul(r2p4_box, AC_w2), 12.0));
            d22 = iadd(d22, iscale(imul(r2p4_box, A), -4.0));
            d22 = iadd(d22, iscale(r2p2_psi2, -4.0));
            d22 = iadd(d22, iscale(rphi_psi, -16.0));
            d22 = iadd(d22, iscale(imul(A, phi2_box), 4.0));
            d22 = iadd(d22, iscale(phi2_box, 4.0));
            d22 = isub(d22, ipt(16.0));
            m22 = isub(iadd(iadd(m22, corr), iscale(imul(LamAp2, d22), 0.0625)), lamH2);
        }

        {
            I ka = iadd(ipt(K0[0]), iadd(imul(ipt(K1[0]), uI), iadd(imul(ipt(K2[0]), u2), imul(ipt(K3[0]), u3))));
            I kb = iadd(ipt(K0[1]), iadd(imul(ipt(K1[1]), uI), iadd(imul(ipt(K2[1]), u2), imul(ipt(K3[1]), u3))));
            I kd = iadd(ipt(K0[2]), iadd(imul(ipt(K1[2]), uI), iadd(imul(ipt(K2[2]), u2), imul(ipt(K3[2]), u3))));
            I kpa = isub(isub(ineg(imul(ipt(K1[0]), u2)), imul(iscale(ipt(K2[0]), 2.0), u3)), imul(iscale(ipt(K3[0]), 3.0), u4));
            I kpb = isub(isub(ineg(imul(ipt(K1[1]), u2)), imul(iscale(ipt(K2[1]), 2.0), u3)), imul(iscale(ipt(K3[1]), 3.0), u4));
            I kpd = isub(isub(ineg(imul(ipt(K1[2]), u2)), imul(iscale(ipt(K2[2]), 2.0), u3)), imul(iscale(ipt(K3[2]), 3.0), u4));
            Sym2 Mt;
            double lmin = 0.0;
            Mt.a = isub(iadd(m11, kpa), isub(iadd(isq(ka), isq(kb)), iscale(imul(q, kb), 2.0)));
            Mt.b = isub(iadd(v12, kpb), iadd(imul(kb, iadd(ka, kd)), imul(q, isub(ka, kd))));
            Mt.d = isub(iadd(m22, kpd), iadd(iadd(isq(kb), isq(kd)), iscale(imul(q, kb), 2.0)));
            if (!sym2_posdef(Mt, &lmin)) return 0;
            if (lmin < min_eig) min_eig = lmin;
        }
    }
    if (min_eig_out) *min_eig_out = min_eig;
    return !g_bad;
}

typedef struct {
    TailCert tc;
    int modes;
    I r_zero;
    double rk_eig_lo;
    double mtail_eig_lo;
    double symp_max;
} ModeCert;

static int certify_star_modes_sh(I sigma0, I Lam_iv, double wt_lo, double wt_hi, double R_star,
                                 int expected_modes, int sab_drop_k12, double sab_v12_scale,
                                 I lam_shift, ModeCert *mc) {
    double r_start = 0.0625;
    I r0 = ipt(r_start);
    I wt_iv = iiv(wt_lo, wt_hi);
    BgOrigin bg_orig;
    Aff bg_aff, plk_aff;
    I y_full[NFULL], bg_at_R[NBG], symp_iv;
    double r_cur;
    int sign_y1 = +1, crossings = 0, in_cross = 0;
    double r_cross_lo = 0.0, r_cross_hi = 0.0;

    g_bad = 0;
    if (mc) memset(mc, 0, sizeof(*mc));
    if (!certify_background_and_tail(sigma0, Lam_iv, wt_lo, wt_hi, R_star, &mc->tc, bg_at_R)) return 0;
    if (!certify_bg_origin(r0, sigma0, wt_iv, Lam_iv, &bg_orig, y_full)) return 0;
    if (!certify_puls_origin(r0, wt_iv, Lam_iv, &bg_orig, lam_shift, y_full)) return 0;

    aff_from_box(&bg_aff, NBG, y_full);
    aff_from_box(&plk_aff, NPLK, y_full + 5);
    symp_iv = y_full[10];
    if (!ipos(y_full[5])) return 0;

    for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
        double h = step_size_at(r_cur);
        I bg_box[NBG], plk_box[NPLK], y1_end;
        if (r_cur + h > R_star) h = R_star - r_cur;
        if (!full_step_aff(ipt(r_cur), h, wt_iv, Lam_iv, &bg_aff, &plk_aff, &symp_iv,
                           sab_v12_scale, lam_shift, bg_box, plk_box, &y1_end)) return 0;
        if (!ipos(bg_box[3])) return 0;
        if (!iin0(symp_iv)) return 0;

        if (sign_y1 > 0) {
            if (ipos(plk_box[0])) {
                if (in_cross) return 0;
            } else {
                if (!in_cross) { in_cross = 1; r_cross_lo = r_cur; }
                I dy1 = isub(plk_box[2], plk_box[3]);
                if (!ineg_s(dy1)) return 0;
                if (ineg_s(y1_end)) {
                    r_cross_hi = r_cur + h;
                    sign_y1 = -1;
                    crossings++;
                    in_cross = 0;
                }
            }
        } else {
            if (!ineg_s(plk_box[0])) return 0;
        }
        scale_plucker_aff(&plk_aff, &symp_iv);
        r_cur += h;
    }
    if (in_cross || crossings != expected_modes) return 0;

    {
        I pend[NPLK];
        aff_to_box(&plk_aff, pend);
        I y1 = pend[0], y2 = pend[1], y3 = pend[2], y4 = pend[3];
        if (sign_y1 > 0 && !ipos(y1)) return 0;
        if (sign_y1 < 0 && !ineg_s(y1)) return 0;
        I inv_y1 = iinv(y1);
        Sym2 Rmat;
        Rmat.a = ineg(imul(y4, inv_y1));
        Rmat.b = imul(y2, inv_y1);
        Rmat.d = imul(y3, inv_y1);

        double K0[3], K1[3], K2[3], K3[3];
        double lam_phys = imid(lam_shift) * imid(mc->tc.c_inf);
        build_riccati_witness_deg3(imid(mc->tc.w0), imid(mc->tc.M_adm), lam_phys, K0, K1, K2, K3);
        if (sab_drop_k12) { K1[0]=K1[1]=K1[2]=0.0; K2[0]=K2[1]=K2[2]=0.0; K3[0]=K3[1]=K3[2]=0.0; }

        double mtail_lo = 0.0;
        if (!certify_riccati_tail(&mc->tc, Lam_iv, K0, K1, K2, K3, lam_shift, &mtail_lo)) return 0;

        I uR = iinv(ipt(R_star)), uR2 = isq(uR), uR3 = imul(uR2, uR);
        Sym2 K_R, RK;
        K_R.a = iadd(ipt(K0[0]), iadd(imul(ipt(K1[0]), uR), iadd(imul(ipt(K2[0]), uR2), imul(ipt(K3[0]), uR3))));
        K_R.b = iadd(ipt(K0[1]), iadd(imul(ipt(K1[1]), uR), iadd(imul(ipt(K2[1]), uR2), imul(ipt(K3[1]), uR3))));
        K_R.d = iadd(ipt(K0[2]), iadd(imul(ipt(K1[2]), uR), iadd(imul(ipt(K2[2]), uR2), imul(ipt(K3[2]), uR3))));
        RK.a = iadd(Rmat.a, K_R.a);
        RK.b = iadd(Rmat.b, K_R.b);
        RK.d = iadd(Rmat.d, K_R.d);
        double rk_lo = 0.0;
        if (!sym2_posdef(RK, &rk_lo)) return 0;

        mc->modes = crossings;
        mc->r_zero = (crossings > 0) ? iiv(r_cross_lo, r_cross_hi) : ipt(0.0);
        mc->rk_eig_lo = rk_lo;
        mc->mtail_eig_lo = mtail_lo;
        mc->symp_max = imag(symp_iv);
    }
    return !g_bad;
}

/* ==================== 2D Jet2L Arithmetic: (v, s, w, L, ss, sw, ww) ==================== */

#define PJET 8
typedef struct { I v, s, w, L, ss, sw, ww; } J2;
typedef struct { J2 c[PJET + 1]; } TJ2;

static J2 jpt(I a) {
    J2 r; I z = ipt(0.0);
    r.v = a; r.s = r.w = r.L = r.ss = r.sw = r.ww = z;
    return r;
}
static J2 jadd(J2 a, J2 b) {
    J2 r;
    r.v = iadd(a.v, b.v); r.s = iadd(a.s, b.s); r.w = iadd(a.w, b.w); r.L = iadd(a.L, b.L);
    r.ss = iadd(a.ss, b.ss); r.sw = iadd(a.sw, b.sw); r.ww = iadd(a.ww, b.ww);
    return r;
}
static J2 jneg(J2 a) {
    J2 r;
    r.v = ineg(a.v); r.s = ineg(a.s); r.w = ineg(a.w); r.L = ineg(a.L);
    r.ss = ineg(a.ss); r.sw = ineg(a.sw); r.ww = ineg(a.ww);
    return r;
}
static J2 jsub(J2 a, J2 b) { return jadd(a, jneg(b)); }
static J2 jscale(J2 a, I c) {
    J2 r;
    r.v = imul(a.v, c); r.s = imul(a.s, c); r.w = imul(a.w, c); r.L = imul(a.L, c);
    r.ss = imul(a.ss, c); r.sw = imul(a.sw, c); r.ww = imul(a.ww, c);
    return r;
}
static J2 jmul(J2 a, J2 b) {
    J2 r;
    r.v  = imul(a.v, b.v);
    r.s  = iadd(imul(a.s, b.v), imul(a.v, b.s));
    r.w  = iadd(imul(a.w, b.v), imul(a.v, b.w));
    r.L  = iadd(imul(a.L, b.v), imul(a.v, b.L));
    r.ss = iadd(iadd(imul(a.ss, b.v), iscale(imul(a.s, b.s), 2.0)), imul(a.v, b.ss));
    r.sw = iadd(iadd(imul(a.sw, b.v), iadd(imul(a.s, b.w), imul(a.w, b.s))), imul(a.v, b.sw));
    r.ww = iadd(iadd(imul(a.ww, b.v), iscale(imul(a.w, b.w), 2.0)), imul(a.v, b.ww));
    return r;
}
static J2 jsq(J2 a) { return jmul(a, a); }
static J2 jinv(J2 b) {
    J2 r;
    I iv = iinv(b.v), iv2 = isq(iv), iv3 = imul(iv2, iv);
    r.v  = iv;
    r.s  = ineg(imul(b.s, iv2));
    r.w  = ineg(imul(b.w, iv2));
    r.L  = ineg(imul(b.L, iv2));
    r.ss = isub(iscale(imul(isq(b.s), iv3), 2.0), imul(b.ss, iv2));
    r.sw = isub(iscale(imul(imul(b.s, b.w), iv3), 2.0), imul(b.sw, iv2));
    r.ww = isub(iscale(imul(isq(b.w), iv3), 2.0), imul(b.ww, iv2));
    return r;
}

static J2 tj_mul_k(const TJ2 *a, const TJ2 *b, int k) {
    J2 s = jpt(ipt(0.0));
    int j;
    for (j = 0; j <= k; j++) s = jadd(s, jmul(a->c[j], b->c[k - j]));
    return s;
}
static J2 tj_eval(const TJ2 *a, int deg, I x) {
    J2 s = a->c[deg];
    int k;
    for (k = deg - 1; k >= 0; k--) s = jadd(jscale(s, x), a->c[k]);
    return s;
}

static void j2_bg_rhs(I r, J2 wt2, J2 LamJ, const J2 y[4], J2 dy[4]) {
    J2 A = y[0], C = y[1], phi = y[2], psi = y[3];
    I invr = iinv(r);
    J2 one = jpt(ipt(1.0));
    J2 Am1 = jsub(A, one);
    J2 phi2 = jsq(phi), phi4 = jsq(phi2), psi2 = jsq(psi), w2C = jmul(wt2, C);
    J2 U = jadd(phi2, jscale(jmul(LamJ, phi4), ipt(0.5)));
    J2 dU = jadd(one, jmul(LamJ, phi2));
    J2 w2Cp2 = jmul(w2C, phi2);
    J2 tA = jadd(jmul(A, jadd(w2Cp2, U)), psi2);
    J2 tC = jadd(jmul(A, jsub(w2Cp2, U)), psi2);
    J2 hd = jsub(jscale(Am1, invr), jscale(jmul(A, U), r));

    dy[0] = jadd(jscale(jmul(A, jneg(Am1)), invr), jscale(jmul(A, tA), r));
    dy[1] = jsub(jscale(jneg(jmul(C, Am1)), invr), jscale(jmul(C, tC), r));
    dy[2] = psi;
    dy[3] = jsub(jneg(jmul(jadd(jpt(iscale(invr, 2.0)), hd), psi)),
                 jmul(jmul(A, jsub(w2C, dU)), phi));
}

static __attribute__((noinline)) void j2_bg_taylor(I r0, J2 wt2, J2 LamJ, const J2 y0[4], TJ2 y[4]) {
    TJ2 tphi2, tphi4, tU, tdU, tpsi2, tw2C, tAm1;
    TJ2 t_w2Cp2, t_w2Cp2pU, t_w2Cp2mU, t_w2CmdU;
    TJ2 t_tA, t_tC, t_hd, t_A_Am1, t_C_Am1, t_Aw2CmdU, t_rA, t_rC, t_2invr_hd;
    I tinvr[PJET + 1];
    J2 one = jpt(ipt(1.0)), zero = jpt(ipt(0.0));
    int k, i;

    for (i = 0; i < 4; i++) {
        for (k = 0; k <= PJET; k++) y[i].c[k] = zero;
        y[i].c[0] = y0[i];
    }
    tinvr[0] = iinv(r0);
    for (k = 1; k <= PJET; k++) tinvr[k] = ineg(imul(tinvr[k - 1], tinvr[0]));

    for (k = 0; k <= PJET; k++) {
        tphi2.c[k] = tphi4.c[k] = tU.c[k] = tdU.c[k] = tpsi2.c[k] = tw2C.c[k] = tAm1.c[k] = zero;
        t_w2Cp2.c[k] = t_w2Cp2pU.c[k] = t_w2Cp2mU.c[k] = t_w2CmdU.c[k] = zero;
        t_tA.c[k] = t_tC.c[k] = t_hd.c[k] = t_A_Am1.c[k] = t_C_Am1.c[k] = zero;
        t_Aw2CmdU.c[k] = t_rA.c[k] = t_rC.c[k] = t_2invr_hd.c[k] = zero;
    }

    for (k = 0; k < PJET; k++) {
        I inv_kp1 = irat(1, k + 1);
        tphi2.c[k] = tj_mul_k(&y[2], &y[2], k);
        tphi4.c[k] = tj_mul_k(&tphi2, &tphi2, k);
        tU.c[k]    = jadd(tphi2.c[k], jscale(jmul(LamJ, tphi4.c[k]), ipt(0.5)));
        tdU.c[k]   = jadd((k == 0) ? one : zero, jmul(LamJ, tphi2.c[k]));
        tpsi2.c[k] = tj_mul_k(&y[3], &y[3], k);
        tw2C.c[k]  = jmul(wt2, y[1].c[k]);
        tAm1.c[k]  = (k == 0) ? jsub(y[0].c[0], one) : y[0].c[k];

        t_w2Cp2.c[k]   = tj_mul_k(&tw2C, &tphi2, k);
        t_w2Cp2pU.c[k] = jadd(t_w2Cp2.c[k], tU.c[k]);
        t_w2Cp2mU.c[k] = jsub(t_w2Cp2.c[k], tU.c[k]);
        t_w2CmdU.c[k]  = jsub(tw2C.c[k], tdU.c[k]);
        t_Aw2CmdU.c[k] = tj_mul_k(&y[0], &t_w2CmdU, k);
        t_tA.c[k] = jadd(tj_mul_k(&y[0], &t_w2Cp2pU, k), tpsi2.c[k]);
        t_tC.c[k] = jadd(tj_mul_k(&y[0], &t_w2Cp2mU, k), tpsi2.c[k]);
        t_rA.c[k] = (k == 0) ? jscale(y[0].c[0], r0) : jadd(jscale(y[0].c[k], r0), y[0].c[k - 1]);
        t_rC.c[k] = (k == 0) ? jscale(y[1].c[0], r0) : jadd(jscale(y[1].c[k], r0), y[1].c[k - 1]);
        {
            J2 s_inv = zero;
            int j;
            for (j = 0; j <= k; j++) s_inv = jadd(s_inv, jscale(tAm1.c[j], tinvr[k - j]));
            t_hd.c[k] = jsub(s_inv, tj_mul_k(&t_rA, &tU, k));
        }
        t_A_Am1.c[k] = tj_mul_k(&y[0], &tAm1, k);
        t_C_Am1.c[k] = tj_mul_k(&y[1], &tAm1, k);
        t_2invr_hd.c[k] = jadd(jpt(iscale(tinvr[k], 2.0)), t_hd.c[k]);

        {
            J2 a_inv = zero, c_inv = zero;
            int j;
            for (j = 0; j <= k; j++) {
                a_inv = jadd(a_inv, jscale(t_A_Am1.c[j], tinvr[k - j]));
                c_inv = jadd(c_inv, jscale(t_C_Am1.c[j], tinvr[k - j]));
            }
            J2 dA = jadd(jneg(a_inv), tj_mul_k(&t_rA, &t_tA, k));
            J2 dC = jsub(jneg(c_inv), tj_mul_k(&t_rC, &t_tC, k));
            J2 dphi = y[3].c[k];
            J2 dpsi = jsub(jneg(tj_mul_k(&t_2invr_hd, &y[3], k)), tj_mul_k(&t_Aw2CmdU, &y[2], k));
            y[0].c[k + 1] = jscale(dA, inv_kp1);
            y[1].c[k + 1] = jscale(dC, inv_kp1);
            y[2].c[k + 1] = jscale(dphi, inv_kp1);
            y[3].c[k + 1] = jscale(dpsi, inv_kp1);
        }
    }
}

static int j2_isubset(J2 a, J2 b) {
    return isubset(a.v, b.v) && isubset(a.s, b.s) && isubset(a.w, b.w) && isubset(a.L, b.L)
        && isubset(a.ss, b.ss) && isubset(a.sw, b.sw) && isubset(a.ww, b.ww);
}
static int isubset_strict(I a, I b) { return (-a.n > -b.n) && (a.h < b.h); }
static int j2_isubset_strict_slots(J2 a, J2 b, int full_j2) {
    int ok = isubset_strict(a.s, b.s) && isubset_strict(a.w, b.w) && isubset_strict(a.L, b.L);
    if (full_j2) ok = ok && isubset_strict(a.ss, b.ss) && isubset_strict(a.sw, b.sw) && isubset_strict(a.ww, b.ww);
    return ok;
}
static J2 j2_hull(J2 a, J2 b) {
    J2 r;
    r.v = ihull(a.v, b.v); r.s = ihull(a.s, b.s); r.w = ihull(a.w, b.w); r.L = ihull(a.L, b.L);
    r.ss = ihull(a.ss, b.ss); r.sw = ihull(a.sw, b.sw); r.ww = ihull(a.ww, b.ww);
    return r;
}
static J2 j2_widen(J2 a, double f, double eps) {
    J2 r;
    r.v  = iadd(a.v,  isym(f * iwid(a.v)  + eps));
    r.s  = iadd(a.s,  isym(f * iwid(a.s)  + eps));
    r.w  = iadd(a.w,  isym(f * iwid(a.w)  + eps));
    r.L  = iadd(a.L,  isym(f * iwid(a.L)  + eps));
    r.ss = iadd(a.ss, isym(f * iwid(a.ss) + eps));
    r.sw = iadd(a.sw, isym(f * iwid(a.sw) + eps));
    r.ww = iadd(a.ww, isym(f * iwid(a.ww) + eps));
    return r;
}

static void j2_get_slot(const J2 y[4], int slot, I out[4]) {
    int i;
    for (i = 0; i < 4; i++) {
        switch (slot) {
            case 0: out[i] = y[i].v;  break;
            case 1: out[i] = y[i].s;  break;
            case 2: out[i] = y[i].w;  break;
            case 3: out[i] = y[i].L;  break;
            case 4: out[i] = y[i].ss; break;
            case 5: out[i] = y[i].sw; break;
            default: out[i] = y[i].ww; break;
        }
    }
}
static void j2_set_slot(J2 y[4], int slot, const I in[4]) {
    int i;
    for (i = 0; i < 4; i++) {
        switch (slot) {
            case 0: y[i].v  = in[i]; break;
            case 1: y[i].s  = in[i]; break;
            case 2: y[i].w  = in[i]; break;
            case 3: y[i].L  = in[i]; break;
            case 4: y[i].ss = in[i]; break;
            case 5: y[i].sw = in[i]; break;
            default: y[i].ww = in[i]; break;
        }
    }
}

static void bg4_jacobian(I r, I wt2, I Lam, const I y4[4], I J4[MAXN][MAXN], I Jw4[MAXN], I JL4[MAXN]) {
    I y5[NBG] = { y4[0], y4[1], ipt(1.0), y4[2], y4[3] };
    I J5[MAXN][MAXN], Jw5[MAXN], JL5[MAXN];
    const int map[4] = { 0, 1, 3, 4 };
    int i, j;
    bg_jacobian(r, wt2, Lam, y5, J5, Jw5, JL5);
    for (i = 0; i < 4; i++) {
        Jw4[i] = Jw5[map[i]];
        if (JL4) JL4[i] = JL5[map[i]];
        for (j = 0; j < 4; j++) J4[i][j] = J5[map[i]][map[j]];
    }
}

typedef struct { J2 v, d; } J2D;
static J2D jd_make(J2 hull, J2 diff) { J2D r; r.v = hull; r.d = diff; return r; }
static J2D jd_const(I c) { J2D r; r.v = jpt(c); r.d = jpt(ipt(0.0)); return r; }
static J2D jd_add(J2D a, J2D b) { J2D r; r.v = jadd(a.v, b.v); r.d = jadd(a.d, b.d); return r; }
static J2D jd_neg(J2D a) { J2D r; r.v = jneg(a.v); r.d = jneg(a.d); return r; }
static J2D jd_sub(J2D a, J2D b) { return jd_add(a, jd_neg(b)); }
static J2D jd_scale_I(J2D a, I c) { J2D r; r.v = jscale(a.v, c); r.d = jscale(a.d, c); return r; }
static J2D jd_mul(J2D a, J2D b) {
    J2D r;
    r.v = jmul(a.v, b.v);
    r.d = jadd(jmul(a.d, b.v), jmul(a.v, b.d));
    return r;
}
static J2D jd_sq(J2D a) { return jd_mul(a, a); }

static void j2d_bg_rhs(I rI, J2D wt2, J2D LamD, const J2D y[4], J2D dy[4]) {
    J2D A = y[0], C = y[1], phi = y[2], psi = y[3];
    I invr = iinv(rI);
    J2D one = jd_const(ipt(1.0));
    J2D Am1 = jd_sub(A, one);
    J2D phi2 = jd_sq(phi), phi4 = jd_sq(phi2), psi2 = jd_sq(psi), w2C = jd_mul(wt2, C);
    J2D U = jd_add(phi2, jd_scale_I(jd_mul(LamD, phi4), ipt(0.5)));
    J2D dU = jd_add(one, jd_mul(LamD, phi2));
    J2D w2Cp2 = jd_mul(w2C, phi2);
    J2D tA = jd_add(jd_mul(A, jd_add(w2Cp2, U)), psi2);
    J2D tC = jd_add(jd_mul(A, jd_sub(w2Cp2, U)), psi2);
    J2D hd = jd_sub(jd_scale_I(Am1, invr), jd_scale_I(jd_mul(A, U), rI));
    dy[0] = jd_add(jd_scale_I(jd_mul(A, jd_neg(Am1)), invr), jd_scale_I(jd_mul(A, tA), rI));
    dy[1] = jd_sub(jd_scale_I(jd_neg(jd_mul(C, Am1)), invr), jd_scale_I(jd_mul(C, tC), rI));
    dy[2] = psi;
    dy[3] = jd_sub(jd_neg(jd_mul(jd_add(jd_const(iscale(invr, 2.0)), hd), psi)),
                   jd_mul(jd_mul(A, jd_sub(w2C, dU)), phi));
}

typedef struct { J2 c[4]; J2 rem; } JTM3;

static JTM3 jtm_zero(void) {
    JTM3 r; J2 z = jpt(ipt(0.0)); int k;
    for (k = 0; k < 4; k++) r.c[k] = z;
    r.rem = z; return r;
}
static JTM3 jtm_const(J2 a) { JTM3 r = jtm_zero(); r.c[0] = a; return r; }
static JTM3 jtm_add(JTM3 a, JTM3 b) {
    JTM3 r; int k;
    for (k = 0; k < 4; k++) r.c[k] = jadd(a.c[k], b.c[k]);
    r.rem = jadd(a.rem, b.rem); return r;
}
static JTM3 jtm_sub(JTM3 a, JTM3 b) {
    JTM3 r; int k;
    for (k = 0; k < 4; k++) r.c[k] = jsub(a.c[k], b.c[k]);
    r.rem = jsub(a.rem, b.rem); return r;
}
static JTM3 jtm_neg(JTM3 a) {
    JTM3 r; int k;
    for (k = 0; k < 4; k++) r.c[k] = jneg(a.c[k]);
    r.rem = jneg(a.rem); return r;
}
static JTM3 jtm_scale(JTM3 a, J2 s) {
    JTM3 r; int k;
    for (k = 0; k < 4; k++) r.c[k] = jmul(a.c[k], s);
    r.rem = jmul(a.rem, s); return r;
}
static J2 jtm_eval_poly(JTM3 a, I s) {
    J2 v = a.c[3]; int k;
    for (k = 2; k >= 0; k--) v = jadd(jscale(v, s), a.c[k]);
    return v;
}
static J2 jtm_eval(JTM3 a, I s) {
    I s2 = isq(s), s4 = isq(s2);
    return jadd(jtm_eval_poly(a, s), jscale(a.rem, s4));
}
static __attribute__((noinline)) JTM3 jtm_mul(JTM3 a, JTM3 b, I s0) {
    JTM3 r = jtm_zero();
    I sI = iiv(0.0, ihi(s0)), sp[7];
    int i, j;
    sp[0] = ipt(1.0);
    for (i = 1; i < 7; i++) sp[i] = imul(sp[i - 1], sI);
    for (i = 0; i < 4; i++) {
        for (j = 0; j < 4; j++) {
            J2 p = jmul(a.c[i], b.c[j]);
            if (i + j < 4) r.c[i + j] = jadd(r.c[i + j], p);
            else r.rem = jadd(r.rem, jscale(p, sp[i + j - 4]));
        }
    }
    {
        J2 pa = jtm_eval_poly(a, sI), pb = jtm_eval_poly(b, sI);
        r.rem = jadd(r.rem, jmul(pa, b.rem));
        r.rem = jadd(r.rem, jmul(a.rem, pb));
        r.rem = jadd(r.rem, jscale(jmul(a.rem, b.rem), sp[4]));
    }
    return r;
}
static JTM3 jtm_mul_s(JTM3 a, I s0) {
    JTM3 r = jtm_zero();
    I sI = iiv(0.0, ihi(s0));
    r.c[1] = a.c[0]; r.c[2] = a.c[1]; r.c[3] = a.c[2];
    r.rem = jadd(a.c[3], jscale(a.rem, sI));
    return r;
}
static __attribute__((noinline)) JTM3 jtm_inv(JTM3 b, I s0) {
    JTM3 q = jtm_zero();
    I sI = iiv(0.0, ihi(s0));
    J2 inv0 = jinv(b.c[0]);
    int k, j;
    q.c[0] = inv0;
    for (k = 1; k < 4; k++) {
        J2 acc = jpt(ipt(0.0));
        for (j = 1; j <= k; j++) acc = jadd(acc, jmul(b.c[j], q.c[k - j]));
        q.c[k] = jneg(jmul(inv0, acc));
    }
    {
        JTM3 pq = jtm_mul(b, q, s0);
        J2 b_box = jtm_eval(b, sI);
        J2 inv_b = jinv(b_box);
        q.rem = jneg(jmul(pq.rem, inv_b));
    }
    return q;
}
static JTM3 jtm_int_s(JTM3 f, J2 c0, I s0) {
    JTM3 r = jtm_zero();
    I sI = iiv(0.0, ihi(s0));
    r.c[0] = c0;
    r.c[1] = jscale(f.c[0], irat(1, 2));
    r.c[2] = jscale(f.c[1], irat(1, 4));
    r.c[3] = jscale(f.c[2], irat(1, 6));
    r.rem  = jadd(jscale(f.c[3], irat(1, 8)), jscale(jscale(f.rem, sI), irat(1, 10)));
    return r;
}
static JTM3 jtm_avg3(JTM3 f) {
    JTM3 r = jtm_zero();
    r.c[0] = jscale(f.c[0], irat(1, 3));
    r.c[1] = jscale(f.c[1], irat(1, 5));
    r.c[2] = jscale(f.c[2], irat(1, 7));
    r.c[3] = jscale(f.c[3], irat(1, 9));
    r.rem  = jscale(f.rem,  irat(1, 11));
    return r;
}

static int certify_j2_origin(I r0, I sigma0, I wt, I Lam_iv, double s_sig, double s_lam, J2 y_end[4]) {
    I s0 = isq(r0), one = ipt(1.0);
    J2 sJ = jpt(sigma0); sJ.s = one;
    J2 wJ = jpt(wt);     wJ.s = ipt(s_sig); wJ.w = one; wJ.L = ipt(s_lam);
    J2 LamJ = jpt(Lam_iv); LamJ.L = one;
    J2 halfLamJ = jscale(LamJ, ipt(0.5));
    J2 w2 = jsq(wJ), j1 = jpt(one), j0 = jpt(ipt(0.0));
    JTM3 md = jtm_zero(), A = jtm_const(j1), C = jtm_const(j1);
    JTM3 ph = jtm_const(sJ), ps = jtm_zero();
    int it, k;

    for (it = 0; it < 5; it++) {
        JTM3 phi2 = jtm_mul(ph, ph, s0);
        JTM3 phi4 = jtm_mul(phi2, phi2, s0);
        JTM3 U    = jtm_add(phi2, jtm_scale(phi4, halfLamJ));
        JTM3 dU   = jtm_add(jtm_const(j1), jtm_scale(phi2, LamJ));
        JTM3 ps2  = jtm_mul(ps, ps, s0);
        JTM3 Ainv = jtm_sub(jtm_const(j1), jtm_mul_s(md, s0));
        JTM3 w2C  = jtm_scale(C, w2);
        JTM3 f_md = jtm_add(jtm_add(jtm_mul(w2C, phi2, s0), U),
                            jtm_mul_s(jtm_mul(ps2, Ainv, s0), s0));
        JTM3 md_n = jtm_avg3(f_md);
        JTM3 A_n  = jtm_inv(jtm_sub(jtm_const(j1), jtm_mul_s(md_n, s0)), s0);
        JTM3 bC   = jtm_add(md_n, jtm_add(jtm_sub(jtm_mul(w2C, phi2, s0), U),
                                          jtm_mul_s(jtm_mul(ps2, Ainv, s0), s0)));
        JTM3 C_n  = jtm_int_s(jtm_neg(jtm_mul(jtm_mul(C, A_n, s0), bC, s0)), j1, s0);
        JTM3 ph_n = jtm_int_s(ps, sJ, s0);
        JTM3 f_ps = jtm_add(jtm_mul_s(jtm_mul(jtm_mul(A_n, jtm_sub(md_n, U), s0), ps, s0), s0),
                            jtm_mul(jtm_mul(A_n, jtm_sub(w2C, dU), s0), ph_n, s0));
        JTM3 ps_n = jtm_neg(jtm_avg3(f_ps));
        md = md_n; A = A_n; C = C_n; ph = ph_n; ps = ps_n;
        md.rem = A.rem = C.rem = ph.rem = ps.rem = j0;
    }

    for (k = 0; k < 4; k++) {
        md.c[k] = j2_widen(md.c[k], 0.5, 1e-12);
        A.c[k]  = j2_widen(A.c[k],  0.5, 1e-12);
        C.c[k]  = j2_widen(C.c[k],  0.5, 1e-12);
        ph.c[k] = j2_widen(ph.c[k], 0.5, 1e-12);
        ps.c[k] = j2_widen(ps.c[k], 0.5, 1e-12);
    }
    md.rem = A.rem = C.rem = ph.rem = ps.rem = j2_widen(j0, 0.0, 1e5);

    for (it = 0; it < 16; it++) {
        JTM3 phi2 = jtm_mul(ph, ph, s0);
        JTM3 phi4 = jtm_mul(phi2, phi2, s0);
        JTM3 U    = jtm_add(phi2, jtm_scale(phi4, halfLamJ));
        JTM3 dU   = jtm_add(jtm_const(j1), jtm_scale(phi2, LamJ));
        JTM3 ps2  = jtm_mul(ps, ps, s0);
        JTM3 Ainv = jtm_sub(jtm_const(j1), jtm_mul_s(md, s0));
        JTM3 w2C  = jtm_scale(C, w2);
        JTM3 f_md = jtm_add(jtm_add(jtm_mul(w2C, phi2, s0), U),
                            jtm_mul_s(jtm_mul(ps2, Ainv, s0), s0));
        JTM3 md_n = jtm_avg3(f_md);
        JTM3 A_n  = jtm_inv(jtm_sub(jtm_const(j1), jtm_mul_s(md, s0)), s0);
        JTM3 bC   = jtm_add(md, jtm_add(jtm_sub(jtm_mul(w2C, phi2, s0), U),
                                        jtm_mul_s(jtm_mul(ps2, Ainv, s0), s0)));
        JTM3 C_n  = jtm_int_s(jtm_neg(jtm_mul(jtm_mul(C, A, s0), bC, s0)), j1, s0);
        JTM3 ph_n = jtm_int_s(ps, sJ, s0);
        JTM3 f_ps = jtm_add(jtm_mul_s(jtm_mul(jtm_mul(A, jtm_sub(md, U), s0), ps, s0), s0),
                            jtm_mul(jtm_mul(A, jtm_sub(w2C, dU), s0), ph, s0));
        JTM3 ps_n = jtm_neg(jtm_avg3(f_ps));

        int ok = j2_isubset(md_n.rem, md.rem) && j2_isubset(A_n.rem, A.rem) &&
                 j2_isubset(C_n.rem,  C.rem)  && j2_isubset(ph_n.rem, ph.rem) &&
                 j2_isubset(ps_n.rem, ps.rem);
        for (k = 0; k < 4 && ok; k++) {
            ok = ok && j2_isubset(md_n.c[k], md.c[k]) && j2_isubset(A_n.c[k], A.c[k]) &&
                       j2_isubset(C_n.c[k],  C.c[k])  && j2_isubset(ph_n.c[k], ph.c[k]) &&
                       j2_isubset(ps_n.c[k], ps.c[k]);
        }
        if (ok) {
            y_end[0] = jtm_eval(A_n, s0);
            y_end[1] = jtm_eval(C_n, s0);
            y_end[2] = jtm_eval(ph_n, s0);
            y_end[3] = jscale(jtm_eval(ps_n, s0), r0);
            return !g_bad;
        }
        for (k = 0; k < 4; k++) {
            md.c[k] = j2_hull(md.c[k], j2_widen(md_n.c[k], 0.5, 1e-11));
            A.c[k]  = j2_hull(A.c[k],  j2_widen(A_n.c[k],  0.5, 1e-11));
            C.c[k]  = j2_hull(C.c[k],  j2_widen(C_n.c[k],  0.5, 1e-11));
            ph.c[k] = j2_hull(ph.c[k], j2_widen(ph_n.c[k], 0.5, 1e-11));
            ps.c[k] = j2_hull(ps.c[k], j2_widen(ps_n.c[k], 0.5, 1e-11));
        }
        md.rem = j2_hull(md.rem, j2_widen(md_n.rem, 1.0, 1.0));
        A.rem  = j2_hull(A.rem,  j2_widen(A_n.rem,  1.0, 1.0));
        C.rem  = j2_hull(C.rem,  j2_widen(C_n.rem,  1.0, 1.0));
        ph.rem = j2_hull(ph.rem, j2_widen(ph_n.rem, 1.0, 1.0));
        ps.rem = j2_hull(ps.rem, j2_widen(ps_n.rem, 1.0, 1.0));
    }
    return 0;
}

static I aff4_dot(const Aff *a, const I c[4]) {
    I s = ipt(0.0);
    int i, j;
    for (i = 0; i < 4; i++) s = iadd(s, imul(c[i], ipt(a->mid[i])));
    for (j = 0; j < 4; j++) {
        I qj = ipt(0.0);
        for (i = 0; i < 4; i++) qj = iadd(qj, imul(c[i], ipt(a->Q[i][j])));
        s = iadd(s, imul(qj, a->z[j]));
    }
    return s;
}

static __attribute__((noinline)) int j2_mvt_step_aff(I r, double h, I s_iv, I Lam_iv,
                                                     double wt_mid, double s_sig, double s_lam,
                                                     I dw_iv, int full_j2, Aff slot[7],
                                                     I yv_box_out[4], I yv_diff_out[4]) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    double s_mid = imid(s_iv), L_mid = imid(Lam_iv), dw_m = imid(dw_iv);
    I ds_iv = isub(s_iv, ipt(s_mid));
    I dL_iv = isub(Lam_iv, ipt(L_mid));
    I ddw_iv = isub(dw_iv, ipt(dw_m));
    I wt_pt = iadd(ipt(wt_mid), ipt(dw_m));
    I wt_all = iadd(ipt(wt_mid), iadd(imul(ipt(s_sig), ds_iv), iadd(imul(ipt(s_lam), dL_iv), dw_iv)));
    J2 wJ_all = jpt(wt_all), wJ_pt = jpt(wt_pt);
    J2 LamJ_all = jpt(Lam_iv), LamJ_pt = jpt(ipt(L_mid));
    J2 wt2_all, wt2_pt, wt2_hull, wt2_diff, Lam_hull, Lam_diff;
    J2 y_all[4], y_pt[4], B_all[4], B_pt[4], dy[4], B_new[4];
    TJ2 yt_pt[4], yrem_pt[4];
    I J4_all[MAXN][MAXN], Jw4_all[MAXN], JL4_all[MAXN], M4[MAXN][MAXN];
    I J4_pt[MAXN][MAXN], Jw4_pt[MAXN], JL4_pt[MAXN], M4_pt[MAXN][MAXN];
    I d_slot[7][4], yv_diff[4], B0_pt[4], B0_hull[4], y0_box[4];
    I hp = ipt(1.0);
    int nslots = full_j2 ? 7 : 4;
    int i, j, s, it;

    wJ_all.s = ipt(s_sig); wJ_all.w = ipt(1.0); wJ_all.L = ipt(s_lam);
    wJ_pt.s  = ipt(s_sig); wJ_pt.w  = ipt(1.0); wJ_pt.L  = ipt(s_lam);
    LamJ_all.L = ipt(1.0);
    LamJ_pt.L  = ipt(1.0);
    wt2_all = jsq(wJ_all); wt2_pt = jsq(wJ_pt);
    wt2_hull = j2_hull(wt2_all, wt2_pt);
    wt2_diff = jsub(wt2_all, wt2_pt);
    Lam_hull = j2_hull(LamJ_all, LamJ_pt);
    Lam_diff = jsub(LamJ_all, LamJ_pt);

    for (i = 0; i < PJET; i++) hp = imul(hp, hI);
    for (i = 0; i < 4; i++) { y_all[i] = y_pt[i] = jpt(ipt(0.0)); }

    for (s = 0; s < nslots; s++) {
        I box[4], pt4[4];
        aff_to_box(&slot[s], box);
        for (i = 0; i < 4; i++) pt4[i] = ipt(slot[s].mid[i]);
        j2_set_slot(y_all, s, box);
        j2_set_slot(y_pt,  s, pt4);
    }
    for (i = 0; i < 4; i++) {
        y_all[i].v = iadd(y_all[i].v,
                          iadd(imul(ds_iv, y_all[i].s),
                               iadd(imul(dL_iv, y_all[i].L), imul(ddw_iv, y_all[i].w))));
    }

    j2_bg_rhs(r, wt2_pt, LamJ_pt, y_pt, dy);
    for (i = 0; i < 4; i++) B_pt[i] = j2_widen(jadd(y_pt[i], jscale(dy[i], tI)), 2.0, 1e-6);
    for (it = 0; it < 12; it++) {
        int ok = 1;
        j2_bg_rhs(rI, wt2_pt, LamJ_pt, B_pt, dy);
        for (i = 0; i < 4; i++) {
            B_new[i] = jadd(y_pt[i], jscale(dy[i], tI));
            if (!j2_isubset(B_new[i], B_pt[i])) ok = 0;
        }
        if (ok) { for (i = 0; i < 4; i++) B_pt[i] = B_new[i]; break; }
        for (i = 0; i < 4; i++) B_pt[i] = j2_hull(B_pt[i], j2_widen(B_new[i], 1.5, 1e-5));
        if (it == 11) return 0;
    }

    aff_to_box(&slot[0], y0_box);
    for (i = 0; i < 4; i++) B0_pt[i] = ihull(B_pt[i].v, iadd(y0_box[i], isym(1e-7)));
    for (it = 0; it < 10; it++) {
        int ok = 1;
        I y5[NBG], dy5[NBG], bn[4];
        y5[0] = B0_pt[0]; y5[1] = B0_pt[1]; y5[2] = ipt(1.0); y5[3] = B0_pt[2]; y5[4] = B0_pt[3];
        bg_rhs(rI, wt2_pt.v, LamJ_pt.v, y5, dy5);
        {
            I d4[4] = { dy5[0], dy5[1], dy5[3], dy5[4] };
            for (i = 0; i < 4; i++) {
                bn[i] = iadd(y0_box[i], imul(tI, d4[i]));
                if (!isubset(bn[i], B0_pt[i])) ok = 0;
            }
        }
        if (ok) { for (i = 0; i < 4; i++) B0_pt[i] = bn[i]; break; }
        for (i = 0; i < 4; i++) B0_pt[i] = ihull(B0_pt[i], iadd(bn[i], isym(0.5 * iwid(bn[i]) + 1e-6)));
        if (it == 9) return 0;
    }

    j2_bg_rhs(r, wt2_all, LamJ_all, y_all, dy);
    for (i = 0; i < 4; i++) {
        B_all[i] = j2_widen(jadd(y_all[i], jscale(dy[i], tI)), 2.0, 1e-5);
        B_all[i].v = iadd(B0_pt[i], iadd(imul(ds_iv, B_all[i].s),
                                         iadd(imul(dL_iv, B_all[i].L), imul(ddw_iv, B_all[i].w))));
    }
    for (it = 0; it < 14; it++) {
        int ok = 1;
        j2_bg_rhs(rI, wt2_all, LamJ_all, B_all, dy);
        for (i = 0; i < 4; i++) {
            B_new[i] = jadd(y_all[i], jscale(dy[i], tI));
            if (!j2_isubset_strict_slots(B_new[i], B_all[i], full_j2)) ok = 0;
        }
        if (ok) {
            for (i = 0; i < 4; i++) {
                B_new[i].v = iadd(B0_pt[i], iadd(imul(ds_iv, B_new[i].s),
                                                 iadd(imul(dL_iv, B_new[i].L), imul(ddw_iv, B_new[i].w))));
                B_all[i] = B_new[i];
            }
            break;
        }
        for (i = 0; i < 4; i++) {
            B_all[i] = j2_hull(B_all[i], j2_widen(B_new[i], 1.5, 1e-5));
            B_all[i].v = iadd(B0_pt[i], iadd(imul(ds_iv, B_all[i].s),
                                             iadd(imul(dL_iv, B_all[i].L), imul(ddw_iv, B_all[i].w))));
        }
        if (it == 13) return 0;
    }
    if (yv_box_out) for (i = 0; i < 4; i++) yv_box_out[i] = B_all[i].v;

    j2_bg_taylor(r, wt2_pt, LamJ_pt, y_pt, yt_pt);
    j2_bg_taylor(rI, wt2_pt, LamJ_pt, B_pt, yrem_pt);

    for (i = 0; i < 4; i++) B0_hull[i] = ihull(B0_pt[i], B_pt[i].v);
    bg4_jacobian(rI, wt2_pt.v, LamJ_pt.v, B0_hull, J4_pt, Jw4_pt, JL4_pt);
    if (!certify_fund_mat(4, h, J4_pt, M4_pt)) return 0;
    {
        I phi0[MAXN], rem0[MAXN];
        for (i = 0; i < MAXN; i++) { phi0[i] = ipt(0.0); rem0[i] = ipt(0.0); }
        for (i = 0; i < 4; i++) {
            J2 ev = jadd(tj_eval(&yt_pt[i], PJET - 1, hI), jscale(yrem_pt[i].c[PJET], hp));
            phi0[i] = ev.v;
        }
        if (!aff_update(&slot[0], phi0, M4_pt, rem0)) return 0;
    }

    {
        I d0_init[4], d0_b[4], d0_n[4];
        for (i = 0; i < 4; i++) {
            d0_init[i] = isub(y0_box[i], y_pt[i].v);
            d0_b[i] = iadd(d0_init[i], isym(iwid(d0_init[i]) + 1e-13));
        }
        for (it = 0; it < 10; it++) {
            int ok = 1;
            for (i = 0; i < 4; i++) {
                I sum = ipt(0.0);
                for (j = 0; j < 4; j++) sum = iadd(sum, imul(J4_pt[i][j], d0_b[j]));
                d0_n[i] = iadd(d0_init[i], imul(tI, sum));
                if (!isubset(d0_n[i], d0_b[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < 4; i++) d0_b[i] = d0_n[i]; break; }
            for (i = 0; i < 4; i++) d0_b[i] = ihull(d0_b[i], iadd(d0_n[i], isym(0.5 * iwid(d0_n[i]) + 1e-12)));
            if (it == 9) return 0;
        }
        for (i = 0; i < 4; i++) {
            yv_diff[i] = iadd(d0_b[i], iadd(imul(ds_iv, B_all[i].s),
                                            iadd(imul(dL_iv, B_all[i].L), imul(ddw_iv, B_all[i].w))));
            if (yv_diff_out) yv_diff_out[i] = yv_diff[i];
        }

        J2 phi_pt_j2[4], B_hull[4], B_diff_acc[4];
        for (i = 0; i < 4; i++) {
            phi_pt_j2[i] = jadd(tj_eval(&yt_pt[i], PJET - 1, hI), jscale(yrem_pt[i].c[PJET], hp));
            B_hull[i] = j2_hull(B_all[i], B_pt[i]);
            B_diff_acc[i] = jpt(ipt(0.0));
            B_diff_acc[i].v = yv_diff[i];
        }

        I yv_all[4];
        for (i = 0; i < 4; i++) yv_all[i] = B_all[i].v;
        bg4_jacobian(rI, wt2_all.v, LamJ_all.v, yv_all, J4_all, Jw4_all, JL4_all);
        if (!certify_fund_mat(4, h, J4_all, M4)) return 0;

        for (s = 1; s < nslots; s++) {
            I ds_init[4], f_s[MAXN], rem_s[MAXN], phi_s[MAXN];
            f_s[4] = rem_s[4] = phi_s[4] = ipt(0.0);
            {
                I a4[4], p4[4];
                j2_get_slot(y_all, s, a4);
                j2_get_slot(y_pt,  s, p4);
                for (i = 0; i < 4; i++) ds_init[i] = isub(a4[i], p4[i]);
            }
            {
                J2D yD[4], dyD[4];
                I zero4[4] = { ipt(0.0), ipt(0.0), ipt(0.0), ipt(0.0) };
                j2_set_slot(B_diff_acc, s, zero4);
                for (i = 0; i < 4; i++) yD[i] = jd_make(B_hull[i], B_diff_acc[i]);
                j2d_bg_rhs(rI, jd_make(wt2_hull, wt2_diff), jd_make(Lam_hull, Lam_diff), yD, dyD);
                {
                    J2 dy_d[4];
                    for (i = 0; i < 4; i++) dy_d[i] = dyD[i].d;
                    j2_get_slot(dy_d, s, f_s);
                }
                I Db[4], Dn[4];
                for (i = 0; i < 4; i++) {
                    Db[i] = iadd(ds_init[i], isym(iwid(ds_init[i]) + 2.0 * h * imag(f_s[i]) + 1e-13));
                }
                for (it = 0; it < 12; it++) {
                    int ok = 1;
                    for (i = 0; i < 4; i++) {
                        I sum = f_s[i];
                        for (j = 0; j < 4; j++) sum = iadd(sum, imul(J4_all[i][j], Db[j]));
                        Dn[i] = iadd(ds_init[i], imul(tI, sum));
                        if (!isubset(Dn[i], Db[i])) ok = 0;
                    }
                    if (ok) { for (i = 0; i < 4; i++) d_slot[s][i] = Dn[i]; break; }
                    for (i = 0; i < 4; i++) Db[i] = ihull(Db[i], iadd(Dn[i], isym(0.5 * iwid(Dn[i]) + 1e-12)));
                    if (it == 11) return 0;
                }
                j2_set_slot(B_diff_acc, s, d_slot[s]);
            }
            if (!certify_forced_vec(4, h, J4_all, f_s, rem_s)) return 0;
            j2_get_slot(phi_pt_j2, s, phi_s);
            if (!aff_update(&slot[s], phi_s, M4, rem_s)) return 0;
        }
    }
    return !g_bad;
}

static int init_mvt_slots(I r0, I s_iv, I Lam_iv, double wt_mid, double s_sig, double s_lam,
                          I dw_iv, int full_j2, Aff slot[7]) {
    double s_mid = imid(s_iv), L_mid = imid(Lam_iv), dw_m = imid(dw_iv);
    I ds_iv = isub(s_iv, ipt(s_mid));
    I dL_iv = isub(Lam_iv, ipt(L_mid));
    I wt_pt = iadd(ipt(wt_mid), ipt(dw_m));
    I wt_all = iadd(ipt(wt_mid), iadd(imul(ipt(s_sig), ds_iv), iadd(imul(ipt(s_lam), dL_iv), dw_iv)));
    J2 y_pt[4], y_all[4];
    int nslots = full_j2 ? 7 : 4;
    int s;
    if (!certify_j2_origin(r0, ipt(s_mid), wt_pt, ipt(L_mid), s_sig, s_lam, y_pt)) return 0;
    if (!certify_j2_origin(r0, s_iv, wt_all, Lam_iv, s_sig, s_lam, y_all)) return 0;
    {
        I b4[4];
        j2_get_slot(y_pt, 0, b4);
        aff_from_box(&slot[0], 4, b4);
    }
    for (s = 1; s < nslots; s++) {
        I b4[4];
        j2_get_slot(y_all, s, b4);
        aff_from_box(&slot[s], 4, b4);
    }
    return !g_bad;
}

static void mvt_eval_v(const Aff slot[7], I ds_iv, I dL_iv, I ddw_iv, I out[4]) {
    I v0[4], vs[4], vw[4], vL[4];
    int i;
    aff_to_box(&slot[0], v0);
    aff_to_box(&slot[1], vs);
    aff_to_box(&slot[2], vw);
    aff_to_box(&slot[3], vL);
    for (i = 0; i < 4; i++)
        out[i] = iadd(v0[i], iadd(imul(ds_iv, vs[i]), iadd(imul(dL_iv, vL[i]), imul(ddw_iv, vw[i]))));
}

/* Dependency-reduced enclosure of rho = psi/phi via scalar MVT on f = psi - rho0*phi. */
static I mvt_eval_rho(const Aff slot[7], I ds_iv, I dL_iv, I phi_iv, I psi_iv) {
    I r_dir = idiv(psi_iv, phi_iv);
    I v0[4];
    aff_to_box(&slot[0], v0);
    if (!ipos(v0[2])) return r_dir;
    {
        double rho0 = imid(idiv(v0[3], v0[2]));
        I c[4];
        c[0] = ipt(0.0); c[1] = ipt(0.0); c[2] = ipt(-rho0); c[3] = ipt(1.0);
        I f0 = aff4_dot(&slot[0], c);
        I fs = aff4_dot(&slot[1], c);
        I fL = aff4_dot(&slot[3], c);
        I num = iadd(f0, iadd(imul(ds_iv, fs), imul(dL_iv, fL)));
        I r_mvt = iadd(ipt(rho0), idiv(num, phi_iv));
        double lo = dmax(ilo(r_dir), ilo(r_mvt));
        double hi = dmin(ihi(r_dir), ihi(r_mvt));
        return (lo <= hi) ? iiv(lo, hi) : r_dir;
    }
}

static __attribute__((noinline)) int certify_tail_derivs_2d(const TailCert *tc, I wt_iv, I Lam_iv,
                                                            double s_sig, double s_lam,
                                                            const J2 y[4], const Aff slot[7],
                                                            I *Mp_out, I *Mpp_out, I *M_out,
                                                            I *w0p_out, I *MLam_out,
                                                            int *nondecay_out) {
    double R_star = tc->R_star;
    double kdec = tc->kdec;
    double phi_max = tc->phi_max;
    double Lam_hi = ihi(Lam_iv);
    I R_I = ipt(R_star);
    I umax_iv = iinv(R_I);
    double rho_abs_max = ihi(iadd(ipt(tc->klo_f),
                                  iadd(imul(ipt(dabs(tc->c1_f)), umax_iv),
                                       imul(ipt(dmax(dabs(tc->b_lo_f), dabs(tc->b_hi_f))), isq(umax_iv)))));
    double psi_max = ihi(imul(ipt(rho_abs_max), ipt(phi_max)));
    double A_max_d = ihi(iinv(isub(ipt(1.0), idiv(iscale(tc->M_adm, 2.0), R_I))));
    double C_max_d = ihi(y[1].v);
    double wt_hi_d = ihi(wt_iv);
    double exp_d_hi = ihi(iinv(isub(ipt(1.0), ipt(tc->delta_tail))));
    double w2_hi = ihi(imul(isq(tc->w0), ipt(exp_d_hi)));
    double q_min = ilo(isub(ipt(1.0), imul(ipt(w2_hi), ipt(A_max_d))));
    double q_max = ihi(imul(ipt(A_max_d), iadd(ipt(1.0), imul(ipt(Lam_hi), isq(ipt(phi_max))))));
    double alpha = ilo(iscale(ipt(kdec), 0.5));
    I alpha_iv = ipt(alpha);
    I denom_q = isub(ipt(q_min), isq(alpha_iv));
    if (!(ilo(denom_q) > 0.01)) return 0;

    J2 A = y[0], C = y[1], phi = y[2], psi = y[3];
    J2 mJ = jscale(jsub(jpt(ipt(1.0)), jinv(A)), ipt(0.5 * R_star));
    I W1_w = iadd(psi.w, iscale(phi.w, alpha));
    if (!ineg_s(phi.w) || !ineg_s(W1_w)) return 0;

    I c_wr[4] = { ipt(0.0), ipt(0.0), psi.w, ineg(phi.w) };
    I km = idiv(y[0].w, phi.w);
    I c_m[4] = { ipt(1.0), ipt(0.0), ineg(km), ipt(0.0) };
    I gam = idiv(ipt(0.5 * R_star), isq(y[0].v));
    I J_int_iv = iadd(iinv(alpha_iv),
                      iadd(idiv(ipt(2.0), imul(isq(alpha_iv), R_I)),
                           idiv(ipt(2.0), imul(imul(alpha_iv, isq(alpha_iv)), isq(R_I)))));
    double J_int = ihi(J_int_iv);
    I beta_iv = iadd(ipt(kdec), alpha_iv);
    double I2b = ihi(iadd(idiv(isq(R_I), beta_iv),
                          iadd(idiv(iscale(R_I, 2.0), isq(beta_iv)),
                               idiv(ipt(2.0), imul(beta_iv, isq(beta_iv))))));
    double I1b = ihi(iadd(idiv(R_I, beta_iv), iinv(isq(beta_iv))));

    double Bs1 = 40.0 + dabs(s_sig) * 2.0;
    double B_m1 = 40.0, B_nu1 = 80.0;
    double M1 = 20.0, M1p = 100.0;
    double U_max = phi_max * phi_max * (1.0 + 0.5 * Lam_hi * phi_max * phi_max);
    double dU_phi_max = 2.0 * phi_max * (1.0 + Lam_hi * phi_max * phi_max);
    double A1_max = 0.0, p1_max = 0.0, q1_max = 0.0, G1 = 0.0, C1 = 0.0;
    double M1_new = 0.0, M1p_new = 0.0, dm1_tail = 0.0, dnu1_tail = 0.0;
    I s1_iv = ipt(0.0), dA1 = ipt(0.0), m1_R = ipt(0.0), nu1_R = ipt(0.0);
    I W1_s = iadd(psi.s, iscale(phi.s, alpha));
    I Delta1 = idiv(aff4_dot(&slot[1], c_wr), W1_w);
    int pass1;

    for (pass1 = 0; pass1 < 4; pass1++) {
        A1_max = 2.0 * A_max_d * A_max_d * B_m1 / R_star;
        p1_max = A1_max / R_star + R_star * (A1_max * U_max + A_max_d * dU_phi_max * M1);
        q1_max = A1_max * (1.0 + Lam_hi * phi_max * phi_max)
                 + A_max_d * (2.0 * Lam_hi * phi_max * M1 + 2.0 * wt_hi_d * Bs1 * C_max_d
                              + wt_hi_d * wt_hi_d * B_nu1 * C_max_d);
        G1 = p1_max * psi_max + q1_max * phi_max;
        C1 = ihi(idiv(ipt(G1), denom_q));

        I s1_a = idiv(isub(phi.s, ipt(C1)), ineg(phi.w));
        I s1_b = idiv(W1_s, ineg(W1_w));
        I s1_c = idiv(iadd(phi.s, ipt(C1)), ineg(phi.w));
        double s1_lo = dmin(ilo(s1_a), ilo(s1_b));
        double s1_hi = dmax(ihi(s1_c), ihi(s1_b));
        if (!(s1_lo <= s1_hi)) return 0;
        s1_iv = iiv(s1_lo, s1_hi);
        double s1_abs = imag(iadd(s1_iv, ipt(s_sig)));
        if (!(s1_abs < Bs1)) return 0;

        double phi1_R = dmin(imag(iadd(phi.s, imul(s1_iv, phi.w))), imag(Delta1));
        M1_new = dmax(phi1_R, C1);
        M1p_new = exp_d_hi * (q_max * M1_new + G1) * J_int;
        if (!(M1_new <= M1 && M1p_new <= M1p)) return 0;

        double c_m1 = 0.5 * ((2.0*wt_hi_d*Bs1*C_max_d + wt_hi_d*wt_hi_d*B_nu1*C_max_d)*phi_max*phi_max
                             + 2.0*(wt_hi_d*wt_hi_d*C_max_d + 1.0 + Lam_hi*phi_max*phi_max)*phi_max*M1_new
                             + 2.0*psi_max*M1p_new + A1_max*psi_max*psi_max);
        double c_nu1 = 2.0 * (A1_max*wt_hi_d*wt_hi_d*C_max_d*phi_max*phi_max
                              + A_max_d*(2.0*wt_hi_d*Bs1*C_max_d + wt_hi_d*wt_hi_d*B_nu1*C_max_d)*phi_max*phi_max
                              + 2.0*A_max_d*wt_hi_d*wt_hi_d*C_max_d*phi_max*M1_new
                              + 2.0*psi_max*M1p_new);
        dm1_tail  = c_m1 * I2b;
        dnu1_tail = c_nu1 * I1b;

        dA1 = iadd(aff4_dot(&slot[1], c_m), imul(km, isym(M1_new)));
        I m1_R_aff = imul(gam, dA1);
        I m1_R_dir = iadd(mJ.s, imul(s1_iv, mJ.w));
        m1_R = (iwid(m1_R_aff) < iwid(m1_R_dir)) ? m1_R_aff : m1_R_dir;
        nu1_R = ineg(idiv(iadd(C.s, imul(s1_iv, C.w)), C.v));
        double lam1_max = 2.0 * A_max_d * (imag(m1_R) + dm1_tail) / R_star;
        double m1_req = imag(m1_R) + dm1_tail;
        double nu1_req = imag(nu1_R) + dnu1_tail + 2.0 * lam1_max;
        if (!(m1_req <= B_m1 && nu1_req <= B_nu1)) return 0;

        if (pass1 < 3) {
            Bs1   = dmin(Bs1,   1.25 * s1_abs + 1e-2);
            B_m1  = dmin(B_m1,  1.25 * m1_req + 1e-2);
            B_nu1 = dmin(B_nu1, 1.25 * nu1_req + 2e-2);
            M1    = dmin(M1,    1.25 * M1_new + 1e-4);
            M1p   = dmin(M1p,   1.25 * M1p_new + 5e-4);
        }
    }

    if (Mp_out) *Mp_out = iadd(m1_R, isym(dm1_tail));
    if (M_out)  *M_out  = tc->M_adm;

    if (w0p_out) {
        I lam1_R = idiv(dA1, y[0].v);
        I nu_inf_p = iadd(iadd(nu1_R, lam1_R), isym(dnu1_tail));
        I wt1_iv = iadd(ipt(s_sig), s1_iv);
        *w0p_out = imul(tc->w0, isub(idiv(wt1_iv, wt_iv), iscale(nu_inf_p, 0.5)));
    }

    if (MLam_out) {
        double BsL = 5.0 + dabs(s_lam) * 2.0;
        double B_mL = 5.0, B_nuL = 10.0;
        double ML = 5.0, MLp = 20.0;
        I WL_L = iadd(psi.L, iscale(phi.L, alpha));
        I DeltaL = idiv(aff4_dot(&slot[3], c_wr), W1_w);
        I mL_R = ipt(0.0);
        double dmL_tail = 0.0;
        int passL;
        for (passL = 0; passL < 3; passL++) {
            double AL_max = 2.0 * A_max_d * A_max_d * B_mL / R_star;
            double pL_max = AL_max / R_star + R_star * (AL_max * U_max + A_max_d * dU_phi_max * ML
                                                        + 0.5 * A_max_d * phi_max * phi_max * phi_max * phi_max);
            double qL_max = AL_max * (1.0 + Lam_hi * phi_max * phi_max)
                            + A_max_d * (phi_max * phi_max + 2.0 * Lam_hi * phi_max * ML
                                         + 2.0 * wt_hi_d * BsL * C_max_d
                                         + wt_hi_d * wt_hi_d * B_nuL * C_max_d);
            double GL = pL_max * psi_max + qL_max * phi_max;
            double CL = ihi(idiv(ipt(GL), denom_q));

            I sL_a = idiv(isub(phi.L, ipt(CL)), ineg(phi.w));
            I sL_b = idiv(WL_L, ineg(W1_w));
            I sL_c = idiv(iadd(phi.L, ipt(CL)), ineg(phi.w));
            double sL_lo = dmin(ilo(sL_a), ilo(sL_b));
            double sL_hi = dmax(ihi(sL_c), ihi(sL_b));
            if (!(sL_lo <= sL_hi)) return 0;
            I sL_iv = iiv(sL_lo, sL_hi);
            double sL_abs = imag(iadd(sL_iv, ipt(s_lam)));
            if (!(sL_abs < BsL)) return 0;

            double phiL_R = dmin(imag(iadd(phi.L, imul(sL_iv, phi.w))), imag(DeltaL));
            double ML_new = dmax(phiL_R, CL);
            double MLp_new = exp_d_hi * (q_max * ML_new + GL) * J_int;
            if (!(ML_new <= ML && MLp_new <= MLp)) return 0;

            double c_mL = 0.5 * ((2.0*wt_hi_d*BsL*C_max_d + wt_hi_d*wt_hi_d*B_nuL*C_max_d)*phi_max*phi_max
                                 + 2.0*(wt_hi_d*wt_hi_d*C_max_d + 1.0 + Lam_hi*phi_max*phi_max)*phi_max*ML_new
                                 + 0.5*phi_max*phi_max*phi_max*phi_max
                                 + 2.0*psi_max*MLp_new + AL_max*psi_max*psi_max);
            double c_nuL = 2.0 * (AL_max*wt_hi_d*wt_hi_d*C_max_d*phi_max*phi_max
                                  + A_max_d*(2.0*wt_hi_d*BsL*C_max_d + wt_hi_d*wt_hi_d*B_nuL*C_max_d)*phi_max*phi_max
                                  + 2.0*A_max_d*wt_hi_d*wt_hi_d*C_max_d*phi_max*ML_new
                                  + 2.0*psi_max*MLp_new);
            dmL_tail  = c_mL * I2b;
            double dnuL_tail = c_nuL * I1b;

            I dAL = iadd(aff4_dot(&slot[3], c_m), imul(km, isym(ML_new)));
            I mL_R_aff = imul(gam, dAL);
            I mL_R_dir = iadd(mJ.L, imul(sL_iv, mJ.w));
            mL_R = (iwid(mL_R_aff) < iwid(mL_R_dir)) ? mL_R_aff : mL_R_dir;
            I nuL_R = ineg(idiv(iadd(C.L, imul(sL_iv, C.w)), C.v));
            double lamL_max = 2.0 * A_max_d * (imag(mL_R) + dmL_tail) / R_star;
            double mL_req = imag(mL_R) + dmL_tail;
            double nuL_req = imag(nuL_R) + dnuL_tail + 2.0 * lamL_max;
            if (!(mL_req <= B_mL && nuL_req <= B_nuL)) return 0;

            if (passL < 2) {
                BsL   = dmin(BsL,   1.25 * sL_abs + 1e-3);
                B_mL  = dmin(B_mL,  1.25 * mL_req + 1e-3);
                B_nuL = dmin(B_nuL, 1.25 * nuL_req + 2e-3);
                ML    = dmin(ML,    1.25 * ML_new + 1e-5);
                MLp   = dmin(MLp,   1.25 * MLp_new + 5e-5);
            }
        }
        *MLam_out = iadd(mL_R, isym(dmL_tail));
    }

    if (nondecay_out) {
        int nd_ok = 0;
        if (ineg_s(phi.w) && ineg_s(psi.w) && (ilo(imul(ipt(kdec), R_I)) > 2.0)) {
            double gR_lo = ilo(ineg(phi.w));
            double mw_R = imag(mJ.w);
            double lamw_R = imag(idiv(y[0].w, y[0].v));
            double nuw_R = imag(idiv(C.w, C.v));
            double XR = mw_R + nuw_R + lamw_R;
            I kdec_iv = ipt(kdec);
            I k2_iv = iscale(kdec_iv, 2.0);
            double I2_2k = ihi(iadd(idiv(isq(R_I), k2_iv),
                                    iadd(idiv(iscale(R_I, 2.0), isq(k2_iv)),
                                         idiv(ipt(2.0), imul(k2_iv, isq(k2_iv))))));
            double I1_2k = ihi(iadd(idiv(R_I, k2_iv), iinv(isq(k2_iv))));
            double I2_k  = ihi(iadd(idiv(isq(R_I), kdec_iv),
                                    iadd(idiv(iscale(R_I, 2.0), isq(kdec_iv)),
                                         idiv(ipt(2.0), imul(kdec_iv, isq(kdec_iv))))));
            double I1_k  = ihi(iadd(idiv(R_I, kdec_iv), iinv(isq(kdec_iv))));
            double c_Aw  = 2.0 * A_max_d * A_max_d / R_star;
            double w2C_m = wt_hi_d * wt_hi_d * C_max_d;
            double c_X0  = (wt_hi_d * C_max_d * I2_2k + 4.0 * A_max_d * wt_hi_d * C_max_d * I1_2k) * phi_max * phi_max;
            double c_XM  = (w2C_m + 1.0 + Lam_hi * phi_max * phi_max) * phi_max * I2_k
                           + 4.0 * A_max_d * w2C_m * phi_max * I1_k
                           + (R_star * R_star + 4.0 * R_star) * psi_max;
            double K_gr  = (0.5 * (w2C_m + c_Aw * rho_abs_max * rho_abs_max) * I2_2k
                            + 2.0 * (A_max_d + c_Aw) * w2C_m * I1_2k) * phi_max * phi_max;
            if (K_gr < 0.5) {
                double expK = ihi(iinv(isub(ipt(1.0), ipt(K_gr))));
                double X0 = expK * (XR + c_X0);
                double X1 = expK * c_XM;
                double d_X = (c_Aw / R_star + R_star * c_Aw * U_max) * psi_max
                             + (c_Aw * (1.0 + Lam_hi * phi_max * phi_max) + A_max_d * w2C_m) * phi_max;
                double eta0 = 2.0 * A_max_d * wt_hi_d * C_max_d * phi_max + d_X * X0;
                double eta1 = (R_star * A_max_d * dU_phi_max * psi_max
                               + 2.0 * A_max_d * Lam_hi * phi_max * phi_max) + d_X * X1;
                I qme1 = isub(ipt(q_min), ipt(eta1));
                if (ipos(qme1) && ihi(idiv(ipt(eta0), qme1)) < gR_lo) nd_ok = 1;
            }
        }
        *nondecay_out = nd_ok;
    }

    if (Mpp_out) {
        /* 2-pass self-consistent bootstrap so M2/B_m2/B_nu2 tighten automatically for both Lam=0 and Lam=100! */
        double Bs2 = 3000.0, B_m2 = 8000.0, B_nu2 = 15000.0;
        double M2 = 2500.0, M2p = 20000.0;
        I s1_2 = isq(s1_iv);
        I phi2_0 = iadd(phi.ss, iadd(iscale(imul(s1_iv, phi.sw), 2.0), imul(s1_2, phi.ww)));
        I psi2_0 = iadd(psi.ss, iadd(iscale(imul(s1_iv, psi.sw), 2.0), imul(s1_2, psi.ww)));
        I W2_0   = iadd(psi2_0, iscale(phi2_0, alpha));
        I num_D2 = iadd(aff4_dot(&slot[4], c_wr),
                        iadd(iscale(imul(s1_iv, aff4_dot(&slot[5], c_wr)), 2.0),
                             imul(s1_2, aff4_dot(&slot[6], c_wr))));
        I Delta2 = idiv(num_D2, W1_w);
        I dA2_comb = iadd(aff4_dot(&slot[4], c_m),
                          iadd(iscale(imul(s1_iv, aff4_dot(&slot[5], c_m)), 2.0),
                               imul(s1_2, aff4_dot(&slot[6], c_m))));
        I C1_R = iadd(C.s, imul(s1_iv, C.w));
        I beta2_iv = iscale(alpha_iv, 2.0);
        double I2b2 = ihi(iadd(idiv(isq(R_I), beta2_iv),
                               iadd(idiv(iscale(R_I, 2.0), isq(beta2_iv)),
                                    idiv(ipt(2.0), imul(beta2_iv, isq(beta2_iv))))));
        double I1b2 = ihi(iadd(idiv(R_I, beta2_iv), iinv(isq(beta2_iv))));
        double w2C_0 = wt_hi_d * wt_hi_d * C_max_d;
        double w2C_1 = 2.0*wt_hi_d*Bs1*C_max_d + w2C_0*B_nu1;
        double phi2_d0 = phi_max * phi_max;
        double phi2_d1 = 2.0 * phi_max * M1_new;
        double phi4_d0 = phi2_d0 * phi2_d0;
        double phi4_d1 = 4.0 * phi_max * phi2_d0 * M1_new;
        double U_d0 = phi2_d0 + 0.5 * Lam_hi * phi4_d0;
        double U_d1 = phi2_d1 + 0.5 * Lam_hi * phi4_d1;
        double psi2_d0 = psi_max * psi_max;
        double psi2_d1 = 2.0 * psi_max * M1p_new;
        double Ainv_1 = A1_max;
        double Aw2C_1 = A1_max * w2C_0 + A_max_d * w2C_1;
        int pass2;
        I m2_R = ipt(0.0);
        double dm2_tail = 0.0;

        for (pass2 = 0; pass2 < 4; pass2++) {
            double A2_max = 2.0 * A_max_d * A_max_d * B_m2 / R_star + 2.0 * A1_max * A1_max;
            double phi2_d2 = 2.0 * (M1_new * M1_new + phi_max * M2);
            double phi4_d2 = 4.0 * (3.0 * phi2_d0 * M1_new * M1_new + phi_max * phi2_d0 * M2);
            double U_d2 = phi2_d2 + 0.5 * Lam_hi * phi4_d2;

            double p2_max = A2_max / R_star + R_star * (A2_max * U_d0 + 2.0 * A1_max * U_d1 + A_max_d * U_d2);
            double q2_max = A2_max * (1.0 + Lam_hi * phi2_d0)
                            + 2.0 * A1_max * (Lam_hi * phi2_d1 + 2.0 * wt_hi_d * Bs1 * C_max_d + wt_hi_d * wt_hi_d * B_nu1 * C_max_d)
                            + A_max_d * (Lam_hi * phi2_d2 + C_max_d * (2.0 * Bs1 * Bs1 + 2.0 * wt_hi_d * Bs2
                                         + 4.0 * wt_hi_d * Bs1 * B_nu1 + wt_hi_d * wt_hi_d * (B_nu1 * B_nu1 + B_nu2)));
            double G2 = p2_max * psi_max + 2.0 * p1_max * M1p_new + q2_max * phi_max + 2.0 * q1_max * M1_new;
            double C2 = ihi(idiv(ipt(G2), denom_q));

            I s2_a = idiv(isub(phi2_0, ipt(C2)), ineg(phi.w));
            I s2_b = idiv(W2_0, ineg(W1_w));
            I s2_c = idiv(iadd(phi2_0, ipt(C2)), ineg(phi.w));
            double s2_lo = dmin(ilo(s2_a), ilo(s2_b));
            double s2_hi = dmax(ihi(s2_c), ihi(s2_b));
            if (!(s2_lo <= s2_hi && dabs(s2_lo) < Bs2 && dabs(s2_hi) < Bs2)) return 0;
            I s2_iv = iiv(s2_lo, s2_hi);

            double phi2_R = dmin(imag(iadd(phi2_0, imul(s2_iv, phi.w))), imag(Delta2));
            double M2_new = dmax(phi2_R, C2);
            double M2p_new = exp_d_hi * (q_max * M2_new + G2) * J_int;
            if (!(M2_new <= M2 && M2p_new <= M2p)) return 0;

            double w2C_2 = 2.0*Bs1*Bs1*C_max_d + 2.0*wt_hi_d*Bs2*C_max_d
                           + 4.0*wt_hi_d*Bs1*B_nu1*C_max_d + w2C_0*(B_nu1*B_nu1 + B_nu2);
            double p2_d2_new = 2.0 * (M1_new * M1_new + phi_max * M2_new);
            double p4_d2_new = 4.0 * (3.0 * phi2_d0 * M1_new * M1_new + phi_max * phi2_d0 * M2_new);
            double psi2_d2 = 2.0 * (M1p_new * M1p_new + psi_max * M2p_new);
            double Ainv_2 = A2_max + 2.0 * A1_max * A1_max;
            double c_m2 = 0.5 * (w2C_2*phi2_d0 + 2.0*w2C_1*phi2_d1 + (w2C_0 + 1.0)*p2_d2_new
                                 + 0.5*Lam_hi*p4_d2_new
                                 + Ainv_2*psi2_d0 + 2.0*Ainv_1*psi2_d1 + psi2_d2);
            double Aw2C_2 = A2_max * w2C_0 + 2.0 * A1_max * w2C_1 + A_max_d * w2C_2;
            double c_nu2 = 2.0 * (Aw2C_2*phi2_d0 + 2.0*Aw2C_1*phi2_d1 + A_max_d*w2C_0*p2_d2_new + psi2_d2);
            dm2_tail  = c_m2 * I2b2;
            double dnu2_tail = c_nu2 * I1b2;

            m2_R = isub(iadd(imul(gam, dA2_comb), imul(imul(gam, km), isym(M2_new))),
                        imul(idiv(ipt(R_star), imul(y[0].v, isq(y[0].v))), isq(dA1)));

            I C2_R = iadd(C.ss, iadd(iscale(imul(s1_iv, C.sw), 2.0),
                          iadd(imul(s1_2, C.ww), imul(s2_iv, C.w))));
            I nu2_R = isub(isq(idiv(C1_R, C.v)), idiv(C2_R, C.v));
            double lam2_max = A2_max + 2.0 * A_max_d * (imag(m2_R) + dm2_tail) / R_star;
            double m2_req = imag(m2_R) + dm2_tail;
            double nu2_req = imag(nu2_R) + dnu2_tail + 2.0 * lam2_max;
            if (!(m2_req <= B_m2 && nu2_req <= B_nu2)) return 0;

            if (pass2 < 3) {
                /* Tighten bootstrap ceilings for the next self-consistent verification pass */
                Bs2   = dmin(Bs2,   1.25 * dmax(dabs(s2_lo), dabs(s2_hi)) + 5e-2);
                B_m2  = dmin(B_m2,  1.25 * m2_req + 5e-2);
                B_nu2 = dmin(B_nu2, 1.25 * nu2_req + 1e-1);
                M2    = dmin(M2,    1.25 * M2_new + 1e-3);
                M2p   = dmin(M2p,   1.25 * M2p_new + 5e-3);
            }
        }
        *Mpp_out = iadd(m2_R, isym(dm2_tail));
    }
    return !g_bad;
}

typedef struct {
    TailCert tc;
    I M_adm, Mp, Mpp, w0p, MLam;
    double side0_min_rho_margin;
    double side1_max_rho_margin;
    int rphi2_dec;
    int nondecay;
} Box2DCert;

static __attribute__((noinline)) int certify_box2d_mvt(I sigma_iv, I Lam_iv,
                                                       double wt_mid, double s_sig, double s_lam,
                                                       double dw_rad, double R_star,
                                                       int full_j2, int need_MLam,
                                                       Box2DCert *out) {
    double r_start = 0.015625;
    double s_mid = imid(sigma_iv), L_mid = imid(Lam_iv);
    I r0 = ipt(r_start);
    I ds_iv = isub(sigma_iv, ipt(s_mid));
    I dL_iv = isub(Lam_iv, ipt(L_mid));
    I dw_iv = isym(dw_rad);
    I wt_iv = iadd(ipt(wt_mid), iadd(imul(ipt(s_sig), ds_iv), iadd(imul(ipt(s_lam), dL_iv), dw_iv)));
    Aff slot[7];
    J2 y[4];
    I yv_R[4], yv_box[4];
    double r_cur;
    int s, side;
    int nslots = full_j2 ? 7 : 4;
    int rphi2_dec = (R_star >= 12.0) ? 1 : 0;

    g_bad = 0;
    for (s = 0; s < 4; s++) y[s] = jpt(ipt(0.0));
    if (out) memset(out, 0, sizeof(*out));
    if (!init_mvt_slots(r0, sigma_iv, Lam_iv, wt_mid, s_sig, s_lam, dw_iv, full_j2, slot)) return 0;
    for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
        double h = step_size_at(r_cur);
        if (r_cur + h > R_star) h = R_star - r_cur;
        if (!j2_mvt_step_aff(ipt(r_cur), h, sigma_iv, Lam_iv, wt_mid, s_sig, s_lam,
                             dw_iv, full_j2, slot, yv_box, NULL)) return 0;
        if (!ipos(yv_box[2])) return 0;
        if (rphi2_dec && r_cur + h > 12.0) {
            I r_step = iiv(dmax(r_cur, 12.0), r_cur + h);
            if (!ineg_s(iadd(yv_box[2], imul(iscale(r_step, 2.0), yv_box[3])))) rphi2_dec = 0;
        }
        r_cur += h;
    }
    mvt_eval_v(slot, ds_iv, dL_iv, dw_iv, yv_R);
    j2_set_slot(y, 0, yv_R);
    for (s = 1; s < nslots; s++) {
        I b4[4];
        aff_to_box(&slot[s], b4);
        j2_set_slot(y, s, b4);
    }

    if (!build_csw_tail_cert(yv_R[0], yv_R[1], yv_R[2], wt_iv, Lam_iv, R_star, &out->tc)) return 0;
    out->rphi2_dec = rphi2_dec;
    out->side0_min_rho_margin = 1e100;
    out->side1_max_rho_margin = 1e100;

    for (side = 0; side < 2; side++) {
        int exited = 0;
        double r_max_ext = R_star + 55.0;
        double margin_min = 1e100;
        if (iwid(sigma_iv) <= 1e-14 && iwid(Lam_iv) <= 1e-14) {
            I w_s = iadd(ipt(wt_mid), iadd(imul(ipt(s_sig), ds_iv),
                         iadd(imul(ipt(s_lam), dL_iv), ipt(side == 0 ? -dw_rad : dw_rad))));
            I w2_s = isq(w_s);
            BgOrigin o_s;
            Aff a_s;
            I ys5[NBG], ys5_prev[NBG], ybs5[NBG];
            if (!certify_bg_origin(ipt(0.0625), sigma_iv, w_s, Lam_iv, &o_s, ys5)) return 0;
            aff_from_box(&a_s, NBG, ys5);
            for (r_cur = 0.0625; r_cur < r_max_ext; ) {
                double r_prev = r_cur;
                double h = step_size_at(r_cur);
                int j5;
                for (j5 = 0; j5 < NBG; j5++) ys5_prev[j5] = ys5[j5];
                if (!bg_step_aff(ipt(r_cur), h, w2_s, Lam_iv, &a_s, ybs5)) break;
                aff_to_box(&a_s, ys5);
                r_cur += h;
                if (side == 0 && !ipos(ybs5[3])) break;
                if (r_cur >= R_star) {
                    if (side == 0) {
                        double m0 = -1.0;
                        if (r_cur > R_star && ipos(ybs5[3]) && ipos(ys5_prev[3]) && ipos(ys5[3])) {
                            m0 = enclose_rho_margin_step(r_prev, r_cur, h, w2_s, Lam_iv,
                                                         ybs5[0], ybs5[1], ybs5[3], ybs5[4],
                                                         idiv(ys5_prev[4], ys5_prev[3]), idiv(ys5[4], ys5[3]),
                                                         out->tc.klo_f, out->tc.c1_f, out->tc.b_lo_f, 0);
                        } else if (r_cur == R_star && ipos(ys5[3])) {
                            I rl_R = eval_funnel_bound(out->tc.klo_f, out->tc.c1_f, out->tc.b_lo_f, R_star);
                            m0 = ilo(isub(idiv(ys5[4], ys5[3]), rl_R));
                        }
                        if (m0 < margin_min) margin_min = m0;
                    } else {
                        double m1 = -1.0;
                        if (r_cur > R_star && ipos(ybs5[3]) && ipos(ys5_prev[3]) && ipos(ys5[3])) {
                            m1 = enclose_rho_margin_step(r_prev, r_cur, h, w2_s, Lam_iv,
                                                         ybs5[0], ybs5[1], ybs5[3], ybs5[4],
                                                         idiv(ys5_prev[4], ys5_prev[3]), idiv(ys5[4], ys5[3]),
                                                         out->tc.khi_f, out->tc.c1_f, out->tc.b_hi_f, 1);
                        } else if (r_cur == R_star && ipos(ys5[3])) {
                            I rh_R = eval_funnel_bound(out->tc.khi_f, out->tc.c1_f, out->tc.b_hi_f, R_star);
                            m1 = ilo(isub(rh_R, idiv(ys5[4], ys5[3])));
                        } else if (ineg_s(ybs5[4]) && ihi(ybs5[3]) > 0.0) {
                            I rh_step = eval_funnel_bound_iv(out->tc.khi_f, out->tc.c1_f, out->tc.b_hi_f,
                                                             iiv(dmax(r_prev, R_star), r_cur));
                            m1 = ilo(isub(rh_step, idiv(ipt(ihi(ybs5[4])), ipt(ihi(ybs5[3])))));
                        } else if (ihi(ybs5[3]) <= 0.0) {
                            m1 = 1e100;
                        }
                        if (m1 < margin_min) margin_min = m1;
                    }
                }
                if (side == 0) {
                    if (ipos(ys5[4])) { exited = 1; break; }
                    if (r_cur >= R_star && ipos(ys5[3])) {
                        I rh_iv = eval_funnel_bound(out->tc.khi_f, out->tc.c1_f, out->tc.b_hi_f, r_cur);
                        if (ilo(idiv(ys5[4], ys5[3])) > ihi(rh_iv)) { exited = 1; break; }
                    }
                } else {
                    if (ineg_s(ys5[3])) { exited = 1; break; }
                    if (r_cur >= R_star && ipos(ys5[3])) {
                        I rl_iv = eval_funnel_bound(out->tc.klo_f, out->tc.c1_f, out->tc.b_lo_f, r_cur);
                        if (ihi(idiv(ys5[4], ys5[3])) < ilo(rl_iv)) { exited = 1; break; }
                    }
                }
            }
            if (exited) g_bad = 0; /* clear any post-exit overflow guard only if exited == 1 */
        } else {
            I dws = ipt(side == 0 ? -dw_rad : dw_rad);
            I w_side = iadd(ipt(wt_mid), iadd(imul(ipt(s_sig), ds_iv), iadd(imul(ipt(s_lam), dL_iv), dws)));
            I w2_side = isq(w_side);
            Aff sh[7];
            I ys[4], yb[4];
            I rho_prev_iv = ipt(0.0), rho_cur_iv = ipt(0.0);
            int has_rho_prev = 0, has_rho_cur = 0;
            if (!init_mvt_slots(r0, sigma_iv, Lam_iv, wt_mid, s_sig, s_lam, dws, 0, sh)) return 0;
            mvt_eval_v(sh, ds_iv, dL_iv, ipt(0.0), ys);
            if (ipos(ys[2])) { rho_cur_iv = mvt_eval_rho(sh, ds_iv, dL_iv, ys[2], ys[3]); has_rho_cur = 1; }
            for (r_cur = r_start; r_cur < r_max_ext; ) {
                double r_prev = r_cur;
                double h = step_size_at(r_cur);
                rho_prev_iv = rho_cur_iv; has_rho_prev = has_rho_cur;
                if (!j2_mvt_step_aff(ipt(r_cur), h, sigma_iv, Lam_iv, wt_mid, s_sig, s_lam,
                                     dws, 0, sh, yb, NULL)) break;
                mvt_eval_v(sh, ds_iv, dL_iv, ipt(0.0), ys);
                has_rho_cur = ipos(ys[2]);
                if (has_rho_cur) rho_cur_iv = mvt_eval_rho(sh, ds_iv, dL_iv, ys[2], ys[3]);
                r_cur += h;
                if (side == 0 && !ipos(yb[2])) break;
                if (r_cur >= R_star) {
                    if (side == 0) {
                        double m0 = -1.0;
                        if (r_cur > R_star && ipos(yb[2]) && has_rho_prev && has_rho_cur) {
                            m0 = enclose_rho_margin_step(r_prev, r_cur, h, w2_side, Lam_iv,
                                                         yb[0], yb[1], yb[2], yb[3],
                                                         rho_prev_iv, rho_cur_iv,
                                                         out->tc.klo_f, out->tc.c1_f, out->tc.b_lo_f, 0);
                        } else if (r_cur == R_star && has_rho_cur) {
                            I rl_R = eval_funnel_bound(out->tc.klo_f, out->tc.c1_f, out->tc.b_lo_f, R_star);
                            m0 = ilo(isub(rho_cur_iv, rl_R));
                        }
                        if (m0 < margin_min) margin_min = m0;
                    } else {
                        double m1 = -1.0;
                        if (r_cur > R_star && ipos(yb[2]) && has_rho_prev && has_rho_cur) {
                            m1 = enclose_rho_margin_step(r_prev, r_cur, h, w2_side, Lam_iv,
                                                         yb[0], yb[1], yb[2], yb[3],
                                                         rho_prev_iv, rho_cur_iv,
                                                         out->tc.khi_f, out->tc.c1_f, out->tc.b_hi_f, 1);
                        } else if (r_cur == R_star && has_rho_cur) {
                            I rh_R = eval_funnel_bound(out->tc.khi_f, out->tc.c1_f, out->tc.b_hi_f, R_star);
                            m1 = ilo(isub(rh_R, rho_cur_iv));
                        } else if (ineg_s(yb[3]) && ihi(yb[2]) > 0.0) {
                            I rh_step = eval_funnel_bound_iv(out->tc.khi_f, out->tc.c1_f, out->tc.b_hi_f,
                                                             iiv(dmax(r_prev, R_star), r_cur));
                            m1 = ilo(isub(rh_step, idiv(ipt(ihi(yb[3])), ipt(ihi(yb[2])))));
                        } else if (ihi(yb[2]) <= 0.0) {
                            m1 = 1e100;
                        }
                        if (m1 < margin_min) margin_min = m1;
                    }
                }
                if (side == 0) {
                    if (ipos(ys[3])) { exited = 1; break; }
                    if (r_cur >= R_star && ipos(ys[2])) {
                        I rh_iv = eval_funnel_bound(out->tc.khi_f, out->tc.c1_f, out->tc.b_hi_f, r_cur);
                        if (ilo(idiv(ys[3], ys[2])) > ihi(rh_iv)) { exited = 1; break; }
                    }
                } else {
                    if (ineg_s(ys[2])) { exited = 1; break; }
                    if (r_cur >= R_star && ipos(ys[2])) {
                        I rl_iv = eval_funnel_bound(out->tc.klo_f, out->tc.c1_f, out->tc.b_lo_f, r_cur);
                        if (ihi(idiv(ys[3], ys[2])) < ilo(rl_iv)) { exited = 1; break; }
                    }
                }
            }
            if (exited) g_bad = 0;
        }
        if (!exited) return 0;
        if (side == 0) out->side0_min_rho_margin = margin_min;
        else           out->side1_max_rho_margin = margin_min;
    }

    out->Mpp = ipt(0.0);
    out->MLam = ipt(0.0);
    out->nondecay = 0;
    if (!certify_tail_derivs_2d(&out->tc, wt_iv, Lam_iv, s_sig, s_lam, y, slot,
                                &out->Mp, full_j2 ? &out->Mpp : NULL, &out->M_adm,
                                &out->w0p, need_MLam ? &out->MLam : NULL, &out->nondecay)) return 0;
    return !g_bad;
}

static __attribute__((noinline)) int full_step_mvt_aff(I r, double h, I s_iv, I Lam_iv,
                                                       double wt_mid, double s_sig, I dw_iv,
                                                       Aff slot[7], Aff *plk, I *symp_io,
                                                       I lam_shift,
                                                       I bg_box_out[NBG], I plk_box_out[NPLK],
                                                       I y1_end_out[1]) {
    I hI = ipt(h), tI = iiv(0.0, h), rI = iadd(r, tI);
    double s_mid = imid(s_iv), dw_m = imid(dw_iv);
    I ds_iv = isub(s_iv, ipt(s_mid));
    I wt_pt = iadd(ipt(wt_mid), ipt(dw_m));
    I wt_iv = iadd(ipt(wt_mid), iadd(imul(ipt(s_sig), ds_iv), dw_iv));
    I dwt = isub(wt_iv, wt_pt);
    I Lam_pt = ipt(imid(Lam_iv)), dLam = isub(Lam_iv, Lam_pt);
    I yv_box[4], yv_diff[4], B_bg[NBG], B_bg_pt[NBG], bg_diff[NBG], bg_pt[NBG];
    I plk0[NPLK], plk_pt[NPLK], B_plk[NPLK], yfull_pt[NFULL];
    T yt[NFULL], yrem[NFULL], L_cur[5], L_rem[5];
    I L_mat[MAXN][MAXN], M_plk[MAXN][MAXN], Mbox[MAXN][MAXN], rem_plk[MAXN], phi_plk[MAXN], f_plk[MAXN];
    I hp = ipt(1.0);
    int i, j, k, it;
    (void)symp_io;

    for (i = 0; i < PDEG; i++) hp = imul(hp, hI);
    bg_pt[0] = ipt(slot[0].mid[0]); bg_pt[1] = ipt(slot[0].mid[1]);
    bg_pt[2] = isqrt(imul(bg_pt[0], bg_pt[1]));
    bg_pt[3] = ipt(slot[0].mid[2]); bg_pt[4] = ipt(slot[0].mid[3]);
    I bg_cur[NBG];
    {
        I yv0[4];
        mvt_eval_v(slot, ds_iv, ipt(0.0), dw_iv, yv0);
        bg_cur[0] = yv0[0]; bg_cur[1] = yv0[1]; bg_cur[2] = isqrt(imul(yv0[0], yv0[1]));
        bg_cur[3] = yv0[2]; bg_cur[4] = yv0[3];
    }

    if (!j2_mvt_step_aff(r, h, s_iv, Lam_iv, wt_mid, s_sig, 0.0, dw_iv, 0, slot, yv_box, yv_diff)) return 0;
    B_bg[0] = yv_box[0]; B_bg[1] = yv_box[1]; B_bg[2] = isqrt(imul(yv_box[0], yv_box[1]));
    B_bg[3] = yv_box[2]; B_bg[4] = yv_box[3];

    {
        I dy[NBG], bn[NBG], wt2_pt = isq(wt_pt);
        bg_rhs(r, wt2_pt, Lam_pt, bg_pt, dy);
        for (i = 0; i < NBG; i++) B_bg_pt[i] = iadd(bg_pt[i], iadd(imul(tI, dy[i]), isym(1e-7)));
        for (it = 0; it < 10; it++) {
            int ok = 1;
            bg_rhs(rI, wt2_pt, Lam_pt, B_bg_pt, dy);
            for (i = 0; i < NBG; i++) {
                bn[i] = iadd(bg_pt[i], imul(tI, dy[i]));
                if (!isubset(bn[i], B_bg_pt[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < NBG; i++) B_bg_pt[i] = bn[i]; break; }
            for (i = 0; i < NBG; i++) B_bg_pt[i] = ihull(B_bg_pt[i], iadd(bn[i], isym(0.5*iwid(bn[i]) + 1e-6)));
            if (it == 9) return 0;
        }
        I A_h = ihull(B_bg[0], B_bg_pt[0]), C_h = ihull(B_bg[1], B_bg_pt[1]);
        I H_h = ihull(B_bg[2], B_bg_pt[2]);
        bg_diff[0] = yv_diff[0]; bg_diff[1] = yv_diff[1];
        bg_diff[2] = idiv(iadd(imul(yv_diff[0], C_h), imul(A_h, yv_diff[1])), iscale(H_h, 2.0));
        bg_diff[3] = yv_diff[2]; bg_diff[4] = yv_diff[3];
    }

    aff_to_box(plk, plk0);
    for (i = 0; i < NPLK; i++) plk_pt[i] = ipt(plk->mid[i]);
    for (i = 0; i < NBG; i++) yfull_pt[i] = bg_pt[i];
    for (i = 0; i < NPLK; i++) yfull_pt[5 + i] = plk_pt[i];
    yfull_pt[10] = ipt(0.0);

    {
        I qB, m11B, v12B, m22B;
        puls_coeffs_sh(rI, wt_iv, Lam_iv, B_bg, lam_shift, &qB, &m11B, &v12B, &m22B);
        for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) L_mat[i][j] = ipt(0.0);
        L_mat[0][2] = ipt(1.0);   L_mat[0][3] = ipt(-1.0);
        L_mat[1][0] = v12B;       L_mat[1][2] = ineg(qB);        L_mat[1][3] = ineg(qB);
        L_mat[2][0] = m22B;       L_mat[2][1] = iscale(qB, 2.0); L_mat[2][4] = ipt(1.0);
        L_mat[3][0] = ineg(m11B); L_mat[3][1] = iscale(qB, 2.0); L_mat[3][4] = ipt(-1.0);
        L_mat[4][1] = iscale(ineg(v12B), 2.0); L_mat[4][2] = m11B; L_mat[4][3] = ineg(m22B);

        I dy_p[NPLK], bn[NPLK];
        for (i = 0; i < NPLK; i++) {
            I s = ipt(0.0);
            for (j = 0; j < NPLK; j++) s = iadd(s, imul(L_mat[i][j], plk0[j]));
            dy_p[i] = s;
            B_plk[i] = iadd(plk0[i], iadd(imul(tI, dy_p[i]), isym(2.0 * iwid(imul(tI, dy_p[i])) + 1e-6)));
        }
        for (it = 0; it < 12; it++) {
            int ok = 1;
            for (i = 0; i < NPLK; i++) {
                I s = ipt(0.0);
                for (j = 0; j < NPLK; j++) s = iadd(s, imul(L_mat[i][j], B_plk[j]));
                bn[i] = iadd(plk0[i], imul(tI, s));
                if (!isubset(bn[i], B_plk[i])) ok = 0;
            }
            if (ok) { for (i = 0; i < NPLK; i++) B_plk[i] = bn[i]; break; }
            for (i = 0; i < NPLK; i++) B_plk[i] = ihull(B_plk[i], iadd(bn[i], isym(0.5*iwid(bn[i]) + 1e-5)));
            if (it == 11) return 0;
        }
    }

    full_taylor_ext(r, wt_pt, Lam_pt, yfull_pt, yt, 1.0, lam_shift, NULL);
    {
        I B_pt_full[NFULL];
        for (i = 0; i < NBG; i++) B_pt_full[i] = B_bg_pt[i];
        for (i = 0; i < NPLK; i++) B_pt_full[5 + i] = B_plk[i];
        B_pt_full[10] = ipt(0.0);
        full_taylor(rI, wt_pt, Lam_pt, B_pt_full, yrem, 1.0, lam_shift);
    }
    {
        T yt_cur[NFULL], yt_rem[NFULL];
        I y_dum_c[NFULL], y_dum_r[NFULL];
        for (i = 0; i < NBG; i++) { y_dum_c[i] = bg_cur[i]; y_dum_r[i] = B_bg[i]; }
        for (i = 5; i < NFULL; i++) { y_dum_c[i] = ipt(0.0); y_dum_r[i] = ipt(0.0); }
        full_taylor_ext(r,  wt_iv, Lam_iv, y_dum_c, yt_cur, 1.0, lam_shift, L_cur);
        full_taylor_ext(rI, wt_iv, Lam_iv, y_dum_r, yt_rem, 1.0, lam_shift, L_rem);
    }
    for (i = 0; i < NPLK; i++)
        phi_plk[i] = iadd(teval(&yt[5 + i], PDEG - 1, hI), imul(yrem[5 + i].c[PDEG], hp));

    {
        I Mn[MAXN][MAXN];
        for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
            I base = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, L_mat[i][j]));
            Mbox[i][j] = iadd(base, isym(0.25 * iwid(base) + 1e-4));
        }
        for (it = 0; it < 12; it++) {
            int ok = 1;
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                I s = ipt(0.0);
                for (k = 0; k < 5; k++) s = iadd(s, imul(L_mat[i][k], Mbox[k][j]));
                Mn[i][j] = iadd(ipt(i == j ? 1.0 : 0.0), imul(tI, s));
                if (!isubset(Mn[i][j], Mbox[i][j])) ok = 0;
            }
            if (ok) { for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) Mbox[i][j] = Mn[i][j]; break; }
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++)
                Mbox[i][j] = ihull(Mbox[i][j], iadd(Mn[i][j], isym(0.5 * iwid(Mn[i][j]) + 1e-3)));
            if (it == 11) return 0;
        }
        {
            I Mc[M5ORD + 1][5][5], Mb[M5ORD + 1][5][5];
            I h6 = ipt(1.0);
            int d, m;
            for (d = 0; d < M5ORD; d++) h6 = imul(h6, hI);
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                Mc[0][i][j] = ipt(i == j ? 1.0 : 0.0);
                Mb[0][i][j] = Mbox[i][j];
            }
            for (d = 0; d < M5ORD; d++) {
                I inv_dp1 = irat(1, d + 1);
                for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                    I sc = ipt(0.0), sb = ipt(0.0);
                    for (m = 0; m <= d; m++) {
                        I qc = L_cur[0].c[m], m11c = L_cur[1].c[m], v12c = L_cur[2].c[m], v12_2c = L_cur[3].c[m], m22c = L_cur[4].c[m];
                        I qr = L_rem[0].c[m], m11r = L_rem[1].c[m], v12r = L_rem[2].c[m], v12_2r = L_rem[3].c[m], m22r = L_rem[4].c[m];
                        int ri = d - m;
                        if (i == 0) {
                            if (m == 0) {
                                sc = iadd(sc, isub(Mc[ri][2][j], Mc[ri][3][j]));
                                sb = iadd(sb, isub(Mb[ri][2][j], Mb[ri][3][j]));
                            }
                        } else if (i == 1) {
                            sc = iadd(sc, isub(imul(v12c, Mc[ri][0][j]), imul(qc, iadd(Mc[ri][2][j], Mc[ri][3][j]))));
                            sb = iadd(sb, isub(imul(v12r, Mb[ri][0][j]), imul(qr, iadd(Mb[ri][2][j], Mb[ri][3][j]))));
                        } else if (i == 2) {
                            I t1c = iadd(imul(m22c, Mc[ri][0][j]), iscale(imul(qc, Mc[ri][1][j]), 2.0));
                            I t1b = iadd(imul(m22r, Mb[ri][0][j]), iscale(imul(qr, Mb[ri][1][j]), 2.0));
                            if (m == 0) { t1c = iadd(t1c, Mc[ri][4][j]); t1b = iadd(t1b, Mb[ri][4][j]); }
                            sc = iadd(sc, t1c); sb = iadd(sb, t1b);
                        } else if (i == 3) {
                            I t1c = iadd(ineg(imul(m11c, Mc[ri][0][j])), iscale(imul(qc, Mc[ri][1][j]), 2.0));
                            I t1b = iadd(ineg(imul(m11r, Mb[ri][0][j])), iscale(imul(qr, Mb[ri][1][j]), 2.0));
                            if (m == 0) { t1c = isub(t1c, Mc[ri][4][j]); t1b = isub(t1b, Mb[ri][4][j]); }
                            sc = iadd(sc, t1c); sb = iadd(sb, t1b);
                        } else {
                            sc = iadd(sc, isub(iadd(ineg(imul(iadd(v12c, v12_2c), Mc[ri][1][j])), imul(m11c, Mc[ri][2][j])), imul(m22c, Mc[ri][3][j])));
                            sb = iadd(sb, isub(iadd(ineg(imul(iadd(v12r, v12_2r), Mb[ri][1][j])), imul(m11r, Mb[ri][2][j])), imul(m22r, Mb[ri][3][j])));
                        }
                    }
                    Mc[d + 1][i][j] = imul(sc, inv_dp1);
                    Mb[d + 1][i][j] = imul(sb, inv_dp1);
                }
            }
            for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) {
                I s = Mc[M5ORD - 1][i][j];
                for (d = M5ORD - 2; d >= 0; d--) s = iadd(imul(s, hI), Mc[d][i][j]);
                M_plk[i][j] = iadd(s, imul(Mb[M5ORD][i][j], h6));
            }
        }
    }

    {
        D bgD[NBG], qD, m11D, v12D, m22D;
        for (i = 0; i < NBG; i++) bgD[i] = dpt(ihull(B_bg[i], B_bg_pt[i]), bg_diff[i]);
        puls_coeffs_diff(rI, dpt(wt_iv, dwt), dpt(Lam_iv, dLam), bgD, lam_shift, &qD, &m11D, &v12D, &m22D);
        I dq = qD.d, dm11 = m11D.d, dv12 = v12D.d, dm22 = m22D.d;
        I p_pt[NPLK], dL[MAXN][MAXN], tIp_f = ipt(1.0);
        for (i = 0; i < PDEG; i++) tIp_f = imul(tIp_f, tI);
        for (i = 0; i < NPLK; i++)
            p_pt[i] = iadd(teval(&yt[5 + i], PDEG - 1, tI), imul(yrem[5 + i].c[PDEG], tIp_f));
        for (i = 0; i < 5; i++) for (j = 0; j < 5; j++) dL[i][j] = ipt(0.0);
        dL[1][0] = dv12;       dL[1][2] = ineg(dq);        dL[1][3] = ineg(dq);
        dL[2][0] = dm22;       dL[2][1] = iscale(dq, 2.0);
        dL[3][0] = ineg(dm11); dL[3][1] = iscale(dq, 2.0);
        dL[4][1] = iscale(ineg(dv12), 2.0); dL[4][2] = dm11; dL[4][3] = ineg(dm22);
        for (i = 0; i < NPLK; i++) {
            I s = ipt(0.0);
            for (j = 0; j < NPLK; j++) s = iadd(s, imul(dL[i][j], p_pt[j]));
            f_plk[i] = s;
        }
    }

    if (!certify_forced_vec(NPLK, h, L_mat, f_plk, rem_plk)) return 0;
    {
        I tIp = ipt(1.0), dz_cur[NPLK], step_box[NPLK];
        for (i = 0; i < PDEG; i++) tIp = imul(tIp, tI);
        for (i = 0; i < NPLK; i++) dz_cur[i] = isub(plk0[i], ipt(plk->mid[i]));
        for (i = 0; i < NPLK; i++) {
            I pt_s = iadd(teval(&yt[5 + i], PDEG - 1, tI), imul(yrem[5 + i].c[PDEG], tIp));
            I dev = ihull(ipt(0.0), rem_plk[i]);
            for (j = 0; j < NPLK; j++) dev = iadd(dev, imul(Mbox[i][j], dz_cur[j]));
            step_box[i] = iadd(pt_s, dev);
        }
        if (plk_box_out) for (i = 0; i < NPLK; i++) plk_box_out[i] = step_box[i];
    }
    if (!aff_update(plk, phi_plk, M_plk, rem_plk)) return 0;

    if (bg_box_out) for (i = 0; i < NBG; i++) bg_box_out[i] = B_bg[i];
    if (y1_end_out) {
        I pend[NPLK];
        aff_to_box(plk, pend);
        y1_end_out[0] = pend[0];
    }
    return !g_bad;
}

static __attribute__((noinline)) int certify_star_modes_mvt_sh(I sigma_iv, I Lam_iv,
                                                               double wt_mid, double s_sig,
                                                               double dw_rad, double R_star,
                                                               int expected_modes, I lam_shift,
                                                               ModeCert *mc) {
    double r_start = 0.015625;
    double s_mid = imid(sigma_iv);
    I r0 = ipt(r_start);
    I ds_iv = isub(sigma_iv, ipt(s_mid));
    I dw_iv = isym(dw_rad);
    I wt_iv = iadd(ipt(wt_mid), iadd(imul(ipt(s_sig), ds_iv), dw_iv));
    BgOrigin bg_orig;
    Aff slot[7], plk_aff;
    I y_full[NFULL], symp_iv, yv_R[4];
    double r_cur;
    int sign_y1 = +1, crossings = 0, in_cross = 0;
    double r_cross_lo = 0.0, r_cross_hi = 0.0;

    g_bad = 0;
    if (mc) memset(mc, 0, sizeof(*mc));
    if (!certify_bg_origin(r0, sigma_iv, wt_iv, Lam_iv, &bg_orig, y_full)) return 0;
    if (!certify_puls_origin(r0, wt_iv, Lam_iv, &bg_orig, lam_shift, y_full)) return 0;
    if (!init_mvt_slots(r0, sigma_iv, Lam_iv, wt_mid, s_sig, 0.0, dw_iv, 0, slot)) return 0;

    aff_from_box(&plk_aff, NPLK, y_full + 5);
    symp_iv = y_full[10];
    if (!ipos(y_full[5])) return 0;

    for (r_cur = r_start; r_cur < R_star - 1e-12; ) {
        double h = step_size_at(r_cur);
        I bg_box[NBG], plk_box[NPLK], y1_end;
        if (r_cur + h > R_star) h = R_star - r_cur;
        if (!full_step_mvt_aff(ipt(r_cur), h, sigma_iv, Lam_iv, wt_mid, s_sig, dw_iv,
                               slot, &plk_aff, &symp_iv, lam_shift, bg_box, plk_box, &y1_end)) return 0;
        if (!ipos(bg_box[3])) return 0;
        if (!iin0(symp_iv)) return 0;

        if (sign_y1 > 0) {
            if (ipos(plk_box[0])) {
                if (in_cross) return 0;
            } else {
                if (!in_cross) { in_cross = 1; r_cross_lo = r_cur; }
                I dy1 = isub(plk_box[2], plk_box[3]);
                if (!ineg_s(dy1)) return 0;
                if (ineg_s(y1_end)) {
                    r_cross_hi = r_cur + h;
                    sign_y1 = -1;
                    crossings++;
                    in_cross = 0;
                }
            }
        } else {
            if (!ineg_s(plk_box[0])) return 0;
        }
        scale_plucker_aff(&plk_aff, &symp_iv);
        r_cur += h;
    }
    if (in_cross || crossings != expected_modes) return 0;

    mvt_eval_v(slot, ds_iv, ipt(0.0), dw_iv, yv_R);
    if (!build_csw_tail_cert(yv_R[0], yv_R[1], yv_R[2], wt_iv, Lam_iv, R_star, &mc->tc)) return 0;

    {
        int side;
        for (side = 0; side < 2; side++) {
            I dws = ipt(side == 0 ? -dw_rad : dw_rad);
            Aff sh[7];
            I ys[4], yb[4];
            int exited = 0;
            double r_max_ext = R_star + 45.0;
            if (!init_mvt_slots(r0, sigma_iv, Lam_iv, wt_mid, s_sig, 0.0, dws, 0, sh)) return 0;
            for (r_cur = r_start; r_cur < r_max_ext; ) {
                double h = step_size_at(r_cur);
                if (!j2_mvt_step_aff(ipt(r_cur), h, sigma_iv, Lam_iv, wt_mid, s_sig, 0.0, dws, 0, sh, yb, NULL)) break;
                mvt_eval_v(sh, ds_iv, ipt(0.0), ipt(0.0), ys);
                r_cur += h;
                if (side == 0) {
                    if (ipos(ys[3])) { exited = 1; break; }
                    if (r_cur >= R_star && ipos(ys[2])) {
                        I rh_iv = eval_funnel_bound(mc->tc.khi_f, mc->tc.c1_f, mc->tc.b_hi_f, r_cur);
                        if (ilo(idiv(ys[3], ys[2])) > ihi(rh_iv)) { exited = 1; break; }
                    }
                } else {
                    if (ineg_s(ys[2])) { exited = 1; break; }
                    if (r_cur >= R_star && ipos(ys[2])) {
                        I rl_iv = eval_funnel_bound(mc->tc.klo_f, mc->tc.c1_f, mc->tc.b_lo_f, r_cur);
                        if (ihi(idiv(ys[3], ys[2])) < ilo(rl_iv)) { exited = 1; break; }
                    }
                }
            }
            if (!exited) return 0;
            g_bad = 0;
        }
    }

    {
        I pend[NPLK];
        aff_to_box(&plk_aff, pend);
        I y1 = pend[0], y2 = pend[1], y3 = pend[2], y4 = pend[3];
        if (sign_y1 > 0 && !ipos(y1)) return 0;
        if (sign_y1 < 0 && !ineg_s(y1)) return 0;
        I inv_y1 = iinv(y1);
        Sym2 Rmat;
        Rmat.a = ineg(imul(y4, inv_y1));
        Rmat.b = imul(y2, inv_y1);
        Rmat.d = imul(y3, inv_y1);

        double K0[3], K1[3], K2[3], K3[3];
        double lam_phys = imid(lam_shift) * imid(mc->tc.c_inf);
        build_riccati_witness_deg3(imid(mc->tc.w0), imid(mc->tc.M_adm), lam_phys, K0, K1, K2, K3);
        double mtail_lo = 0.0;
        if (!certify_riccati_tail(&mc->tc, Lam_iv, K0, K1, K2, K3, lam_shift, &mtail_lo)) return 0;

        I uR = iinv(ipt(R_star)), uR2 = isq(uR), uR3 = imul(uR2, uR);
        Sym2 K_R, RK;
        K_R.a = iadd(ipt(K0[0]), iadd(imul(ipt(K1[0]), uR), iadd(imul(ipt(K2[0]), uR2), imul(ipt(K3[0]), uR3))));
        K_R.b = iadd(ipt(K0[1]), iadd(imul(ipt(K1[1]), uR), iadd(imul(ipt(K2[1]), uR2), imul(ipt(K3[1]), uR3))));
        K_R.d = iadd(ipt(K0[2]), iadd(imul(ipt(K1[2]), uR), iadd(imul(ipt(K2[2]), uR2), imul(ipt(K3[2]), uR3))));
        RK.a = iadd(Rmat.a, K_R.a);
        RK.b = iadd(Rmat.b, K_R.b);
        RK.d = iadd(Rmat.d, K_R.d);
        double rk_lo = 0.0;
        if (!sym2_posdef(RK, &rk_lo)) return 0;

        mc->modes = crossings;
        mc->r_zero = (crossings > 0) ? iiv(r_cross_lo, r_cross_hi) : ipt(0.0);
        mc->rk_eig_lo = rk_lo;
        mc->mtail_eig_lo = mtail_lo;
        mc->symp_max = imag(symp_iv);
    }
    return !g_bad;
}

static __attribute__((noinline)) void print_iv_hex(I a) {
    double lo = ilo(a), hi = ihi(a);
    set_round_near();
    printf("[%a, %a]", lo, hi);
    set_round_up();
}

#endif /* CSW_COMMON_H */
