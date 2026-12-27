/* csw_turning_cert.c
 *
 * Standalone zero-FMA, zero-hwsqrt, zero-x87 directed-rounding C99 interval
 * certifier (zero external transcendental/algebraic math functions; links libm
 * solely for C99 fesetround in outward-rounded decimal printing) for
 * four-dimensional Colpi-Shapiro-Wasserman quartic self-interacting boson
 * stars (U(phi) = phi^2 + (Lam/2)*phi^4):
 *
 *   [1] High-precision benchmark turning-point & direct Plucker/Riccati
 *       spectral stability/isolation certifications at
 *       Lam in {0, 1, 2, 5, 10, 15, 20, 30, 50, 100}, including certified
 *       concavity M_ss < 0, strict monotonicity dM_max/dLam > 0, certified
 *       non-monotonicity sigma_c(0) < sigma_c(1) and sigma_c(2) < sigma_c(1),
 *       direct Plucker+Riccati stability/instability on Lam <= 20 (isolation <= 15),
 *       and comparison with the numerical CSW TOV value 0.21753349.
 *   [2] Continuous zero-gap 8-slab uniform-rectangle turning-corridor cover
 *       across ALL Lam in [0, 2] on R = [0.2670, 0.2740] x [0, 2]
 *       (exact rational slabs [k/4, (k+1)/4], k = 0..7):
 *       certifies M_sig > 0 on left wall sigma = 0.2670, M_sig < 0 on right
 *       wall sigma = 0.2740, and existence, w0 < 1, non-decay of phi_w,
 *       w0_s < 0, and M_Lam(sigma, Lam) >= c_k > 0 on the entire rectangle,
 *       proving by the envelope theorem that M_max(Lam) is strictly increasing
 *       for EVERY real Lam in [0, 2] across the sigma_c non-monotonicity peak.
 *   [3] Gap-closure uniqueness certificate at Lam in {0, 1, 2} on
 *       [0.2670, sigma_L(Lam)] and [sigma_R(Lam), 0.2740], certifying that
 *       M_sig > 0 everywhere left of sigma_L(Lam) and M_sig < 0 everywhere
 *       right of sigma_R(Lam), locating the unique corridor maximiser
 *       sigma_c(Lam) inside [sigma_L(Lam), sigma_R(Lam)].
 *   [4] 8 paired control + negative-control sabotage tests at production
 *       parameters (every unsabotaged control must PASS, every sabotage REJECT).
 *
 * Compile:
 *   gcc -std=c99 -Wall -Wextra -Werror -O2 -fno-fast-math -ffp-contract=off \
 *       -frounding-math -mno-fma -mno-80387 -fno-builtin \
 *       -o csw_turning_cert csw_turning_cert.c -lm
 */

#include "csw_common.h"
#include "csw_corridor.h"

/* ==================== Zero-Libm Heuristic Witness Finder ==================== */
/* Purely heuristic untrusted witness finder using only +, -, *, / and nsqrt_guess.
 * Every returned witness is snapped to exact dyadic binary64 and rigorously
 * re-certified from scratch in strict MXCSR interval arithmetic. */

static __attribute__((noinline)) double to_dyadic48(double x) {
    double y;
    set_round_near();
    double scale = 281474976710656.0; /* 2^48 */
    double sx = x * scale;
    double r = (sx >= 0.0) ? (double)(int64_t)(sx + 0.5) : -(double)(int64_t)(-sx + 0.5);
    y = r / scale;
    set_round_up();
    return y;
}

static void heur_rhs(double r, double wt2, double Lam, const double y[4], double dy[4]) {
    double A = y[0], C = y[1], phi = y[2], psi = y[3];
    double phi2 = phi * phi;
    double U = phi2 + 0.5 * Lam * phi2 * phi2;
    double dU = 1.0 + Lam * phi2;
    double invr = 1.0 / r;
    dy[0] = -A * (A - 1.0) * invr + r * A * (A * (wt2 * C * phi2 + U) + psi * psi);
    dy[1] = -C * (A - 1.0) * invr - r * C * (A * (wt2 * C * phi2 - U) + psi * psi);
    dy[2] = psi;
    dy[3] = -(2.0 * invr + (A - 1.0) * invr - r * A * U) * psi - A * (wt2 * C - dU) * phi;
}

static int heur_shoot(double phi0, double Lam, double wt, double rmax, double h) {
    double r = 1e-4, wt2 = wt * wt;
    double U0 = phi0 * phi0 + 0.5 * Lam * phi0 * phi0 * phi0 * phi0;
    double dU0 = 1.0 + Lam * phi0 * phi0;
    double a2 = (wt2 * phi0 * phi0 + U0) / 3.0;
    double c2 = -(a2 + wt2 * phi0 * phi0 - U0) / 2.0;
    double p2 = -(wt2 - dU0) * phi0 / 6.0;
    double y[4] = { 1.0 + a2 * r * r, 1.0 + c2 * r * r, phi0 + p2 * r * r, 2.0 * p2 * r };
    int steps = (int)(rmax / h), s, i;
    for (s = 0; s < steps; s++) {
        double k1[4], k2[4], k3[4], k4[4], yt[4];
        heur_rhs(r, wt2, Lam, y, k1);
        for (i = 0; i < 4; i++) yt[i] = y[i] + 0.5 * h * k1[i];
        heur_rhs(r + 0.5 * h, wt2, Lam, yt, k2);
        for (i = 0; i < 4; i++) yt[i] = y[i] + 0.5 * h * k2[i];
        heur_rhs(r + 0.5 * h, wt2, Lam, yt, k3);
        for (i = 0; i < 4; i++) yt[i] = y[i] + h * k3[i];
        heur_rhs(r + h, wt2, Lam, yt, k4);
        for (i = 0; i < 4; i++) y[i] += (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        r += h;
        if (!(y[0] > 0.0 && y[0] < 1e6 && y[1] > 0.0 && y[2] > -1e6 && y[2] < 1e6)) return +1;
        if (y[2] < 0.0) return +1;
        if (r > 0.2 && y[3] > 0.0) return -1;
    }
    return (y[3] < 0.0) ? +1 : -1;
}

static int heur_taylor_shoot(double phi0, double Lam, double wt) {
    BgOrigin bo;
    I y[NBG];
    T yt[NBG];
    double r = 0.0625;
    I wt2, LamI;
    double rmax;
    int i;
    g_bad = 0;
    if (!certify_bg_origin(ipt(0.0625), ipt(phi0), ipt(wt), ipt(Lam), &bo, y)) return +1;
    set_round_near();
    rmax = 58.0 + 3.0 * nsqrt_guess(Lam + 1.0);
    set_round_up();
    wt2 = isq(ipt(wt));
    LamI = ipt(Lam);
    while (r < rmax) {
        double h = step_size_at(r);
        I yp[NBG];
        for (i = 0; i < NBG; i++) yp[i] = ipt(imid(y[i]));
        bg_taylor(ipt(r), wt2, LamI, yp, yt);
        for (i = 0; i < NBG; i++) y[i] = teval(&yt[i], PDEG, ipt(h));
        r += h;
        if (g_bad || imid(y[3]) < 0.0) { g_bad = 0; return +1; }
        if (r > 0.2 && imid(y[4]) > 0.0) return -1;
    }
    return (imid(y[4]) < 0.0) ? +1 : -1;
}

static __attribute__((noinline)) double heur_find_wt(double phi0, double Lam, double wt_hint) {
    double rmax = 45.0, h = 0.02;
    double lo, hi;
    int k, it;
    set_round_near();
    if (Lam >= 30.0) rmax = 65.0;
    double wmin = nsqrt_guess(1.0 + Lam * phi0 * phi0);
    set_round_near();
    if (wt_hint > wmin + 1e-6) {
        lo = wt_hint - 0.005;
        if (lo < wmin + 1e-8) lo = wmin + 1e-8;
        hi = wt_hint + 0.005;
    } else {
        lo = wmin + 1e-7;
        hi = wmin + 0.25;
    }
    for (k = 0; k < 25 && heur_shoot(phi0, Lam, hi, rmax, h) < 0; k++) {
        lo = hi; hi = wmin + (hi - wmin) * 2.0;
    }
    for (k = 0; k < 25 && heur_shoot(phi0, Lam, lo, rmax, h) > 0; k++) {
        hi = lo; lo = wmin + 0.5 * (lo - wmin);
    }
    for (it = 0; it < 28; it++) {
        double mid = 0.5 * (lo + hi);
        if (heur_shoot(phi0, Lam, mid, rmax, h) > 0) hi = mid; else lo = mid;
    }
    double c = 0.5 * (lo + hi);
    lo = c - 5e-6;
    hi = c + 5e-6;
    set_round_up();
    for (it = 0; it < 42; it++) {
        double mid = imid(iiv(lo, hi));
        if (heur_taylor_shoot(phi0, Lam, mid) > 0) hi = mid; else lo = mid;
    }
    return to_dyadic48(imid(iiv(lo, hi)));
}

static __attribute__((noinline)) void heur_tangent_plane(double sig, double Lam, double wt_hint,
                                                         double *wt_out, double *ss_out, double *sL_out) {
    double w0 = heur_find_wt(sig, Lam, wt_hint);
    double ds = 2e-5, dL = 2e-4;
    double wp = heur_find_wt(sig + ds, Lam, w0);
    double wm = heur_find_wt(sig - ds, Lam, w0);
    double wLp = heur_find_wt(sig, Lam + dL, w0);
    double ss, sL;
    set_round_near();
    ss = (wp - wm) / (2.0 * ds);
    sL = (wLp - w0) / dL;
    set_round_up();
    *wt_out = w0;
    *ss_out = to_dyadic24(ss);
    *sL_out = to_dyadic24(sL);
}

/* ==================== Fast Biquartic 2D Corridor Certifier ==================== */

#define N_RECT_SLABS 8
#define RECT_SIGL_E4 2670
#define RECT_SIGR_E4 2740

typedef struct {
    double xs[5], Ls[5], w[5][5];
} Biquart;

static void lag5_weights(const double p[5], double x, double l[5], double dl[5]) {
    int i, j, k;
    for (i = 0; i < 5; i++) {
        double d = 1.0, n = 1.0, dn = 0.0;
        for (j = 0; j < 5; j++) {
            if (j == i) continue;
            d *= (p[i] - p[j]);
            n *= (x - p[j]);
            double pr = 1.0;
            for (k = 0; k < 5; k++) if (k != i && k != j) pr *= (x - p[k]);
            dn += pr;
        }
        l[i] = n / d;
        dl[i] = dn / d;
    }
}

static void eval_biquart(const Biquart *b, double s, double L,
                         double *w_out, double *ss_out, double *sL_out) {
    double ls[5], dls[5], lL[5], dlL[5];
    double v = 0.0, ds = 0.0, dL = 0.0;
    int i, j;
    set_round_near();
    lag5_weights(b->xs, s, ls, dls);
    lag5_weights(b->Ls, L, lL, dlL);
    for (i = 0; i < 5; i++) {
        for (j = 0; j < 5; j++) {
            v  += b->w[i][j] * ls[i]  * lL[j];
            ds += b->w[i][j] * dls[i] * lL[j];
            dL += b->w[i][j] * ls[i]  * dlL[j];
        }
    }
    set_round_up();
    *w_out  = to_dyadic48(v);
    *ss_out = to_dyadic24(ds);
    *sL_out = to_dyadic24(dL);
}

typedef struct {
    I sig, lam;
    double sig_mid, lam_mid, wt_mid, s_sig, s_lam, dw;
    TailCert tc;
    double side0_min_rho_margin;
    double side1_max_rho_margin;
    int rphi2_dec;
} LeafBracket;

typedef struct {
    LeafBracket *items;
    int count;
    int cap;
} LeafList;

static LeafBracket leaf_bracket_make(I sig, I lam, double wt_mid, double s_sig, double s_lam,
                                     double dw, const Box2DCert *bc) {
    LeafBracket b;
    memset(&b, 0, sizeof(b));
    b.sig = sig;
    b.lam = lam;
    b.sig_mid = imid(sig);
    b.lam_mid = imid(lam);
    b.wt_mid = wt_mid;
    b.s_sig = s_sig;
    b.s_lam = s_lam;
    b.dw = dw;
    if (bc) {
        b.tc = bc->tc;
        b.side0_min_rho_margin = bc->side0_min_rho_margin;
        b.side1_max_rho_margin = bc->side1_max_rho_margin;
        b.rphi2_dec = bc->rphi2_dec;
    }
    return b;
}

static void leaf_list_free(LeafList *ll) {
    free(ll->items);
    ll->items = NULL;
    ll->count = 0;
    ll->cap = 0;
}

static void leaf_list_push(LeafList *ll, I sig, I lam, double wt_mid, double s_sig, double s_lam,
                           double dw, const Box2DCert *bc) {
    if (!ll) return;
    if (ll->count >= ll->cap) {
        int new_cap = (ll->cap == 0) ? 256 : (ll->cap * 2);
        LeafBracket *p = (LeafBracket *)realloc(ll->items, (size_t)new_cap * sizeof(LeafBracket));
        if (!p) { fprintf(stderr, "FATAL: out of memory in leaf_list_push\n"); exit(2); }
        ll->items = p;
        ll->cap = new_cap;
    }
    ll->items[ll->count++] = leaf_bracket_make(sig, lam, wt_mid, s_sig, s_lam, dw, bc);
}

/* Verify that for two leaves with the same matching radius R_*, their exterior funnels
 * have nonempty intersection W_cap = [max(rho_-,a, rho_-,b), min(rho_+,a, rho_+,b)] on [R_*, inf)
 * and that each leaf's lower/upper exit shot stays strictly away from the other leaf's opposite fence. */
static int funnel_pair_compatible_same_R(const LeafBracket *a, const LeafBracket *b) {
    int j, nsub = 16;
    I R_I;
    double d_lo_ab = -1e100, d_lo_ba = -1e100, d_hi_ab = -1e100, d_hi_ba = -1e100;
    I dk_ab_g = isub(ipt(a->tc.klo_f), ipt(b->tc.khi_f));
    I dk_ba_g = isub(ipt(b->tc.klo_f), ipt(a->tc.khi_f));
    I dc1_ba  = isub(ipt(b->tc.c1_f),  ipt(a->tc.c1_f));
    I dc1_ab  = ineg(dc1_ba);
    I db_hi_b_lo_a = isub(ipt(b->tc.b_hi_f), ipt(a->tc.b_lo_f));
    I db_hi_a_lo_b = isub(ipt(a->tc.b_hi_f), ipt(b->tc.b_lo_f));
    I dk_lo_ab = isub(ipt(a->tc.klo_f), ipt(b->tc.klo_f));
    I dk_lo_ba = ineg(dk_lo_ab);
    I db_lo_ba = isub(ipt(b->tc.b_lo_f), ipt(a->tc.b_lo_f));
    I db_lo_ab = ineg(db_lo_ba);
    I dk_hi_ab = isub(ipt(b->tc.khi_f), ipt(a->tc.khi_f));
    I dk_hi_ba = ineg(dk_hi_ab);
    I db_hi_ab = isub(ipt(a->tc.b_hi_f), ipt(b->tc.b_hi_f));
    I db_hi_ba = ineg(db_hi_ab);
    if (a->tc.R_star != b->tc.R_star || !(a->tc.R_star > 0.0)) return 0;
    R_I = ipt(a->tc.R_star);
    for (j = 0; j < nsub; j++) {
        I uI = iiv(ilo(idiv(irat(j, nsub), R_I)), ihi(idiv(irat(j + 1, nsub), R_I)));
        I u2 = isq(uI);
        I gap_ab = iadd(dk_ab_g, iadd(imul(dc1_ba, uI), imul(db_hi_b_lo_a, u2)));
        I gap_ba = iadd(dk_ba_g, iadd(imul(dc1_ab, uI), imul(db_hi_a_lo_b, u2)));
        I q_lo_ab = iadd(dk_lo_ab, iadd(imul(dc1_ba, uI), imul(db_lo_ba, u2)));
        I q_lo_ba = iadd(dk_lo_ba, iadd(imul(dc1_ab, uI), imul(db_lo_ab, u2)));
        I q_hi_ab = iadd(dk_hi_ab, iadd(imul(dc1_ab, uI), imul(db_hi_ab, u2)));
        I q_hi_ba = iadd(dk_hi_ba, iadd(imul(dc1_ba, uI), imul(db_hi_ba, u2)));
        if (!ipos(gap_ab) || !ipos(gap_ba)) return 0;
        d_lo_ab = dmax(d_lo_ab, ihi(q_lo_ab));
        d_lo_ba = dmax(d_lo_ba, ihi(q_lo_ba));
        d_hi_ab = dmax(d_hi_ab, ihi(q_hi_ab));
        d_hi_ba = dmax(d_hi_ba, ihi(q_hi_ba));
    }
    return (a->side0_min_rho_margin > 0.0 && a->side0_min_rho_margin > d_lo_ab)
        && (b->side0_min_rho_margin > 0.0 && b->side0_min_rho_margin > d_lo_ba)
        && (a->side1_max_rho_margin > 0.0 && a->side1_max_rho_margin > d_hi_ab)
        && (b->side1_max_rho_margin > 0.0 && b->side1_max_rho_margin > d_hi_ba);
}

/* Verify Case A tail-inclusion conditions so the unique trapped root of `inner` (with matching
 * radius R_{*,inner} >= 12) cannot exit `outer`'s funnel on [R_{*,outer}, inf), even when
 * R_{*,outer} != R_{*,inner}. */
static int funnel_tail_contained(const LeafBracket *outer, const LeafBracket *inner) {
    return (inner->rphi2_dec == 1)
        && (outer->tc.R_star >= 12.0)
        && (ihi(inner->tc.M_adm) <= ihi(outer->tc.M_adm))
        && (ilo(inner->tc.c_inf) >= ilo(outer->tc.c_inf))
        && (outer->tc.khi_f < ilo(inner->tc.kappa))
        && (ihi(inner->tc.kappa) < outer->tc.klo_f);
}

static I eval_bracket_center_at(const LeafBracket *b, double sig_p, double lam_p) {
    I ds = isub(ipt(sig_p), ipt(b->sig_mid));
    I dL = isub(ipt(lam_p), ipt(b->lam_mid));
    return iadd(ipt(b->wt_mid), iadd(imul(ipt(b->s_sig), ds), imul(ipt(b->s_lam), dL)));
}

/* Rigorous lower bound on overlap width between two certified affine frequency brackets
 * at point (sig_p, lam_p). Strictly > 0 proves max(w_a-, w_b-) < min(w_a+, w_b+). */
static double bracket_overlap_at(const LeafBracket *a, const LeafBracket *b, double sig_p, double lam_p) {
    I ca = eval_bracket_center_at(a, sig_p, lam_p);
    I cb = eval_bracket_center_at(b, sig_p, lam_p);
    double abs_diff = imag(isub(ca, cb));
    I m1 = isub(iadd(ipt(a->dw), ipt(b->dw)), ipt(abs_diff));
    double w2 = dmin(ilo(iscale(ipt(a->dw), 2.0)), ilo(iscale(ipt(b->dw), 2.0)));
    return dmin(ilo(m1), w2);
}

/* Rigorous lower bound on margin by which `outer` strictly contains `inner` at (sig_p, lam_p). */
static double bracket_contain_margin_at(const LeafBracket *outer, const LeafBracket *inner, double sig_p, double lam_p) {
    I co = eval_bracket_center_at(outer, sig_p, lam_p);
    I ci = eval_bracket_center_at(inner, sig_p, lam_p);
    double abs_diff = imag(isub(co, ci));
    I margin = isub(ipt(outer->dw), iadd(ipt(inner->dw), ipt(abs_diff)));
    return ilo(margin);
}

static int bracket_contain_box(const LeafBracket *outer, const LeafBracket *inner,
                               double sa, double sb, double La, double Lb,
                               double *min_ov_out) {
    double ss[2] = {sa, sb}, Ls[2] = {La, Lb};
    int i, j, ok = 1;
    for (i = 0; i < (sa < sb ? 2 : 1); i++) {
        for (j = 0; j < (La < Lb ? 2 : 1); j++) {
            double m = bracket_contain_margin_at(outer, inner, ss[i], Ls[j]);
            if (!(m > 0.0)) ok = 0;
            if (min_ov_out && m < *min_ov_out) *min_ov_out = m;
        }
    }
    if (!ok) return 0;
    if (funnel_tail_contained(outer, inner)) return 1;
    if (outer->tc.R_star == inner->tc.R_star && funnel_pair_compatible_same_R(outer, inner)) return 1;
    return 0;
}

/* Verify bracket overlap AND funnel compatibility across a shared boundary box [sa, sb] x [La, Lb]. */
static int bracket_overlap_box(const LeafBracket *a, const LeafBracket *b,
                               double sa, double sb, double La, double Lb,
                               double *min_ov_out) {
    double ss[2] = {sa, sb}, Ls[2] = {La, Lb};
    int i, j, ok = 1;
    for (i = 0; i < (sa < sb ? 2 : 1); i++) {
        for (j = 0; j < (La < Lb ? 2 : 1); j++) {
            double m = bracket_overlap_at(a, b, ss[i], Ls[j]);
            if (!(m > 0.0)) ok = 0;
            if (min_ov_out && m < *min_ov_out) *min_ov_out = m;
        }
    }
    if (!ok) return 0;
    if (a->tc.R_star == b->tc.R_star && funnel_pair_compatible_same_R(a, b)) return 1;
    if (bracket_contain_box(a, b, sa, sb, La, Lb, NULL)) return 1;
    if (bracket_contain_box(b, a, sa, sb, La, Lb, NULL)) return 1;
    return 0;
}

typedef struct {
    double lo, hi;
} CovSeg;

/* Verify that a list of closed segments [lo, hi] covers [req_lo, req_hi] with ZERO gaps. */
static int verify_zero_gap_cover(CovSeg *segs, int n, double req_lo, double req_hi,
                                 double *cov_lo_out, double *cov_hi_out) {
    int i, j;
    double cur_hi;
    if (n <= 0) return 0;
    for (i = 1; i < n; i++) {
        CovSeg key = segs[i];
        j = i - 1;
        while (j >= 0 && (segs[j].lo > key.lo || (segs[j].lo == key.lo && segs[j].hi < key.hi))) {
            segs[j + 1] = segs[j];
            j--;
        }
        segs[j + 1] = key;
    }
    if (cov_lo_out) *cov_lo_out = segs[0].lo;
    if (!(segs[0].lo <= req_lo)) {
        if (cov_hi_out) *cov_hi_out = segs[0].hi;
        return 0;
    }
    cur_hi = segs[0].hi;
    for (i = 1; i < n; i++) {
        if (segs[i].lo > cur_hi) {
            if (cov_hi_out) *cov_hi_out = cur_hi;
            return 0;
        }
        if (segs[i].hi > cur_hi) cur_hi = segs[i].hi;
    }
    if (cov_hi_out) *cov_hi_out = cur_hi;
    return (cur_hi >= req_hi);
}

static void build_corridor_biquart(const CorridorSlab *sl, Biquart *bq) {
    double s0_d = RECT_SIGL_E4 * 1e-4, s1_d = RECT_SIGR_E4 * 1e-4;
    double L0_d = sl->lam_num * 0.25, L1_d = (sl->lam_num + 1) * 0.25;
    int ii, jj;
    set_round_near();
    for (ii = 0; ii < 5; ii++) {
        bq->xs[ii] = s0_d + (s1_d - s0_d) * 0.25 * ii;
        bq->Ls[ii] = L0_d + (L1_d - L0_d) * 0.25 * ii;
    }
    set_round_up();
    for (ii = 0; ii < 5; ii++) {
        for (jj = 0; jj < 5; jj++) {
            double sm_ref = 0.5 * (sl->sigL_e4 + sl->sigR_e4) * 1e-4;
            double Lm_ref = (sl->lam_num + 0.5) * 0.25;
            double hint;
            set_round_near();
            hint = sl->wt_mid + sl->s_sig * (bq->xs[ii] - sm_ref) + sl->s_lam * (bq->Ls[jj] - Lm_ref);
            set_round_up();
            bq->w[ii][jj] = heur_find_wt(bq->xs[ii], bq->Ls[jj], hint);
        }
    }
}

typedef struct {
    int leaves;
    double max_w0p;
    double min_MLam;
    I M_hull;
    int has_M;
} CorridorStats;

static int certify_corridor_leaf(I sig_iv, I Lam_iv, const Biquart *bq, double R_star,
                                 double dw_rad, int mode, int depth, CorridorStats *st, LeafList *ll) {
    double wt_mid, s_sig, s_lam;
    Box2DCert bc;
    memset(&bc, 0, sizeof(bc));
    eval_biquart(bq, imid(sig_iv), imid(Lam_iv), &wt_mid, &s_sig, &s_lam);
    if (certify_box2d_mvt(sig_iv, Lam_iv, wt_mid, s_sig, s_lam, dw_rad, R_star,
                          0, (mode == 2), &bc) && bc.nondecay &&
        bc.side0_min_rho_margin > 2e-4 && bc.side1_max_rho_margin > 2e-4) {
        int pass = 0;
        if (mode == 0 && ipos(bc.Mp)) pass = 1;
        if (mode == 1 && ineg_s(bc.Mp)) pass = 1;
        if (mode == 2 && ineg_s(bc.w0p) && ipos(bc.MLam)) pass = 1;
        if (pass) {
            st->leaves++;
            leaf_list_push(ll, sig_iv, Lam_iv, wt_mid, s_sig, s_lam, dw_rad, &bc);
            if (mode == 2) {
                if (ihi(bc.w0p) > st->max_w0p) st->max_w0p = ihi(bc.w0p);
                if (ilo(bc.MLam) < st->min_MLam) st->min_MLam = ilo(bc.MLam);
                st->M_hull = st->has_M ? ihull(st->M_hull, bc.M_adm) : bc.M_adm;
                st->has_M = 1;
            }
            return 1;
        }
    }
    if (depth >= 3) return 0;
    {
        double ws = iwid(sig_iv), wL = iwid(Lam_iv);
        double dw_next = to_dyadic24(dw_rad * 0.5);
        if (dw_next < 5e-9) dw_next = 5e-9;
        if (ws > 0.0 && (wL == 0.0 || ws * 40.0 >= wL)) {
            double sm = to_dyadic48(imid(sig_iv));
            if (!(sm > ilo(sig_iv) && sm < ihi(sig_iv))) sm = imid(sig_iv);
            return certify_corridor_leaf(iiv(ilo(sig_iv), sm), Lam_iv, bq, R_star, dw_next, mode, depth + 1, st, ll)
                && certify_corridor_leaf(iiv(sm, ihi(sig_iv)), Lam_iv, bq, R_star, dw_next, mode, depth + 1, st, ll);
        } else {
            double Lm = to_dyadic48(imid(Lam_iv));
            if (!(Lm > ilo(Lam_iv) && Lm < ihi(Lam_iv))) Lm = imid(Lam_iv);
            return certify_corridor_leaf(sig_iv, iiv(ilo(Lam_iv), Lm), bq, R_star, dw_next, mode, depth + 1, st, ll)
                && certify_corridor_leaf(sig_iv, iiv(Lm, ihi(Lam_iv)), bq, R_star, dw_next, mode, depth + 1, st, ll);
        }
    }
}

/* Fast 5-point quartic-interpolated 1D window certifier on [sL, sR] with 1-level bisect fallback */
typedef struct {
    int leaves;
    I M_hull, w0_hull, Mpp_hull, w0p_hull, MLam_hull;
    int has_any;
} BenchWinStats;

static void eval_lagrange5(const double xs[5], const double ys[5], double x,
                           double *val_out, double *der_out) {
    double val = 0.0, der = 0.0;
    int i, j, k;
    set_round_near();
    for (i = 0; i < 5; i++) {
        double denom = 1.0, num = 1.0, dnum = 0.0;
        for (j = 0; j < 5; j++) {
            if (j == i) continue;
            denom *= (xs[i] - xs[j]);
            num *= (x - xs[j]);
            double prod = 1.0;
            for (k = 0; k < 5; k++) {
                if (k == i || k == j) continue;
                prod *= (x - xs[k]);
            }
            dnum += prod;
        }
        val += ys[i] * (num / denom);
        der += ys[i] * (dnum / denom);
    }
    set_round_up();
    *val_out = to_dyadic48(val);
    *der_out = to_dyadic24(der);
}

static int certify_bench_piece(I sub_s, I Lam_iv, const double xs[5], const double ys[5],
                               double s_lam0, double s_lam4, double R_star, double dw_base,
                               int need_Mpp, int need_w0p, int depth, BenchWinStats *st, LeafList *ll) {
    double wt_j, ss_j, s_lam;
    Box2DCert bc;
    memset(&bc, 0, sizeof(bc));
    eval_lagrange5(xs, ys, imid(sub_s), &wt_j, &ss_j);
    set_round_near();
    s_lam = s_lam0 + ((imid(sub_s) - xs[0]) / (xs[4] - xs[0])) * (s_lam4 - s_lam0);
    set_round_up();
    s_lam = to_dyadic24(s_lam);
    if (certify_box2d_mvt(sub_s, Lam_iv, wt_j, ss_j, s_lam, dw_base, R_star,
                          need_Mpp, 1, &bc) && bc.nondecay &&
        bc.side0_min_rho_margin > 2e-4 && bc.side1_max_rho_margin > 2e-4 &&
        (!need_w0p || ineg_s(bc.w0p)) && ipos(bc.MLam) && (!need_Mpp || ineg_s(bc.Mpp))) {
        st->leaves++;
        leaf_list_push(ll, sub_s, Lam_iv, wt_j, ss_j, s_lam, dw_base, &bc);
        if (!st->has_any) {
            st->M_hull = bc.M_adm; st->w0_hull = bc.tc.w0;
            st->Mpp_hull = bc.Mpp; st->w0p_hull = bc.w0p; st->MLam_hull = bc.MLam;
            st->has_any = 1;
        } else {
            st->M_hull = ihull(st->M_hull, bc.M_adm);
            st->w0_hull = ihull(st->w0_hull, bc.tc.w0);
            if (need_Mpp) st->Mpp_hull = ihull(st->Mpp_hull, bc.Mpp);
            st->w0p_hull = ihull(st->w0p_hull, bc.w0p);
            st->MLam_hull = ihull(st->MLam_hull, bc.MLam);
        }
        return 1;
    }
    if (depth >= 2) return 0;
    {
        double sm = to_dyadic48(imid(sub_s));
        if (!(sm > ilo(sub_s) && sm < ihi(sub_s))) sm = imid(sub_s);
        return certify_bench_piece(iiv(ilo(sub_s), sm), Lam_iv, xs, ys, s_lam0, s_lam4, R_star, dw_base, need_Mpp, need_w0p, depth + 1, st, ll)
            && certify_bench_piece(iiv(sm, ihi(sub_s)), Lam_iv, xs, ys, s_lam0, s_lam4, R_star, dw_base, need_Mpp, need_w0p, depth + 1, st, ll);
    }
}

static int certify_bench_window(int sL6, int sR6, double Lam, double wt_hint,
                                double R_star, double dw_base, int nsub, int need_Mpp,
                                int need_w0p, BenchWinStats *st, LeafList *ll) {
    I Lam_iv = ipt(Lam);
    double xs[5], ys[5], wLp0, wLp4, s_lam0, s_lam4;
    int j;
    int sL7 = sL6 * 10, sR7 = sR6 * 10;
    set_round_near();
    for (j = 0; j < 5; j++) xs[j] = (sL7 + (sR7 - sL7) * 0.25 * j) * 1e-7;
    set_round_up();
    for (j = 0; j < 5; j++) {
        ys[j] = heur_find_wt(xs[j], Lam, (j == 0) ? wt_hint : ys[j - 1]);
    }
    wLp0 = heur_find_wt(xs[0], Lam + 2e-4, ys[0]);
    wLp4 = heur_find_wt(xs[4], Lam + 2e-4, ys[4]);
    set_round_near();
    s_lam0 = (wLp0 - ys[0]) / 2e-4;
    s_lam4 = (wLp4 - ys[4]) / 2e-4;
    set_round_up();

    st->leaves = 0;
    st->has_any = 0;
    for (j = 0; j < nsub; j++) {
        int a7 = sL7 + (sR7 - sL7) * j / nsub;
        int b7 = sL7 + (sR7 - sL7) * (j + 1) / nsub;
        I sub_s = ihull(irat(a7, 10000000), irat(b7, 10000000));
        if (!certify_bench_piece(sub_s, Lam_iv, xs, ys, s_lam0, s_lam4, R_star, dw_base, need_Mpp, need_w0p, 0, st, ll))
            return 0;
    }
    return 1;
}

typedef struct {
    long leaves_mp;
    long leaves_mpp;
    long fails;
} GapStats;

/* Certify that every point in [a, b]/den satisfies (sgn > 0 ? M_sig > 0 : M_sig < 0)
 * OR M_ss < 0 (with non-decay of phi_w). Together with M_sig having sign `sgn` at
 * both endpoints of the closed gap interval, this excludes any zero of M_sig and
 * proves strict sign `sgn` throughout the entire gap interval. */
static void certify_gap_interval(int a, int b, int den, I Lam_iv, const Biquart *bq,
                                 int sgn, int depth, GapStats *st, LeafList *ll) {
    I s = ihull(irat(a, den), irat(b, den));
    double w, ss, sL;
    Box2DCert bc;
    memset(&bc, 0, sizeof(bc));
    const double dws[3] = {1e-7, 1e-8, 2e-9};
    const double Rs[3]  = {15.0, 16.0, 17.0};
    double wd;
    int k;

    set_round_near();
    wd = (double)(b - a) / (double)den;
    set_round_up();
    eval_biquart(bq, imid(s), imid(Lam_iv), &w, &ss, &sL);

    /* Fast path: full_j2 = 0 (first derivatives only) at one level per box width */
    if (wd > 4e-5) {
        if (certify_box2d_mvt(s, Lam_iv, w, ss, sL, dws[0], Rs[0], 0, 0, &bc) && bc.nondecay &&
            bc.side0_min_rho_margin > 2e-4 && bc.side1_max_rho_margin > 2e-4) {
            if (sgn > 0 ? ipos(bc.Mp) : ineg_s(bc.Mp)) {
                st->leaves_mp++;
                leaf_list_push(ll, s, Lam_iv, w, ss, sL, dws[0], &bc);
                return;
            }
        }
    } else {
        if (certify_box2d_mvt(s, Lam_iv, w, ss, sL, dws[1], Rs[1], 0, 0, &bc) && bc.nondecay &&
            bc.side0_min_rho_margin > 2e-4 && bc.side1_max_rho_margin > 2e-4) {
            if (sgn > 0 ? ipos(bc.Mp) : ineg_s(bc.Mp)) {
                st->leaves_mp++;
                leaf_list_push(ll, s, Lam_iv, w, ss, sL, dws[1], &bc);
                return;
            }
        }
        /* Near the turning window (small width), fall back to full_j2 = 1 (M_sig sign or M_ss < 0) */
        if (wd <= 1.5e-5) {
            for (k = 1; k < 3; k++) {
                if (certify_box2d_mvt(s, Lam_iv, w, ss, sL, dws[k], Rs[k], 1, 0, &bc) && bc.nondecay &&
                    bc.side0_min_rho_margin > 2e-4 && bc.side1_max_rho_margin > 2e-4) {
                    if (sgn > 0 ? ipos(bc.Mp) : ineg_s(bc.Mp)) {
                        st->leaves_mp++;
                        leaf_list_push(ll, s, Lam_iv, w, ss, sL, dws[k], &bc);
                        return;
                    }
                    if (ineg_s(bc.Mpp)) {
                        st->leaves_mpp++;
                        leaf_list_push(ll, s, Lam_iv, w, ss, sL, dws[k], &bc);
                        return;
                    }
                }
            }
        }
    }
    if (depth >= 9 || (b - a) < 2) {
        st->fails++;
        printf("    FAIL gap [%d,%d]/%d\n", a, b, den);
        fflush(stdout);
        return;
    }
    {
        int m = a + (b - a) / 2;
        certify_gap_interval(a, m, den, Lam_iv, bq, sgn, depth + 1, st, ll);
        certify_gap_interval(m, b, den, Lam_iv, bq, sgn, depth + 1, st, ll);
    }
}

static int verify_gap_segment_joins(const LeafList *ll, int start_a, int end_b, int den,
                                    int st_step, double Lam_d, const Biquart *bq,
                                    const LeafBracket ep_bounds[2], int ep_flags[2],
                                    double *min_ov_out) {
    /* Verify intra-shard leaf overlaps (handling 1-ulp rational split enclosures)
     * and inter-shard / endpoint containment of dw=2e-10 anchors. */
    I Lam_iv = ipt(Lam_d);
    int k, ok = 1;
    if (ll->count == 0) return 1;
    for (k = 0; k < ll->count - 1; k++) {
        double a_hi = ihi(ll->items[k].sig), b_lo = ilo(ll->items[k + 1].sig);
        if (b_lo <= a_hi && (a_hi - b_lo) < 1e-12) {
            if (!bracket_overlap_box(&ll->items[k], &ll->items[k + 1], b_lo, a_hi, Lam_d, Lam_d, min_ov_out)) {
                /* When adjacent leaves use different R_star levels (e.g. R=16 vs R=17),
                 * certify a shared dw=2e-10, R=20.0 canonical point anchor at [b_lo, a_hi]
                 * and verify both adjacent leaves strictly contain it (tail-funnel transitivity). */
                I s_j = ihull(ipt(b_lo), ipt(a_hi));
                double w_j, ss_j, sL_j;
                Box2DCert bc_j;
                memset(&bc_j, 0, sizeof(bc_j));
                eval_biquart(bq, imid(s_j), Lam_d, &w_j, &ss_j, &sL_j);
                if (!(certify_box2d_mvt(s_j, Lam_iv, w_j, ss_j, sL_j, 2e-10, 20.0, 0, 0, &bc_j) && bc_j.nondecay)) {
                    ok = 0;
                } else {
                    LeafBracket pt = leaf_bracket_make(s_j, Lam_iv, w_j, ss_j, sL_j, 2e-10, &bc_j);
                    if (!bracket_contain_box(&ll->items[k], &pt, b_lo, a_hi, Lam_d, Lam_d, min_ov_out) ||
                        !bracket_contain_box(&ll->items[k + 1], &pt, b_lo, a_hi, Lam_d, Lam_d, min_ov_out))
                        ok = 0;
                }
            }
        }
    }
    /* At every start/end of a shard's contiguous coarse run, anchor to a dw=2e-10 point bracket */
    for (k = 0; k < ll->count; k++) {
        int is_run_start = (k == 0) || (ilo(ll->items[k].sig) > ihi(ll->items[k - 1].sig));
        int is_run_end   = (k == ll->count - 1) || (ilo(ll->items[k + 1].sig) > ihi(ll->items[k].sig));
        if (is_run_start) {
            I s_start = ep_flags[0] ? ep_bounds[0].sig : irat(start_a, den);
            if (ilo(ll->items[k].sig) <= ihi(s_start) && ilo(s_start) <= ihi(ll->items[k].sig) && ep_flags[0]) {
                if (!bracket_contain_box(&ll->items[k], &ep_bounds[0], ilo(s_start), ihi(s_start), Lam_d, Lam_d, min_ov_out))
                    ok = 0;
            } else {
                /* Find exact integer grid coordinate i_bnd = start_a + q * st_step matching ilo(sig) */
                int q = (int)((ilo(ll->items[k].sig) * den - start_a + 0.5 * st_step) / st_step);
                int i_bnd = start_a + q * st_step;
                I s_p = irat(i_bnd, den);
                double w_p, ss_p, sL_p;
                Box2DCert bc_p;
                memset(&bc_p, 0, sizeof(bc_p));
                eval_biquart(bq, imid(s_p), Lam_d, &w_p, &ss_p, &sL_p);
                if (!(certify_box2d_mvt(s_p, Lam_iv, w_p, ss_p, sL_p, 2e-10, 20.0, 0, 0, &bc_p) && bc_p.nondecay)) {
                    ok = 0;
                } else {
                    LeafBracket pt = leaf_bracket_make(s_p, Lam_iv, w_p, ss_p, sL_p, 2e-10, &bc_p);
                    if (!bracket_contain_box(&ll->items[k], &pt, ilo(s_p), ihi(s_p), Lam_d, Lam_d, min_ov_out))
                        ok = 0;
                }
            }
        }
        if (is_run_end) {
            I s_end = ep_flags[1] ? ep_bounds[1].sig : irat(end_b, den);
            if (ilo(s_end) <= ihi(ll->items[k].sig) && ilo(ll->items[k].sig) <= ihi(s_end) && ep_flags[1]) {
                if (!bracket_contain_box(&ll->items[k], &ep_bounds[1], ilo(s_end), ihi(s_end), Lam_d, Lam_d, min_ov_out))
                    ok = 0;
            } else {
                int q = (int)((ihi(ll->items[k].sig) * den - start_a + 0.5 * st_step) / st_step);
                int i_bnd = start_a + q * st_step;
                I s_p = irat(i_bnd, den);
                double w_p, ss_p, sL_p;
                Box2DCert bc_p;
                memset(&bc_p, 0, sizeof(bc_p));
                eval_biquart(bq, imid(s_p), Lam_d, &w_p, &ss_p, &sL_p);
                if (!(certify_box2d_mvt(s_p, Lam_iv, w_p, ss_p, sL_p, 2e-10, 20.0, 0, 0, &bc_p) && bc_p.nondecay)) {
                    ok = 0;
                } else {
                    LeafBracket pt = leaf_bracket_make(s_p, Lam_iv, w_p, ss_p, sL_p, 2e-10, &bc_p);
                    if (!bracket_contain_box(&ll->items[k], &pt, ilo(s_p), ihi(s_p), Lam_d, Lam_d, min_ov_out))
                        ok = 0;
                }
            }
        }
    }
    return ok;
}

static int run_gap_closure(int gap_lam_filter, int shard_id, int n_shards) {
    const int gap_lams[3] = {0, 1, 2};
    const int pad_e6 = 20;
    const int den = 10000000;
    const int st_step = 1000; /* 1e-4 coarse pieces in units of 1e-7 */
    int li, all_ok = 1;

    printf("[3] GAP-CLOSURE MAXIMISER UNIQUENESS ON [0.2670, 0.2740] (SHARD %d/%d)\n",
           shard_id, n_shards);
    for (li = 0; li < 3; li++) {
        int L = gap_lams[li];
        if (gap_lam_filter >= 0 && L != gap_lam_filter) continue;
        const BenchSpec *b = &BENCH_SPECS[L];
        int sL6 = b->sigL_e6 - pad_e6;
        int sR6 = b->sigR_e6 + pad_e6;
        int sL7 = sL6 * 10, sR7 = sR6 * 10;
        I Lam_iv = ipt((double)L);
        Biquart bq;
        double L0 = (L == 0) ? 0.0 : ((L == 1) ? 0.75 : 1.75);
        double h;
        int i, j, task_idx = 0;
        GapStats stL = {0, 0, 0}, stR = {0, 0, 0};
        LeafList llL = {NULL, 0, 0}, llR = {NULL, 0, 0};
        LeafBracket ep_lb[4];
        int ep_ok = 1;
        memset(ep_lb, 0, sizeof(ep_lb));

        set_round_near();
        for (i = 0; i < 5; i++) {
            bq.xs[i] = 0.2670 + 0.0070 * 0.25 * i;
            bq.Ls[i] = L0 + 0.0625 * i;
        }
        set_round_up();
        h = heur_find_wt(0.2705, (double)L, b->wt_c);
        for (i = 0; i < 5; i++) {
            for (j = 0; j < 5; j++) {
                bq.w[i][j] = heur_find_wt(bq.xs[i], bq.Ls[j], h);
            }
        }

        for (i = 2670000; i < sL7; i += st_step) {
            int end = (i + st_step < sL7) ? (i + st_step) : sL7;
            if ((task_idx % n_shards) == shard_id) {
                certify_gap_interval(i, end, den, Lam_iv, &bq, +1, 0, &stL, &llL);
            }
            task_idx++;
        }
        for (i = sR7; i < 2740000; i += st_step) {
            int end = (i + st_step < 2740000) ? (i + st_step) : 2740000;
            if ((task_idx % n_shards) == shard_id) {
                certify_gap_interval(i, end, den, Lam_iv, &bq, -1, 0, &stR, &llR);
            }
            task_idx++;
        }

        /* Certify boundary endpoints where needed (shard 0 always checks all 4; any shard
         * touching an endpoint also checks containment against the canonical endpoint bracket).
         * Use the exact same canonical rational enclosures and imid() centers as benchmarks & walls. */
        {
            I ep_sig[4] = {
                irat(RECT_SIGL_E4, 10000),
                irat(sL6, 1000000),
                irat(sR6, 1000000),
                irat(RECT_SIGR_E4, 10000)
            };
            int ep_sgn[4] = {+1, +1, -1, -1};
            int need_ep[4] = {0, 0, 0, 0};
            if (shard_id == 0) {
                for (i = 0; i < 4; i++) need_ep[i] = 1;
            }
            if (llL.count > 0 && ilo(llL.items[0].sig) <= ihi(ep_sig[0])) need_ep[0] = 1;
            if (llL.count > 0 && ihi(llL.items[llL.count - 1].sig) >= ilo(ep_sig[1])) need_ep[1] = 1;
            if (llR.count > 0 && ilo(llR.items[0].sig) <= ihi(ep_sig[2])) need_ep[2] = 1;
            if (llR.count > 0 && ihi(llR.items[llR.count - 1].sig) >= ilo(ep_sig[3])) need_ep[3] = 1;
            for (i = 0; i < 4; i++) {
                if (!need_ep[i]) continue;
                I s_ep = ep_sig[i];
                double w_ep, ss_ep, sL_ep;
                Box2DCert bc_ep;
                memset(&bc_ep, 0, sizeof(bc_ep));
                heur_tangent_plane(imid(s_ep), (double)L, b->wt_c, &w_ep, &ss_ep, &sL_ep);
                int ok_ep = certify_box2d_mvt(s_ep, Lam_iv, w_ep, ss_ep, sL_ep, 2e-10, 20.0, 0, 0, &bc_ep)
                            && bc_ep.nondecay && (ep_sgn[i] > 0 ? ipos(bc_ep.Mp) : ineg_s(bc_ep.Mp));
                if (!ok_ep) ep_ok = 0;
                ep_lb[i] = leaf_bracket_make(s_ep, Lam_iv, w_ep, ss_ep, sL_ep, 2e-10, &bc_ep);
            }
            double min_ov = 1e100;
            int epL_flags[2] = {need_ep[0], need_ep[1]};
            int epR_flags[2] = {need_ep[2], need_ep[3]};
            LeafBracket epL[2] = {ep_lb[0], ep_lb[1]};
            LeafBracket epR[2] = {ep_lb[2], ep_lb[3]};
            int join_ok = verify_gap_segment_joins(&llL, 2670000, sL7, den, st_step, (double)L, &bq, epL, epL_flags, &min_ov)
                       && verify_gap_segment_joins(&llR, sR7, 2740000, den, st_step, (double)L, &bq, epR, epR_flags, &min_ov);
            if (!join_ok) ep_ok = 0;
        }

        leaf_list_free(&llL);
        leaf_list_free(&llR);

        int ok = ep_ok && (stL.fails == 0) && (stR.fails == 0);
        if (!ok) all_ok = 0;
        printf("  gap Lam=%d [0.2670,0.%06d] U [0.%06d,0.2740] (shard %d/%d): %s | ep=%d | L(Mp=%ld,Mpp=%ld) R(Mp=%ld,Mpp=%ld) fails=%ld\n",
               L, sL6, sR6, shard_id, n_shards, ok ? "PASS" : "FAIL", ep_ok,
               stL.leaves_mp, stL.leaves_mpp, stR.leaves_mp, stR.leaves_mpp,
               stL.fails + stR.fails);
        fflush(stdout);
    }
    printf("\n");
    return all_ok;
}

static int parse_int_arg(const char *s, int *out) {
    char *end = NULL;
    long v;
    if (!s || s[0] == '\0') return 0;
    v = strtol(s, &end, 10);
    if (end == s || *end != '\0' || v < -1000000L || v > 1000000L) return 0;
    *out = (int)v;
    return 1;
}

int main(int argc, char **argv) {
    int shard_id = 0, n_shards = 1, only_slabs = 0, skip_slabs = 0, bench_idx = -1;
    int has_bench_idx = 0, has_gap_lam = 0;
    int only_gap = 0, gap_lam_filter = -1, only_sabotage = 0;
    int all_ok = 1, i;

    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--shard") == 0) {
            if (i + 2 >= argc || !parse_int_arg(argv[i + 1], &shard_id) ||
                !parse_int_arg(argv[i + 2], &n_shards)) {
                fprintf(stderr, "FATAL: --shard requires two integer arguments\n");
                return 2;
            }
            i += 2;
        } else if (strcmp(argv[i], "--bench-idx") == 0) {
            if (i + 1 >= argc || !parse_int_arg(argv[i + 1], &bench_idx)) {
                fprintf(stderr, "FATAL: --bench-idx requires an integer argument\n");
                return 2;
            }
            has_bench_idx = 1;
            skip_slabs = 1;
            i += 1;
        } else if (strcmp(argv[i], "--only-slabs") == 0) {
            only_slabs = 1;
        } else if (strcmp(argv[i], "--skip-slabs") == 0) {
            skip_slabs = 1;
        } else if (strcmp(argv[i], "--only-gap") == 0) {
            only_gap = 1;
        } else if (strcmp(argv[i], "--gap-lam") == 0) {
            if (i + 1 >= argc || !parse_int_arg(argv[i + 1], &gap_lam_filter)) {
                fprintf(stderr, "FATAL: --gap-lam requires an integer argument\n");
                return 2;
            }
            has_gap_lam = 1;
            only_gap = 1;
            i += 1;
        } else if (strcmp(argv[i], "--only-sabotage") == 0) {
            only_sabotage = 1;
            skip_slabs = 1;
        } else {
            fprintf(stderr, "FATAL: unknown option '%s'\n", argv[i]);
            return 2;
        }
    }

    if (n_shards <= 0 || shard_id < 0 || shard_id >= n_shards) {
        fprintf(stderr, "FATAL: invalid shard parameters shard_id=%d n_shards=%d\n", shard_id, n_shards);
        return 2;
    }
    if (has_bench_idx && (bench_idx < 0 || bench_idx >= N_BENCH)) {
        fprintf(stderr, "FATAL: invalid bench_idx=%d (must be in [0, %d))\n", bench_idx, N_BENCH);
        return 2;
    }
    if (has_gap_lam && gap_lam_filter != 0 && gap_lam_filter != 1 && gap_lam_filter != 2) {
        fprintf(stderr, "FATAL: invalid gap_lam=%d (must be 0, 1, or 2)\n", gap_lam_filter);
        return 2;
    }

    check_mxcsr_ieee();
    require_fesetround(FE_UPWARD);
    set_round_up();

    if (only_gap) {
        all_ok = run_gap_closure(gap_lam_filter, shard_id, n_shards);
        printf("%s\n", all_ok ? "ALL CERTIFICATIONS PASSED" : "CERTIFICATION FAILED");
        return all_ok ? 0 : 1;
    }

    if (!only_slabs && !only_sabotage && shard_id == 0) {
        /* Benchmark parameter table for Lam = {0, 1, 2, 5, 10, 15, 20, 30, 50, 100} */
        const double R_end_t[N_BENCH]    = {20.0, 20.0, 20.0, 20.0, 20.0, 20.5, 21.0, 21.0, 23.0, 26.0};
        const double R_mid_t[N_BENCH]    = {17.0, 17.0, 17.0, 17.0, 17.5, 18.0, 18.5, 21.0, 23.0, 22.0};
        const double dw_pt_t[N_BENCH]    = {2e-10, 2e-10, 2e-10, 1e-10, 5e-11, 2e-11, 2e-11, 5e-11, 5e-11, 5e-11};
        const double dw_win_t[N_BENCH]   = {1e-8,  1e-8,  8e-9,  4e-9,  1e-9,  4e-10, 1.5e-10, 2e-9, 5e-10, 2e-10};
        const int    pad_e6_t[N_BENCH]   = {20,    20,    20,    15,    15,    15,    15,    40,    40,    150};
        const int    nsub_t[N_BENCH]     = {30,    45,    50,    90,    180,   200,   320,   70,    140,   1000};
        const int    need_mpp_t[N_BENCH] = {1,     1,     1,     1,     1,     1,     1,     0,     0,     0};
        const int    need_w0p_t[N_BENCH] = {1,     1,     1,     1,     1,     1,     1,     1,     1,     0};
        const double R_iso_t[6]          = {16.0,  16.0,  16.0,  16.0,  17.0,  20.0};

        printf("==========================================================================\n");
        printf("CSW 4D SELF-INTERACTING BOSON STAR TURNING-CURVE & SPECTRAL CERTIFIER\n");
        printf("Strict IEEE-754 binary64 MXCSR directed rounding | Zero-libm / Zero-FMA\n");
        printf("==========================================================================\n\n");

        printf("[1] HIGH-PRECISION BENCHMARKS & DIRECT PLUCKER/RICCATI SPECTRAL STABILITY\n");
        I sig_c_bench[N_BENCH];
        memset(sig_c_bench, 0, sizeof(sig_c_bench));
        for (i = 0; i < N_BENCH; i++) {
            if (bench_idx >= 0 && i != bench_idx) continue;
            const BenchSpec *b = &BENCH_SPECS[i];
            I Lam_iv = ipt((double)b->lam_int);
            int sL6 = b->sigL_e6 - pad_e6_t[i];
            int sR6 = b->sigR_e6 + pad_e6_t[i];
            I sL = irat(sL6, 1000000);
            I sR = irat(sR6, 1000000);
            I sWin = ihull(sL, sR);
            double wtL, ssL, sLL, wtR, ssR, sLR;
            Box2DCert bcL, bcR;
            memset(&bcL, 0, sizeof(bcL));
            memset(&bcR, 0, sizeof(bcR));

            heur_tangent_plane(imid(sL), (double)b->lam_int, b->wt_c, &wtL, &ssL, &sLL);
            heur_tangent_plane(imid(sR), (double)b->lam_int, b->wt_c, &wtR, &ssR, &sLR);

            int okL = certify_box2d_mvt(sL, Lam_iv, wtL, ssL, sLL, dw_pt_t[i], R_end_t[i], 0, 0, &bcL)
                      && ipos(bcL.Mp) && bcL.nondecay;
            int okR = certify_box2d_mvt(sR, Lam_iv, wtR, ssR, sLR, dw_pt_t[i], R_end_t[i], 0, 0, &bcR)
                      && ineg_s(bcR.Mp) && bcR.nondecay;

            BenchWinStats wst;
            LeafList llW = {NULL, 0, 0};
            memset(&wst, 0, sizeof(wst));
            int okW = (okL && okR) ? certify_bench_window(sL6, sR6, (double)b->lam_int, b->wt_c,
                                                          R_mid_t[i], dw_win_t[i], nsub_t[i],
                                                          need_mpp_t[i], need_w0p_t[i], &wst, &llW) : 0;
            int okJoin = 0;
            if (okL && okR && okW && llW.count > 0) {
                double Lam_d = (double)b->lam_int;
                LeafBracket lbL = leaf_bracket_make(sL, Lam_iv, wtL, ssL, sLL, dw_pt_t[i], &bcL);
                LeafBracket lbR = leaf_bracket_make(sR, Lam_iv, wtR, ssR, sLR, dw_pt_t[i], &bcR);
                int k;
                okJoin = (ilo(llW.items[0].sig) <= ihi(sL) && ilo(sL) <= ihi(llW.items[0].sig))
                      && (ilo(sR) <= ihi(llW.items[llW.count - 1].sig) && ilo(llW.items[llW.count - 1].sig) <= ihi(sR))
                      && bracket_contain_box(&llW.items[0], &lbL, ilo(sL), ihi(sL), Lam_d, Lam_d, NULL)
                      && bracket_contain_box(&llW.items[llW.count - 1], &lbR, ilo(sR), ihi(sR), Lam_d, Lam_d, NULL);
                for (k = 0; k < llW.count - 1 && okJoin; k++) {
                    double a_hi = ihi(llW.items[k].sig), b_lo = ilo(llW.items[k + 1].sig);
                    if (!(b_lo <= a_hi && (a_hi - b_lo) < 1e-12)) okJoin = 0;
                    else if (!bracket_overlap_box(&llW.items[k], &llW.items[k + 1], b_lo, a_hi, Lam_d, Lam_d, NULL)) okJoin = 0;
                }
            }
            leaf_list_free(&llW);
            if (!okJoin) okW = 0;

            double Mmax_lo = (okL && okR) ? dmax(ilo(bcL.M_adm), ilo(bcR.M_adm)) : 0.0;
            double Mmax_hi = (okL && okR && wst.has_any) ? ihi(ihull(wst.M_hull, ihull(bcL.M_adm, bcR.M_adm))) : 0.0;
            if (okL && okR && okW && need_mpp_t[i] && ineg_s(wst.Mpp_hull)) {
                I neg_mpp_lo = ineg(wst.Mpp_hull);
                I conc_hi_L = iadd(bcL.M_adm, idiv(isq(bcL.Mp), iscale(neg_mpp_lo, 2.0)));
                I conc_hi_R = iadd(bcR.M_adm, idiv(isq(bcR.Mp), iscale(neg_mpp_lo, 2.0)));
                double ch = dmin(ihi(conc_hi_L), ihi(conc_hi_R));
                if (ch < Mmax_hi && ch >= Mmax_lo) Mmax_hi = ch;
            }
            I Mmax_iv = iiv(Mmax_lo, Mmax_hi);
            sig_c_bench[i] = sWin;

            printf("  Lam = %3d: %s (L=%d R=%d W=%d leaves=%d)\n",
                   b->lam_int, (okL && okR && okW) ? "PASS" : "FAIL", okL, okR, okW, wst.leaves);
            fflush(stdout);
            if (!(okL && okR && okW)) { all_ok = 0; continue; }

            printf("    sigma_c  in "); print_iv("%.6f", "%.6f", sWin);
            printf(" hex="); print_iv_hex(sWin); printf("\n");
            printf("    M_max    in "); print_iv("%.8f", "%.8f", Mmax_iv);
            printf(" hex="); print_iv_hex(Mmax_iv); printf("\n");
            if (b->lam_int > 0) {
                I ratio = idiv(Mmax_iv, isqrt(Lam_iv));
                printf("    M/sqrtL  in "); print_iv("%.6f", "%.6f", ratio); printf("\n");
            }
            printf("    w0(s_c)  in "); print_iv("%.6f", "%.6f", wst.w0_hull);
            if (need_w0p_t[i]) {
                printf(" | w0_s in "); print_iv("%.4f", "%.4f", wst.w0p_hull); printf("\n");
            } else {
                double wtM, ssM, sLM;
                Box2DCert bcM;
                memset(&bcM, 0, sizeof(bcM));
                I sMid = irat(sL6 + sR6, 2000000);
                heur_tangent_plane(imid(sMid), (double)b->lam_int, b->wt_c, &wtM, &ssM, &sLM);
                int okM = certify_box2d_mvt(sMid, Lam_iv, wtM, ssM, sLM, dw_pt_t[i], R_end_t[i], 0, 1, &bcM)
                          && bcM.nondecay && ineg_s(bcM.w0p);
                printf(" | w0_s(mid) in "); print_iv("%.4f", "%.4f", bcM.w0p);
                printf(" [%s]\n", okM ? "PASS" : "FAIL");
                if (!okM) all_ok = 0;
            }
            if (need_mpp_t[i]) {
                printf("    M_ss     in "); print_iv("%.4f", "%.4f", wst.Mpp_hull);
                printf(" | dM_max/dLam in "); print_iv("%.6f", "%.6f", wst.MLam_hull); printf("\n");
            } else {
                printf("    dM_max/dLam in "); print_iv("%.6f", "%.6f", wst.MLam_hull); printf("\n");
            }

            /* Direct Plucker + degree-3 Riccati spectral stability anchors across Lam = 0..20
             * and turning-point spectral isolation (+/-0.002) across Lam = 0..15. */
            if (b->lam_int <= 20) {
                ModeCert mc_sub, mc_sup;
                memset(&mc_sub, 0, sizeof(mc_sub));
                memset(&mc_sup, 0, sizeof(mc_sup));
                int sub_e3 = b->sig_sub_e3;
                int sup_e3 = b->sig_sup_e3;
                I s_sub = irat(sub_e3, 1000);
                I s_sup = irat(sup_e3, 1000);
                double w_sub = heur_find_wt(ilo(s_sub), (double)b->lam_int, b->wt_sub);
                double w_sup = heur_find_wt(ilo(s_sup), (double)b->lam_int, b->wt_sup);
                int ok_sub, ok_sup;
                if (b->lam_int <= 10) {
                    double R_sub = (b->lam_int == 10) ? 17.0 : 16.0;
                    double dw_plk = 5e-11;
                    ok_sub = certify_star_modes_sh(s_sub, Lam_iv, w_sub - dw_plk, w_sub + dw_plk,
                                                   R_sub, 0, 0, 1.0, ipt(0.0), &mc_sub);
                    ok_sup = certify_star_modes_sh(s_sup, Lam_iv, w_sup - dw_plk, w_sup + dw_plk,
                                                   16.0, 1, 0, 1.0, ipt(0.0), &mc_sup);
                } else if (b->lam_int == 15) {
                    ok_sub = certify_star_modes_mvt_sh(s_sub, Lam_iv, w_sub, 0.0, 2e-11, 20.0, 0, ipt(0.0), &mc_sub);
                    ok_sup = certify_star_modes_sh(s_sup, Lam_iv, w_sup - 5e-11, w_sup + 5e-11,
                                                   16.0, 1, 0, 1.0, ipt(0.0), &mc_sup);
                } else {
                    ok_sub = certify_star_modes_mvt_sh(s_sub, Lam_iv, w_sub, 0.0, 2e-11, 20.0, 0, ipt(0.0), &mc_sub);
                    ok_sup = certify_star_modes_mvt_sh(s_sup, Lam_iv, w_sup, 0.0, 2e-11, 17.0, 1, ipt(0.0), &mc_sup);
                }
                printf("    Plucker: sub("); print_near("%.3f", sub_e3 / 1000.0);
                printf(") N<0=0 [%s rk>=", ok_sub ? "PASS" : "FAIL");
                print_lo("%.4f", mc_sub.rk_eig_lo);
                printf(" mt>="); print_lo("%.4f", mc_sub.mtail_eig_lo);
                printf("] | sup("); print_near("%.3f", sup_e3 / 1000.0);
                printf(") N<0=1 [%s rk>=", ok_sup ? "PASS" : "FAIL");
                print_lo("%.4f", mc_sup.rk_eig_lo);
                printf(" mt>="); print_lo("%.4f", mc_sup.mtail_eig_lo);
                printf("]\n");
                fflush(stdout);
                if (!(ok_sub && ok_sup)) all_ok = 0;

                if (b->lam_int <= 15) {
                    ModeCert mcm, mcp;
                    memset(&mcm, 0, sizeof(mcm));
                    memset(&mcp, 0, sizeof(mcp));
                    I sMid = irat(b->sigL_e6 + b->sigR_e6, 2000000);
                    double wtM, ssM, sLM;
                    heur_tangent_plane(imid(sMid), (double)b->lam_int, b->wt_c, &wtM, &ssM, &sLM);
                    int ok_im = certify_star_modes_mvt_sh(sMid, Lam_iv, wtM, ssM, 2e-11, R_iso_t[i], 0, ineg(irat(1, 500)), &mcm);
                    int ok_ip = certify_star_modes_mvt_sh(sMid, Lam_iv, wtM, ssM, 2e-11, R_iso_t[i], 1, irat(1, 500), &mcp);
                    printf("    Isolation(mid="); print_near("%.7f", (b->sigL_e6 + b->sigR_e6) * 0.5e-6);
                    printf("): N<-0.002=0 [%s rk>=", ok_im ? "PASS" : "FAIL");
                    print_lo("%.4f", mcm.rk_eig_lo);
                    printf(" mt>="); print_lo("%.4f", mcm.mtail_eig_lo);
                    printf("] | N<+0.002=1 [%s rk>=", ok_ip ? "PASS" : "FAIL");
                    print_lo("%.4f", mcp.rk_eig_lo);
                    printf(" mt>="); print_lo("%.4f", mcp.mtail_eig_lo);
                    printf("]\n");
                    fflush(stdout);
                    if (!(ok_im && ok_ip)) all_ok = 0;
                }
            }
        }
        /* Certified non-monotonicity: sigma_c(0) < sigma_c(1) and sigma_c(2) < sigma_c(1) */
        if (bench_idx < 0) {
            int ok_inc = (ilo(sig_c_bench[1]) > ihi(sig_c_bench[0]));
            int ok_dec = (ihi(sig_c_bench[2]) < ilo(sig_c_bench[1]));
            printf("  Certified non-monotonicity sigma_c(1) > sigma_c(0): %s (", ok_inc ? "PASS" : "FAIL");
            print_lo("%.6f", ilo(sig_c_bench[1]));
            printf(" > ");
            print_hi("%.6f", ihi(sig_c_bench[0]));
            printf(")\n");
            printf("  Certified non-monotonicity sigma_c(2) < sigma_c(1): %s (", ok_dec ? "PASS" : "FAIL");
            print_hi("%.6f", ihi(sig_c_bench[2]));
            printf(" < ");
            print_lo("%.6f", ilo(sig_c_bench[1]));
            printf(")\n\n");
            if (!(ok_inc && ok_dec)) all_ok = 0;
        }
    }

    /* [2] Continuous 8-slab zero-gap uniform-rectangle turning-corridor cover
     *     on R = [0.2670, 0.2740] x [0, 2] across ALL real Lam in [0, 2] */
    if (!skip_slabs) {
        printf("[2] CONTINUOUS 8-SLAB UNIFORM-RECTANGLE TURNING-CORRIDOR COVER [0.2670, 0.2740] x [0, 2] (SHARD %d/%d)\n",
               shard_id, n_shards);
        int slabs_done = 0, total_leaves = 0;
        double glob_min_MLam = 1e100, glob_max_w0p = -1e100;
        for (i = shard_id; i < N_RECT_SLABS; i += n_shards) {
            const CorridorSlab *sl = &CORRIDOR_SLABS[i];
            int sL4 = RECT_SIGL_E4, sR4 = RECT_SIGR_E4;
            I sL = irat(sL4, 10000), sR = irat(sR4, 10000);
            double s0_d = sL4 * 1e-4, s1_d = sR4 * 1e-4;
            double L0_d = sl->lam_num * 0.25, L1_d = (sl->lam_num + 1) * 0.25;
            Biquart bq;
            int ii, jj;
            build_corridor_biquart(sl, &bq);

            CorridorStats stL = {0, -1e100, 1e100, ipt(0.0), 0};
            CorridorStats stR = {0, -1e100, 1e100, ipt(0.0), 0};
            CorridorStats stC = {0, -1e100, 1e100, ipt(0.0), 0};
            LeafList llL = {NULL, 0, 0}, llR = {NULL, 0, 0}, llC = {NULL, 0, 0};
            int nLw = 200, ns = 40, nLi = 25;
            int okL = 1, okR = 1, okC = 1, okF = 1;
            int join_ok = 0, join_pairs = 0;
            double join_min_ov = 1e100, join_cov_lo = 0.0, join_cov_hi = 0.0;

            for (jj = 0; jj < nLw && okL; jj++) {
                I Liv = ihull(irat(sl->lam_num * nLw + jj, 4 * nLw),
                              irat(sl->lam_num * nLw + jj + 1, 4 * nLw));
                if (!certify_corridor_leaf(sL, Liv, &bq, 16.0, 5e-8, 0, 0, &stL, &llL)) okL = 0;
            }
            for (jj = 0; jj < nLw && okR; jj++) {
                I Liv = ihull(irat(sl->lam_num * nLw + jj, 4 * nLw),
                              irat(sl->lam_num * nLw + jj + 1, 4 * nLw));
                if (!certify_corridor_leaf(sR, Liv, &bq, 16.0, 5e-8, 1, 0, &stR, &llR)) okR = 0;
            }
            for (ii = 0; ii < ns && okC; ii++) {
                I siv = ihull(irat(sL4 * ns + (sR4 - sL4) * ii, 10000 * ns),
                              irat(sL4 * ns + (sR4 - sL4) * (ii + 1), 10000 * ns));
                for (jj = 0; jj < nLi && okC; jj++) {
                    I Liv = ihull(irat(sl->lam_num * nLi + jj, 4 * nLi),
                                  irat(sl->lam_num * nLi + jj + 1, 4 * nLi));
                    if (!certify_corridor_leaf(siv, Liv, &bq, 13.0, 1e-5, 2, 0, &stC, &llC)) okC = 0;
                }
            }

            if (okL && okR && okC) {
                int k, m;
                /* Consecutive wall leaves along Lambda */
                for (k = 0; k < llL.count - 1 && okF; k++) {
                    double a_hi = ihi(llL.items[k].lam), b_lo = ilo(llL.items[k + 1].lam);
                    if (!(b_lo <= a_hi && (a_hi - b_lo) < 1e-12) ||
                        !bracket_overlap_box(&llL.items[k], &llL.items[k + 1], ilo(sL), ihi(sL), b_lo, a_hi, NULL))
                        okF = 0;
                }
                for (k = 0; k < llR.count - 1 && okF; k++) {
                    double a_hi = ihi(llR.items[k].lam), b_lo = ilo(llR.items[k + 1].lam);
                    if (!(b_lo <= a_hi && (a_hi - b_lo) < 1e-12) ||
                        !bracket_overlap_box(&llR.items[k], &llR.items[k + 1], ilo(sR), ihi(sR), b_lo, a_hi, NULL))
                        okF = 0;
                }
                /* Intra-slab interior shared faces (sigma-faces and Lambda-faces, including 1-ulp split bounds) */
                for (k = 0; k < llC.count && okF; k++) {
                    const LeafBracket *u = &llC.items[k];
                    for (m = k + 1; m < llC.count && okF; m++) {
                        const LeafBracket *v = &llC.items[m];
                        double La = dmax(ilo(u->lam), ilo(v->lam));
                        double Lb = dmin(ihi(u->lam), ihi(v->lam));
                        double sa = dmax(ilo(u->sig), ilo(v->sig));
                        double sb = dmin(ihi(u->sig), ihi(v->sig));
                        if (La < Lb && (Lb - La) > 1e-12 && sa <= sb && (sb - sa) < 1e-12) {
                            if (!bracket_overlap_box(u, v, sa, sb, La, Lb, NULL)) okF = 0;
                        }
                        if (sa < sb && (sb - sa) > 1e-12 && La <= Lb && (Lb - La) < 1e-12) {
                            if (!bracket_overlap_box(u, v, sa, sb, La, Lb, NULL)) okF = 0;
                        }
                    }
                }
                /* Wall-to-interior faces inside slab (wall R*=16 contained in interior R*=13) */
                {
                    CovSeg *wL_segs = (CovSeg *)malloc((size_t)(llL.count * 4 + 16) * sizeof(CovSeg));
                    CovSeg *wR_segs = (CovSeg *)malloc((size_t)(llR.count * 4 + 16) * sizeof(CovSeg));
                    int n_wL_s = 0, n_wR_s = 0;
                    if (!wL_segs || !wR_segs) { fprintf(stderr, "FATAL: OOM in wall face check\n"); exit(2); }
                    for (k = 0; k < llC.count && okF; k++) {
                        const LeafBracket *u = &llC.items[k];
                        if (ilo(u->sig) <= ihi(sL) && ilo(sL) <= ihi(u->sig)) {
                            for (m = 0; m < llL.count && okF; m++) {
                                const LeafBracket *w = &llL.items[m];
                                double La = dmax(ilo(u->lam), ilo(w->lam));
                                double Lb = dmin(ihi(u->lam), ihi(w->lam));
                                if (La < Lb) {
                                    if (!bracket_contain_box(u, w, ilo(sL), ihi(sL), La, Lb, NULL)) okF = 0;
                                    else if (n_wL_s < llL.count * 4 + 16) { wL_segs[n_wL_s].lo = La; wL_segs[n_wL_s].hi = Lb; n_wL_s++; }
                                }
                            }
                        }
                        if (ilo(u->sig) <= ihi(sR) && ilo(sR) <= ihi(u->sig)) {
                            for (m = 0; m < llR.count && okF; m++) {
                                const LeafBracket *w = &llR.items[m];
                                double La = dmax(ilo(u->lam), ilo(w->lam));
                                double Lb = dmin(ihi(u->lam), ihi(w->lam));
                                if (La < Lb) {
                                    if (!bracket_contain_box(u, w, ilo(sR), ihi(sR), La, Lb, NULL)) okF = 0;
                                    else if (n_wR_s < llR.count * 4 + 16) { wR_segs[n_wR_s].lo = La; wR_segs[n_wR_s].hi = Lb; n_wR_s++; }
                                }
                            }
                        }
                    }
                    if (okF && (!verify_zero_gap_cover(wL_segs, n_wL_s, L0_d, L1_d, NULL, NULL) ||
                                !verify_zero_gap_cover(wR_segs, n_wR_s, L0_d, L1_d, NULL, NULL)))
                        okF = 0;
                    free(wL_segs);
                    free(wR_segs);
                }
                /* Slab-to-slab join along exact rational interface Lambda = L1_d */
                if (i + 1 < N_RECT_SLABS && okF) {
                    const CorridorSlab *sl_next = &CORRIDOR_SLABS[i + 1];
                    Biquart bq_next;
                    CorridorStats dmy = {0, -1e100, 1e100, ipt(0.0), 0};
                    LeafList llL_n = {NULL, 0, 0}, llR_n = {NULL, 0, 0}, llC_n = {NULL, 0, 0};
                    int seg_cap = 1024;
                    CovSeg *jsegs = (CovSeg *)malloc((size_t)seg_cap * sizeof(CovSeg));
                    if (!jsegs) { fprintf(stderr, "FATAL: OOM in slab join\n"); exit(2); }
                    join_ok = 1;
                    build_corridor_biquart(sl_next, &bq_next);
                    I Lw_n = ihull(irat(sl_next->lam_num * nLw, 4 * nLw),
                                   irat(sl_next->lam_num * nLw + 1, 4 * nLw));
                    if (!certify_corridor_leaf(sL, Lw_n, &bq_next, 16.0, 5e-8, 0, 0, &dmy, &llL_n)) join_ok = 0;
                    if (!certify_corridor_leaf(sR, Lw_n, &bq_next, 16.0, 5e-8, 1, 0, &dmy, &llR_n)) join_ok = 0;
                    I Li_n = ihull(irat(sl_next->lam_num * nLi, 4 * nLi),
                                   irat(sl_next->lam_num * nLi + 1, 4 * nLi));
                    for (ii = 0; ii < ns && join_ok; ii++) {
                        I siv = ihull(irat(sL4 * ns + (sR4 - sL4) * ii, 10000 * ns),
                                      irat(sL4 * ns + (sR4 - sL4) * (ii + 1), 10000 * ns));
                        if (!certify_corridor_leaf(siv, Li_n, &bq_next, 13.0, 1e-5, 2, 0, &dmy, &llC_n)) join_ok = 0;
                    }
                    if (join_ok && llL.count > 0 && llL_n.count > 0) {
                        const LeafBracket *w1 = &llL.items[llL.count - 1], *w2 = &llL_n.items[0];
                        if (!(ilo(w1->lam) <= L1_d && L1_d <= ihi(w1->lam) &&
                              ilo(w2->lam) <= L1_d && L1_d <= ihi(w2->lam)) ||
                            !bracket_overlap_box(w1, w2, ilo(sL), ihi(sL), L1_d, L1_d, &join_min_ov))
                            join_ok = 0;
                    } else {
                        join_ok = 0;
                    }
                    if (join_ok && llR.count > 0 && llR_n.count > 0) {
                        const LeafBracket *w1 = &llR.items[llR.count - 1], *w2 = &llR_n.items[0];
                        if (!(ilo(w1->lam) <= L1_d && L1_d <= ihi(w1->lam) &&
                              ilo(w2->lam) <= L1_d && L1_d <= ihi(w2->lam)) ||
                            !bracket_overlap_box(w1, w2, ilo(sR), ihi(sR), L1_d, L1_d, &join_min_ov))
                            join_ok = 0;
                    } else {
                        join_ok = 0;
                    }
                    for (k = 0; k < llC.count && join_ok; k++) {
                        const LeafBracket *u = &llC.items[k];
                        if (!(ilo(u->lam) <= L1_d && L1_d <= ihi(u->lam))) continue;
                        for (m = 0; m < llC_n.count && join_ok; m++) {
                            const LeafBracket *v = &llC_n.items[m];
                            if (!(ilo(v->lam) <= L1_d && L1_d <= ihi(v->lam))) continue;
                            double sa = dmax(ilo(u->sig), ilo(v->sig));
                            double sb = dmin(ihi(u->sig), ihi(v->sig));
                            if (sa < sb) {
                                if (!bracket_overlap_box(u, v, sa, sb, L1_d, L1_d, &join_min_ov)) {
                                    join_ok = 0;
                                } else {
                                    if (join_pairs >= seg_cap) {
                                        seg_cap *= 2;
                                        jsegs = (CovSeg *)realloc(jsegs, (size_t)seg_cap * sizeof(CovSeg));
                                        if (!jsegs) { fprintf(stderr, "FATAL: OOM in slab join realloc\n"); exit(2); }
                                    }
                                    jsegs[join_pairs].lo = sa;
                                    jsegs[join_pairs].hi = sb;
                                    join_pairs++;
                                }
                            }
                        }
                    }
                    if (join_ok && !verify_zero_gap_cover(jsegs, join_pairs, ilo(sL), ihi(sR),
                                                          &join_cov_lo, &join_cov_hi))
                        join_ok = 0;
                    if (!join_ok) okF = 0;
                    free(jsegs);
                    leaf_list_free(&llL_n);
                    leaf_list_free(&llR_n);
                    leaf_list_free(&llC_n);
                }
                /* Anchor corridor walls at Lam = 0, 1, 2 to canonical dw=2e-10 gap-closure endpoints */
                for (k = 0; k < 3 && okF; k++) {
                    double L_anc = (double)k;
                    if (L0_d != L_anc && L1_d != L_anc) continue;
                    const LeafBracket *wL = (L0_d == L_anc) ? &llL.items[0] : &llL.items[llL.count - 1];
                    const LeafBracket *wR = (L0_d == L_anc) ? &llR.items[0] : &llR.items[llR.count - 1];
                    const BenchSpec *bk = &BENCH_SPECS[k];
                    double w_ep, ss_ep, sL_ep;
                    Box2DCert bc_ep;
                    I Lam_anc = ipt(L_anc);
                    if (!(ilo(wL->lam) <= L_anc && L_anc <= ihi(wL->lam) &&
                          ilo(wR->lam) <= L_anc && L_anc <= ihi(wR->lam))) { okF = 0; break; }
                    memset(&bc_ep, 0, sizeof(bc_ep));
                    heur_tangent_plane(imid(sL), L_anc, bk->wt_c, &w_ep, &ss_ep, &sL_ep);
                    if (!(certify_box2d_mvt(sL, Lam_anc, w_ep, ss_ep, sL_ep, 2e-10, 20.0, 0, 0, &bc_ep) && bc_ep.nondecay)) okF = 0;
                    else {
                        LeafBracket epL = leaf_bracket_make(sL, Lam_anc, w_ep, ss_ep, sL_ep, 2e-10, &bc_ep);
                        if (!bracket_contain_box(wL, &epL, ilo(sL), ihi(sL), L_anc, L_anc, NULL)) okF = 0;
                    }
                    memset(&bc_ep, 0, sizeof(bc_ep));
                    heur_tangent_plane(imid(sR), L_anc, bk->wt_c, &w_ep, &ss_ep, &sL_ep);
                    if (!(certify_box2d_mvt(sR, Lam_anc, w_ep, ss_ep, sL_ep, 2e-10, 20.0, 0, 0, &bc_ep) && bc_ep.nondecay)) okF = 0;
                    else {
                        LeafBracket epR = leaf_bracket_make(sR, Lam_anc, w_ep, ss_ep, sL_ep, 2e-10, &bc_ep);
                        if (!bracket_contain_box(wR, &epR, ilo(sR), ihi(sR), L_anc, L_anc, NULL)) okF = 0;
                    }
                }
            }
            leaf_list_free(&llL);
            leaf_list_free(&llR);
            leaf_list_free(&llC);

            int ok = okL && okR && okC && okF;
            slabs_done++;
            total_leaves += stL.leaves + stR.leaves + stC.leaves;
            if (ok) {
                if (stC.min_MLam < glob_min_MLam) glob_min_MLam = stC.min_MLam;
                if (stC.max_w0p  > glob_max_w0p)  glob_max_w0p  = stC.max_w0p;
            } else {
                all_ok = 0;
            }
            printf("  slab[%02d] Lam=[", i);
            print_near("%5.2f", L0_d); printf(","); print_near("%5.2f", L1_d);
            printf("] cor=["); print_near("%.4f", s0_d); printf(","); print_near("%.4f", s1_d);
            printf("]: %s | leaves=%d+%d+%d | inf(M_Lam)>=",
                   ok ? "PASS" : "FAIL", stL.leaves, stR.leaves, stC.leaves);
            print_lo("%.5f", stC.min_MLam);
            printf(" sup(w0_s)<=");
            if (stC.max_w0p <= -1e-3) print_hi("%.4f", stC.max_w0p);
            else print_hi("%.3e", stC.max_w0p);
            printf("\n");
            if (i + 1 < N_RECT_SLABS) {
                printf("    slab_join[%d->%d @ Lam=", i, i + 1);
                print_near("%.2f", L1_d);
                printf("]: %s | pairs=%d | min_ov>=", join_ok ? "PASS" : "FAIL", join_pairs);
                print_lo("%.3e", join_min_ov < 1e99 ? join_min_ov : 0.0);
                printf(" | cov=[");
                print_lo("%.4f", join_cov_lo);
                printf(",");
                print_hi("%.4f", join_cov_hi);
                printf("]\n");
            }
            fflush(stdout);
        }
        printf("  SHARD %d SUMMARY: slabs=%d total_leaves=%d | inf(dM_max/dLam)>=",
               shard_id, slabs_done, total_leaves);
        print_lo("%.5f", glob_min_MLam);
        printf(" | sup(w0_s)<=");
        if (glob_max_w0p <= -1e-3) print_hi("%.4f", glob_max_w0p);
        else print_hi("%.3e", glob_max_w0p);
        printf("\n\n");
    }

    /* [4] 8 Paired Control + Negative-Control Sabotage Tests at Production Parameters */
    if (!only_slabs && shard_id == 0 && bench_idx < 0) {
        printf("[4] PAIRED CONTROL + SABOTAGE TESTS (ALL 8 CONTROLS MUST PASS, ALL 8 SABOTAGES MUST REJECT)\n");
        ModeCert mc;
        Box2DCert bc;
        memset(&mc, 0, sizeof(mc));
        memset(&bc, 0, sizeof(bc));
        int sab_ok = 1, ctrl, sab;

        double w10_sup = heur_find_wt(0.250, 10.0, BENCH_SPECS[4].wt_sup);
        double w20_sub = heur_find_wt(0.178, 20.0, BENCH_SPECS[6].wt_sub);
        double w5_sub  = heur_find_wt(0.228,  5.0, BENCH_SPECS[3].wt_sub);
        double w10_c, ss10, sL10, w20_R, ss20, sL20;
        heur_tangent_plane(0.224521, 10.0, BENCH_SPECS[4].wt_c, &w10_c, &ss10, &sL10);
        heur_tangent_plane(0.183730, 20.0, BENCH_SPECS[6].wt_c, &w20_R, &ss20, &sL20);

        /* Test 1: super-critical Lam=10 (sigma=0.250, R=16.0, dw=5e-11) */
        ctrl = certify_star_modes_sh(irat(250, 1000), ipt(10.0), w10_sup - 5e-11, w10_sup + 5e-11, 16.0, 1, 0, 1.0, ipt(0.0), &mc);
        sab  = certify_star_modes_sh(irat(250, 1000), ipt(10.0), w10_sup - 5e-11, w10_sup + 5e-11, 16.0, 0, 0, 1.0, ipt(0.0), &mc);
        printf("  Test 1 (claim 0 modes on super-crit Lam=10, s=0.250):  CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL!", !sab ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (!ctrl || sab) sab_ok = 0;

        /* Test 2: sub-critical Lam=20 (sigma=0.178, R=20.0, dw=2e-11, MVT) */
        ctrl = certify_star_modes_mvt_sh(irat(178, 1000), ipt(20.0), w20_sub, 0.0, 2e-11, 20.0, 0, ipt(0.0), &mc);
        sab  = certify_star_modes_mvt_sh(irat(178, 1000), ipt(20.0), w20_sub, 0.0, 2e-11, 20.0, 1, ipt(0.0), &mc);
        printf("  Test 2 (claim 1 mode  on sub-crit   Lam=20, s=0.178):  CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL!", !sab ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (!ctrl || sab) sab_ok = 0;

        /* Test 3: drop Riccati K1,K2,K3 tail at super-critical Lam=10 (sigma=0.250, R=16.0, dw=5e-11) */
        ctrl = certify_star_modes_sh(irat(250, 1000), ipt(10.0), w10_sup - 5e-11, w10_sup + 5e-11, 16.0, 1, 0, 1.0, ipt(0.0), &mc);
        sab  = certify_star_modes_sh(irat(250, 1000), ipt(10.0), w10_sup - 5e-11, w10_sup + 5e-11, 16.0, 1, 1, 1.0, ipt(0.0), &mc);
        printf("  Test 3 (drop Riccati K1,K2,K3 tail  Lam=10, s=0.250):  CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL!", !sab ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (!ctrl || sab) sab_ok = 0;

        /* Test 4: shift wt bracket by +1e-3 at sub-critical Lam=5 (sigma=0.228, R=16.0, dw=5e-11) */
        ctrl = certify_star_modes_sh(irat(228, 1000), ipt(5.0), w5_sub - 5e-11, w5_sub + 5e-11, 16.0, 0, 0, 1.0, ipt(0.0), &mc);
        sab  = certify_star_modes_sh(irat(228, 1000), ipt(5.0), w5_sub + 1e-3 - 5e-11, w5_sub + 1e-3 + 5e-11, 16.0, 0, 0, 1.0, ipt(0.0), &mc);
        printf("  Test 4 (shift wt bracket by +1e-3   Lam=5,  s=0.228):  CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL!", !sab ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (!ctrl || sab) sab_ok = 0;

        /* Test 5: break V12 symmetry by 1.05 at super-critical Lam=10 (sigma=0.250, R=16.0, dw=5e-11) */
        ctrl = certify_star_modes_sh(irat(250, 1000), ipt(10.0), w10_sup - 5e-11, w10_sup + 5e-11, 16.0, 1, 0, 1.0, ipt(0.0), &mc);
        sab  = certify_star_modes_sh(irat(250, 1000), ipt(10.0), w10_sup - 5e-11, w10_sup + 5e-11, 16.0, 1, 0, 1.05, ipt(0.0), &mc);
        printf("  Test 5 (break V12 symmetry by 1.05  Lam=10, s=0.250):  CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL!", !sab ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (!ctrl || sab) sab_ok = 0;

        /* Test 6: claim M_sig > 0 at right turning endpoint Lam=20 (sigma=0.183730, R=21.0, dw=2e-11) */
        ctrl = certify_box2d_mvt(irat(183730, 1000000), ipt(20.0), w20_R, ss20, sL20, 2e-11, 21.0, 0, 0, &bc) && bc.nondecay && ineg_s(bc.Mp);
        sab  = certify_box2d_mvt(irat(183730, 1000000), ipt(20.0), w20_R, ss20, sL20, 2e-11, 21.0, 0, 0, &bc) && bc.nondecay && ipos(bc.Mp);
        printf("  Test 6 (claim M_sig > 0 at sigR     Lam=20, s=0.183730): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL!", !sab ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (!ctrl || sab) sab_ok = 0;

        /* Test 7: claim M_Lam < 0 at turning midpoint Lam=10 (sigma=0.224521, R=20.0, dw=5e-11) */
        ctrl = certify_box2d_mvt(irat(224521, 1000000), ipt(10.0), w10_c, ss10, sL10, 5e-11, 20.0, 0, 1, &bc) && bc.nondecay && ipos(bc.MLam);
        sab  = certify_box2d_mvt(irat(224521, 1000000), ipt(10.0), w10_c, ss10, sL10, 5e-11, 20.0, 0, 1, &bc) && bc.nondecay && ineg_s(bc.MLam);
        printf("  Test 7 (claim M_Lam < 0 on turning  Lam=10, s=0.224521): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL!", !sab ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (!ctrl || sab) sab_ok = 0;

        /* Test 8: claim N_{<+0.002}=0 at turning midpoint Lam=10 (sigma=0.224521, R=17.0, dw=2e-11) */
        ctrl = certify_star_modes_mvt_sh(irat(224521, 1000000), ipt(10.0), w10_c, ss10, 2e-11, 17.0, 1, irat(1, 500), &mc);
        sab  = certify_star_modes_mvt_sh(irat(224521, 1000000), ipt(10.0), w10_c, ss10, 2e-11, 17.0, 0, irat(1, 500), &mc);
        printf("  Test 8 (claim N_{<+0.002}=0 turning Lam=10, s=0.224521): CTRL=%s SAB=%s\n",
               ctrl ? "PASS" : "FAIL!", !sab ? "REJECTED (OK)" : "UNEXPECTED PASS!");
        if (!ctrl || sab) sab_ok = 0;

        if (!sab_ok) all_ok = 0;
    }

    printf("\n%s\n", all_ok ? "ALL CERTIFICATIONS PASSED" : "CERTIFICATION FAILED");
    return all_ok ? 0 : 1;
}
