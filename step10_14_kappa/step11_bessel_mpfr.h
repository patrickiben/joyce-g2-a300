#ifndef G2_STEP11_BESSEL_MPFR_H
#define G2_STEP11_BESSEL_MPFR_H

/*
 * Phase 4 (Steps 10-12) Clean-Room Outward-Rounded MPFR-192 Foundation:
 *   1. Outward-rounded special functions: sin, cos, sinh, erfc, normalized
 *      upper incomplete gamma Gamma(m+1/2, z)/Gamma(m+1/2), Bessel J_n(z),
 *      Nicholson's upper bound for z*(J_nu(z)^2 + Y_nu(z)^2) (nu in {1, 2}),
 *      modified Bessel I_nu(z) (positive series + geometric tail), and
 *      modified Bessel K_nu(z) (640-bit DLMF 10.31.2 series for z <= 100 +
 *      N=150 exact-remainder Hankel expansion for z > 100, with startup
 *      overlap self-check at z = 100).
 *   2. Zero-receipt loader for data/step10_exact_a300.json,
 *      data/step06_exact_a300.json, data/step02_jets_a300.dat (602 cells),
 *      and data/phi_a300_collar_coeffs.dat (zero-cancellation relative-to-EH
 *      caps on [1/20, 3/20], C_HOME, J_HOME, Q_PROJ, P2_HESS, Vof, row_flat).
 *
 * NEVER compile with -ffast-math.
 */

#include "../step02_jets/collar_phi_jets.h"

/* ---------------- 1. Outward-Rounded Special Functions ---------------- */

static inline void s11_iv_from_d_interval(iv_t *r, const iv_t *lo, const iv_t *hi) {
    iv_check(lo, "s11_iv_from_d_interval lo");
    iv_check(hi, "s11_iv_from_d_interval hi");
    mpfr_set(r->lo, lo->lo, MPFR_RNDD);
    mpfr_set(r->hi, hi->hi, MPFR_RNDU);
    iv_check(r, "s11_iv_from_d_interval out");
}

/* Strictly increasing sinh(x) on (-oo, oo) */
static inline void s11_sinh(iv_t *r, const iv_t *x) {
    iv_check(x, "s11_sinh");
    mpfr_sinh(r->lo, x->lo, MPFR_RNDD);
    mpfr_sinh(r->hi, x->hi, MPFR_RNDU);
    iv_check(r, "s11_sinh out");
}

/* Outward-rounded sin(x) and cos(x) on any interval via midpoint + |f'| <= 1 */
static inline void s11_sin(iv_t *r, const iv_t *x) {
    iv_check(x, "s11_sin");
    if (mpfr_equal_p(x->lo, x->hi)) {
        mpfr_sin(r->lo, x->lo, MPFR_RNDD);
        mpfr_sin(r->hi, x->hi, MPFR_RNDU);
        return;
    }
    mpfr_t mid, rad, t, slo, shi, m1, p1;
    mpfr_init2(mid, IV_PREC); mpfr_init2(rad, IV_PREC); mpfr_init2(t, IV_PREC);
    mpfr_init2(slo, IV_PREC); mpfr_init2(shi, IV_PREC);
    mpfr_init2(m1, IV_PREC);  mpfr_init2(p1, IV_PREC);
    mpfr_add(mid, x->lo, x->hi, MPFR_RNDN);
    mpfr_div_ui(mid, mid, 2, MPFR_RNDN);
    mpfr_sub(rad, x->hi, mid, MPFR_RNDU);
    mpfr_sub(t, mid, x->lo, MPFR_RNDU);
    if (mpfr_greater_p(t, rad)) mpfr_set(rad, t, MPFR_RNDU);
    mpfr_sin(slo, mid, MPFR_RNDD);
    mpfr_sin(shi, mid, MPFR_RNDU);
    mpfr_sub(r->lo, slo, rad, MPFR_RNDD);
    mpfr_add(r->hi, shi, rad, MPFR_RNDU);
    mpfr_set_si(m1, -1, MPFR_RNDD);
    mpfr_set_si(p1, 1, MPFR_RNDU);
    if (mpfr_less_p(r->lo, m1)) mpfr_set(r->lo, m1, MPFR_RNDD);
    if (mpfr_greater_p(r->hi, p1)) mpfr_set(r->hi, p1, MPFR_RNDU);
    mpfr_clear(mid); mpfr_clear(rad); mpfr_clear(t);
    mpfr_clear(slo); mpfr_clear(shi); mpfr_clear(m1); mpfr_clear(p1);
}

static inline void s11_cos(iv_t *r, const iv_t *x) {
    iv_check(x, "s11_cos");
    if (mpfr_equal_p(x->lo, x->hi)) {
        mpfr_cos(r->lo, x->lo, MPFR_RNDD);
        mpfr_cos(r->hi, x->hi, MPFR_RNDU);
        return;
    }
    mpfr_t mid, rad, t, clo, chi, m1, p1;
    mpfr_init2(mid, IV_PREC); mpfr_init2(rad, IV_PREC); mpfr_init2(t, IV_PREC);
    mpfr_init2(clo, IV_PREC); mpfr_init2(chi, IV_PREC);
    mpfr_init2(m1, IV_PREC);  mpfr_init2(p1, IV_PREC);
    mpfr_add(mid, x->lo, x->hi, MPFR_RNDN);
    mpfr_div_ui(mid, mid, 2, MPFR_RNDN);
    mpfr_sub(rad, x->hi, mid, MPFR_RNDU);
    mpfr_sub(t, mid, x->lo, MPFR_RNDU);
    if (mpfr_greater_p(t, rad)) mpfr_set(rad, t, MPFR_RNDU);
    mpfr_cos(clo, mid, MPFR_RNDD);
    mpfr_cos(chi, mid, MPFR_RNDU);
    mpfr_sub(r->lo, clo, rad, MPFR_RNDD);
    mpfr_add(r->hi, chi, rad, MPFR_RNDU);
    mpfr_set_si(m1, -1, MPFR_RNDD);
    mpfr_set_si(p1, 1, MPFR_RNDU);
    if (mpfr_less_p(r->lo, m1)) mpfr_set(r->lo, m1, MPFR_RNDD);
    if (mpfr_greater_p(r->hi, p1)) mpfr_set(r->hi, p1, MPFR_RNDU);
    mpfr_clear(mid); mpfr_clear(rad); mpfr_clear(t);
    mpfr_clear(clo); mpfr_clear(chi); mpfr_clear(m1); mpfr_clear(p1);
}

/* Strictly decreasing erfc(x) */
static inline void s11_erfc(iv_t *r, const iv_t *x) {
    iv_check(x, "s11_erfc");
    mpfr_t tlo, thi;
    mpfr_init2(tlo, IV_PREC); mpfr_init2(thi, IV_PREC);
    mpfr_erfc(tlo, x->hi, MPFR_RNDD);
    mpfr_erfc(thi, x->lo, MPFR_RNDU);
    mpfr_set(r->lo, tlo, MPFR_RNDD);
    mpfr_set(r->hi, thi, MPFR_RNDU);
    mpfr_clear(tlo); mpfr_clear(thi);
    iv_check(r, "s11_erfc out");
}

/* Normalized upper incomplete gamma: Gamma(m + 1/2, z) / Gamma(m + 1/2) for m >= 0, z > 0.
 * Strictly decreasing in z and computed by positive-term recurrence. */
static inline void s11_gam_norm_point(iv_t *r, int m, const mpfr_t z_pt) {
    iv_require(m >= 0 && mpfr_sgn(z_pt) > 0, "s11_gam_norm_point domain");
    iv_t z, pi_iv, sqpi, sqz, er, nz, ez, g, p, G, cf, t1;
    iv_init(&z); iv_init(&pi_iv); iv_init(&sqpi); iv_init(&sqz); iv_init(&er);
    iv_init(&nz); iv_init(&ez); iv_init(&g); iv_init(&p); iv_init(&G);
    iv_init(&cf); iv_init(&t1);
    mpfr_set(z.lo, z_pt, MPFR_RNDD);
    mpfr_set(z.hi, z_pt, MPFR_RNDU);
    iv_pi(&pi_iv);
    iv_sqrt(&sqpi, &pi_iv);
    iv_sqrt(&sqz, &z);
    s11_erfc(&er, &sqz);
    iv_mul(&g, &sqpi, &er);
    iv_neg(&nz, &z);
    iv_exp(&ez, &nz);
    iv_set(&p, &sqz);
    iv_set(&G, &sqpi);
    for (int j = 0; j < m; j++) {
        iv_set_frac_si(&cf, 2 * j + 1, 2);
        iv_mul(&g, &cf, &g);
        iv_mul(&t1, &p, &ez);
        iv_add(&g, &g, &t1);
        iv_mul(&p, &p, &z);
        iv_mul(&G, &G, &cf);
    }
    iv_div(r, &g, &G);
    iv_clear(&z); iv_clear(&pi_iv); iv_clear(&sqpi); iv_clear(&sqz); iv_clear(&er);
    iv_clear(&nz); iv_clear(&ez); iv_clear(&g); iv_clear(&p); iv_clear(&G);
    iv_clear(&cf); iv_clear(&t1);
}

static inline void s11_gam_norm(iv_t *r, int m, const iv_t *z) {
    iv_check(z, "s11_gam_norm");
    iv_require(m >= 0 && mpfr_sgn(z->lo) > 0, "s11_gam_norm domain");
    if (mpfr_equal_p(z->lo, z->hi)) {
        s11_gam_norm_point(r, m, z->lo);
        return;
    }
    iv_t r_at_hi, r_at_lo;
    iv_init(&r_at_hi); iv_init(&r_at_lo);
    s11_gam_norm_point(&r_at_hi, m, z->hi);
    s11_gam_norm_point(&r_at_lo, m, z->lo);
    mpfr_set(r->lo, r_at_hi.lo, MPFR_RNDD);
    mpfr_set(r->hi, r_at_lo.hi, MPFR_RNDU);
    iv_clear(&r_at_hi); iv_clear(&r_at_lo);
    iv_check(r, "s11_gam_norm out");
}

/* Bessel J_n(x) for integer n >= 0 using mpfr_jn + |J_n'(z)| <= 1 */
static inline void s11_bessel_j(iv_t *r, int n, const iv_t *x) {
    iv_check(x, "s11_bessel_j");
    iv_require(n >= 0, "s11_bessel_j n >= 0");
    if (mpfr_equal_p(x->lo, x->hi)) {
        mpfr_jn(r->lo, n, x->lo, MPFR_RNDD);
        mpfr_jn(r->hi, n, x->hi, MPFR_RNDU);
        iv_check(r, "s11_bessel_j pt");
        return;
    }
    mpfr_t mid, rad, t, jlo, jhi, m1, p1;
    mpfr_init2(mid, IV_PREC); mpfr_init2(rad, IV_PREC); mpfr_init2(t, IV_PREC);
    mpfr_init2(jlo, IV_PREC); mpfr_init2(jhi, IV_PREC);
    mpfr_init2(m1, IV_PREC);  mpfr_init2(p1, IV_PREC);
    mpfr_add(mid, x->lo, x->hi, MPFR_RNDN);
    mpfr_div_ui(mid, mid, 2, MPFR_RNDN);
    mpfr_sub(rad, x->hi, mid, MPFR_RNDU);
    mpfr_sub(t, mid, x->lo, MPFR_RNDU);
    if (mpfr_greater_p(t, rad)) mpfr_set(rad, t, MPFR_RNDU);
    mpfr_jn(jlo, n, mid, MPFR_RNDD);
    mpfr_jn(jhi, n, mid, MPFR_RNDU);
    mpfr_sub(r->lo, jlo, rad, MPFR_RNDD);
    mpfr_add(r->hi, jhi, rad, MPFR_RNDU);
    mpfr_set_si(m1, -1, MPFR_RNDD);
    mpfr_set_si(p1, 1, MPFR_RNDU);
    if (mpfr_less_p(r->lo, m1)) mpfr_set(r->lo, m1, MPFR_RNDD);
    if (mpfr_greater_p(r->hi, p1)) mpfr_set(r->hi, p1, MPFR_RNDU);
    mpfr_clear(mid); mpfr_clear(rad); mpfr_clear(t);
    mpfr_clear(jlo); mpfr_clear(jhi); mpfr_clear(m1); mpfr_clear(p1);
}

/* Proved Nicholson upper bound for C_j(z) = z * (J_nu(z)^2 + Y_nu(z)^2) for nu in {1, 2}, z > 0:
 *   nu = 1: cosh(2t)/cosh(t) = (1 + 2u^2)/sqrt(1+u^2) <= 1 + 2u (u = sinh t >= 0),
 *           giving C_j(z) <= 2/pi + 4/(pi^2 * z).
 *   nu = 2: cosh(4t)/cosh(t) = (1 + 8u^2 + 8u^4)/sqrt(1+u^2) <= 1 + 8u^2 + 8u^3,
 *           giving C_j(z) <= 2/pi + 4/(pi * z^2) + 16/(pi^2 * z^3). */
static inline void s11_nicholson_cj_upper(iv_t *r, int nu, const iv_t *z) {
    iv_require((nu == 1 || nu == 2) && mpfr_sgn(z->lo) > 0, "s11_nicholson_cj_upper domain");
    iv_t pi_iv, pi2, two, four, c16, t1, t2, t3;
    iv_init(&pi_iv); iv_init(&pi2); iv_init(&two); iv_init(&four); iv_init(&c16);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_pi(&pi_iv); iv_sqr(&pi2, &pi_iv);
    iv_set_si(&two, 2); iv_set_si(&four, 4); iv_set_si(&c16, 16);
    iv_div(&t1, &two, &pi_iv);
    if (nu == 1) {
        iv_mul(&t2, &pi2, z);
        iv_div(&t2, &four, &t2);
        iv_add(r, &t1, &t2);
    } else {
        iv_sqr(&t2, z);
        iv_mul(&t3, &pi_iv, &t2);
        iv_div(&t3, &four, &t3);
        iv_add(r, &t1, &t3);
        iv_mul(&t2, &t2, z);
        iv_mul(&t2, &pi2, &t2);
        iv_div(&t2, &c16, &t2);
        iv_add(r, r, &t2);
    }
    iv_up_point(r, r);
    iv_clear(&pi_iv); iv_clear(&pi2); iv_clear(&two); iv_clear(&four); iv_clear(&c16);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

/* Modified Bessel I_nu(z) for nu in {0, 1, 2, 3}, z > 0.
 * Strictly increasing positive-term series evaluated in 256-bit MPFR with geometric tail <= 2*t_K. */
static inline void s11_bessel_i_point(mpfr_t out_lo, mpfr_t out_hi, int nu, const mpfr_t x) {
    iv_require(nu >= 0 && nu <= 3 && mpfr_sgn(x) > 0, "s11_bessel_i_point domain");
    const mpfr_prec_t P = 256;
    mpfr_t xh_lo, xh_hi, q_lo, q_hi, s_lo, s_hi, t_lo, t_hi, pref_lo, pref_hi, eps;
    mpfr_init2(xh_lo, P); mpfr_init2(xh_hi, P);
    mpfr_init2(q_lo, P);  mpfr_init2(q_hi, P);
    mpfr_init2(s_lo, P);  mpfr_init2(s_hi, P);
    mpfr_init2(t_lo, P);  mpfr_init2(t_hi, P);
    mpfr_init2(pref_lo, P); mpfr_init2(pref_hi, P);
    mpfr_init2(eps, P);

    mpfr_div_ui(xh_lo, x, 2, MPFR_RNDD);
    mpfr_div_ui(xh_hi, x, 2, MPFR_RNDU);
    mpfr_mul(q_lo, xh_lo, xh_lo, MPFR_RNDD);
    mpfr_mul(q_hi, xh_hi, xh_hi, MPFR_RNDU);
    mpfr_pow_ui(pref_lo, xh_lo, (unsigned long)nu, MPFR_RNDD);
    mpfr_pow_ui(pref_hi, xh_hi, (unsigned long)nu, MPFR_RNDU);

    unsigned long nufac = 1;
    for (int j = 2; j <= nu; j++) nufac *= (unsigned long)j;
    mpfr_set_ui(t_lo, 1, MPFR_RNDD); mpfr_div_ui(t_lo, t_lo, nufac, MPFR_RNDD);
    mpfr_set_ui(t_hi, 1, MPFR_RNDU); mpfr_div_ui(t_hi, t_hi, nufac, MPFR_RNDU);
    mpfr_set(s_lo, t_lo, MPFR_RNDD);
    mpfr_set(s_hi, t_hi, MPFR_RNDU);

    for (unsigned long k = 1; k <= 2000; k++) {
        unsigned long den = k * (k + (unsigned long)nu);
        mpfr_mul(t_lo, t_lo, q_lo, MPFR_RNDD); mpfr_div_ui(t_lo, t_lo, den, MPFR_RNDD);
        mpfr_mul(t_hi, t_hi, q_hi, MPFR_RNDU); mpfr_div_ui(t_hi, t_hi, den, MPFR_RNDU);
        unsigned long next_den = (k + 1) * (k + 1 + (unsigned long)nu);
        mpfr_mul_2si(eps, s_lo, -225, MPFR_RNDU);
        if (mpfr_cmp_ui(q_hi, next_den / 2) <= 0 && mpfr_lessequal_p(t_hi, eps)) {
            /* Tail sum_{m >= k} t_m <= 2 * t_k */
            mpfr_add(s_hi, s_hi, t_hi, MPFR_RNDU);
            mpfr_add(s_hi, s_hi, t_hi, MPFR_RNDU);
            break;
        }
        mpfr_add(s_lo, s_lo, t_lo, MPFR_RNDD);
        mpfr_add(s_hi, s_hi, t_hi, MPFR_RNDU);
        iv_require(k < 2000, "s11_bessel_i_point convergence");
    }
    mpfr_mul(out_lo, pref_lo, s_lo, MPFR_RNDD);
    mpfr_mul(out_hi, pref_hi, s_hi, MPFR_RNDU);

    mpfr_clear(xh_lo); mpfr_clear(xh_hi); mpfr_clear(q_lo); mpfr_clear(q_hi);
    mpfr_clear(s_lo); mpfr_clear(s_hi); mpfr_clear(t_lo); mpfr_clear(t_hi);
    mpfr_clear(pref_lo); mpfr_clear(pref_hi); mpfr_clear(eps);
}

static inline void s11_bessel_i(iv_t *r, int nu, const iv_t *z) {
    iv_check(z, "s11_bessel_i");
    iv_require(nu >= 0 && nu <= 3 && mpfr_sgn(z->lo) > 0, "s11_bessel_i domain");
    mpfr_t tlo, thi, dum_hi, dum_lo;
    mpfr_init2(tlo, IV_PREC); mpfr_init2(thi, IV_PREC);
    mpfr_init2(dum_hi, IV_PREC); mpfr_init2(dum_lo, IV_PREC);
    s11_bessel_i_point(tlo, dum_hi, nu, z->lo);
    if (mpfr_equal_p(z->lo, z->hi)) {
        mpfr_set(thi, dum_hi, MPFR_RNDU);
    } else {
        s11_bessel_i_point(dum_lo, thi, nu, z->hi);
    }
    mpfr_set(r->lo, tlo, MPFR_RNDD);
    mpfr_set(r->hi, thi, MPFR_RNDU);
    mpfr_clear(tlo); mpfr_clear(thi); mpfr_clear(dum_hi); mpfr_clear(dum_lo);
    iv_check(r, "s11_bessel_i out");
}

/* Regime A for K_nu(x) (0 < x <= 105): 640-bit outward-rounded DLMF 10.31.1-2 series + upward recurrence */
static inline void s11_bessel_k_series640(mpfr_t out_lo, mpfr_t out_hi, int nu, const mpfr_t x) {
    const mpfr_prec_t P = 640;
    mpfr_t xh_lo, xh_hi, q_lo, q_hi, i0_lo, i0_hi, i1_lo, i1_hi;
    mpfr_t s0_lo, s0_hi, s1_lo, s1_hi, t0_lo, t0_hi, t1_lo, t1_hi, h_lo, h_hi, hp_lo, hp_hi;
    mpfr_t lg_lo, lg_hi, eg_lo, eg_hi, c_lo, c_hi, u_lo, u_hi, v_lo, v_hi;
    mpfr_t k0_lo, k0_hi, k1_lo, k1_hi, k2_lo, k2_hi, k3_lo, k3_hi, eps;

    mpfr_init2(xh_lo, P); mpfr_init2(xh_hi, P); mpfr_init2(q_lo, P); mpfr_init2(q_hi, P);
    mpfr_init2(i0_lo, P); mpfr_init2(i0_hi, P); mpfr_init2(i1_lo, P); mpfr_init2(i1_hi, P);
    mpfr_init2(s0_lo, P); mpfr_init2(s0_hi, P); mpfr_init2(s1_lo, P); mpfr_init2(s1_hi, P);
    mpfr_init2(t0_lo, P); mpfr_init2(t0_hi, P); mpfr_init2(t1_lo, P); mpfr_init2(t1_hi, P);
    mpfr_init2(h_lo, P);  mpfr_init2(h_hi, P);  mpfr_init2(hp_lo, P); mpfr_init2(hp_hi, P);
    mpfr_init2(lg_lo, P); mpfr_init2(lg_hi, P); mpfr_init2(eg_lo, P); mpfr_init2(eg_hi, P);
    mpfr_init2(c_lo, P);  mpfr_init2(c_hi, P);  mpfr_init2(u_lo, P);  mpfr_init2(u_hi, P);
    mpfr_init2(v_lo, P);  mpfr_init2(v_hi, P);
    mpfr_init2(k0_lo, P); mpfr_init2(k0_hi, P); mpfr_init2(k1_lo, P); mpfr_init2(k1_hi, P);
    mpfr_init2(k2_lo, P); mpfr_init2(k2_hi, P); mpfr_init2(k3_lo, P); mpfr_init2(k3_hi, P);
    mpfr_init2(eps, P);

    mpfr_div_ui(xh_lo, x, 2, MPFR_RNDD);
    mpfr_div_ui(xh_hi, x, 2, MPFR_RNDU);
    mpfr_mul(q_lo, xh_lo, xh_lo, MPFR_RNDD);
    mpfr_mul(q_hi, xh_hi, xh_hi, MPFR_RNDU);

    mpfr_set_ui(t0_lo, 1, MPFR_RNDD); mpfr_set_ui(t0_hi, 1, MPFR_RNDU);
    mpfr_set(t1_lo, xh_lo, MPFR_RNDD); mpfr_set(t1_hi, xh_hi, MPFR_RNDU);
    mpfr_set_ui(i0_lo, 1, MPFR_RNDD); mpfr_set_ui(i0_hi, 1, MPFR_RNDU);
    mpfr_set(i1_lo, t1_lo, MPFR_RNDD); mpfr_set(i1_hi, t1_hi, MPFR_RNDU);
    mpfr_set_ui(s0_lo, 0, MPFR_RNDD); mpfr_set_ui(s0_hi, 0, MPFR_RNDU);
    mpfr_div_ui(s1_lo, t1_lo, 2, MPFR_RNDD);
    mpfr_div_ui(s1_hi, t1_hi, 2, MPFR_RNDU);
    mpfr_set_ui(h_lo, 0, MPFR_RNDD); mpfr_set_ui(h_hi, 0, MPFR_RNDU);
    mpfr_set_ui(hp_lo, 1, MPFR_RNDD); mpfr_set_ui(hp_hi, 1, MPFR_RNDU);

    for (unsigned long k = 1; k <= 4000; k++) {
        /* Advance h_k = H_k and hp_k = H_{k+1} */
        mpfr_set(h_lo, hp_lo, MPFR_RNDD); mpfr_set(h_hi, hp_hi, MPFR_RNDU);
        mpfr_set_ui(u_lo, 1, MPFR_RNDD); mpfr_div_ui(u_lo, u_lo, k + 1, MPFR_RNDD);
        mpfr_set_ui(u_hi, 1, MPFR_RNDU); mpfr_div_ui(u_hi, u_hi, k + 1, MPFR_RNDU);
        mpfr_add(hp_lo, h_lo, u_lo, MPFR_RNDD);
        mpfr_add(hp_hi, h_hi, u_hi, MPFR_RNDU);

        mpfr_mul(t0_lo, t0_lo, q_lo, MPFR_RNDD); mpfr_div_ui(t0_lo, t0_lo, k * k, MPFR_RNDD);
        mpfr_mul(t0_hi, t0_hi, q_hi, MPFR_RNDU); mpfr_div_ui(t0_hi, t0_hi, k * k, MPFR_RNDU);
        mpfr_mul(t1_lo, t1_lo, q_lo, MPFR_RNDD); mpfr_div_ui(t1_lo, t1_lo, k * (k + 1), MPFR_RNDD);
        mpfr_mul(t1_hi, t1_hi, q_hi, MPFR_RNDU); mpfr_div_ui(t1_hi, t1_hi, k * (k + 1), MPFR_RNDU);

        mpfr_set_ui(eps, 1, MPFR_RNDU);
        mpfr_mul_2si(eps, eps, -560, MPFR_RNDU);
        if (mpfr_cmp_ui(q_hi, ((k + 1) * (k + 1)) / 2) <= 0 && mpfr_lessequal_p(t0_hi, eps) && mpfr_lessequal_p(t1_hi, eps)) {
            /* Add geometric upper tails: I <= 2*t_k, S <= 2*(k+2)*t_k (since H_{m+1} <= m+1) */
            mpfr_mul_ui(u_hi, t0_hi, 2, MPFR_RNDU);
            mpfr_add(i0_hi, i0_hi, u_hi, MPFR_RNDU);
            mpfr_mul_ui(u_hi, t1_hi, 2, MPFR_RNDU);
            mpfr_add(i1_hi, i1_hi, u_hi, MPFR_RNDU);
            mpfr_mul_ui(u_hi, t0_hi, 2 * (k + 2), MPFR_RNDU);
            mpfr_add(s0_hi, s0_hi, u_hi, MPFR_RNDU);
            mpfr_mul_ui(u_hi, t1_hi, 2 * (k + 2), MPFR_RNDU);
            mpfr_add(s1_hi, s1_hi, u_hi, MPFR_RNDU);
            break;
        }
        mpfr_add(i0_lo, i0_lo, t0_lo, MPFR_RNDD);
        mpfr_add(i0_hi, i0_hi, t0_hi, MPFR_RNDU);
        mpfr_add(i1_lo, i1_lo, t1_lo, MPFR_RNDD);
        mpfr_add(i1_hi, i1_hi, t1_hi, MPFR_RNDU);

        mpfr_mul(u_lo, h_lo, t0_lo, MPFR_RNDD);
        mpfr_mul(u_hi, h_hi, t0_hi, MPFR_RNDU);
        mpfr_add(s0_lo, s0_lo, u_lo, MPFR_RNDD);
        mpfr_add(s0_hi, s0_hi, u_hi, MPFR_RNDU);

        mpfr_add(u_lo, h_lo, hp_lo, MPFR_RNDD); mpfr_div_ui(u_lo, u_lo, 2, MPFR_RNDD);
        mpfr_add(u_hi, h_hi, hp_hi, MPFR_RNDU); mpfr_div_ui(u_hi, u_hi, 2, MPFR_RNDU);
        mpfr_mul(u_lo, u_lo, t1_lo, MPFR_RNDD);
        mpfr_mul(u_hi, u_hi, t1_hi, MPFR_RNDU);
        mpfr_add(s1_lo, s1_lo, u_lo, MPFR_RNDD);
        mpfr_add(s1_hi, s1_hi, u_hi, MPFR_RNDU);
        iv_require(k < 4000, "s11_bessel_k_series640 convergence");
    }

    /* c = ln(x/2) + gamma (note c can be negative, zero, or positive; i0 > 0, i1 > 0) */
    mpfr_log(lg_lo, xh_lo, MPFR_RNDD);
    mpfr_log(lg_hi, xh_hi, MPFR_RNDU);
    mpfr_const_euler(eg_lo, MPFR_RNDD);
    mpfr_const_euler(eg_hi, MPFR_RNDU);
    mpfr_add(c_lo, lg_lo, eg_lo, MPFR_RNDD);
    mpfr_add(c_hi, lg_hi, eg_hi, MPFR_RNDU);

    /* Product [u_lo, u_hi] = [c_lo, c_hi] * [i0_lo, i0_hi] (i0 > 0) */
    if (mpfr_sgn(c_lo) >= 0) {
        mpfr_mul(u_lo, c_lo, i0_lo, MPFR_RNDD);
        mpfr_mul(u_hi, c_hi, i0_hi, MPFR_RNDU);
    } else if (mpfr_sgn(c_hi) <= 0) {
        mpfr_mul(u_lo, c_lo, i0_hi, MPFR_RNDD);
        mpfr_mul(u_hi, c_hi, i0_lo, MPFR_RNDU);
    } else {
        mpfr_mul(u_lo, c_lo, i0_hi, MPFR_RNDD);
        mpfr_mul(u_hi, c_hi, i0_hi, MPFR_RNDU);
    }
    /* K0 = S0 - c * I0 */
    mpfr_sub(k0_lo, s0_lo, u_hi, MPFR_RNDD);
    mpfr_sub(k0_hi, s0_hi, u_lo, MPFR_RNDU);
    iv_require(mpfr_sgn(k0_lo) > 0 && mpfr_lessequal_p(k0_lo, k0_hi), "K0_640 > 0");

    /* Product [v_lo, v_hi] = [c_lo, c_hi] * [i1_lo, i1_hi] (i1 > 0) */
    if (mpfr_sgn(c_lo) >= 0) {
        mpfr_mul(v_lo, c_lo, i1_lo, MPFR_RNDD);
        mpfr_mul(v_hi, c_hi, i1_hi, MPFR_RNDU);
    } else if (mpfr_sgn(c_hi) <= 0) {
        mpfr_mul(v_lo, c_lo, i1_hi, MPFR_RNDD);
        mpfr_mul(v_hi, c_hi, i1_lo, MPFR_RNDU);
    } else {
        mpfr_mul(v_lo, c_lo, i1_hi, MPFR_RNDD);
        mpfr_mul(v_hi, c_hi, i1_hi, MPFR_RNDU);
    }
    /* K1 = 1/x + c * I1 - S1 */
    mpfr_ui_div(u_lo, 1, x, MPFR_RNDD);
    mpfr_ui_div(u_hi, 1, x, MPFR_RNDU);
    mpfr_add(u_lo, u_lo, v_lo, MPFR_RNDD);
    mpfr_add(u_hi, u_hi, v_hi, MPFR_RNDU);
    mpfr_sub(k1_lo, u_lo, s1_hi, MPFR_RNDD);
    mpfr_sub(k1_hi, u_hi, s1_lo, MPFR_RNDU);
    iv_require(mpfr_sgn(k1_lo) > 0 && mpfr_lessequal_p(k1_lo, k1_hi), "K1_640 > 0");

    if (nu == 0) {
        mpfr_set(out_lo, k0_lo, MPFR_RNDD); mpfr_set(out_hi, k0_hi, MPFR_RNDU);
    } else if (nu == 1) {
        mpfr_set(out_lo, k1_lo, MPFR_RNDD); mpfr_set(out_hi, k1_hi, MPFR_RNDU);
    } else {
        /* K2 = K0 + (2/x)*K1 */
        mpfr_mul_ui(u_lo, k1_lo, 2, MPFR_RNDD); mpfr_div(u_lo, u_lo, x, MPFR_RNDD);
        mpfr_mul_ui(u_hi, k1_hi, 2, MPFR_RNDU); mpfr_div(u_hi, u_hi, x, MPFR_RNDU);
        mpfr_add(k2_lo, k0_lo, u_lo, MPFR_RNDD);
        mpfr_add(k2_hi, k0_hi, u_hi, MPFR_RNDU);
        if (nu == 2) {
            mpfr_set(out_lo, k2_lo, MPFR_RNDD); mpfr_set(out_hi, k2_hi, MPFR_RNDU);
        } else {
            /* K3 = K1 + (4/x)*K2 */
            mpfr_mul_ui(u_lo, k2_lo, 4, MPFR_RNDD); mpfr_div(u_lo, u_lo, x, MPFR_RNDD);
            mpfr_mul_ui(u_hi, k2_hi, 4, MPFR_RNDU); mpfr_div(u_hi, u_hi, x, MPFR_RNDU);
            mpfr_add(k3_lo, k1_lo, u_lo, MPFR_RNDD);
            mpfr_add(k3_hi, k1_hi, u_hi, MPFR_RNDU);
            mpfr_set(out_lo, k3_lo, MPFR_RNDD); mpfr_set(out_hi, k3_hi, MPFR_RNDU);
        }
    }

    mpfr_clear(xh_lo); mpfr_clear(xh_hi); mpfr_clear(q_lo); mpfr_clear(q_hi);
    mpfr_clear(i0_lo); mpfr_clear(i0_hi); mpfr_clear(i1_lo); mpfr_clear(i1_hi);
    mpfr_clear(s0_lo); mpfr_clear(s0_hi); mpfr_clear(s1_lo); mpfr_clear(s1_hi);
    mpfr_clear(t0_lo); mpfr_clear(t0_hi); mpfr_clear(t1_lo); mpfr_clear(t1_hi);
    mpfr_clear(h_lo);  mpfr_clear(h_hi);  mpfr_clear(hp_lo); mpfr_clear(hp_hi);
    mpfr_clear(lg_lo); mpfr_clear(lg_hi); mpfr_clear(eg_lo); mpfr_clear(eg_hi);
    mpfr_clear(c_lo);  mpfr_clear(c_hi);  mpfr_clear(u_lo);  mpfr_clear(u_hi);
    mpfr_clear(v_lo);  mpfr_clear(v_hi);
    mpfr_clear(k0_lo); mpfr_clear(k0_hi); mpfr_clear(k1_lo); mpfr_clear(k1_hi);
    mpfr_clear(k2_lo); mpfr_clear(k2_hi); mpfr_clear(k3_lo); mpfr_clear(k3_hi);
    mpfr_clear(eps);
}

/* Regime B for K_nu(x) (x >= 95): N=150 exact-remainder Hankel expansion in 256-bit MPFR.
 * Since N = 150 > nu - 1/2, R_N lies strictly between 0 and a_N(nu) * x^(-N). */
static inline void s11_bessel_k_hankel256(mpfr_t out_lo, mpfr_t out_hi, int nu, const mpfr_t x) {
    const mpfr_prec_t P = 256;
    const int N = 150;
    mpfr_t s_lo, s_hi, t_lo, t_hi, nx, pref_lo, pref_hi, pi_lo, pi_hi, u_lo, u_hi;
    mpfr_init2(s_lo, P); mpfr_init2(s_hi, P);
    mpfr_init2(t_lo, P); mpfr_init2(t_hi, P);
    mpfr_init2(nx, P);
    mpfr_init2(pref_lo, P); mpfr_init2(pref_hi, P);
    mpfr_init2(pi_lo, P); mpfr_init2(pi_hi, P);
    mpfr_init2(u_lo, P); mpfr_init2(u_hi, P);

    mpfr_set_si(s_lo, 1, MPFR_RNDD); mpfr_set_si(s_hi, 1, MPFR_RNDU);
    mpfr_set_si(t_lo, 1, MPFR_RNDD); mpfr_set_si(t_hi, 1, MPFR_RNDU);
    long four_nu2 = 4L * (long)nu * (long)nu;

    for (int k = 1; k <= N; k++) {
        long num = four_nu2 - (2L * k - 1L) * (2L * k - 1L);
        long den = 8L * k;
        /* Multiply interval [t_lo, t_hi] by num / (den * x) */
        if (num >= 0) {
            mpfr_mul_si(u_lo, t_lo, num, MPFR_RNDD);
            mpfr_mul_si(u_hi, t_hi, num, MPFR_RNDU);
        } else {
            mpfr_mul_si(u_lo, t_hi, num, MPFR_RNDD);
            mpfr_mul_si(u_hi, t_lo, num, MPFR_RNDU);
        }
        if (mpfr_sgn(u_lo) >= 0) {
            mpfr_div_ui(u_lo, u_lo, (unsigned long)den, MPFR_RNDD); mpfr_div(t_lo, u_lo, x, MPFR_RNDD);
            mpfr_div_ui(u_hi, u_hi, (unsigned long)den, MPFR_RNDU); mpfr_div(t_hi, u_hi, x, MPFR_RNDU);
        } else if (mpfr_sgn(u_hi) <= 0) {
            mpfr_div_ui(u_lo, u_lo, (unsigned long)den, MPFR_RNDD); mpfr_div(t_lo, u_lo, x, MPFR_RNDD);
            mpfr_div_ui(u_hi, u_hi, (unsigned long)den, MPFR_RNDU); mpfr_div(t_hi, u_hi, x, MPFR_RNDU);
        } else {
            mpfr_div_ui(u_lo, u_lo, (unsigned long)den, MPFR_RNDD); mpfr_div(t_lo, u_lo, x, MPFR_RNDD);
            mpfr_div_ui(u_hi, u_hi, (unsigned long)den, MPFR_RNDU); mpfr_div(t_hi, u_hi, x, MPFR_RNDU);
        }
        if (k < N) {
            mpfr_add(s_lo, s_lo, t_lo, MPFR_RNDD);
            mpfr_add(s_hi, s_hi, t_hi, MPFR_RNDU);
        } else {
            /* Remainder R_N lies between 0 and t_N */
            if (mpfr_sgn(t_lo) < 0) mpfr_add(s_lo, s_lo, t_lo, MPFR_RNDD);
            if (mpfr_sgn(t_hi) > 0) mpfr_add(s_hi, s_hi, t_hi, MPFR_RNDU);
        }
    }
    iv_require(mpfr_sgn(s_lo) > 0, "Hankel sum > 0");

    mpfr_const_pi(pi_lo, MPFR_RNDD);
    mpfr_const_pi(pi_hi, MPFR_RNDU);
    mpfr_mul_ui(u_hi, x, 2, MPFR_RNDU);
    mpfr_mul_ui(u_lo, x, 2, MPFR_RNDD);
    mpfr_div(pref_lo, pi_lo, u_hi, MPFR_RNDD); mpfr_sqrt(pref_lo, pref_lo, MPFR_RNDD);
    mpfr_div(pref_hi, pi_hi, u_lo, MPFR_RNDU); mpfr_sqrt(pref_hi, pref_hi, MPFR_RNDU);
    mpfr_neg(nx, x, MPFR_RNDN);
    mpfr_exp(u_lo, nx, MPFR_RNDD);
    mpfr_exp(u_hi, nx, MPFR_RNDU);
    mpfr_mul(pref_lo, pref_lo, u_lo, MPFR_RNDD);
    mpfr_mul(pref_hi, pref_hi, u_hi, MPFR_RNDU);

    mpfr_mul(out_lo, pref_lo, s_lo, MPFR_RNDD);
    mpfr_mul(out_hi, pref_hi, s_hi, MPFR_RNDU);

    mpfr_clear(s_lo); mpfr_clear(s_hi); mpfr_clear(t_lo); mpfr_clear(t_hi);
    mpfr_clear(nx); mpfr_clear(pref_lo); mpfr_clear(pref_hi);
    mpfr_clear(pi_lo); mpfr_clear(pi_hi); mpfr_clear(u_lo); mpfr_clear(u_hi);
}

static inline void s11_bessel_k_point(mpfr_t out_lo, mpfr_t out_hi, int nu, const mpfr_t x) {
    iv_require(nu >= 0 && nu <= 3 && mpfr_sgn(x) > 0, "s11_bessel_k_point domain");
    if (mpfr_cmp_ui(x, 100) <= 0) {
        s11_bessel_k_series640(out_lo, out_hi, nu, x);
    } else {
        s11_bessel_k_hankel256(out_lo, out_hi, nu, x);
    }
}

/* Strictly decreasing K_nu(z) on (0, oo) */
static inline void s11_bessel_k(iv_t *r, int nu, const iv_t *z) {
    iv_check(z, "s11_bessel_k");
    iv_require(nu >= 0 && nu <= 3 && mpfr_sgn(z->lo) > 0, "s11_bessel_k domain");
    mpfr_t tlo, thi, dum_hi, dum_lo;
    mpfr_init2(tlo, IV_PREC); mpfr_init2(thi, IV_PREC);
    mpfr_init2(dum_hi, IV_PREC); mpfr_init2(dum_lo, IV_PREC);
    if (mpfr_equal_p(z->lo, z->hi)) {
        s11_bessel_k_point(tlo, thi, nu, z->lo);
    } else {
        s11_bessel_k_point(tlo, dum_hi, nu, z->hi);
        s11_bessel_k_point(dum_lo, thi, nu, z->lo);
    }
    mpfr_set(r->lo, tlo, MPFR_RNDD);
    mpfr_set(r->hi, thi, MPFR_RNDU);
    mpfr_clear(tlo); mpfr_clear(thi); mpfr_clear(dum_hi); mpfr_clear(dum_lo);
    iv_check(r, "s11_bessel_k out");
}

static inline void s11_selfcheck_bessel(void) {
    mpfr_t z100, a_lo, a_hi, b_lo, b_hi;
    mpfr_init2(z100, IV_PREC);
    mpfr_init2(a_lo, IV_PREC); mpfr_init2(a_hi, IV_PREC);
    mpfr_init2(b_lo, IV_PREC); mpfr_init2(b_hi, IV_PREC);
    mpfr_set_ui(z100, 100, MPFR_RNDN);
    for (int nu = 0; nu <= 3; nu++) {
        s11_bessel_k_series640(a_lo, a_hi, nu, z100);
        s11_bessel_k_hankel256(b_lo, b_hi, nu, z100);
        iv_require(mpfr_lessequal_p(a_lo, b_hi) && mpfr_lessequal_p(b_lo, a_hi),
                   "K_nu(100) series640 vs hankel256 overlap check");
    }
    mpfr_clear(z100); mpfr_clear(a_lo); mpfr_clear(a_hi); mpfr_clear(b_lo); mpfr_clear(b_hi);
}


#endif /* G2_STEP11_BESSEL_MPFR_H */
