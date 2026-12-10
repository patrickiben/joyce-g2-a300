#ifndef G2_STEP07_TABLES_MPFR_H
#define G2_STEP07_TABLES_MPFR_H

/*
 * Step 7 Certified Gauss-Legendre and Chebyshev-Lobatto Quadrature / Differentiation Tables
 * in 192-bit Outward-Rounded MPFR Ball Arithmetic (Zero .npz / Zero Receipts).
 */

#include "../common/mpfr_ball.h"
#include "step07_contour_mpfr.h"

#define S7_N 17
#define S7_DEG 16
#define S7_G 24
#define S7_G48 48
#define S7_G60 60

typedef struct {
    mb_t xn[S7_N];
    mb_t dct[S7_N][S7_N];
    mb_t dn[3][S7_N][S7_N];

    mb_t gx24[S7_G];
    mb_t gw24[S7_G];
    mb_t E24[3][S7_G][S7_N];

    mb_t gx48[S7_G48];
    mb_t gw48[S7_G48];
    mb_t E48[3][S7_G48][S7_N];

    mb_t gx60[S7_G60];
    mb_t gw60[S7_G60];
    mb_t E60[3][S7_G60][S7_N];

    double p0_d[S7_N];
    double dp0_d[3][S7_N][S7_N];
    double dn_d[3][S7_N][S7_N];
    double xn_d[S7_N];

    s7_contour_t ct;
} s7_tables_t;

static inline void s7_hp_mul_iv(mpfr_t rl, mpfr_t rh, const mpfr_t al, const mpfr_t ah,
                                const mpfr_t bl, const mpfr_t bh, mpfr_prec_t hp) {
    mpfr_t q[4], r[4];
    for (int j = 0; j < 4; j++) { mpfr_init2(q[j], hp); mpfr_init2(r[j], hp); }
    mpfr_mul(q[0], al, bl, MPFR_RNDD); mpfr_mul(r[0], al, bl, MPFR_RNDU);
    mpfr_mul(q[1], al, bh, MPFR_RNDD); mpfr_mul(r[1], al, bh, MPFR_RNDU);
    mpfr_mul(q[2], ah, bl, MPFR_RNDD); mpfr_mul(r[2], ah, bl, MPFR_RNDU);
    mpfr_mul(q[3], ah, bh, MPFR_RNDD); mpfr_mul(r[3], ah, bh, MPFR_RNDU);
    mpfr_set(rl, q[0], MPFR_RNDD); mpfr_set(rh, r[0], MPFR_RNDU);
    for (int j = 1; j < 4; j++) {
        if (mpfr_less_p(q[j], rl)) mpfr_set(rl, q[j], MPFR_RNDD);
        if (mpfr_greater_p(r[j], rh)) mpfr_set(rh, r[j], MPFR_RNDU);
    }
    for (int j = 0; j < 4; j++) { mpfr_clear(q[j]); mpfr_clear(r[j]); }
}

static inline void s7_legendre_eval_iv(int n, const iv_t *x, iv_t *pn, iv_t *dpn) {
    const mpfr_prec_t HP = 384;
    mpfr_t p0l, p0h, p1l, p1h, pkl, pkh, t1l, t1h, t2l, t2h, xl, xh, c1, c2;
    mpfr_init2(p0l, HP); mpfr_init2(p0h, HP); mpfr_init2(p1l, HP); mpfr_init2(p1h, HP);
    mpfr_init2(pkl, HP); mpfr_init2(pkh, HP); mpfr_init2(t1l, HP); mpfr_init2(t1h, HP);
    mpfr_init2(t2l, HP); mpfr_init2(t2h, HP); mpfr_init2(xl, HP);  mpfr_init2(xh, HP);
    mpfr_init2(c1, HP);  mpfr_init2(c2, HP);
    mpfr_set(xl, x->lo, MPFR_RNDD);
    mpfr_set(xh, x->hi, MPFR_RNDU);
    mpfr_set_si(p0l, 1, MPFR_RNDD); mpfr_set_si(p0h, 1, MPFR_RNDU);
    mpfr_set(p1l, xl, MPFR_RNDD);   mpfr_set(p1h, xh, MPFR_RNDU);

    for (int k = 2; k <= n; k++) {
        s7_hp_mul_iv(t1l, t1h, xl, xh, p1l, p1h, HP);
        mpfr_mul_si(t1l, t1l, 2L * k - 1L, MPFR_RNDD); mpfr_div_ui(t1l, t1l, (unsigned long)k, MPFR_RNDD);
        mpfr_mul_si(t1h, t1h, 2L * k - 1L, MPFR_RNDU); mpfr_div_ui(t1h, t1h, (unsigned long)k, MPFR_RNDU);
        mpfr_mul_si(t2l, p0l, k - 1L, MPFR_RNDD); mpfr_div_ui(t2l, t2l, (unsigned long)k, MPFR_RNDD);
        mpfr_mul_si(t2h, p0h, k - 1L, MPFR_RNDU); mpfr_div_ui(t2h, t2h, (unsigned long)k, MPFR_RNDU);
        mpfr_sub(pkl, t1l, t2h, MPFR_RNDD);
        mpfr_sub(pkh, t1h, t2l, MPFR_RNDU);
        mpfr_set(p0l, p1l, MPFR_RNDD); mpfr_set(p0h, p1h, MPFR_RNDU);
        mpfr_set(p1l, pkl, MPFR_RNDD); mpfr_set(p1h, pkh, MPFR_RNDU);
    }
    mpfr_set(pn->lo, p1l, MPFR_RNDD);
    mpfr_set(pn->hi, p1h, MPFR_RNDU);

    s7_hp_mul_iv(t1l, t1h, xl, xh, p1l, p1h, HP);
    mpfr_sub(t1l, t1l, p0h, MPFR_RNDD); mpfr_mul_si(t1l, t1l, n, MPFR_RNDD);
    mpfr_sub(t1h, t1h, p0l, MPFR_RNDU); mpfr_mul_si(t1h, t1h, n, MPFR_RNDU);

    if (mpfr_sgn(xl) >= 0) {
        mpfr_mul(c1, xl, xl, MPFR_RNDD); mpfr_mul(c2, xh, xh, MPFR_RNDU);
    } else if (mpfr_sgn(xh) <= 0) {
        mpfr_mul(c1, xh, xh, MPFR_RNDD); mpfr_mul(c2, xl, xl, MPFR_RNDU);
    } else {
        mpfr_set_si(c1, 0, MPFR_RNDD);
        mpfr_mul(t2l, xl, xl, MPFR_RNDU); mpfr_mul(t2h, xh, xh, MPFR_RNDU);
        mpfr_max(c2, t2l, t2h, MPFR_RNDU);
    }
    mpfr_sub_ui(c1, c1, 1, MPFR_RNDD);
    mpfr_sub_ui(c2, c2, 1, MPFR_RNDU);
    iv_require(mpfr_sgn(c2) < 0, "x^2 - 1 >= 0 in Legendre root box");

    mpfr_t q[4], r[4];
    for (int j = 0; j < 4; j++) { mpfr_init2(q[j], HP); mpfr_init2(r[j], HP); }
    mpfr_div(q[0], t1l, c1, MPFR_RNDD); mpfr_div(r[0], t1l, c1, MPFR_RNDU);
    mpfr_div(q[1], t1l, c2, MPFR_RNDD); mpfr_div(r[1], t1l, c2, MPFR_RNDU);
    mpfr_div(q[2], t1h, c1, MPFR_RNDD); mpfr_div(r[2], t1h, c1, MPFR_RNDU);
    mpfr_div(q[3], t1h, c2, MPFR_RNDD); mpfr_div(r[3], t1h, c2, MPFR_RNDU);
    mpfr_set(t2l, q[0], MPFR_RNDD); mpfr_set(t2h, r[0], MPFR_RNDU);
    for (int j = 1; j < 4; j++) {
        if (mpfr_less_p(q[j], t2l)) mpfr_set(t2l, q[j], MPFR_RNDD);
        if (mpfr_greater_p(r[j], t2h)) mpfr_set(t2h, r[j], MPFR_RNDU);
    }
    mpfr_set(dpn->lo, t2l, MPFR_RNDD);
    mpfr_set(dpn->hi, t2h, MPFR_RNDU);

    for (int j = 0; j < 4; j++) { mpfr_clear(q[j]); mpfr_clear(r[j]); }
    mpfr_clear(p0l); mpfr_clear(p0h); mpfr_clear(p1l); mpfr_clear(p1h);
    mpfr_clear(pkl); mpfr_clear(pkh); mpfr_clear(t1l); mpfr_clear(t1h);
    mpfr_clear(t2l); mpfr_clear(t2h); mpfr_clear(xl);  mpfr_clear(xh);
    mpfr_clear(c1);  mpfr_clear(c2);
}

static inline void s7_certify_gauss_legendre(int n, mb_t *xs, mb_t *ws) {
    const mpfr_prec_t HP = 384;
    mpfr_t pi_m, th, x0, p0, p1, pk, dp, dx, delta;
    mpfr_init2(pi_m, HP); mpfr_init2(th, HP); mpfr_init2(x0, HP);
    mpfr_init2(p0, HP);   mpfr_init2(p1, HP); mpfr_init2(pk, HP);
    mpfr_init2(dp, HP);   mpfr_init2(dx, HP); mpfr_init2(delta, IV_PREC);
    mpfr_const_pi(pi_m, MPFR_RNDN);
    mpfr_set_ui_2exp(delta, 1, -170, MPFR_RNDU);

    iv_t *x_ivs = (iv_t *)malloc((size_t)n * sizeof(iv_t));
    iv_require(x_ivs != NULL, "malloc x_ivs");
    for (int i = 0; i < n; i++) iv_init(&x_ivs[i]);

    for (int i = 0; i < n; i++) {
        int k_desc = n - 1 - i;
        mpfr_set_si(th, 4L * k_desc + 3L, MPFR_RNDN);
        mpfr_mul(th, th, pi_m, MPFR_RNDN);
        mpfr_div_ui(th, th, (unsigned long)(4 * n + 2), MPFR_RNDN);
        mpfr_cos(x0, th, MPFR_RNDN);

        for (int it = 0; it < 10; it++) {
            mpfr_set_si(p0, 1, MPFR_RNDN);
            mpfr_set(p1, x0, MPFR_RNDN);
            for (int k = 2; k <= n; k++) {
                mpfr_mul_si(pk, x0, 2L * k - 1L, MPFR_RNDN);
                mpfr_mul(pk, pk, p1, MPFR_RNDN);
                mpfr_mul_si(th, p0, k - 1L, MPFR_RNDN);
                mpfr_sub(pk, pk, th, MPFR_RNDN);
                mpfr_div_ui(pk, pk, (unsigned long)k, MPFR_RNDN);
                mpfr_set(p0, p1, MPFR_RNDN);
                mpfr_set(p1, pk, MPFR_RNDN);
            }
            mpfr_mul(dp, x0, p1, MPFR_RNDN);
            mpfr_sub(dp, dp, p0, MPFR_RNDN);
            mpfr_mul_si(dp, dp, n, MPFR_RNDN);
            mpfr_mul(th, x0, x0, MPFR_RNDN);
            mpfr_sub_ui(th, th, 1, MPFR_RNDN);
            mpfr_div(dp, dp, th, MPFR_RNDN);
            mpfr_div(dx, p1, dp, MPFR_RNDN);
            mpfr_sub(x0, x0, dx, MPFR_RNDN);
        }

        iv_t pt_x, box_x, pn_pt, dpn_pt, pn_box, dpn_box, ratio_iv;
        iv_init(&pt_x); iv_init(&box_x); iv_init(&pn_pt); iv_init(&dpn_pt);
        iv_init(&pn_box); iv_init(&dpn_box); iv_init(&ratio_iv);

        mpfr_t x0_c;
        mpfr_init2(x0_c, IV_PREC);
        mpfr_set(x0_c, x0, MPFR_RNDN);
        mpfr_set(pt_x.lo, x0_c, MPFR_RNDD);
        mpfr_set(pt_x.hi, x0_c, MPFR_RNDU);
        mpfr_sub(box_x.lo, x0_c, delta, MPFR_RNDD);
        mpfr_add(box_x.hi, x0_c, delta, MPFR_RNDU);
        mpfr_clear(x0_c);

        s7_legendre_eval_iv(n, &pt_x, &pn_pt, &dpn_pt);
        s7_legendre_eval_iv(n, &box_x, &pn_box, &dpn_box);
        iv_require(mpfr_sgn(dpn_box.lo) > 0 || mpfr_sgn(dpn_box.hi) < 0, "Legendre derivative zero in box");
        iv_div(&ratio_iv, &pn_pt, &dpn_box);
        iv_abs(&ratio_iv, &ratio_iv);
        iv_require(mpfr_less_p(ratio_iv.hi, delta), "Interval Newton contraction failed for Legendre root");

        iv_set(&x_ivs[i], &box_x);
        mb_from_iv(&xs[i], &box_x);

        iv_t one_iv, two_iv, x2_iv, omx2_iv, dp2_iv, den_iv, w_iv;
        iv_init(&one_iv); iv_init(&two_iv); iv_init(&x2_iv); iv_init(&omx2_iv);
        iv_init(&dp2_iv); iv_init(&den_iv); iv_init(&w_iv);
        iv_set_si(&one_iv, 1);
        iv_set_si(&two_iv, 2);
        iv_sqr(&x2_iv, &box_x);
        iv_sub(&omx2_iv, &one_iv, &x2_iv);
        iv_sqr(&dp2_iv, &dpn_box);
        iv_mul(&den_iv, &omx2_iv, &dp2_iv);
        iv_div(&w_iv, &two_iv, &den_iv);
        mb_from_iv(&ws[i], &w_iv);

        iv_clear(&one_iv); iv_clear(&two_iv); iv_clear(&x2_iv); iv_clear(&omx2_iv);
        iv_clear(&dp2_iv); iv_clear(&den_iv); iv_clear(&w_iv);
        iv_clear(&pt_x); iv_clear(&box_x); iv_clear(&pn_pt); iv_clear(&dpn_pt);
        iv_clear(&pn_box); iv_clear(&dpn_box); iv_clear(&ratio_iv);
    }

    iv_require(mpfr_cmp_si(x_ivs[0].lo, -1) > 0, "Legendre root <= -1");
    iv_require(mpfr_cmp_si(x_ivs[n - 1].hi, 1) < 0, "Legendre root >= 1");
    for (int i = 0; i + 1 < n; i++) {
        iv_require(mpfr_less_p(x_ivs[i].hi, x_ivs[i + 1].lo), "Legendre root boxes overlap");
    }

    for (int i = 0; i < n; i++) iv_clear(&x_ivs[i]);
    free(x_ivs);
    mpfr_clear(pi_m); mpfr_clear(th); mpfr_clear(x0);
    mpfr_clear(p0);   mpfr_clear(p1); mpfr_clear(pk);
    mpfr_clear(dp);   mpfr_clear(dx); mpfr_clear(delta);
}

static inline void s7_cheb_interp_table(int m, const mb_t *pts, const mb_t dct[S7_N][S7_N],
                                        mb_t (*out0)[S7_N], mb_t (*out1)[S7_N], mb_t (*out2)[S7_N]) {
    mb_t T[S7_N], D1[S7_N], D2[S7_N], two, four, t1, t2;
    for (int k = 0; k < S7_N; k++) { mb_init(&T[k]); mb_init(&D1[k]); mb_init(&D2[k]); }
    mb_init(&two); mb_init(&four); mb_init(&t1); mb_init(&t2);
    mb_set_si(&two, 2);
    mb_set_si(&four, 4);

    for (int g = 0; g < m; g++) {
        mb_set_si(&T[0], 1); mb_set(&T[1], &pts[g]);
        mb_set_si(&D1[0], 0); mb_set_si(&D1[1], 1);
        mb_set_si(&D2[0], 0); mb_set_si(&D2[1], 0);
        for (int k = 2; k < S7_N; k++) {
            mb_mul(&t1, &two, &pts[g]);
            mb_mul(&t2, &t1, &T[k - 1]);
            mb_sub(&T[k], &t2, &T[k - 2]);
            mb_mul(&t2, &t1, &D1[k - 1]);
            mb_sub(&t2, &t2, &D1[k - 2]);
            mb_fma(&t2, &two, &T[k - 1]);
            mb_set(&D1[k], &t2);
            mb_mul(&t2, &t1, &D2[k - 1]);
            mb_sub(&t2, &t2, &D2[k - 2]);
            mb_fma(&t2, &four, &D1[k - 1]);
            mb_set(&D2[k], &t2);
        }
        for (int n = 0; n < S7_N; n++) {
            mb_set_si(&out0[g][n], 0);
            mb_set_si(&out1[g][n], 0);
            mb_set_si(&out2[g][n], 0);
            for (int k = 0; k < S7_N; k++) {
                mb_fma(&out0[g][n], &T[k], &dct[k][n]);
                mb_fma(&out1[g][n], &D1[k], &dct[k][n]);
                mb_fma(&out2[g][n], &D2[k], &dct[k][n]);
            }
        }
    }
    for (int k = 0; k < S7_N; k++) { mb_clear(&T[k]); mb_clear(&D1[k]); mb_clear(&D2[k]); }
    mb_clear(&two); mb_clear(&four); mb_clear(&t1); mb_clear(&t2);
}

static inline void s7_tables_init(s7_tables_t *tb) {
    for (int n = 0; n < S7_N; n++) {
        mb_init(&tb->xn[n]);
        for (int k = 0; k < S7_N; k++) {
            mb_init(&tb->dct[n][k]);
            for (int o = 0; o < 3; o++) mb_init(&tb->dn[o][n][k]);
        }
    }
    for (int g = 0; g < S7_G; g++) {
        mb_init(&tb->gx24[g]); mb_init(&tb->gw24[g]);
        for (int o = 0; o < 3; o++)
            for (int n = 0; n < S7_N; n++) mb_init(&tb->E24[o][g][n]);
    }
    for (int g = 0; g < S7_G48; g++) {
        mb_init(&tb->gx48[g]); mb_init(&tb->gw48[g]);
        for (int o = 0; o < 3; o++)
            for (int n = 0; n < S7_N; n++) mb_init(&tb->E48[o][g][n]);
    }
    for (int g = 0; g < S7_G60; g++) {
        mb_init(&tb->gx60[g]); mb_init(&tb->gw60[g]);
        for (int o = 0; o < 3; o++)
            for (int n = 0; n < S7_N; n++) mb_init(&tb->E60[o][g][n]);
    }

    mb_t pi_b, ang, c_val, scale;
    mb_init(&pi_b); mb_init(&ang); mb_init(&c_val); mb_init(&scale);
    mb_pi(&pi_b);
    for (int n = 0; n < S7_N; n++) {
        mb_set_frac_si(&scale, n, S7_DEG);
        mb_mul(&ang, &pi_b, &scale);
        mb_cos(&tb->xn[n], &ang);
        if (n == 0) mb_set_si(&tb->xn[n], 1);
        if (n == 8) mb_set_si(&tb->xn[n], 0);
        if (n == S7_DEG) mb_set_si(&tb->xn[n], -1);
        tb->xn_d[n] = mpfr_get_d(tb->xn[n].mid, MPFR_RNDN);
    }
    for (int i = 0; i < S7_N; i++) {
        for (int k = 0; k < S7_N; k++) {
            mb_set_frac_si(&scale, (long)(i * k), S7_DEG);
            mb_mul(&ang, &pi_b, &scale);
            mb_cos(&c_val, &ang);
            long den = S7_DEG;
            if (i == 0 || i == S7_DEG) den *= 2;
            if (k == 0 || k == S7_DEG) den *= 2;
            mb_set_frac_si(&scale, 2, den);
            mb_mul(&tb->dct[i][k], &c_val, &scale);
        }
    }

    s7_certify_gauss_legendre(S7_G, tb->gx24, tb->gw24);
    s7_certify_gauss_legendre(S7_G48, tb->gx48, tb->gw48);
    s7_certify_gauss_legendre(S7_G60, tb->gx60, tb->gw60);

    s7_cheb_interp_table(S7_G, tb->gx24, tb->dct, tb->E24[0], tb->E24[1], tb->E24[2]);
    s7_cheb_interp_table(S7_G48, tb->gx48, tb->dct, tb->E48[0], tb->E48[1], tb->E48[2]);
    s7_cheb_interp_table(S7_G60, tb->gx60, tb->dct, tb->E60[0], tb->E60[1], tb->E60[2]);
    s7_cheb_interp_table(S7_N, tb->xn, tb->dct, tb->dn[0], tb->dn[1], tb->dn[2]);
    for (int o = 0; o < 3; o++)
        for (int i = 0; i < S7_N; i++)
            for (int j = 0; j < S7_N; j++)
                tb->dn_d[o][i][j] = mpfr_get_d(tb->dn[o][i][j].mid, MPFR_RNDN);

    mb_t gx16[16], gw16[16], p0_b[S7_N], p0_tab[3][S7_N][S7_N];
    for (int i = 0; i < 16; i++) { mb_init(&gx16[i]); mb_init(&gw16[i]); }
    for (int i = 0; i < S7_N; i++) {
        mb_init(&p0_b[i]);
        for (int o = 0; o < 3; o++)
            for (int j = 0; j < S7_N; j++) mb_init(&p0_tab[o][i][j]);
    }
    s7_certify_gauss_legendre(16, gx16, gw16);
    mb_set_si(&p0_b[0], 1);
    tb->p0_d[0] = 1.0;
    for (int i = 0; i < 16; i++) {
        mb_set(&p0_b[i + 1], &gx16[15 - i]);
        tb->p0_d[i + 1] = mpfr_get_d(p0_b[i + 1].mid, MPFR_RNDN);
    }
    s7_cheb_interp_table(S7_N, p0_b, tb->dct, p0_tab[0], p0_tab[1], p0_tab[2]);
    for (int o = 0; o < 3; o++)
        for (int i = 0; i < S7_N; i++)
            for (int j = 0; j < S7_N; j++)
                tb->dp0_d[o][i][j] = mpfr_get_d(p0_tab[o][i][j].mid, MPFR_RNDN);

    for (int i = 0; i < 16; i++) { mb_clear(&gx16[i]); mb_clear(&gw16[i]); }
    for (int i = 0; i < S7_N; i++) {
        mb_clear(&p0_b[i]);
        for (int o = 0; o < 3; o++)
            for (int j = 0; j < S7_N; j++) mb_clear(&p0_tab[o][i][j]);
    }
    mb_clear(&pi_b); mb_clear(&ang); mb_clear(&c_val); mb_clear(&scale);

    s7_certify_contour_and_time_scalars(&tb->ct);
}

#endif /* G2_STEP07_TABLES_MPFR_H */
