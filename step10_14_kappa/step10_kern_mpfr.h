#ifndef G2_STEP10_KERN_MPFR_H
#define G2_STEP10_KERN_MPFR_H

/*
 * Step 10 Outward-Rounded MPFR-192 Repaired Flat Kernel Integrals (kern_repaired.py)
 * at a = 1/300:
 *   - shell_t and shell_t_max_le (25 contiguous interval subcells of [0, 0.05])
 *   - T1(m, d, r1, r2), ehc, EH(m, d, lo)
 *   - rest() (with proved s11_lat_sum geometric tails), line(), imgs(), far_check()
 *   - masses() on [2*a = 1/150, 1/20], L1(), zeta()
 *
 * NEVER compile with -ffast-math.
 */

#include "step12_noncore_mpfr.h"

static inline void s10_G(iv_t out[3], const s11_ctx_t *ctx, int m, const iv_t *d, const iv_t *R, const iv_t *t) {
    iv_t fs[4], five, S6_5, u;
    for (int k = 0; k < 4; k++) iv_init(&fs[k]);
    iv_init(&five); iv_init(&S6_5); iv_init(&u);
    iv_set_si(&five, 5); iv_mul(&S6_5, &five, &ctx->S6);
    s11_fs4(fs, d, R, t);
    for (int k = 0; k < 4; k++) iv_up_point(&fs[k], &fs[k]);

    if (m == 0) {
        iv_sqrt(&u, &fs[0]); iv_div(&out[0], &u, &S6_5);
        iv_sqrt(&u, &fs[1]); iv_div(&out[1], &u, &ctx->S6);
        iv_sqrt(&u, &fs[2]); iv_mul(&u, &ctx->sq42, &u); iv_div(&out[2], &u, &ctx->S6);
    } else {
        iv_sqrt(&u, &fs[1]); iv_div(&out[0], &u, &ctx->S6);
        iv_sqrt(&u, &fs[2]); iv_mul(&u, &ctx->sq42, &u); iv_div(&out[1], &u, &ctx->S6);
        iv_sqrt(&u, &fs[3]); iv_mul(&u, &ctx->sq2646, &u); iv_div(&out[2], &u, &ctx->S6);
    }
    for (int k = 0; k < 4; k++) iv_clear(&fs[k]);
    iv_clear(&five); iv_clear(&S6_5); iv_clear(&u);
}

static inline void s10_tails(iv_t out[3], const s11_ctx_t *ctx, int m, const iv_t *T) {
    iv_t c, two, three, four, five, t1, t2;
    iv_init(&c); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&five);
    iv_init(&t1); iv_init(&t2);
    iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4); iv_set_si(&five, 5);
    iv_mul(&c, &four, &ctx->pi_iv);

    if (m == 0) {
        iv_sqr(&t1, T); iv_mul(&t1, &two, &t1); iv_mul(&t2, &five, &ctx->S6); iv_mul(&t1, &t2, &t1);
        iv_div(&out[0], &c, &t1);
        iv_pow_ui(&t1, T, 3); iv_mul(&t1, &three, &t1); iv_mul(&t1, &ctx->S6, &t1);
        iv_div(&out[1], &c, &t1);
        iv_pow_ui(&t1, T, 4); iv_mul(&t1, &four, &t1); iv_mul(&t1, &ctx->S6, &t1);
        iv_mul(&t2, &c, &ctx->sq42); iv_div(&out[2], &t2, &t1);
    } else {
        iv_pow_ui(&t1, T, 3); iv_mul(&t1, &three, &t1); iv_mul(&t1, &ctx->S6, &t1);
        iv_div(&out[0], &c, &t1);
        iv_pow_ui(&t1, T, 4); iv_mul(&t1, &four, &t1); iv_mul(&t1, &ctx->S6, &t1);
        iv_mul(&t2, &c, &ctx->sq42); iv_div(&out[1], &t2, &t1);
        iv_pow_ui(&t1, T, 5); iv_mul(&t1, &five, &t1); iv_mul(&t1, &ctx->S6, &t1);
        iv_mul(&t2, &c, &ctx->sq2646); iv_div(&out[2], &t2, &t1);
    }
    iv_clear(&c); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&five);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_shell_t(
    iv_t out[3], const s11_ctx_t *ctx, int m, const iv_t *d,
    const iv_t *R, const iv_t *te, int nt
) {
    iv_t acc[3], g[3], tl[3], f3_4pi, v, t1, t2;
    for (int k = 0; k < 3; k++) { iv_init(&acc[k]); iv_init(&g[k]); iv_init(&tl[k]); iv_set_si(&acc[k], 0); }
    iv_init(&f3_4pi); iv_init(&v); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&t1, 4, 3); iv_mul(&f3_4pi, &t1, &ctx->pi_iv);

    for (int i = 0; i < nt; i++) {
        iv_pow_ui(&t1, &te[i + 1], 3); iv_pow_ui(&t2, &te[i], 3);
        iv_sub(&v, &t1, &t2); iv_mul(&v, &f3_4pi, &v);
        s10_G(g, ctx, m, d, R, &te[i]);
        for (int k = 0; k < 3; k++) {
            iv_mul(&t1, &v, &g[k]); iv_add(&acc[k], &acc[k], &t1);
            iv_up_point(&acc[k], &acc[k]);
        }
    }
    s10_tails(tl, ctx, m, &te[nt]);
    for (int k = 0; k < 3; k++) {
        iv_add(&out[k], &acc[k], &tl[k]);
        iv_up_point(&out[k], &out[k]);
        iv_clear(&acc[k]); iv_clear(&g[k]); iv_clear(&tl[k]);
    }
    iv_clear(&f3_4pi); iv_clear(&v); iv_clear(&t1); iv_clear(&t2);
}

/* Certified sup_{R in [0, Rmax]} shell_t(m, d, R, te) via 25 contiguous interval subcells */
static inline void s10_shell_t_max_le(
    iv_t out[3], const s11_ctx_t *ctx, int m, const iv_t *d,
    const char *Rmax_str, const iv_t *te, int nt, int nsub
) {
    mpq_t rmax_q, step_q, u_q, v_q, qn;
    mpq_init(rmax_q); mpq_init(step_q); mpq_init(u_q); mpq_init(v_q); mpq_init(qn);
    mpq_set_exact_str(rmax_q, Rmax_str);
    mpq_set_si(qn, nsub, 1);
    mpq_div(step_q, rmax_q, qn);

    for (int k = 0; k < 3; k++) iv_set_si(&out[k], 0);
    iv_t u_iv, v_iv, R_iv, cur[3];
    iv_init(&u_iv); iv_init(&v_iv); iv_init(&R_iv);
    for (int k = 0; k < 3; k++) iv_init(&cur[k]);

    for (int i = 0; i < nsub; i++) {
        if (i == 0) mpq_set_si(u_q, 0, 1);
        else mpq_set(u_q, v_q);
        if (i + 1 == nsub) mpq_set(v_q, rmax_q);
        else mpq_add(v_q, u_q, step_q);
        iv_set_q(&u_iv, u_q); iv_set_q(&v_iv, v_q);
        s11_iv_from_d_interval(&R_iv, &u_iv, &v_iv);
        s10_shell_t(cur, ctx, m, d, &R_iv, te, nt);
        for (int k = 0; k < 3; k++) iv_max(&out[k], &out[k], &cur[k]);
    }

    for (int k = 0; k < 3; k++) { iv_up_point(&out[k], &out[k]); iv_clear(&cur[k]); }
    iv_clear(&u_iv); iv_clear(&v_iv); iv_clear(&R_iv);
    mpq_clear(rmax_q); mpq_clear(step_q); mpq_clear(u_q); mpq_clear(v_q); mpq_clear(qn);
}

static inline void s10_T1(
    iv_t *tot_out, iv_t *mass_out, iv_t *gm_out,
    const s11_ctx_t *ctx, int m, const mpq_t d_q, long r1_si, long r2_si, int nt
) {
    s11_prof_t pr;
    s11_prof_init(&pr, ctx, r1_si, r2_si);
    iv_t d, *te = (iv_t *)calloc((size_t)(nt + 1), sizeof(iv_t));
    iv_require(te != NULL, "calloc te s10_T1");
    iv_init(&d); iv_set_q(&d, d_q);
    for (int i = 0; i <= nt; i++) iv_init(&te[i]);
    s11_build_tgrid(te, &d, nt, "0.02", "40");

    iv_t tot, mass, gm, ap, aq, R, vR, lap, th, a4, pi2_2, two, g[3], t1, t2;
    iv_init(&tot); iv_init(&mass); iv_init(&gm); iv_init(&ap); iv_init(&aq); iv_init(&R);
    iv_init(&vR); iv_init(&lap); iv_init(&th); iv_init(&a4); iv_init(&pi2_2); iv_init(&two);
    iv_init(&t1); iv_init(&t2);
    for (int k = 0; k < 3; k++) iv_init(&g[k]);

    iv_set_si(&tot, 0); iv_set_si(&mass, 0); iv_set_si(&gm, 0); iv_set_si(&two, 2);
    iv_pow_ui(&a4, &ctx->a, 4);
    iv_sqr(&pi2_2, &ctx->pi_iv); iv_div(&pi2_2, &pi2_2, &two);

    for (int idx = 0; idx < S11_PROF_NCELLS; idx++) {
        iv_mul(&ap, &ctx->a, &pr.p_iv[idx]);
        iv_mul(&aq, &ctx->a, &pr.q_iv[idx]);
        s11_iv_from_d_interval(&R, &ap, &aq);
        iv_pow_ui(&t1, &pr.q_iv[idx], 4); iv_pow_ui(&t2, &pr.p_iv[idx], 4);
        iv_sub(&vR, &t1, &t2); iv_mul(&vR, &vR, &a4); iv_mul(&vR, &vR, &pi2_2);

        iv_pow_ui(&t1, &ap, 3);
        if (pr.in_ramp[idx]) {
            iv_mul(&t2, &pr.h, &ctx->a); iv_mul(&t2, &t2, &t1);
            iv_div(&lap, &pr.c, &t2);
        } else {
            iv_set_si(&lap, 0);
        }
        iv_mul(&th, &pr.c, &pr.w_max[idx]); iv_div(&th, &th, &t1);
        iv_mul(&t1, &vR, &lap); iv_add(&mass, &mass, &t1);
        iv_mul(&t1, &two, &th); iv_mul(&t1, &vR, &t1); iv_add(&gm, &gm, &t1);

        s10_shell_t(g, ctx, m, &d, &R, te, nt);
        iv_mul(&t1, &lap, &g[0]);
        iv_mul(&t2, &two, &th); iv_mul(&t2, &t2, &g[1]);
        iv_add(&t1, &t1, &t2); iv_mul(&t1, &vR, &t1);
        iv_add(&tot, &tot, &t1); iv_up_point(&tot, &tot);
    }
    iv_up_point(tot_out, &tot);
    if (mass_out) iv_up_point(mass_out, &mass);
    if (gm_out) iv_up_point(gm_out, &gm);

    for (int k = 0; k < 3; k++) iv_clear(&g[k]);
    iv_clear(&tot); iv_clear(&mass); iv_clear(&gm); iv_clear(&ap); iv_clear(&aq); iv_clear(&R);
    iv_clear(&vR); iv_clear(&lap); iv_clear(&th); iv_clear(&a4); iv_clear(&pi2_2); iv_clear(&two);
    iv_clear(&t1); iv_clear(&t2);
    for (int i = 0; i <= nt; i++) iv_clear(&te[i]);
    free(te); iv_clear(&d);
    s11_prof_clear(&pr);
}

static inline void s10_ehc(
    iv_t *c0, iv_t *c1, iv_t *c2, const s11_ctx_t *ctx,
    const iv_t *R0, const iv_t *R1, int tr
) {
    iv_t x, F, one, two, three, six, c10, c16, c60, b1, b2, t1, t2;
    iv_init(&x); iv_init(&F); iv_init(&one); iv_init(&two); iv_init(&three);
    iv_init(&six); iv_init(&c10); iv_init(&c16); iv_init(&c60);
    iv_init(&b1); iv_init(&b2); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3);
    iv_set_si(&six, 6); iv_set_si(&c10, 10); iv_set_si(&c16, 16); iv_set_si(&c60, 60);

    s11_eh_x(&x, ctx, R0);
    iv_sub(&F, &one, &x);
    iv_mul(c0, &c16, &x); iv_sqr(&t1, &x); iv_mul(&t1, &six, &t1); iv_div(&t1, &t1, &F); iv_add(c0, c0, &t1);
    iv_mul(&t1, &six, &x); iv_div(c1, &t1, &F);
    iv_mul(&t1, &ctx->sq2, &x); iv_div(c2, &t1, &F);

    if (tr) {
        iv_set_str(&b1, "93.75");
        iv_mul(&t1, &three, &b1); iv_div(&t1, &t1, R0);
        iv_set_si(&t2, 14500); iv_add(&b2, &t2, &t1);

        iv_mul(&t1, &c60, &x); iv_add(c0, c0, &t1);
        iv_set_str(&t1, "0.515"); iv_mul(&t1, &b2, &t1); iv_mul(&t1, &t1, &x);
        iv_set_str(&t2, "2.1"); iv_mul(&t2, &two, &t2); iv_mul(&t2, &b1, &t2);
        iv_mul(&t2, &t2, &x); iv_div(&t2, &t2, R0);
        iv_add(&t1, &t1, &t2); iv_sqr(&t2, R1); iv_mul(&t1, &t1, &t2); iv_add(c0, c0, &t1);

        iv_mul(&t1, &c10, &x); iv_add(c1, c1, &t1);
        iv_set_str(&t1, "0.515"); iv_mul(&t1, &two, &t1); iv_mul(&t1, &b1, &t1);
        iv_mul(&t1, &t1, &x); iv_mul(&t1, &t1, R1); iv_add(c1, c1, &t1);

        iv_div(&t1, &x, &c10); iv_add(c2, c2, &t1);
    }
    iv_clear(&x); iv_clear(&F); iv_clear(&one); iv_clear(&two); iv_clear(&three);
    iv_clear(&six); iv_clear(&c10); iv_clear(&c16); iv_clear(&c60);
    iv_clear(&b1); iv_clear(&b2); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_EH(
    iv_t *out, const s11_ctx_t *ctx, int m, const mpq_t d_q,
    const mpq_t lo_in_q, int n, int nt
) {
    iv_t d, *te = (iv_t *)calloc((size_t)(nt + 1), sizeof(iv_t));
    iv_require(te != NULL, "calloc te s10_EH");
    iv_init(&d); iv_set_q(&d, d_q);
    for (int i = 0; i <= nt; i++) iv_init(&te[i]);
    s11_build_tgrid(te, &d, nt, "0.02", "40");

    mpq_t q02, q05, b_lo, b_hi, step_q, u_q, v_q, qn;
    mpq_init(q02); mpq_init(q05); mpq_init(b_lo); mpq_init(b_hi);
    mpq_init(step_q); mpq_init(u_q); mpq_init(v_q); mpq_init(qn);
    mpq_set_si(q02, 1, 50); mpq_set_si(q05, 1, 20); mpq_set_si(qn, n, 1);

    iv_t acc, R0, R1, R, c0, c1, c2, vR, pi2_2, two, g[3], t1, t2;
    iv_init(&acc); iv_init(&R0); iv_init(&R1); iv_init(&R);
    iv_init(&c0); iv_init(&c1); iv_init(&c2); iv_init(&vR); iv_init(&pi2_2); iv_init(&two);
    iv_init(&t1); iv_init(&t2);
    for (int k = 0; k < 3; k++) iv_init(&g[k]);
    iv_set_si(&acc, 0); iv_set_si(&two, 2);
    iv_sqr(&pi2_2, &ctx->pi_iv); iv_div(&pi2_2, &pi2_2, &two);

    for (int pass = 0; pass < 2; pass++) {
        int tr;
        if (pass == 0) {
            mpq_set(b_lo, (mpq_cmp(lo_in_q, q02) > 0) ? lo_in_q : q02);
            mpq_set(b_hi, q05);
            tr = 1;
        } else {
            if (mpq_cmp(lo_in_q, q02) >= 0) continue;
            mpq_set(b_lo, lo_in_q);
            mpq_set(b_hi, q02);
            tr = 0;
        }
        mpq_sub(step_q, b_hi, b_lo); mpq_div(step_q, step_q, qn);
        for (int i = 0; i < n; i++) {
            if (i == 0) mpq_set(u_q, b_lo);
            else mpq_set(u_q, v_q);
            if (i + 1 == n) mpq_set(v_q, b_hi);
            else mpq_add(v_q, u_q, step_q);
            iv_set_q(&R0, u_q); iv_set_q(&R1, v_q);
            s11_iv_from_d_interval(&R, &R0, &R1);
            s10_ehc(&c0, &c1, &c2, ctx, &R0, &R1, tr);
            iv_pow_ui(&t1, &R1, 4); iv_pow_ui(&t2, &R0, 4); iv_sub(&vR, &t1, &t2); iv_mul(&vR, &vR, &pi2_2);
            s10_shell_t(g, ctx, m, &d, &R, te, nt);

            iv_sqr(&t1, &R0); iv_div(&t1, &c0, &t1); iv_mul(&t1, &t1, &g[0]);
            iv_div(&t2, &c1, &R0); iv_mul(&t2, &t2, &g[1]); iv_add(&t1, &t1, &t2);
            iv_mul(&t2, &c2, &g[2]); iv_add(&t1, &t1, &t2);
            iv_mul(&t1, &vR, &t1);
            iv_add(&acc, &acc, &t1); iv_up_point(&acc, &acc);
        }
    }
    iv_up_point(out, &acc);

    for (int k = 0; k < 3; k++) iv_clear(&g[k]);
    iv_clear(&acc); iv_clear(&R0); iv_clear(&R1); iv_clear(&R);
    iv_clear(&c0); iv_clear(&c1); iv_clear(&c2); iv_clear(&vR); iv_clear(&pi2_2); iv_clear(&two);
    iv_clear(&t1); iv_clear(&t2);
    mpq_clear(q02); mpq_clear(q05); mpq_clear(b_lo); mpq_clear(b_hi);
    mpq_clear(step_q); mpq_clear(u_q); mpq_clear(v_q); mpq_clear(qn);
    for (int i = 0; i <= nt; i++) iv_clear(&te[i]);
    free(te); iv_clear(&d);
}

static inline void s10_rest(iv_t per[4], iv_t XR[4], const s11_ctx_t *ctx) {
    iv_t T, c128, eight, one, two, three, c, th[4], g[4], t1, t2;
    iv_init(&T); iv_init(&c128); iv_init(&eight); iv_init(&one); iv_init(&two); iv_init(&three);
    iv_init(&c); iv_init(&t1); iv_init(&t2);
    for (int j = 0; j < 4; j++) { iv_init(&th[j]); iv_init(&g[j]); }
    iv_set_str(&T, "0.02"); iv_set_si(&c128, 128); iv_set_si(&eight, 8);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3);

    for (int p = 0; p < 4; p++) {
        s11_lat_sum(&t1, ctx, 7, &T, 1, 60, p, 1);
        iv_mul(&t1, &c128, &t1);
        if (p == 0) { iv_mul(&t2, &c128, &T); iv_add(&t1, &t1, &t2); }
        iv_up_point(&per[p], &t1);
    }
    for (int j = 0; j < 4; j++) {
        s11_lat_sum(&t1, ctx, 3, &T, 2, 60, j, 0);
        if (j == 0) iv_add(&t1, &t1, &one);
        iv_mul(&th[j], &eight, &t1);
    }
    iv_sqr(&c, &ctx->pi_iv); iv_set_si(&t1, 16); iv_mul(&c, &t1, &c); iv_div(&c, &one, &c);
    iv_div(&g[0], &c, &T);
    iv_set_frac_si(&t1, -1, 2); iv_exp(&t1, &t1); iv_div(&t1, &t1, &ctx->sq2);
    iv_pow_frac_si(&t2, &T, -3, 2); iv_mul(&t1, &t1, &t2);
    iv_set_frac_si(&t2, 2, 3); iv_mul(&t1, &t1, &t2); iv_mul(&g[1], &c, &t1);
    iv_sqr(&t1, &T); iv_mul(&t1, &two, &t1); iv_div(&g[2], &c, &t1);
    iv_pow_frac_si(&t1, &T, -5, 2); iv_set_frac_si(&t2, 2, 5); iv_mul(&t1, &t2, &t1);
    iv_set_str(&t2, "2.2"); iv_mul(&t1, &t2, &t1); iv_mul(&g[3], &c, &t1);

    iv_mul(&XR[0], &th[0], &g[0]); iv_up_point(&XR[0], &XR[0]);
    iv_mul(&t1, &th[0], &g[1]); iv_mul(&t2, &th[1], &g[0]); iv_add(&XR[1], &t1, &t2); iv_up_point(&XR[1], &XR[1]);
    iv_mul(&t1, &th[0], &g[2]); iv_mul(&t2, &th[1], &g[1]); iv_mul(&t2, &two, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &th[2], &g[0]); iv_add(&XR[2], &t1, &t2); iv_up_point(&XR[2], &XR[2]);
    iv_mul(&t1, &th[0], &g[3]);
    iv_mul(&t2, &th[1], &g[2]); iv_mul(&t2, &three, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &th[2], &g[1]); iv_mul(&t2, &three, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &th[3], &g[0]); iv_add(&XR[3], &t1, &t2); iv_up_point(&XR[3], &XR[3]);

    for (int j = 0; j < 4; j++) { iv_clear(&th[j]); iv_clear(&g[j]); }
    iv_clear(&T); iv_clear(&c128); iv_clear(&eight); iv_clear(&one); iv_clear(&two); iv_clear(&three);
    iv_clear(&c); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_line(iv_t I[4], const s11_ctx_t *ctx, const iv_t *rho, int N) {
    iv_t rho2, S, lo, ds, p, r1, c16pi2, two, four, six, c11284, c16, c265, c52, t1, t2;
    iv_init(&rho2); iv_init(&S); iv_init(&lo); iv_init(&ds); iv_init(&p); iv_init(&r1);
    iv_init(&c16pi2); iv_init(&two); iv_init(&four); iv_init(&six);
    iv_init(&c11284); iv_init(&c16); iv_init(&c265); iv_init(&c52);
    iv_init(&t1); iv_init(&t2);

    for (int j = 0; j < 4; j++) iv_set_si(&I[j], 0);
    iv_set_si(&two, 2); iv_set_si(&four, 4); iv_set_si(&six, 6);
    iv_set_str(&c11284, "1.1284"); iv_set_str(&c16, "1.6");
    iv_set_str(&c265, "2.65"); iv_set_str(&c52, "5.2");
    iv_sqr(&c16pi2, &ctx->pi_iv); iv_set_si(&t1, 16); iv_mul(&c16pi2, &t1, &c16pi2);
    iv_sqr(&rho2, rho);

    for (int i = 0; i < N; i++) {
        iv_set_frac_si(&S, i + 1, 50L * N);
        if (i == 0) {
            iv_mul(&t1, &four, &S); iv_div(&t1, &rho2, &t1);
            iv_require(mpfr_greater_p(t1.lo, six.hi), "s10_line: rho^2/(4*S_0) > 6");
            iv_set(&lo, &S); iv_set(&ds, &S);
        } else {
            iv_set_frac_si(&lo, i, 50L * N);
            iv_sub(&ds, &S, &lo);
        }
        iv_mul(&t1, &four, &S); iv_div(&t1, &rho2, &t1); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
        iv_sqr(&t2, &lo); iv_mul(&t2, &c16pi2, &t2); iv_div(&p, &t1, &t2);
        iv_mul(&p, &ds, &p);

        iv_mul(&t1, &two, &lo); iv_div(&r1, rho, &t1);
        iv_sqrt(&t2, &lo); iv_div(&t2, &c11284, &t2); iv_add(&r1, &r1, &t2);

        iv_add(&I[0], &I[0], &p);
        iv_mul(&t2, &p, &r1); iv_add(&I[1], &I[1], &t2);

        iv_sqr(&t2, &r1); iv_mul(&t2, &t2, &c16);
        iv_div(&ds, &c265, &t1); iv_add(&t2, &t2, &ds); iv_mul(&t2, &p, &t2);
        iv_add(&I[2], &I[2], &t2);

        iv_pow_ui(&t2, &r1, 3); iv_mul(&t2, &t2, &c16);
        iv_mul(&ds, &c52, &r1); iv_div(&ds, &ds, &t1); iv_add(&t2, &t2, &ds); iv_mul(&t2, &p, &t2);
        iv_add(&I[3], &I[3], &t2);
    }
    for (int j = 0; j < 4; j++) iv_up_point(&I[j], &I[j]);

    iv_clear(&rho2); iv_clear(&S); iv_clear(&lo); iv_clear(&ds); iv_clear(&p); iv_clear(&r1);
    iv_clear(&c16pi2); iv_clear(&two); iv_clear(&four); iv_clear(&six);
    iv_clear(&c11284); iv_clear(&c16); iv_clear(&c265); iv_clear(&c52);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_imgs(iv_t *out, const s11_ctx_t *ctx, int m, const iv_t *d, const iv_t MA[3]) {
    iv_t d2, h, q14, r05, acc, q, rho, I[4], mult, four, t1, t2;
    iv_init(&d2); iv_init(&h); iv_init(&q14); iv_init(&r05); iv_init(&acc);
    iv_init(&q); iv_init(&rho); iv_init(&mult); iv_init(&four); iv_init(&t1); iv_init(&t2);
    for (int j = 0; j < 4; j++) iv_init(&I[j]);
    iv_sqr(&d2, d); iv_div(&h, d, &ctx->sq2);
    iv_set_frac_si(&q14, 1, 4); iv_set_frac_si(&r05, 1, 20); iv_set_si(&four, 4);
    iv_set_si(&acc, 0);

    for (int idx = 0; idx < 11; idx++) {
        long m_c;
        if (idx == 0) { iv_add(&q, &d2, &q14); iv_sub(&q, &q, d); m_c = 1; }
        else if (idx == 1) { iv_add(&q, &d2, &q14); iv_sub(&q, &q, &h); m_c = 3; }
        else if (idx == 2) { iv_add(&q, &d2, &q14); m_c = 4; }
        else {
            int n = idx - 1; /* n = 2..9 */
            iv_set_si(&t1, n); iv_div(&t2, &t1, &four); iv_add(&q, &d2, &t2);
            iv_sqrt(&t1, &t1); iv_mul(&t1, d, &t1); iv_sub(&q, &q, &t1);
            m_c = s11_R4(n);
        }
        if (m_c == 0) continue;
        iv_sqrt(&rho, &q); iv_sub(&rho, &rho, &r05);
        s10_line(I, ctx, &rho, 160);
        iv_set_si(&t1, 0);
        for (int j = 0; j < 3; j++) {
            iv_mul(&t2, &MA[j], &I[m + j]); iv_add(&t1, &t1, &t2);
        }
        iv_set_si(&mult, m_c); iv_mul(&t1, &mult, &t1);
        iv_add(&acc, &acc, &t1);
    }
    iv_set_str(&t1, "1e-3"); iv_add(&acc, &acc, &t1);
    iv_up_point(out, &acc);

    for (int j = 0; j < 4; j++) iv_clear(&I[j]);
    iv_clear(&d2); iv_clear(&h); iv_clear(&q14); iv_clear(&r05); iv_clear(&acc);
    iv_clear(&q); iv_clear(&rho); iv_clear(&mult); iv_clear(&four); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_far_check(const s11_ctx_t *ctx) {
    iv_t I[4], last[4], w[4], rho, r15, two, mult, lim, t1;
    for (int j = 0; j < 4; j++) { iv_init(&I[j]); iv_init(&last[j]); iv_init(&w[j]); iv_set_si(&I[j], 0); }
    iv_init(&rho); iv_init(&r15); iv_init(&two); iv_init(&mult); iv_init(&lim); iv_init(&t1);
    iv_set_frac_si(&r15, 3, 20); iv_set_si(&two, 2); iv_set_str(&lim, "1e-5");

    for (int n = 10; n <= 40; n++) {
        iv_set_si(&t1, n); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &two); iv_sub(&rho, &t1, &r15);
        s10_line(w, ctx, &rho, 60);
        iv_set_si(&mult, s11_R4(n));
        for (int j = 0; j < 4; j++) {
            iv_mul(&last[j], &mult, &w[j]);
            iv_add(&I[j], &I[j], &last[j]);
        }
    }
    for (int j = 0; j < 4; j++) {
        iv_mul(&t1, &two, &last[j]); iv_add(&t1, &I[j], &t1);
        iv_require(mpfr_less_p(t1.hi, lim.lo), "s10_far_check < 1e-5");
        iv_clear(&I[j]); iv_clear(&last[j]); iv_clear(&w[j]);
    }
    iv_clear(&rho); iv_clear(&r15); iv_clear(&two); iv_clear(&mult); iv_clear(&lim); iv_clear(&t1);
}

/* masses() at a = 1/300: inner integration starts at 2*a = 1/150 (not 0.008)! */
static inline void s10_masses(iv_t mi[3], iv_t mo[3], iv_t *gmm_out, const s11_ctx_t *ctx) {
    const int n = 420;
    mpq_t d15_q, lo_q, hi_q, q02, step_q, u_q, v_q, qn;
    mpq_init(d15_q); mpq_init(lo_q); mpq_init(hi_q); mpq_init(q02);
    mpq_init(step_q); mpq_init(u_q); mpq_init(v_q); mpq_init(qn);
    mpq_set_si(d15_q, 3, 20);
    mpq_set_si(lo_q, 1, 150); /* 2*a = 1/150 */
    mpq_set_si(hi_q, 1, 20);
    mpq_set_si(q02, 1, 50);
    mpq_set_si(qn, n, 1);
    mpq_sub(step_q, hi_q, lo_q); mpq_div(step_q, step_q, qn);

    iv_t dum; iv_init(&dum);
    s10_T1(&dum, &mi[0], &mi[1], ctx, 0, d15_q, 2, 5, 160);
    iv_set(gmm_out, &mi[1]);
    iv_set_si(&mi[2], 0);
    for (int k = 0; k < 3; k++) iv_set_si(&mo[k], 0);

    iv_t R0, R1, c0, c1, c2, vR, pi2_2, two, t1, t2;
    iv_init(&R0); iv_init(&R1); iv_init(&c0); iv_init(&c1); iv_init(&c2);
    iv_init(&vR); iv_init(&pi2_2); iv_init(&two); iv_init(&t1); iv_init(&t2);
    iv_set_si(&two, 2); iv_sqr(&pi2_2, &ctx->pi_iv); iv_div(&pi2_2, &pi2_2, &two);

    for (int i = 0; i < n; i++) {
        if (i == 0) mpq_set(u_q, lo_q);
        else mpq_set(u_q, v_q);
        if (i + 1 == n) mpq_set(v_q, hi_q);
        else mpq_add(v_q, u_q, step_q);
        int tr = (mpq_cmp(v_q, q02) > 0) ? 1 : 0;
        iv_set_q(&R0, u_q); iv_set_q(&R1, v_q);
        s10_ehc(&c0, &c1, &c2, ctx, &R0, &R1, tr);
        iv_pow_ui(&t1, &R1, 4); iv_pow_ui(&t2, &R0, 4); iv_sub(&vR, &t1, &t2); iv_mul(&vR, &vR, &pi2_2);

        iv_t *dst = tr ? mo : mi;
        iv_sqr(&t1, &R0); iv_div(&t1, &c0, &t1); iv_mul(&t1, &vR, &t1); iv_add(&dst[0], &dst[0], &t1);
        iv_div(&t1, &c1, &R0); iv_mul(&t1, &vR, &t1); iv_add(&dst[1], &dst[1], &t1);
        iv_mul(&t1, &vR, &c2); iv_add(&dst[2], &dst[2], &t1);
    }
    for (int k = 0; k < 3; k++) { iv_up_point(&mi[k], &mi[k]); iv_up_point(&mo[k], &mo[k]); }

    iv_clear(&dum); iv_clear(&R0); iv_clear(&R1); iv_clear(&c0); iv_clear(&c1); iv_clear(&c2);
    iv_clear(&vR); iv_clear(&pi2_2); iv_clear(&two); iv_clear(&t1); iv_clear(&t2);
    mpq_clear(d15_q); mpq_clear(lo_q); mpq_clear(hi_q); mpq_clear(q02);
    mpq_clear(step_q); mpq_clear(u_q); mpq_clear(v_q); mpq_clear(qn);
}

static inline void s10_L1(iv_t *out, const s11_ctx_t *ctx, int m, const iv_t *dist) {
    iv_t r[401], ratio, lim3, T4, twoT, acc, g72, z0, z1, q0, dq, two, three, four, seven, nine, t1, t2;
    for (int i = 0; i <= 400; i++) iv_init(&r[i]);
    iv_init(&ratio); iv_init(&lim3); iv_init(&T4); iv_init(&twoT); iv_init(&acc); iv_init(&g72);
    iv_init(&z0); iv_init(&z1); iv_init(&q0); iv_init(&dq);
    iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&seven); iv_init(&nine);
    iv_init(&t1); iv_init(&t2);

    iv_set_str(&ratio, "1.02"); iv_set_si(&lim3, 3);
    iv_set_str(&T4, "0.08"); /* 4 * T_ = 0.08 */
    iv_set_str(&twoT, "0.04");
    iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4); iv_set_si(&seven, 7); iv_set_si(&nine, 9);
    iv_sqrt(&t1, &ctx->pi_iv); iv_set_frac_si(&t2, 15, 8); iv_mul(&g72, &t2, &t1);

    iv_set(&r[0], dist); iv_lo_point(&r[0], &r[0]);
    int cnt = 1;
    while (cnt < 400) {
        iv_mul(&t1, &r[cnt - 1], &ratio); iv_up_point(&t1, &t1);
        if (!mpfr_less_p(t1.hi, lim3.lo)) break;
        iv_set(&r[cnt++], &t1);
    }
    iv_set_si(&acc, 0);
    for (int i = 0; i < cnt - 1; i++) {
        iv_sqr(&z0, &r[i]);     iv_div(&z0, &z0, &T4);
        iv_sqr(&z1, &r[i + 1]); iv_div(&z1, &z1, &T4);
        s11_gam_norm(&q0, 3, &z0);
        iv_pow_frac_si(&t1, &z1, 7, 2);
        iv_neg(&t2, &z0); iv_exp(&t2, &t2);
        iv_mul(&t1, &t1, &t2); iv_mul(&t1, &two, &t1); iv_div(&dq, &t1, &g72);

        if (m) {
            iv_div(&t1, &r[i + 1], &r[i]); iv_log(&t1, &t1);
            iv_mul(&t2, &seven, &q0); iv_add(&t2, &t2, &dq); iv_mul(&t2, &four, &t2); iv_div(&t2, &t2, &nine);
            iv_div(&z0, &dq, &three); iv_add(&t2, &t2, &z0);
            iv_mul(&t1, &t1, &t2);
        } else {
            iv_sub(&t1, &r[i + 1], &r[i]); iv_mul(&t1, &t1, &q0); iv_mul(&t1, &t1, &ctx->g57);
        }
        iv_add(&acc, &acc, &t1);
    }
    s11_lat_sum(&t1, ctx, 7, &twoT, 0, 60, 0, m ? 0 : 1);
    iv_mul(&t1, &three, &t1); iv_sqrt(&t1, &t1);
    iv_set_str(&t2, "1e-6"); iv_add(&acc, &acc, &t2); iv_add(&acc, &acc, &t1);
    iv_up_point(out, &acc);

    for (int i = 0; i <= 400; i++) iv_clear(&r[i]);
    iv_clear(&ratio); iv_clear(&lim3); iv_clear(&T4); iv_clear(&twoT); iv_clear(&acc); iv_clear(&g72);
    iv_clear(&z0); iv_clear(&z1); iv_clear(&q0); iv_clear(&dq);
    iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&seven); iv_clear(&nine);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_zeta(iv_t best[3], const s11_ctx_t *ctx) {
    s11_zeta_t7(best, ctx);
}

#endif /* G2_STEP10_KERN_MPFR_H */
