#ifndef G2_STEP11_U2_CLOSE_MPFR_H
#define G2_STEP11_U2_CLOSE_MPFR_H

/*
 * Step 11 Outward-Rounded MPFR-192 Undifferentiated Field Fixed-Point Closures:
 *   1. U2_final on M at a = 1/300 -> certifies (FAR_FIELD, A_M, CI_FIELD, B2_M, U_CORE).
 *   2. xu_repaired on X = EH_1 x T^3_{1/2} at a = 1/300 -> certifies (A1_X, A_X, B_X).
 *
 * Includes zero-receipt collar supersolution checks check_h2 and check_b on all
 * cells of [1/20, 1/10], frozen-metric core remainders, C4b = 5812/1000, and
 * C4-repaired row_X = 27*pi/128.
 * NEVER compile with -ffast-math.
 */

#include "step11_u2_helpers_mpfr.h"

typedef struct {
    iv_t A1_M, A_M, Bin_M, B2_M, Uc_M;
    iv_t A1_X, A_X, B_X, Uc_X;
} s11_field_caps_t;

/* Verify -Lap h_2 - V h_2 > 0 on M ([0.05, 0.1] cells + [0.01, 0.05] EH) and on X ([0.01, 0.1] EH) */
static inline void s11_check_barriers_M_and_X(const s11_ctx_t *ctx) {
    iv_t Ri, R05, R04, R10, CH, xi, k, one, two, three, four, eight, c16, c36, c100, c200, c400, c1600, t1, t2, t3;
    iv_init(&Ri); iv_init(&R05); iv_init(&R04); iv_init(&R10); iv_init(&CH);
    iv_init(&xi); iv_init(&k); iv_init(&one); iv_init(&two); iv_init(&three);
    iv_init(&four); iv_init(&eight); iv_init(&c16); iv_init(&c36);
    iv_init(&c100); iv_init(&c200); iv_init(&c400); iv_init(&c1600);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&Ri, 1, 100); iv_set_frac_si(&R04, 1, 25);
    iv_set_frac_si(&R05, 1, 20); iv_set_frac_si(&R10, 1, 10);
    iv_set_frac_si(&CH, 1, 2);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&eight, 8); iv_set_si(&c16, 16); iv_set_si(&c36, 36);
    iv_set_si(&c100, 100); iv_set_si(&c200, 200); iv_set_si(&c400, 400); iv_set_si(&c1600, 1600);

    s11_eh_x(&xi, ctx, &Ri);
    iv_sub(&t1, &one, &xi); iv_set_str(&t2, "2.06"); iv_div(&k, &t2, &t1);

    /* 1. M collar cells on [0.05, 0.10]: check_h2 and check_b */
    mpq_t q10; mpq_init(q10); mpq_set_si(q10, 1, 10);
    for (int i = 0; i < S11_N_COLLAR_CELLS; i++) {
        const s11_flat_cell_t *fc = &ctx->flat_cells[i];
        if (mpq_cmp(fc->lo_q, q10) >= 0) continue;
        const s11_rel_cell_t *rc = &ctx->rel_cells[i];
        iv_t x0, x1, grad, hess, err, m, b_val;
        iv_init(&x0); iv_init(&x1); iv_init(&grad); iv_init(&hess); iv_init(&err); iv_init(&m); iv_init(&b_val);
        s11_eh_x(&x0, ctx, &fc->lo);
        s11_eh_x(&x1, ctx, &fc->hi);

        /* check_h2 on cell */
        iv_mul(&t1, &four, &k); iv_mul(&t1, &t1, &x0); iv_div(&t1, &t1, &fc->lo);
        iv_mul(&t2, &two, &CH); iv_mul(&t2, &t2, &fc->hi); iv_add(&grad, &t1, &t2);

        iv_mul(&t1, &c36, &k); iv_mul(&t1, &t1, &x0); iv_sqr(&t2, &fc->lo); iv_div(&t1, &t1, &t2);
        iv_mul(&t2, &four, &CH); iv_add(&hess, &t1, &t2);

        iv_set_str(&t1, "1.45"); iv_mul(&t1, &t1, &rc->c0_rel); iv_mul(&t1, &t1, &hess);
        iv_set_str(&t2, "5.8");  iv_mul(&t2, &t2, &rc->c1_rel); iv_mul(&t2, &t2, &grad);
        iv_add(&err, &t1, &t2);

        iv_mul(&t1, &three, &x0); iv_sub(&t1, &one, &t1);
        iv_mul(&t2, &eight, &k); iv_mul(&t2, &t2, &x1); iv_mul(&t1, &t2, &t1);
        iv_sqr(&t2, &fc->hi); iv_div(&m, &t1, &t2);
        iv_mul(&t1, &eight, &CH); iv_add(&m, &m, &t1);
        iv_sqr(&t1, &fc->lo); iv_mul(&t1, &CH, &t1); iv_sub(&t1, &one, &t1);
        iv_mul(&t1, &fc->vof, &t1); iv_sub(&m, &m, &t1); iv_sub(&m, &m, &err);
        iv_require(mpfr_sgn(m.lo) > 0, "check_h2 on M collar cell > 0");

        /* check_b on cell */
        iv_sqr(&t1, &fc->lo); iv_div(&t2, &one, &t1); iv_sub(&t2, &t2, &c100);
        iv_set_str(&t3, "0.01"); iv_sub(&t3, &t3, &t1); iv_mul(&t3, &c200, &t3);
        iv_add(&b_val, &t2, &t3);

        iv_pow_ui(&t1, &fc->lo, 4); iv_set_si(&t2, 13); iv_div(&t1, &t2, &t1); iv_add(&t1, &t1, &c1600);
        iv_set_str(&t2, "1.45"); iv_mul(&t2, &t2, &rc->c0_rel); iv_mul(&err, &t2, &t1);
        iv_pow_ui(&t1, &fc->lo, 3); iv_div(&t1, &two, &t1);
        iv_mul(&t2, &c400, &fc->hi); iv_add(&t1, &t1, &t2);
        iv_set_str(&t2, "5.8"); iv_mul(&t2, &t2, &rc->c1_rel); iv_mul(&t1, &t2, &t1);
        iv_add(&err, &err, &t1);

        iv_pow_ui(&t1, &fc->hi, 4); iv_div(&t1, &x1, &t1); iv_mul(&t1, &eight, &t1);
        iv_add(&m, &c1600, &t1);
        iv_mul(&t1, &fc->vof, &b_val); iv_sub(&m, &m, &t1); iv_sub(&m, &m, &err);
        iv_require(mpfr_sgn(m.lo) > 0, "check_b on M collar cell > 0");

        iv_clear(&x0); iv_clear(&x1); iv_clear(&grad); iv_clear(&hess); iv_clear(&err); iv_clear(&m); iv_clear(&b_val);
    }
    mpq_clear(q10);

    /* 2. Exact EH check_h2 on [Ri, 0.1] (covers both M's [Ri, 0.05] and X's [Ri, 0.1]) */
    for (int i = 0; i < 4000; i++) {
        iv_t R_lo, R_hi, R, x, m, p1;
        iv_init(&R_lo); iv_init(&R_hi); iv_init(&R); iv_init(&x); iv_init(&m); iv_init(&p1);
        iv_sub(&t1, &R10, &Ri);
        iv_set_frac_si(&t2, i, 4000);     iv_mul(&R_lo, &t1, &t2); iv_add(&R_lo, &Ri, &R_lo);
        iv_set_frac_si(&t2, i + 1, 4000); iv_mul(&R_hi, &t1, &t2); iv_add(&R_hi, &Ri, &R_hi);
        s11_iv_from_d_interval(&R, &R_lo, &R_hi);
        s11_eh_x(&x, ctx, &R);

        iv_mul(&t1, &three, &x); iv_sub(&t1, &one, &t1); iv_mul(&t1, &eight, &t1); iv_mul(&t1, &k, &t1);
        iv_mul(&t2, &k, &x); iv_sub(&t2, &one, &t2); iv_mul(&t2, &c16, &t2);
        iv_sub(&p1, &t1, &t2);
        iv_require(mpfr_sgn(p1.lo) > 0, "check_h2 EH 8k(1-3x)-16(1-kx) > 0");

        iv_sqr(&t1, &R); iv_div(&t2, &x, &t1); iv_mul(&m, &t2, &p1);
        iv_mul(&t3, &eight, &CH); iv_add(&m, &m, &t3);
        iv_mul(&t3, &c16, &x); iv_mul(&t3, &t3, &CH); iv_add(&m, &m, &t3);
        iv_require(mpfr_sgn(m.lo) > 0, "check_h2 EH total > 0");
        iv_clear(&R_lo); iv_clear(&R_hi); iv_clear(&R); iv_clear(&x); iv_clear(&m); iv_clear(&p1);
    }

    /* 3. Exact EH check_b on [0.04, 0.1] (covers both M's [0.04, 0.05] and X's [0.04, 0.1]) */
    for (int i = 0; i < 1000; i++) {
        iv_t R_lo, R_hi, R, R2, R4, x, b_val, m;
        iv_init(&R_lo); iv_init(&R_hi); iv_init(&R); iv_init(&R2); iv_init(&R4);
        iv_init(&x); iv_init(&b_val); iv_init(&m);
        iv_sub(&t1, &R10, &R04);
        iv_set_frac_si(&t2, i, 1000);     iv_mul(&R_lo, &t1, &t2); iv_add(&R_lo, &R04, &R_lo);
        iv_set_frac_si(&t2, i + 1, 1000); iv_mul(&R_hi, &t1, &t2); iv_add(&R_hi, &R04, &R_hi);
        s11_iv_from_d_interval(&R, &R_lo, &R_hi);
        iv_sqr(&R2, &R); iv_sqr(&R4, &R2);
        s11_eh_x(&x, ctx, &R);

        iv_div(&t1, &one, &R2); iv_sub(&t1, &t1, &c100);
        iv_set_str(&t2, "0.01"); iv_sub(&t2, &t2, &R2); iv_mul(&t2, &c200, &t2);
        iv_add(&b_val, &t1, &t2);

        iv_div(&t1, &x, &R4); iv_mul(&t1, &eight, &t1); iv_add(&m, &c1600, &t1);
        iv_div(&t1, &x, &R2); iv_mul(&t1, &c16, &t1); iv_mul(&t1, &t1, &b_val);
        iv_sub(&m, &m, &t1);
        iv_require(mpfr_sgn(m.lo) > 0, "check_b EH > 0");
        iv_clear(&R_lo); iv_clear(&R_hi); iv_clear(&R); iv_clear(&R2); iv_clear(&R4);
        iv_clear(&x); iv_clear(&b_val); iv_clear(&m);
    }

    iv_clear(&Ri); iv_clear(&R05); iv_clear(&R04); iv_clear(&R10); iv_clear(&CH);
    iv_clear(&xi); iv_clear(&k); iv_clear(&one); iv_clear(&two); iv_clear(&three);
    iv_clear(&four); iv_clear(&eight); iv_clear(&c16); iv_clear(&c36);
    iv_clear(&c100); iv_clear(&c200); iv_clear(&c400); iv_clear(&c1600);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s11_Kloc_common(iv_t *out, const s11_ctx_t *ctx, int on_M) {
    static const char *th_tab[5] = {"0.62", "0.66", "0.7", "0.74", "0.78"};
    static const char *l_tab[4]  = {"0.18", "0.2", "0.22", "0.24"};
    iv_t Ri, R10, CH, x, ka, hm, fac, ht, c7c, best, one, two, three, four, seven, c10, c12;
    iv_t t1, t2, t3;
    iv_init(&Ri); iv_init(&R10); iv_init(&CH); iv_init(&x); iv_init(&ka); iv_init(&hm);
    iv_init(&fac); iv_init(&ht); iv_init(&c7c); iv_init(&best);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&seven);
    iv_init(&c10); iv_init(&c12); iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&Ri, 1, 100); iv_set_frac_si(&R10, 1, 10); iv_set_frac_si(&CH, 1, 2);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&seven, 7); iv_set_si(&c10, 10); iv_set_si(&c12, 12);

    s11_eh_x(&x, ctx, &Ri);
    iv_sub(&t1, &one, &x); iv_set_str(&t2, "2.06"); iv_div(&ka, &t2, &t1);
    iv_mul(&t2, &ka, &x); iv_sub(&hm, &one, &t2);
    iv_sqr(&t2, &Ri); iv_mul(&t2, &CH, &t2); iv_sub(&hm, &hm, &t2);
    iv_sqrt(&t1, &t1); iv_mul(&t1, &hm, &t1);
    iv_set_str(&t2, "1.0003"); iv_div(&fac, &t2, &t1);

    s11_eh_x(&t1, ctx, &R10); iv_mul(&t1, &ka, &t1); iv_sub(&ht, &one, &t1);
    iv_set_str(&t1, "0.01"); iv_mul(&t1, &CH, &t1); iv_sub(&ht, &ht, &t1);
    iv_pow_frac_si(&t1, &ctx->om7, 1, 7); iv_mul(&c7c, &seven, &t1);

    int have_best = 0;
    for (int ti = 0; ti < 5; ti++) {
        for (int li = 0; li < 4; li++) {
            iv_t th, l, j1, mp, J1, J2, cross, met, mu2, mu, rat, p, m_vol, k_val;
            iv_init(&th); iv_init(&l); iv_init(&j1); iv_init(&mp); iv_init(&J1); iv_init(&J2);
            iv_init(&cross); iv_init(&met); iv_init(&mu2); iv_init(&mu); iv_init(&rat);
            iv_init(&p); iv_init(&m_vol); iv_init(&k_val);

            iv_set_str(&th, th_tab[ti]); iv_set_str(&l, l_tab[li]);
            iv_set_str(&t1, "3.83171"); iv_mul(&j1, &t1, &th);
            iv_mul(&mp, &c10, &j1);
            s11_bessel_j(&J1, 1, &j1);
            s11_bessel_j(&J2, 2, &j1);
            iv_require(mpfr_sgn(J1.lo) > 0, "Kloc J1 > 0");

            iv_mul(&t1, &four, &CH); iv_mul(&t1, &t1, &j1); iv_mul(&t1, &t1, &J2);
            iv_div(&t1, &t1, &J1); iv_div(&cross, &t1, &ht);

            if (on_M) {
                iv_div(&t1, &J2, &J1); iv_mul(&t1, &mp, &t1); iv_sqr(&t1, &t1);
                iv_sqr(&t2, &mp); iv_add(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
                iv_set_str(&t3, "5.8"); iv_mul(&t3, &t3, &ctx->S1_rel); iv_mul(&met, &t3, &t1);

                iv_set_str(&t1, "0.5"); iv_mul(&t1, &t1, &j1); iv_div(&t1, &t1, &J1);
                iv_mul(&t1, &t1, &t2); iv_mul(&t1, &c12, &t1);
                iv_set_str(&t2, "1.45"); iv_mul(&t2, &t2, &ctx->S0_rel); iv_mul(&t1, &t2, &t1);
                iv_add(&met, &met, &t1);

                iv_set_str(&t1, "0.2"); iv_mul(&t1, &t3, &t1); iv_add(&met, &met, &t1);
            } else {
                iv_set_si(&met, 0);
            }

            iv_sqr(&mu2, &mp); iv_sub(&mu2, &mu2, &cross); iv_sub(&mu2, &mu2, &met); iv_sub(&mu2, &mu2, &one);
            iv_require(mpfr_sgn(mu2.lo) > 0, "Kloc mu2 > 0");
            iv_set_str(&t1, "0.999"); iv_mul(&t1, &mu2, &t1); iv_sqrt(&mu, &t1);

            iv_div(&t1, &J1, &j1); iv_mul(&t1, &t1, &ht);
            iv_set_str(&t2, "0.5"); iv_div(&rat, &t2, &t1);
            iv_set_str(&t1, "1.001"); iv_mul(&rat, &rat, &t1);

            iv_mul(&t1, &mu, &l); s11_sinh(&t2, &t1); iv_div(&t1, &t1, &t2);
            iv_mul(&p, &rat, &t1);

            if (mpfr_less_p(p.hi, one.lo)) {
                iv_pow_ui(&t1, &R10, 4); iv_pow_ui(&t2, &Ri, 4); iv_sub(&t1, &t1, &t2);
                iv_sqr(&t2, &ctx->pi_iv); iv_mul(&t1, &t1, &t2); iv_div(&t1, &t1, &two);
                iv_pow_ui(&t2, &l, 3); iv_mul(&t2, &t2, &ctx->pi_iv);
                iv_mul(&t2, &four, &t2); iv_div(&t2, &t2, &three);
                iv_mul(&m_vol, &t1, &t2);

                iv_pow_frac_si(&t1, &m_vol, 1, 7);
                iv_div(&t2, &seven, &c7c); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, &fac);
                iv_sub(&t2, &one, &p); iv_div(&k_val, &t1, &t2);
                iv_up_point(&k_val, &k_val);
                if (!have_best || mpfr_less_p(k_val.hi, best.hi)) {
                    iv_set(&best, &k_val);
                    have_best = 1;
                }
            }

            iv_clear(&th); iv_clear(&l); iv_clear(&j1); iv_clear(&mp); iv_clear(&J1); iv_clear(&J2);
            iv_clear(&cross); iv_clear(&met); iv_clear(&mu2); iv_clear(&mu); iv_clear(&rat);
            iv_clear(&p); iv_clear(&m_vol); iv_clear(&k_val);
        }
    }
    iv_require(have_best, "Kloc found admissible (theta, l)");
    iv_set(out, &best);

    iv_clear(&Ri); iv_clear(&R10); iv_clear(&CH); iv_clear(&x); iv_clear(&ka); iv_clear(&hm);
    iv_clear(&fac); iv_clear(&ht); iv_clear(&c7c); iv_clear(&best);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&seven);
    iv_clear(&c10); iv_clear(&c12); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s11_s1tot_M(iv_t *out, const s11_ctx_t *ctx, const char *lo_str) {
    mpq_t lo_q; mpq_init(lo_q); mpq_set_exact_str(lo_q, lo_str);
    iv_t lo, r_eff, se, cur, best;
    iv_init(&lo); iv_init(&r_eff); iv_init(&se); iv_init(&cur); iv_init(&best);
    iv_set_q(&lo, lo_q);
    iv_set_si(&best, 0);
    for (int i = 0; i < S11_N_CAPS_CELLS; i++) {
        const s11_rel_cell_t *rc = &ctx->rel_cells[i];
        if (mpq_cmp(rc->hi_q, lo_q) > 0) {
            iv_max(&r_eff, &rc->lo, &lo);
            s11_sE(&se, ctx, &r_eff);
            iv_add(&cur, &se, &rc->c1_rel);
            iv_max(&best, &best, &cur);
        }
    }
    mpq_clear(lo_q);
    iv_up_point(out, &best);
    iv_clear(&lo); iv_clear(&r_eff); iv_clear(&se); iv_clear(&cur); iv_clear(&best);
}

static inline void s11_s1L_M(iv_t *out, const s11_ctx_t *ctx, const char *top_str) {
    mpq_t top_q; mpq_init(top_q); mpq_set_exact_str(top_q, top_str);
    iv_t top, hi_eff, acc, pi2_32, t1, t2;
    iv_init(&top); iv_init(&hi_eff); iv_init(&acc); iv_init(&pi2_32); iv_init(&t1); iv_init(&t2);
    iv_set_q(&top, top_q); iv_set_si(&acc, 0);
    iv_sqr(&pi2_32, &ctx->pi_iv); iv_set_si(&t1, 32); iv_div(&pi2_32, &pi2_32, &t1);
    for (int i = 0; i < S11_N_CAPS_CELLS; i++) {
        const s11_rel_cell_t *rc = &ctx->rel_cells[i];
        if (mpq_cmp(rc->lo_q, top_q) < 0) {
            iv_min(&hi_eff, &rc->hi, &top);
            iv_pow_ui(&t1, &hi_eff, 4); iv_pow_ui(&t2, &rc->lo, 4);
            iv_sub(&t1, &t1, &t2); iv_mul(&t1, &t1, &pi2_32);
            iv_sqr(&t2, &rc->c1_rel); iv_mul(&t1, &t1, &t2);
            iv_add(&acc, &acc, &t1);
        }
    }
    mpq_clear(top_q);
    iv_sqrt(out, &acc);
    iv_up_point(out, out);
    iv_clear(&top); iv_clear(&hi_eff); iv_clear(&acc); iv_clear(&pi2_32); iv_clear(&t1); iv_clear(&t2);
}

/* Core rms Bq[q0, q1] on M (on_M=1) or X (on_M=0) */
static inline void s11_eval_Bq(
    iv_t *Bq_out, const s11_ctx_t *ctx, const s11_ucert_t *u,
    const char *q0_s, const char *q1_s, const iv_t *tor_q0,
    const iv_t *A1, const iv_t *A, const iv_t *Lx, const iv_t *Lgx, int on_M
) {
    iv_t q0, q1, qa, Rq, hh, Rb, g, m0, ex, F0, sqF0, Ph, Qs, Ss, b2;
    iv_t near_r, al, j_val, far_r, rad, z00, per, one, two, four, five, eight, pi2, t1, t2, t3;
    iv_init(&q0); iv_init(&q1); iv_init(&qa); iv_init(&Rq); iv_init(&hh); iv_init(&Rb);
    iv_init(&g); iv_init(&m0); iv_init(&ex); iv_init(&F0); iv_init(&sqF0);
    iv_init(&Ph); iv_init(&Qs); iv_init(&Ss); iv_init(&b2);
    iv_init(&near_r); iv_init(&al); iv_init(&j_val); iv_init(&far_r); iv_init(&rad);
    iv_init(&z00); iv_init(&per);
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&five); iv_init(&eight); iv_init(&pi2);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4); iv_set_si(&five, 5); iv_set_si(&eight, 8);
    iv_sqr(&pi2, &ctx->pi_iv);
    iv_set_str(&q0, q0_s); iv_set_str(&q1, q1_s); iv_set_str(&Rb, "0.15");
    iv_div(&g, &one, &ctx->sq2);
    iv_set_str(&m0, on_M ? "1.0002" : "1");
    iv_mul(&qa, &ctx->a, &q0);
    iv_mul(&Rq, &ctx->a, &q1);
    s11_hq(&hh, ctx, &q0);

    /* ex = 2*(Rq/Rb)^2 + 24*q0^-4*M1/Rb^2 */
    iv_div(&t1, &Rq, &Rb); iv_sqr(&t1, &t1); iv_mul(&ex, &two, &t1);
    iv_pow_ui(&t1, &q0, 4); iv_sqr(&t2, &Rb); iv_mul(&t1, &t1, &t2);
    iv_set_si(&t2, 24); iv_mul(&t2, &t2, &u->M1); iv_div(&t1, &t2, &t1);
    iv_add(&ex, &ex, &t1);

    iv_pow_ui(&t1, &q0, 4); iv_div(&t1, &one, &t1); iv_sub(&F0, &one, &t1); iv_sqrt(&sqF0, &F0);
    s11_near_const(&Ph, &Qs, &Ss, &b2, q0_s, q1_s);

    /* near_r = g*Rq*((4/0.3)*Ph + 0.15*Qs*Ph + 0.15*Ss + b2*(0.2 + 0.1125/q0)) / sqrt(F0) */
    iv_set_str(&t1, "0.3"); iv_div(&t1, &four, &t1); iv_mul(&near_r, &t1, &Ph);
    iv_mul(&t1, &Rb, &Qs); iv_mul(&t1, &t1, &Ph); iv_add(&near_r, &near_r, &t1);
    iv_mul(&t1, &Rb, &Ss); iv_add(&near_r, &near_r, &t1);
    iv_set_str(&t1, "0.1125"); iv_div(&t1, &t1, &q0);
    iv_set_str(&t2, "0.2"); iv_add(&t1, &t2, &t1); iv_mul(&t1, &b2, &t1);
    iv_add(&near_r, &near_r, &t1);
    iv_mul(&near_r, &near_r, &g); iv_mul(&near_r, &near_r, &Rq); iv_div(&near_r, &near_r, &sqF0);

    /* al = g * ((Rb - 2*qa)/5 + 0.1125*a) */
    iv_mul(&t1, &two, &qa); iv_sub(&t1, &Rb, &t1); iv_div(&t1, &t1, &five);
    iv_set_str(&t2, "0.1125"); iv_mul(&t2, &t2, &ctx->a); iv_add(&t1, &t1, &t2);
    iv_mul(&al, &g, &t1);

    /* j = 0.9251 * CR / F0 / 24 */
    iv_set_str(&t1, "0.9251"); iv_mul(&t1, &t1, &u->CR_bessel); iv_div(&t1, &t1, &F0);
    iv_set_si(&t2, 24); iv_div(&j_val, &t1, &t2);

    /* far_r = al * (4 * q0^-4 / F0 * (1 + j/2) + j) */
    iv_div(&t1, &j_val, &two); iv_add(&t1, &one, &t1);
    iv_pow_ui(&t2, &q0, 4); iv_mul(&t2, &t2, &F0); iv_div(&t2, &four, &t2);
    iv_mul(&t1, &t2, &t1); iv_add(&t1, &t1, &j_val); iv_mul(&far_r, &al, &t1);

    /* rad = 2*(near_r + far_r) + 2*ex*g*Rb/5*1.02 */
    iv_add(&rad, &near_r, &far_r); iv_mul(&rad, &two, &rad);
    iv_mul(&t1, &two, &ex); iv_mul(&t1, &t1, &g); iv_mul(&t1, &t1, &Rb); iv_div(&t1, &t1, &five);
    iv_set_str(&t2, "1.02"); iv_mul(&t1, &t1, &t2); iv_add(&rad, &rad, &t1);

    iv_mul(&t1, &ex, A1); iv_add(&z00, tor_q0, &rad); iv_add(&z00, &z00, &t1); iv_mul(&z00, &m0, &z00);

    iv_t r10, kd10, hr10;
    iv_init(&r10); iv_init(&kd10); iv_init(&hr10);
    iv_set_frac_si(&r10, 1, 10);
    s11_KD(&kd10, ctx, &r10);
    s11_hp(&hr10, ctx, &r10);
    iv_mul(&per, &hh, &kd10);
    iv_div(&t1, &hh, &hr10); iv_mul(&t1, &t1, A1); iv_add(&per, &per, &t1);
    iv_mul(&per, &per, &m0);

    if (on_M) {
        /* Collar corrections col ((0,0) sector) and cp (without (0,0) sector) using certified S0_rel, S1_rel */
        iv_t x0, G_c, S2, r04, r05, e1, co, Q1, Q2, Q3, col, cp, Eh, Eh5, s1L15, s1L10, Vc15, Vc10;
        iv_init(&x0); iv_init(&G_c); iv_init(&S2); iv_init(&r04); iv_init(&r05); iv_init(&e1);
        iv_init(&co); iv_init(&Q1); iv_init(&Q2); iv_init(&Q3); iv_init(&col); iv_init(&cp);
        iv_init(&Eh); iv_init(&Eh5); iv_init(&s1L15); iv_init(&s1L10); iv_init(&Vc15); iv_init(&Vc10);

        iv_set_frac_si(&r04, 1, 25); iv_set_frac_si(&r05, 1, 20); iv_set_str(&e1, "1.002");
        iv_pow_ui(&x0, &q0, 4); iv_div(&x0, &one, &x0);
        /* Exact (0,0)-sector ODE resolvent bound: G_c = a^2 * ((q1^6 - 3*q1^2 + 2)/24 + 1/(8*q1^2)) */
        {
            iv_t q1v, q1_2, q1_6, c24, c3;
            iv_init(&q1v); iv_init(&q1_2); iv_init(&q1_6); iv_init(&c24); iv_init(&c3);
            iv_set_str(&q1v, q1_s); iv_sqr(&q1_2, &q1v); iv_pow_ui(&q1_6, &q1_2, 3);
            iv_set_si(&c24, 24); iv_set_si(&c3, 3);
            iv_mul(&t2, &c3, &q1_2); iv_sub(&t2, &q1_6, &t2); iv_add(&t2, &t2, &two); iv_div(&t2, &t2, &c24);
            iv_mul(&t3, &eight, &q1_2); iv_div(&t3, &one, &t3); iv_add(&t2, &t2, &t3);
            iv_sqr(&t1, &ctx->a); iv_mul(&G_c, &t1, &t2);
            iv_clear(&q1v); iv_clear(&q1_2); iv_clear(&q1_6); iv_clear(&c24); iv_clear(&c3);
        }
        iv_set_si(&S2, 0);

        for (int n2 = 1; n2 < 1000; n2++) {
            int c3 = ctx->R3_cnt[n2];
            if (!c3) continue;
            iv_t k_w, th; iv_init(&k_w); iv_init(&th);
            iv_set_si(&t1, n2); iv_sqrt(&t1, &t1); iv_mul(&k_w, &four, &ctx->pi_iv); iv_mul(&k_w, &k_w, &t1);
            iv_sqr(&t1, &qa); iv_set_si(&t2, 25); iv_div(&t1, &t2, &t1);
            iv_sqr(&t2, &k_w); iv_mul(&t3, &four, &t2); iv_add(&t1, &t1, &t3); iv_sqrt(&t1, &t1);
            iv_div(&t3, &five, &qa); iv_sub(&t1, &t1, &t3); iv_div(&th, &t1, &two);

            iv_div(&t1, &one, &t2); iv_add(&t1, &t1, &G_c); iv_sqr(&t1, &t1);
            iv_sub(&t2, &r04, &Rq); iv_mul(&t2, &two, &t2); iv_mul(&t2, &th, &t2);
            iv_neg(&t2, &t2); iv_exp(&t2, &t2);
            iv_mul(&t1, &t1, &t2); iv_set_si(&t2, c3); iv_mul(&t1, &t2, &t1);
            iv_add(&S2, &S2, &t1);
            iv_clear(&k_w); iv_clear(&th);
        }
        iv_set_str(&t1, "2e-6"); iv_add(&S2, &S2, &t1);
        iv_mul(&t1, &four, &x0); iv_div(&t1, &t1, &pi2); iv_sqr(&t1, &t1);
        iv_mul(&t2, &eight, &pi2); iv_mul(&co, &t2, &t1); iv_mul(&co, &co, &S2);

        iv_pow_ui(&t1, &r04, 4); iv_div(&t1, &one, &t1);
        iv_pow_ui(&t2, &r05, 4); iv_div(&t2, &one, &t2);
        iv_sub(&t3, &t1, &t2); iv_div(&t3, &t3, &four);
        iv_set_si(&t1, 10000); iv_mul(&t3, &t1, &t3); iv_mul(&t3, &co, &t3); iv_sqrt(&Q2, &t3);
        iv_div(&t2, &t2, &four); iv_mul(&t2, &co, &t2); iv_sqrt(&Q1, &t2);
        iv_div(&t1, &eight, &r05); iv_mul(&t1, &t1, &Q1); iv_add(&Q3, &Q2, &t1);

        s11_s1L_M(&s1L15, ctx, "3/20");
        s11_s1L_M(&s1L10, ctx, "1/10");
        iv_set_si(&t3, 32);
        iv_pow_ui(&t1, &Rb, 4); iv_mul(&t1, &pi2, &t1); iv_div(&t1, &t1, &t3); iv_sqrt(&Vc15, &t1);
        iv_pow_ui(&t1, &r10, 4); iv_mul(&t1, &pi2, &t1); iv_div(&t1, &t1, &t3); iv_sqrt(&Vc10, &t1);

        /* col */
        iv_mul(&col, &ctx->C3, &ctx->S0_rel); iv_mul(&col, &col, &Q2); iv_mul(&col, &col, Lx);
        iv_mul(&t1, &ctx->C4a, &ctx->S1_rel); iv_mul(&t1, &t1, &Q1);
        iv_mul(&t2, &ctx->C4b, &ctx->S0_rel); iv_mul(&t2, &t2, &Q3); iv_add(&t1, &t1, &t2);
        iv_add(&t2, Lx, &Vc15); iv_mul(&t1, &t2, &t1); iv_add(&col, &col, &t1);
        iv_mul(&t1, &ctx->C4a, &s1L15); iv_mul(&t1, &t1, A); iv_mul(&t1, &t1, &Q2); iv_add(&col, &col, &t1);
        iv_mul(&t1, &ctx->C4b, &ctx->S0_rel); iv_mul(&t1, &t1, Lgx); iv_mul(&t1, &t1, &Q2); iv_add(&col, &col, &t1);
        iv_set_si(&t1, 7); iv_mul(&t1, &t1, &ctx->S0_rel); iv_mul(&t1, &t1, &Vc15); iv_mul(&t1, &t1, &Q2);
        iv_add(&col, &col, &t1); iv_mul(&col, &e1, &col);
        iv_add(&z00, &z00, &col);

        /* Eh, Eh5, cp */
        iv_set_si(&Eh, 0); iv_set_si(&Eh5, 0);
        for (int n2 = 0; n2 < 900; n2++) {
            int c3 = (n2 == 0) ? 1 : ctx->R3_cnt[n2];
            if (!c3) continue;
            iv_t k_w; iv_init(&k_w);
            iv_set_si(&t1, n2); iv_sqrt(&t1, &t1); iv_mul(&k_w, &four, &ctx->pi_iv); iv_mul(&k_w, &k_w, &t1);
            iv_set_str(&t2, "1.92"); iv_div(&k_w, &k_w, &t2);
            iv_sub(&t1, &r04, &Rq); iv_mul(&t1, &two, &t1); iv_mul(&t1, &k_w, &t1); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
            iv_set_si(&t2, 4L * c3); iv_mul(&t1, &t2, &t1); iv_add(&Eh, &Eh, &t1);

            iv_sub(&t1, &r05, &Rq); iv_mul(&t1, &two, &t1); iv_mul(&t1, &k_w, &t1); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
            iv_mul(&t1, &t2, &t1); iv_add(&Eh5, &Eh5, &t1);
            iv_clear(&k_w);
        }
        iv_add(&Eh, &Eh, &five); iv_add(&Eh5, &Eh5, &one);

        iv_t gm04, gm05, hs, P1, P2, P3, c100;
        iv_init(&gm04); iv_init(&gm05); iv_init(&hs); iv_init(&P1); iv_init(&P2); iv_init(&P3); iv_init(&c100);
        iv_set_si(&c100, 100);
        iv_sqr(&t1, &r04); iv_div(&t1, &one, &t1); iv_sub(&t1, &t1, &c100);
        iv_mul(&t2, &two, &pi2); iv_div(&t1, &t1, &t2); iv_set_str(&t3, "1.01"); iv_mul(&gm04, &t1, &t3);
        iv_sqr(&t1, &r05); iv_div(&t1, &one, &t1); iv_sub(&t1, &t1, &c100);
        iv_div(&t1, &t1, &t2); iv_mul(&gm05, &t1, &t3);

        s11_hp(&t1, ctx, &r04); iv_mul(&hs, &hh, &t1);
        iv_set_str(&t1, "0.045"); iv_pow_ui(&t1, &t1, 3);
        iv_set_str(&t2, "100"); /* 1e4 * 0.01 = 100 */
        iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &pi2);
        iv_set_str(&t2, "1.03"); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &eight);
        iv_sqr(&t2, &gm04); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &Eh);
        iv_sqrt(&P2, &t1); iv_mul(&P2, &P2, &hs);

        iv_pow_ui(&t1, &r05, 4); iv_mul(&t1, &t1, &eight); iv_mul(&t1, &t1, &pi2);
        iv_sqr(&t2, &gm05); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &Eh5);
        iv_sqrt(&P1, &t1); iv_mul(&P1, &P1, &hs);
        /* Covariant-vs-flat gradient on [0.05, 0.10]: k_EH^3 * P2 + 2 * k_EH^5 * (23*x5/(r05*(1-x5))) * P1 */
        {
            iv_t x5, f5, k_eh5, k3, k5, g_eh;
            iv_init(&x5); iv_init(&f5); iv_init(&k_eh5); iv_init(&k3); iv_init(&k5); iv_init(&g_eh);
            s11_eh_x(&x5, ctx, &r05); iv_sub(&f5, &one, &x5);
            iv_pow_frac_si(&k_eh5, &f5, -1, 4);
            iv_pow_ui(&k3, &k_eh5, 3); iv_pow_ui(&k5, &k_eh5, 5);
            iv_set_si(&t1, 46); iv_mul(&t1, &t1, &x5);
            iv_mul(&t2, &r05, &f5); iv_div(&g_eh, &t1, &t2);
            iv_mul(&t1, &k3, &P2);
            iv_mul(&t2, &k5, &g_eh); iv_mul(&t2, &t2, &P1);
            iv_add(&P3, &t1, &t2);
            iv_clear(&x5); iv_clear(&f5); iv_clear(&k_eh5); iv_clear(&k3); iv_clear(&k5); iv_clear(&g_eh);
        }

        iv_mul(&cp, &ctx->C3, &ctx->S0_rel); iv_mul(&cp, &cp, &P2); iv_mul(&cp, &cp, Lx);
        iv_mul(&t1, &ctx->C4a, &ctx->S1_rel); iv_mul(&t1, &t1, &P1);
        iv_mul(&t2, &ctx->C4b, &ctx->S0_rel); iv_mul(&t2, &t2, &P3); iv_add(&t1, &t1, &t2);
        iv_add(&t2, Lx, &Vc10); iv_mul(&t1, &t2, &t1); iv_add(&cp, &cp, &t1);
        iv_mul(&t1, &ctx->C4a, &s1L10); iv_mul(&t1, &t1, A); iv_mul(&t1, &t1, &P2); iv_add(&cp, &cp, &t1);
        iv_mul(&t1, &ctx->C4b, &ctx->S0_rel); iv_mul(&t1, &t1, Lgx); iv_mul(&t1, &t1, &P2); iv_add(&cp, &cp, &t1);
        iv_set_si(&t1, 7); iv_mul(&t1, &t1, &ctx->S0_rel); iv_mul(&t1, &t1, &Vc10); iv_mul(&t1, &t1, &P2);
        iv_add(&cp, &cp, &t1); iv_mul(&cp, &e1, &cp);
        iv_add(&per, &per, &cp);

        iv_clear(&gm04); iv_clear(&gm05); iv_clear(&hs); iv_clear(&P1); iv_clear(&P2); iv_clear(&P3); iv_clear(&c100);
        iv_clear(&x0); iv_clear(&G_c); iv_clear(&S2); iv_clear(&r04); iv_clear(&r05); iv_clear(&e1);
        iv_clear(&co); iv_clear(&Q1); iv_clear(&Q2); iv_clear(&Q3); iv_clear(&col); iv_clear(&cp);
        iv_clear(&Eh); iv_clear(&Eh5); iv_clear(&s1L15); iv_clear(&s1L10); iv_clear(&Vc15); iv_clear(&Vc10);
    }

    iv_sqr(&t1, &per); iv_sqr(&t2, &z00); iv_add(&t1, &t1, &t2); iv_sqrt(Bq_out, &t1);
    iv_up_point(Bq_out, Bq_out);

    iv_clear(&r10); iv_clear(&kd10); iv_clear(&hr10);
    iv_clear(&q0); iv_clear(&q1); iv_clear(&qa); iv_clear(&Rq); iv_clear(&hh); iv_clear(&Rb);
    iv_clear(&g); iv_clear(&m0); iv_clear(&ex); iv_clear(&F0); iv_clear(&sqF0);
    iv_clear(&Ph); iv_clear(&Qs); iv_clear(&Ss); iv_clear(&b2);
    iv_clear(&near_r); iv_clear(&al); iv_clear(&j_val); iv_clear(&far_r); iv_clear(&rad);
    iv_clear(&z00); iv_clear(&per);
    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&five); iv_clear(&eight); iv_clear(&pi2);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

/* One iteration of U2_final on M: maps (A1, A, Bin, B2, Uc) -> (A1n, An, Binn, B2n, Ucn) */
static inline void s11_terms_M(
    iv_t out[5], const s11_ctx_t *ctx, const s11_ucert_t *u,
    const iv_t in[5], const iv_t *KL_M, const iv_t *PO, const iv_t *C1_po
) {
    const iv_t *A1 = &in[0], *A = &in[1], *Uc = &in[4];
    iv_t r05, r064, r07, r10, rn, cq, cO, cn, sO, sn, N1, N2, N3, Vz, Z1, Z3;
    iv_t Lu, cap2, Vc, Lg, T3f, T4f, T2f, p, ro, rc, N_nr, w, Q, Qz, near_t;
    iv_t rst, EH, t1_c, sf, mn, ro_, crem3, A1n, e1, one, two, three, five, seven, eight, pi2, t1, t2, t3;
    iv_init(&r05); iv_init(&r064); iv_init(&r07); iv_init(&r10); iv_init(&rn);
    iv_init(&cq); iv_init(&cO); iv_init(&cn); iv_init(&sO); iv_init(&sn);
    iv_init(&N1); iv_init(&N2); iv_init(&N3); iv_init(&Vz); iv_init(&Z1); iv_init(&Z3);
    iv_init(&Lu); iv_init(&cap2); iv_init(&Vc); iv_init(&Lg);
    iv_init(&T3f); iv_init(&T4f); iv_init(&T2f);
    iv_init(&p); iv_init(&ro); iv_init(&rc); iv_init(&N_nr); iv_init(&w);
    iv_init(&Q); iv_init(&Qz); iv_init(&near_t);
    iv_init(&rst); iv_init(&EH); iv_init(&t1_c); iv_init(&sf); iv_init(&mn); iv_init(&ro_);
    iv_init(&crem3); iv_init(&A1n); iv_init(&e1);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&five); iv_init(&seven); iv_init(&eight);
    iv_init(&pi2); iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&five, 5);
    iv_set_si(&seven, 7); iv_set_si(&eight, 8); iv_sqr(&pi2, &ctx->pi_iv);
    iv_set_frac_si(&r05, 1, 20); iv_set_str(&r064, "0.064"); iv_set_str(&r07, "0.07");
    iv_set_frac_si(&r10, 1, 10); iv_set_str(&rn, "0.036"); iv_set_str(&e1, "1.002");

    s11_c0E(&cq, ctx, &r10); iv_add(&cq, &cq, &ctx->S0_rel);
    s11_c0E(&cO, ctx, &r05); iv_add(&cO, &cO, &ctx->S0_rel); iv_add(&cO, &cO, &cq);
    s11_c0E(&cn, ctx, &r064); iv_add(&cn, &cn, &ctx->S0_rel); iv_add(&cn, &cn, &cq);
    s11_s1tot_M(&sO, ctx, "1/20");
    s11_s1tot_M(&sn, ctx, "16/250");

    iv_t sqV7, z_t7[3]; iv_init(&sqV7); iv_sqrt(&sqV7, &ctx->V7);
    for (int zi = 0; zi < 3; zi++) iv_init(&z_t7[zi]);
    s11_zeta_t7(z_t7, ctx);
    iv_pow_ui(&t1, &rn, 5); iv_mul(&t1, &t1, &five); iv_mul(&t1, &t1, &ctx->S6);
    iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1); /* gG2 */
    iv_mul(&t2, &z_t7[1], &sqV7);
    iv_add(&N2, &t1, &t2);
    iv_mul(&t3, &ctx->g57, &t1); iv_add(&N1, &t3, &t2);

    iv_pow_ui(&t1, &rn, 3); iv_mul(&t1, &t1, &three); iv_mul(&t1, &t1, &ctx->S6);
    iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &five);
    iv_mul(&t2, &z_t7[0], &sqV7); iv_add(&N3, &t1, &t2);

    iv_pow_ui(&t1, &r07, 4); iv_pow_ui(&t2, &r05, 4); iv_sub(&t1, &t1, &t2);
    iv_set_frac_si(&t2, 3, 16); iv_mul(&t1, &t2, &t1); iv_mul(&Vz, &pi2, &t1);
    iv_t sqVz, r03; iv_init(&sqVz); iv_init(&r03); iv_sqrt(&sqVz, &Vz); iv_set_str(&r03, "0.03");

    /* sl(5, pi^3/60) and sl(3, pi^3/24) */
    iv_pow_ui(&t1, &r03, 5); iv_div(&t1, &one, &t1);
    iv_pow_ui(&t2, &r05, 5); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
    iv_pow_ui(&t2, &ctx->pi_iv, 3); iv_set_si(&t3, 300); iv_div(&t2, &t2, &t3);
    iv_mul(&t1, &t2, &t1); iv_sqrt(&t1, &t1); iv_mul(&t1, &two, &t1); iv_div(&t1, &t1, &ctx->S6);
    iv_mul(&t2, &z_t7[1], &sqVz); iv_add(&Z1, &t1, &t2);

    iv_pow_ui(&t1, &r03, 3); iv_div(&t1, &one, &t1);
    iv_pow_ui(&t2, &r05, 3); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
    iv_pow_ui(&t2, &ctx->pi_iv, 3); iv_set_si(&t3, 72); iv_div(&t2, &t2, &t3);
    iv_mul(&t1, &t2, &t1); iv_sqrt(&t1, &t1); iv_mul(&t1, &two, &t1);
    iv_mul(&t2, &five, &ctx->S6); iv_div(&t1, &t1, &t2);
    iv_mul(&t2, &z_t7[0], &sqVz); iv_add(&Z3, &t1, &t2);
    for (int zi = 0; zi < 3; zi++) iv_clear(&z_t7[zi]);

    /* Lu, cap2, Vc, Lg */
    iv_set_str(&t1, "1.001"); iv_mul(&Lu, &sqV7, &t1);
    iv_mul(&t1, &two, &ctx->a); iv_sqr(&t1, &t1); iv_div(&t1, &one, &t1);
    iv_sqr(&t2, &r05); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
    iv_div(&t2, &pi2, &two); iv_div(&cap2, &t2, &t1);

    iv_set_si(&Vc, 0);
    iv_set_frac_si(&t3, 3, 16); iv_mul(&t3, &t3, &pi2);
    for (int i = 0; i < S11_N_COLLAR_CELLS + 1; i++) {
        const s11_flat_cell_t *fc = (i < S11_N_COLLAR_CELLS) ? &ctx->flat_cells[i] : &ctx->outer_cells[0];
        iv_pow_ui(&t1, &fc->hi, 4); iv_pow_ui(&t2, &fc->lo, 4); iv_sub(&t1, &t1, &t2);
        iv_mul(&t1, &t1, &t3); iv_mul(&t1, &t1, &fc->vof);
        iv_add(&Vc, &Vc, &t1);
    }
    iv_mul(&t1, &ctx->vex, &ctx->V7); iv_add(&Vc, &Vc, &t1);
    iv_set_str(&t1, "1.001"); iv_mul(&Vc, &Vc, &t1);

    /* pot = 2*pi^2*16*a^4 / 8 / (8*a^2) = (pi^2 / 2) * a^2 */
    iv_sqr(&t1, &ctx->a); iv_mul(&t1, &t1, &pi2); iv_div(&t1, &t1, &two);
    iv_sqrt(&t1, &t1); iv_sqrt(&t2, &cap2); iv_add(&t1, &t2, &t1);
    iv_mul(&t1, &t1, &ctx->sq3); iv_mul(&t1, &t1, Uc);
    iv_sqrt(&t2, &Vc); iv_mul(&t2, A, &t2);
    iv_add(&t1, &Lu, &t1); iv_add(&t1, &t1, &t2);
    iv_set_str(&t2, "1.01"); iv_mul(&Lg, &t2, &t1);

    /* T3f, T4f, T2f */
    iv_mul(&t1, &cn, &N1); iv_mul(&t2, &cO, &Z1); iv_add(&t3, &t1, &t2);
    iv_mul(&T3f, &ctx->C3, &Lu); iv_mul(&T3f, &T3f, &t3);

    iv_mul(&t1, &sn, &N3); iv_mul(&t2, &sO, &Z3); iv_add(&t1, &t1, &t2); iv_mul(&t1, &ctx->C4a, &t1);
    iv_div(&t2, &Z1, &ctx->g57); iv_mul(&t2, &cO, &t2);
    iv_mul(&T2f, &cn, &N2); iv_add(&t2, &T2f, &t2); iv_mul(&t2, &ctx->C4b, &t2);
    iv_add(&t1, &t1, &t2); iv_mul(&T4f, &Lu, &t1);

    iv_mul(&t1, &sn, &ctx->row_flat);
    iv_mul(&t2, &Z1, &sqVz); iv_mul(&t2, &sO, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &ctx->C4a, &t1); iv_mul(&t1, A, &t1);
    iv_mul(&t2, &ctx->C4b, &Lg); iv_mul(&t2, &t2, &t3);
    iv_add(&T2f, &t1, &t2);

    /* near */
    iv_set_str(&p, "1.9"); iv_set(&ro, &r05); iv_div(&rc, &cn, &sn);
    iv_require(mpfr_less_p(rc.hi, rn.lo), "terms_M rc < rn");
    /* 5 - 2p = 1.2 = 6/5, 7 - 2p = 3.2 = 16/5, 2p - 3 = 0.8 = 4/5, 2p - 5 = -1.2 = -6/5 */
    iv_pow_frac_si(&t1, &ro, 6, 5); iv_mul(&t1, &ctx->S6, &t1); iv_set_frac_si(&t2, 6, 5); iv_div(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
    iv_mul(&t1, &t1, &p); iv_mul(&t1, &t1, &two); iv_mul(&N_nr, A, &t1);
    iv_pow_frac_si(&t1, &ro, 16, 5); iv_mul(&t1, &ctx->S6, &t1); iv_set_frac_si(&t2, 16, 5); iv_div(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
    iv_add(&N_nr, &N_nr, &t1);

    iv_div(&t1, &rn, &ro); iv_pow_frac_si(&t1, &t1, 19, 10); iv_sub(&t1, &one, &t1); iv_div(&w, &one, &t1);
    iv_pow_frac_si(&t1, &rc, 4, 5); iv_sqr(&t2, &sn); iv_mul(&t1, &t2, &t1); iv_set_frac_si(&t2, 4, 5); iv_div(&Q, &t1, &t2);
    iv_pow_frac_si(&t1, &rc, -6, 5); iv_pow_frac_si(&t3, &rn, -6, 5); iv_sub(&t1, &t1, &t3);
    iv_sqr(&t2, &cn); iv_mul(&t1, &t2, &t1); iv_set_frac_si(&t2, 6, 5); iv_div(&t1, &t1, &t2);
    iv_add(&Q, &Q, &t1); iv_div(&Q, &Q, &ctx->S6);

    iv_pow_frac_si(&t1, &rn, 4, 5); iv_sqr(&t2, &sn); iv_mul(&t1, &t2, &t1);
    iv_set_si(&t2, 20); /* (4/5) * 25 = 20 */
    iv_mul(&t2, &t2, &ctx->S6); iv_div(&Qz, &t1, &t2);

    iv_mul(&t1, &Q, &five); iv_div(&t1, &t1, &seven); iv_sqrt(&t1, &t1);
    iv_set_str(&t2, "1.05"); iv_mul(&t2, &t2, &ctx->C4b); iv_add(&t2, &ctx->C3, &t2); iv_mul(&t1, &t2, &t1);
    iv_sqrt(&t2, &Q); iv_mul(&t2, &ctx->C4b, &t2); iv_add(&t1, &t1, &t2);
    iv_sqrt(&t2, &Qz); iv_mul(&t2, &ctx->C4a, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&near_t, &w, &N_nr); iv_mul(&near_t, &near_t, &t1);
    iv_mul(&t1, &ctx->C4a, &sn); iv_mul(&t1, &t1, A); iv_mul(&t1, &t1, &ctx->g57); iv_mul(&t1, &t1, &rn);
    iv_add(&near_t, &near_t, &t1);

    /* Core terms, surfaces, mean, frozen-metric core remainder */
    iv_t d125, im125, sf1, sf2;
    iv_init(&d125); iv_init(&im125); iv_init(&sf1); iv_init(&sf2);
    iv_set_str(&d125, "0.125");
    s11_imgs_M(&im125, ctx, u, &d125);
    iv_mul(&t1, &u->mass, &u->rest_M_c0); iv_div(&t1, &t1, &eight);
    iv_mul(&t2, &u->gmass, &u->rest_M_c1); iv_div(&t2, &t2, &eight);
    iv_add(&t1, &t1, &t2); iv_add(&t1, &t1, &im125); iv_mul(&rst, &three, &t1);

    iv_mul(&t1, &two, &u->EH_0125); iv_add(&EH, &u->EH_01, &t1);
    iv_set_str(&t1, "0.002"); iv_add(&EH, &EH, &t1);
    iv_mul(&t1, &two, &u->T1_0125); iv_add(&t1_c, &u->T1_01, &t1);

    s11_surf_common(&sf1, ctx, u, "0.1", &cq, &sO, 1);
    s11_surf_common(&sf2, ctx, u, "0.125", &cq, &sO, 1);
    iv_mul(&sf2, &two, &sf2); iv_add(&sf, &sf1, &sf2); iv_mul(&sf, A, &sf);
    iv_clear(&d125); iv_clear(&im125); iv_clear(&sf1); iv_clear(&sf2);

    /* mn = 128 * 3 * 2 * pi^2 * 0.05^4 / 32 * Uc = 24 * pi^2 * 0.05^4 * Uc */
    iv_pow_ui(&t1, &r05, 4); iv_set_si(&t2, 24); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, &pi2);
    iv_mul(&mn, &t1, Uc);
    iv_mul(&crem3, &three, &u->core_rem_M_per_core); iv_mul(&crem3, &crem3, Uc);

    iv_set_str(&t1, "1.0007"); iv_mul(&ro_, &ctx->row_flat, &t1);
    iv_set_si(&t1, 128); iv_div(&t1, &u->rest_M_c0, &t1);
    iv_set_str(&t2, "0.02"); iv_add(&t1, &t2, &t1); iv_mul(&t1, &sO, &t1); iv_mul(&t1, &ctx->C4a, &t1);
    iv_add(&ro_, &ro_, &t1);
    iv_mul(&t1, &ctx->C4b, &cO); iv_add(&ro_, &ro_, &t1);
    iv_set_str(&t1, "0.0005"); iv_add(&ro_, &ro_, &t1);

    iv_add(&t1, &T3f, &T4f); iv_add(&t1, &t1, &T2f); iv_add(&t1, &t1, &near_t); iv_mul(&t1, &e1, &t1);
    iv_add(&A1n, &ro_, &t1);
    iv_add(&t1, &t1_c, &EH); iv_add(&t1, &t1, &rst);
    iv_set_str(&t2, "1.001"); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, Uc);
    iv_add(&A1n, &A1n, &t1); iv_add(&A1n, &A1n, &crem3); iv_add(&A1n, &A1n, &sf); iv_add(&A1n, &A1n, &mn);
    iv_up_point(&out[0], &A1n);

    /* Core rms Bq on [2a, 3a] and at Ri = 0.01 = 3.0*a */
    iv_t Lx, Lgx, bq20, bq225, bq25, bq30;
    iv_init(&Lx); iv_init(&Lgx); iv_init(&bq20); iv_init(&bq225); iv_init(&bq25); iv_init(&bq30);
    iv_div(&Lx, &Lu, &ctx->sq2); iv_div(&Lgx, &Lg, &ctx->sq2);
    s11_eval_Bq(&bq20,  ctx, u, "2",    "2.25", &u->tor_200, A1, A, &Lx, &Lgx, 1);
    s11_eval_Bq(&bq225, ctx, u, "2.25", "2.5",  &u->tor_225, A1, A, &Lx, &Lgx, 1);
    s11_eval_Bq(&bq25,  ctx, u, "2.5",  "3",    &u->tor_250, A1, A, &Lx, &Lgx, 1);
    s11_eval_Bq(&bq30,  ctx, u, "3",    "3",    &u->tor_300, A1, A, &Lx, &Lgx, 1);

    iv_set(&out[2], &bq30); /* Bin at Ri = 0.01 = 3*a */
    iv_max(&out[3], &bq20, &bq225); iv_max(&out[3], &out[3], &bq25); iv_up_point(&out[3], &out[3]);

    /* Annulus A on [0.01, 0.1] using Bin = Bq[3.0, 3.0] */
    iv_t Ri, Rs, r1_rat, ht, den, Hi, An, rest_, hq3, hr05, kd05, m0;
    iv_init(&Ri); iv_init(&Rs); iv_init(&r1_rat); iv_init(&ht); iv_init(&den);
    iv_init(&Hi); iv_init(&An); iv_init(&rest_); iv_init(&hq3); iv_init(&hr05); iv_init(&kd05); iv_init(&m0);
    iv_set_frac_si(&Ri, 1, 100); iv_set_frac_si(&Rs, 1, 25); iv_set_str(&m0, "1.0002");

    /* r1_rat = (0.05^-2 - 100 + 200*(0.01 - 0.05^2)) / (0.04^-2 - 100 + 200*(0.01 - 0.04^2)) = 301.5 / 526.68 */
    iv_set_str(&t1, "301.5"); iv_set_str(&t2, "526.68"); iv_div(&r1_rat, &t1, &t2);
    s11_eh_x(&t1, ctx, &Ri); iv_sub(&t1, &one, &t1); iv_set_str(&t2, "2.06"); iv_div(&t2, &t2, &t1);
    s11_eh_x(&t1, ctx, &r10); iv_mul(&t2, &t2, &t1);
    iv_set_str(&t1, "0.995"); /* 1 - 0.5 * 0.01 */
    iv_sub(&ht, &t1, &t2);

    iv_mul(&t1, PO, &r1_rat); iv_sub(&den, &one, &t1);
    iv_require(mpfr_sgn(den.lo) > 0, "terms_M Poisson den > 0");
    iv_mul(&t1, C1_po, &out[2]); iv_div(&t1, &t1, &den); iv_mul(&Hi, &r1_rat, &t1);
    iv_set_str(&t1, "1.00002"); iv_mul(&t1, A1, &t1); iv_div(&t1, &t1, &ht);
    iv_add(&An, &t1, KL_M); iv_add(&An, &An, &Hi);
    iv_up_point(&out[1], &An);

    s11_hq(&hq3, ctx, &three); s11_hp(&hr05, ctx, &r05); s11_KD(&kd05, ctx, &r05);
    iv_max(&t1, &bq25, A); iv_max(&t1, &t1, &out[1]);
    iv_div(&t2, &hq3, &hr05); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, &m0);
    iv_mul(&t2, &hq3, &kd05); iv_mul(&t2, &t2, &m0);
    iv_add(&rest_, &t1, &t2);
    iv_max(&out[4], &out[3], &rest_); iv_up_point(&out[4], &out[4]);

    iv_clear(&Ri); iv_clear(&Rs); iv_clear(&r1_rat); iv_clear(&ht); iv_clear(&den);
    iv_clear(&Hi); iv_clear(&An); iv_clear(&rest_); iv_clear(&hq3); iv_clear(&hr05); iv_clear(&kd05); iv_clear(&m0);
    iv_clear(&Lx); iv_clear(&Lgx); iv_clear(&bq20); iv_clear(&bq225); iv_clear(&bq25); iv_clear(&bq30);
    iv_clear(&sqVz); iv_clear(&r03); iv_clear(&sqV7);
    iv_clear(&r05); iv_clear(&r064); iv_clear(&r07); iv_clear(&r10); iv_clear(&rn);
    iv_clear(&cq); iv_clear(&cO); iv_clear(&cn); iv_clear(&sO); iv_clear(&sn);
    iv_clear(&N1); iv_clear(&N2); iv_clear(&N3); iv_clear(&Vz); iv_clear(&Z1); iv_clear(&Z3);
    iv_clear(&Lu); iv_clear(&cap2); iv_clear(&Vc); iv_clear(&Lg);
    iv_clear(&T3f); iv_clear(&T4f); iv_clear(&T2f);
    iv_clear(&p); iv_clear(&ro); iv_clear(&rc); iv_clear(&N_nr); iv_clear(&w);
    iv_clear(&Q); iv_clear(&Qz); iv_clear(&near_t);
    iv_clear(&rst); iv_clear(&EH); iv_clear(&t1_c); iv_clear(&sf); iv_clear(&mn); iv_clear(&ro_);
    iv_clear(&crem3); iv_clear(&A1n); iv_clear(&e1);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&five); iv_clear(&seven); iv_clear(&eight);
    iv_clear(&pi2); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}


#endif /* G2_STEP11_U2_CLOSE_MPFR_H */
