#ifndef G2_STEP10_CLOSE_HEAT_MPFR_H
#define G2_STEP10_CLOSE_HEAT_MPFR_H

/*
 * Step 10 Outward-Rounded MPFR-192 Green-Sphere Closure, Core Transfer,
 * and Bernstein Heat Pair Functional (core_repaired.py Sections 3.15, 5, 6)
 * at a = 1/300, s = 1/12000:
 *   - Certifies PRICE_CORE on [1/300, 498/10000]
 *   - Certifies PAIR_EXT_CORE on [1/300, 499/10000]
 *
 * NEVER compile with -ffast-math.
 */

#include "step10_tiy_trans_mpfr.h"

typedef struct {
    iv_t EN, ech, rc, E00, E00c;
    iv_t yb, D, e10, e09;
    iv_t by, sy, bc, sc, my, mc;
    iv_t price_core, pair_ext_core;
} s10_core_res_t;

static inline void s10_core_transfer(
    iv_t *v_out, iv_t *s_out, const s11_ctx_t *ctx,
    const iv_t *e, const iv_t *Rs, const iv_t *e0, const iv_t *ext3a_Rs
) {
    iv_t r01, r2_, r1_, r0_, two, k2, t1, t2;
    iv_init(&r01); iv_init(&r2_); iv_init(&r1_); iv_init(&r0_);
    iv_init(&two); iv_init(&k2); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&r01, 1, 100); /* 3 * a = 1/100 */
    iv_set_si(&two, 2);

    s10_rest210(&r2_, &r1_, &r0_, ctx, &r01, Rs);
    /* k2 = (2*sqrt(3) + 1 + r2_)*e + e0 */
    iv_mul(&t1, &two, &ctx->sq3); iv_add(&t1, &t1, &r2_);
    iv_set_si(&t2, 1); iv_add(&t1, &t1, &t2);
    iv_mul(&k2, &t1, e); iv_add(&k2, &k2, e0);

    iv_add(&t1, &t2, &r0_); iv_mul(&t1, &t1, e); iv_sqr(&t1, &t1);
    iv_mul(&t2, &r1_, e); iv_sqr(&t2, &t2); iv_add(&t1, &t1, &t2);
    iv_sqr(&t2, &k2); iv_add(&t1, &t1, &t2);
    iv_sqrt(v_out, &t1); iv_up_point(v_out, v_out);

    iv_mul(&t1, ext3a_Rs, e); iv_add(s_out, &t1, e0); iv_up_point(s_out, s_out);

    iv_clear(&r01); iv_clear(&r2_); iv_clear(&r1_); iv_clear(&r0_);
    iv_clear(&two); iv_clear(&k2); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_heat(
    iv_t *out, const s11_ctx_t *ctx, const iv_t *ft, const iv_t *tau,
    const iv_t *M, const char *R1_s, const iv_t *Gr, const char *Rp_s
) {
    static const long lam_tab[5] = {20, 40, 60, 100, 200};
    iv_t R1, Rp, M2_2, z, best, two, c06, b_, cur, t1, t2;
    iv_init(&R1); iv_init(&Rp); iv_init(&M2_2); iv_init(&z); iv_init(&best);
    iv_init(&two); iv_init(&c06); iv_init(&b_); iv_init(&cur); iv_init(&t1); iv_init(&t2);
    iv_set_str(&R1, R1_s); iv_set_str(&Rp, Rp_s);
    iv_set_si(&two, 2); iv_set_str(&c06, "0.06");

    iv_sqr(&t1, M); iv_div(&M2_2, &t1, &two);
    iv_mul(&t1, Gr, &ctx->a); iv_sqr(&t1, &t1); iv_mul(&t1, &t1, &c06);
    iv_add(&z, &t1, &M2_2);

    for (int i = 0; i < 5; i++) {
        long lh = lam_tab[i];
        iv_sub(&t1, &Rp, &R1); iv_div(&t1, &t1, &ctx->a);
        iv_set_si(&t2, lh); iv_mul(&t1, &t2, &t1);
        iv_set_si(&t2, lh * lh + 4L * lh); iv_mul(&t2, &t2, tau);
        iv_add(&t1, &t1, &t2); iv_exp(&t1, &t1);
        iv_mul(&b_, &z, &t1);

        iv_add(&t1, &M2_2, &b_); iv_div(&t1, &t1, ft); iv_sqrt(&t1, &t1);
        iv_div(&cur, &t1, &ctx->a); iv_up_point(&cur, &cur);
        if (i == 0 || mpfr_less_p(cur.hi, best.hi)) iv_set(&best, &cur);
    }
    iv_set(out, &best);

    iv_clear(&R1); iv_clear(&Rp); iv_clear(&M2_2); iv_clear(&z); iv_clear(&best);
    iv_clear(&two); iv_clear(&c06); iv_clear(&b_); iv_clear(&cur); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_certify_core_discrepancy(
    s10_core_res_t *res, const s11_ctx_t *ctx,
    const s11_ucert_t *u, const s11_field_caps_t *fc, const s11_annulus_t *ann
) {
    iv_init(&res->EN); iv_init(&res->ech); iv_init(&res->rc);
    iv_init(&res->E00); iv_init(&res->E00c);
    iv_init(&res->yb); iv_init(&res->D); iv_init(&res->e10); iv_init(&res->e09);
    iv_init(&res->by); iv_init(&res->sy); iv_init(&res->bc); iv_init(&res->sc);
    iv_init(&res->my); iv_init(&res->mc);
    iv_init(&res->price_core); iv_init(&res->pair_ext_core);

    s10_state_t *st = (s10_state_t *)calloc(1, sizeof(*st));
    iv_require(st != NULL, "calloc s10_state_t");

    s10_init_collar(st, ctx, u, fc, ann);
    s10_init_section3(st, ctx);
    iv_set(&res->EN, &st->EN);
    iv_set(&res->ech, &st->ech);
    iv_set(&res->rc, &st->rc);

    /* Section 4: (0,0) Bessel channel */
    iv_t e00_a, e00_b; iv_init(&e00_a); iv_init(&e00_b);
    s10_E00_y(&e00_a, ctx, st, 1);
    s10_E00_y(&e00_b, ctx, st, 0);
    iv_max(&res->E00, &e00_a, &e00_b); iv_up_point(&res->E00, &res->E00);
    iv_clear(&e00_a); iv_clear(&e00_b);
    s10_Sof_a2(&res->E00c, ctx, st);

    /* Section 3.15: BOX, SUM, CO for (m=0, Rp=0.10), (m=1, Rp=0.10), (m=1, Rp=0.09) */
    static const int m_cfg[3]     = {0, 1, 1};
    static const long rp_num[3]   = {1, 1, 9};
    static const long rp_den[3]   = {10, 10, 100};
    static const char *rp_str[3]  = {"1/10", "1/10", "9/100"};
    static const long d0_num[3]   = {15, 15, 16};

    iv_t BOX[3], SUM[3], CO[3], cy, cs, ext09, ext045, r05, r01, r09, r045, hx, one, two, c101, t1, t2, t3;
    for (int c = 0; c < 3; c++) { iv_init(&BOX[c]); iv_init(&SUM[c]); iv_init(&CO[c]); }
    iv_init(&cy); iv_init(&cs); iv_init(&ext09); iv_init(&ext045);
    iv_init(&r05); iv_init(&r01); iv_init(&r09); iv_init(&r045); iv_init(&hx);
    iv_init(&one); iv_init(&two); iv_init(&c101);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&r01, 1, 100);
    iv_set_frac_si(&r09, 9, 100); iv_set_frac_si(&r045, 45, 1000);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_str(&c101, "1.01");

    mpq_t q_rp[3], q_3a;
    mpq_init(q_3a); mpq_set_si(q_3a, 1, 100); /* 3 * a = 1/100 */
    for (int c = 0; c < 3; c++) {
        mpq_init(q_rp[c]); mpq_set_si(q_rp[c], rp_num[c], (unsigned long)rp_den[c]);
        s10_boxes(&BOX[c], ctx, st, m_cfg[c], d0_num[c], 100);
        s10_side(&SUM[c], ctx, st, m_cfg[c], rp_str[c], &BOX[c]);

        iv_t rp_iv, sr[3], c05, s05;
        iv_init(&rp_iv); iv_init(&c05); iv_init(&s05);
        for (int k = 0; k < 3; k++) iv_init(&sr[k]);
        iv_set_q(&rp_iv, q_rp[c]);
        s10_T1(&t1, NULL, NULL, ctx, m_cfg[c], q_rp[c], 3, 6, 160);
        s10_EH(&t2, ctx, m_cfg[c], q_rp[c], q_3a, 24, 110);
        s10_srf(sr, ctx, m_cfg[c], &rp_iv, &r05);
        s11_c0E(&c05, ctx, &r05); s11_sE(&s05, ctx, &r05);
        s10_SV(&t3, ctx, &c05, &s05, &sr[0], &sr[1]);
        iv_add(&CO[c], &t1, &t2); iv_add(&CO[c], &CO[c], &t3); iv_up_point(&CO[c], &CO[c]);

        for (int k = 0; k < 3; k++) iv_clear(&sr[k]);
        iv_clear(&rp_iv); iv_clear(&c05); iv_clear(&s05);
    }

    s10_supy_and_ext3a(&cy, &cs, &ext09, &ext045, ctx, st);

    /* hx = 1 - 2*x(3a)/(1 - x(3a)) */
    s11_eh_x(&t1, ctx, &r01); iv_sub(&t2, &one, &t1);
    iv_div(&t1, &t1, &t2); iv_mul(&t1, &two, &t1); iv_sub(&hx, &one, &t1);
    iv_require(mpfr_sgn(hx.lo) > 0, "hx > 0");

    /* 5-step monotone contraction in (yb, D) from (0.6, 80) */
    iv_t yb, D, yb0, D0, rp10, rp09, ys, t0, t1_v, t9_v, cv, den_y, y_nxt, D_nxt;
    iv_init(&yb); iv_init(&D); iv_init(&yb0); iv_init(&D0); iv_init(&rp10); iv_init(&rp09);
    iv_init(&ys); iv_init(&t0); iv_init(&t1_v); iv_init(&t9_v); iv_init(&cv);
    iv_init(&den_y); iv_init(&y_nxt); iv_init(&D_nxt);
    iv_set_str(&yb0, "0.6"); iv_set_si(&D0, 80);
    iv_set(&yb, &yb0); iv_set(&D, &D0);
    iv_set_frac_si(&rp10, 1, 10); iv_set_frac_si(&rp09, 9, 100);

    iv_mul(&t1, &CO[0], &cy); iv_sub(&den_y, &one, &t1);
    iv_require(mpfr_sgn(den_y.lo) > 0, "1 - CO[0, 0.1]*cy > 0");

    for (int it = 0; it < 5; it++) {
        iv_mul(&ys, &cs, &yb);

        s10_tiy(&t0, ctx, st, 0, &rp10, &D, &ys);
        s10_conv(&cv, ctx, st, 0, q_rp[0], &ys);
        iv_add(&t1, &SUM[0], &t0); iv_add(&t1, &t1, &cv);
        iv_div(&y_nxt, &t1, &den_y); iv_up_point(&y_nxt, &y_nxt);

        s10_tiy(&t1_v, ctx, st, 1, &rp10, &D, &ys);
        s10_conv(&cv, ctx, st, 1, q_rp[1], &ys);
        iv_mul(&t2, &CO[1], &cy); iv_mul(&t2, &t2, &yb);
        iv_add(&res->e10, &SUM[1], &t1_v); iv_add(&res->e10, &res->e10, &t2); iv_add(&res->e10, &res->e10, &cv);
        iv_up_point(&res->e10, &res->e10);

        s10_tiy(&t9_v, ctx, st, 1, &rp09, &D, &ys);
        s10_conv(&cv, ctx, st, 1, q_rp[2], &ys);
        iv_mul(&t2, &CO[2], &cy); iv_mul(&t2, &t2, &yb);
        iv_add(&res->e09, &SUM[2], &t9_v); iv_add(&res->e09, &res->e09, &t2); iv_add(&res->e09, &res->e09, &cv);
        iv_up_point(&res->e09, &res->e09);

        iv_mul(&t1, &ext09, &res->e09); iv_add(&t1, &t1, &res->E00);
        iv_div(&t1, &t1, &hx);
        iv_max(&t1, &res->e10, &t1); iv_mul(&D_nxt, &t1, &c101); iv_up_point(&D_nxt, &D_nxt);

        iv_require(mpfr_lessequal_p(y_nxt.hi, yb.lo) && mpfr_lessequal_p(D_nxt.hi, D.lo), "Phi(yb, D) <= (yb, D)");
        if (it == 0) {
            iv_require(mpfr_less_p(y_nxt.hi, yb0.lo) && mpfr_less_p(D_nxt.hi, D0.lo), "Phi(yb0, D0) < (yb0, D0)");
        }
        iv_set(&yb, &y_nxt); iv_set(&D, &D_nxt);
    }
    iv_set(&res->yb, &yb); iv_set(&res->D, &D);

    /* Section 5: into the core -> PRICE_CORE */
    s10_core_transfer(&res->by, &res->sy, ctx, &res->e09, &r09, &res->E00, &ext09);
    s10_core_transfer(&res->bc, &res->sc, ctx, &res->rc, &r045, &res->E00c, &ext045);

    iv_div(&t1, &res->sy, &hx); iv_max(&t1, &res->e10, &t1); iv_mul(&res->my, &t1, &c101); iv_up_point(&res->my, &res->my);
    iv_div(&t1, &res->sc, &hx); iv_max(&t1, &res->ech, &t1); iv_mul(&res->mc, &t1, &c101); iv_up_point(&res->mc, &res->mc);
    iv_require(mpfr_lessequal_p(res->my.hi, res->D.lo), "my <= D");

    iv_add(&t1, &res->by, &res->bc);
    iv_add(&t2, &res->my, &res->mc);
    iv_max(&res->price_core, &t1, &t2);
    iv_up_point(&res->price_core, &res->price_core);

    /* Section 6: Bernstein heat gradient -> PAIR_EXT_CORE at s = 1/12000 */
    {
        iv_t tau, ft, r06, r02, gD, M_dy, M_ch, pdy, pch, gc_max, P1, P2;
        iv_init(&tau); iv_init(&ft); iv_init(&r06); iv_init(&r02); iv_init(&gD);
        iv_init(&M_dy); iv_init(&M_ch); iv_init(&pdy); iv_init(&pch); iv_init(&gc_max);
        iv_init(&P1); iv_init(&P2);

        iv_set_frac_si(&tau, 1, 50);
        iv_set_frac_si(&r06, 3, 50); iv_set_frac_si(&r02, 1, 50);

        /* Verify tau < log(3/2) / Om and 9 * Om * 64 * 1.1 * 1.5 > 15360 */
        iv_set_frac_si(&t1, 3, 2); iv_log(&t1, &t1); iv_div(&t1, &t1, &ctx->bochner_omega);
        iv_require(mpfr_less_p(tau.hi, t1.lo), "Bernstein tau < log(3/2)/Om");
        iv_set_frac_si(&t1, 9L * 64L * 11L * 3L, 20L); iv_mul(&t1, &t1, &ctx->bochner_omega);
        iv_require_ge_exact(&t1, "15360.1", "Bernstein 9*Om*64*1.1*1.5 > 15360");

        iv_mul(&t1, &two, &ctx->bochner_omega); iv_mul(&t1, &t1, &tau); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
        iv_set_si(&t3, 3); iv_mul(&t2, &t3, &ctx->bochner_omega); iv_mul(&t2, &t2, &tau); iv_neg(&t2, &t2); iv_exp(&t2, &t2);
        iv_sub(&t1, &t1, &t2); iv_div(&ft, &t1, &ctx->bochner_omega);
        iv_require_lt_exact(&ft, "0.06", "Bernstein f(tau) < 0.06");

        s10_cB(&t1, ctx, &r06, &r02); iv_div(&t1, &t1, &r02);
        iv_max(&t2, &res->D, &res->my); iv_mul(&gD, &t1, &t2); iv_up_point(&gD, &gD);

        iv_max(&M_dy, &res->by, &res->my);
        iv_max(&M_ch, &res->bc, &res->mc);
        s10_heat(&pdy, ctx, &ft, &tau, &M_dy, "0.08",  &gD,        "0.0499");
        s10_heat(&pch, ctx, &ft, &tau, &M_ch, "0.046", &st->GC[3], "0.04");

        iv_set_si(&gc_max, 0);
        for (int i = 0; i < 5; i++) iv_max(&gc_max, &gc_max, &st->GC[i]);

        iv_add(&t1, &pdy, &pch); iv_mul(&P1, &ctx->s_chord, &t1);
        iv_add(&t1, &pdy, &gc_max); iv_mul(&P2, &ctx->s_chord, &t1);
        iv_max(&res->pair_ext_core, &P1, &P2);
        iv_up_point(&res->pair_ext_core, &res->pair_ext_core);

        iv_clear(&tau); iv_clear(&ft); iv_clear(&r06); iv_clear(&r02); iv_clear(&gD);
        iv_clear(&M_dy); iv_clear(&M_ch); iv_clear(&pdy); iv_clear(&pch); iv_clear(&gc_max);
        iv_clear(&P1); iv_clear(&P2);
    }

    for (int c = 0; c < 3; c++) {
        mpq_clear(q_rp[c]); iv_clear(&BOX[c]); iv_clear(&SUM[c]); iv_clear(&CO[c]);
    }
    mpq_clear(q_3a);
    iv_clear(&yb); iv_clear(&D); iv_clear(&yb0); iv_clear(&D0); iv_clear(&rp10); iv_clear(&rp09);
    iv_clear(&ys); iv_clear(&t0); iv_clear(&t1_v); iv_clear(&t9_v); iv_clear(&cv);
    iv_clear(&den_y); iv_clear(&y_nxt); iv_clear(&D_nxt);
    iv_clear(&cy); iv_clear(&cs); iv_clear(&ext09); iv_clear(&ext045);
    iv_clear(&r05); iv_clear(&r01); iv_clear(&r09); iv_clear(&r045); iv_clear(&hx);
    iv_clear(&one); iv_clear(&two); iv_clear(&c101);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
    free(st);
}

#endif /* G2_STEP10_CLOSE_HEAT_MPFR_H */
