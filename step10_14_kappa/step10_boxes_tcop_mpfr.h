#ifndef G2_STEP10_BOXES_TCOP_MPFR_H
#define G2_STEP10_BOXES_TCOP_MPFR_H

/*
 * Step 10 Outward-Rounded MPFR-192 Kernel/Torus Norms & Pure-Rational 4D Boxes
 * (core_repaired.py Sections 3.1-3.8) at a = 1/300:
 *   - Convergent tcop_grad(j) for j in {1, 2} (tcop(0) never called!)
 *   - NX_m1, NX_vol, N_cell, ext, extA, srf, srf_max_core (25 subintervals)
 *   - Pure-rational 4D boxes(m, d0_q) with EH lower bound 2*a = 1/150
 *   - Core source masses cg1, cg0 split cleanly at 5*a = 1/60.
 *
 * NEVER compile with -ffast-math.
 */

#include "step10_collar_mpfr.h"

static inline void s10_tcop_grad(iv_t *out, const s11_ctx_t *ctx, int j) {
    iv_require(j == 1 || j == 2, "tcop_grad only valid for j in {1, 2}");
    const int M = 20;
    int q = 5 + j;
    int p_exp = q - 2; /* 4 or 5 > 3 */
    iv_t g, fac, acc, d, R_lo, tail, one, four, pi2, t1, t2;
    iv_init(&g); iv_init(&fac); iv_init(&acc); iv_init(&d); iv_init(&R_lo); iv_init(&tail);
    iv_init(&one); iv_init(&four); iv_init(&pi2); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&four, 4); iv_sqr(&pi2, &ctx->pi_iv);

    if (j == 1) iv_div(&g, &one, &ctx->S6);
    else        iv_div(&g, &ctx->sq42, &ctx->S6);

    iv_set_si(&t1, 8L * (q - 1) * (q - 2));
    iv_div(&t1, &pi2, &t1); iv_sqrt(&t1, &t1);
    iv_mul(&fac, &g, &t1);

    iv_set_si(&acc, 0);
    for (int k1 = 0; k1 <= M; k1++) {
        for (int k2 = 0; k2 <= M; k2++) {
            for (int k3 = 0; k3 <= M; k3++) {
                int n2 = k1 * k1 + k2 * k2 + k3 * k3;
                if (!n2) continue;
                iv_set_si(&t1, n2); iv_sqrt(&t1, &t1); iv_div(&d, &t1, &four);
                iv_pow_ui(&t1, &d, (unsigned long)p_exp);
                iv_div(&t1, &fac, &t1);
                iv_add(&acc, &acc, &t1);
            }
        }
    }
    iv_set_si(&t1, M + 1); iv_sub(&R_lo, &t1, &ctx->sq3);
    iv_require_ge_exact(&R_lo, "19", "tcop_grad tail radius > 19");

    /* Full disjoint octant tail for max(k_i) >= M+1: 3D interior + 3*(2D faces) + 3*(1D axes) */
    {
        iv_t half_pi, three_iv, m_iv, t3, t_sum;
        iv_init(&half_pi); iv_init(&three_iv); iv_init(&m_iv); iv_init(&t3); iv_init(&t_sum);
        iv_set_si(&t1, 2); iv_div(&half_pi, &ctx->pi_iv, &t1);
        iv_set_si(&three_iv, 3); iv_set_si(&m_iv, M);

        iv_pow_ui(&t2, &R_lo, (unsigned long)(p_exp - 3));
        iv_set_si(&d, (long)(p_exp - 3)); iv_mul(&t2, &d, &t2);
        iv_div(&t_sum, &half_pi, &t2);

        iv_pow_ui(&t2, &R_lo, (unsigned long)(p_exp - 2));
        iv_set_si(&d, (long)(p_exp - 2)); iv_mul(&t2, &d, &t2);
        iv_mul(&t3, &three_iv, &half_pi); iv_div(&t3, &t3, &t2);
        iv_add(&t_sum, &t_sum, &t3);

        iv_pow_ui(&t2, &m_iv, (unsigned long)(p_exp - 1));
        iv_set_si(&d, (long)(p_exp - 1)); iv_mul(&t2, &d, &t2);
        iv_div(&t3, &three_iv, &t2);
        iv_add(&t_sum, &t_sum, &t3);

        iv_pow_ui(&t1, &four, (unsigned long)p_exp);
        iv_mul(&t1, &t1, &t_sum); iv_mul(&tail, &fac, &t1);
        iv_clear(&half_pi); iv_clear(&three_iv); iv_clear(&m_iv); iv_clear(&t3); iv_clear(&t_sum);
    }
    iv_add(&acc, &acc, &tail);
    iv_up_point(out, &acc);

    iv_clear(&g); iv_clear(&fac); iv_clear(&acc); iv_clear(&d); iv_clear(&R_lo); iv_clear(&tail);
    iv_clear(&one); iv_clear(&four); iv_clear(&pi2); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_init_section3(s10_state_t *st, const s11_ctx_t *ctx) {
    s10_rest(st->per, st->XR, ctx);
    s10_zeta(st->Z, ctx);
    s10_masses(st->mi, st->mo, &st->gmm, ctx);
    for (int j = 0; j < 3; j++) {
        iv_add(&st->MA[j], &st->mi[j], &st->mo[j]);
        iv_up_point(&st->MA[j], &st->MA[j]);
    }
    s10_far_check(ctx);
    s10_tcop_grad(&st->tcop1, ctx, 1);
    s10_tcop_grad(&st->tcop2, ctx, 2);

    /* cF, sF, sF1 across all 640 caps cells on [0.05, 0.15] */
    iv_t acc_c, acc_s, acc_s1, c0e, se, v2, two, pi2, t1, t2;
    iv_init(&acc_c); iv_init(&acc_s); iv_init(&acc_s1); iv_init(&c0e); iv_init(&se);
    iv_init(&v2); iv_init(&two); iv_init(&pi2); iv_init(&t1); iv_init(&t2);
    iv_set_si(&acc_c, 0); iv_set_si(&acc_s, 0); iv_set_si(&acc_s1, 0);
    iv_set_si(&two, 2); iv_sqr(&pi2, &ctx->pi_iv);

    for (int i = 0; i < S11_N_CAPS_CELLS; i++) {
        const s11_rel_cell_t *rc = &ctx->rel_cells[i];
        s10_vq(&v2, ctx, &rc->lo, &rc->hi); iv_mul(&v2, &two, &v2);
        s11_c0E(&c0e, ctx, &rc->lo); iv_add(&t1, &rc->c0_rel, &c0e);
        iv_sqr(&t1, &t1); iv_mul(&t1, &t1, &v2); iv_add(&acc_c, &acc_c, &t1);

        s11_sE(&se, ctx, &rc->lo); iv_add(&t1, &rc->c1_rel, &se);
        iv_mul(&t2, &t1, &v2); iv_add(&acc_s1, &acc_s1, &t2);
        iv_sqr(&t1, &t1); iv_mul(&t1, &t1, &v2); iv_add(&acc_s, &acc_s, &t1);
    }
    iv_sqrt(&st->cF, &acc_c); iv_up_point(&st->cF, &st->cF);
    iv_sqrt(&st->sF, &acc_s); iv_up_point(&st->sF, &st->sF);
    iv_up_point(&st->sF1, &acc_s1);

    /* Core masses cg1, cg0 with exact partition at 5*a = 1/60 */
    const int n_mc = 36;
    mpq_t lo_q, hi_q, step_q, u_q, v_q, qn;
    mpq_init(lo_q); mpq_init(hi_q); mpq_init(step_q); mpq_init(u_q); mpq_init(v_q); mpq_init(qn);
    mpq_set_si(lo_q, 1, 60); /* 5 * a = 1/60 */
    mpq_set_si(hi_q, 1, 20);
    mpq_set_si(qn, n_mc, 1);
    mpq_sub(step_q, hi_q, lo_q); mpq_div(step_q, step_q, qn);

    iv_t Mc, Ms, u_iv, v_iv, vR, pi2_2, fac_mc;
    iv_init(&Mc); iv_init(&Ms); iv_init(&u_iv); iv_init(&v_iv); iv_init(&vR); iv_init(&pi2_2); iv_init(&fac_mc);
    iv_set_si(&Mc, 0); iv_set_si(&Ms, 0);
    iv_div(&pi2_2, &pi2, &two);
    iv_add(&t1, &ctx->C3, &st->CCLAMP); iv_mul(&t1, &t1, &ctx->sq3); iv_add(&fac_mc, &t1, &ctx->C4b);

    for (int i = 0; i < n_mc; i++) {
        if (i == 0) mpq_set(u_q, lo_q);
        else mpq_set(u_q, v_q);
        if (i + 1 == n_mc) mpq_set(v_q, hi_q);
        else mpq_add(v_q, u_q, step_q);
        iv_set_q(&u_iv, u_q); iv_set_q(&v_iv, v_q);
        iv_pow_ui(&t1, &v_iv, 4); iv_pow_ui(&t2, &u_iv, 4); iv_sub(&vR, &t1, &t2); iv_mul(&vR, &vR, &pi2_2);
        s11_c0E(&c0e, ctx, &u_iv); iv_mul(&t1, &fac_mc, &c0e); iv_mul(&t1, &t1, &vR); iv_add(&Mc, &Mc, &t1);
        s11_sE(&se, ctx, &u_iv);   iv_mul(&t1, &ctx->C4a, &se); iv_mul(&t1, &t1, &vR); iv_add(&Ms, &Ms, &t1);
    }

    /* v5a = 2 * pi^2 * (5*a)^4 / 4 = pi^2 * (1/60)^4 / 2 */
    iv_set_frac_si(&t1, 1, 60); iv_pow_ui(&t1, &t1, 4); iv_mul(&t1, &pi2_2, &t1);
    iv_set_str(&t2, "1.1"); iv_mul(&t2, &t2, &ctx->sq3); iv_mul(&t1, &t2, &t1);
    iv_mul(&t2, &two, &Mc); iv_add(&st->cg1, &t1, &t2); iv_up_point(&st->cg1, &st->cg1);

    /* cg0 = 1.1 * gmm / 2 + 8 * sqrt(3) * a^4 * 2 * pi^2 * (1/(2a) - 1/(5a)) + 2 * Ms */
    iv_set_str(&t1, "1.1"); iv_mul(&t1, &t1, &st->gmm); iv_div(&t1, &t1, &two);
    /* (1/(2a) - 1/(5a)) = (3 / (10 a)), times 16 * pi^2 * sqrt(3) * a^4 = (24/5) * pi^2 * sqrt(3) * a^3 */
    iv_pow_ui(&t2, &ctx->a, 3); iv_mul(&t2, &t2, &pi2); iv_mul(&t2, &t2, &ctx->sq3);
    iv_set_frac_si(&c0e, 24, 5); iv_mul(&t2, &c0e, &t2);
    iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &two, &Ms); iv_add(&st->cg0, &t1, &t2); iv_up_point(&st->cg0, &st->cg0);

    mpq_clear(lo_q); mpq_clear(hi_q); mpq_clear(step_q); mpq_clear(u_q); mpq_clear(v_q); mpq_clear(qn);
    iv_clear(&Mc); iv_clear(&Ms); iv_clear(&u_iv); iv_clear(&v_iv); iv_clear(&vR); iv_clear(&pi2_2); iv_clear(&fac_mc);
    iv_clear(&acc_c); iv_clear(&acc_s); iv_clear(&acc_s1); iv_clear(&c0e); iv_clear(&se);
    iv_clear(&v2); iv_clear(&two); iv_clear(&pi2); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_N_cell(
    iv_t out[3], const s11_ctx_t *ctx, const s10_state_t *st,
    int m, const iv_t *r, const iv_t *V
) {
    iv_t s, one, three, five, seven, c14, t1, t2;
    iv_init(&s); iv_init(&one); iv_init(&three); iv_init(&five); iv_init(&seven); iv_init(&c14);
    iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&three, 3); iv_set_si(&five, 5); iv_set_si(&seven, 7); iv_set_si(&c14, 14);
    iv_sqrt(&s, V);

    if (m == 0) {
        iv_pow_ui(&t1, r, 5); iv_mul(&t1, &five, &t1); iv_mul(&t1, &t1, &ctx->S6);
        iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1);
        iv_mul(&t2, &st->Z[1], &s); iv_add(&out[1], &t1, &t2);
        iv_mul(&t1, &t1, &ctx->g57); iv_mul(&t2, &ctx->sq3, &t2); iv_add(&out[0], &t1, &t2);

        iv_pow_ui(&t1, r, 3); iv_mul(&t1, &three, &t1); iv_mul(&t1, &t1, &ctx->S6);
        iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &five);
        iv_mul(&t2, &st->Z[0], &s); iv_add(&out[2], &t1, &t2);
    } else {
        iv_pow_ui(&t1, r, 7); iv_mul(&t1, &seven, &t1); iv_mul(&t1, &t1, &ctx->S6);
        iv_div(&t1, &one, &t1);
        iv_mul(&t2, &c14, &t1); iv_sqrt(&t2, &t2);
        iv_sqrt(&t1, &t1); iv_set_frac_si(&c14, 28, 9); iv_mul(&t1, &c14, &t1);

        iv_mul(&c14, &st->Z[2], &s);
        iv_add(&out[1], &t2, &c14);
        iv_mul(&c14, &ctx->sq3, &c14); iv_add(&out[0], &t1, &c14);

        iv_pow_ui(&t1, r, 5); iv_set_si(&c14, 15); iv_mul(&t1, &c14, &t1); iv_mul(&t1, &t1, &ctx->S6);
        iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1);
        iv_mul(&t2, &st->Z[1], &s); iv_add(&out[2], &t1, &t2);
    }
    iv_clear(&s); iv_clear(&one); iv_clear(&three); iv_clear(&five); iv_clear(&seven); iv_clear(&c14);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_NX_m1(iv_t out[3], const s11_ctx_t *ctx, const s10_state_t *st, const iv_t *r) {
    iv_t one, seven, c14, c15, t1, t2;
    iv_init(&one); iv_init(&seven); iv_init(&c14); iv_init(&c15); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&seven, 7); iv_set_si(&c14, 14); iv_set_si(&c15, 15);

    iv_pow_ui(&t1, r, 7); iv_mul(&t1, &seven, &t1); iv_mul(&t1, &t1, &ctx->S6);
    iv_div(&t1, &one, &t1);
    iv_mul(&t2, &c14, &t1); iv_sqrt(&t2, &t2); iv_add(&out[1], &t2, &st->tcop2);

    iv_sqrt(&t1, &t1); iv_set_frac_si(&t2, 28, 9); iv_mul(&t1, &t2, &t1);
    iv_mul(&t2, &ctx->sq3, &st->tcop2); iv_add(&out[0], &t1, &t2);

    iv_pow_ui(&t1, r, 5); iv_mul(&t1, &c15, &t1); iv_mul(&t1, &t1, &ctx->S6);
    iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1); iv_add(&out[2], &t1, &st->tcop1);

    iv_clear(&one); iv_clear(&seven); iv_clear(&c14); iv_clear(&c15); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_NX_vol(
    iv_t out[3], const s11_ctx_t *ctx, const s10_state_t *st,
    int m, const iv_t *r, const iv_t *V_cover
) {
    if (m == 1) {
        s10_NX_m1(out, ctx, st, r);
        return;
    }
    iv_t s, one, three, five, t1, t2;
    iv_init(&s); iv_init(&one); iv_init(&three); iv_init(&five); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&three, 3); iv_set_si(&five, 5);
    iv_sqrt(&s, V_cover);

    iv_pow_ui(&t1, r, 5); iv_mul(&t1, &five, &t1); iv_mul(&t1, &t1, &ctx->S6);
    iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1);
    iv_add(&out[1], &t1, &st->tcop1);
    iv_mul(&t1, &t1, &ctx->g57); iv_mul(&t2, &ctx->sq3, &st->tcop1); iv_add(&out[0], &t1, &t2);

    iv_pow_ui(&t1, r, 3); iv_mul(&t1, &three, &t1); iv_mul(&t1, &t1, &ctx->S6);
    iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &five);
    iv_mul(&t2, &st->zX0, &s); iv_add(&out[2], &t1, &t2);

    iv_clear(&s); iv_clear(&one); iv_clear(&three); iv_clear(&five); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_ext(
    iv_t out[4], const s11_ctx_t *ctx, const s10_state_t *st,
    const iv_t *D, const iv_t *R
) {
    iv_t D2, h, q14, r05, q, rho, w[4], mult, four, eight, pad, t1, t2;
    iv_init(&D2); iv_init(&h); iv_init(&q14); iv_init(&r05); iv_init(&q); iv_init(&rho);
    iv_init(&mult); iv_init(&four); iv_init(&eight); iv_init(&pad); iv_init(&t1); iv_init(&t2);
    for (int i = 0; i < 4; i++) { iv_init(&w[i]); iv_set_si(&out[i], 0); }

    iv_sqr(&D2, D); iv_div(&h, D, &ctx->sq2);
    iv_set_frac_si(&q14, 1, 4); iv_set_frac_si(&r05, 1, 20);
    iv_set_si(&four, 4); iv_set_si(&eight, 8); iv_set_str(&pad, "1e-5");

    for (int idx = 0; idx < 11; idx++) {
        long m_c;
        if (idx == 0) { iv_add(&q, &D2, &q14); iv_sub(&q, &q, D); m_c = 1; }
        else if (idx == 1) { iv_add(&q, &D2, &q14); iv_sub(&q, &q, &h); m_c = 3; }
        else if (idx == 2) { iv_add(&q, &D2, &q14); m_c = 4; }
        else {
            int n = idx - 1;
            iv_set_si(&t1, n); iv_div(&t2, &t1, &four); iv_add(&q, &D2, &t2);
            iv_sqrt(&t1, &t1); iv_mul(&t1, D, &t1); iv_sub(&q, &q, &t1);
            m_c = s11_R4(n);
        }
        if (!m_c) continue;
        iv_sqrt(&rho, &q); iv_sub(&rho, &rho, R);
        iv_require(mpfr_greater_p(rho.lo, r05.hi), "s10_ext: rho > 0.05");
        s10_line(w, ctx, &rho, 160);
        iv_set_si(&mult, m_c);
        for (int i = 0; i < 4; i++) {
            iv_mul(&t1, &mult, &w[i]); iv_add(&out[i], &out[i], &t1);
        }
    }
    for (int i = 0; i < 4; i++) {
        iv_add(&t1, &st->per[i], &st->XR[i]); iv_div(&t1, &t1, &eight);
        iv_add(&out[i], &out[i], &t1); iv_add(&out[i], &out[i], &pad);
        iv_up_point(&out[i], &out[i]);
        iv_clear(&w[i]);
    }
    iv_clear(&D2); iv_clear(&h); iv_clear(&q14); iv_clear(&r05); iv_clear(&q); iv_clear(&rho);
    iv_clear(&mult); iv_clear(&four); iv_clear(&eight); iv_clear(&pad); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_extA(
    iv_t out[4], const s11_ctx_t *ctx, const s10_state_t *st, const iv_t *R
) {
    long c[61], nc[61], one_[61];
    memset(one_, 0, sizeof(one_));
    for (int q = 0; q < 8; q++) one_[q * q] = 1;
    memset(c, 0, sizeof(c)); c[0] = 1;
    for (int d = 0; d < 4; d++) {
        memset(nc, 0, sizeof(nc));
        for (int m = 0; m <= 60; m++) {
            long s = 0;
            for (int k = 0; k <= m; k++) if (one_[k]) s += c[m - k];
            nc[m] = s;
        }
        memcpy(c, nc, sizeof(c));
    }

    iv_t rho, w[4], mult, four, eight, pad, t1;
    iv_init(&rho); iv_init(&mult); iv_init(&four); iv_init(&eight); iv_init(&pad); iv_init(&t1);
    for (int i = 0; i < 4; i++) { iv_init(&w[i]); iv_set_si(&out[i], 0); }
    iv_set_si(&four, 4); iv_set_si(&eight, 8); iv_set_str(&pad, "1e-5");

    for (int N_ = 1; N_ <= 60; N_++) {
        if (!c[N_]) continue;
        iv_set_si(&t1, N_); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &four); iv_sub(&rho, &t1, R);
        s10_line(w, ctx, &rho, 160);
        iv_set_si(&mult, c[N_]);
        for (int i = 0; i < 4; i++) {
            iv_mul(&t1, &mult, &w[i]); iv_add(&out[i], &out[i], &t1);
        }
    }
    for (int i = 0; i < 4; i++) {
        iv_add(&t1, &st->per[i], &st->XR[i]); iv_div(&t1, &t1, &eight);
        iv_add(&out[i], &out[i], &t1); iv_add(&out[i], &out[i], &pad);
        iv_up_point(&out[i], &out[i]);
        iv_clear(&w[i]);
    }
    iv_clear(&rho); iv_clear(&mult); iv_clear(&four); iv_clear(&eight); iv_clear(&pad); iv_clear(&t1);
}

static inline void s10_srf(iv_t out[3], const s11_ctx_t *ctx, int m, const iv_t *d, const iv_t *R) {
    const int nt = 220;
    iv_t *te = (iv_t *)calloc((size_t)(nt + 1), sizeof(iv_t));
    iv_require(te != NULL, "calloc te s10_srf");
    for (int i = 0; i <= nt; i++) iv_init(&te[i]);
    s11_build_tgrid(te, d, nt, "0.02", "40");
    s10_shell_t(out, ctx, m, d, R, te, nt);
    for (int i = 0; i <= nt; i++) iv_clear(&te[i]);
    free(te);
}

static inline void s10_srf_max_core(iv_t out[3], const s11_ctx_t *ctx, int m, const iv_t *d) {
    const int nt = 220;
    iv_t *te = (iv_t *)calloc((size_t)(nt + 1), sizeof(iv_t));
    iv_require(te != NULL, "calloc te s10_srf_max_core");
    for (int i = 0; i <= nt; i++) iv_init(&te[i]);
    s11_build_tgrid(te, d, nt, "0.02", "40");
    s10_shell_t_max_le(out, ctx, m, d, "1/20", te, nt, 25);
    for (int i = 0; i <= nt; i++) iv_clear(&te[i]);
    free(te);
}

/* Pure-rational + MPFR-192 4D boxes(m, d0_num/d0_den) at a = 1/300 (EH starts at 2*a = 1/150!) */
static inline void s10_boxes(
    iv_t *out, const s11_ctx_t *ctx, const s10_state_t *st,
    int m, long d0_num, long d0_den
) {
    mpq_t d0_q, d0_2, ds_q[75], ds_2[75], rs_q[123], rs_p05_2[123], lo_2a, q05, tmp_q;
    mpq_init(d0_q); mpq_init(d0_2); mpq_init(lo_2a); mpq_init(q05); mpq_init(tmp_q);
    mpq_set_si(d0_q, d0_num, (unsigned long)d0_den); mpq_canonicalize(d0_q);
    mpq_mul(d0_2, d0_q, d0_q);
    mpq_set_si(lo_2a, 1, 150); /* 2 * a = 1/150 */
    mpq_set_si(q05, 1, 20);

    iv_t T[75], L[123], rq_iv, w[4], worst, pad, t1, t2;
    iv_init(&rq_iv); iv_init(&worst); iv_init(&pad); iv_init(&t1); iv_init(&t2);
    for (int k = 0; k < 4; k++) iv_init(&w[k]);
    for (int i = 0; i < 75; i++) {
        mpq_init(ds_q[i]); mpq_init(ds_2[i]); iv_init(&T[i]);
        mpq_set_si(ds_q[i], 140 + 5 * i, 1000); mpq_canonicalize(ds_q[i]);
        mpq_mul(ds_2[i], ds_q[i], ds_q[i]);
        s10_T1(&t1, NULL, NULL, ctx, m, ds_q[i], 2, 5, 110);
        s10_EH(&t2, ctx, m, ds_q[i], lo_2a, 14, 80);
        iv_add(&T[i], &t1, &t2); iv_up_point(&T[i], &T[i]);
        if (i > 0) iv_require(mpfr_greater_p(T[i - 1].lo, T[i].hi), "boxes: T table strictly decreases");
    }
    for (int i = 0; i < 123; i++) {
        mpq_init(rs_q[i]); mpq_init(rs_p05_2[i]); iv_init(&L[i]);
        mpq_set_si(rs_q[i], 70 + 10 * i, 1000); mpq_canonicalize(rs_q[i]);
        mpq_add(tmp_q, rs_q[i], q05);
        mpq_mul(rs_p05_2[i], tmp_q, tmp_q);
        iv_set_q(&rq_iv, rs_q[i]);
        s10_line(w, ctx, &rq_iv, 160);
        iv_set_si(&t1, 0);
        for (int j = 0; j < 3; j++) {
            iv_mul(&t2, &st->MA[j], &w[m + j]); iv_add(&t1, &t1, &t2);
        }
        iv_up_point(&L[i], &t1);
        if (i > 0) iv_require(mpfr_greater_p(L[i - 1].lo, L[i].hi), "boxes: L table strictly decreases");
    }

    /* Notice all rational denominators in 4D boxes are 6400! Compare numerators * d0_den^2 in exact long! */
    /* Even cleaner: exact integer numerator comparison over denominator 6400 * 1000^2:
     *   ds_2[idx] = (140 + 5*idx)^2 / 1000000
     *   rs_p05_2[idx] = (120 + 10*idx)^2 / 1000000
     *   r2_q = num_6400 / 6400 => r2_q * 64000000 = num_6400 * 10000, while ds_2 * 64000000 = (140 + 5*idx)^2 * 64! */
    long d0_2_scaled = (d0_num * d0_num * 64000000L) / (d0_den * d0_den);
    /* Verify d0_den divides 100 so d0_2_scaled is exact */
    iv_require((100L % d0_den) == 0, "boxes d0_den divides 100");
    long ds2_sc[75], rsp2_sc[123];
    for (int i = 0; i < 75; i++) { long u = 140L + 5L * i; ds2_sc[i] = u * u * 64L; }
    for (int i = 0; i < 123; i++) { long u = 120L + 10L * i; rsp2_sc[i] = u * u * 64L; }

    iv_set_si(&worst, 0);
    iv_set_str(&pad, m ? "1e-3" : "1e-5");

    for (int i = 0; i < 20; i++) {
        for (int j = 0; j <= i; j++) {
            for (int k = 0; k <= j; k++) {
                for (int l = 0; l <= k; l++) {
                    long hi_num = (long)(i + 1) * (i + 1) + (long)(j + 1) * (j + 1)
                                + (long)(k + 1) * (k + 1) + (long)(l + 1) * (l + 1);
                    if (hi_num * 10000L < d0_2_scaled) continue;
                    long lo_sc = ((long)i * i + (long)j * j + (long)k * k + (long)l * l) * 10000L;
                    long eff_sc = (d0_2_scaled > lo_sc) ? d0_2_scaled : lo_sc;
                    int idx_m = 74;
                    while (idx_m > 0 && ds2_sc[idx_m] > eff_sc) idx_m--;
                    iv_require(ds2_sc[idx_m] <= eff_sc, "boxes: main_lookup valid");
                    iv_set(&t1, &T[idx_m]);

                    int coords[4] = {i, j, k, l};
                    long Dd[4][5];
                    for (int c_i = 0; c_i < 4; c_i++) {
                        for (int w_i = -2; w_i <= 2; w_i++) {
                            long a0 = coords[c_i] + 40L * w_i;
                            long a1 = a0 + 1L;
                            if (a0 <= 0 && 0 <= a1) {
                                Dd[c_i][w_i + 2] = 0;
                            } else {
                                long m2 = (a0 * a0 < a1 * a1) ? (a0 * a0) : (a1 * a1);
                                Dd[c_i][w_i + 2] = m2 * 10000L;
                            }
                        }
                    }

                    for (int n0 = -2; n0 <= 2; n0++) {
                        for (int n1 = -2; n1 <= 2; n1++) {
                            for (int n2 = -2; n2 <= 2; n2++) {
                                for (int n3 = -2; n3 <= 2; n3++) {
                                    if (n0 == 0 && n1 == 0 && n2 == 0 && n3 == 0) continue;
                                    long r2_im_sc = Dd[0][n0 + 2] + Dd[1][n1 + 2] + Dd[2][n2 + 2] + Dd[3][n3 + 2];
                                    int idx_im;
                                    if (rsp2_sc[122] <= r2_im_sc) {
                                        idx_im = 122;
                                    } else {
                                        int lo_b = 0, hi_b = 122;
                                        while (lo_b < hi_b) {
                                            int mid = (lo_b + hi_b + 1) / 2;
                                            if (rsp2_sc[mid] <= r2_im_sc) lo_b = mid;
                                            else hi_b = mid - 1;
                                        }
                                        idx_im = lo_b;
                                    }
                                    iv_require(rsp2_sc[idx_im] <= r2_im_sc, "boxes: im_lookup valid");
                                    iv_add(&t1, &t1, &L[idx_im]);
                                    iv_up_point(&t1, &t1);
                                }
                            }
                        }
                    }
                    iv_add(&t1, &t1, &pad);
                    iv_max(&worst, &worst, &t1);
                }
            }
        }
    }
    iv_up_point(out, &worst);

    for (int i = 0; i < 75; i++) { mpq_clear(ds_q[i]); mpq_clear(ds_2[i]); iv_clear(&T[i]); }
    for (int i = 0; i < 123; i++) { mpq_clear(rs_q[i]); mpq_clear(rs_p05_2[i]); iv_clear(&L[i]); }
    for (int k = 0; k < 4; k++) iv_clear(&w[k]);
    iv_clear(&rq_iv); iv_clear(&worst); iv_clear(&pad); iv_clear(&t1); iv_clear(&t2);
    mpq_clear(d0_q); mpq_clear(d0_2); mpq_clear(lo_2a); mpq_clear(q05); mpq_clear(tmp_q);
}

#endif /* G2_STEP10_BOXES_TCOP_MPFR_H */
