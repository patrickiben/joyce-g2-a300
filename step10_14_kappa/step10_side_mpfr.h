#ifndef G2_STEP10_SIDE_MPFR_H
#define G2_STEP10_SIDE_MPFR_H

/*
 * Step 10 Outward-Rounded MPFR-192 Green-Sphere Side Terms (core_repaired.py Sections 3.9-3.13)
 * at a = 1/300:
 *   - im_T, supim, cores, SV, second, shift
 *   - parseval (via proved s11_nicholson_cj_upper), tailz, xfield, side(m, Rp, BXm)
 *
 * NEVER compile with -ffast-math.
 */

#include "step10_boxes_tcop_mpfr.h"

static inline void s10_im_T(
    iv_t *out, const s11_ctx_t *ctx, const s10_state_t *st,
    const iv_t *z0, const iv_t *z1
) {
    iv_t t1, t2;
    iv_init(&t1); iv_init(&t2);
    /* e1 * ((C3*sqrt(3) + C4b)*cF*z1*sqrt(2)*Dq_clamp + C4a*sF*z0*sqrt(2)*Dq
             + C4a*A*sqrt(3)*z1*sF1 + C4b*sqrt(3)*z1*cF*Lg) */
    iv_mul(&t1, &ctx->C3, &ctx->sq3); iv_add(&t1, &t1, &ctx->C4b);
    iv_mul(&t1, &t1, &st->cF); iv_mul(&t1, &t1, z1);
    iv_mul(&t1, &t1, &ctx->sq2); iv_mul(&t1, &t1, &st->Dq_clamp);

    iv_mul(&t2, &ctx->C4a, &st->sF); iv_mul(&t2, &t2, z0);
    iv_mul(&t2, &t2, &ctx->sq2); iv_mul(&t2, &t2, &st->Dq);
    iv_add(&t1, &t1, &t2);

    iv_mul(&t2, &ctx->C4a, &st->A); iv_mul(&t2, &t2, &ctx->sq3);
    iv_mul(&t2, &t2, z1); iv_mul(&t2, &t2, &st->sF1);
    iv_add(&t1, &t1, &t2);

    iv_mul(&t2, &ctx->C4b, &ctx->sq3); iv_mul(&t2, &t2, z1);
    iv_mul(&t2, &t2, &st->cF); iv_mul(&t2, &t2, &st->Lg);
    iv_add(&t1, &t1, &t2);

    iv_mul(out, &st->e1, &t1);
    iv_up_point(out, out);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_supim(
    iv_t out[3], const s11_ctx_t *ctx, const s10_state_t *st, const iv_t *Rp
) {
    iv_t ds2[9], d_, r15, half, q14, c08, rho, rho2, r2, r_, q_, mult, five, seven, two, pad, t1, t2;
    for (int i = 0; i < 9; i++) { iv_init(&ds2[i]); iv_set_frac_si(&ds2[i], i * i, 16); }
    iv_init(&d_); iv_init(&r15); iv_init(&half); iv_init(&q14); iv_init(&c08);
    iv_init(&rho); iv_init(&rho2); iv_init(&r2); iv_init(&r_); iv_init(&q_); iv_init(&mult);
    iv_init(&five); iv_init(&seven); iv_init(&two); iv_init(&pad); iv_init(&t1); iv_init(&t2);

    iv_set_frac_si(&r15, 3, 20); iv_set_frac_si(&half, 1, 2); iv_set_frac_si(&q14, 1, 4);
    iv_set_str(&c08, "0.08"); iv_set_si(&two, 2); iv_set_si(&five, 5); iv_set_si(&seven, 7);
    iv_set_str(&pad, "1e-2");
    iv_add(&d_, &r15, Rp);
    for (int j = 0; j < 3; j++) iv_set_si(&out[j], 0);

    for (int idx = 0; idx < 26; idx++) {
        long m_c;
        if (idx == 0) { iv_sub(&rho, &half, &d_); m_c = 1; }
        else if (idx == 1) {
            iv_sqr(&t1, Rp); iv_add(&t1, &t1, &q14);
            iv_div(&t2, Rp, &ctx->sq2); iv_sub(&t1, &t1, &t2);
            iv_sqrt(&t1, &t1); iv_sub(&rho, &t1, &r15); m_c = 3;
        } else if (idx == 2) {
            iv_sqr(&t1, Rp); iv_add(&t1, &t1, &q14);
            iv_sqrt(&t1, &t1); iv_sub(&rho, &t1, &r15); m_c = 4;
        }
        else {
            int n = idx - 1; /* n = 2..24 */
            iv_set_si(&t1, n); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &two);
            iv_sub(&rho, &t1, &d_); m_c = s11_R4(n);
        }
        if (!m_c) continue;
        iv_require(mpfr_sgn(rho.lo) > 0, "s10_supim rho > 0");
        iv_sqr(&rho2, &rho);
        iv_set_si(&mult, m_c);

        for (int i1 = 0; i1 < 9; i1++) {
            for (int i2 = 0; i2 < 9; i2++) {
                for (int i3 = 0; i3 < 9; i3++) {
                    iv_add(&r2, &rho2, &ds2[i1]);
                    iv_add(&r2, &r2, &ds2[i2]);
                    iv_add(&r2, &r2, &ds2[i3]);
                    iv_sqrt(&r_, &r2);
                    iv_div(&t1, &r2, &c08);
                    s11_gam_norm(&q_, 4, &t1);
                    iv_mul(&q_, &q_, &mult); iv_div(&q_, &q_, &ctx->S6);

                    iv_pow_ui(&t1, &r_, 5); iv_mul(&t2, &five, &t1); iv_div(&t2, &q_, &t2); iv_add(&out[0], &out[0], &t2);
                    iv_mul(&t1, &t1, &r_); iv_div(&t2, &q_, &t1); iv_add(&out[1], &out[1], &t2);
                    iv_mul(&t1, &t1, &r_); iv_mul(&t2, &seven, &q_); iv_div(&t2, &t2, &t1); iv_add(&out[2], &out[2], &t2);
                }
            }
        }
    }
    iv_set_str(&t1, "2.2"); iv_sqr(&t1, &t1); iv_div(&t1, &t1, &c08);
    s11_gam_norm(&t2, 4, &t1); iv_set_str(&t1, "1e12"); iv_mul(&t2, &t2, &t1);
    iv_require_lt_exact(&t2, "1e-3", "supim tail < 1e-3");

    for (int j = 0; j < 3; j++) {
        iv_add(&out[j], &out[j], &st->per[j]);
        iv_add(&out[j], &out[j], &st->XR[j]);
        iv_add(&out[j], &out[j], &pad);
        iv_up_point(&out[j], &out[j]);
    }

    for (int i = 0; i < 9; i++) iv_clear(&ds2[i]);
    iv_clear(&d_); iv_clear(&r15); iv_clear(&half); iv_clear(&q14); iv_clear(&c08);
    iv_clear(&rho); iv_clear(&rho2); iv_clear(&r2); iv_clear(&r_); iv_clear(&q_); iv_clear(&mult);
    iv_clear(&five); iv_clear(&seven); iv_clear(&two); iv_clear(&pad); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_SV(
    iv_t *out, const s11_ctx_t *ctx, const iv_t *c, const iv_t *s1,
    const iv_t *K0, const iv_t *K1
) {
    iv_t r05, two, pi2, t1, t2;
    iv_init(&r05); iv_init(&two); iv_init(&pi2); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&r05, 1, 20); iv_set_si(&two, 2); iv_sqr(&pi2, &ctx->pi_iv);

    iv_set_str(&t1, "4.5"); iv_add(&t1, &ctx->C3, &t1); iv_mul(&t1, &t1, &ctx->sq3);
    iv_add(&t1, &t1, &ctx->C4b); iv_mul(&t1, &t1, c); iv_mul(&t1, &t1, K1);
    iv_mul(&t2, &ctx->C4a, s1); iv_mul(&t2, &t2, K0);
    iv_add(&t1, &t1, &t2);

    iv_pow_ui(&t2, &r05, 3); iv_mul(&t2, &two, &t2); iv_mul(&t2, &pi2, &t2);
    iv_mul(out, &t2, &t1);
    iv_clear(&r05); iv_clear(&two); iv_clear(&pi2); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_cores(
    iv_t *out, const s11_ctx_t *ctx, const s10_state_t *st,
    int m, const iv_t *d1, const iv_t *d2
) {
    int j = m + 1;
    iv_t r05, sm[3], exA[4], ex1[4], two, t1, t2;
    iv_init(&r05); iv_init(&two); iv_init(&t1); iv_init(&t2);
    for (int k = 0; k < 3; k++) iv_init(&sm[k]);
    for (int k = 0; k < 4; k++) { iv_init(&exA[k]); iv_init(&ex1[k]); }
    iv_set_frac_si(&r05, 1, 20); iv_set_si(&two, 2);

    s10_srf_max_core(sm, ctx, m, d2);
    s10_extA(exA, ctx, st, &r05);
    s10_ext(ex1, ctx, st, d1, &r05);

    iv_add(&t1, &sm[1], &exA[j]);     iv_mul(&t1, &st->cg1, &t1);
    iv_add(&t2, &sm[0], &exA[j - 1]); iv_mul(&t2, &st->cg0, &t2);
    iv_add(&t1, &t1, &t2); iv_mul(out, &two, &t1);

    iv_mul(&t1, &st->cg1, &ex1[j]); iv_add(out, out, &t1);
    iv_mul(&t1, &st->cg0, &ex1[j - 1]); iv_add(out, out, &t1);
    iv_up_point(out, out);

    for (int k = 0; k < 3; k++) iv_clear(&sm[k]);
    for (int k = 0; k < 4; k++) { iv_clear(&exA[k]); iv_clear(&ex1[k]); }
    iv_clear(&r05); iv_clear(&two); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_second(
    iv_t *out, const s11_ctx_t *ctx, const s10_state_t *st, int m, const iv_t *Rp
) {
    iv_t e_[42], RH, r10, r15, r05, lim_cc, acc, one, two, three, five, seven, c15, c42, c49, c75;
    iv_t b0, b1, b2, b3, mg, Mv, nz, n0, n_far[3], t1, t2, t3;
    for (int i = 0; i < 42; i++) iv_init(&e_[i]);
    iv_init(&RH); iv_init(&r10); iv_init(&r15); iv_init(&r05); iv_init(&lim_cc); iv_init(&acc);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&five); iv_init(&seven);
    iv_init(&c15); iv_init(&c42); iv_init(&c49); iv_init(&c75);
    iv_init(&b0); iv_init(&b1); iv_init(&b2); iv_init(&b3);
    iv_init(&mg); iv_init(&Mv); iv_init(&nz); iv_init(&n0);
    for (int k = 0; k < 3; k++) iv_init(&n_far[k]);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&RH, 3, 20000); /* 1.5e-4 */
    iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&r10, 1, 10); iv_set_frac_si(&r15, 3, 20);
    iv_set_str(&lim_cc, "0.0101");
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&five, 5);
    iv_set_si(&seven, 7); iv_set_si(&c15, 15); iv_set_si(&c42, 42); iv_set_si(&c49, 49); iv_set_si(&c75, 75);

    iv_set(&e_[0], &RH); iv_up_point(&e_[0], &e_[0]);
    int cnt = 1;
    for (int i = 1; i < 40; i++) {
        iv_mul(&t1, &e_[cnt - 1], &st->lam); iv_up_point(&t1, &t1);
        if (!mpfr_less_p(t1.hi, r10.lo)) break;
        iv_set(&e_[cnt++], &t1);
    }
    iv_set(&e_[cnt++], &r10);
    iv_set_si(&acc, 0);

    for (int step = -1; step < cnt - 1; step++) {
        const iv_t *rv = (step < 0) ? &e_[0] : &e_[step + 1];
        if (mpfr_lessequal_p(rv->hi, lim_cc.lo)) {
            iv_sub(&t1, Rp, rv); iv_add(&t2, Rp, rv);
            s10_cmax(&b0, ctx, &t1, &t2, 0);
            s10_cmax(&b1, ctx, &t1, &t2, 1);
            s11_c0E(&b2, ctx, &t1);
            s11_sE(&b3, ctx, &t1);
        } else {
            iv_set(&b0, &st->C0m); iv_set(&b1, &st->C1m);
            s11_c0E(&b2, ctx, &r05); s11_sE(&b3, ctx, &r05);
        }
        s10_Mg(&mg, st, Rp, rv);
        iv_mul(&t1, &five, &mg); iv_add(&t1, &t1, &one); iv_mul(&t1, &t1, &ctx->sq3);
        iv_mul(&t2, &c15, &mg); iv_add(&Mv, &t1, &t2);

        iv_mul(&t1, &b1, &b2); iv_mul(&t2, &b0, &b3); iv_add(&t3, &t1, &t2); /* b1*b2 + b0*b3 */

        if (step < 0) {
            if (m) {
                iv_set_si(&nz, 3);
                iv_div(&n0, &RH, &seven);
            } else {
                iv_div(&nz, &RH, &seven);
                iv_sqr(&t1, &RH); iv_div(&n0, &t1, &five);
            }
            iv_mul(&t1, &b0, &b2); iv_mul(&t1, &t1, &nz);
            iv_mul(&t2, &t3, &n0); iv_add(&t1, &t1, &t2); iv_mul(&t1, &Mv, &t1);
            iv_mul(&t2, &t3, &c15); iv_mul(&t2, &t2, &st->AU); iv_mul(&t2, &t2, &nz);
            iv_add(&acc, &t1, &t2);
        } else {
            const iv_t *U = &e_[step], *W_ = &e_[step + 1];
            if (m) {
                iv_pow_ui(&t1, U, 7); iv_div(&t1, &one, &t1);
                iv_pow_ui(&t2, W_, 7); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
                iv_mul(&t1, &c42, &t1); iv_div(&t1, &t1, &seven); iv_div(&t1, &t1, &ctx->S6);
                iv_sqrt(&nz, &t1);

                iv_pow_ui(&t1, U, 5); iv_div(&t1, &one, &t1);
                iv_pow_ui(&t2, W_, 5); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
                iv_div(&t1, &t1, &five); iv_div(&t1, &t1, &ctx->S6);
                iv_sqrt(&n0, &t1);
            } else {
                iv_pow_ui(&t1, U, 5); iv_div(&t1, &one, &t1);
                iv_pow_ui(&t2, W_, 5); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
                iv_div(&t1, &t1, &five); iv_div(&t1, &t1, &ctx->S6);
                iv_sqrt(&nz, &t1);

                iv_pow_ui(&t1, U, 3); iv_div(&t1, &one, &t1);
                iv_pow_ui(&t2, W_, 3); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
                iv_div(&t1, &t1, &c75); iv_div(&t1, &t1, &ctx->S6);
                iv_sqrt(&n0, &t1);
            }
            iv_mul(&t1, &b0, &b2); iv_mul(&t1, &t1, &nz);
            iv_mul(&t2, &t3, &n0); iv_add(&t1, &t1, &t2); iv_mul(&t1, &Mv, &t1);
            iv_mul(&t2, &t3, &c15); iv_mul(&t2, &t2, &st->AU); iv_mul(&t2, &t2, &nz);
            iv_add(&t1, &t1, &t2);
            s10_Bv(&t2, ctx, W_); iv_sqrt(&t2, &t2); iv_mul(&t1, &t2, &t1);
            iv_add(&acc, &acc, &t1);
        }
    }

    s10_vq(&t1, ctx, &r05, &r15); iv_mul(&t1, &two, &t1);
    s10_NX_vol(n_far, ctx, st, m, &r10, &t1);
    s11_c0E(&b2, ctx, &r05); s11_sE(&b3, ctx, &r05);
    iv_mul(&t1, &st->C1m, &b2); iv_mul(&t2, &st->C0m, &b3); iv_add(&t3, &t1, &t2);

    iv_mul(&t1, &five, &st->Lx); iv_add(&t1, &t1, &st->one_v); iv_mul(&t1, &t1, &ctx->sq3);
    iv_mul(&t2, &c15, &st->Lgx); iv_add(&t1, &t1, &t2); iv_mul(&t1, &ctx->sq2, &t1);

    iv_mul(&t2, &st->C0m, &b2); iv_mul(&t2, &t2, &n_far[1]);
    iv_mul(&nz, &t3, &n_far[2]); iv_add(&t2, &t2, &nz);
    iv_mul(&t1, &t1, &t2);

    iv_mul(&t2, &t3, &c15); iv_mul(&t2, &t2, &st->A); iv_mul(&t2, &t2, &ctx->sq2);
    iv_mul(&t2, &t2, &st->one_v); iv_mul(&t2, &t2, &n_far[1]);
    iv_add(&t1, &t1, &t2);
    iv_add(&acc, &acc, &t1);

    iv_mul(&acc, &st->e1, &acc); iv_mul(out, &c49, &acc);
    iv_up_point(out, out);

    for (int i = 0; i < 42; i++) iv_clear(&e_[i]);
    for (int k = 0; k < 3; k++) iv_clear(&n_far[k]);
    iv_clear(&RH); iv_clear(&r10); iv_clear(&r15); iv_clear(&r05); iv_clear(&lim_cc); iv_clear(&acc);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&five); iv_clear(&seven);
    iv_clear(&c15); iv_clear(&c42); iv_clear(&c49); iv_clear(&c75);
    iv_clear(&b0); iv_clear(&b1); iv_clear(&b2); iv_clear(&b3);
    iv_clear(&mg); iv_clear(&Mv); iv_clear(&nz); iv_clear(&n0);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_shift(iv_t *out, const s11_ctx_t *ctx, int m, const iv_t *Rp) {
    const int n = 200;
    iv_t acc, Rp2, c36, c06, one, two, dc, two_pi, c0, c1, w, mx, t1, t2;
    iv_init(&acc); iv_init(&Rp2); iv_init(&c36); iv_init(&c06); iv_init(&one); iv_init(&two);
    iv_init(&dc); iv_init(&two_pi); iv_init(&c0); iv_init(&c1); iv_init(&w); iv_init(&mx);
    iv_init(&t1); iv_init(&t2);
    iv_set_si(&acc, 0); iv_sqr(&Rp2, Rp);
    iv_set_str(&c36, "0.36"); iv_set_str(&c06, "0.6");
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_frac_si(&dc, 2, n);
    iv_div(&two_pi, &two, &ctx->pi_iv);

    for (int i = 0; i < n; i++) {
        iv_set_frac_si(&c0, -n + 2 * i, n);
        iv_set_frac_si(&c1, -n + 2 * (i + 1), n);
        if (2 * i <= n && n <= 2 * (i + 1)) {
            iv_set_si(&t1, 1);
        } else {
            iv_sqr(&t1, &c0); iv_sub(&t1, &one, &t1);
            iv_sqr(&t2, &c1); iv_sub(&t2, &one, &t2);
            iv_max(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
        }
        iv_mul(&w, &two_pi, &t1); iv_mul(&w, &w, &dc);

        iv_set_si(&mx, 0);
        for (int e = 0; e < 2; e++) {
            const iv_t *c = (e == 0) ? &c0 : &c1;
            iv_sqr(&t1, c); iv_sub(&t1, &one, &t1); iv_mul(&t1, &Rp2, &t1);
            iv_sub(&t1, &c36, &t1); iv_sqrt(&t1, &t1);
            iv_mul(&t2, Rp, c); iv_sub(&t1, &t1, &t2); /* rho */
            if (m) {
                iv_div(&t1, &t1, &c06); iv_log(&t1, &t1); iv_abs(&t1, &t1);
            } else {
                iv_sub(&t1, &t1, &c06); iv_abs(&t1, &t1);
            }
            iv_max(&mx, &mx, &t1);
        }
        iv_mul(&t1, &w, &mx); iv_add(&acc, &acc, &t1);
    }
    iv_up_point(out, &acc);

    iv_clear(&acc); iv_clear(&Rp2); iv_clear(&c36); iv_clear(&c06); iv_clear(&one); iv_clear(&two);
    iv_clear(&dc); iv_clear(&two_pi); iv_clear(&c0); iv_clear(&c1); iv_clear(&w); iv_clear(&mx);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_parseval(iv_t *out, const s11_ctx_t *ctx, int m) {
    int nu = m ? 2 : 1;
    iv_t J2, c06, four_pi, s_, z_, jv, Cj, rem, last, n_iv, ratio, pi2_2, one, c20, t1, t2;
    iv_init(&J2); iv_init(&c06); iv_init(&four_pi); iv_init(&s_); iv_init(&z_); iv_init(&jv);
    iv_init(&Cj); iv_init(&rem); iv_init(&last); iv_init(&n_iv); iv_init(&ratio);
    iv_init(&pi2_2); iv_init(&one); iv_init(&c20); iv_init(&t1); iv_init(&t2);

    iv_set_si(&J2, 0); iv_set_str(&c06, "0.6"); iv_set_str(&ratio, "1.2");
    iv_set_si(&one, 1); iv_set_si(&c20, 20);
    iv_set_si(&t1, 4); iv_mul(&four_pi, &t1, &ctx->pi_iv);
    iv_sqr(&pi2_2, &ctx->pi_iv); iv_set_si(&t1, 2); iv_div(&pi2_2, &pi2_2, &t1);

    for (int n = 1; n <= 4000; n++) {
        long r4 = s11_R4(n);
        if (!r4) continue;
        iv_set_si(&t1, n); iv_sqrt(&t1, &t1);
        iv_mul(&s_, &four_pi, &t1);
        iv_mul(&z_, &s_, &c06);
        s11_bessel_j(&jv, nu, &z_);
        if (m) {
            iv_sqr(&t1, &z_); iv_div(&t1, &jv, &t1);
        } else {
            iv_mul(&t1, &z_, &s_); iv_div(&t1, &jv, &t1);
        }
        iv_sqr(&t1, &t1); iv_set_si(&t2, r4); iv_mul(&t1, &t2, &t1);
        iv_add(&J2, &J2, &t1);
    }

    iv_set_si(&n_iv, 4000);
    iv_sqrt(&t1, &n_iv); iv_mul(&t1, &four_pi, &t1); iv_mul(&z_, &t1, &c06);
    /* Proved Nicholson decreasing bound for Cj = z * (J_nu(z)^2 + Y_nu(z)^2) at z_0 ~ 476.86 */
    s11_nicholson_cj_upper(&Cj, nu, &z_);

    iv_set_si(&rem, 0);
    for (int j = 0; j < 160; j++) {
        iv_sqrt(&t1, &n_iv); iv_mul(&s_, &four_pi, &t1); iv_mul(&z_, &s_, &c06);
        iv_mul(&t2, &n_iv, &ratio); iv_sqrt(&t2, &t2); iv_add(&t2, &t2, &one); iv_pow_ui(&t2, &t2, 4);
        iv_sub(&t1, &t1, &one); iv_pow_ui(&t1, &t1, 4); iv_sub(&t2, &t2, &t1);
        iv_mul(&t2, &pi2_2, &t2); iv_mul(&t2, &t2, &Cj); iv_div(&t2, &t2, &z_);
        if (m) {
            iv_pow_ui(&t1, &z_, 4); iv_div(&last, &t2, &t1);
        } else {
            iv_mul(&t1, &z_, &s_); iv_sqr(&t1, &t1); iv_div(&last, &t2, &t1);
        }
        iv_add(&rem, &rem, &last);
        iv_mul(&n_iv, &n_iv, &ratio);
    }
    iv_require_lt_exact(&last, "1e-9", "s10_parseval tail < 1e-9");
    iv_mul(&t1, &c20, &last); iv_add(&J2, &J2, &rem); iv_add(&J2, &J2, &t1);
    iv_up_point(out, &J2);

    iv_clear(&J2); iv_clear(&c06); iv_clear(&four_pi); iv_clear(&s_); iv_clear(&z_); iv_clear(&jv);
    iv_clear(&Cj); iv_clear(&rem); iv_clear(&last); iv_clear(&n_iv); iv_clear(&ratio);
    iv_clear(&pi2_2); iv_clear(&one); iv_clear(&c20); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_tailz_sum(
    iv_t *out, const s11_ctx_t *ctx, int m, const iv_t *Rp
) {
    iv_t J2, ztf, mean_t, sh, te, c06, dR, four_pi, four, two, one, t1_b, ft_acc, ft_last, t1, t2, t3;
    iv_init(&J2); iv_init(&ztf); iv_init(&mean_t); iv_init(&sh); iv_init(&te);
    iv_init(&c06); iv_init(&dR); iv_init(&four_pi); iv_init(&four); iv_init(&two); iv_init(&one);
    iv_init(&t1_b); iv_init(&ft_acc); iv_init(&ft_last);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_str(&c06, "0.6"); iv_set_str(&dR, "0.02");
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4);
    iv_mul(&four_pi, &four, &ctx->pi_iv);

    s10_parseval(&J2, ctx, m);
    iv_sqrt(&t1, &J2); iv_mul(&ztf, &two, &t1);
    if (m) iv_mul(&ztf, &ztf, &ctx->d_4nn);

    if (m) iv_div(&mean_t, &ctx->d_i4, &four);
    else   iv_div(&mean_t, Rp, &four);

    /* c4 = 2 / pi^2 => 2 * pi^2 / 8 * (2 * c4) = 1.0! */
    s10_shift(&sh, ctx, m, Rp);
    if (m) iv_mul(&sh, &ctx->d_4nn, &sh);

    iv_set_si(&te, 0);
    for (int n = 1; n <= 40; n++) {
        int r3 = ctx->R3_cnt[n];
        if (!r3) continue;
        iv_t q, s_shell, u, v, kv;
        iv_init(&q); iv_init(&s_shell); iv_init(&u); iv_init(&v); iv_init(&kv);
        iv_set_si(&t1, n); iv_sqrt(&t1, &t1); iv_mul(&q, &four_pi, &t1);
        iv_set_si(&s_shell, 0);

        for (int i = 0; i < 119; i++) {
            iv_set_si(&t1, i); iv_mul(&t1, &dR, &t1); iv_sub(&u, &c06, Rp); iv_add(&u, &u, &t1);
            iv_add(&v, &u, &dR);
            iv_mul(&t1, &q, &u);
            s11_bessel_k(&kv, m ? 3 : 2, &t1);
            if (m) {
                iv_pow_ui(&t2, &q, 3); iv_set_str(&t3, "2.1");
            } else {
                iv_sqr(&t2, &q); iv_set_str(&t3, "1.42");
            }
            iv_mul(&t2, &t3, &t2); iv_mul(&t2, &t2, &kv);
            iv_pow_ui(&t3, &v, 3); iv_mul(&t2, &t2, &t3); iv_mul(&t2, &dR, &t2);
            /* * (2 * pi^2) / (4 * pi^2 * u) = / (2 * u) */
            iv_mul(&t3, &two, &u); iv_div(&t2, &t2, &t3);
            iv_add(&s_shell, &s_shell, &t2);
        }
        iv_set_si(&t1, r3); iv_sqrt(&t1, &t1);
        if (m) iv_mul(&t1, &t1, &ctx->sq3);
        iv_mul(&s_shell, &t1, &s_shell);
        if (n == 1) iv_set(&t1_b, &s_shell);
        iv_add(&te, &te, &s_shell);
        iv_clear(&q); iv_clear(&s_shell); iv_clear(&u); iv_clear(&v); iv_clear(&kv);
    }

    /* Check q * Rg[-1] > 30 at q = 4*pi, Rg[-1] = 0.6 - Rp + 2.38 */
    iv_set_str(&t1, "2.98"); iv_sub(&t1, &t1, Rp); iv_mul(&t1, &four_pi, &t1);
    iv_require_ge_exact(&t1, "30", "tailz: 4*pi*Rg[-1] >= 30");

    /* Verify T(41) > T(42) and add ftail(T, 41) */
    iv_t T41, T42, base_d;
    iv_init(&T41); iv_init(&T42); iv_init(&base_d);
    iv_sub(&base_d, &c06, Rp); iv_mul(&base_d, &four_pi, &base_d);
    for (int pass = 0; pass < 2; pass++) {
        long nv = pass ? 42 : 41;
        iv_t *dst = pass ? &T42 : &T41;
        iv_set_si(&t1, 3L * nv); iv_sqrt(&t1, &t1);
        iv_set_si(&t2, nv); iv_pow_frac_si(&t3, &t2, 5, 4); iv_mul(&t1, &t1, &t3);
        iv_sqrt(&t2, &t2); iv_sub(&t2, &t2, &one); iv_mul(&t2, &base_d, &t2);
        iv_neg(&t2, &t2); iv_exp(&t2, &t2); iv_mul(dst, &t1, &t2);
    }
    iv_require(mpfr_greater_p(T41.lo, T42.hi), "tailz: T(41) > T(42)");

    iv_set_si(&ft_acc, 0);
    long n_cur = 41;
    for (int j = 0; j < 14; j++) {
        iv_set_si(&t1, 3L * n_cur); iv_sqrt(&t1, &t1);
        iv_set_si(&t2, n_cur); iv_pow_frac_si(&t3, &t2, 5, 4); iv_mul(&t1, &t1, &t3);
        iv_mul(&t1, &t2, &t1); /* n * T(n) */
        iv_sqrt(&t2, &t2); iv_sub(&t2, &t2, &one); iv_mul(&t2, &base_d, &t2);
        iv_neg(&t2, &t2); iv_exp(&t2, &t2);
        iv_mul(&ft_last, &t1, &t2);
        iv_add(&ft_acc, &ft_acc, &ft_last);
        n_cur *= 2;
    }
    iv_require_lt_exact(&ft_last, "1e-30", "tailz: ftail < 1e-30");
    iv_add(&ft_acc, &ft_acc, &ft_last);
    iv_mul(&t1, &t1_b, &ft_acc); iv_add(&te, &te, &t1);
    iv_set_str(&t1, "1.0001"); iv_mul(&te, &te, &t1);

    iv_add(out, &ztf, &mean_t); iv_add(out, out, &sh); iv_add(out, out, &te);
    iv_up_point(out, out);

    iv_clear(&T41); iv_clear(&T42); iv_clear(&base_d);
    iv_clear(&J2); iv_clear(&ztf); iv_clear(&mean_t); iv_clear(&sh); iv_clear(&te);
    iv_clear(&c06); iv_clear(&dR); iv_clear(&four_pi); iv_clear(&four); iv_clear(&two); iv_clear(&one);
    iv_clear(&t1_b); iv_clear(&ft_acc); iv_clear(&ft_last);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_xfield(
    iv_t *out, const s11_ctx_t *ctx, const s10_state_t *st, int m, const iv_t *Rp
) {
    iv_t r15, c, s1, sq2VX, L2f, L1f, r_cur, r_nxt, ratio, lim30, pi2, pi2_2;
    iv_t n1, n2, n3, s_n3, r0, L2_sE, one, two, three, four, five, t1, t2, t3;
    iv_init(&r15); iv_init(&c); iv_init(&s1); iv_init(&sq2VX); iv_init(&L2f); iv_init(&L1f);
    iv_init(&r_cur); iv_init(&r_nxt); iv_init(&ratio); iv_init(&lim30); iv_init(&pi2); iv_init(&pi2_2);
    iv_init(&n1); iv_init(&n2); iv_init(&n3); iv_init(&s_n3); iv_init(&r0); iv_init(&L2_sE);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&five);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4); iv_set_si(&five, 5);
    iv_set_frac_si(&r15, 3, 20); iv_set_str(&ratio, "1.02"); iv_set_si(&lim30, 30);
    iv_sqr(&pi2, &ctx->pi_iv); iv_div(&pi2_2, &pi2, &two);

    s11_c0E(&c, ctx, &r15);
    s11_sE(&s1, ctx, &r15);
    iv_mul(&t1, &two, &st->VX); iv_sqrt(&sq2VX, &t1);
    iv_mul(&t1, &ctx->sq2, &st->EN); iv_add(&L2f, &sq2VX, &t1);

    iv_set_si(&L1f, 0);
    iv_set(&r_cur, &r15); iv_lo_point(&r_cur, &r_cur);
    while (mpfr_less_p(r_cur.lo, lim30.hi)) {
        iv_mul(&r_nxt, &r_cur, &ratio); iv_up_point(&r_nxt, &r_nxt);
        iv_pow_ui(&t1, &r_nxt, 4); iv_pow_ui(&t2, &r_cur, 4); iv_sub(&t1, &t1, &t2);
        iv_mul(&t1, &pi2_2, &t1);
        s11_sE(&t2, ctx, &r_cur); iv_mul(&t1, &t1, &t2);
        iv_sub(&t2, &r_cur, Rp);
        if (m) {
            iv_pow_ui(&t2, &t2, 4); iv_mul(&t2, &ctx->S6, &t2);
            iv_set_frac_si(&t3, 8, 15); iv_mul(&t3, &t3, &ctx->pi_iv);
            iv_mul(&t3, &t3, &ctx->sq3); iv_mul(&t3, &t3, &ctx->sq42);
            iv_div(&t2, &t3, &t2);
        } else {
            iv_pow_ui(&t2, &t2, 3); iv_mul(&t2, &four, &t2); iv_mul(&t2, &ctx->S6, &t2);
            iv_div(&t2, &pi2, &t2);
        }
        iv_mul(&t1, &t1, &t2); iv_add(&L1f, &L1f, &t1);
        iv_set(&r_cur, &r_nxt);
    }
    iv_set_str(&t1, "1e-6"); iv_add(&L1f, &L1f, &t1);

    iv_sub(&r0, &r15, Rp);
    if (m == 1) {
        iv_t nx[3]; for (int k = 0; k < 3; k++) iv_init(&nx[k]);
        s10_NX_m1(nx, ctx, st, &r0);
        iv_set(&n1, &nx[0]); iv_set(&n2, &nx[1]); iv_set(&n3, &nx[2]);
        iv_mul(&s_n3, &s1, &n3);
        for (int k = 0; k < 3; k++) iv_clear(&nx[k]);
    } else {
        iv_pow_ui(&t1, &r0, 5); iv_mul(&t1, &five, &t1); iv_mul(&t1, &ctx->S6, &t1);
        iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1);
        iv_add(&n2, &t1, &st->tcop1);
        iv_mul(&t1, &t1, &ctx->g57); iv_mul(&t2, &ctx->sq3, &st->tcop1); iv_add(&n1, &t1, &t2);

        iv_pow_ui(&t1, &r15, 6); iv_set_si(&t2, 24); iv_mul(&t1, &t2, &t1);
        iv_div(&t1, &pi2, &t1); iv_sqrt(&t1, &t1);
        iv_pow_ui(&t2, &ctx->a, 4); iv_mul(&t1, &t2, &t1);
        iv_set_str(&t2, "5.2917"); iv_set_str(&t3, "1.01"); iv_mul(&t2, &t2, &t3);
        iv_mul(&L2_sE, &t2, &t1);

        iv_pow_ui(&t1, &r0, 3); iv_mul(&t1, &three, &t1); iv_mul(&t1, &ctx->S6, &t1);
        iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &five);
        iv_mul(&t1, &s1, &t1);
        iv_mul(&t2, &st->zX0, &L2_sE);
        iv_add(&s_n3, &t1, &t2);
    }

    iv_mul(&t1, &ctx->C3, &c); iv_mul(&t1, &t1, &n1);
    iv_mul(&t2, &ctx->C4a, &s_n3); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4b, &c); iv_mul(&t2, &t2, &n2); iv_add(&t1, &t1, &t2);
    iv_add(&t2, &L2f, &sq2VX); iv_mul(&t1, &t1, &t2);

    iv_mul(&t2, &ctx->C4a, &st->A1X); iv_mul(&t2, &t2, &L1f); iv_add(&t1, &t1, &t2);

    iv_mul(&t2, &ctx->C4a, &s1); iv_mul(&t2, &t2, &r15); iv_mul(&t2, &t2, &ctx->sq2);
    iv_mul(&t2, &t2, &st->EN); iv_mul(&t2, &t2, &n1); iv_add(&t1, &t1, &t2);

    iv_mul(&t2, &ctx->sq2, &st->EN); iv_mul(&t2, &t2, &st->gV); iv_add(&t2, &st->LgX, &t2);
    iv_mul(&t3, &ctx->C4b, &c); iv_mul(&t3, &t3, &n1); iv_mul(&t2, &t3, &t2);
    iv_add(&t1, &t1, &t2);

    iv_mul(out, &st->e1, &t1);
    iv_up_point(out, out);

    iv_clear(&r15); iv_clear(&c); iv_clear(&s1); iv_clear(&sq2VX); iv_clear(&L2f); iv_clear(&L1f);
    iv_clear(&r_cur); iv_clear(&r_nxt); iv_clear(&ratio); iv_clear(&lim30); iv_clear(&pi2); iv_clear(&pi2_2);
    iv_clear(&n1); iv_clear(&n2); iv_clear(&n3); iv_clear(&s_n3); iv_clear(&r0); iv_clear(&L2_sE);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&five);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_side(
    iv_t *sum_out, const s11_ctx_t *ctx, const s10_state_t *st,
    int m, const char *Rp_s, const iv_t *BXm
) {
    iv_t Rp, d2, q25, r05, r15, acc, two, eight, pi2, t1, t2, t3;
    iv_init(&Rp); iv_init(&d2); iv_init(&q25); iv_init(&r05); iv_init(&r15); iv_init(&acc);
    iv_init(&two); iv_init(&eight); iv_init(&pi2); iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_str(&Rp, Rp_s); iv_set_frac_si(&q25, 1, 4);
    iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&r15, 3, 20);
    iv_set_si(&two, 2); iv_set_si(&eight, 8); iv_sqr(&pi2, &ctx->pi_iv);
    iv_sub(&d2, &q25, &Rp);
    iv_set_si(&acc, 0);

    /* 1. two other axes */
    iv_set_si(&t1, 0);
    for (int j = 0; j < 3; j++) {
        iv_mul(&t2, &st->MA[j], &st->per[m + j]); iv_add(&t1, &t1, &t2);
    }
    iv_div(&t1, &t1, &eight); iv_add(&t1, BXm, &t1);
    iv_mul(&t1, &two, &t1); iv_mul(&t1, &st->B, &t1);
    iv_add(&acc, &acc, &t1);

    /* 2. images of the home axis */
    s10_imgs(&t1, ctx, m, &Rp, st->MA);
    iv_set_si(&t2, 0);
    for (int j = 0; j < 3; j++) {
        iv_add(&t3, &st->per[m + j], &st->XR[m + j]);
        iv_mul(&t3, &st->MA[j], &t3); iv_add(&t2, &t2, &t3);
    }
    iv_div(&t2, &t2, &eight); iv_add(&t1, &t1, &t2); iv_mul(&t1, &st->B, &t1);
    iv_add(&acc, &acc, &t1);

    /* 3. surfaces R = 0.05 */
    {
        iv_t fl0, fl1, sr[3], exA[4], ex1[4], K0, K1, sv1, sv2, c05, s05;
        iv_init(&fl0); iv_init(&fl1); iv_init(&K0); iv_init(&K1); iv_init(&sv1); iv_init(&sv2);
        iv_init(&c05); iv_init(&s05);
        for (int k = 0; k < 3; k++) iv_init(&sr[k]);
        for (int k = 0; k < 4; k++) { iv_init(&exA[k]); iv_init(&ex1[k]); }

        s10_flat_max(&fl0, ctx, "1/20", "505/10000", 0);
        s10_flat_max(&fl1, ctx, "1/20", "505/10000", 1);
        s10_srf(sr, ctx, m, &d2, &r05);
        s10_extA(exA, ctx, st, &r05);
        s10_ext(ex1, ctx, st, &Rp, &r05);

        iv_add(&K0, &sr[0], &exA[m]);
        iv_add(&K1, &sr[1], &exA[m + 1]);
        s10_SV(&sv1, ctx, &fl0, &fl1, &K0, &K1);
        iv_mul(&sv1, &two, &sv1); iv_mul(&sv1, &st->A, &sv1);

        s11_c0E(&c05, ctx, &r05); s11_sE(&s05, ctx, &r05);
        s10_SV(&sv2, ctx, &c05, &s05, &ex1[m], &ex1[m + 1]);
        iv_mul(&sv2, &st->A, &sv2);
        iv_add(&acc, &acc, &sv1); iv_add(&acc, &acc, &sv2);

        for (int k = 0; k < 3; k++) iv_clear(&sr[k]);
        for (int k = 0; k < 4; k++) { iv_clear(&exA[k]); iv_clear(&ex1[k]); }
        iv_clear(&fl0); iv_clear(&fl1); iv_clear(&K0); iv_clear(&K1); iv_clear(&sv1); iv_clear(&sv2);
        iv_clear(&c05); iv_clear(&s05);
    }

    /* 4. T3 u, T4 u, T2 u across 4 exterior bands */
    {
        static const char *b_lo[3] = {"1/20", "62/1000", "1/10"};
        static const char *b_hi[3] = {"62/1000", "1/10", "3/25"};
        iv_t t3_u, t4_u, t2_u, c, s1, V, sqV, dist, nc[3], L1v, r062;
        iv_init(&t3_u); iv_init(&t4_u); iv_init(&t2_u); iv_init(&c); iv_init(&s1);
        iv_init(&V); iv_init(&sqV); iv_init(&dist); iv_init(&L1v); iv_init(&r062);
        for (int k = 0; k < 3; k++) iv_init(&nc[k]);
        iv_set_si(&t3_u, 0); iv_set_si(&t4_u, 0); iv_set_si(&t2_u, 0);
        iv_set_str(&r062, "0.062");

        for (int b = 0; b < 4; b++) {
            iv_sub(&dist, &r15, &Rp);
            if (b == 0) {
                iv_sub(&t1, &d2, &r062);
                iv_max(&dist, &t1, &dist);
            }
            if (b < 3) {
                iv_t blo, bhi; iv_init(&blo); iv_init(&bhi);
                iv_set_str(&blo, b_lo[b]); iv_set_str(&bhi, b_hi[b]);
                s10_flat_max(&c, ctx, b_lo[b], b_hi[b], 0);
                s10_flat_max(&s1, ctx, b_lo[b], b_hi[b], 1);
                s10_vq(&V, ctx, &blo, &bhi); iv_mul(&V, &two, &V); iv_mul(&V, &two, &V);
                iv_clear(&blo); iv_clear(&bhi);
            } else {
                iv_set(&c, &st->EXf0); iv_set(&s1, &st->EXf1); iv_set(&V, &ctx->V7);
            }
            iv_sqrt(&sqV, &V);
            s10_N_cell(nc, ctx, st, m, &dist, &V);

            iv_mul(&t1, &ctx->C3, &st->Lu);
            iv_add(&t2, &ctx->C3, &st->CCLAMP); iv_mul(&t2, &t2, &sqV);
            iv_add(&t1, &t1, &t2); iv_mul(&t1, &c, &t1); iv_mul(&t1, &t1, &nc[0]);
            iv_add(&t3_u, &t3_u, &t1);

            iv_mul(&t1, &ctx->C4a, &s1); iv_mul(&t1, &t1, &nc[2]);
            iv_mul(&t2, &ctx->C4b, &c);  iv_mul(&t2, &t2, &nc[1]);
            iv_add(&t1, &t1, &t2); iv_add(&t2, &st->Lu, &sqV); iv_mul(&t1, &t1, &t2);
            iv_add(&t4_u, &t4_u, &t1);

            s10_L1(&L1v, ctx, m, &dist);
            iv_mul(&t1, &ctx->C4a, &st->A); iv_mul(&t1, &t1, &s1); iv_mul(&t1, &t1, &L1v);
            iv_mul(&t2, &ctx->C4b, &c); iv_mul(&t2, &t2, &st->Lg); iv_mul(&t2, &t2, &nc[0]);
            iv_add(&t1, &t1, &t2); iv_add(&t2_u, &t2_u, &t1);
        }
        iv_add(&t1, &t3_u, &t4_u); iv_add(&t1, &t1, &t2_u); iv_mul(&t1, &st->e1, &t1);
        iv_add(&acc, &acc, &t1);

        for (int k = 0; k < 3; k++) iv_clear(&nc[k]);
        iv_clear(&t3_u); iv_clear(&t4_u); iv_clear(&t2_u); iv_clear(&c); iv_clear(&s1);
        iv_clear(&V); iv_clear(&sqV); iv_clear(&dist); iv_clear(&L1v); iv_clear(&r062);
    }

    /* 5. X-field beyond 0.15, tailz, cores, im_T(supim), second, and mean (if m==0) */
    s10_xfield(&t1, ctx, st, m, &Rp); iv_add(&acc, &acc, &t1);
    s10_tailz_sum(&t1, ctx, m, &Rp);  iv_add(&acc, &acc, &t1);
    s10_cores(&t1, ctx, st, m, &Rp, &d2); iv_add(&acc, &acc, &t1);
    {
        iv_t sim[3]; for (int k = 0; k < 3; k++) iv_init(&sim[k]);
        s10_supim(sim, ctx, st, &Rp);
        s10_im_T(&t1, ctx, st, &sim[m], &sim[m + 1]);
        iv_add(&acc, &acc, &t1);
        for (int k = 0; k < 3; k++) iv_clear(&sim[k]);
    }
    s10_second(&t1, ctx, st, m, &Rp); iv_add(&acc, &acc, &t1);
    if (m == 0) {
        /* 128 * 3 * 2 * pi^2 * 0.05^4 / 32 * B = 24 * pi^2 * 0.05^4 * B */
        iv_pow_ui(&t1, &r05, 4); iv_set_si(&t2, 24); iv_mul(&t1, &t2, &t1);
        iv_mul(&t1, &pi2, &t1); iv_mul(&t1, &t1, &st->B);
        iv_add(&acc, &acc, &t1);
    }
    iv_up_point(sum_out, &acc);

    iv_clear(&Rp); iv_clear(&d2); iv_clear(&q25); iv_clear(&r05); iv_clear(&r15); iv_clear(&acc);
    iv_clear(&two); iv_clear(&eight); iv_clear(&pi2); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

#endif /* G2_STEP10_SIDE_MPFR_H */
