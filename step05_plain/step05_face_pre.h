/*
 * Clean-Room Outward-Rounded MPFR-192 Step 5 Precomputed Face, Principal, & Core-Pair Constants (a = 1/300).
 *
 * Certifies 100% from scratch (ZERO archived inputs):
 *   1. Cover-independent closed-form principal face coefficients (c_p, c_h) at R = 1/25,
 *      a = 1/300, s = 1/12000 (S2675 Section 4-5).
 *   2. Box-independent 7-term R = 1/25 physical face trace constants (S0406),
 *      splitting -(1/3) L_g dq into bounded flux Q_1 and closed-form scalar-Hessian face_scalar from Q_0.
 *   3. Core rough-heat transported pair constants (core_pair_src, core_pair_pt) on {r_- <= 449/10000}.
 */

#ifndef G2_A300_STEP05_FACE_PRE_H
#define G2_A300_STEP05_FACE_PRE_H

#include "step05_orbit_annulus.h"

typedef struct {
    iv_t cv_face, mean_u, ordinary, face_scalar, first_Mc, exc_P, kg_P, kh_P, cp_princ, ch_princ;
    iv_t S_part;
    iv_t core_pair_src, core_pair_pt;
} s5_face_pre_t;

static inline void s5_face_pre_init(s5_face_pre_t *fp) {
    iv_init(&fp->cv_face); iv_init(&fp->mean_u); iv_init(&fp->ordinary); iv_init(&fp->face_scalar);
    iv_init(&fp->first_Mc); iv_init(&fp->exc_P); iv_init(&fp->kg_P); iv_init(&fp->kh_P);
    iv_init(&fp->cp_princ); iv_init(&fp->ch_princ); iv_init(&fp->S_part);
    iv_init(&fp->core_pair_src); iv_init(&fp->core_pair_pt);
}

static inline void s5_face_pre_clear(s5_face_pre_t *fp) {
    iv_clear(&fp->cv_face); iv_clear(&fp->mean_u); iv_clear(&fp->ordinary); iv_clear(&fp->face_scalar);
    iv_clear(&fp->first_Mc); iv_clear(&fp->exc_P); iv_clear(&fp->kg_P); iv_clear(&fp->kh_P);
    iv_clear(&fp->cp_princ); iv_clear(&fp->ch_princ); iv_clear(&fp->S_part);
    iv_clear(&fp->core_pair_src); iv_clear(&fp->core_pair_pt);
}

static inline void s5_face_images(
    iv_t *out, const iv_t *h_rad, int power, const iv_t *T_time, const iv_t *b_face, const iv_t *pi
) {
    iv_t one, two, four, five, S6, pref, total, tail, z, t1, t2, t3;
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&five);
    iv_init(&S6); iv_init(&pref); iv_init(&total); iv_init(&tail); iv_init(&z);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4); iv_set_si(&five, 5);
    iv_pow_ui(&t1, pi, 3); iv_set_si(&t2, 16); iv_mul(&t1, &t1, &t2);
    iv_set_si(&t2, 15); iv_div(&S6, &t1, &t2);

    iv_pow_ui(&t1, &two, (power == 3) ? 7UL : 9UL);
    iv_sqrt(&pref, &t1);
    iv_set_si(&total, 0);

    iv_t q14_mb; iv_init(&q14_mb);
    iv_set_frac_si(&t1, 1, 4); iv_sub(&q14_mb, &t1, b_face);

    for (int i0 = -4; i0 <= 4; i0++) {
        for (int i1 = -4; i1 <= 4; i1++) {
            for (int i2 = -4; i2 <= 4; i2++) {
                for (int i3 = -4; i3 <= 4; i3++) {
                    int s2 = i0 * i0 + i1 * i1 + i2 * i2 + i3 * i3;
                    if (s2 > 0) {
                        iv_t dm, tm;
                        iv_init(&dm); iv_init(&tm);
                        iv_set_si(&t1, s2); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &two);
                        iv_sub(&t1, &t1, b_face); iv_sub(&dm, &t1, h_rad);
                        iv_require(mpfr_sgn(dm.lo) > 0, "home image distance > 0");
                        iv_sqr(&t2, &dm); iv_neg(&t2, &t2);
                        iv_set_si(&t3, 8); iv_mul(&t3, &t3, T_time); iv_div(&t2, &t2, &t3);
                        iv_exp(&t2, &t2); iv_mul(&t2, &pref, &t2);
                        if (mpfr_cmp_ui(t2.hi, 1) > 0) iv_set_si(&t2, 1);
                        iv_pow_ui(&t3, &dm, (unsigned long)power);
                        iv_div(&tm, &t2, &t3);
                        iv_add(&total, &total, &tm);
                        iv_clear(&dm); iv_clear(&tm);
                    }
                    long num_sq = 0;
                    int coords[4] = { i0 < 0 ? -i0 : i0, i1 < 0 ? -i1 : i1, i2 < 0 ? -i2 : i2, i3 < 0 ? -i3 : i3 };
                    for (int c = 0; c < 4; c++) {
                        long v = 2 * coords[c] - 1;
                        if (v > 0) num_sq += v * v;
                    }
                    iv_t cen, oth, tm2;
                    iv_init(&cen); iv_init(&oth); iv_init(&tm2);
                    iv_set_si(&t1, num_sq); iv_sqrt(&t1, &t1); iv_div(&cen, &t1, &four);
                    if (mpfr_greater_p(q14_mb.lo, cen.lo)) mpfr_set(oth.lo, q14_mb.lo, MPFR_RNDD);
                    else mpfr_set(oth.lo, cen.lo, MPFR_RNDD);
                    mpfr_set(oth.hi, oth.lo, MPFR_RNDU);
                    iv_sub(&oth, &oth, h_rad);
                    iv_require(mpfr_sgn(oth.lo) > 0, "foreign family image distance > 0");
                    iv_sqr(&t2, &oth); iv_neg(&t2, &t2);
                    iv_set_si(&t3, 8); iv_mul(&t3, &t3, T_time); iv_div(&t2, &t2, &t3);
                    iv_exp(&t2, &t2); iv_mul(&t2, &pref, &t2);
                    if (mpfr_cmp_ui(t2.hi, 1) > 0) iv_set_si(&t2, 1);
                    iv_pow_ui(&t3, &oth, (unsigned long)power);
                    iv_div(&tm2, &t2, &t3);
                    iv_mul(&tm2, &two, &tm2);
                    iv_add(&total, &total, &tm2);
                    iv_clear(&cen); iv_clear(&oth); iv_clear(&tm2);
                }
            }
        }
    }
    iv_clear(&q14_mb);

    iv_set_si(&t1, 128); iv_mul(&t1, &t1, T_time); iv_div(&t1, &five, &t1);
    iv_neg(&t1, &t1); iv_exp(&z, &t1);
    iv_require(mpfr_cmp_ui(z.hi, 1) < 0, "face images tail z < 1");
    iv_sub(&t1, &one, &z);
    iv_div(&t2, &five, &t1);
    iv_sqr(&t3, &t1); iv_div(&t3, &z, &t3); iv_add(&t2, &t2, &t3);
    iv_pow_ui(&t1, &z, 5); iv_mul(&t2, &t1, &t2);
    iv_mul(&t2, &pref, &t2);
    long c_tail = 3L * 81L * ((power == 3) ? 64L : 256L);
    iv_set_si(&t1, c_tail); iv_mul(&tail, &t1, &t2);
    iv_add(&total, &total, &tail);

    if (power == 3) {
        iv_sqr(&t1, pi); iv_mul(&t2, &four, &S6); iv_div(&t1, &t1, &t2);
    } else {
        iv_set_si(&t1, 64); iv_mul(&t1, &t1, pi);
        iv_set_si(&t2, 15); iv_mul(&t2, &t2, &S6); iv_div(&t1, &t1, &t2);
    }
    iv_mul(out, &total, &t1);

    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&five);
    iv_clear(&S6); iv_clear(&pref); iv_clear(&total); iv_clear(&tail); iv_clear(&z);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s5_face_fourier_sup(iv_t *out, const iv_t *T_time, int power, const iv_t *pi) {
    iv_t one, two, v, th, t1, t2;
    iv_init(&one); iv_init(&two); iv_init(&v); iv_init(&th); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_sqr(&t1, pi); iv_set_si(&t2, 16); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, T_time);
    iv_neg(&t1, &t1); iv_exp(&v, &t1);
    iv_set_si(&t1, 0);
    for (int j = 1; j <= 5; j++) {
        iv_pow_ui(&t2, &v, (unsigned long)(j * j));
        iv_add(&t1, &t1, &t2);
    }
    iv_pow_ui(&t2, &v, 36);
    iv_t den; iv_init(&den); iv_pow_ui(&den, &v, 13); iv_sub(&den, &one, &den);
    iv_div(&t2, &t2, &den); iv_clear(&den);
    iv_add(&t1, &t1, &t2); iv_mul(&t1, &two, &t1); iv_add(&th, &one, &t1);
    iv_pow_ui(&t1, &th, 7); iv_sub(&t1, &t1, &one);
    iv_set_si(&t2, 128); iv_mul(&t1, &t2, &t1);
    if (power == 3) {
        iv_set_si(&t2, 4); iv_mul(&t2, &t2, pi); iv_div(out, &t1, &t2);
    } else {
        iv_set(out, &t1);
    }
    iv_clear(&one); iv_clear(&two); iv_clear(&v); iv_clear(&th); iv_clear(&t1); iv_clear(&t2);
}

static inline void s5_precompute_face_and_core_pair(const s5_ctx_t *ctx, s5_face_pre_t *fp) {
    iv_t a, s_ch, b, lo_c, hi_c, guard_c, one, two, three, four, five, seven, eight, pi, sq2, sq3, sq5, sq7;
    iv_t t1, t2, t3;
    iv_init(&a); iv_init(&s_ch); iv_init(&b); iv_init(&lo_c); iv_init(&hi_c); iv_init(&guard_c);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&five);
    iv_init(&seven); iv_init(&eight); iv_init(&pi);
    iv_init(&sq2); iv_init(&sq3); iv_init(&sq5); iv_init(&sq7);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&a, 1, 300);
    iv_set_frac_si(&s_ch, 1, 12000);
    iv_set_frac_si(&b, 1, 25);
    iv_set_frac_si(&lo_c, 19, 4800);
    iv_set_frac_si(&hi_c, 1, 240);
    iv_set_frac_si(&guard_c, 39, 1000);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&five, 5); iv_set_si(&seven, 7); iv_set_si(&eight, 8);
    iv_pi(&pi);
    iv_sqrt(&sq2, &two); iv_sqrt(&sq3, &three); iv_sqrt(&sq5, &five); iv_sqrt(&sq7, &seven);

    {
        iv_t eta_lo, smin, logder, inv_w;
        iv_init(&eta_lo); iv_init(&smin); iv_init(&logder); iv_init(&inv_w);
        iv_div(&t1, &a, &lo_c); iv_pow_ui(&eta_lo, &t1, 4);
        iv_sub(&t1, &one, &eta_lo); iv_sqrt(&smin, &t1);
        iv_div(&logder, &four, &lo_c);
        iv_sqr(&t1, &smin); iv_mul(&t1, &lo_c, &t1);
        iv_mul(&t2, &two, &eta_lo); iv_div(&t2, &t2, &t1); iv_add(&logder, &logder, &t2);
        iv_add(&t1, &one, &smin); iv_mul(&t1, &smin, &t1); iv_mul(&t1, &lo_c, &t1);
        iv_mul(&t2, &two, &eta_lo); iv_div(&t2, &t2, &t1); iv_add(&logder, &logder, &t2);
        iv_sub(&t1, &hi_c, &lo_c); iv_div(&inv_w, &one, &t1);
        iv_require(mpfr_greater_p(inv_w.lo, logder.hi), "ramp monotonicity 1/(hi - lo) > logder(lo)");
        iv_clear(&eta_lo); iv_clear(&smin); iv_clear(&logder); iv_clear(&inv_w);
    }

    iv_div(&t1, &a, &b); iv_pow_ui(&t1, &t1, 4); iv_sub(&t1, &one, &t1);
    iv_sqrt(&t1, &t1); iv_div(&fp->cv_face, &one, &t1);

    iv_pow_ui(&t1, &b, 4); iv_pow_ui(&t2, &a, 4); iv_sub(&t1, &t1, &t2);
    iv_set_si(&t2, 32); iv_div(&t1, &t1, &t2);
    iv_sqrt(&t1, &t1); iv_sqrt(&t1, &t1);
    iv_div(&t2, &seven, &two); iv_sqrt(&t2, &t2); iv_mul(&t2, &four, &t2); iv_add(&t2, &t2, &sq7);
    iv_mul(&t1, &t1, &t2); iv_mul(&fp->S_part, &two, &t1);

    iv_t p0, p1; iv_init(&p0); iv_init(&p1);
    iv_mul(&p0, &two, &a); iv_mul(&p1, &three, &a);
    iv_pow_ui(&t1, &p1, 4); iv_pow_ui(&t2, &p0, 4); iv_sub(&t1, &t1, &t2);
    iv_sub(&t2, &p1, &p0); iv_div(&t1, &t1, &t2);
    iv_sqr(&t2, &pi); iv_set_si(&t3, 24); iv_mul(&t2, &t3, &t2);
    iv_mul(&t1, &t2, &t1); iv_mul(&fp->mean_u, &t1, &ctx->U_orb);
    iv_clear(&p0); iv_clear(&p1);

    iv_t Treg, Tcomm, grad_reg, hess_reg, exc_reg;
    iv_init(&Treg); iv_init(&Tcomm); iv_init(&grad_reg); iv_init(&hess_reg); iv_init(&exc_reg);
    iv_set_frac_si(&Treg, 3, 200);
    iv_set_frac_si(&Tcomm, 1, 100);
    s5_face_images(&grad_reg, &b, 3, &Treg, &b, &pi);
    s5_face_fourier_sup(&t1, &Treg, 3, &pi);
    iv_mul(&t1, &three, &t1); iv_div(&t1, &t1, &eight); iv_add(&grad_reg, &grad_reg, &t1);

    s5_face_images(&hess_reg, &b, 4, &Treg, &b, &pi);
    s5_face_fourier_sup(&t1, &Treg, 4, &pi);
    iv_mul(&t1, &three, &t1); iv_div(&t1, &t1, &eight); iv_add(&hess_reg, &hess_reg, &t1);

    s5_face_images(&exc_reg, &hi_c, 3, &Tcomm, &b, &pi);
    s5_face_fourier_sup(&t1, &Tcomm, 3, &pi);
    iv_mul(&t1, &three, &t1); iv_div(&t1, &t1, &eight); iv_add(&exc_reg, &exc_reg, &t1);

    iv_set_si(&fp->exc_P, 0); iv_set_si(&fp->kg_P, 0); iv_set_si(&fp->kh_P, 0);
    mpq_t seg_l[3], seg_r[3];
    int seg_n[3] = { 32, 512, 32 };
    for (int sg = 0; sg < 3; sg++) { mpq_init(seg_l[sg]); mpq_init(seg_r[sg]); }
    mpq_set_si(seg_l[0], 19, 4800); mpq_set_si(seg_r[0], 1, 240);
    mpq_set_si(seg_l[1], 1, 240);   mpq_set_si(seg_r[1], 39, 1000);
    mpq_set_si(seg_l[2], 39, 1000); mpq_set_si(seg_r[2], 1, 25);

    for (int sg = 0; sg < 3; sg++) {
        int pcs = seg_n[sg];
        mpq_t dq, lq, uq, stepq;
        mpq_init(dq); mpq_init(lq); mpq_init(uq); mpq_init(stepq);
        mpq_sub(dq, seg_r[sg], seg_l[sg]);
        mpq_set_si(stepq, 1, (unsigned long)pcs); mpq_mul(stepq, dq, stepq);
        for (int i = 0; i < pcs; i++) {
            mpq_set_si(lq, i, 1); mpq_mul(lq, lq, stepq); mpq_add(lq, seg_l[sg], lq);
            mpq_add(uq, lq, stepq);
            iv_t L, U, radial, etaL, rootFL, incU, C_v, gain_v, mass, gsurf, ghome, hrat;
            iv_init(&L); iv_init(&U); iv_init(&radial); iv_init(&etaL); iv_init(&rootFL);
            iv_init(&incU); iv_init(&C_v); iv_init(&gain_v); iv_init(&mass);
            iv_init(&gsurf); iv_init(&ghome); iv_init(&hrat);
            iv_set_q(&L, lq); iv_set_q(&U, uq);

            iv_pow_ui(&t1, &U, 4); iv_pow_ui(&t2, &L, 4); iv_sub(&t1, &t1, &t2);
            iv_div(&radial, &t1, &four);
            iv_div(&t1, &a, &L); iv_pow_ui(&etaL, &t1, 4);
            iv_sub(&t1, &one, &etaL); iv_sqrt(&rootFL, &t1);

            if (sg == 0) {
                iv_sub(&t1, &U, &lo_c); iv_sub(&t2, &hi_c, &lo_c); iv_div(&incU, &t1, &t2);
                if (mpfr_cmp_ui(incU.hi, 1) > 0) iv_set_si(&incU, 1);
            } else {
                iv_set_si(&incU, 1);
            }

            iv_mul(&t1, &two, &sq2); iv_mul(&t1, &t1, &etaL); iv_mul(&t1, &t1, &incU);
            iv_mul(&t2, &L, &rootFL); iv_div(&C_v, &t1, &t2);

            iv_mul(&t1, &etaL, &incU); iv_pow_ui(&t2, &rootFL, 3); iv_div(&gain_v, &t1, &t2);
            iv_sqr(&t1, &pi); iv_mul(&t1, &two, &t1); iv_mul(&mass, &t1, &radial);

            if (sg < 2 || i < pcs - 1) {
                iv_sqr(&t1, &b); iv_sqr(&t2, &U); iv_sub(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
                iv_div(&gsurf, &radial, &t1);
            } else {
                iv_sub(&t1, &U, &L); iv_add(&t2, &b, &L); iv_div(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
                iv_pow_ui(&t2, &U, 3); iv_mul(&t2, &two, &t2); iv_mul(&gsurf, &t2, &t1);
            }
            iv_set_frac_si(&t1, 15, 32); iv_mul(&t1, &t1, &pi); iv_mul(&t1, &t1, &gsurf);
            iv_sqr(&t2, &b); iv_div(&ghome, &t1, &t2);

            iv_mul(&t1, &mass, &grad_reg); iv_add(&t1, &ghome, &t1); iv_mul(&t1, &C_v, &t1);
            iv_add(&fp->kg_P, &fp->kg_P, &t1);

            if (sg < 2) {
                iv_sqr(&t1, &b); iv_sqr(&t2, &U); iv_sub(&t1, &t1, &t2); iv_div(&hrat, &one, &t1);
            } else {
                iv_sub(&t1, &b, &guard_c); iv_add(&t2, &b, &L); iv_mul(&t1, &t1, &t2);
                iv_div(&hrat, &one, &t1);
            }
            iv_mul(&t1, &eight, &radial); iv_mul(&t1, &t1, &hrat);
            iv_sqr(&t2, &b); iv_div(&t1, &t1, &t2); iv_mul(&t1, &gain_v, &t1);
            iv_add(&fp->kh_P, &fp->kh_P, &t1);

            if (sg < 2) iv_set_si(&t3, 1);
            else {
                iv_sub(&t1, &b, &L); iv_sub(&t2, &b, &guard_c); iv_div(&t3, &t1, &t2);
            }
            iv_mul(&t1, &gain_v, &mass); iv_mul(&t1, &t1, &t3); iv_mul(&t1, &t1, &hess_reg);
            iv_add(&fp->kh_P, &fp->kh_P, &t1);

            if (sg == 0) {
                iv_add(&t1, &one, &sq2); iv_add(&t1, &t1, &etaL); iv_div(&t1, &t1, &rootFL);
                iv_mul(&t2, &mass, &exc_reg); iv_add(&t2, &ghome, &t2); iv_mul(&t1, &t1, &t2);
                iv_sub(&t2, &hi_c, &lo_c); iv_div(&t1, &t1, &t2);
                iv_add(&fp->exc_P, &fp->exc_P, &t1);
            }

            iv_clear(&L); iv_clear(&U); iv_clear(&radial); iv_clear(&etaL); iv_clear(&rootFL);
            iv_clear(&incU); iv_clear(&C_v); iv_clear(&gain_v); iv_clear(&mass);
            iv_clear(&gsurf); iv_clear(&ghome); iv_clear(&hrat);
        }
        mpq_clear(dq); mpq_clear(lq); mpq_clear(uq); mpq_clear(stepq);
    }
    for (int sg = 0; sg < 3; sg++) { mpq_clear(seg_l[sg]); mpq_clear(seg_r[sg]); }

    iv_t I1_best, r_clip, w14, w7, c14_cl, c7_cl, out14, out7, b14, b7, grad_spot;
    iv_init(&I1_best); iv_init(&r_clip); iv_init(&w14); iv_init(&w7);
    iv_init(&c14_cl); iv_init(&c7_cl); iv_init(&out14); iv_init(&out7);
    iv_init(&b14); iv_init(&b7); iv_init(&grad_spot);

    const long cut_dens[3] = { 130, 100, 50 };
    for (int ci = 0; ci < 3; ci++) {
        iv_t tc, lam1, bt, e_b, e_3b, th_u, cand;
        iv_init(&tc); iv_init(&lam1); iv_init(&bt); iv_init(&e_b); iv_init(&e_3b); iv_init(&th_u); iv_init(&cand);
        iv_set_frac_si(&tc, 1, cut_dens[ci]);
        iv_sqr(&lam1, &pi); iv_set_si(&t1, 16); iv_mul(&lam1, &t1, &lam1);
        iv_mul(&bt, &lam1, &tc); iv_neg(&t1, &bt); iv_exp(&e_b, &t1);
        iv_mul(&t1, &three, &bt); iv_neg(&t1, &t1); iv_exp(&e_3b, &t1);
        iv_sub(&t1, &one, &e_3b); iv_div(&t1, &e_b, &t1); iv_mul(&t1, &two, &t1); iv_add(&th_u, &one, &t1);
        iv_pow_ui(&t1, &th_u, 7); iv_sub(&t1, &t1, &one);
        iv_sqrt(&t2, &lam1); iv_div(&t1, &t1, &t2);
        iv_set_si(&t2, 14); iv_mul(&t2, &t2, &tc); iv_sqrt(&t2, &t2);
        iv_add(&cand, &t2, &t1);
        if (ci == 0 || mpfr_less_p(cand.hi, I1_best.hi)) iv_set(&I1_best, &cand);
        iv_clear(&tc); iv_clear(&lam1); iv_clear(&bt); iv_clear(&e_b); iv_clear(&e_3b); iv_clear(&th_u); iv_clear(&cand);
    }

    iv_mul(&r_clip, &five, &a);
    for (int pass = 0; pass < 2; pass++) {
        const iv_t *rp = (pass == 0) ? &hi_c : &r_clip;
        iv_t s_v, L_v, p14, p7;
        iv_init(&s_v); iv_init(&L_v); iv_init(&p14); iv_init(&p7);
        iv_div(&t1, &a, rp); iv_pow_ui(&t1, &t1, 4); iv_sub(&t1, &one, &t1);
        iv_sqrt(&s_v, &t1); iv_div(&L_v, &one, &s_v);
        iv_mul(&t1, &two, &L_v); iv_add(&t1, &t1, &one); iv_div(&p14, &t1, &three);
        iv_sub(&t1, &L_v, &one); iv_sqr(&t1, &t1);
        iv_sub(&t2, &one, &s_v); iv_sqr(&t2, &t2); iv_add(&t1, &t1, &t2);
        iv_sub(&t2, &L_v, &s_v); iv_sqr(&t2, &t2); iv_add(&t1, &t1, &t2);
        iv_sqrt(&t1, &t1); iv_div(&p7, &t1, &three);
        if (pass == 0) { iv_set(&w14, &p14); iv_set(&w7, &p7); }
        else { iv_set(&c14_cl, &p14); iv_set(&c7_cl, &p7); }
        iv_clear(&s_v); iv_clear(&L_v); iv_clear(&p14); iv_clear(&p7);
    }

    {
        iv_t tau_max, d0_ext_max, bc_amp, J_op, dq14, dq7, k3e;
        iv_init(&tau_max); iv_init(&d0_ext_max); iv_init(&bc_amp); iv_init(&J_op);
        iv_init(&dq14); iv_init(&dq7); iv_init(&k3e);
        iv_sqrt(&tau_max, &ctx->tau2_ext_all);
        iv_set_si(&d0_ext_max, 0);
        for (int i = 0; i < ctx->n_jets; i++) iv_max_ab(&d0_ext_max, &d0_ext_max, &ctx->rows[i].d0_phi);
        iv_mul(&t1, &ctx->Q0_max, &tau_max); iv_div(&t1, &t1, &three); iv_add(&bc_amp, &one, &t1);

        iv_sqr(&t1, &ctx->k_ext_all); iv_mul(&out14, &t1, &bc_amp);
        iv_div(&t2, &d0_ext_max, &sq3);
        iv_pow_ui(&t3, &ctx->k_ext_all, 4); iv_sub(&t3, &t3, &one);
        iv_pow_ui(&k3e, &ctx->k_ext_all, 3);
        iv_mul(&t3, &t3, &k3e); iv_add(&t2, &t2, &t3);
        iv_mul(&t2, &t1, &t2); iv_mul(&out7, &t2, &bc_amp);

        /* Decompose -(1/3) L_g dq = -(1/3) L_0 dq - (1/3)(L_g - L_0) dq:
         *   - -(1/3)(L_g - L_0) dq has Euclidean norm (and P14^0, P7^0 norms) <= J_op * Q1_max / 3,
         *   - -(1/3) L_0 dq is priced directly from Q0_max via face_scalar (face_ball.py lines 44-55)! */
        iv_sub(&t2, &t1, &one); iv_mul(&t2, &t2, &k3e); iv_mul(&t2, &t2, &sq7);
        iv_add(&J_op, &t2, &d0_ext_max);
        iv_mul(&dq14, &J_op, &ctx->Q1_max); iv_div(&dq14, &dq14, &three);
        iv_set(&dq7, &dq14);
        iv_add(&out14, &out14, &dq14);
        iv_add(&out7, &out7, &dq7);
        iv_clear(&k3e); iv_clear(&tau_max); iv_clear(&d0_ext_max); iv_clear(&bc_amp);
        iv_clear(&J_op); iv_clear(&dq14); iv_clear(&dq7);
    }

    /* Closed-form face_scalar bound on -(1/3) d(-Delta_0)^{-1}(L_0 dq) at R = b = 1/25 from Q0_max (face_ball.py lines 44-55) */
    {
        iv_t R0_s, gap_s, T_s, v_s, th_s, spec_s, u_s, split_s, int7_s, early_s, late_s;
        iv_init(&R0_s); iv_init(&gap_s); iv_init(&T_s); iv_init(&v_s); iv_init(&th_s);
        iv_init(&spec_s); iv_init(&u_s); iv_init(&split_s); iv_init(&int7_s);
        iv_init(&early_s); iv_init(&late_s);

        iv_set_frac_si(&R0_s, 1, 20);
        iv_sub(&gap_s, &R0_s, &b);
        iv_require(mpfr_sgn(gap_s.lo) > 0, "face_scalar support gap R0 - b > 0");
        iv_set_frac_si(&T_s, 1, 1000);
        iv_sqr(&t1, &pi); iv_set_si(&t2, 32); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, &T_s);
        iv_neg(&t1, &t1); iv_exp(&v_s, &t1);
        iv_set_si(&t1, 0);
        for (int j = 1; j <= 8; j++) {
            iv_pow_ui(&t2, &v_s, (unsigned long)(j * j));
            iv_add(&t1, &t1, &t2);
        }
        iv_pow_ui(&t2, &v_s, 81);
        iv_pow_ui(&t3, &v_s, 19); iv_sub(&t3, &one, &t3); iv_div(&t2, &t2, &t3);
        iv_add(&t1, &t1, &t2); iv_mul(&t1, &two, &t1); iv_add(&th_s, &one, &t1);
        iv_pow_ui(&t1, &th_s, 7); iv_sub(&spec_s, &t1, &one);

        iv_log(&t1, &two); iv_set_frac_si(&t2, 9, 2); iv_mul(&u_s, &t2, &t1);
        iv_mul(&t1, &eight, &T_s); iv_mul(&t1, &t1, &u_s); iv_sqrt(&split_s, &t1);
        iv_require(mpfr_greater_p(split_s.lo, gap_s.hi), "face_scalar split > gap");
        iv_div(&t1, &split_s, &gap_s); iv_log(&t1, &t1);
        iv_mul(&t2, &two, &u_s); iv_div(&t2, &one, &t2); iv_add(&int7_s, &t1, &t2);

        iv_set_frac_si(&t1, 14, 9); iv_sqrt(&t1, &t1);
        iv_mul(&t1, &t1, &ctx->Q0_max); iv_mul(&early_s, &t1, &int7_s);
        iv_div(&t1, &spec_s, &seven); iv_sqrt(&t1, &t1); iv_mul(&late_s, &ctx->Q0_max, &t1);

        iv_add(&t1, &early_s, &late_s); iv_mul(&t1, &sq2, &t1); iv_div(&t1, &t1, &three);
        iv_div(&t2, &ctx->Q0_max, &sq7);
        iv_add(&fp->face_scalar, &t1, &t2);
        iv_up_point(&fp->face_scalar, &fp->face_scalar);

        iv_clear(&R0_s); iv_clear(&gap_s); iv_clear(&T_s); iv_clear(&v_s); iv_clear(&th_s);
        iv_clear(&spec_s); iv_clear(&u_s); iv_clear(&split_s); iv_clear(&int7_s);
        iv_clear(&early_s); iv_clear(&late_s);
    }

    iv_max_ab(&b14, &c14_cl, &out14);
    iv_max_ab(&b7,  &c7_cl,  &out7);

    {
        iv_t vol_cl, S6, home_cl, im_cl, fs_cl;
        iv_init(&vol_cl); iv_init(&S6); iv_init(&home_cl); iv_init(&im_cl); iv_init(&fs_cl);
        iv_pow_ui(&t1, &r_clip, 4); iv_sqr(&t2, &pi); iv_mul(&t1, &t1, &t2); iv_div(&vol_cl, &t1, &two);
        iv_pow_ui(&t1, &pi, 3); iv_set_si(&t2, 16); iv_mul(&t1, &t1, &t2);
        iv_set_si(&t2, 15); iv_div(&S6, &t1, &t2);
        iv_sqr(&t1, &b); iv_sqr(&t2, &r_clip); iv_sub(&t2, &t1, &t2); iv_sqrt(&t2, &t2);
        iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &S6); iv_mul(&t1, &four, &t1);
        iv_sqr(&t2, &pi); iv_div(&home_cl, &t2, &t1);
        s5_face_images(&im_cl, &r_clip, 3, &Tcomm, &b, &pi);
        s5_face_fourier_sup(&fs_cl, &Tcomm, 3, &pi);
        iv_mul(&fs_cl, &three, &fs_cl); iv_div(&fs_cl, &fs_cl, &eight);
        iv_add(&t1, &home_cl, &im_cl); iv_add(&t1, &t1, &fs_cl);
        iv_mul(&grad_spot, &vol_cl, &t1);
        iv_clear(&vol_cl); iv_clear(&S6); iv_clear(&home_cl); iv_clear(&im_cl); iv_clear(&fs_cl);
    }

    iv_div(&t1, &b14, &sq3);
    iv_div(&t2, &three, &seven); iv_sqrt(&t2, &t2); iv_mul(&t2, &b7, &t2);
    iv_add(&t1, &t1, &t2); iv_mul(&fp->ordinary, &I1_best, &t1);
    if (mpfr_greater_p(w14.hi, b14.lo)) {
        iv_sub(&t1, &w14, &b14);
        if (mpfr_sgn(t1.hi) > 0) {
            if (mpfr_sgn(t1.lo) < 0) mpfr_set_ui(t1.lo, 0, MPFR_RNDD);
            iv_mul(&t1, &grad_spot, &t1); iv_add(&fp->ordinary, &fp->ordinary, &t1);
        }
    }
    if (mpfr_greater_p(w7.hi, b7.lo)) {
        iv_sub(&t1, &w7, &b7);
        if (mpfr_sgn(t1.hi) > 0) {
            if (mpfr_sgn(t1.lo) < 0) mpfr_set_ui(t1.lo, 0, MPFR_RNDD);
            iv_mul(&t1, &grad_spot, &t1); iv_add(&fp->ordinary, &fp->ordinary, &t1);
        }
    }

    /* Exterior first-metric late Haar L^2 energy part (with full k_ext_all^(13/2) 3-form+volume distortion) */
    {
        iv_t Tfirst, v_f, th_f, S_f, eHaar;
        iv_init(&Tfirst); iv_init(&v_f); iv_init(&th_f); iv_init(&S_f); iv_init(&eHaar);
        iv_set_frac_si(&Tfirst, 1, 2000);
        iv_set_si(&t1, 128); iv_sqrt(&eHaar, &t1);
        iv_pow_ui(&t1, &ctx->k_ext_all, 13); iv_sqrt(&t1, &t1); iv_mul(&eHaar, &eHaar, &t1);
        iv_mul(&t1, &three, &ctx->lam); iv_div(&t1, &ctx->tau2_ext_all, &t1); iv_add(&t1, &one, &t1);
        iv_sqrt(&t1, &t1); iv_mul(&eHaar, &eHaar, &t1);
        iv_mul(&eHaar, &eHaar, &ctx->sqrt_q_plain_cell);

        iv_sqr(&t1, &pi); iv_set_si(&t2, 32); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, &Tfirst);
        iv_neg(&t1, &t1); iv_exp(&v_f, &t1);
        iv_set_si(&t1, 0);
        for (int j = 1; j <= 10; j++) {
            iv_pow_ui(&t2, &v_f, (unsigned long)(j * j));
            iv_add(&t1, &t1, &t2);
        }
        iv_pow_ui(&t2, &v_f, 121);
        iv_pow_ui(&t3, &v_f, 23); iv_sub(&t3, &one, &t3); iv_div(&t2, &t2, &t3);
        iv_add(&t1, &t1, &t2); iv_mul(&t1, &two, &t1); iv_add(&th_f, &one, &t1);

        long cnt7[65];
        memset(cnt7, 0, sizeof(cnt7));
        cnt7[0] = 1;
        for (int dim = 0; dim < 7; dim++) {
            long nxt[65];
            memset(nxt, 0, sizeof(nxt));
            for (int m = 0; m <= 64; m++) {
                for (int j = 0; j * j <= m; j++) {
                    nxt[m] += ((j == 0) ? 1L : 2L) * cnt7[m - j * j];
                }
            }
            memcpy(cnt7, nxt, sizeof(cnt7));
        }
        iv_pow_ui(&t1, &th_f, 7); iv_sub(&t1, &t1, &one);
        iv_set_si(&t2, 65); iv_div(&S_f, &t1, &t2);
        for (int m = 1; m <= 64; m++) {
            iv_pow_ui(&t1, &v_f, (unsigned long)m);
            iv_set_frac_si(&t2, 65 - m, 65 * m);
            iv_mul(&t1, &t1, &t2);
            iv_set_si(&t2, cnt7[m]); iv_mul(&t1, &t2, &t1);
            iv_add(&S_f, &S_f, &t1);
        }
        iv_mul(&t1, &three, &S_f);
        iv_sqr(&t2, &pi); iv_set_si(&t3, 112); iv_mul(&t2, &t3, &t2);
        iv_div(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
        iv_mul(&t1, &eHaar, &t1); iv_mul(&fp->first_Mc, &ctx->gmax_first_ext, &t1);

        iv_clear(&Tfirst); iv_clear(&v_f); iv_clear(&th_f); iv_clear(&S_f); iv_clear(&eHaar);
    }

    /* Cover-independent closed-form principal face coefficients (c_p, c_h) at a = 1/300, s = 1/12000 */
    {
        iv_t k_pr, r039, eta39, F39, mb, z_pr, uo, dA_eh, Lp, Hd, t0_p, Th_p, sig, tail_p;
        iv_init(&k_pr); iv_init(&r039); iv_init(&eta39); iv_init(&F39); iv_init(&mb);
        iv_init(&z_pr); iv_init(&uo); iv_init(&dA_eh); iv_init(&Lp); iv_init(&Hd);
        iv_init(&t0_p); iv_init(&Th_p); iv_init(&sig); iv_init(&tail_p);

        iv_set_frac_si(&k_pr, 1001, 1000);
        iv_set_frac_si(&r039, 39, 1000);
        iv_div(&t1, &a, &r039); iv_pow_ui(&eta39, &t1, 4);
        iv_sub(&F39, &one, &eta39);
        iv_sqrt(&t1, &F39); iv_div(&t1, &one, &t1);
        iv_require(mpfr_less_p(t1.hi, k_pr.lo) && mpfr_less_p(ctx->k_ext_all.hi, k_pr.lo), "max(k_EH(0.039), k_ext) < 1.001");

        iv_sqr(&t1, &F39); iv_div(&t1, &one, &t1); iv_add(&t1, &one, &t1); iv_sqrt(&t1, &t1);
        iv_mul(&uo, &eta39, &t1);

        iv_set(&mb, &uo);
        for (int i = 0; i < ctx->n_jets; i++) {
            iv_pow_ui(&t1, &ctx->rows[i].k_g, 4);
            iv_mul(&t1, &t1, &ctx->rows[i].c0_g);
            iv_max_ab(&mb, &mb, &t1);
        }
        iv_pow_ui(&t1, &k_pr, 3); iv_mul(&t2, &sq5, &mb); iv_mul(&z_pr, &t2, &t1);

        iv_sqr(&t2, &F39); iv_div(&t2, &eta39, &t2);
        iv_set_si(&t3, 12); iv_mul(&t2, &t3, &t2); iv_div(&dA_eh, &t2, &r039);
        iv_pow_ui(&t2, &k_pr, 7); iv_mul(&t2, &t2, &dA_eh);
        iv_set_frac_si(&t3, 9, 2); iv_mul(&t2, &t3, &t2);
        iv_require(mpfr_cmp_ui(t2.hi, 1) < 0, "S2675 parallel-transport affine difference < p * d_f");

        iv_set_si(&t2, 1000); iv_mul(&t2, &t2, &uo); iv_add(&t2, &dA_eh, &t2);
        iv_mul(&t2, &t2, &t1); iv_add(&t2, &t2, &uo); iv_mul(&Lp, &sq5, &t2);
        iv_pow_ui(&t2, &k_pr, 7); iv_sqrt(&t2, &t2); iv_mul(&t2, &uo, &t2); iv_mul(&Hd, &sq5, &t2);

        iv_sqr(&t2, &s_ch); iv_set_si(&t3, 512); iv_div(&t0_p, &t2, &t3);
        iv_set_frac_si(&Th_p, 1, 100);

        iv_sqrt(&t2, &t0_p); iv_set_si(&t3, 28); iv_mul(&t2, &t3, &t2); iv_mul(&t2, &Lp, &t2);
        iv_set_si(&t3, 56L * 4032L); iv_sqrt(&t3, &t3); iv_mul(&t3, &z_pr, &t3);
        { iv_t c512; iv_init(&c512); iv_set_si(&c512, 512); iv_div(&t3, &t3, &c512); iv_clear(&c512); }
        iv_add(&fp->cp_princ, &t2, &t3);

        iv_div(&t2, &Th_p, &t0_p); iv_log(&t2, &t2);
        iv_add(&t3, &seven, &sq3); iv_mul(&t3, &t3, &mb); iv_mul(&t3, &t3, &t1);
        iv_mul(&t2, &t3, &t2); iv_div(&t2, &t2, &two);
        iv_add(&fp->cp_princ, &fp->cp_princ, &t2);

        iv_sqr(&t2, &pi); iv_set_si(&t3, 32); iv_mul(&t2, &t3, &t2); iv_mul(&t2, &t2, &Th_p);
        iv_neg(&t2, &t2); iv_exp(&sig, &t2);
        iv_add(&t2, &one, &sig); iv_sub(&t3, &one, &sig); iv_div(&t2, &t2, &t3);
        iv_pow_ui(&t2, &t2, 7); iv_sub(&t2, &t2, &one); iv_sqrt(&t2, &t2);
        iv_mul(&tail_p, &z_pr, &t2);
        iv_add(&fp->cp_princ, &fp->cp_princ, &tail_p);
        iv_mul(&fp->cp_princ, &fp->cv_face, &fp->cp_princ);

        iv_set_si(&t2, 56); iv_sqrt(&t2, &t2);
        iv_sqrt(&t3, &sq7); iv_mul(&t2, &t2, &t3); iv_div(&t2, &t2, &two);
        iv_mul(&t2, &t2, &Hd); iv_mul(&fp->ch_princ, &fp->cv_face, &t2);

        iv_clear(&k_pr); iv_clear(&r039); iv_clear(&eta39); iv_clear(&F39); iv_clear(&mb);
        iv_clear(&z_pr); iv_clear(&uo); iv_clear(&dA_eh); iv_clear(&Lp); iv_clear(&Hd);
        iv_clear(&t0_p); iv_clear(&Th_p); iv_clear(&sig); iv_clear(&tail_p);
    }

    /* Core rough-heat pair coefficients at a = 1/300, s = 1/12000, K_curv = 40/a^2, T_* = 29/288000000 */
    {
        iv_t K_val, T_val, b_r, c0_r, p_st, V0, Cd, Cnab, BK, z_rp, JK, C1, C2, delta;
        iv_init(&K_val); iv_init(&T_val); iv_init(&b_r); iv_init(&c0_r); iv_init(&p_st);
        iv_init(&V0); iv_init(&Cd); iv_init(&Cnab); iv_init(&BK); iv_init(&z_rp);
        iv_init(&JK); iv_init(&C1); iv_init(&C2); iv_init(&delta);

        iv_sqr(&t1, &a); iv_set_si(&t2, 40); iv_div(&K_val, &t2, &t1);
        iv_set_si(&t2, 16); iv_div(&V0, &t2, &t1);
        iv_set_frac_si(&T_val, 29, 288000000L);
        iv_set_frac_si(&b_r, 1, 20);
        iv_set_frac_si(&c0_r, 493, 10000);
        iv_set_frac_si(&p_st, 452, 10000);

        iv_div(&t1, &seven, &two); iv_sqrt(&t1, &t1);
        iv_mul(&Cd, &three, &t1);
        iv_mul(&Cnab, &two, &t1); iv_div(&t2, &one, &sq2); iv_add(&Cnab, &Cnab, &t2);

        iv_mul(&t1, &four, &K_val); iv_mul(&t1, &t1, &T_val); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
        iv_sub(&t1, &one, &t1); iv_sqrt(&z_rp, &t1);
        iv_mul(&t2, &two, &K_val); iv_div(&t2, &t2, &t1); iv_sqrt(&BK, &t2);
        iv_add(&t1, &one, &z_rp); iv_sub(&t2, &one, &z_rp); iv_div(&t1, &t1, &t2); iv_log(&t1, &t1);
        iv_mul(&t2, &two, &K_val); iv_sqrt(&t2, &t2); iv_mul(&t2, &two, &t2); iv_div(&JK, &t1, &t2);

        iv_sub(&t1, &b_r, &c0_r); iv_mul(&t2, &two, &t1); iv_div(&C1, &three, &t2);
        iv_sqr(&t1, &t1); iv_set_si(&t2, 6); iv_div(&t1, &t2, &t1);
        iv_mul(&t2, &four, &C1); iv_div(&t2, &t2, &c0_r); iv_add(&C2, &t1, &t2);

        iv_sub(&t1, &c0_r, &p_st); iv_sqr(&t1, &t1);
        iv_mul(&t2, &four, &T_val); iv_div(&t1, &t1, &t2); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
        iv_div(&t2, &c0_r, &p_st); iv_sqr(&t2, &t2); iv_mul(&delta, &t2, &t1);

        iv_sqrt(&t1, &T_val); iv_mul(&t1, &Cd, &t1); iv_mul(&t1, &two, &t1);
        iv_mul(&t2, &two, &T_val); iv_mul(&t2, &t2, &delta); iv_mul(&t2, &t2, &C1);
        iv_add(&fp->core_pair_src, &t1, &t2);

        iv_mul(&t1, &s_ch, &BK);
        iv_mul(&t2, &s_ch, &V0); iv_mul(&t2, &t2, &JK); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &two, &T_val); iv_mul(&t2, &t2, &delta); iv_mul(&t2, &t2, &C2); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &T_val, &delta); iv_sqrt(&t2, &t2);
        iv_mul(&t3, &four, &Cnab); iv_mul(&t3, &t3, &C1); iv_mul(&t2, &t3, &t2);
        iv_add(&fp->core_pair_pt, &t1, &t2);

        iv_clear(&K_val); iv_clear(&T_val); iv_clear(&b_r); iv_clear(&c0_r); iv_clear(&p_st);
        iv_clear(&V0); iv_clear(&Cd); iv_clear(&Cnab); iv_clear(&BK); iv_clear(&z_rp);
        iv_clear(&JK); iv_clear(&C1); iv_clear(&C2); iv_clear(&delta);
    }

    iv_clear(&I1_best); iv_clear(&r_clip); iv_clear(&w14); iv_clear(&w7);
    iv_clear(&c14_cl); iv_clear(&c7_cl); iv_clear(&out14); iv_clear(&out7);
    iv_clear(&b14); iv_clear(&b7); iv_clear(&grad_spot);
    iv_clear(&Treg); iv_clear(&Tcomm); iv_clear(&grad_reg); iv_clear(&hess_reg); iv_clear(&exc_reg);
    iv_clear(&a); iv_clear(&s_ch); iv_clear(&b); iv_clear(&lo_c); iv_clear(&hi_c); iv_clear(&guard_c);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&five);
    iv_clear(&seven); iv_clear(&eight); iv_clear(&pi);
    iv_clear(&sq2); iv_clear(&sq3); iv_clear(&sq5); iv_clear(&sq7);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

#endif /* G2_A300_STEP05_FACE_PRE_H */
