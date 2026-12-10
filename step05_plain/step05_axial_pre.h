/*
 * Clean-Room Outward-Rounded MPFR-192 Step 5 Positive-Angular & Axial Bulk Precomputer (a = 1/300).
 *
 * Certifies 100% from scratch (ZERO archived inputs):
 *   1. s5_certify_positive_angular: zero-Dirichlet positive-angular source & homogeneous face transfer
 *      on [1/300, 7/1500] with outer face B = 1/25 and intermediate faces (103/12000, 67/4800, 59/4800).
 *   2. s5_precompute_axial_bulk:
 *        - Tg_torus + Volterra contraction zerr < 1 + volN (TORUS_VOLUME / PHYSICAL_FACE),
 *        - mu_radial (AXIAL_MEAN) + volM (MIXED_FACE),
 *        - ordin_Mc keeping all of -(1/3) L_g dq inside flat bounded flux (FACE_PLAIN / PLAIN_JOIN),
 *        - met_bulk_P on pure EH [19/4800, 1/25] (BULK / METRIC).
 */

#ifndef G2_A300_STEP05_AXIAL_PRE_H
#define G2_A300_STEP05_AXIAL_PRE_H

#include "step05_bolt_axial.h"

static inline void s5_build_sos_counts48(long C4[49], long C3[49]) {
    memset(C4, 0, 49 * sizeof(long));
    memset(C3, 0, 49 * sizeof(long));
    C4[0] = 1;
    C3[0] = 1;
    for (int d = 0; d < 4; d++) {
        long nxt[49];
        memset(nxt, 0, sizeof(nxt));
        for (int m = 0; m <= 48; m++)
            for (int j = 0; j * j <= m; j++)
                nxt[m] += ((j == 0) ? 1L : 2L) * C4[m - j * j];
        memcpy(C4, nxt, sizeof(nxt));
        if (d == 2) memcpy(C3, C4, sizeof(nxt));
    }
}

static inline void s5_certify_positive_angular(iv_t *pos_src_out, iv_t *pos_T_out) {
    iv_t a, B, x, b, b1, b0, pi, sq2, sq2pi, one, two, t, gap, e1, emh, t1, t2, t3;
    iv_init(&a); iv_init(&B); iv_init(&x); iv_init(&b); iv_init(&b1); iv_init(&b0);
    iv_init(&pi); iv_init(&sq2); iv_init(&sq2pi); iv_init(&one); iv_init(&two);
    iv_init(&t); iv_init(&gap); iv_init(&e1); iv_init(&emh);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&a, 1, 300);
    iv_set_frac_si(&B, 1, 25);
    iv_set_frac_si(&x, 7, 1500);
    iv_set_frac_si(&b, 103, 12000);
    iv_set_frac_si(&b1, 67, 4800);
    iv_set_frac_si(&b0, 59, 4800);

    iv_pi(&pi); iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_sqrt(&sq2, &two); iv_mul(&t1, &two, &pi); iv_sqrt(&sq2pi, &t1);
    iv_exp(&e1, &one);
    iv_set_frac_si(&t1, -1, 2); iv_exp(&emh, &t1);

    iv_sqr(&t, &a); iv_set_si(&t1, 16); iv_div(&t, &t, &t1);
    iv_sqr(&t1, &b); iv_set_si(&t2, 8); iv_div(&gap, &t2, &t1);

    iv_t early, late, mid, c1, c0, total, z, zB, trace_h;
    iv_init(&early); iv_init(&late); iv_init(&mid); iv_init(&c1); iv_init(&c0); iv_init(&total);
    iv_init(&z); iv_init(&zB); iv_init(&trace_h);

    iv_set_frac_si(&t1, 7, 2); iv_mul(&t1, &t1, &t); iv_sqrt(&t1, &t1);
    iv_set_si(&t2, 15); iv_mul(&early, &t2, &e1); iv_mul(&early, &early, &t1);

    iv_pow_ui(&t1, &b, 4); iv_pow_ui(&t2, &a, 4); iv_sub(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
    iv_mul(&t2, &two, &emh); iv_add(&t2, &t2, &two);
    iv_mul(&late, &e1, &t1); iv_mul(&late, &late, &t2);
    iv_set_si(&t1, 8); iv_mul(&t1, &t1, &sq2); iv_mul(&t1, &t1, &t);
    iv_sqrt(&t2, &gap); iv_mul(&t1, &t1, &t2);
    iv_div(&late, &late, &t1);

    iv_div(&z, &x, &b);
    iv_set_si(&mid, 0);
    for (int j = 2; j <= 30; j++) {
        int l = 2 * j - (j < 5 ? 2 : 6);
        long q_int = (long)l * (long)(l + 2);
        iv_t qv, fqv, term;
        iv_init(&qv); iv_init(&fqv); iv_init(&term);
        iv_set_si(&qv, q_int);
        iv_set_si(&t1, 16); iv_div(&t1, &t1, &qv); iv_add(&t1, &one, &t1); iv_sqrt(&t1, &t1);
        iv_mul(&t1, &two, &t1); iv_add(&t1, &sq2pi, &t1); iv_add(&t1, &t1, &two);
        iv_sqrt(&t2, &qv); iv_div(&t2, &B, &t2); iv_mul(&fqv, &t2, &t1);
        iv_pow_ui(&t1, &z, (unsigned long)l);
        iv_set_si(&t2, 2 * j + 1); iv_mul(&term, &t2, &t1); iv_mul(&term, &term, &fqv);
        if (j < 30) iv_add(&mid, &mid, &term);
        else {
            iv_set_frac_si(&t1, 63, 61); iv_sqr(&t2, &z); iv_mul(&t1, &t1, &t2);
            iv_sub(&t1, &one, &t1);
            iv_require(mpfr_sgn(t1.lo) > 0, "positive-angular mid geometric tail < 1");
            iv_div(&term, &term, &t1); iv_add(&mid, &mid, &term);
        }
        iv_clear(&qv); iv_clear(&fqv); iv_clear(&term);
    }

    for (int idx = 0; idx < 2; idx++) {
        int j = (idx == 0) ? 1 : 0;
        iv_t qv, ins, sh, wt, f_ins, f_B, c_term;
        iv_init(&qv); iv_init(&ins); iv_init(&sh); iv_init(&wt);
        iv_init(&f_ins); iv_init(&f_B); iv_init(&c_term);
        if (idx == 0) { iv_set_frac_si(&qv, 16, 3); iv_set(&ins, &b1); iv_sqr(&sh, &a); iv_div(&sh, &sh, &two); }
        else { iv_set_si(&qv, 8); iv_set(&ins, &b0); iv_set_si(&sh, 0); }
        iv_sqr(&t1, &x); iv_add(&t1, &t1, &sh);
        iv_sqr(&t2, &ins); iv_add(&t2, &t2, &sh);
        iv_div(&wt, &t1, &t2);

        iv_set_si(&t1, 16); iv_div(&t1, &t1, &qv); iv_add(&t1, &one, &t1); iv_sqrt(&t1, &t1);
        iv_mul(&t1, &two, &t1); iv_add(&t1, &sq2pi, &t1); iv_add(&t1, &t1, &two);
        iv_sqrt(&t2, &qv);
        iv_div(&f_ins, &ins, &t2); iv_mul(&f_ins, &f_ins, &t1);
        iv_div(&f_B, &B, &t2); iv_mul(&f_B, &f_B, &t1);
        iv_mul(&t3, &wt, &f_B); iv_add(&t3, &f_ins, &t3);
        iv_set_si(&t1, 2 * j + 1); iv_mul(&c_term, &t1, &t3);
        if (idx == 0) iv_set(&c1, &c_term); else iv_set(&c0, &c_term);
        iv_clear(&qv); iv_clear(&ins); iv_clear(&sh); iv_clear(&wt);
        iv_clear(&f_ins); iv_clear(&f_B); iv_clear(&c_term);
    }

    iv_add(&total, &early, &late); iv_add(&total, &total, &mid);
    iv_add(&total, &total, &c1); iv_add(&total, &total, &c0);
    iv_up_point(pos_src_out, &total);

    iv_div(&zB, &x, &B); iv_set_si(&trace_h, 0);
    for (int j = 2; j <= 30; j++) {
        int l = 2 * j - (j < 5 ? 2 : 6);
        iv_t term; iv_init(&term);
        iv_pow_ui(&t1, &zB, (unsigned long)l);
        iv_set_si(&t2, 2 * j + 1); iv_mul(&term, &t2, &t1);
        if (j < 30) iv_add(&trace_h, &trace_h, &term);
        else {
            iv_set_frac_si(&t1, 63, 61); iv_sqr(&t2, &zB); iv_mul(&t1, &t1, &t2);
            iv_sub(&t1, &one, &t1);
            iv_require(mpfr_sgn(t1.lo) > 0, "positive-angular trace geometric tail < 1");
            iv_div(&term, &term, &t1); iv_add(&trace_h, &trace_h, &term);
        }
        iv_clear(&term);
    }
    iv_sqr(&t1, &a); iv_div(&t1, &t1, &two);
    iv_sqr(&t2, &x); iv_add(&t2, &t2, &t1);
    iv_sqr(&t3, &B); iv_add(&t3, &t3, &t1);
    iv_div(&t2, &t2, &t3); iv_set_si(&t3, 3); iv_mul(&t2, &t3, &t2);
    iv_add(&trace_h, &trace_h, &t2);
    iv_sqr(&t1, &zB); iv_add(&trace_h, &trace_h, &t1);
    iv_up_point(pos_T_out, &trace_h);

    iv_clear(&z); iv_clear(&zB); iv_clear(&trace_h);
    iv_clear(&early); iv_clear(&late); iv_clear(&mid); iv_clear(&c1); iv_clear(&c0); iv_clear(&total);
    iv_clear(&a); iv_clear(&B); iv_clear(&x); iv_clear(&b); iv_clear(&b1); iv_clear(&b0);
    iv_clear(&pi); iv_clear(&sq2); iv_clear(&sq2pi); iv_clear(&one); iv_clear(&two);
    iv_clear(&t); iv_clear(&gap); iv_clear(&e1); iv_clear(&emh);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s5_torus_lat3(iv_t *out, const iv_t *t_iv, const iv_t *L_tor) {
    iv_t one, two, c, acc, e9, t1, t2;
    iv_init(&one); iv_init(&two); iv_init(&c); iv_init(&acc); iv_init(&e9); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_mul(&c, &two, L_tor); iv_mul(&c, &c, t_iv);
    iv_set_si(&acc, 0);
    for (int n = 1; n <= 3; n++) {
        iv_set_si(&t1, n * n); iv_mul(&t1, &c, &t1); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
        iv_add(&acc, &acc, &t1);
        if (n == 3) iv_set(&e9, &t1);
    }
    iv_set_si(&t1, 16); iv_mul(&t1, &c, &t1); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
    iv_sub(&t2, &one, &e9); iv_div(&t1, &t1, &t2);
    iv_add(&acc, &acc, &t1); iv_mul(&acc, &two, &acc); iv_add(&acc, &one, &acc);
    iv_pow_ui(&acc, &acc, 3); iv_sub(out, &acc, &one);
    iv_clear(&one); iv_clear(&two); iv_clear(&c); iv_clear(&acc); iv_clear(&e9); iv_clear(&t1); iv_clear(&t2);
}

static inline void s5_axial_remote_early(
    iv_t *r0_out, iv_t *r1_out, const iv_t *T_iv, const iv_t *b_iv, const iv_t *end_iv, const iv_t *pi
) {
    iv_t one, two, four, six, sq32, sq7, sqpi, pi2, two_pi2, q14_mb, s0, s1, z, tail, t1, t2, t3;
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&six);
    iv_init(&sq32); iv_init(&sq7); iv_init(&sqpi); iv_init(&pi2); iv_init(&two_pi2);
    iv_init(&q14_mb); iv_init(&s0); iv_init(&s1); iv_init(&z); iv_init(&tail);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4); iv_set_si(&six, 6);
    iv_set_frac_si(&t1, 3, 2); iv_sqrt(&sq32, &t1);
    iv_set_si(&t1, 7); iv_sqrt(&sq7, &t1);
    iv_sqrt(&sqpi, pi); iv_sqr(&pi2, pi); iv_mul(&two_pi2, &two, &pi2);
    iv_set_frac_si(&t1, 1, 4); iv_sub(&q14_mb, &t1, b_iv);
    iv_set_si(&s0, 0); iv_set_si(&s1, 0);

    for (int i0 = -5; i0 <= 5; i0++) {
        for (int i1 = -5; i1 <= 5; i1++) {
            for (int i2 = -5; i2 <= 5; i2++) {
                for (int i3 = -5; i3 <= 5; i3++) {
                    int s2 = i0 * i0 + i1 * i1 + i2 * i2 + i3 * i3;
                    for (int fam = 0; fam < 2; fam++) {
                        if (fam == 0 && s2 == 0) continue;
                        iv_t dm, xv, ex, k0, k1;
                        iv_init(&dm); iv_init(&xv); iv_init(&ex); iv_init(&k0); iv_init(&k1);
                        if (fam == 0) {
                            iv_set_si(&t1, s2); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &two);
                            iv_sub(&t1, &t1, b_iv); iv_sub(&dm, &t1, end_iv);
                        } else {
                            long nsq = 0;
                            int co[4] = { i0 < 0 ? -i0 : i0, i1 < 0 ? -i1 : i1, i2 < 0 ? -i2 : i2, i3 < 0 ? -i3 : i3 };
                            for (int c = 0; c < 4; c++) { long v = 2 * co[c] - 1; if (v > 0) nsq += v * v; }
                            iv_set_si(&t1, nsq); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &four);
                            if (mpfr_greater_p(q14_mb.lo, t1.lo)) mpfr_set(dm.lo, q14_mb.lo, MPFR_RNDD);
                            else mpfr_set(dm.lo, t1.lo, MPFR_RNDD);
                            mpfr_set(dm.hi, dm.lo, MPFR_RNDU);
                            iv_sub(&dm, &dm, end_iv);
                        }
                        iv_require(mpfr_sgn(dm.lo) > 0, "axial remote image distance > 0");
                        iv_sqr(&xv, &dm); iv_mul(&t1, &four, T_iv); iv_div(&xv, &xv, &t1);
                        iv_neg(&t1, &xv); iv_exp(&ex, &t1);

                        iv_sqrt(&t1, &xv); iv_div(&t2, &sqpi, &two); iv_add(&t1, &t1, &t2);
                        iv_mul(&t1, &sq32, &t1); iv_add(&t1, &t1, &xv); iv_add(&t1, &t1, &one);
                        iv_mul(&t1, &t1, &ex);
                        iv_pow_ui(&t2, &dm, 3); iv_mul(&t2, &two_pi2, &t2); iv_div(&k0, &t1, &t2);

                        iv_sqr(&t1, &xv); iv_mul(&t2, &two, &xv); iv_add(&t1, &t1, &t2); iv_add(&t1, &t1, &two);
                        iv_set_si(&t2, 3); iv_add(&t2, &t2, &sq7); iv_add(&t3, &one, &xv);
                        iv_mul(&t2, &t2, &t3); iv_div(&t2, &t2, &two); iv_add(&t1, &t1, &t2);
                        iv_mul(&t1, &t1, &ex);
                        iv_pow_ui(&t2, &dm, 4); iv_mul(&t2, &pi2, &t2); iv_div(&k1, &t1, &t2);

                        if (fam == 1) { iv_mul(&k0, &two, &k0); iv_mul(&k1, &two, &k1); }
                        iv_add(&s0, &s0, &k0);
                        iv_add(&s1, &s1, &k1);
                        iv_clear(&dm); iv_clear(&xv); iv_clear(&ex); iv_clear(&k0); iv_clear(&k1);
                    }
                }
            }
        }
    }
    iv_set_si(&t1, 128); iv_mul(&t1, &t1, T_iv); iv_div(&t1, &six, &t1);
    iv_neg(&t1, &t1); iv_exp(&z, &t1);
    iv_require(mpfr_cmp_ui(z.hi, 1) < 0, "axial remote tail z < 1");
    iv_sub(&t1, &one, &z); iv_div(&t2, &six, &t1);
    iv_sqr(&t3, &t1); iv_div(&t3, &z, &t3); iv_add(&t2, &t2, &t3);
    iv_pow_ui(&t1, &z, 6); iv_mul(&t2, &t1, &t2);
    iv_set_si(&t1, 3L * 81L * 256L * 30L); iv_mul(&t2, &t1, &t2); iv_div(&tail, &t2, &pi2);
    iv_add(r0_out, &s0, &tail);
    iv_add(r1_out, &s1, &tail);

    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&six);
    iv_clear(&sq32); iv_clear(&sq7); iv_clear(&sqpi); iv_clear(&pi2); iv_clear(&two_pi2);
    iv_clear(&q14_mb); iv_clear(&s0); iv_clear(&s1); iv_clear(&z); iv_clear(&tail);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s5_axial_late(
    iv_t *out, const iv_t *T_iv, int order, const iv_t *b_iv, const iv_t *pi,
    const long C4[49], const long C3[49]
) {
    iv_t one, two, four, v, sqv, s, th, t1, t2, t3;
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&v); iv_init(&sqv);
    iv_init(&s); iv_init(&th); iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4);

    iv_sqr(&t1, pi); iv_set_si(&t2, 16); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, T_iv);
    iv_neg(&t1, &t1); iv_exp(&v, &t1); iv_sqrt(&sqv, &v);
    iv_set_si(&s, 0);
    for (int i = 1; i <= 48; i++) {
        for (int j = 1; j <= 48 - i; j++) {
            long mult = C4[i] * C3[j];
            if (mult == 0) continue;
            iv_set_si(&t1, i); iv_sqrt(&t1, &t1); iv_mul(&t1, &t1, pi); iv_mul(&t1, &t1, b_iv);
            if (mpfr_cmp_ui(t1.hi, 1) > 0) iv_set_si(&t1, 1);
            iv_set_si(&t2, j); iv_div(&t1, &t1, &t2);
            if (order == 1) {
                iv_set_si(&t2, i + j); iv_mul(&t2, &t2, &four); iv_mul(&t2, &t2, pi);
                iv_div(&t1, &t1, &t2);
            }
            iv_pow_ui(&t2, &v, (unsigned long)(i + j));
            iv_mul(&t1, &t1, &t2);
            iv_set_si(&t3, mult); iv_mul(&t1, &t3, &t1);
            iv_add(&s, &s, &t1);
        }
    }
    iv_pow_ui(&t1, &sqv, 3); iv_sub(&t1, &one, &t1);
    iv_mul(&t2, &two, &sqv); iv_div(&t2, &t2, &t1); iv_add(&t2, &one, &t2);
    iv_pow_ui(&th, &t2, 7);
    iv_pow_ui(&t1, &sqv, 49); iv_mul(&t1, &t1, &th);
    iv_add(&s, &s, &t1);
    iv_set_si(&t1, 32); iv_mul(&t1, &t1, &s); iv_div(out, &t1, pi);

    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&v); iv_clear(&sqv);
    iv_clear(&s); iv_clear(&th); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s5_precompute_axial_bulk(
    const s5_ctx_t *ctx, const s5_face_pre_t *fp, s5_bolt_pre_t *bp
) {
    s5_certify_positive_angular(&bp->pos_src, &bp->pos_T);

    iv_t a, b, r_max, lo_c, hi_c, guard_c, F_b, one, two, three, four, five, six, seven, eight, pi;
    iv_t sq2, sq3, sq5, sq7, sq14, L_tor, common, prim, t1, t2, t3;
    iv_init(&a); iv_init(&b); iv_init(&r_max); iv_init(&lo_c); iv_init(&hi_c); iv_init(&guard_c); iv_init(&F_b);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&five);
    iv_init(&six); iv_init(&seven); iv_init(&eight); iv_init(&pi);
    iv_init(&sq2); iv_init(&sq3); iv_init(&sq5); iv_init(&sq7); iv_init(&sq14);
    iv_init(&L_tor); iv_init(&common); iv_init(&prim); iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&a, 1, 300); iv_set_frac_si(&b, 1, 25); iv_set_frac_si(&r_max, 7, 1500);
    iv_set_frac_si(&lo_c, 19, 4800); iv_set_frac_si(&hi_c, 1, 240); iv_set_frac_si(&guard_c, 39, 1000);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&five, 5); iv_set_si(&six, 6); iv_set_si(&seven, 7); iv_set_si(&eight, 8);
    iv_pi(&pi);
    iv_sqrt(&sq2, &two); iv_sqrt(&sq3, &three); iv_sqrt(&sq5, &five); iv_sqrt(&sq7, &seven);
    iv_set_si(&t1, 14); iv_sqrt(&sq14, &t1);

    iv_div(&t1, &a, &b); iv_pow_ui(&t1, &t1, 4); iv_sub(&F_b, &one, &t1);
    iv_sqr(&L_tor, &pi); iv_set_si(&t1, 16); iv_mul(&L_tor, &t1, &L_tor);

    /* 1. Tg_torus + Volterra contraction zerr < 1 + volN */
    {
        iv_t T_acc, dl_exp, c_v, F_cv, zerr;
        iv_init(&T_acc); iv_init(&dl_exp); iv_init(&c_v); iv_init(&F_cv); iv_init(&zerr);
        iv_sqrt(&t1, &pi); iv_div(&T_acc, &two, &t1);
        iv_set_frac_si(&t1, -1, 8); iv_exp(&t1, &t1); iv_sub(&dl_exp, &one, &t1);
        for (int n = 0; n < 24; n++) {
            iv_t lv, qv, den, Bv;
            iv_init(&lv); iv_init(&qv); iv_init(&den); iv_init(&Bv);
            iv_set_frac_si(&lv, 8 + n, 8);
            iv_mul(&t1, &two, &lv); iv_neg(&t1, &t1); iv_exp(&qv, &t1);
            iv_pow_ui(&t1, &qv, 3); iv_sub(&den, &one, &t1);
            iv_add(&t2, &one, &t1); iv_mul(&t2, &two, &t2);
            iv_pow_ui(&t3, &den, 3); iv_div(&t2, &t2, &t3); iv_sqrt(&t2, &t2);
            iv_mul(&t3, &two, &qv); iv_div(&t3, &t3, &den); iv_add(&t3, &one, &t3);
            iv_mul(&Bv, &t2, &t3);
            iv_neg(&t1, &lv); iv_exp(&t1, &t1); iv_mul(&t1, &t1, &dl_exp);
            iv_mul(&t1, &Bv, &t1); iv_add(&T_acc, &T_acc, &t1);
            iv_clear(&lv); iv_clear(&qv); iv_clear(&den); iv_clear(&Bv);
        }
        {
            iv_t qv, den, Bv;
            iv_init(&qv); iv_init(&den); iv_init(&Bv);
            iv_set_si(&t1, -8); iv_exp(&qv, &t1);
            iv_pow_ui(&t1, &qv, 3); iv_sub(&den, &one, &t1);
            iv_add(&t2, &one, &t1); iv_mul(&t2, &two, &t2);
            iv_pow_ui(&t3, &den, 3); iv_div(&t2, &t2, &t3); iv_sqrt(&t2, &t2);
            iv_mul(&t3, &two, &qv); iv_div(&t3, &t3, &den); iv_add(&t3, &one, &t3);
            iv_mul(&Bv, &t2, &t3);
            iv_set_si(&t1, -4); iv_exp(&t1, &t1); iv_mul(&t1, &Bv, &t1);
            iv_add(&T_acc, &T_acc, &t1);
            iv_clear(&qv); iv_clear(&den); iv_clear(&Bv);
        }
        iv_mul(&t1, &four, &pi); iv_div(&bp->Tg_torus, &T_acc, &t1);
        iv_up_point(&bp->Tg_torus, &bp->Tg_torus);

        iv_mul(&c_v, &two, &a);
        iv_div(&t1, &a, &c_v); iv_pow_ui(&t1, &t1, 4); iv_sub(&F_cv, &one, &t1);
        iv_set_si(&t1, 384); iv_sqrt(&t1, &t1); iv_mul(&t1, &pi, &t1);
        iv_sub(&t2, &b, &c_v); iv_sqr(&t2, &t2); iv_mul(&t2, &F_cv, &t2); iv_mul(&t2, &two, &t2);
        iv_div(&t1, &t1, &t2);
        iv_set_frac_si(&t2, 3, 2); iv_sqrt(&t2, &t2); iv_mul(&t1, &t1, &t2);
        iv_sqr(&t2, &r_max); iv_set_si(&t3, 24); iv_div(&t2, &t2, &t3);
        iv_mul(&zerr, &t1, &t2);
        iv_require(mpfr_cmp_ui(zerr.hi, 1) < 0, "Volterra z_W transfer contraction < 1 on [a, 7a/5]");

        iv_div(&t1, &b, &a); iv_log(&t1, &t1); iv_mul(&t1, &four, &t1);
        iv_div(&t2, &r_max, &b); iv_pow_ui(&t2, &t2, 4); iv_sub(&t2, &one, &t2);
        iv_div(&t1, &t1, &t2);
        iv_mul(&bp->volN, &t1, &bp->Tg_torus);
        iv_up_point(&bp->volN, &bp->volN);
        iv_clear(&T_acc); iv_clear(&dl_exp); iv_clear(&c_v); iv_clear(&F_cv); iv_clear(&zerr);
    }

    iv_mul(&t1, &two, &sq2); iv_mul(&t2, &b, &F_b); iv_div(&common, &t1, &t2);
    iv_mul(&prim, &two, &bp->Tg_torus);

    /* 2. mu_radial & volM */
    {
        iv_t ba_diff, C_m, t_m, g_m, h_sup, allm, mean_m;
        iv_init(&ba_diff); iv_init(&C_m); iv_init(&t_m); iv_init(&g_m);
        iv_init(&h_sup); iv_init(&allm); iv_init(&mean_m);

        iv_sqr(&t1, &b); iv_sqr(&t2, &a); iv_sub(&t1, &t1, &t2); iv_sqrt(&ba_diff, &t1);
        iv_div(&t1, &r_max, &five); iv_add(&t1, &t1, &ba_diff); iv_div(&bp->mu_radial, &t1, &sq2);
        iv_up_point(&bp->mu_radial, &bp->mu_radial);

        iv_sqr(&t1, &a); iv_set_si(&t2, 40); iv_div(&C_m, &t2, &t1);
        iv_div(&t_m, &one, &C_m);
        iv_set_si(&t1, -2); iv_exp(&t1, &t1); iv_sub(&t1, &one, &t1);
        iv_div(&t1, &C_m, &t1); iv_sqrt(&g_m, &t1);
        iv_sqr(&t1, &b); iv_set_si(&t2, 16); iv_div(&h_sup, &t1, &t2);
        iv_mul(&t1, &two, &t_m); iv_add(&t1, &h_sup, &t1);
        iv_mul(&t1, &g_m, &t1); iv_mul(&allm, &sq2, &t1);
        iv_div(&t1, &r_max, &four); iv_add(&t1, &ba_diff, &t1); iv_div(&mean_m, &t1, &sq2);
        iv_add(&t1, &allm, &mean_m);
        iv_set_frac_si(&t2, 2, 3); iv_sqrt(&t2, &t2);
        iv_mul(&bp->volM, &t1, &t2);
        iv_up_point(&bp->volM, &bp->volM);

        iv_clear(&ba_diff); iv_clear(&C_m); iv_clear(&t_m); iv_clear(&g_m);
        iv_clear(&h_sup); iv_clear(&allm); iv_clear(&mean_m);
    }

    /* 3. ordin_Mc (face_plain.py + plain_join.py with -(1/3)(L_g - L_0)dq) & bolt_scalar (face_ball.py lines 57-68) */
    {
        iv_t flux_c, flux_e, flux_f, d0_ext_max, J_op, delta_t, late_t, nsum, isum, temp_t[6], temp_lat[6], tinv_t[4], tinv_D[4];
        iv_init(&flux_c); iv_init(&flux_e); iv_init(&flux_f); iv_init(&d0_ext_max); iv_init(&J_op);
        iv_init(&delta_t); iv_init(&late_t); iv_init(&nsum); iv_init(&isum);

        iv_set_si(&d0_ext_max, 0);
        for (int i = 0; i < ctx->n_jets; i++) iv_max_ab(&d0_ext_max, &d0_ext_max, &ctx->rows[i].d0_phi);
        iv_sqr(&t1, &ctx->k_ext_all); iv_sub(&t2, &t1, &one);
        iv_pow_ui(&t3, &ctx->k_ext_all, 3); iv_mul(&t2, &t2, &t3); iv_mul(&t2, &t2, &sq7);
        iv_add(&J_op, &t2, &d0_ext_max);

        iv_set_frac_si(&t1, 4, 5); iv_pow_ui(&t1, &t1, 4); iv_sub(&t1, &one, &t1); iv_sqrt(&t1, &t1);
        iv_div(&flux_c, &one, &t1);
        iv_sqrt(&t1, &ctx->tau2_ext_all); iv_mul(&t1, &ctx->Q0_max, &t1); iv_div(&t1, &t1, &three); iv_add(&t1, &one, &t1);
        iv_sqr(&t2, &ctx->k_ext_all); iv_mul(&flux_e, &t2, &t1);
        iv_mul(&t2, &J_op, &ctx->Q1_max); iv_div(&t2, &t2, &three);
        iv_add(&flux_e, &flux_e, &t2);
        iv_max_ab(&flux_f, &flux_c, &flux_e);
        iv_clear(&d0_ext_max); iv_clear(&J_op);

        /* bolt_scalar from Q0_max & fp->face_scalar (face_ball.py lines 44-68) */
        {
            iv_t R0_s, T_s, v_s, th_s, spec_s, edge_s, x0_s, norm_s, be_s, bl_s, fr_s;
            iv_init(&R0_s); iv_init(&T_s); iv_init(&v_s); iv_init(&th_s); iv_init(&spec_s);
            iv_init(&edge_s); iv_init(&x0_s); iv_init(&norm_s); iv_init(&be_s); iv_init(&bl_s); iv_init(&fr_s);

            iv_set_frac_si(&R0_s, 1, 20);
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

            iv_mul(&edge_s, &six, &R0_s);
            iv_mul(&t1, &two, &b);
            iv_require(mpfr_lessequal_p(t1.hi, edge_s.lo), "edge = 6*R0 >= 2*b");
            iv_sqr(&t1, &edge_s); iv_set_si(&t2, 16); iv_mul(&t2, &t2, &T_s); iv_div(&x0_s, &t1, &t2);

            iv_sqr(&t1, &edge_s); iv_sqr(&t2, &b); iv_sub(&t1, &t1, &t2);
            iv_sqr(&t3, &R0_s); iv_sub(&t3, &t3, &t2); iv_div(&t1, &t1, &t3); iv_log(&norm_s, &t1);
            iv_div(&t1, &one, &x0_s); iv_add(&t1, &one, &t1); iv_mul(&t1, &two, &t1);
            iv_neg(&t2, &x0_s); iv_exp(&t2, &t2); iv_mul(&t1, &t1, &t2);
            iv_add(&norm_s, &norm_s, &t1);

            iv_set_frac_si(&t1, 3, 2); iv_sqrt(&t1, &t1);
            iv_div(&t2, &b, &four); iv_mul(&be_s, &t2, &t1);
            iv_mul(&be_s, &be_s, &norm_s); iv_mul(&be_s, &be_s, &ctx->Q0_max);

            iv_mul(&t1, &three, &spec_s); iv_div(&t1, &t1, &seven); iv_sqrt(&t1, &t1);
            iv_mul(&bl_s, &t2, &ctx->Q0_max); iv_mul(&bl_s, &bl_s, &t1);

            /* frame = 2 * common * Tg_torus * sqrt(7) * (1/sqrt(F_b) - 1) * face_scalar */
            iv_sqrt(&t1, &F_b); iv_div(&t1, &one, &t1); iv_sub(&t1, &t1, &one);
            iv_mul(&fr_s, &prim, &common); iv_mul(&fr_s, &fr_s, &sq7);
            iv_mul(&fr_s, &fr_s, &t1); iv_mul(&fr_s, &fr_s, &fp->face_scalar);

            iv_add(&t1, &be_s, &bl_s); iv_mul(&t1, &common, &t1); iv_div(&t1, &t1, &three);
            iv_add(&bp->bolt_scalar, &t1, &fr_s);
            iv_up_point(&bp->bolt_scalar, &bp->bolt_scalar);

            iv_clear(&R0_s); iv_clear(&T_s); iv_clear(&v_s); iv_clear(&th_s); iv_clear(&spec_s);
            iv_clear(&edge_s); iv_clear(&x0_s); iv_clear(&norm_s); iv_clear(&be_s); iv_clear(&bl_s); iv_clear(&fr_s);
        }

        const long temp_ms[6] = { 1, 2, 3, 4, 6, 8 };
        const long tinv_ms[4] = { 4, 6, 8, 10 };
        for (int k = 0; k < 6; k++) {
            iv_init(&temp_t[k]); iv_init(&temp_lat[k]);
            iv_set_frac_si(&temp_t[k], temp_ms[k], 1000);
            s5_torus_lat3(&temp_lat[k], &temp_t[k], &L_tor);
        }
        for (int k = 0; k < 4; k++) {
            iv_init(&tinv_t[k]); iv_init(&tinv_D[k]);
            iv_set_frac_si(&tinv_t[k], tinv_ms[k], 1000);
            s5_torus_lat3(&t1, &tinv_t[k], &L_tor);
            iv_mul(&t2, &three, &L_tor); iv_div(&t1, &t1, &t2); iv_sqrt(&tinv_D[k], &t1);
        }

        iv_set_frac_si(&delta_t, 1, 100000);
        iv_set_frac_si(&late_t, 1, 20);

        for (int k = 0; k < 4; k++) {
            iv_div(&t1, &tinv_t[k], &pi); iv_sqrt(&t1, &t1); iv_mul(&t1, &two, &t1); iv_add(&t1, &t1, &tinv_D[k]);
            if (k == 0 || mpfr_less_p(t1.hi, nsum.hi)) iv_set(&nsum, &t1);
        }
        iv_set_frac_si(&t1, 3, 2); iv_mul(&t1, &t1, &delta_t); iv_sqrt(&t1, &t1); iv_mul(&t1, &two, &t1);
        iv_mul(&nsum, &t1, &nsum);

        for (int k = 0; k < 6; k++) {
            iv_div(&t1, &temp_t[k], &delta_t); iv_log(&t1, &t1); iv_add(&t1, &t1, &one);
            iv_mul(&t1, &sq14, &t1); iv_div(&t1, &t1, &two);
            iv_mul(&t2, &four, &temp_lat[k]); iv_div(&t2, &t2, &three); iv_sqrt(&t2, &t2);
            iv_add(&t1, &t1, &t2); iv_mul(&t1, &delta_t, &t1);
            if (k == 0 || mpfr_less_p(t1.hi, isum.hi)) iv_set(&isum, &t1);
        }

        long t_ns = 10000L;
        while (t_ns < 50000000L) {
            long end_ns = (t_ns * 101L + 99L) / 100L;
            if (end_ns > 50000000L) end_ns = 50000000L;
            iv_t tv, dt_v, lat_v, sph_v, nrm_v, inv_b, mix_b;
            iv_init(&tv); iv_init(&dt_v); iv_init(&lat_v); iv_init(&sph_v);
            iv_init(&nrm_v); iv_init(&inv_b); iv_init(&mix_b);

            iv_set_frac_si(&tv, t_ns, 1000000000L);
            iv_set_frac_si(&dt_v, end_ns - t_ns, 1000000000L);
            s5_torus_lat3(&lat_v, &tv, &L_tor);

            iv_sqr(&t1, &b); iv_mul(&t2, &eight, &tv); iv_div(&t1, &t1, &t2); iv_sqrt(&sph_v, &t1);
            if (mpfr_cmp_ui(sph_v.hi, 1) > 0) iv_set_si(&sph_v, 1);

            iv_mul(&t1, &two, &tv); iv_div(&t2, &three, &t1); iv_sqrt(&t2, &t2);
            iv_div(&t3, &b, &t1);
            iv_min(&nrm_v, &t2, &t3);

            iv_mul(&t1, &three, &L_tor); iv_div(&t1, &lat_v, &t1); iv_sqrt(&inv_b, &t1);
            for (int k = 0; k < 4; k++) {
                if (mpfr_lessequal_p(tv.hi, tinv_t[k].lo)) {
                    iv_div(&t1, &tinv_t[k], &pi); iv_sqrt(&t1, &t1);
                    iv_div(&t2, &tv, &pi); iv_sqrt(&t2, &t2); iv_sub(&t1, &t1, &t2);
                    iv_mul(&t1, &two, &t1); iv_add(&t1, &t1, &tinv_D[k]);
                    if (mpfr_less_p(t1.hi, inv_b.hi)) iv_set(&inv_b, &t1);
                }
            }

            iv_mul(&t1, &four, &lat_v); iv_div(&t1, &t1, &three); iv_sqrt(&mix_b, &t1);
            for (int k = 0; k < 6; k++) {
                if (mpfr_lessequal_p(tv.hi, temp_t[k].lo)) {
                    iv_t tail_T, lg_v;
                    iv_init(&tail_T); iv_init(&lg_v);
                    iv_mul(&t1, &four, &temp_lat[k]); iv_div(&t1, &t1, &three); iv_sqrt(&tail_T, &t1);
                    iv_div(&t1, &temp_t[k], &tv); iv_log(&lg_v, &t1);
                    iv_mul(&t1, &sq14, &lg_v); iv_div(&t1, &t1, &two); iv_add(&t1, &tail_T, &t1);
                    if (mpfr_less_p(t1.hi, mix_b.hi)) iv_set(&mix_b, &t1);
                    iv_mul(&t1, &sq3, &lg_v); iv_add(&t1, &t1, &two); iv_add(&t1, &tail_T, &t1);
                    if (mpfr_less_p(t1.hi, mix_b.hi)) iv_set(&mix_b, &t1);
                    iv_clear(&tail_T); iv_clear(&lg_v);
                }
            }

            iv_mul(&t1, &dt_v, &nrm_v); iv_mul(&t1, &t1, &inv_b); iv_add(&nsum, &nsum, &t1);
            iv_mul(&t1, &dt_v, &sph_v); iv_mul(&t1, &t1, &mix_b); iv_add(&isum, &isum, &t1);

            iv_clear(&tv); iv_clear(&dt_v); iv_clear(&lat_v); iv_clear(&sph_v);
            iv_clear(&nrm_v); iv_clear(&inv_b); iv_clear(&mix_b);
            t_ns = end_ns;
        }
        {
            iv_t lat_L, sph_L, nrm_L;
            iv_init(&lat_L); iv_init(&sph_L); iv_init(&nrm_L);
            s5_torus_lat3(&lat_L, &late_t, &L_tor);
            iv_sqr(&t1, &b); iv_mul(&t2, &eight, &late_t); iv_div(&t1, &t1, &t2); iv_sqrt(&sph_L, &t1);
            if (mpfr_cmp_ui(sph_L.hi, 1) > 0) iv_set_si(&sph_L, 1);
            iv_mul(&t1, &two, &late_t); iv_div(&t2, &three, &t1); iv_sqrt(&t2, &t2);
            iv_div(&t3, &b, &t1); iv_min(&nrm_L, &t2, &t3);

            iv_mul(&t1, &three, &L_tor); iv_div(&t1, &lat_L, &t1); iv_sqrt(&t1, &t1);
            iv_mul(&t1, &nrm_L, &t1); iv_div(&t1, &t1, &L_tor); iv_add(&nsum, &nsum, &t1);

            iv_mul(&t1, &four, &lat_L); iv_div(&t1, &t1, &three); iv_sqrt(&t1, &t1);
            iv_mul(&t1, &sph_L, &t1); iv_div(&t1, &t1, &L_tor); iv_add(&isum, &isum, &t1);
            iv_clear(&lat_L); iv_clear(&sph_L); iv_clear(&nrm_L);
        }

        iv_mul(&t1, &four, &sq2); iv_div(&t1, &t1, &b); iv_mul(&t1, &t1, &nsum);
        iv_mul(&t2, &common, &isum); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &sq2, &bp->Tg_torus); iv_div(&t2, &t2, &F_b); iv_add(&t1, &t1, &t2);
        iv_mul(&bp->ordin_Mc, &flux_f, &t1);
        iv_up_point(&bp->ordin_Mc, &bp->ordin_Mc);

        for (int k = 0; k < 6; k++) { iv_clear(&temp_t[k]); iv_clear(&temp_lat[k]); }
        for (int k = 0; k < 4; k++) { iv_clear(&tinv_t[k]); iv_clear(&tinv_D[k]); }
        iv_clear(&flux_c); iv_clear(&flux_e); iv_clear(&flux_f); iv_clear(&delta_t); iv_clear(&late_t);
        iv_clear(&nsum); iv_clear(&isum);
    }

    /* 4. met_bulk_P (bulk.py on pure EH [19/4800, 1/25]) */
    {
        long C4[49], C3[49];
        s5_build_sos_counts48(C4, C3);
        iv_t T0, late0, L14, pf, pi2;
        iv_init(&T0); iv_init(&late0); iv_init(&L14); iv_init(&pf); iv_init(&pi2);
        iv_sqr(&pi2, &pi);
        iv_div(&t1, &sq7, &F_b); iv_mul(&pf, &common, &t1);

        iv_set_frac_si(&T0, 3, 1000);
        iv_mul(&t1, &four, &L_tor); iv_mul(&t1, &t1, &T0);
        iv_require(mpfr_cmp_ui(t1.lo, 1) >= 0, "4 * (16*pi^2) * T0 >= 1");
        iv_mul(&t1, &two, &T0); s5_torus_lat3(&t2, &t1, &L_tor); iv_sqrt(&late0, &t2);
        iv_set_si(&t1, -1); iv_exp(&t1, &t1);
        iv_mul(&t2, &four, &sq3); iv_mul(&t2, &t2, &t1); iv_add(&t2, &late0, &t2);
        iv_sqrt(&t1, &T0); iv_sqrt(&t1, &t1); iv_mul(&L14, &t1, &t2);

        mpq_t seg_l[3], seg_r[3];
        int seg_n[3] = { 16, 280, 16 };
        for (int s = 0; s < 3; s++) { mpq_init(seg_l[s]); mpq_init(seg_r[s]); }
        mpq_set_si(seg_l[0], 19, 4800); mpq_set_si(seg_r[0], 1, 240);
        mpq_set_si(seg_l[1], 1, 240);   mpq_set_si(seg_r[1], 39, 1000);
        mpq_set_si(seg_l[2], 39, 1000); mpq_set_si(seg_r[2], 1, 25);

        const long T_cands[6] = { 2, 3, 4, 5, 6, 8 };
        for (int ti = 0; ti < 6; ti++) {
            iv_t Tv, gr, hs, mg, mh, e1, e2, lt1, lt2, cand;
            iv_init(&Tv); iv_init(&gr); iv_init(&hs); iv_init(&mg); iv_init(&mh);
            iv_init(&e1); iv_init(&e2); iv_init(&lt1); iv_init(&lt2); iv_init(&cand);
            iv_set_frac_si(&Tv, T_cands[ti], 1000);
            iv_set_si(&gr, 0); iv_set_si(&hs, 0); iv_set_si(&mg, 0); iv_set_si(&mh, 0);

            for (int sg = 0; sg < 3; sg++) {
                int pcs = seg_n[sg];
                mpq_t dq, lq, uq, stepq, bmL_q, bmU_q;
                mpq_init(dq); mpq_init(lq); mpq_init(uq); mpq_init(stepq);
                mpq_init(bmL_q); mpq_init(bmU_q);
                mpq_sub(dq, seg_r[sg], seg_l[sg]);
                mpq_set_si(stepq, 1, (unsigned long)pcs); mpq_mul(stepq, dq, stepq);
                for (int i = 0; i < pcs; i++) {
                    mpq_set_si(lq, i, 1); mpq_mul(lq, lq, stepq); mpq_add(lq, seg_l[sg], lq);
                    mpq_add(uq, lq, stepq);
                    mpq_sub(bmL_q, seg_r[2], lq);
                    mpq_sub(bmU_q, seg_r[2], uq);
                    iv_t L, U, wid, etaL, FL, cut_v, C_v, A_v, rad, wt1, wt2, taper, scale;
                    iv_t g1, hbar, w4, q1, fT, dr, div_v, W_v, divD;
                    iv_init(&L); iv_init(&U); iv_init(&wid); iv_init(&etaL); iv_init(&FL);
                    iv_init(&cut_v); iv_init(&C_v); iv_init(&A_v); iv_init(&rad); iv_init(&wt1); iv_init(&wt2);
                    iv_init(&taper); iv_init(&scale); iv_init(&g1); iv_init(&hbar); iv_init(&w4);
                    iv_init(&q1); iv_init(&fT); iv_init(&dr); iv_init(&div_v); iv_init(&W_v); iv_init(&divD);

                    iv_set_q(&L, lq); iv_set_q(&U, uq); iv_set_q(&wid, stepq);
                    iv_div(&t1, &a, &L); iv_pow_ui(&etaL, &t1, 4);
                    iv_sub(&FL, &one, &etaL);
                    if (sg == 0) {
                        iv_sub(&t1, &U, &lo_c); iv_sub(&t2, &hi_c, &lo_c); iv_div(&cut_v, &t1, &t2);
                        if (mpfr_cmp_ui(cut_v.hi, 1) > 0) iv_set_si(&cut_v, 1);
                    } else iv_set_si(&cut_v, 1);

                    iv_mul(&t1, &two, &sq2); iv_mul(&t1, &t1, &etaL); iv_mul(&t1, &t1, &cut_v);
                    iv_mul(&t2, &L, &FL); iv_div(&C_v, &t1, &t2);
                    iv_mul(&t1, &sq5, &sq2); iv_mul(&t1, &t1, &etaL); iv_mul(&t1, &t1, &cut_v);
                    iv_sqr(&t2, &FL); iv_div(&A_v, &t1, &t2);
                    iv_pow_ui(&t1, &U, 3); iv_mul(&t1, &t1, &pi2); iv_mul(&rad, &two, &t1);

                    iv_set_q(&t1, bmL_q); iv_set_q(&t2, bmU_q);
                    iv_sqrt(&t3, &t1); iv_sqrt(&t1, &t3); iv_pow_ui(&t1, &t1, 3);
                    if (mpq_sgn(bmU_q) == 0) iv_set_si(&t3, 0);
                    else { iv_sqrt(&t3, &t2); iv_sqrt(&t3, &t3); iv_pow_ui(&t3, &t3, 3); }
                    iv_sub(&t1, &t1, &t3); iv_set_frac_si(&t3, 4, 3); iv_mul(&wt1, &t3, &t1);

                    iv_set_q(&t1, bmL_q); iv_sqrt(&t1, &t1);
                    if (mpq_sgn(bmU_q) == 0) iv_set_si(&t3, 0);
                    else iv_sqrt(&t3, &t2);
                    iv_sub(&t1, &t1, &t3); iv_mul(&wt2, &two, &t1);

                    if (sg < 2) {
                        iv_set_si(&taper, 1);
                        iv_sub(&t1, &b, &U); iv_div(&w4, &wid, &t1);
                    } else {
                        iv_sub(&t1, &b, &L); iv_sub(&t2, &b, &guard_c); iv_div(&taper, &t1, &t2);
                        if (mpfr_cmp_ui(taper.hi, 1) > 0) iv_set_si(&taper, 1);
                        iv_div(&w4, &wid, &t2);
                    }
                    iv_mul(&t1, &cut_v, &etaL); iv_div(&scale, &t1, &FL);

                    iv_pow_ui(&t1, &b, 3); iv_mul(&t1, &t1, &pi2); iv_mul(&t1, &eight, &t1);
                    iv_div(&g1, &U, &t1);
                    iv_add(&t1, &b, &L); iv_pow_ui(&t2, &b, 3); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &pi2);
                    iv_div(&hbar, &U, &t1);

                    iv_mul(&t1, &g1, &hbar); iv_div(&t1, &t1, &pi); iv_sqrt(&t1, &t1);
                    iv_mul(&t1, &two, &t1); iv_mul(&q1, &t1, &wt2);

                    iv_mul(&t1, &four, &pi); iv_mul(&t1, &t1, &Tv); iv_sqr(&t1, &t1);
                    iv_mul(&t2, &eight, &Tv); iv_mul(&t1, &t1, &t2);
                    iv_mul(&t2, &U, &b); iv_div(&fT, &t2, &t1);

                    iv_mul(&t1, &prim, &fT); iv_mul(&t1, &t1, &wid); iv_add(&t2, &q1, &t1);
                    iv_div(&dr, &t2, &six);

                    iv_pow_ui(&t3, &g1, 3); iv_mul(&t3, &t3, &hbar); iv_sqrt(&t3, &t3); iv_sqrt(&t3, &t3);
                    iv_mul(&t3, &L14, &t3); iv_mul(&t3, &sq2, &t3); iv_mul(&div_v, &t3, &wt1);

                    iv_div(&t3, &two, &FL); iv_add(&t3, &eight, &t3); iv_mul(&t3, &t3, &dr);
                    iv_add(&W_v, &t2, &t3);
                    iv_div(&t3, &one, &FL); iv_add(&t3, &one, &t3); iv_mul(&t3, &t3, &div_v);
                    iv_div(&t3, &t3, &L); iv_add(&W_v, &W_v, &t3);

                    iv_mul(&t1, &sq3, &hbar); iv_mul(&t1, &t1, &w4);
                    iv_div(&t2, &one, &Tv); iv_sqrt(&t2, &t2); iv_sqrt(&t2, &t2);
                    iv_mul(&t2, &t2, &L14); iv_mul(&t2, &t2, &fT); iv_mul(&t2, &t2, &wid); iv_mul(&t2, &t2, &taper);
                    iv_add(&t1, &t1, &t2); iv_mul(&t1, &t1, &U); iv_mul(&t1, &sq2, &t1); iv_div(&divD, &t1, &six);

                    iv_mul(&t1, &U, &dr); iv_add(&t1, &t1, &div_v); iv_mul(&t1, &C_v, &t1); iv_mul(&t1, &rad, &t1);
                    iv_add(&gr, &gr, &t1);
                    iv_mul(&t1, &W_v, &taper); iv_add(&t1, &t1, &divD); iv_mul(&t1, &scale, &t1); iv_mul(&t1, &rad, &t1);
                    iv_add(&hs, &hs, &t1);
                    iv_mul(&t1, &rad, &wid); iv_mul(&t2, &t1, &C_v); iv_add(&mg, &mg, &t2);
                    iv_mul(&t2, &t1, &A_v); iv_mul(&t2, &t2, &taper); iv_add(&mh, &mh, &t2);

                    iv_clear(&L); iv_clear(&U); iv_clear(&wid); iv_clear(&etaL); iv_clear(&FL);
                    iv_clear(&cut_v); iv_clear(&C_v); iv_clear(&A_v); iv_clear(&rad); iv_clear(&wt1); iv_clear(&wt2);
                    iv_clear(&taper); iv_clear(&scale); iv_clear(&g1); iv_clear(&hbar); iv_clear(&w4);
                    iv_clear(&q1); iv_clear(&fT); iv_clear(&dr); iv_clear(&div_v); iv_clear(&W_v); iv_clear(&divD);
                }
                mpq_clear(dq); mpq_clear(lq); mpq_clear(uq); mpq_clear(stepq);
                mpq_clear(bmL_q); mpq_clear(bmU_q);
            }
            s5_axial_remote_early(&e1, &e2, &Tv, &b, &b, &pi);
            s5_axial_late(&lt1, &Tv, 1, &b, &pi, C4, C3);
            s5_axial_late(&lt2, &Tv, 2, &b, &pi, C4, C3);

            iv_set(&cand, &gr); iv_add(&cand, &cand, &hs);
            iv_mul(&t1, &mg, &e1); iv_mul(&t2, &mh, &e2); iv_add(&t1, &t1, &t2);
            iv_mul(&t1, &prim, &t1); iv_add(&cand, &cand, &t1);
            iv_mul(&t1, &mg, &lt1); iv_mul(&t2, &mh, &lt2); iv_add(&t1, &t1, &t2);
            iv_mul(&t1, &three, &t1); iv_div(&t1, &t1, &eight); iv_add(&cand, &cand, &t1);
            iv_mul(&cand, &pf, &cand);

            if (ti == 0 || mpfr_less_p(cand.hi, bp->met_bulk_P.hi)) iv_set(&bp->met_bulk_P, &cand);
            iv_clear(&Tv); iv_clear(&gr); iv_clear(&hs); iv_clear(&mg); iv_clear(&mh);
            iv_clear(&e1); iv_clear(&e2); iv_clear(&lt1); iv_clear(&lt2); iv_clear(&cand);
        }
        iv_up_point(&bp->met_bulk_P, &bp->met_bulk_P);
        for (int s = 0; s < 3; s++) { mpq_clear(seg_l[s]); mpq_clear(seg_r[s]); }
        iv_clear(&T0); iv_clear(&late0); iv_clear(&L14); iv_clear(&pf); iv_clear(&pi2);
    }

    iv_clear(&a); iv_clear(&b); iv_clear(&r_max); iv_clear(&lo_c); iv_clear(&hi_c); iv_clear(&guard_c); iv_clear(&F_b);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&five);
    iv_clear(&six); iv_clear(&seven); iv_clear(&eight); iv_clear(&pi);
    iv_clear(&sq2); iv_clear(&sq3); iv_clear(&sq5); iv_clear(&sq7); iv_clear(&sq14);
    iv_clear(&L_tor); iv_clear(&common); iv_clear(&prim); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

#endif /* G2_A300_STEP05_AXIAL_PRE_H */
