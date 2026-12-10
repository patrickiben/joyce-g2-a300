#ifndef G2_STEP08_ASSEMBLE_MPFR_H
#define G2_STEP08_ASSEMBLE_MPFR_H

/*
 * Step 8 Outward-Rounded 192-bit MPFR Hypergeometric Green Comparison & Continuum Row
 * Assembler (assemble.py, a = 1, b = 3/80 = 1.5 s):
 *  - Pure 192-bit MPFR S_flat(t') with exact sum-of-two-squares integrand and closed-form
 *    Gaussian tail on [8, oo) (zero flint acb.integral, zero 1e-15 heuristic),
 *  - Hypergeometric 2F1 Green barrier functions p(x), q_s(x), h(x) with certified geometric
 *    series remainder balls,
 *  - 240-box continuum comparison across [1, Rp(1.02)] .. [Rp(12.5), Rp(29)] certifying
 *    X_MODEL_CORE on [1, 14.94] and N005_MAX_1_ROUT on [1, Rout].
 */

#include "step08_table_build_mpfr.h"

#define S8_NB_CMP 240
#define S8_NPOLES 7

static inline void s8_mb_erfc(mb_t *r, const mb_t *a) {
    iv_t ia, ir;
    iv_init(&ia); iv_init(&ir);
    mb_to_iv(&ia, a);
    iv_require(mpfr_sgn(ia.lo) >= 0, "s8_mb_erfc requires a >= 0");
    /* erfc is strictly decreasing on [0, oo) */
    mpfr_erfc(ir.lo, ia.hi, MPFR_RNDD);
    mpfr_erfc(ir.hi, ia.lo, MPFR_RNDU);
    mb_from_iv(r, &ir);
    iv_clear(&ia); iv_clear(&ir);
}

/*
 * S_flat(tc) = (16 / (15 * sqrt(pi))) * int_{u0}^{oo} sqrt((25/81) g9^2 - (7/9) g9 g7 + (49/36) g7^2) / u du
 * where u0 = sqrt((9/128) * (0.005 / tc)) = sqrt(9 / (25600 * tc)), and
 * (25/81) g9^2 - (7/9) g9 g7 + (49/36) g7^2 == ((5/9) g9 - (7/10) g7)^2 + ((14/15) g7)^2.
 */
static inline void s8_Sflat_mpfr(mb_t *out, const mb_t *tc) {
    const int NU = 2048;
    mb_t pi_b, sq_pi, u0, eight, lg_rat, acc, tail, c59, c710, c1415, half, c32, c52, c72, t1, t2;
    mb_init(&pi_b); mb_init(&sq_pi); mb_init(&u0); mb_init(&eight); mb_init(&lg_rat);
    mb_init(&acc); mb_init(&tail); mb_init(&c59); mb_init(&c710); mb_init(&c1415);
    mb_init(&half); mb_init(&c32); mb_init(&c52); mb_init(&c72); mb_init(&t1); mb_init(&t2);

    mb_pi(&pi_b); mb_sqrt(&sq_pi, &pi_b);
    mb_set_si(&eight, 8);
    mb_set_frac_si(&c59, 5, 9);
    mb_set_frac_si(&c710, 7, 10);
    mb_set_frac_si(&c1415, 14, 15);
    mb_set_frac_si(&half, 1, 2);
    mb_set_frac_si(&c32, 3, 2);
    mb_set_frac_si(&c52, 5, 2);
    mb_set_frac_si(&c72, 7, 2);

    mb_set_si(&t1, 25600); mb_mul(&t1, &t1, tc);
    mb_set_si(&t2, 9); mb_div(&t1, &t2, &t1);
    mb_sqrt(&u0, &t1);
    iv_require(mb_gt_strict(&eight, &u0), "s8_Sflat_mpfr u0 >= 8");

    mb_div(&t1, &eight, &u0);
    mb_log(&lg_rat, &t1);
    mb_set_si(&acc, 0);

    mb_t y_prev, y_next, U, du, em, g7, g9, up2, up3, up5, up7, q1, q2;
    mb_init(&y_prev); mb_init(&y_next); mb_init(&U); mb_init(&du); mb_init(&em);
    mb_init(&g7); mb_init(&g9); mb_init(&up2); mb_init(&up3); mb_init(&up5); mb_init(&up7);
    mb_init(&q1); mb_init(&q2);
    mb_set(&y_prev, &u0);

    for (int k = 1; k <= NU; k++) {
        if (k == NU) {
            mb_set(&y_next, &eight);
        } else {
            mb_set_frac_si(&t1, k, NU);
            mb_mul(&t1, &lg_rat, &t1);
            mb_exp(&t1, &t1);
            mb_mul(&y_next, &u0, &t1);
        }
        iv_t ip, in, iu;
        iv_init(&ip); iv_init(&in); iv_init(&iu);
        mb_to_iv(&ip, &y_prev); mb_to_iv(&in, &y_next);
        mpfr_set(iu.lo, ip.lo, MPFR_RNDD);
        mpfr_set(iu.hi, in.hi, MPFR_RNDU);
        mb_from_iv(&U, &iu);
        mpfr_sub(iu.hi, in.hi, ip.lo, MPFR_RNDU);
        mpfr_set(du.mid, iu.hi, MPFR_RNDU);
        mpfr_set_si(du.rad, 0, MPFR_RNDU);
        iv_clear(&ip); iv_clear(&in); iv_clear(&iu);

        mb_mul(&up2, &U, &U);
        mb_mul(&up3, &up2, &U);
        mb_mul(&up5, &up3, &up2);
        mb_mul(&up7, &up5, &up2);
        mb_neg(&t1, &up2); mb_exp(&em, &t1);
        s8_mb_erfc(&t1, &U);
        mb_mul(&g7, &sq_pi, &t1);
        mb_mul(&g7, &g7, &half); mb_fma(&g7, &U, &em);
        mb_mul(&g7, &g7, &c32);  mb_fma(&g7, &up3, &em);
        mb_mul(&g7, &g7, &c52);  mb_fma(&g7, &up5, &em);
        mb_mul(&g9, &g7, &c72);  mb_fma(&g9, &up7, &em);

        mb_mul(&q1, &c59, &g9);
        mb_mul(&t1, &c710, &g7);
        mb_sub(&q1, &q1, &t1);
        mb_mul(&q1, &q1, &q1);
        mb_mul(&q2, &c1415, &g7);
        mb_fma(&q1, &q2, &q2);
        mb_sqrt(&t1, &q1);
        mb_div(&t1, &t1, &U);
        mb_fma(&acc, &t1, &du);

        mb_set(&y_prev, &y_next);
    }

    /* Tail on [8, oo): <= (33/160) * 274822 * exp(-64) */
    mb_set_si(&t1, -64); mb_exp(&t1, &t1);
    mb_set_frac_si(&t2, 33L * 274822L, 160L);
    mb_mul(&tail, &t1, &t2);
    mb_add(&acc, &acc, &tail);

    mb_set_frac_si(&t1, 16, 15);
    mb_div(&t1, &t1, &sq_pi);
    mb_mul(out, &t1, &acc);
    mb_up_point(out, out);

    mb_clear(&y_prev); mb_clear(&y_next); mb_clear(&U); mb_clear(&du); mb_clear(&em);
    mb_clear(&g7); mb_clear(&g9); mb_clear(&up2); mb_clear(&up3); mb_clear(&up5); mb_clear(&up7);
    mb_clear(&q1); mb_clear(&q2);
    mb_clear(&pi_b); mb_clear(&sq_pi); mb_clear(&u0); mb_clear(&eight); mb_clear(&lg_rat);
    mb_clear(&acc); mb_clear(&tail); mb_clear(&c59); mb_clear(&c710); mb_clear(&c1415);
    mb_clear(&half); mb_clear(&c32); mb_clear(&c52); mb_clear(&c72); mb_clear(&t1); mb_clear(&t2);
}

static inline void s8_F_hyp(mb_t *out, const mb_t *a, const mb_t *b, const mb_t *c, const mb_t *x) {
    mb_t t, s, ax, one, thr, n1, n2, d1, d2, rem;
    mb_init(&t); mb_init(&s); mb_init(&ax); mb_init(&one); mb_init(&thr);
    mb_init(&n1); mb_init(&n2); mb_init(&d1); mb_init(&d2); mb_init(&rem);
    mb_set_si(&t, 1); mb_set_si(&s, 1); mb_set_si(&one, 1);
    mb_set_str(&thr, "1e-32");
    mb_abs(&ax, x);
    iv_require(mb_gt_strict(&one, &ax), "s8_F_hyp |x| >= 1");

    int n = 0;
    while (1) {
        mb_set_si(&n1, n);
        mb_add(&n2, b, &n1);
        mb_add(&d1, c, &n1);
        mb_add(&n1, a, &n1);
        mb_set_si(&d2, n + 1);
        mb_mul(&n1, &n1, &n2);
        mb_mul(&d1, &d1, &d2);
        mb_div(&n1, &n1, &d1);
        mb_mul(&n1, &n1, x);
        mb_mul(&t, &t, &n1);
        mb_add(&s, &s, &t);
        n++;
        mb_abs(&n1, &t);
        if (n > 12 && mb_gt_strict(&thr, &n1)) break;
        iv_require(n <= 6000, "s8_F_hyp did not converge");
    }
    mb_abs(&n1, &t);
    mb_mul(&rem, &n1, &ax);
    mb_sub(&d1, &one, &ax);
    mb_div(&rem, &rem, &d1);
    mb_set_si(&n2, 2); mb_mul(&rem, &rem, &n2);
    mb_up_point(&rem, &rem);
    mb_set(out, &s);
    mpfr_add(out->rad, out->rad, rem.mid, MPFR_RNDU);

    mb_clear(&t); mb_clear(&s); mb_clear(&ax); mb_clear(&one); mb_clear(&thr);
    mb_clear(&n1); mb_clear(&n2); mb_clear(&d1); mb_clear(&d2); mb_clear(&rem);
}

static inline void s8_pq_hyp(mb_t *p_out, mb_t *qs_out, const mb_t *x) {
    mb_t s17, one, four, hA, hB, hf, c32, ha2, hb2, sqx;
    mb_init(&s17); mb_init(&one); mb_init(&four); mb_init(&hA); mb_init(&hB);
    mb_init(&hf); mb_init(&c32); mb_init(&ha2); mb_init(&hb2); mb_init(&sqx);
    mb_set_si(&s17, 17); mb_sqrt(&s17, &s17);
    mb_set_si(&one, 1); mb_set_si(&four, 4);
    mb_set_frac_si(&hf, 1, 2); mb_set_frac_si(&c32, 3, 2);
    mb_add(&hA, &one, &s17); mb_div(&hA, &hA, &four);
    mb_sub(&hB, &one, &s17); mb_div(&hB, &hB, &four);

    s8_F_hyp(p_out, &hA, &hB, &hf, x);
    mb_add(&ha2, &hA, &hf); mb_add(&hb2, &hB, &hf);
    s8_F_hyp(qs_out, &ha2, &hb2, &c32, x);
    mb_sqrt(&sqx, x);
    mb_mul(qs_out, qs_out, &sqx);

    mb_clear(&s17); mb_clear(&one); mb_clear(&four); mb_clear(&hA); mb_clear(&hB);
    mb_clear(&hf); mb_clear(&c32); mb_clear(&ha2); mb_clear(&hb2); mb_clear(&sqx);
}

static inline void s8_h_bolt(mb_t *out, const mb_t *x) {
    mb_t one, w, aw, c, s, thr, t1, t2;
    mb_init(&one); mb_init(&w); mb_init(&aw); mb_init(&c); mb_init(&s);
    mb_init(&thr); mb_init(&t1); mb_init(&t2);
    mb_set_si(&one, 1);
    mb_sub(&w, &one, x);
    iv_t wiv; iv_init(&wiv); mb_to_iv(&wiv, &w);
    if (mpfr_sgn(wiv.hi) <= 0 && mpfr_sgn(wiv.lo) >= 0) {
        iv_clear(&wiv); mb_set_si(out, 1); goto done_hb;
    }
    iv_clear(&wiv);
    mb_abs(&aw, &w);
    iv_require(mb_gt_strict(&one, &aw), "s8_h_bolt |1 - x| >= 1");

    mb_set_si(&c, 1); mb_set_si(&s, 1); mb_set_str(&thr, "1e-32");
    for (long k = 0; k < 1200; k++) {
        /* (k * (k + 1/2) - 1) / (k + 1)^2 = (2 k^2 + k - 2) / (2 (k + 1)^2) */
        mb_set_frac_si(&t1, 2L * k * k + k - 2L, 2L * (k + 1L) * (k + 1L));
        mb_mul(&c, &c, &t1); mb_mul(&c, &c, &w);
        mb_add(&s, &s, &c);
        mb_abs(&t1, &c);
        if (k > 4 && mb_gt_strict(&thr, &t1)) break;
        iv_require(k < 1199, "s8_h_bolt did not converge");
    }
    mb_abs(&t1, &c); mb_mul(&t1, &t1, &aw);
    mb_sub(&t2, &one, &aw); mb_div(&t1, &t1, &t2);
    mb_up_point(&t1, &t1);
    mb_set(out, &s);
    mpfr_add(out->rad, out->rad, t1.mid, MPFR_RNDU);

done_hb:
    mb_clear(&one); mb_clear(&w); mb_clear(&aw); mb_clear(&c); mb_clear(&s);
    mb_clear(&thr); mb_clear(&t1); mb_clear(&t2);
}

static inline void s8_stage_int_mpfr(mb_t *out, const s8_mom_t *M, const s8_table_t *T,
                                     int k, int i, long a_mic, long b_mic) {
    long t0 = T->t_micro[k], t1 = T->t_micro[k + 1];
    int have = 0;
    mb_t best, acc, dt, u1, u2;
    mb_init(&best); mb_init(&acc); mb_init(&dt); mb_init(&u1); mb_init(&u2);

    if (T->has_growth[k]) {
        int NS = T->NS[k];
        long a_s = a_mic * (long)NS, b_s = b_mic * (long)NS;
        long t0_s = t0 * (long)NS, d_mic = t1 - t0;
        mb_set_si(&acc, 0);
        for (int j = 0; j < NS; j++) {
            long lo_s = t0_s + (long)j * d_mic, hi_s = t0_s + (long)(j + 1) * d_mic;
            long u_s = (a_s > lo_s) ? a_s : lo_s;
            long w_s = (b_s < hi_s) ? b_s : hi_s;
            if (w_s > u_s) {
                mb_set_frac_si(&dt, w_s - u_s, 1000000L * (long)NS);
                mb_fma(&acc, &T->n_sub[k][j][i], &dt);
            }
        }
        mb_up_point(&best, &acc);
        have = 1;
    }
    if (T->has_late[k][i]) {
        mb_set_frac_si(&dt, b_mic - a_mic, 1000000L);
        mb_mul(&acc, &T->n_late[k][i], &dt);
        mb_up_point(&acc, &acc);
        if (!have) { mb_set(&best, &acc); have = 1; }
        else mb_min(&best, &best, &acc);
    }
    if (T->has_IJ[k + 1][i]) {
        mb_set_frac_si(&u1, b_mic, a_mic);
        mb_log(&u1, &u1);
        mb_mul(&acc, &M->c7, &u1);
        mb_mul(&u1, &T->R_ball[i], &T->R_ball[i]);
        mb_mul(&u2, &u1, &u1); mb_mul(&u2, &u2, &u1);
        mb_div(&u1, &M->q2, &u2);
        mb_add(&u1, &u1, &T->I_val[k + 1][i]);
        mb_set_frac_si(&dt, b_mic - a_mic, 1000000L);
        mb_fma(&acc, &u1, &dt);
        mb_up_point(&acc, &acc);
        if (!have) { mb_set(&best, &acc); have = 1; }
        else mb_min(&best, &best, &acc);
    }
    iv_require(have, "s8_stage_int_mpfr: no bound available on stage");
    mb_up_point(out, &best);
    mb_clear(&best); mb_clear(&acc); mb_clear(&dt); mb_clear(&u1); mb_clear(&u2);
}

static inline void s8_nint_mpfr(mb_t *out, const s8_mom_t *M, const s8_table_t *T,
                                int i, long a_mic, long b_mic) {
    if (a_mic > b_mic) { long sw = a_mic; a_mic = b_mic; b_mic = sw; }
    if (a_mic == b_mic) { mb_set_si(out, 0); return; }
    iv_require(a_mic >= T->t_micro[0] && b_mic <= T->t_micro[T->n_stages], "s8_nint_mpfr range");
    mb_t acc, st;
    mb_init(&acc); mb_init(&st);
    mb_set_si(&acc, 0);
    for (int k = 0; k < T->n_stages; k++) {
        long lo = (a_mic > T->t_micro[k]) ? a_mic : T->t_micro[k];
        long hi = (b_mic < T->t_micro[k + 1]) ? b_mic : T->t_micro[k + 1];
        if (hi > lo) {
            s8_stage_int_mpfr(&st, M, T, k, i, lo, hi);
            mb_add(&acc, &acc, &st);
        }
    }
    mb_up_point(out, &acc);
    mb_clear(&acc); mb_clear(&st);
}

static inline int s8_nat_mpfr(mb_t *out, const s8_mom_t *M, const s8_table_t *T, int k, int i) {
    int have = 0;
    if (T->has_D[k][i]) {
        mb_set(out, &T->D_val[k][i]);
        have = 1;
    } else if (T->has_IJ[k][i]) {
        mb_t u1, u2; mb_init(&u1); mb_init(&u2);
        mb_div(&u1, &M->c7, &T->t_ball[k]);
        mb_mul(&u2, &T->R_ball[i], &T->R_ball[i]);
        mb_mul(out, &u2, &u2); mb_mul(out, out, &u2);
        mb_div(&u2, &M->q2, out);
        mb_add(&u1, &u1, &u2);
        mb_add(out, &u1, &T->I_val[k][i]);
        mb_clear(&u1); mb_clear(&u2);
        have = 1;
    }
    if (k > 0) {
        if (T->has_growth[k - 1]) {
            const mb_t *v = &T->n_sub[k - 1][T->NS[k - 1] - 1][i];
            if (!have) { mb_set(out, v); have = 1; }
            else mb_min(out, out, v);
        }
        if (T->has_late[k - 1][i]) {
            const mb_t *v = &T->n_late[k - 1][i];
            if (!have) { mb_set(out, v); have = 1; }
            else mb_min(out, out, v);
        }
    }
    if (have) mb_up_point(out, out);
    return have;
}

static inline int s8_cells_overlap(const s8_table_t *T, const mb_t *ra, const mb_t *rb, int *out_idx) {
    iv_t ia, ib, ic0, ic1;
    iv_init(&ia); iv_init(&ib); iv_init(&ic0); iv_init(&ic1);
    mb_to_iv(&ia, ra); mb_to_iv(&ib, rb);
    int n = 0;
    for (int i = 0; i < T->nR; i++) {
        mb_to_iv(&ic0, &T->R_ball[i]);
        int ge_lo = 1;
        if (i + 1 < T->nR) {
            mb_to_iv(&ic1, &T->R_ball[i + 1]);
            ge_lo = mpfr_greaterequal_p(ic1.hi, ia.lo);
        }
        int le_hi = mpfr_lessequal_p(ic0.lo, ib.hi);
        if (ge_lo && le_hi) out_idx[n++] = i;
    }
    iv_clear(&ia); iv_clear(&ib); iv_clear(&ic0); iv_clear(&ic1);
    iv_require(n > 0, "s8_cells_overlap empty");
    return n;
}

typedef struct {
    mb_t X_max_core;       /* max X on boxes overlapping Core [1, 14.94] */
    mb_t X_max_all;        /* max X across all 7 intervals [1, Rp(29)] */
    mb_t N005_max_all;     /* max N(0.005) across all 7 intervals [1, Rp(29)] */
    mb_t Rout_lo;          /* certified lower bound <= Rp(29) */
    mb_t X_iv[S8_NPOLES];
    mb_t N005_iv[S8_NPOLES];
} s8_cmp_res_t;

static inline void s8_cmp_res_init(s8_cmp_res_t *r) {
    mb_init(&r->X_max_core); mb_init(&r->X_max_all);
    mb_init(&r->N005_max_all); mb_init(&r->Rout_lo);
    for (int m = 0; m < S8_NPOLES; m++) { mb_init(&r->X_iv[m]); mb_init(&r->N005_iv[m]); }
}

static inline void s8_cmp_res_clear(s8_cmp_res_t *r) {
    mb_clear(&r->X_max_core); mb_clear(&r->X_max_all);
    mb_clear(&r->N005_max_all); mb_clear(&r->Rout_lo);
    for (int m = 0; m < S8_NPOLES; m++) { mb_clear(&r->X_iv[m]); mb_clear(&r->N005_iv[m]); }
}

static inline void s8_run_comparison(s8_cmp_res_t *res, const s8_mom_t *M, const s8_table_t *T,
                                     const mb_t Rp_poles[S8_NPOLES],
                                     const mb_t N_poles[S8_NPOLES],
                                     const long tc_poles_mic[S8_NPOLES]) {
    /* Precompute Sflat(tp) and direct_short(tp, i) for all TPR (k <= n_growth_stages, t <= 1.3) */
    int tpr_k[24], n_tpr = 0;
    mb_t sflat_tpr[24];
    for (int k = 0; k <= T->n_growth_stages; k++) {
        if (T->t_micro[k] <= 1300000L) {
            mb_init(&sflat_tpr[n_tpr]);
            s8_Sflat_mpfr(&sflat_tpr[n_tpr], &T->t_ball[k]);
            tpr_k[n_tpr++] = k;
        }
    }

    mb_t one, two, four, eight, c13, c1494, t1, t2, t3;
    mb_init(&one); mb_init(&two); mb_init(&four); mb_init(&eight);
    mb_init(&c13); mb_init(&c1494); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_set_si(&one, 1); mb_set_si(&two, 2); mb_set_si(&four, 4); mb_set_si(&eight, 8);
    mb_set_frac_si(&c13, 1, 3);
    mb_set_frac_si(&c1494, 1494, 100); /* Core point boundary rho = 14.94 */

    mb_set_si(&res->X_max_core, 0);
    mb_set_si(&res->X_max_all, 0);
    mb_set_si(&res->N005_max_all, 0);
    s8_mb_lo_point(&res->Rout_lo, &Rp_poles[S8_NPOLES - 1]);
    mb_set_frac_si(&t1, 28999, 1000);
    iv_require(mb_gt_strict(&res->Rout_lo, &t1), "Rp(29) < 28.999");

    mb_t xs[S8_NB_CMP + 1], w4[S8_NB_CMP], phi_c[S8_NB_CMP], f0_g[S8_NB_CMP], f1_g[S8_NB_CMP];
    mb_t W1_g, gapV;
    mb_init(&W1_g); mb_init(&gapV);
    for (int j = 0; j <= S8_NB_CMP; j++) mb_init(&xs[j]);
    for (int j = 0; j < S8_NB_CMP; j++) {
        mb_init(&w4[j]); mb_init(&phi_c[j]); mb_init(&f0_g[j]); mb_init(&f1_g[j]);
    }

    for (int m = 0; m < S8_NPOLES; m++) {
        const int is_cap = (m == 0);
        const mb_t *A = is_cap ? &one : &Rp_poles[m - 1];
        const mb_t *B = &Rp_poles[m];

        /* Build 240-box mesh and certified hypergeometric Green barrier */
        for (int k = 0; k <= S8_NB_CMP; k++) {
            if (is_cap) {
                mb_sub(&t1, B, &one);
                mb_set_frac_si(&t2, (long)k * k, (long)S8_NB_CMP * S8_NB_CMP);
                mb_mul(&xs[k], &t1, &t2); mb_add(&xs[k], &one, &xs[k]);
            } else {
                mb_sub(&t1, B, A);
                mb_set_frac_si(&t2, k, S8_NB_CMP);
                mb_mul(&xs[k], &t1, &t2); mb_add(&xs[k], A, &xs[k]);
            }
        }
        for (int j = 0; j < S8_NB_CMP; j++) {
            mb_mul(&t1, &xs[j + 1], &xs[j + 1]); mb_mul(&t1, &t1, &t1);
            mb_mul(&t2, &xs[j], &xs[j]); mb_mul(&t2, &t2, &t2);
            mb_sub(&t1, &t1, &t2); mb_div(&w4[j], &t1, &four); mb_up_point(&w4[j], &w4[j]);

            mb_mul(&t1, B, B); mb_mul(&t2, &xs[j], &xs[j]);
            mb_sub(&t1, &t1, &t2); mb_div(&phi_c[j], &t1, &eight); mb_up_point(&phi_c[j], &phi_c[j]);
        }

        if (is_cap) {
            /* Verify B^2 < 3/2 and gapV = 1 - 2*(B^2 - 1) > 0 */
            mb_mul(&t1, B, B);
            mb_set_frac_si(&t2, 3, 2);
            iv_require(mb_gt_strict(&t2, &t1), "cap B^2 >= 3/2");
            mb_sub(&t1, &t1, &one); mb_mul(&t1, &two, &t1);
            mb_sub(&gapV, &one, &t1);
            s8_mb_lo_point(&gapV, &gapV);
            iv_require(mb_gt_zero(&gapV), "cap gapV <= 0");

            mb_t hb, hx;
            mb_init(&hb); mb_init(&hx);
            mb_mul(&t1, B, B); mb_mul(&t1, &t1, &t1); mb_div(&t1, &one, &t1);
            s8_h_bolt(&hb, &t1);
            iv_require(mb_gt_zero(&hb), "cap h(1/B^4) <= 0");
            for (int j = 0; j < S8_NB_CMP; j++) {
                mb_set_si(&f0_g[j], 0);
                mb_mul(&t1, &xs[j], &xs[j]); mb_mul(&t1, &t1, &t1); mb_div(&t1, &one, &t1);
                s8_h_bolt(&hx, &t1);
                mb_div(&f1_g[j], &hx, &hb);
                mb_up_point(&f1_g[j], &f1_g[j]);
            }
            mb_clear(&hb); mb_clear(&hx);
        } else {
            mb_t x1, x2, a1, b1, a2, b2, det, neg_det, Rbx, pp, qq;
            mb_init(&x1); mb_init(&x2); mb_init(&a1); mb_init(&b1); mb_init(&a2); mb_init(&b2);
            mb_init(&det); mb_init(&neg_det); mb_init(&Rbx); mb_init(&pp); mb_init(&qq);

            mb_mul(&t1, A, A); mb_mul(&t1, &t1, &t1); mb_div(&x1, &one, &t1);
            mb_mul(&t1, B, B); mb_mul(&t1, &t1, &t1); mb_div(&x2, &one, &t1);
            s8_pq_hyp(&a1, &b1, &x1);
            s8_pq_hyp(&a2, &b2, &x2);
            mb_mul(&t1, &a1, &b2); mb_mul(&t2, &a2, &b1);
            mb_sub(&det, &t1, &t2);
            mb_neg(&neg_det, &det);
            iv_require(mb_gt_zero(&neg_det), "Green Wronskian det >= 0");
            mb_div(&W1_g, &neg_det, &two); mb_up_point(&W1_g, &W1_g);

            /* Certify strict positivity of both Green factors at all 239 interior division points */
            for (int k = 1; k < S8_NB_CMP; k++) {
                mb_mul(&t1, &xs[k], &xs[k]); mb_mul(&t1, &t1, &t1); mb_div(&t1, &one, &t1);
                s8_pq_hyp(&pp, &qq, &t1);
                mb_mul(&t1, &pp, &b2); mb_mul(&t2, &qq, &a2); mb_sub(&t1, &t1, &t2);
                mb_div(&t1, &t1, &det);
                iv_require(mb_gt_zero(&t1), "Green factor f0 <= 0 inside interval");
                mb_mul(&t1, &qq, &a1); mb_mul(&t2, &pp, &b1); mb_sub(&t1, &t1, &t2);
                mb_div(&t1, &t1, &det);
                iv_require(mb_gt_zero(&t1), "Green factor f1 <= 0 inside interval");
            }
            for (int j = 0; j < S8_NB_CMP; j++) {
                iv_t i0, i1, ir;
                iv_init(&i0); iv_init(&i1); iv_init(&ir);
                mb_to_iv(&i0, &xs[j]); mb_to_iv(&i1, &xs[j + 1]);
                mpfr_set(ir.lo, i0.lo, MPFR_RNDD);
                mpfr_set(ir.hi, i1.hi, MPFR_RNDU);
                mb_from_iv(&Rbx, &ir);
                iv_clear(&i0); iv_clear(&i1); iv_clear(&ir);

                mb_mul(&t1, &Rbx, &Rbx); mb_mul(&t1, &t1, &t1); mb_div(&t1, &one, &t1);
                s8_pq_hyp(&pp, &qq, &t1);
                mb_mul(&t1, &pp, &b2); mb_mul(&t2, &qq, &a2); mb_sub(&t1, &t1, &t2);
                mb_div(&f0_g[j], &t1, &det); mb_up_point(&f0_g[j], &f0_g[j]);
                mb_mul(&t1, &qq, &a1); mb_mul(&t2, &pp, &b1); mb_sub(&t1, &t1, &t2);
                mb_div(&f1_g[j], &t1, &det); mb_up_point(&f1_g[j], &f1_g[j]);
            }

            mb_clear(&x1); mb_clear(&x2); mb_clear(&a1); mb_clear(&b1); mb_clear(&a2); mb_clear(&b2);
            mb_clear(&det); mb_clear(&neg_det); mb_clear(&Rbx); mb_clear(&pp); mb_clear(&qq);
        }

        int cl[S8_NB_CMP][16], n_cl[S8_NB_CMP], used_cell[S8_MAX_NR] = {0};
        for (int j = 0; j < S8_NB_CMP; j++) {
            n_cl[j] = s8_cells_overlap(T, &xs[j], &xs[j + 1], cl[j]);
            for (int c = 0; c < n_cl[j]; c++) used_cell[cl[j][c]] = 1;
        }
        int cA[8], ncA = is_cap ? 0 : s8_cells_overlap(T, A, A, cA);
        int cB[8], ncB = s8_cells_overlap(T, B, B, cB);

        mb_t best_NN[24][S8_NB_CMP];
        int has_NN[24][S8_NB_CMP] = {{0}};
        for (int ip = 0; ip < n_tpr; ip++)
            for (int j = 0; j < S8_NB_CMP; j++) mb_init(&best_NN[ip][j]);

        mb_t sg[S8_MAX_NR], sb[S8_NB_CMP], src[S8_NB_CMP], w_bx[S8_NB_CMP], pre[S8_NB_CMP + 1], suf[S8_NB_CMP + 1];
        mb_t d1, d2, ni[S8_MAX_NR];
        mb_init(&d1); mb_init(&d2);
        for (int i = 0; i < T->nR; i++) { mb_init(&sg[i]); mb_init(&ni[i]); }
        for (int j = 0; j < S8_NB_CMP; j++) { mb_init(&sb[j]); mb_init(&src[j]); mb_init(&w_bx[j]); }
        for (int j = 0; j <= S8_NB_CMP; j++) { mb_init(&pre[j]); mb_init(&suf[j]); }

        for (int k = 0; k <= T->n_stages; k++) {
            int ok_sg = 1;
            for (int i = 0; i < T->nR; i++) {
                if (!used_cell[i]) continue;
                if (!s8_nat_mpfr(&sg[i], M, T, k, i)) { ok_sg = 0; break; }
            }
            if (!ok_sg) continue;
            mb_set_si(&t1, 0);
            for (int i = T->nR - 1; i >= 0; i--) {
                if (!used_cell[i]) continue;
                mb_max(&t1, &t1, &sg[i]);
                mb_set(&sg[i], &t1);
            }
            for (int j = 0; j < S8_NB_CMP; j++) {
                mb_set(&sb[j], &sg[cl[j][0]]);
                for (int c = 1; c < n_cl[j]; c++) mb_max(&sb[j], &sb[j], &sg[cl[j][c]]);
            }
            if (is_cap) {
                for (int j = 0; j < S8_NB_CMP; j++) {
                    mb_mul(&t1, &phi_c[j], &sb[0]);
                    mb_div(&src[j], &t1, &gapV);
                    mb_up_point(&src[j], &src[j]);
                }
            } else {
                mb_set_si(&pre[0], 0);
                for (int j = 0; j < S8_NB_CMP; j++) {
                    mb_mul(&t1, &f1_g[j], &sb[j]); mb_mul(&t1, &t1, &w4[j]);
                    mb_add(&pre[j + 1], &pre[j], &t1);
                }
                mb_set_si(&suf[0], 0);
                for (int j = 0; j < S8_NB_CMP; j++) {
                    int jj = S8_NB_CMP - 1 - j;
                    mb_mul(&t1, &f0_g[jj], &sb[jj]); mb_mul(&t1, &t1, &w4[jj]);
                    mb_add(&suf[j + 1], &suf[j], &t1);
                }
                for (int j = 0; j < S8_NB_CMP; j++) {
                    mb_mul(&t1, &f0_g[j], &pre[j + 1]);
                    mb_fma(&t1, &f1_g[j], &suf[S8_NB_CMP - j]);
                    mb_mul(&src[j], &t1, &W1_g);
                    mb_up_point(&src[j], &src[j]);
                }
            }

            mb_set_si(&d1, 0);
            if (!is_cap) {
                for (int c = 0; c < ncA; c++) {
                    s8_nint_mpfr(&t1, M, T, cA[c], T->t_micro[k], tc_poles_mic[m - 1]);
                    if (c == 0) mb_set(&d1, &t1); else mb_max(&d1, &d1, &t1);
                }
            }
            mb_set_si(&d2, 0);
            for (int c = 0; c < ncB; c++) {
                s8_nint_mpfr(&t1, M, T, cB[c], T->t_micro[k], tc_poles_mic[m]);
                if (c == 0) mb_set(&d2, &t1); else mb_max(&d2, &d2, &t1);
            }

            for (int j = 0; j < S8_NB_CMP; j++) {
                mb_set(&w_bx[j], &src[j]);
                if (!is_cap) {
                    mb_add(&t1, &N_poles[m - 1], &d1);
                    mb_fma(&w_bx[j], &f0_g[j], &t1);
                }
                mb_add(&t2, &N_poles[m], &d2);
                mb_fma(&w_bx[j], &f1_g[j], &t2);
                mb_up_point(&w_bx[j], &w_bx[j]);
            }

            for (int ip = 0; ip < n_tpr; ip++) {
                int kp = tpr_k[ip];
                for (int i = 0; i < T->nR; i++) {
                    if (!used_cell[i]) continue;
                    s8_nint_mpfr(&ni[i], M, T, i, T->t_micro[kp], T->t_micro[k]);
                }
                for (int j = 0; j < S8_NB_CMP; j++) {
                    mb_set(&t1, &ni[cl[j][0]]);
                    for (int c = 1; c < n_cl[j]; c++) mb_max(&t1, &t1, &ni[cl[j][c]]);
                    mb_add(&t1, &w_bx[j], &t1);
                    mb_up_point(&t1, &t1);
                    if (!has_NN[ip][j]) { mb_set(&best_NN[ip][j], &t1); has_NN[ip][j] = 1; }
                    else mb_min(&best_NN[ip][j], &best_NN[ip][j], &t1);
                }
            }
        }

        mb_set_si(&res->X_iv[m], 0);
        mb_set_si(&res->N005_iv[m], 0);
        for (int j = 0; j < S8_NB_CMP; j++) {
            iv_require(has_NN[0][j], "s8_run_comparison missing N(0.005) on box");
            mb_max(&res->N005_iv[m], &res->N005_iv[m], &best_NN[0][j]);

            int have_x = 0;
            mb_t best_x; mb_init(&best_x);
            for (int ip = 0; ip < n_tpr; ip++) {
                if (!has_NN[ip][j]) continue;
                int kp = tpr_k[ip], ok_ds = 1;
                mb_t mx_ds; mb_init(&mx_ds); mb_set_si(&mx_ds, 0);
                for (int c = 0; c < n_cl[j]; c++) {
                    int ci = cl[j][c];
                    if (!T->has_IJ[kp][ci]) { ok_ds = 0; break; }
                    mb_add(&t1, &c13, &sflat_tpr[ip]);
                    mb_mul(&t2, &T->R_ball[ci], &T->R_ball[ci]);
                    mb_mul(&t3, &t2, &t2); mb_mul(&t3, &t3, &t2);
                    mb_div(&t2, &M->q2, &t3);
                    mb_fma(&t1, &T->t_ball[kp], &t2);
                    mb_add(&t1, &t1, &T->J_val[kp][ci]);
                    mb_up_point(&t1, &t1);
                    if (c == 0) mb_set(&mx_ds, &t1); else mb_max(&mx_ds, &mx_ds, &t1);
                }
                if (ok_ds) {
                    mb_add(&t1, &best_NN[ip][j], &mx_ds);
                    mb_up_point(&t1, &t1);
                    if (!have_x) { mb_set(&best_x, &t1); have_x = 1; }
                    else mb_min(&best_x, &best_x, &t1);
                }
                mb_clear(&mx_ds);
            }
            iv_require(have_x, "s8_run_comparison missing X on box");
            mb_max(&res->X_iv[m], &res->X_iv[m], &best_x);

            /* Check if box [xs[j], xs[j+1]] overlaps Core [1, 14.94] */
            iv_t xlo_iv, c_iv; iv_init(&xlo_iv); iv_init(&c_iv);
            mb_to_iv(&xlo_iv, &xs[j]); mb_to_iv(&c_iv, &c1494);
            if (mpfr_lessequal_p(xlo_iv.lo, c_iv.hi)) {
                mb_max(&res->X_max_core, &res->X_max_core, &best_x);
            }
            iv_clear(&xlo_iv); iv_clear(&c_iv);
            mb_clear(&best_x);
        }
        mb_up_point(&res->X_iv[m], &res->X_iv[m]);
        mb_up_point(&res->N005_iv[m], &res->N005_iv[m]);
        mb_max(&res->X_max_all, &res->X_max_all, &res->X_iv[m]);
        mb_max(&res->N005_max_all, &res->N005_max_all, &res->N005_iv[m]);

        for (int ip = 0; ip < n_tpr; ip++)
            for (int j = 0; j < S8_NB_CMP; j++) mb_clear(&best_NN[ip][j]);
        mb_clear(&d1); mb_clear(&d2);
        for (int i = 0; i < T->nR; i++) { mb_clear(&sg[i]); mb_clear(&ni[i]); }
        for (int j = 0; j < S8_NB_CMP; j++) { mb_clear(&sb[j]); mb_clear(&src[j]); mb_clear(&w_bx[j]); }
        for (int j = 0; j <= S8_NB_CMP; j++) { mb_clear(&pre[j]); mb_clear(&suf[j]); }
    }
    mb_up_point(&res->X_max_core, &res->X_max_core);
    mb_up_point(&res->X_max_all, &res->X_max_all);
    mb_up_point(&res->N005_max_all, &res->N005_max_all);

    for (int ip = 0; ip < n_tpr; ip++) mb_clear(&sflat_tpr[ip]);
    mb_clear(&W1_g); mb_clear(&gapV);
    for (int j = 0; j <= S8_NB_CMP; j++) mb_clear(&xs[j]);
    for (int j = 0; j < S8_NB_CMP; j++) {
        mb_clear(&w4[j]); mb_clear(&phi_c[j]); mb_clear(&f0_g[j]); mb_clear(&f1_g[j]);
    }
    mb_clear(&one); mb_clear(&two); mb_clear(&four); mb_clear(&eight);
    mb_clear(&c13); mb_clear(&c1494); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

#endif /* G2_STEP08_ASSEMBLE_MPFR_H */
