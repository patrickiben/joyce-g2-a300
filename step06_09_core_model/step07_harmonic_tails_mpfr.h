#ifndef G2_STEP07_HARMONIC_TAILS_MPFR_H
#define G2_STEP07_HARMONIC_TAILS_MPFR_H

/*
 * Step 7 Harmonic Split (kind = 2, l = M = 0), Feynman-Kac Spin Tail,
 * and Geodesic Distance-Cut Certifiers in 192-bit Outward-Rounded MPFR Ball Arithmetic.
 * Bolt units a = 1 at a = 1/300: PER = 150, R_MAX_BOLT = 180, SMAX2 = 32399.
 */

#include "step07_col_mpfr.h"

#define S7_PER_BOLT 150L
#define S7_RMAX_BOLT 180L
#define S7_SMAX2_BOLT 32399L /* 180^2 - 1 */

static inline void s7_hnorm_rad(const s7_mesh_t *P, const mb_t *dl_max,
                                mb_t *out_l2, mb_t *out_lam) {
    mb_t T[3][S7_MAX_NE], j0[S7_MAX_NE], j1[S7_MAX_NE], kk[S7_MAX_NE];
    mb_t lam, l2, one_b, two_b, three_b, four_b, eight_b, sxtn_b, th2_b, b2, t1, t2;
    mb_init(&lam); mb_init(&l2);
    mb_init(&one_b); mb_init(&two_b); mb_init(&three_b); mb_init(&four_b);
    mb_init(&eight_b); mb_init(&sxtn_b); mb_init(&th2_b); mb_init(&b2); mb_init(&t1); mb_init(&t2);
    mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&three_b, 3); mb_set_si(&four_b, 4);
    mb_set_si(&eight_b, 8); mb_set_si(&sxtn_b, 16); mb_set_si(&th2_b, 32);
    mb_mul(&b2, &P->b, &P->b);

    for (int e = 0; e < P->ne; e++) {
        mb_init(&j0[e]); mb_init(&j1[e]); mb_init(&kk[e]);
        for (int o = 0; o < 3; o++) {
            mb_init(&T[o][e]);
            if (e == 0) mb_mul(&T[o][0], &P->RW0[o], &dl_max[0]);
            else mb_mul(&T[o][e], &P->RW[o][e - 1], &dl_max[e]);
        }
        if (e == 0) mb_div(&kk[0], &four_b, &P->b);
        else mb_set(&kk[e], &P->k[e - 1]);
    }
    mb_set_si(&l2, 0);
    for (int e = 0; e < P->ne; e++) mb_add(&l2, &l2, &T[0][e]);

    mb_mul(&lam, &th2_b, &T[0][0]);
    mb_div(&t1, &sxtn_b, &b2); mb_add(&t1, &t1, &eight_b); mb_fma(&lam, &t1, &T[1][0]);
    mb_div(&t1, &th2_b, &b2); mb_fma(&lam, &t1, &T[2][0]);

    for (int e = 1; e < P->ne; e++) {
        int m = e - 1;
        mb_mul(&t1, &P->k[m], &P->k[m]); mb_mul(&t1, &t1, &two_b); mb_fma(&lam, &t1, &T[2][e]);
        mb_div(&t1, &three_b, &P->ed[e]); mb_mul(&t1, &t1, &P->k[m]); mb_fma(&lam, &t1, &T[1][e]);
        mb_mul(&t1, &P->ed[e], &P->ed[e]); mb_add(&t1, &t1, &one_b);
        mb_div(&t1, &th2_b, &t1); mb_fma(&lam, &t1, &T[0][e]);
    }

    for (int e = 0; e < P->ne; e++) {
        mb_set(&j0[e], &dl_max[e]);
        if (e + 1 < P->ne) mb_add(&j0[e], &j0[e], &dl_max[e + 1]);
        mb_mul(&t1, &kk[e], &P->d1_max); mb_mul(&j1[e], &t1, &dl_max[e]);
        if (e + 1 < P->ne) {
            mb_mul(&t2, &kk[e + 1], &P->d1_max); mb_fma(&j1[e], &t2, &dl_max[e + 1]);
        }
    }
    mb_t z0, xL0, x00, xL1, x01;
    mb_init(&z0); mb_init(&xL0); mb_init(&x00); mb_init(&xL1); mb_init(&x01);
    mb_set_si(&z0, 0);
    s7_ext_bound(P, j0, j1, &z0, &th2_b, 0, &xL0, &x00);
    s7_ext_bound(P, j0, j1, &z0, &th2_b, 1, &xL1, &x01);
    mb_add(&l2, &l2, &x00); mb_add(&l2, &l2, &x01); mb_up_point(out_l2, &l2);
    mb_add(&lam, &lam, &xL0); mb_add(&lam, &lam, &xL1); mb_up_point(out_lam, &lam);

    mb_clear(&z0); mb_clear(&xL0); mb_clear(&x00); mb_clear(&xL1); mb_clear(&x01);
    for (int e = 0; e < P->ne; e++) {
        mb_clear(&j0[e]); mb_clear(&j1[e]); mb_clear(&kk[e]);
        for (int o = 0; o < 3; o++) mb_clear(&T[o][e]);
    }
    mb_clear(&lam); mb_clear(&l2);
    mb_clear(&one_b); mb_clear(&two_b); mb_clear(&three_b); mb_clear(&four_b);
    mb_clear(&eight_b); mb_clear(&sxtn_b); mb_clear(&th2_b); mb_clear(&b2); mb_clear(&t1); mb_clear(&t2);
}

static inline void s7_certify_harmonic(const s7_mesh_t *P, mb_t *P_coeff,
                                       mb_t h_val[S7_MAX_NE][S7_N],
                                       mb_t *h_l2, mb_t *h_lam) {
    static const long RHO_CAND_NUM[10] = {12, 14, 17, 21, 27, 35, 46, 62, 85, 115};
    mb_t pi_b, pi2, one_b, two_b, three_b, four_b, eight_b, sxtn_b, th2_b, half_b, co, b2, t1, t2, t3;
    mb_init(&pi_b); mb_init(&pi2); mb_init(&one_b); mb_init(&two_b); mb_init(&three_b);
    mb_init(&four_b); mb_init(&eight_b); mb_init(&sxtn_b); mb_init(&th2_b);
    mb_init(&half_b); mb_init(&co); mb_init(&b2); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_pi(&pi_b); mb_mul(&pi2, &pi_b, &pi_b);
    mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&three_b, 3); mb_set_si(&four_b, 4);
    mb_set_si(&eight_b, 8); mb_set_si(&sxtn_b, 16); mb_set_si(&th2_b, 32);
    mb_set_frac_si(&half_b, 1, 2);
    mb_mul(&b2, &P->b, &P->b);

    mb_mul(&t1, &P->sp, &P->sp); mb_add(&t1, &t1, &one_b); mb_mul(&t1, &t1, &t1);
    mb_div(P_coeff, &four_b, &t1);
    mb_div(&co, P_coeff, &pi2);

    for (int n = 0; n < S7_N; n++) {
        mb_add(&t1, &P->tb->xn[n], &one_b); mb_mul(&t1, &t1, &half_b);
        mb_mul(&t1, &t1, &b2); mb_add(&t1, &t1, &one_b); mb_mul(&t1, &t1, &t1);
        mb_div(&h_val[0][n], &co, &t1);
    }
    for (int e = 1; e < P->ne; e++) {
        for (int n = 0; n < S7_N; n++) {
            mb_add(&t1, &P->tb->xn[n], &one_b); mb_mul(&t1, &t1, &P->hw[e - 1]);
            mb_add(&t1, &t1, &P->ed[e]);
            mb_mul(&t1, &t1, &t1); mb_add(&t1, &t1, &one_b); mb_mul(&t1, &t1, &t1);
            mb_div(&h_val[e][n], &co, &t1);
        }
    }

    mb_t d[3][S7_MAX_NE], T[3][S7_MAX_NE], j0[S7_MAX_NE], j1[S7_MAX_NE], kk[S7_MAX_NE];
    mb_t unit_cos[720], unit_sin[720];
    for (int j = 0; j < 720; j++) {
        mb_init(&unit_cos[j]); mb_init(&unit_sin[j]);
        mb_set_frac_si(&t1, 2L * j + 1L, 720L); mb_mul(&t1, &t1, &pi_b);
        mb_cos(&unit_cos[j], &t1); mb_sin(&unit_sin[j], &t1);
    }

    mcb_t el_c, sc, sc2, fc;
    mb_t df_b, flo;
    mcb_init(&el_c); mcb_init(&sc); mcb_init(&sc2); mcb_init(&fc);
    mb_init(&df_b); mb_init(&flo);

    for (int e = 0; e < P->ne; e++) {
        for (int o = 0; o < 3; o++) { mb_init(&d[o][e]); mb_init(&T[o][e]); }
        mb_init(&j0[e]); mb_init(&j1[e]); mb_init(&kk[e]);
        if (e == 0) mb_div(&kk[0], &four_b, &P->b);
        else mb_set(&kk[e], &P->k[e - 1]);

        int have_best = 0;
        for (int ir = 0; ir < 10; ir++) {
            mb_t rho, inv_rho, ax, bx, dl, lo_f, M_sup, r_rat, one_m_r, vcand[3];
            mb_init(&rho); mb_init(&inv_rho); mb_init(&ax); mb_init(&bx);
            mb_init(&dl); mb_init(&lo_f); mb_init(&M_sup); mb_init(&r_rat); mb_init(&one_m_r);
            for (int o = 0; o < 3; o++) mb_init(&vcand[o]);

            mb_set_frac_si(&rho, RHO_CAND_NUM[ir], 10);
            mb_div(&inv_rho, &one_b, &rho);
            mb_add(&t1, &rho, &inv_rho); mb_mul(&ax, &t1, &half_b);
            mb_sub(&t1, &rho, &inv_rho); mb_mul(&bx, &t1, &half_b);

            int ok_inside = 0;
            if (e == 0) {
                mb_sub(&t1, &ax, &one_b); mb_mul(&t1, &t1, &b2); mb_mul(&t1, &t1, &half_b);
                ok_inside = mb_gt_strict(&one_b, &t1);
            } else {
                mb_add(&t1, &P->ed[e], &P->hw[e - 1]);
                mb_mul(&t2, &P->hw[e - 1], &ax); mb_div(&t1, &t1, &t2); mb_mul(&t1, &t1, &t1);
                mb_mul(&t2, &P->hw[e - 1], &bx); mb_div(&t2, &one_b, &t2); mb_mul(&t2, &t2, &t2);
                mb_add(&t1, &t1, &t2);
                ok_inside = mb_gt_strict(&t1, &one_b);
            }
            if (ok_inside) {
                mb_set_frac_si(&t1, 1, 720); mb_mul(&dl, &ax, &pi_b); mb_mul(&dl, &dl, &t1);
                for (int j = 0; j < 720; j++) {
                    mb_mul(&el_c.re, &ax, &unit_cos[j]);
                    mb_mul(&el_c.im, &bx, &unit_sin[j]);
                    if (e == 0) {
                        mb_add(&t1, &el_c.re, &one_b); mb_mul(&t1, &t1, &half_b);
                        mb_mul(&t1, &t1, &b2); mb_add(&fc.re, &one_b, &t1);
                        mb_mul(&t1, &el_c.im, &half_b); mb_mul(&fc.im, &t1, &b2);
                        mb_mul(&df_b, &b2, &dl); mb_mul(&df_b, &df_b, &half_b);
                    } else {
                        mb_add(&t1, &P->ed[e], &P->hw[e - 1]);
                        mb_mul(&t2, &P->hw[e - 1], &el_c.re); mb_add(&sc.re, &t1, &t2);
                        mb_mul(&sc.im, &P->hw[e - 1], &el_c.im);
                        mcb_mul(&sc2, &sc, &sc);
                        mb_add(&fc.re, &sc2.re, &one_b); mb_set(&fc.im, &sc2.im);
                        mcb_abs_up(&t1, &sc); mb_mul(&t2, &P->hw[e - 1], &dl);
                        mb_mul(&t1, &t1, &two_b); mb_add(&t1, &t1, &t2);
                        mb_mul(&df_b, &t2, &t1);
                    }
                    mcb_abs_lo(&flo, &fc); mb_sub(&flo, &flo, &df_b);
                    if (j == 0) mb_set(&lo_f, &flo); else mb_min(&lo_f, &lo_f, &flo);
                }
                if (mb_gt_zero(&lo_f)) {
                    mb_mul(&t1, &lo_f, &lo_f); mb_div(&M_sup, &co, &t1);
                    mb_set_frac_si(&t1, 65, 64);
                    mb_mul(&t1, &t1, &t1); mb_mul(&t1, &t1, &t1);
                    mb_mul(&r_rat, &t1, &inv_rho);
                    iv_require(mb_gt_strict(&one_b, &r_rat), "Chebyshev tail ratio >= 1");
                    mb_sub(&one_m_r, &one_b, &r_rat);

                    mb_t rpow, fourM, term, k2b, k43b;
                    mb_init(&rpow); mb_init(&fourM); mb_init(&term); mb_init(&k2b); mb_init(&k43b);
                    mb_mul(&fourM, &four_b, &M_sup);
                    mb_set_si(&rpow, 1);
                    for (int k = 0; k < S7_N; k++) mb_mul(&rpow, &rpow, &inv_rho);
                    for (int o = 0; o < 3; o++) mb_set_si(&vcand[o], 0);
                    for (int k = S7_N; k <= 64; k++) {
                        mb_mul(&term, &fourM, &rpow);
                        if (k == 64) mb_div(&term, &term, &one_m_r);
                        mb_add(&vcand[0], &vcand[0], &term);
                        mb_set_si(&k2b, (long)k * k);
                        mb_fma(&vcand[1], &term, &k2b);
                        mb_set_frac_si(&k43b, (long)k * k * k * k, 3L);
                        mb_fma(&vcand[2], &term, &k43b);
                        mb_mul(&rpow, &rpow, &inv_rho);
                    }
                    for (int o = 0; o < 3; o++) mb_up_point(&vcand[o], &vcand[o]);
                    if (!have_best || mb_gt_strict(&d[2][e], &vcand[2])) {
                        for (int o = 0; o < 3; o++) mb_set(&d[o][e], &vcand[o]);
                        have_best = 1;
                    }
                    mb_clear(&rpow); mb_clear(&fourM); mb_clear(&term); mb_clear(&k2b); mb_clear(&k43b);
                }
            }
            for (int o = 0; o < 3; o++) mb_clear(&vcand[o]);
            mb_clear(&rho); mb_clear(&inv_rho); mb_clear(&ax); mb_clear(&bx);
            mb_clear(&dl); mb_clear(&lo_f); mb_clear(&M_sup); mb_clear(&r_rat); mb_clear(&one_m_r);
        }
        iv_require(have_best, "harmonic Bernstein ellipse search failed");
        mb_sqrt(&t1, &P->vol[e]);
        for (int o = 0; o < 3; o++) mb_mul(&T[o][e], &t1, &d[o][e]);
    }
    mcb_clear(&el_c); mcb_clear(&sc); mcb_clear(&sc2); mcb_clear(&fc);
    mb_clear(&df_b); mb_clear(&flo);
    for (int j = 0; j < 720; j++) { mb_clear(&unit_cos[j]); mb_clear(&unit_sin[j]); }

    mb_t l2, lam;
    mb_init(&l2); mb_init(&lam);
    mb_set_si(&l2, 0);
    for (int e = 0; e < P->ne; e++) mb_add(&l2, &l2, &T[0][e]);
    mb_mul(&lam, &th2_b, &T[0][0]);
    mb_div(&t1, &sxtn_b, &b2); mb_add(&t1, &t1, &eight_b); mb_fma(&lam, &t1, &T[1][0]);
    mb_div(&t1, &th2_b, &b2); mb_fma(&lam, &t1, &T[2][0]);
    for (int e = 1; e < P->ne; e++) {
        int m = e - 1;
        mb_mul(&t1, &P->k[m], &P->k[m]); mb_mul(&t1, &t1, &two_b); mb_fma(&lam, &t1, &T[2][e]);
        mb_div(&t1, &three_b, &P->ed[e]); mb_mul(&t1, &t1, &P->k[m]); mb_fma(&lam, &t1, &T[1][e]);
        mb_mul(&t1, &P->ed[e], &P->ed[e]); mb_add(&t1, &t1, &one_b);
        mb_div(&t1, &th2_b, &t1); mb_fma(&lam, &t1, &T[0][e]);
    }
    for (int e = 0; e < P->ne; e++) {
        mb_set(&j0[e], &d[0][e]);
        if (e + 1 < P->ne) mb_add(&j0[e], &j0[e], &d[0][e + 1]);
        mb_mul(&j1[e], &kk[e], &d[1][e]);
        if (e + 1 < P->ne) mb_fma(&j1[e], &kk[e + 1], &d[1][e + 1]);
    }
    mb_t z0, xL0, x00, xL1, x01;
    mb_init(&z0); mb_init(&xL0); mb_init(&x00); mb_init(&xL1); mb_init(&x01);
    mb_set_si(&z0, 0);
    s7_ext_bound(P, j0, j1, &z0, &th2_b, 0, &xL0, &x00);
    s7_ext_bound(P, j0, j1, &z0, &th2_b, 1, &xL1, &x01);
    mb_add(&l2, &l2, &x00); mb_add(&l2, &l2, &x01); mb_up_point(h_l2, &l2);
    mb_add(&lam, &lam, &xL0); mb_add(&lam, &lam, &xL1); mb_up_point(h_lam, &lam);

    mb_clear(&z0); mb_clear(&xL0); mb_clear(&x00); mb_clear(&xL1); mb_clear(&x01);
    mb_clear(&l2); mb_clear(&lam);
    for (int e = 0; e < P->ne; e++) {
        for (int o = 0; o < 3; o++) { mb_clear(&d[o][e]); mb_clear(&T[o][e]); }
        mb_clear(&j0[e]); mb_clear(&j1[e]); mb_clear(&kk[e]);
    }
    mb_clear(&pi_b); mb_clear(&pi2); mb_clear(&one_b); mb_clear(&two_b); mb_clear(&three_b);
    mb_clear(&four_b); mb_clear(&eight_b); mb_clear(&sxtn_b); mb_clear(&th2_b);
    mb_clear(&half_b); mb_clear(&co); mb_clear(&b2); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

static inline void s7_theta_spin(mb_t *out, int kind, int lc, const mb_t *Rm, const mb_t *T) {
    mb_t s, Rm2, Rm6, qmax, eps_rel, one_b, t1, t2, t3, w, w2, x, q;
    mb_init(&s); mb_init(&Rm2); mb_init(&Rm6); mb_init(&qmax); mb_init(&eps_rel);
    mb_init(&one_b); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_init(&w); mb_init(&w2); mb_init(&x); mb_init(&q);
    mb_set_si(&s, 0); mb_set_si(&one_b, 1); mb_set_frac_si(&qmax, 9, 10);
    mb_set_str(&eps_rel, "1e-32");
    mb_mul(&Rm2, Rm, Rm); mb_mul(&t1, &Rm2, &Rm2); mb_mul(&Rm6, &t1, &Rm2);

    int l_min_close = (lc + 6 > 10) ? (lc + 6) : 10;
    for (long l = (long)lc + 1; ; l++) {
        iv_require(l <= 200000L, "s7_theta_spin did not converge");
        long c1 = (kind == 2) ? (4L * l * (l - 1L)) : ((kind == 1) ? (4L * l * l - 1L) : (4L * l * (l + 1L)));
        long d1 = (kind == 2) ? (8L * l + 28L) : ((kind == 1) ? (4L * l + 5L) : 0L);
        mb_set_si(&t1, c1 - d1);
        mb_set_si(&t2, c1); mb_div(&t2, &t2, &Rm2);
        mb_set_si(&t3, d1); mb_div(&t3, &t3, &Rm6); mb_sub(&t2, &t2, &t3);
        mb_min(&w, &t1, &t2);

        mb_mul(&t1, T, &w); mb_neg(&t1, &t1); mb_exp(&t1, &t1);
        mb_set_si(&t2, (2L * l + 1L) * (2L * l + 1L));
        mb_mul(&x, &t2, &t1);
        mb_add(&s, &s, &x);

        if (l >= l_min_close && mb_gt_zero(&w)) {
            long lp = l + 1L;
            long c2 = (kind == 2) ? (4L * lp * (lp - 1L)) : ((kind == 1) ? (4L * lp * lp - 1L) : (4L * lp * (lp + 1L)));
            long d2 = (kind == 2) ? (8L * lp + 28L) : ((kind == 1) ? (4L * lp + 5L) : 0L);
            mb_set_si(&t1, c2 - d2);
            mb_set_si(&t2, c2); mb_div(&t2, &t2, &Rm2);
            mb_set_si(&t3, d2); mb_div(&t3, &t3, &Rm6); mb_sub(&t2, &t2, &t3);
            mb_min(&w2, &t1, &t2);

            mb_sub(&t1, &w2, &w); mb_mul(&t1, &t1, T); mb_neg(&t1, &t1); mb_exp(&t1, &t1);
            mb_set_frac_si(&t2, (2L * l + 3L) * (2L * l + 3L), (2L * l + 1L) * (2L * l + 1L));
            mb_mul(&q, &t1, &t2);
            if (mb_gt_strict(&qmax, &q)) {
                mb_sub(&t1, &one_b, &q); mb_mul(&t2, &x, &q); mb_div(&t2, &t2, &t1);
                mb_mul(&t3, &eps_rel, &s);
                if (mb_gt_strict(&t3, &t2) || l >= (long)lc + 80L) {
                    mb_add(&s, &s, &t2);
                    mb_up_point(out, &s);
                    break;
                }
            }
        }
    }
    mb_clear(&s); mb_clear(&Rm2); mb_clear(&Rm6); mb_clear(&qmax); mb_clear(&eps_rel);
    mb_clear(&one_b); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
    mb_clear(&w); mb_clear(&w2); mb_clear(&x); mb_clear(&q);
}

static inline void s7_spin_tail_mpfr(mb_t *out, int kind, int lc,
                                     const mb_t *Rp, const mb_t *T,
                                     const mb_t *kT, const mb_t *kT2) {
    iv_require((kind == 2 && lc >= 5) || (kind == 1 && lc >= 3) || (kind == 0 && lc >= 1), "lc floor");
    mb_t K, h, r, S, pi_b, one_b, two_b, nine_b, e_b, sq_pi, c500, t1, t2, t3, x, th;
    mb_init(&K); mb_init(&h); mb_init(&r); mb_init(&S); mb_init(&pi_b);
    mb_init(&one_b); mb_init(&two_b); mb_init(&nine_b); mb_init(&e_b); mb_init(&sq_pi); mb_init(&c500);
    mb_init(&t1); mb_init(&t2); mb_init(&t3); mb_init(&x); mb_init(&th);
    mb_pi(&pi_b); mb_sqrt(&sq_pi, &pi_b);
    mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&nine_b, 9); mb_set_si(&c500, 500);
    mb_exp(&e_b, &one_b);

    mb_exp(&t1, &two_b); mb_mul(&t1, &t1, kT2);
    mb_mul(&t2, &pi_b, T); mb_mul(&t2, &t2, &two_b); mb_mul(&t2, &t2, &t2);
    mb_div(&t1, &t1, &t2); mb_sqrt(&K, &t1);

    mb_sqrt(&t1, T); mb_set_frac_si(&t2, 1, 4); mb_mul(&h, &t1, &t2);
    mb_set(&r, &h);
    mb_add(&t1, Rp, &r);
    s7_theta_spin(&th, kind, lc, &t1, T);
    mb_mul(&S, &th, kT);

    for (long k = 1; ; k++) {
        mb_mul(&t1, &r, &r); mb_mul(&t2, &two_b, T); mb_div(&x, &t1, &t2);
        mb_add(&t1, &one_b, &x); mb_neg(&t2, &x); mb_exp(&t2, &t2);
        mb_mul(&t1, &t1, &t2); mb_mul(&t1, &t1, &K);

        mb_add(&t2, Rp, &r); mb_add(&t2, &t2, &h);
        if (k >= 140) {
            mb_mul(&t3, Rp, Rp); mb_div(&t3, &t3, T);
            iv_require(mb_gt_strict(&c500, &t3), "Rp^2/T >= 500 in spin_tail");
            mb_mul(&t3, &t2, &t2); mb_div(&t3, &t3, T);
            mb_div(&t2, &t3, &e_b);
            mb_sqrt(&th, &t3); mb_mul(&th, &th, &t3);
            mb_mul(&th, &th, &sq_pi); mb_set_frac_si(&t3, 1, 4); mb_mul(&th, &th, &t3);
            mb_add(&th, &th, &t2); mb_mul(&th, &th, &nine_b);
            mb_mul(&t1, &t1, &th); mb_mul(&t1, &t1, &two_b);
            mb_add(&S, &S, &t1);
            mb_up_point(out, &S);
            break;
        }
        s7_theta_spin(&th, kind, lc, &t2, T);
        mb_fma(&S, &t1, &th);
        mb_add(&r, &r, &h);
    }

    mb_clear(&K); mb_clear(&h); mb_clear(&r); mb_clear(&S); mb_clear(&pi_b);
    mb_clear(&one_b); mb_clear(&two_b); mb_clear(&nine_b); mb_clear(&e_b); mb_clear(&sq_pi); mb_clear(&c500);
    mb_clear(&t1); mb_clear(&t2); mb_clear(&t3); mb_clear(&x); mb_clear(&th);
}

static inline void s7_geo_lo(mb_t *out, const mb_t *a, const mb_t *b) {
    const long N_RIEM = 2000L;
    mb_t h, acc, one_b, two_b, s, s2, t1, t2;
    mb_init(&h); mb_init(&acc); mb_init(&one_b); mb_init(&two_b);
    mb_init(&s); mb_init(&s2); mb_init(&t1); mb_init(&t2);
    mb_set_si(&one_b, 1); mb_set_si(&two_b, 2);
    mb_sub(&t1, b, a); mb_set_frac_si(&t2, 1, N_RIEM); mb_mul(&h, &t1, &t2);
    mb_set_si(&acc, 0);
    for (long i = 0; i < N_RIEM; i++) {
        mb_set_si(&t1, i); mb_mul(&t1, &t1, &h); mb_add(&s, a, &t1);
        mb_mul(&s2, &s, &s);
        mb_add(&t1, &s2, &one_b); mb_add(&t2, &s2, &two_b);
        mb_div(&t1, &t1, &t2); mb_sqrt(&t1, &t1);
        mb_add(&acc, &acc, &t1);
    }
    mb_mul(out, &acc, &h);
    mb_clear(&h); mb_clear(&acc); mb_clear(&one_b); mb_clear(&two_b);
    mb_clear(&s); mb_clear(&s2); mb_clear(&t1); mb_clear(&t2);
}

static inline void s7_N0_dom(mb_t *out, const mb_t *tau) {
    mb_t pi_b, one_b, two_b, t1, t2, t3, f3;
    mb_init(&pi_b); mb_init(&one_b); mb_init(&two_b);
    mb_init(&t1); mb_init(&t2); mb_init(&t3); mb_init(&f3);
    mb_pi(&pi_b); mb_set_si(&one_b, 1); mb_set_si(&two_b, 2);
    mb_set_si(&t1, 32); mb_mul(&t1, &t1, tau); mb_add(&t1, &t1, &two_b); mb_exp(&t1, &t1);
    mb_set_si(&t2, 8); mb_mul(&t2, &t2, &pi_b); mb_mul(&t2, &t2, tau);
    mb_mul(&t3, &t2, &t2);
    mb_div(&t1, &t1, &t3);

    mb_sqrt(&t2, &t2); mb_div(&t2, &one_b, &t2);
    mb_set_frac_si(&t3, 1, S7_PER_BOLT); mb_add(&t2, &t2, &t3);
    mb_mul(&f3, &t2, &t2); mb_mul(&f3, &f3, &t2);
    mb_mul(&t1, &t1, &f3); mb_sqrt(out, &t1);
    mb_clear(&pi_b); mb_clear(&one_b); mb_clear(&two_b);
    mb_clear(&t1); mb_clear(&t2); mb_clear(&t3); mb_clear(&f3);
}

static inline void s7_dist_cut_mpfr(mb_t *out, const mb_t *sp, const mb_t *t0) {
    static const long MU_NUM[8]  = {3, 10, 20, 40, 80, 150, 300, 600};
    static const long LAM_NUM[7] = {5, 10, 15, 20, 30, 40, 50};
    static const long TH_NUM[3]  = {1, 3, 10};
    static const long KA_VAL[3]  = {1, 4, 10};

    mb_t pi_b, one_b, two_b, three_b, four_b, five_b, e_b, SM, t1_p, dt_p, re, r, r_lim;
    mb_t V4U_L3, W7, tot, r2, f_best, c106, half_L, mu, tau, T_rem, n0_v;
    mb_t lam, rho, x, x2, g_term, th, ka, R0, e_exp, n_term, cand, t1, t2, t3;
    mb_init(&pi_b); mb_init(&one_b); mb_init(&two_b); mb_init(&three_b);
    mb_init(&four_b); mb_init(&five_b); mb_init(&e_b); mb_init(&SM);
    mb_init(&t1_p); mb_init(&dt_p); mb_init(&re); mb_init(&r); mb_init(&r_lim);
    mb_init(&V4U_L3); mb_init(&W7); mb_init(&tot);
    mb_init(&r2); mb_init(&f_best); mb_init(&c106); mb_init(&half_L);
    mb_init(&mu); mb_init(&tau); mb_init(&T_rem); mb_init(&n0_v);
    mb_init(&lam); mb_init(&rho); mb_init(&x); mb_init(&x2); mb_init(&g_term);
    mb_init(&th); mb_init(&ka); mb_init(&R0); mb_init(&e_exp); mb_init(&n_term); mb_init(&cand);
    mb_init(&t1); mb_init(&t2); mb_init(&t3);

    mb_pi(&pi_b); mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&three_b, 3);
    mb_set_si(&four_b, 4); mb_set_si(&five_b, 5); mb_exp(&e_b, &one_b);
    mb_set_frac_si(&c106, 106, 100); mb_set_si(&half_L, S7_PER_BOLT / 2L);
    mb_set_si(&t1, S7_SMAX2_BOLT); mb_sqrt(&SM, &t1);
    mb_mul(&t1_p, &four_b, t0);
    mb_sub(&dt_p, &t1_p, t0);
    mb_sqrt(&t1, &t1_p); mb_set_si(&t2, 11); mb_mul(&re, &t2, &t1);

    int n_ds = 0;
    mb_add(&t1, sp, &re);
    if (mb_gt_strict(&SM, &t1)) { s7_geo_lo(&r, sp, &t1); n_ds = 1; }
    if (mb_gt_strict(sp, &re)) {
        mb_sub(&t1, sp, &re); s7_geo_lo(&t2, &t1, sp);
        if (!n_ds) { mb_set(&r, &t2); n_ds = 1; }
        else mb_min(&r, &r, &t2);
    }
    if (!n_ds) { mb_set_si(out, 0); goto cleanup_dist; }

    mb_mul(&t1, &pi_b, &pi_b);
    mb_mul(&t2, &t1, &pi_b); mb_set_frac_si(&t3, 16, 105); mb_mul(&W7, &t2, &t3);
    mb_set_si(&t2, (S7_RMAX_BOLT * S7_RMAX_BOLT * S7_RMAX_BOLT * S7_RMAX_BOLT) / 4L);
    mb_mul(&t1, &t1, &t2);
    mb_set_si(&t2, S7_PER_BOLT * S7_PER_BOLT * S7_PER_BOLT);
    mb_mul(&V4U_L3, &t1, &t2);

    mb_set_si(&tot, 0); mb_set_si(&r_lim, 500);
    while (mb_gt_strict(&r_lim, &r)) {
        mb_mul(&r2, &r, &c106);
        int have_f = 0;
        for (int im = 0; im < 8; im++) {
            mb_set_frac_si(&mu, MU_NUM[im], 10000);
            mb_mul(&tau, &mu, &t1_p);
            if (!mb_gt_strict(&five_b, &tau)) continue;
            mb_sub(&T_rem, &t1_p, &tau);
            s7_N0_dom(&n0_v, &tau);
            for (int il = 0; il < 7; il++) {
                mb_set_frac_si(&lam, LAM_NUM[il], 100);
                mb_mul(&rho, &lam, &r);
                mb_sub(&x, &r, &rho);
                mb_mul(&x2, &x, &x);
                mb_set_si(&t1, 16); mb_mul(&t1, &t1, &T_rem);
                if (!mb_gt_strict(&x2, &t1)) continue;

                mb_mul(&t1, &four_b, &T_rem);
                mb_div(&t2, &x2, &t1); mb_neg(&t2, &t2); mb_exp(&t2, &t2);
                mb_mul(&t1, &t1, &pi_b); mb_sqrt(&t1, &t1); mb_mul(&t1, &t1, &T_rem);
                mb_mul(&t3, &two_b, &x); mb_mul(&t3, &t3, &t2); mb_div(&t3, &t3, &t1);
                mb_mul(&g_term, &t3, &n0_v);
                if (have_f && mb_gt_strict(&g_term, &f_best)) continue;

                for (int ith = 0; ith < 3; ith++) {
                    for (int ik = 0; ik < 3; ik++) {
                        mb_set_frac_si(&th, TH_NUM[ith], 10);
                        mb_set_si(&ka, KA_VAL[ik]);
                        mb_mul(&t1, &ka, &tau); mb_sqrt(&R0, &t1);
                        if (mb_gt_strict(&half_L, &R0) && mb_gt_strict(&rho, &R0)) {
                            mb_sub(&t1, &rho, &R0); mb_mul(&t1, &t1, &t1);
                            mb_add(&t2, &one_b, &th);
                            mb_mul(&t3, &four_b, &t2); mb_mul(&t3, &t3, &tau);
                            mb_div(&e_exp, &t1, &t3);
                            if (mb_gt_strict(&e_exp, &three_b)) {
                                mb_set_si(&t1, 16); mb_mul(&t1, &t1, &tau);
                                mb_mul(&t3, &four_b, &th); mb_div(&t3, &ka, &t3);
                                mb_add(&t1, &t1, &t3); mb_sub(&t1, &t1, &e_exp); mb_exp(&n_term, &t1);
                                mb_sqrt(&t1, &t2);
                                for (int p = 0; p < 3; p++) mb_mul(&t1, &t1, &t2);
                                mb_mul(&n_term, &n_term, &t1);
                                mb_set(&t1, &R0);
                                for (int p = 0; p < 6; p++) mb_mul(&t1, &t1, &R0);
                                mb_mul(&t1, &t1, &W7); mb_div(&t1, &t1, &two_b); mb_sqrt(&t1, &t1);
                                mb_div(&n_term, &n_term, &t1);
                                mb_mul(&t1, &e_b, &T_rem); mb_div(&n_term, &n_term, &t1);
                                mb_add(&cand, &g_term, &n_term); mb_up_point(&cand, &cand);
                                if (!have_f) { mb_set(&f_best, &cand); have_f = 1; }
                                else mb_min(&f_best, &f_best, &cand);
                            }
                        }
                    }
                }
            }
        }
        iv_require(have_f, "s7_dist_cut_mpfr F(r, t1) infeasible");
        mb_set(&t1, &r2);
        for (int p = 0; p < 6; p++) mb_mul(&t1, &t1, &r2);
        mb_mul(&t1, &t1, &W7); mb_min(&t1, &t1, &V4U_L3); mb_sqrt(&t1, &t1);
        mb_mul(&t1, &t1, &f_best); mb_fma(&tot, &t1, &dt_p);
        mb_set(&r, &r2);
    }
    mb_up_point(out, &tot);

cleanup_dist:
    mb_clear(&r2); mb_clear(&f_best); mb_clear(&c106); mb_clear(&half_L);
    mb_clear(&mu); mb_clear(&tau); mb_clear(&T_rem); mb_clear(&n0_v);
    mb_clear(&lam); mb_clear(&rho); mb_clear(&x); mb_clear(&x2); mb_clear(&g_term);
    mb_clear(&th); mb_clear(&ka); mb_clear(&R0); mb_clear(&e_exp); mb_clear(&n_term); mb_clear(&cand);
    mb_clear(&pi_b); mb_clear(&one_b); mb_clear(&two_b); mb_clear(&three_b);
    mb_clear(&four_b); mb_clear(&five_b); mb_clear(&e_b); mb_clear(&SM);
    mb_clear(&t1_p); mb_clear(&dt_p); mb_clear(&re); mb_clear(&r); mb_clear(&r_lim);
    mb_clear(&V4U_L3); mb_clear(&W7); mb_clear(&tot); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

#endif /* G2_STEP07_HARMONIC_TAILS_MPFR_H */
