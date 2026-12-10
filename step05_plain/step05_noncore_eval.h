/*
 * Clean-Room Outward-Rounded MPFR-192 Step 5 Face Trace, Core Annulus, Noncore, & Core Pair Evaluator (a = 1/300).
 *
 * Evaluates at candidate scaling box (P_K, H_K):
 *   1. T_face(P_K, H_K) on R = 1/25 (S0406 + S2675),
 *   2. P_ann(P_K, T_face) on [7/1500, 1/25] (S0374),
 *   3. P_nc(P_K, H_K, T_face) on {R >= 1/25} and H_nc(P_K, H_K, T_face) on {r_- >= 449/10000} (S0474),
 *   4. H_core(P_K) on {r_- <= 449/10000} (rough_pair).
 */

#ifndef G2_A300_STEP05_NONCORE_EVAL_H
#define G2_A300_STEP05_NONCORE_EVAL_H

#include "step05_face_pre.h"

static inline void s5_eval_face_ann_noncore_pair(
    const s5_ctx_t *ctx, const s5_face_pre_t *fp,
    const iv_t *P_K, const iv_t *H_K,
    iv_t *T_face_out, iv_t *P_ann_out, iv_t *P_nc_out, iv_t *H_nc_out, iv_t *H_core_out
) {
    iv_t a, s_ch, b, lo_c, p1, one, two, three, four, pi, t1, t2, t3;
    iv_init(&a); iv_init(&s_ch); iv_init(&b); iv_init(&lo_c); iv_init(&p1);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&pi);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&a, 1, 300); iv_set_frac_si(&s_ch, 1, 12000);
    iv_set_frac_si(&b, 1, 25);  iv_set_frac_si(&lo_c, 19, 4800);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_mul(&p1, &three, &a);
    iv_pi(&pi);

    /* 1. T_face(P_K, H_K) */
    iv_t mean_v, mean_tot, first_tot, princ_tot;
    iv_init(&mean_v); iv_init(&mean_tot); iv_init(&first_tot); iv_init(&princ_tot);
    iv_pow_ui(&t1, &p1, 4); iv_pow_ui(&t2, &lo_c, 4); iv_sub(&t1, &t1, &t2);
    iv_sqr(&t2, &pi); iv_set_si(&t3, 24); iv_mul(&t2, &t3, &t2); iv_mul(&t1, &t2, &t1);
    iv_mul(&t1, &t1, P_K);
    iv_div(&t2, &a, &lo_c); iv_pow_ui(&t2, &t2, 4); iv_sub(&t2, &one, &t2); iv_sqrt(&t2, &t2);
    iv_div(&mean_v, &t1, &t2);
    iv_require(mpfr_sgn(mean_v.lo) > 0, "mean_v radial integral > 0");
    iv_add(&mean_tot, &mean_v, &fp->mean_u);

    iv_set_frac_si(&t1, 6, 2000); iv_sqrt(&t1, &t1);
    iv_mul(&t1, &ctx->gmax_first_ext, &t1); iv_mul(&t1, &t1, P_K);
    iv_add(&first_tot, &t1, &fp->first_Mc);

    iv_mul(&t1, &fp->cp_princ, P_K); iv_mul(&t2, &fp->ch_princ, H_K);
    iv_add(&princ_tot, &t1, &t2);

    iv_add(&t1, &fp->exc_P, &fp->kg_P); iv_add(&t1, &t1, &fp->kh_P); iv_mul(&t1, &t1, P_K);
    iv_add(&t1, &t1, &mean_tot); iv_add(&t1, &t1, &fp->ordinary);
    iv_add(&t1, &t1, &fp->face_scalar); iv_add(&t1, &t1, &first_tot);
    iv_mul(&t1, &fp->cv_face, &t1);
    iv_add(T_face_out, &t1, &princ_tot);

    /* 2. Core annulus Kato barrier on [R_0 = 7/1500, b = 1/25] with d_* = 1/240 */
    {
        iv_t d_st, R0_a, xb2, xd2, xr2, tb, td, tr0, vd, vr0, gh_r0, e_ann, flux_ann;
        iv_init(&d_st); iv_init(&R0_a); iv_init(&xb2); iv_init(&xd2); iv_init(&xr2);
        iv_init(&tb); iv_init(&td); iv_init(&tr0); iv_init(&vd); iv_init(&vr0);
        iv_init(&gh_r0); iv_init(&e_ann); iv_init(&flux_ann);

        iv_set_frac_si(&d_st, 1, 240);
        iv_set_frac_si(&R0_a, 7, 1500);
        iv_div(&t1, &a, &b); iv_sqr(&xb2, &t1);
        iv_div(&t1, &a, &d_st); iv_sqr(&xd2, &t1);
        iv_div(&t1, &a, &R0_a); iv_sqr(&xr2, &t1);

        iv_add(&t1, &one, &xb2); iv_sub(&t2, &one, &xb2); iv_div(&t1, &t1, &t2); iv_log(&t1, &t1); iv_div(&tb, &t1, &two);
        iv_add(&t1, &one, &xd2); iv_sub(&t2, &one, &xd2); iv_div(&t1, &t1, &t2); iv_log(&t1, &t1); iv_div(&td, &t1, &two);
        iv_sub(&td, &td, &tb);
        iv_add(&t1, &one, &xr2); iv_sub(&t2, &one, &xr2); iv_div(&t1, &t1, &t2); iv_log(&t1, &t1); iv_div(&tr0, &t1, &two);
        iv_sub(&tr0, &tr0, &tb);

        iv_add(&t1, &one, &xd2); iv_add(&t2, &one, &xb2); iv_div(&t1, &t1, &t2); iv_log(&t1, &t1); iv_mul(&vd, &four, &t1);
        iv_add(&t1, &one, &xr2); iv_div(&t1, &t1, &t2); iv_log(&t1, &t1); iv_mul(&vr0, &four, &t1);

        iv_div(&gh_r0, &tr0, &td);
        iv_mul(&t1, P_K, &vd); iv_sub(&t2, P_K, T_face_out); iv_sub(&e_ann, &t2, &t1);
        iv_require(mpfr_sgn(e_ann.hi) < 0 && mpfr_sgn(td.lo) > 0, "annulus e < 0 and t(d_*) > 0");

        iv_sub(&t1, &one, &xr2); iv_mul(&t1, &four, &t1); iv_mul(&t1, P_K, &t1); iv_neg(&t1, &t1);
        iv_div(&t2, &e_ann, &td); iv_sub(&flux_ann, &t1, &t2);
        iv_require(mpfr_sgn(flux_ann.hi) < 0, "annulus barrier strictly decreasing on [7/1500, 1/25]");

        iv_mul(&t1, P_K, &vr0); iv_mul(&t2, &gh_r0, &e_ann);
        iv_add(P_ann_out, &fp->S_part, T_face_out);
        iv_add(P_ann_out, P_ann_out, &t1);
        iv_add(P_ann_out, P_ann_out, &t2);

        iv_clear(&d_st); iv_clear(&R0_a); iv_clear(&xb2); iv_clear(&xd2); iv_clear(&xr2);
        iv_clear(&tb); iv_clear(&td); iv_clear(&tr0); iv_clear(&vd); iv_clear(&vr0);
        iv_clear(&gh_r0); iv_clear(&e_ann); iv_clear(&flux_ann);
    }

    /* 3. Noncore point & pair bounds */
    {
        iv_t k_nc, guard_r, lo_nc, hi_nc, buf_nc, rho_nc, lip, tau_nc, flux_nc;
        iv_t Az, zP, zH, z_nc, lam1, cut_nc, grad_nc, heta, pairflux, CZ, Apoint, Apair, part_nc, D_nc;
        iv_t sq2, sq3, sq5, sq7, sq8, sq14, sq56, sq72, k3;
        iv_init(&k_nc); iv_init(&guard_r); iv_init(&lo_nc); iv_init(&hi_nc);
        iv_init(&buf_nc); iv_init(&rho_nc); iv_init(&lip); iv_init(&tau_nc); iv_init(&flux_nc);
        iv_init(&Az); iv_init(&zP); iv_init(&zH); iv_init(&z_nc);
        iv_init(&lam1); iv_init(&cut_nc); iv_init(&grad_nc); iv_init(&heta);
        iv_init(&pairflux); iv_init(&CZ); iv_init(&Apoint); iv_init(&Apair); iv_init(&part_nc); iv_init(&D_nc);
        iv_init(&sq2); iv_init(&sq3); iv_init(&sq5); iv_init(&sq7);
        iv_init(&sq8); iv_init(&sq14); iv_init(&sq56); iv_init(&sq72); iv_init(&k3);

        iv_sqrt(&sq2, &two); iv_sqrt(&sq3, &three);
        iv_set_si(&t1, 5); iv_sqrt(&sq5, &t1);
        iv_set_si(&t1, 7); iv_sqrt(&sq7, &t1); iv_sqrt(&CZ, &sq7);
        iv_set_si(&t1, 8); iv_sqrt(&sq8, &t1);
        iv_set_si(&t1, 14); iv_sqrt(&sq14, &t1);
        iv_set_si(&t1, 56); iv_sqrt(&sq56, &t1);
        iv_set_si(&t1, 72); iv_sqrt(&sq72, &t1);

        iv_set_frac_si(&k_nc, 1001, 1000);
        iv_require(mpfr_less_p(ctx->k_guard.hi, k_nc.lo), "k_guard < 1.001");
        iv_set_frac_si(&guard_r, 385, 10000);
        iv_set_frac_si(&lo_nc, 39, 1000);
        iv_set_frac_si(&hi_nc, 1, 25);
        iv_set_frac_si(&buf_nc, 449, 10000);
        iv_set_frac_si(&rho_nc, 47, 10000);

        iv_mul(&t1, &two, &k_nc); iv_mul(&t1, &t1, &s_ch); iv_sub(&t1, &lo_nc, &t1);
        iv_mul(&t2, &k_nc, &s_ch); iv_sub(&t3, &buf_nc, &hi_nc); iv_sub(&t3, &t3, &t2);
        iv_require(mpfr_greater_p(t1.lo, guard_r.hi) && mpfr_greater_p(t3.lo, rho_nc.hi), "noncore guard clearances");

        iv_sub(&t1, &hi_nc, &lo_nc); iv_div(&t1, &ctx->amp_guard, &t1);
        iv_add(&lip, &ctx->dgInv_guard, &t1);
        iv_sqrt(&tau_nc, &ctx->tau2_ext_all);

        iv_mul(&t1, &ctx->Q0_max, &tau_nc); iv_div(&t1, &t1, &three); iv_add(&t1, &one, &t1);
        iv_mul(&t2, &tau_nc, P_K); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &k_nc, &ctx->Q1_max); iv_div(&t2, &t2, &sq3); iv_add(&t1, &t1, &t2);
        iv_sqr(&t2, &k_nc); iv_mul(&flux_nc, &t2, &t1);

        iv_mul(&t1, &two, &sq3); iv_add(&t1, &sq7, &t1);
        iv_pow_ui(&t2, &k_nc, 5); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &ctx->gamma_guard);
        iv_mul(&t1, &t1, P_K); iv_add(&flux_nc, &flux_nc, &t1);

        iv_pow_ui(&k3, &k_nc, 3);
        iv_mul(&t2, &sq5, &ctx->amp_guard); iv_mul(&t2, &t2, &k3); iv_mul(&Az, &t2, P_K);

        iv_mul(&t2, &two, &sq2); iv_mul(&t2, &t2, &ctx->amp_guard); iv_mul(&t2, &t2, &k3);
        iv_mul(&t3, &lip, &k3);
        iv_pow_ui(&lam1, &k_nc, 5); iv_mul(&lam1, &lam1, &three); iv_mul(&lam1, &lam1, &ctx->gamma_guard);
        iv_mul(&lam1, &lam1, &ctx->amp_guard); iv_add(&t3, &t3, &lam1); iv_mul(&t3, &t3, &s_ch);
        iv_max_ab(&t2, &t2, &t3); iv_mul(&zP, &sq5, &t2);

        iv_pow_ui(&t2, &k_nc, 4); iv_mul(&t2, &t2, &ctx->amp_guard); iv_mul(&zH, &sq5, &t2);
        iv_mul(&t2, &zP, P_K); iv_mul(&t3, &zH, H_K); iv_add(&z_nc, &t2, &t3);

        iv_sqr(&lam1, &pi); iv_set_si(&t2, 16); iv_mul(&lam1, &t2, &lam1);
        iv_set_frac_si(&cut_nc, 1, 50);
        iv_mul(&t2, &lam1, &cut_nc);
        iv_neg(&t3, &t2); iv_exp(&t3, &t3);
        iv_mul(&t2, &three, &t2); iv_neg(&t2, &t2); iv_exp(&t2, &t2);
        iv_sub(&t2, &one, &t2); iv_div(&t3, &t3, &t2); iv_mul(&t3, &two, &t3); iv_add(&t3, &one, &t3);
        iv_pow_ui(&t3, &t3, 7); iv_sub(&t3, &t3, &one);
        iv_sqrt(&t2, &lam1); iv_div(&t3, &t3, &t2);
        iv_set_si(&t2, 14); iv_mul(&t2, &t2, &cut_nc); iv_sqrt(&t2, &t2);
        iv_add(&grad_nc, &t2, &t3);

        iv_neg(&t3, &lam1); iv_exp(&t3, &t3);
        iv_mul(&t2, &three, &lam1); iv_neg(&t2, &t2); iv_exp(&t2, &t2);
        iv_sub(&t2, &one, &t2); iv_div(&t3, &t3, &t2); iv_mul(&t3, &two, &t3); iv_add(&t3, &one, &t3);
        iv_pow_ui(&t3, &t3, 7); iv_sub(&heta, &t3, &one);

        iv_mul(&t2, &k_nc, &s_ch); iv_div(&t3, &one, &t2); iv_log(&t3, &t3);
        iv_mul(&t3, &sq8, &t3);
        iv_mul(&pairflux, &two, &sq14); iv_add(&pairflux, &pairflux, &t3); iv_add(&pairflux, &pairflux, &heta);
        iv_mul(&pairflux, &t2, &pairflux);

        iv_mul(&t2, &two, &CZ); iv_mul(&t2, &t2, &sq56); iv_mul(&t2, &t2, &z_nc);
        iv_sqr(&t3, &s_ch); iv_div(&t3, &two, &t3); iv_log(&t3, &t3);
        iv_mul(&t3, &sq56, &t3); iv_div(&t3, &t3, &two); iv_add(&t3, &t3, &heta);
        iv_mul(&t3, &t3, &Az); iv_add(&Apoint, &t2, &t3);

        iv_mul(&t2, &four, &sq56); iv_mul(&t3, &two, &sq72); iv_add(&t2, &t2, &t3);
        iv_sqrt(&t3, &k_nc); iv_mul(&t3, &t3, &CZ); iv_mul(&t2, &t3, &t2); iv_mul(&Apair, &t2, &z_nc);

        iv_mul(&t2, &grad_nc, &flux_nc); iv_add(&part_nc, &t2, &Apoint);
        iv_set_frac_si(&t2, 35, 16); iv_mul(&t2, &t2, &k_nc); iv_mul(&t2, &t2, &s_ch);
        iv_div(&D_nc, &t2, &rho_nc);

        iv_mul(&t2, &two, &k3); iv_mul(&t2, &t2, &part_nc);
        iv_sqr(&t3, &k3); iv_mul(&t3, &t3, T_face_out);
        iv_add(P_nc_out, &t2, &t3);

        iv_mul(&t2, &pairflux, &flux_nc); iv_add(&t2, &t2, &Apair);
        iv_mul(&t3, &D_nc, &part_nc); iv_add(&t2, &t2, &t3); iv_mul(&t2, &k3, &t2);
        iv_sqr(&t3, &k3); iv_mul(&t3, &t3, &D_nc); iv_mul(&t3, &t3, T_face_out); iv_add(&t2, &t2, &t3);
        iv_pow_ui(&t3, &k_nc, 7); iv_mul(&t3, &three, &t3); iv_mul(&t3, &t3, &ctx->gamma_guard);
        iv_mul(&t3, &t3, &s_ch); iv_mul(&t3, &t3, P_K);
        iv_add(H_nc_out, &t2, &t3);

        iv_clear(&k_nc); iv_clear(&guard_r); iv_clear(&lo_nc); iv_clear(&hi_nc);
        iv_clear(&buf_nc); iv_clear(&rho_nc); iv_clear(&lip); iv_clear(&tau_nc); iv_clear(&flux_nc);
        iv_clear(&Az); iv_clear(&zP); iv_clear(&zH); iv_clear(&z_nc);
        iv_clear(&lam1); iv_clear(&cut_nc); iv_clear(&grad_nc); iv_clear(&heta);
        iv_clear(&pairflux); iv_clear(&CZ); iv_clear(&Apoint); iv_clear(&Apair); iv_clear(&part_nc); iv_clear(&D_nc);
        iv_clear(&sq2); iv_clear(&sq3); iv_clear(&sq5); iv_clear(&sq7);
        iv_clear(&sq8); iv_clear(&sq14); iv_clear(&sq56); iv_clear(&sq72); iv_clear(&k3);
    }

    /* 4. Core rough-heat pair bound */
    iv_mul(&t1, &fp->core_pair_pt, P_K);
    iv_add(H_core_out, &fp->core_pair_src, &t1);

    iv_clear(&mean_v); iv_clear(&mean_tot); iv_clear(&first_tot); iv_clear(&princ_tot);
    iv_clear(&a); iv_clear(&s_ch); iv_clear(&b); iv_clear(&lo_c); iv_clear(&p1);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&pi);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

#endif /* G2_A300_STEP05_NONCORE_EVAL_H */
