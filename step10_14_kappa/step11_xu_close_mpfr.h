#ifndef G2_STEP11_XU_CLOSE_MPFR_H
#define G2_STEP11_XU_CLOSE_MPFR_H

#include "step11_u2_close_mpfr.h"

/* One iteration of xu_repaired on X = EH_1 x T^3_{1/2}: maps (A1X, AX, BinX, B2X, UcX) -> out[5] */
static inline void s11_terms_X(
    iv_t out[5], const s11_ctx_t *ctx, const s11_ucert_t *u,
    const iv_t in[5], const iv_t *KL_X, const iv_t *PO, const iv_t *C1_po
) {
    const iv_t *A1 = &in[0], *A = &in[1], *Uc = &in[4];
    iv_t r05, r064, r10, rn, R_cut, V_src, cq, cn, sn, sO, c0_L2, sE_L2, sE_L1;
    iv_t gG2, zG2, N1_w, N2_w, N3_w, Lu, cap2, Vc_eh, Lg, Vz, sqVz, cO, Z1, Z2, Z3;
    iv_t T3f, T4f, T2f, p, ro, rc, N_nr, w, Q, Qz, near_t, rst, sf, ro_, tail_R, A1n;
    iv_t e1, one, two, three, five, seven, eight, c16, pi2, t1, t2, t3;

    iv_init(&r05); iv_init(&r064); iv_init(&r10); iv_init(&rn); iv_init(&R_cut); iv_init(&V_src);
    iv_init(&cq); iv_init(&cn); iv_init(&sn); iv_init(&sO);
    iv_init(&c0_L2); iv_init(&sE_L2); iv_init(&sE_L1);
    iv_init(&gG2); iv_init(&zG2); iv_init(&N1_w); iv_init(&N2_w); iv_init(&N3_w);
    iv_init(&Lu); iv_init(&cap2); iv_init(&Vc_eh); iv_init(&Lg);
    iv_init(&Vz); iv_init(&sqVz); iv_init(&cO); iv_init(&Z1); iv_init(&Z2); iv_init(&Z3);
    iv_init(&T3f); iv_init(&T4f); iv_init(&T2f);
    iv_init(&p); iv_init(&ro); iv_init(&rc); iv_init(&N_nr); iv_init(&w);
    iv_init(&Q); iv_init(&Qz); iv_init(&near_t);
    iv_init(&rst); iv_init(&sf); iv_init(&ro_); iv_init(&tail_R); iv_init(&A1n);
    iv_init(&e1); iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&five);
    iv_init(&seven); iv_init(&eight); iv_init(&c16); iv_init(&pi2);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&five, 5);
    iv_set_si(&seven, 7); iv_set_si(&eight, 8); iv_set_si(&c16, 16);
    iv_sqr(&pi2, &ctx->pi_iv);
    iv_set_frac_si(&r05, 1, 20); iv_set_str(&r064, "0.064"); iv_set_frac_si(&r10, 1, 10);
    iv_set_str(&rn, "0.036"); iv_set_str(&R_cut, "1.2"); iv_set_str(&e1, "1.002");

    /* V_src = 2 * pi^2 * 0.6^4 / 32 = pi^2 * 0.6^4 / 16 */
    iv_set_str(&t1, "0.6"); iv_pow_ui(&t1, &t1, 4); iv_mul(&t1, &pi2, &t1); iv_div(&V_src, &t1, &c16);
    iv_sqrt(&Lu, &V_src);

    s11_c0E(&cq, ctx, &r10);
    s11_c0E(&cn, ctx, &r064); iv_add(&cn, &cn, &cq);
    s11_sE(&sn, ctx, &r064);
    s11_sE(&sO, ctx, &r05);

    /* 60 geometric shells from 0.064 to 1.2 */
    iv_t sh[61], ratio; iv_init(&ratio);
    for (int i = 0; i <= 60; i++) iv_init(&sh[i]);
    iv_div(&t1, &R_cut, &r064); iv_pow_frac_si(&ratio, &t1, 1, 60); iv_up_point(&ratio, &ratio);
    iv_set(&sh[0], &r064);
    for (int i = 1; i < 60; i++) { iv_mul(&sh[i], &sh[i - 1], &ratio); iv_up_point(&sh[i], &sh[i]); }
    iv_set(&sh[60], &R_cut);

    iv_set_si(&c0_L2, 0); iv_set_si(&sE_L2, 0); iv_set_si(&sE_L1, 0);
    for (int i = 0; i < 60; i++) {
        iv_t V_sh, cu, su; iv_init(&V_sh); iv_init(&cu); iv_init(&su);
        iv_pow_ui(&t1, &sh[i + 1], 4); iv_pow_ui(&t2, &sh[i], 4); iv_sub(&t1, &t1, &t2);
        iv_mul(&t1, &pi2, &t1); iv_div(&V_sh, &t1, &c16);
        s11_c0E(&cu, ctx, &sh[i]); iv_add(&cu, &cu, &cq); iv_sqr(&cu, &cu); iv_mul(&cu, &cu, &V_sh);
        iv_add(&c0_L2, &c0_L2, &cu);
        s11_sE(&su, ctx, &sh[i]);
        iv_mul(&t1, &su, &V_sh); iv_add(&sE_L1, &sE_L1, &t1);
        iv_sqr(&su, &su); iv_mul(&su, &su, &V_sh); iv_add(&sE_L2, &sE_L2, &su);
        iv_clear(&V_sh); iv_clear(&cu); iv_clear(&su);
    }
    iv_sqrt(&c0_L2, &c0_L2); iv_sqrt(&sE_L2, &sE_L2);
    for (int i = 0; i <= 60; i++) iv_clear(&sh[i]);
    iv_clear(&ratio);

    iv_pow_ui(&t1, &rn, 5); iv_mul(&t1, &t1, &five); iv_mul(&t1, &t1, &ctx->S6);
    iv_div(&t1, &one, &t1); iv_sqrt(&gG2, &t1);
    iv_pow_ui(&t1, &rn, 3); iv_mul(&t1, &t1, &three); iv_mul(&t1, &t1, &ctx->S6);
    iv_div(&t1, &one, &t1); iv_sqrt(&t1, &t1); iv_div(&zG2, &t1, &five);

    iv_mul(&t1, &cn, &ctx->g57); iv_mul(&t1, &t1, &gG2);
    iv_mul(&t2, &ctx->sq3, &u->zX1); iv_mul(&t2, &t2, &c0_L2); iv_add(&N1_w, &t1, &t2);
    iv_mul(&t1, &cn, &gG2); iv_mul(&t2, &u->zX1, &c0_L2); iv_add(&N2_w, &t1, &t2);
    iv_mul(&t1, &sn, &zG2); iv_mul(&t2, &u->zX0, &sE_L2); iv_add(&N3_w, &t1, &t2);

    iv_mul(&t1, &two, &ctx->a); iv_sqr(&t1, &t1); iv_div(&t1, &one, &t1);
    iv_sqr(&t2, &r05); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
    iv_div(&t3, &pi2, &two); iv_div(&cap2, &t3, &t1);
    /* Vc_eh = 2*pi^2*16*a^4 / (2*0.05^2) / 8 = 2*pi^2*a^4 / 0.05^2 */
    iv_pow_ui(&t1, &ctx->a, 4); iv_mul(&t1, &two, &t1); iv_mul(&t1, &pi2, &t1);
    iv_sqr(&t2, &r05); iv_div(&Vc_eh, &t1, &t2);
    /* pot = 2*pi^2*16*a^4 / (8*a^2) / 8 = (pi^2 / 2) * a^2 */
    iv_sqr(&t1, &ctx->a); iv_mul(&t1, &t3, &t1); iv_sqrt(&t1, &t1);
    iv_sqrt(&t2, &cap2); iv_add(&t1, &t2, &t1); iv_mul(&t1, &ctx->sq3, &t1); iv_mul(&t1, &t1, Uc);
    iv_sqrt(&t2, &Vc_eh); iv_mul(&t2, A, &t2);
    iv_add(&t1, &Lu, &t1); iv_add(&t1, &t1, &t2);
    iv_set_str(&t2, "1.01"); iv_mul(&Lg, &t2, &t1);

    iv_pow_ui(&t1, &r064, 4); iv_pow_ui(&t2, &r05, 4); iv_sub(&t1, &t1, &t2);
    iv_mul(&t1, &pi2, &t1); iv_div(&Vz, &t1, &c16); iv_sqrt(&sqVz, &Vz);
    s11_c0E(&cO, ctx, &r05); iv_add(&cO, &cO, &cq);
    iv_mul(&t1, &ctx->g57, &gG2); iv_mul(&t2, &ctx->sq3, &u->zX1); iv_mul(&t2, &t2, &sqVz); iv_add(&Z1, &t1, &t2);
    iv_mul(&t2, &u->zX1, &sqVz); iv_add(&Z2, &gG2, &t2);
    iv_mul(&t2, &u->zX0, &sqVz); iv_add(&Z3, &zG2, &t2);

    iv_mul(&t1, &cO, &Z1); iv_add(&t3, &N1_w, &t1);
    iv_mul(&T3f, &ctx->C3, &Lu); iv_mul(&T3f, &T3f, &t3);

    iv_mul(&t1, &sO, &Z3); iv_add(&t1, &N3_w, &t1); iv_mul(&t1, &ctx->C4a, &t1);
    iv_mul(&t2, &cO, &Z2); iv_add(&t2, &N2_w, &t2); iv_mul(&t2, &ctx->C4b, &t2);
    iv_add(&t1, &t1, &t2); iv_mul(&T4f, &Lu, &t1);

    iv_mul(&t1, &sE_L2, &ctx->g57); iv_mul(&t1, &t1, &gG2);
    iv_mul(&t2, &ctx->sq3, &u->zX1); iv_mul(&t2, &t2, &sE_L1); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &sO, &Z1); iv_mul(&t2, &t2, &sqVz); iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &ctx->C4a, &t1); iv_mul(&t1, A, &t1);
    iv_mul(&t2, &ctx->C4b, &Lg); iv_mul(&t2, &t2, &t3);
    iv_add(&T2f, &t1, &t2);

    /* near on X */
    iv_set_str(&p, "1.9"); iv_set(&ro, &r05); iv_div(&rc, &cn, &sn);
    iv_require(mpfr_less_p(rc.hi, rn.lo), "terms_X rc < rn");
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
    iv_set_si(&t2, 20); iv_mul(&t2, &t2, &ctx->S6); iv_div(&Qz, &t1, &t2);
    iv_mul(&t1, &Q, &five); iv_div(&t1, &t1, &seven); iv_sqrt(&t1, &t1);
    iv_set_str(&t2, "1.05"); iv_mul(&t2, &t2, &ctx->C4b); iv_add(&t2, &ctx->C3, &t2); iv_mul(&t1, &t2, &t1);
    iv_sqrt(&t2, &Q); iv_mul(&t2, &ctx->C4b, &t2); iv_add(&t1, &t1, &t2);
    iv_sqrt(&t2, &Qz); iv_mul(&t2, &ctx->C4a, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&near_t, &w, &N_nr); iv_mul(&near_t, &near_t, &t1);
    iv_mul(&t1, &ctx->C4a, &sn); iv_mul(&t1, &t1, A); iv_mul(&t1, &t1, &ctx->g57); iv_mul(&t1, &t1, &rn);
    iv_add(&near_t, &near_t, &t1);

    /* tail_beyond_Rcut (R >= 1.2) */
    {
        iv_t c_cut, s_cut, a4, L2_c0, L2_sE, L1_sE, n1_t, n2_t, n3_t, T3_t, T4_t, T2_t;
        iv_init(&c_cut); iv_init(&s_cut); iv_init(&a4); iv_init(&L2_c0); iv_init(&L2_sE); iv_init(&L1_sE);
        iv_init(&n1_t); iv_init(&n2_t); iv_init(&n3_t); iv_init(&T3_t); iv_init(&T4_t); iv_init(&T2_t);
        s11_c0E(&c_cut, ctx, &R_cut); s11_sE(&s_cut, ctx, &R_cut);
        iv_pow_ui(&a4, &ctx->a, 4);
        iv_pow_ui(&t1, &R_cut, 4); iv_mul(&t1, &c16, &t1); iv_div(&t1, &pi2, &t1); iv_sqrt(&t1, &t1);
        iv_set_str(&t2, "1.01"); iv_mul(&L2_c0, &t2, &a4); iv_mul(&L2_c0, &L2_c0, &t1);

        iv_set_str(&t3, "5.2917"); iv_mul(&t3, &t3, &t2); iv_mul(&t3, &t3, &a4);
        iv_pow_ui(&t1, &R_cut, 6); iv_set_si(&t2, 24); iv_mul(&t1, &t2, &t1); iv_div(&t1, &pi2, &t1); iv_sqrt(&t1, &t1);
        iv_mul(&L2_sE, &t3, &t1);
        iv_set_si(&t2, 4); iv_mul(&t1, &t2, &R_cut); iv_div(&t1, &pi2, &t1); iv_mul(&L1_sE, &t3, &t1);

        iv_mul(&t1, &c_cut, &ctx->g57); iv_mul(&t1, &t1, &gG2);
        iv_mul(&t2, &ctx->sq3, &u->zX1); iv_mul(&t2, &t2, &L2_c0); iv_add(&n1_t, &t1, &t2);
        iv_mul(&t1, &c_cut, &gG2); iv_mul(&t2, &u->zX1, &L2_c0); iv_add(&n2_t, &t1, &t2);
        iv_mul(&t1, &s_cut, &zG2); iv_mul(&t2, &u->zX0, &L2_sE); iv_add(&n3_t, &t1, &t2);

        iv_mul(&T3_t, &ctx->C3, &Lu); iv_mul(&T3_t, &T3_t, &n1_t);
        iv_mul(&t1, &ctx->C4a, &n3_t); iv_mul(&t2, &ctx->C4b, &n2_t); iv_add(&t1, &t1, &t2); iv_mul(&T4_t, &Lu, &t1);
        iv_mul(&t1, &L2_sE, &ctx->g57); iv_mul(&t1, &t1, &gG2);
        iv_mul(&t2, &ctx->sq3, &u->zX1); iv_mul(&t2, &t2, &L1_sE); iv_add(&t1, &t1, &t2);
        iv_mul(&t1, &ctx->C4a, &t1); iv_mul(&t1, A1, &t1);
        iv_mul(&t2, &ctx->C4b, &Lg); iv_mul(&t2, &t2, &n1_t); iv_add(&T2_t, &t1, &t2);
        iv_add(&t1, &T3_t, &T4_t); iv_add(&t1, &t1, &T2_t); iv_mul(&tail_R, &e1, &t1);

        iv_clear(&c_cut); iv_clear(&s_cut); iv_clear(&a4); iv_clear(&L2_c0); iv_clear(&L2_sE); iv_clear(&L1_sE);
        iv_clear(&n1_t); iv_clear(&n2_t); iv_clear(&n3_t); iv_clear(&T3_t); iv_clear(&T4_t); iv_clear(&T2_t);
    }

    iv_mul(&t1, &u->mass, &u->rest_X0); iv_div(&t1, &t1, &eight);
    iv_mul(&t2, &u->gmass, &u->rest_X1); iv_div(&t2, &t2, &eight); iv_add(&rst, &t1, &t2);
    s11_surf_common(&sf, ctx, u, "0.1", &cq, &sO, 0); iv_mul(&sf, A, &sf);

    iv_set_str(&t1, "1.0007"); iv_mul(&ro_, &ctx->row_X, &t1);
    iv_mul(&t1, &V_src, &u->zX0); iv_set_str(&t2, "0.02"); iv_add(&t1, &t2, &t1);
    iv_mul(&t1, &sO, &t1); iv_mul(&t1, &ctx->C4a, &t1); iv_add(&ro_, &ro_, &t1);
    iv_set_str(&t1, "1.01"); iv_mul(&t1, &cO, &t1); iv_mul(&t1, &ctx->C4b, &t1); iv_add(&ro_, &ro_, &t1);

    iv_mul(&A1n, &u->core_rem_X, Uc); iv_add(&A1n, &A1n, &tail_R); iv_add(&A1n, &A1n, &ro_);
    iv_add(&t1, &T3f, &T4f); iv_add(&t1, &t1, &T2f); iv_add(&t1, &t1, &near_t); iv_mul(&t1, &e1, &t1);
    iv_add(&A1n, &A1n, &t1);
    iv_add(&t1, &u->T1_01, &u->EH_01); iv_add(&t1, &t1, &rst);
    iv_set_str(&t2, "1.001"); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, Uc);
    iv_add(&A1n, &A1n, &t1); iv_add(&A1n, &A1n, &sf);
    iv_up_point(&out[0], &A1n);

    iv_t dum_z, bq20, bq225, bq25, bq30;
    iv_init(&dum_z); iv_init(&bq20); iv_init(&bq225); iv_init(&bq25); iv_init(&bq30);
    iv_set_si(&dum_z, 0);
    s11_eval_Bq(&bq20,  ctx, u, "2",    "2.25", &u->tor_200, A1, A, &dum_z, &dum_z, 0);
    s11_eval_Bq(&bq225, ctx, u, "2.25", "2.5",  &u->tor_225, A1, A, &dum_z, &dum_z, 0);
    s11_eval_Bq(&bq25,  ctx, u, "2.5",  "3",    &u->tor_250, A1, A, &dum_z, &dum_z, 0);
    s11_eval_Bq(&bq30,  ctx, u, "3",    "3",    &u->tor_300, A1, A, &dum_z, &dum_z, 0);

    iv_set(&out[2], &bq30);
    iv_max(&out[3], &bq20, &bq225); iv_max(&out[3], &out[3], &bq25); iv_up_point(&out[3], &out[3]);

    iv_t Ri, r1_rat, ht, den, Hi, An, rest_, hq3, hr05, kd05;
    iv_init(&Ri); iv_init(&r1_rat); iv_init(&ht); iv_init(&den); iv_init(&Hi);
    iv_init(&An); iv_init(&rest_); iv_init(&hq3); iv_init(&hr05); iv_init(&kd05);
    iv_set_frac_si(&Ri, 1, 100);
    iv_set_str(&t1, "301.5"); iv_set_str(&t2, "526.68"); iv_div(&r1_rat, &t1, &t2);
    s11_eh_x(&t1, ctx, &Ri); iv_sub(&t1, &one, &t1); iv_set_str(&t2, "2.06"); iv_div(&t2, &t2, &t1);
    s11_eh_x(&t1, ctx, &r10); iv_mul(&t2, &t2, &t1);
    iv_set_str(&t1, "0.995"); iv_sub(&ht, &t1, &t2);
    iv_mul(&t1, PO, &r1_rat); iv_sub(&den, &one, &t1);
    iv_require(mpfr_sgn(den.lo) > 0, "terms_X Poisson den > 0");
    iv_mul(&t1, C1_po, &out[2]); iv_div(&t1, &t1, &den); iv_mul(&Hi, &r1_rat, &t1);
    iv_div(&t1, A1, &ht); iv_add(&An, &t1, KL_X); iv_add(&An, &An, &Hi);
    iv_up_point(&out[1], &An);

    s11_hq(&hq3, ctx, &three); s11_hp(&hr05, ctx, &r05); s11_KD(&kd05, ctx, &r05);
    iv_max(&t1, &bq25, &out[1]);
    iv_div(&t2, &hq3, &hr05); iv_mul(&t1, &t2, &t1);
    iv_mul(&t2, &hq3, &kd05); iv_add(&rest_, &t1, &t2);
    iv_max(&out[4], &out[3], &rest_); iv_up_point(&out[4], &out[4]);

    iv_clear(&Ri); iv_clear(&r1_rat); iv_clear(&ht); iv_clear(&den); iv_clear(&Hi);
    iv_clear(&An); iv_clear(&rest_); iv_clear(&hq3); iv_clear(&hr05); iv_clear(&kd05);
    iv_clear(&dum_z); iv_clear(&bq20); iv_clear(&bq225); iv_clear(&bq25); iv_clear(&bq30);
    iv_clear(&r05); iv_clear(&r064); iv_clear(&r10); iv_clear(&rn); iv_clear(&R_cut); iv_clear(&V_src);
    iv_clear(&cq); iv_clear(&cn); iv_clear(&sn); iv_clear(&sO);
    iv_clear(&c0_L2); iv_clear(&sE_L2); iv_clear(&sE_L1);
    iv_clear(&gG2); iv_clear(&zG2); iv_clear(&N1_w); iv_clear(&N2_w); iv_clear(&N3_w);
    iv_clear(&Lu); iv_clear(&cap2); iv_clear(&Vc_eh); iv_clear(&Lg);
    iv_clear(&Vz); iv_clear(&sqVz); iv_clear(&cO); iv_clear(&Z1); iv_clear(&Z2); iv_clear(&Z3);
    iv_clear(&T3f); iv_clear(&T4f); iv_clear(&T2f);
    iv_clear(&p); iv_clear(&ro); iv_clear(&rc); iv_clear(&N_nr); iv_clear(&w);
    iv_clear(&Q); iv_clear(&Qz); iv_clear(&near_t);
    iv_clear(&rst); iv_clear(&sf); iv_clear(&ro_); iv_clear(&tail_R); iv_clear(&A1n);
    iv_clear(&e1); iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&five);
    iv_clear(&seven); iv_clear(&eight); iv_clear(&c16); iv_clear(&pi2);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s11_certify_u_M_and_X(
    s11_field_caps_t *fc, const s11_ctx_t *ctx, const s11_ucert_t *u
) {
    iv_init(&fc->A1_M); iv_init(&fc->A_M); iv_init(&fc->Bin_M); iv_init(&fc->B2_M); iv_init(&fc->Uc_M);
    iv_init(&fc->A1_X); iv_init(&fc->A_X); iv_init(&fc->B_X); iv_init(&fc->Uc_X);

    s11_check_barriers_M_and_X(ctx);

    iv_t Ri, Rs, Ro, KL_M, KL_X, PO, C1_po, pad;
    iv_init(&Ri); iv_init(&Rs); iv_init(&Ro);
    iv_init(&KL_M); iv_init(&KL_X); iv_init(&PO); iv_init(&C1_po); iv_init(&pad);
    iv_set_frac_si(&Ri, 1, 100); iv_set_frac_si(&Rs, 1, 25); iv_set_frac_si(&Ro, 1, 20);
    iv_set_str(&pad, "1.005");

    s11_Kloc_common(&KL_M, ctx, 1);
    s11_Kloc_common(&KL_X, ctx, 0);
    s11_ratio_po(&PO, ctx, &Ri, &Rs, &Ro);
    s11_c1_of(&C1_po, ctx, &Ri, &Rs, &Ro);

    /* Fixed-point iteration + strict contraction verification Phi(P) < P on M */
    iv_t v[5], vn[5];
    for (int i = 0; i < 5; i++) { iv_init(&v[i]); iv_init(&vn[i]); iv_set_si(&v[i], 3); }
    for (int it = 0; it < 60; it++) {
        s11_terms_M(vn, ctx, u, v, &KL_M, &PO, &C1_po);
        for (int i = 0; i < 5; i++) iv_set(&v[i], &vn[i]);
    }
    for (int i = 0; i < 5; i++) { iv_mul(&v[i], &v[i], &pad); iv_up_point(&v[i], &v[i]); }
    s11_terms_M(vn, ctx, u, v, &KL_M, &PO, &C1_po);
    for (int i = 0; i < 5; i++) {
        iv_require(mpfr_less_p(vn[i].hi, v[i].lo), "U2_final strict contraction Phi_M(P) < P");
    }
    iv_set(&fc->A1_M,  &v[0]);
    iv_set(&fc->A_M,   &v[1]);
    iv_set(&fc->Bin_M, &v[2]);
    iv_set(&fc->B2_M,  &v[3]);
    iv_set(&fc->Uc_M,  &v[4]);

    /* Fixed-point iteration + strict contraction verification Phi_X(P) < P on X */
    for (int i = 0; i < 5; i++) iv_set_si(&v[i], 5);
    for (int it = 0; it < 60; it++) {
        s11_terms_X(vn, ctx, u, v, &KL_X, &PO, &C1_po);
        for (int i = 0; i < 5; i++) iv_set(&v[i], &vn[i]);
    }
    for (int i = 0; i < 5; i++) { iv_mul(&v[i], &v[i], &pad); iv_up_point(&v[i], &v[i]); }
    s11_terms_X(vn, ctx, u, v, &KL_X, &PO, &C1_po);
    for (int i = 0; i < 5; i++) {
        iv_require(mpfr_less_p(vn[i].hi, v[i].lo), "xu_repaired strict contraction Phi_X(P) < P");
    }
    iv_set(&fc->A1_X, &v[0]);
    iv_set(&fc->A_X,  &v[1]);
    iv_set(&fc->B_X,  &v[4]); /* Full core rms envelope on [2a, 0.05] dominates B2_X */
    iv_set(&fc->Uc_X, &v[4]);

    for (int i = 0; i < 5; i++) { iv_clear(&v[i]); iv_clear(&vn[i]); }
    iv_clear(&Ri); iv_clear(&Rs); iv_clear(&Ro);
    iv_clear(&KL_M); iv_clear(&KL_X); iv_clear(&PO); iv_clear(&C1_po); iv_clear(&pad);
}

#endif /* G2_STEP11_XU_CLOSE_MPFR_H */
