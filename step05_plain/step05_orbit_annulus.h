/*
 * Clean-Room Outward-Rounded MPFR-192 Step 5 Orbit, Kato Annulus, & Torsion Scalar Bounds (a = 1/300).
 *
 * Certifies 100% from scratch (ZERO archived inputs):
 *   1. Separated axial & complementary Green-column orbit bound (S0394) using the exact-Q
 *      proved polynomial H(y) = 1 + 2y + (1/2)y^3 + (1/4)y^5 + (1/6)y^7, certifying B_001 and U_orb.
 *   2. Radial Kato barriers on [1/100, 1/8] (S0393; by Prop. 2.1, R_global == R_home on {R_home <= 1/8}),
 *      certifying U_005 and U_045.
 *   3. Padded-ball gradient bound |nabla Ac|_g on {R >= 1/20} and global torsion caps (Q_0, Q_1).
 */

#ifndef G2_A300_STEP05_ORBIT_ANNULUS_H
#define G2_A300_STEP05_ORBIT_ANNULUS_H

#include "step05_primitive_q.h"

static inline void s5_certify_orbit_annulus_and_q(s5_ctx_t *ctx, const s5_pde_pad_t *pad) {
    iv_t a, one, two, three, four, five, six, seven, eight, pi, sq2, sq3, sq7;
    iv_t rlo, rhi, x_eh, F_eh, t1, t2, t3;
    iv_init(&a); iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four);
    iv_init(&five); iv_init(&six); iv_init(&seven); iv_init(&eight); iv_init(&pi);
    iv_init(&sq2); iv_init(&sq3); iv_init(&sq7);
    iv_init(&rlo); iv_init(&rhi); iv_init(&x_eh); iv_init(&F_eh);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&a, 1, 300);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&five, 5); iv_set_si(&six, 6); iv_set_si(&seven, 7); iv_set_si(&eight, 8);
    iv_pi(&pi);
    iv_sqrt(&sq2, &two); iv_sqrt(&sq3, &three); iv_sqrt(&sq7, &seven);

    /* 1. Mean-zero tangent heat integral M_heat */
    iv_t M_heat, dt_h, c32pi2, c16pi2;
    iv_init(&M_heat); iv_init(&dt_h); iv_init(&c32pi2); iv_init(&c16pi2);
    iv_set_si(&M_heat, 0);
    iv_set_frac_si(&dt_h, 1, 10000);
    iv_sqr(&c16pi2, &pi); iv_set_si(&t1, 16); iv_mul(&c16pi2, &t1, &c16pi2);
    iv_mul(&c32pi2, &two, &c16pi2);
    for (int n = 0; n <= 1000; n++) {
        iv_t hn; iv_init(&hn);
        if (n == 0) {
            iv_set_si(&hn, 1);
        } else {
            iv_set_frac_si(&t1, n, 10000);
            iv_mul(&t1, &c32pi2, &t1); iv_neg(&t1, &t1); iv_exp(&t1, &t1);
            iv_set_si(&t2, 0);
            for (int j = 1; j <= 7; j++) {
                iv_pow_ui(&t3, &t1, (unsigned long)(j * j));
                iv_add(&t2, &t2, &t3);
            }
            iv_pow_ui(&t3, &t1, 64);
            iv_pow_ui(&rlo, &t1, 17); iv_sub(&rlo, &one, &rlo);
            iv_div(&t3, &t3, &rlo); iv_add(&t2, &t2, &t3);
            iv_mul(&t2, &two, &t2);
            iv_sqr(&t3, &t2); iv_mul(&rlo, &three, &t2); iv_add(&t3, &t3, &rlo); iv_add(&t3, &t3, &three);
            iv_mul(&t3, &t3, &t2); iv_sqrt(&hn, &t3);
        }
        if (n < 1000) {
            if (mpfr_cmp_ui(hn.hi, 1) > 0) iv_set_si(&hn, 1);
            iv_mul(&t1, &hn, &dt_h); iv_add(&M_heat, &M_heat, &t1);
        } else {
            iv_div(&t1, &hn, &c16pi2); iv_add(&M_heat, &M_heat, &t1);
        }
        iv_clear(&hn);
    }

    /* 3D integer cube mode counts ||n||_inf <= 42 */
    int *cnt3 = (int *)calloc(5293, sizeof(int));
    iv_require(cnt3 != NULL, "alloc cnt3");
    for (int i1 = -42; i1 <= 42; i1++)
        for (int i2 = -42; i2 <= 42; i2++)
            for (int i3 = -42; i3 <= 42; i3++)
                cnt3[i1 * i1 + i2 * i2 + i3 * i3]++;

    iv_t k_home, p_home, g_home, v_home, gam_home, L_home, Lg_home;
    iv_init(&k_home); iv_init(&p_home); iv_init(&g_home); iv_init(&v_home);
    iv_init(&gam_home); iv_init(&L_home); iv_init(&Lg_home);
    iv_mul(&t1, &three, &ctx->c_home); iv_div(&t1, &t1, &sq2); iv_sub(&t1, &one, &t1);
    iv_require(mpfr_sgn(t1.lo) > 0, "1 - 3*c_home/sqrt(2) > 0");
    iv_cbrt_inv(&k_home, &t1);
    iv_pow_ui(&t1, &k_home, 7); iv_mul(&p_home, &sq2, &t1);
    iv_mul(&t2, &three, &t1); iv_div(&gam_home, &t2, &sq2);
    iv_pow_ui(&t1, &k_home, 13); iv_mul(&g_home, &five, &t1);
    iv_pow_ui(&t2, &k_home, 16); iv_mul(&t2, &five, &t2);
    iv_add(&t3, &sq7, &six); iv_mul(&t2, &t2, &t3); iv_div(&v_home, &t2, &sq2);
    iv_sqrt(&t1, &t1);
    iv_mul(&t2, &two, &ctx->lam); iv_sqrt(&t2, &t2);
    iv_mul(&t3, &t1, &ctx->du_l2_cell); iv_div(&L_home, &t3, &t2);
    iv_mul(&t3, &t1, &ctx->grad_ext_l2_cell); iv_div(&Lg_home, &t3, &t2);

    /* Orbit Green columns on [2a, 5a/2], [5a/2, 3a], and singleton R = 3a = 1/100 */
    const long win_num[3][2] = { {2, 5}, {5, 3}, {3, 3} };
    const long win_den[3][2] = { {1, 2}, {2, 1}, {1, 1} };
    iv_t orb_c0[3], orb_cA[3], orb_cU[3];
    for (int w = 0; w < 3; w++) {
        iv_init(&orb_c0[w]); iv_init(&orb_cA[w]); iv_init(&orb_cU[w]);
        iv_t qlo, qhi, r_wlo, r_whi, dev, C_ax, alpha4pi, R4, R5, rb_ax, rb_cp;
        iv_init(&qlo); iv_init(&qhi); iv_init(&r_wlo); iv_init(&r_whi);
        iv_init(&dev); iv_init(&C_ax); iv_init(&alpha4pi);
        iv_init(&R4); iv_init(&R5); iv_init(&rb_ax); iv_init(&rb_cp);

        iv_set_frac_si(&qlo, win_num[w][0], win_den[w][0]);
        iv_set_frac_si(&qhi, win_num[w][1], win_den[w][1]);
        iv_mul(&r_wlo, &a, &qlo); iv_mul(&r_whi, &a, &qhi);
        iv_set_frac_si(&R4, 1, 25); iv_set_frac_si(&R5, 1, 20);
        iv_set_frac_si(&rb_ax, 1, 8);
        iv_set_frac_si(&rb_cp, 1, 8);

        iv_pow_ui(&t1, &qhi, 6); iv_sqr(&t2, &qhi); iv_mul(&t3, &three, &t2);
        iv_sub(&t1, &t1, &t3); iv_add(&t1, &t1, &two);
        iv_set_si(&t3, 24); iv_div(&t1, &t1, &t3);
        iv_add(&t3, &t2, &one); iv_sub(&rlo, &t2, &one); iv_div(&t3, &t3, &rlo); iv_log(&t3, &t3);
        iv_set_si(&rlo, 16); iv_div(&t3, &t3, &rlo); iv_add(&t1, &t1, &t3);
        iv_sqr(&t2, &a); iv_mul(&dev, &t2, &t1);

        iv_mul(&t1, &two, &r_wlo); iv_div(&C_ax, &five, &t1);
        iv_mul(&alpha4pi, &four, &pi);

        iv_t s0, s1, s2, c192, dR4, dR5;
        iv_init(&s0); iv_init(&s1); iv_init(&s2); iv_init(&c192); iv_init(&dR4); iv_init(&dR5);
        iv_set_si(&s0, 0); iv_set_si(&s1, 1); iv_set_si(&s2, 1);
        iv_set_frac_si(&c192, 192, 100);
        iv_sub(&dR4, &R4, &r_whi); iv_sub(&dR5, &R5, &r_whi);

        for (int n2 = 1; n2 <= 5292; n2++) {
            if (cnt3[n2] == 0) continue;
            iv_t k2, th, ex, p4, p5, cm;
            iv_init(&k2); iv_init(&th); iv_init(&ex); iv_init(&p4); iv_init(&p5); iv_init(&cm);
            iv_set_si(&cm, cnt3[n2]);
            iv_sqr(&k2, &alpha4pi); iv_set_si(&t1, n2); iv_mul(&k2, &k2, &t1);
            iv_sqr(&t1, &C_ax); iv_add(&t1, &t1, &k2); iv_sqrt(&t1, &t1); iv_add(&t1, &t1, &C_ax);
            iv_div(&th, &k2, &t1);
            iv_div(&t1, &one, &k2); iv_add(&t1, &t1, &dev); iv_sqr(&t1, &t1);
            iv_mul(&t2, &two, &th); iv_mul(&t2, &t2, &dR4); iv_neg(&t2, &t2); iv_exp(&t2, &t2);
            iv_mul(&ex, &t1, &t2); iv_mul(&ex, &cm, &ex); iv_add(&s0, &s0, &ex);
            iv_sqrt(&t1, &k2); iv_mul(&t1, &two, &t1); iv_div(&t1, &t1, &c192);
            iv_mul(&t2, &t1, &dR4); iv_neg(&t2, &t2); iv_exp(&t2, &t2); iv_mul(&p4, &four, &t2);
            iv_mul(&p4, &cm, &p4); iv_add(&s1, &s1, &p4);
            iv_mul(&t2, &t1, &dR5); iv_neg(&t2, &t2); iv_exp(&t2, &t2); iv_mul(&p5, &four, &t2);
            iv_mul(&p5, &cm, &p5); iv_add(&s2, &s2, &p5);
            iv_clear(&k2); iv_clear(&th); iv_clear(&ex); iv_clear(&p4); iv_clear(&p5); iv_clear(&cm);
        }
        {
            long m = 43, n2 = m * m;
            iv_t k2, th, slope, one0, one1, one2, r0, r1, r2, sh_cnt;
            iv_init(&k2); iv_init(&th); iv_init(&slope);
            iv_init(&one0); iv_init(&one1); iv_init(&one2);
            iv_init(&r0); iv_init(&r1); iv_init(&r2); iv_init(&sh_cnt);
            iv_set_si(&sh_cnt, 24 * m * m + 2);
            iv_sqr(&k2, &alpha4pi); iv_set_si(&t1, n2); iv_mul(&k2, &k2, &t1);
            iv_sqr(&t1, &C_ax); iv_add(&t1, &t1, &k2); iv_sqrt(&t1, &t1);
            iv_set_si(&t2, m); iv_sqr(&t3, &alpha4pi); iv_mul(&t3, &t3, &t2); iv_div(&slope, &t3, &t1);
            iv_add(&t1, &t1, &C_ax); iv_div(&th, &k2, &t1);

            iv_div(&t1, &one, &k2); iv_add(&t1, &t1, &dev); iv_sqr(&t1, &t1);
            iv_mul(&t2, &two, &th); iv_mul(&t2, &t2, &dR4); iv_neg(&t2, &t2); iv_exp(&t2, &t2);
            iv_mul(&one0, &t1, &t2);

            iv_sqrt(&t1, &k2); iv_mul(&t1, &two, &t1); iv_div(&t1, &t1, &c192);
            iv_mul(&t2, &t1, &dR4); iv_neg(&t2, &t2); iv_exp(&t2, &t2); iv_mul(&one1, &four, &t2);
            iv_mul(&t2, &t1, &dR5); iv_neg(&t2, &t2); iv_exp(&t2, &t2); iv_mul(&one2, &four, &t2);

            iv_set_frac_si(&rhi, m + 1, m); iv_sqr(&rhi, &rhi);
            iv_mul(&r0, &two, &slope); iv_mul(&r0, &r0, &dR4); iv_neg(&r0, &r0); iv_exp(&r0, &r0); iv_mul(&r0, &rhi, &r0);
            iv_mul(&r1, &two, &alpha4pi); iv_div(&r1, &r1, &c192);
            iv_mul(&r2, &r1, &dR5); iv_neg(&r2, &r2); iv_exp(&r2, &r2); iv_mul(&r2, &rhi, &r2);
            iv_mul(&r1, &r1, &dR4); iv_neg(&r1, &r1); iv_exp(&r1, &r1); iv_mul(&r1, &rhi, &r1);
            iv_require(mpfr_cmp_ui(r0.hi, 1) < 0 && mpfr_cmp_ui(r1.hi, 1) < 0 && mpfr_cmp_ui(r2.hi, 1) < 0, "orbit tail ratio < 1");

            iv_sub(&r0, &one, &r0); iv_mul(&t1, &sh_cnt, &one0); iv_div(&t1, &t1, &r0); iv_add(&s0, &s0, &t1);
            iv_sub(&r1, &one, &r1); iv_mul(&t1, &sh_cnt, &one1); iv_div(&t1, &t1, &r1); iv_add(&s1, &s1, &t1);
            iv_sub(&r2, &one, &r2); iv_mul(&t1, &sh_cnt, &one2); iv_div(&t1, &t1, &r2); iv_add(&s2, &s2, &t1);

            iv_clear(&k2); iv_clear(&th); iv_clear(&slope);
            iv_clear(&one0); iv_clear(&one1); iv_clear(&one2);
            iv_clear(&r0); iv_clear(&r1); iv_clear(&r2); iv_clear(&sh_cnt);
        }

        iv_t Q1c, Q2c, Q3c, P1c, P2c, P3c, V_b, hh;
        iv_init(&Q1c); iv_init(&Q2c); iv_init(&Q3c);
        iv_init(&P1c); iv_init(&P2c); iv_init(&P3c); iv_init(&V_b); iv_init(&hh);

        iv_pow_ui(&t1, &qlo, 8); iv_sqr(&t2, &pi); iv_mul(&t1, &t1, &t2);
        iv_set_si(&t2, 128); iv_mul(&t2, &t2, &s0); iv_div(&t1, &t2, &t1);
        iv_pow_ui(&t2, &R5, 4); iv_mul(&t2, &four, &t2); iv_div(&t2, &t1, &t2); iv_sqrt(&Q1c, &t2);
        iv_pow_ui(&t2, &R4, 4); iv_div(&t2, &one, &t2);
        iv_pow_ui(&t3, &R5, 4); iv_div(&t3, &one, &t3); iv_sub(&t2, &t2, &t3);
        iv_mul(&t2, &t1, &t2); iv_div(&t2, &t2, &four); iv_sqrt(&t2, &t2);
        iv_sub(&t3, &R5, &R4); iv_div(&Q2c, &t2, &t3);
        iv_pow_ui(&t1, &a, 4); iv_set_si(&t2, 16); iv_mul(&t1, &t2, &t1);
        iv_pow_ui(&t2, &R4, 6); iv_div(&V_b, &t1, &t2);
        iv_sqr(&t1, &t3); iv_mul(&t1, &V_b, &t1); iv_add(&t1, &one, &t1);
        iv_sqr(&t2, &Q2c); iv_mul(&t1, &t1, &t2);
        iv_sqr(&t2, &Q1c); iv_mul(&t2, &V_b, &t2); iv_add(&t1, &t1, &t2); iv_sqrt(&Q3c, &t1);

        s5_eval_H_poly(&t1, &r_wlo, &a);
        s5_eval_H_poly(&t2, &R4, &a);
        iv_mul(&hh, &t1, &t2);
        iv_div(&t1, &a, &R4); iv_pow_ui(&t1, &t1, 4); iv_sub(&F_eh, &one, &t1);
        iv_sqr(&t1, &R4); iv_div(&t1, &one, &t1);
        iv_sqr(&t2, &rb_cp); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
        iv_sqr(&t2, &pi); iv_mul(&t2, &two, &t2); iv_mul(&t2, &t2, &F_eh);
        iv_div(&rlo, &t1, &t2);

        iv_pow_ui(&t1, &R5, 4); iv_pow_ui(&t2, &R4, 4); iv_sub(&t1, &t1, &t2); iv_div(&t1, &t1, &four);
        iv_sqr(&t2, &pi); iv_mul(&t2, &eight, &t2); iv_mul(&t2, &t2, &s1); iv_mul(&t1, &t2, &t1);
        iv_sqrt(&t1, &t1); iv_mul(&t1, &t1, &hh); iv_mul(&t1, &t1, &rlo);
        iv_sub(&t2, &R5, &R4); iv_div(&P2c, &t1, &t2);

        iv_div(&t1, &rb_cp, &R5); iv_log(&t1, &t1);
        iv_div(&t2, &R5, &rb_cp); iv_sqr(&t2, &t2); iv_sub(&t3, &one, &t2); iv_sub(&t1, &t1, &t3);
        iv_sqr(&t2, &t2); iv_sub(&t3, &one, &t2); iv_div(&t3, &t3, &four); iv_add(&t1, &t1, &t3);
        iv_sqr(&t2, &pi); iv_mul(&t2, &eight, &t2); iv_mul(&t2, &t2, &s2); iv_mul(&t1, &t2, &t1);
        iv_sqrt(&t1, &t1); iv_mul(&t1, &t1, &hh);
        iv_sqr(&t2, &pi); iv_mul(&t2, &two, &t2); iv_mul(&t2, &t2, &F_eh);
        iv_div(&P1c, &t1, &t2);

        iv_sub(&t3, &R5, &R4); iv_sqr(&t1, &t3); iv_mul(&t1, &V_b, &t1); iv_add(&t1, &one, &t1);
        iv_sqr(&t2, &P2c); iv_mul(&t1, &t1, &t2);
        iv_sqr(&t2, &P1c); iv_mul(&t2, &V_b, &t2); iv_add(&t1, &t1, &t2); iv_sqrt(&P3c, &t1);

        iv_t ex_c0, ex_c1, pp_c0, pp_c1, u5_fac;
        iv_init(&ex_c0); iv_init(&ex_c1); iv_init(&pp_c0); iv_init(&pp_c1); iv_init(&u5_fac);
        iv_mul(&t1, &two, &ctx->c_home); iv_mul(&t1, &t1, &gam_home); iv_add(&t1, &one, &t1);
        iv_sqr(&t2, &k_home); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &ctx->j2_0125);
        iv_mul(&t2, &five, &sq3); iv_mul(&t2, &t2, &p_home); iv_mul(&u5_fac, &t2, &t1);

        iv_mul(&t1, &v_home, &ctx->c_home); iv_mul(&t1, &t1, &L_home); iv_mul(&ex_c0, &t1, &Q2c);
        iv_mul(&t1, &ctx->j_home, &Q1c); iv_mul(&t2, &ctx->c_home, &Q3c); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &g_home, &sq3); iv_mul(&t2, &t2, &p_home); iv_mul(&t2, &t2, &L_home);
        iv_mul(&t1, &t2, &t1); iv_add(&ex_c0, &ex_c0, &t1);
        iv_mul(&t1, &five, &sq3); iv_mul(&t1, &t1, &p_home); iv_mul(&t1, &t1, &ctx->c_home);
        iv_mul(&t1, &t1, &Lg_home); iv_mul(&t1, &t1, &Q2c); iv_add(&ex_c0, &ex_c0, &t1);
        iv_mul(&ex_c1, &u5_fac, &Q2c);

        iv_mul(&t1, &v_home, &ctx->c_home); iv_mul(&t1, &t1, &L_home); iv_mul(&pp_c0, &t1, &P2c);
        iv_mul(&t1, &ctx->j_home, &P1c); iv_mul(&t2, &ctx->c_home, &P3c); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &g_home, &sq3); iv_mul(&t2, &t2, &p_home); iv_mul(&t2, &t2, &L_home);
        iv_mul(&t1, &t2, &t1); iv_add(&pp_c0, &pp_c0, &t1);
        iv_mul(&t1, &five, &sq3); iv_mul(&t1, &t1, &p_home); iv_mul(&t1, &t1, &ctx->c_home);
        iv_mul(&t1, &t1, &Lg_home); iv_mul(&t1, &t1, &P2c); iv_add(&pp_c0, &pp_c0, &t1);
        iv_mul(&pp_c1, &u5_fac, &P2c);

        iv_t ax_s0, cp_s0, ax_A, cp_A, k9, k2h;
        iv_init(&ax_s0); iv_init(&cp_s0); iv_init(&ax_A); iv_init(&cp_A); iv_init(&k9); iv_init(&k2h);
        iv_pow_ui(&k9, &k_home, 9); iv_sqr(&k2h, &k_home);
        iv_div(&t1, &a, &rb_ax); iv_pow_ui(&t1, &t1, 4); iv_sub(&F_eh, &one, &t1);
        iv_div(&t1, &rb_ax, &a); iv_log(&t1, &t1); iv_mul(&t1, &four, &t1); iv_div(&t1, &t1, &F_eh);
        iv_sub(&t1, &t1, &one); iv_pow_ui(&t2, &qlo, 4); iv_div(&t1, &t1, &t2);
        iv_add(&t1, &one, &t1); iv_mul(&t1, &M_heat, &t1); iv_mul(&ax_s0, &k9, &t1);
        iv_add(&ax_s0, &ax_s0, &ex_c0);

        iv_div(&t1, &r_whi, &rb_ax); iv_sqr(&t1, &t1);
        iv_set_si(&t3, 24); iv_mul(&t3, &t3, &M_heat);
        iv_sqr(&rlo, &rb_ax); iv_mul(&t2, &t2, &rlo); iv_div(&t3, &t3, &t2);
        iv_add(&t1, &t1, &t3); iv_mul(&ax_A, &k2h, &t1);

        s5_eval_H_poly(&t1, &r_wlo, &a);
        s5_eval_H_poly(&t2, &a, &a);
        iv_sqr(&t3, &rb_cp); iv_sqr(&rlo, &r_wlo); iv_sub(&t3, &t3, &rlo); iv_div(&t3, &t3, &eight);
        iv_mul(&t2, &t1, &t2); iv_mul(&t2, &t2, &t3); iv_mul(&cp_s0, &k9, &t2);
        iv_add(&cp_s0, &cp_s0, &pp_c0);

        s5_eval_H_poly(&t2, &rb_cp, &a); iv_div(&t1, &t1, &t2);
        iv_mul(&cp_A, &t1, &k2h);

        iv_hypot(&orb_c0[w], &ax_s0, &cp_s0);
        iv_hypot(&orb_cA[w], &ax_A,  &cp_A);
        iv_hypot(&orb_cU[w], &ex_c1, &pp_c1);

        iv_clear(&ax_s0); iv_clear(&cp_s0); iv_clear(&ax_A); iv_clear(&cp_A); iv_clear(&k9); iv_clear(&k2h);
        iv_clear(&ex_c0); iv_clear(&ex_c1); iv_clear(&pp_c0); iv_clear(&pp_c1); iv_clear(&u5_fac);
        iv_clear(&Q1c); iv_clear(&Q2c); iv_clear(&Q3c);
        iv_clear(&P1c); iv_clear(&P2c); iv_clear(&P3c); iv_clear(&V_b); iv_clear(&hh);
        iv_clear(&s0); iv_clear(&s1); iv_clear(&s2); iv_clear(&c192); iv_clear(&dR4); iv_clear(&dR5);
        iv_clear(&qlo); iv_clear(&qhi); iv_clear(&r_wlo); iv_clear(&r_whi);
        iv_clear(&dev); iv_clear(&C_ax); iv_clear(&alpha4pi);
        iv_clear(&R4); iv_clear(&R5); iv_clear(&rb_ax); iv_clear(&rb_cp);
    }
    free(cnt3);

    /* 2. Radial Kato barriers on [0.01, 0.125] & linear feedback closure for U_005, B_001, U_orb, U_045 */
    iv_t ri, rs, r5, rb, C_ann, hmin, aa_err, bb_err, pot_ext, hmargin, src_floor, core_B_mar, out_B_mar;
    iv_init(&ri); iv_init(&rs); iv_init(&r5); iv_init(&rb); iv_init(&C_ann); iv_init(&hmin);
    iv_init(&aa_err); iv_init(&bb_err); iv_init(&pot_ext);
    iv_init(&hmargin); iv_init(&src_floor); iv_init(&core_B_mar); iv_init(&out_B_mar);

    iv_set_frac_si(&ri, 1, 100); iv_set_frac_si(&rs, 1, 25);
    iv_set_frac_si(&r5, 1, 20);  iv_set_frac_si(&rb, 1, 8);
    iv_set_frac_si(&C_ann, 81, 40);
    iv_div(&t1, &a, &ri); iv_pow_ui(&t1, &t1, 4); iv_mul(&t1, &C_ann, &t1);
    iv_sqr(&t2, &rb); iv_div(&t2, &t2, &two); iv_add(&t1, &t1, &t2); iv_sub(&hmin, &one, &t1);

    iv_pow_ui(&t1, &k_home, 7); iv_mul(&aa_err, &sq2, &t1); iv_mul(&aa_err, &aa_err, &ctx->c_home);
    iv_pow_ui(&t1, &k_home, 9); iv_mul(&t1, &t1, &sq7); iv_mul(&t1, &t1, &three);
    iv_div(&t1, &t1, &sq2); iv_mul(&bb_err, &t1, &ctx->j_home);
    iv_set_frac_si(&t1, 5, 2); iv_sqrt(&t1, &t1); iv_mul(&t1, &t1, &ctx->rm_ext_all);
    iv_div(&t2, &ctx->tau2_ext_all, &three); iv_add(&pot_ext, &t1, &t2);

    iv_div(&t1, &a, &r5); iv_pow_ui(&x_eh, &t1, 4);
    iv_mul(&t1, &four, &C_ann); iv_mul(&t1, &t1, &x_eh); iv_div(&t1, &t1, &r5); iv_add(&t1, &t1, &rb);
    iv_set_si(&t2, 20); iv_mul(&t2, &t2, &C_ann); iv_mul(&t2, &t2, &x_eh);
    iv_sqr(&t3, &r5); iv_div(&t2, &t2, &t3); iv_add(&t2, &t2, &one);
    iv_mul(&t3, &three, &t1); iv_div(&t3, &t3, &r5); iv_add(&t3, &t2, &t3); iv_mul(&t3, &aa_err, &t3);
    iv_mul(&rlo, &bb_err, &t1); iv_add(&t3, &t3, &rlo);
    iv_add(&t3, &t3, &pot_ext); iv_sub(&hmargin, &four, &t3);
    iv_require(mpfr_sgn(hmargin.lo) > 0 && mpfr_sgn(hmin.lo) > 0, "annulus w(R) barrier margin > 0");

    iv_mul(&t1, &two, &rb);
    iv_mul(&t2, &three, &t1); iv_div(&t2, &t2, &r5); iv_add(&t2, &two, &t2); iv_mul(&t2, &aa_err, &t2);
    iv_mul(&t3, &bb_err, &t1); iv_add(&t2, &t2, &t3);
    iv_sub(&t2, &eight, &t2); iv_mul(&t2, &hmin, &t2);
    iv_sqr(&t3, &rb); iv_mul(&t3, &four, &t3); iv_sqr(&rlo, &k_home); iv_mul(&t3, &t3, &rlo);
    iv_sub(&src_floor, &t2, &t3);
    iv_require(mpfr_cmp_ui(src_floor.lo, 7) > 0, "annulus source_floor > 7 on [0.01, 0.125]");

    iv_t Brs, Br5, Br045, c200, c1600, c1_trans, den_trans;
    iv_init(&Brs); iv_init(&Br5); iv_init(&Br045); iv_init(&c200); iv_init(&c1600);
    iv_init(&c1_trans); iv_init(&den_trans);
    iv_set_si(&c200, 200); iv_set_si(&c1600, 1600);

    iv_sqr(&t1, &rs); iv_div(&t1, &one, &t1); iv_sqr(&t2, &rb); iv_div(&t3, &one, &t2);
    iv_sub(&t1, &t1, &t3); iv_sqr(&rlo, &rs); iv_sub(&rlo, &t2, &rlo); iv_mul(&rlo, &c200, &rlo);
    iv_add(&Brs, &t1, &rlo);
    iv_sqr(&t1, &r5); iv_div(&t1, &one, &t1);
    iv_sub(&t1, &t1, &t3); iv_sqr(&rlo, &r5); iv_sub(&rlo, &t2, &rlo); iv_mul(&rlo, &c200, &rlo);
    iv_add(&Br5, &t1, &rlo);
    iv_sqr(&t1, &pad->r045); iv_div(&t1, &one, &t1);
    iv_sub(&t1, &t1, &t3); iv_sqr(&rlo, &pad->r045); iv_sub(&rlo, &t2, &rlo); iv_mul(&rlo, &c200, &rlo);
    iv_add(&Br045, &t1, &rlo);

    iv_pow_ui(&t1, &a, 4); iv_set_si(&t2, 16); iv_mul(&t1, &t2, &t1);
    iv_pow_ui(&t2, &rs, 6); iv_div(&t1, &t1, &t2); iv_mul(&t1, &t1, &Brs);
    iv_sub(&core_B_mar, &c1600, &t1);
    iv_pow_ui(&t1, &r5, 3); iv_div(&t1, &two, &t1); iv_set_si(&t2, 400); iv_mul(&t3, &t2, &rb); iv_add(&t1, &t1, &t3);
    iv_pow_ui(&t3, &r5, 4); iv_div(&t3, &six, &t3); iv_add(&t2, &t3, &t2);
    iv_mul(&t3, &three, &t1); iv_div(&t3, &t3, &r5); iv_add(&t3, &t2, &t3); iv_mul(&t3, &aa_err, &t3);
    iv_mul(&rlo, &bb_err, &t1); iv_add(&t3, &t3, &rlo);
    iv_mul(&rlo, &pot_ext, &Br5); iv_add(&t3, &t3, &rlo);
    iv_sub(&out_B_mar, &c1600, &t3);
    iv_require(mpfr_sgn(core_B_mar.lo) > 0 && mpfr_sgn(out_B_mar.lo) > 0, "outer radial barrier B(R) margins > 0");

    iv_t f0_ri, f0_rs, f0_r5;
    iv_init(&f0_ri); iv_init(&f0_rs); iv_init(&f0_r5);
    iv_div(&t1, &a, &ri); iv_pow_ui(&t1, &t1, 4); iv_div(&t1, &t1, &two); iv_sub(&t1, &one, &t1);
    iv_sqr(&t2, &ri); iv_div(&f0_ri, &t1, &t2);
    iv_div(&t1, &a, &rs); iv_pow_ui(&t1, &t1, 4); iv_div(&t1, &t1, &two); iv_sub(&t1, &one, &t1);
    iv_sqr(&t2, &rs); iv_div(&f0_rs, &t1, &t2);
    iv_div(&t1, &a, &r5); iv_pow_ui(&t1, &t1, 4); iv_div(&t1, &t1, &two); iv_sub(&t1, &one, &t1);
    iv_sqr(&t2, &r5); iv_div(&f0_r5, &t1, &t2);
    iv_sub(&t1, &f0_rs, &f0_r5); iv_sub(&t2, &f0_ri, &f0_r5); iv_div(&c1_trans, &t1, &t2);
    iv_set_frac_si(&t1, 47, 3600); iv_add(&c1_trans, &c1_trans, &t1);
    iv_clear(&f0_ri); iv_clear(&f0_rs); iv_clear(&f0_r5);

    iv_div(&t1, &a, &rs); iv_pow_ui(&t1, &t1, 4); iv_mul(&t1, &C_ann, &t1); iv_sub(&t1, &one, &t1);
    iv_div(&t2, &a, &r5); iv_pow_ui(&t2, &t2, 4); iv_mul(&t2, &C_ann, &t2); iv_sub(&t2, &one, &t2);
    iv_div(&t1, &t1, &t2); iv_mul(&t1, &t1, &Br5); iv_div(&t1, &t1, &Brs);
    iv_sub(&den_trans, &one, &t1);
    iv_require(mpfr_sgn(den_trans.lo) > 0, "annulus feedback denominator > 0");

    iv_t w_rb, base_005, gain_005, gain_045, gam_0, gam_A, den_au;
    iv_init(&w_rb); iv_init(&base_005); iv_init(&gain_005);
    iv_init(&gain_045); iv_init(&gam_0); iv_init(&gam_A); iv_init(&den_au);
    iv_div(&t1, &a, &rb); iv_pow_ui(&t1, &t1, 4); iv_mul(&t1, &C_ann, &t1);
    iv_sqr(&t2, &rb); iv_div(&t2, &t2, &two); iv_add(&t1, &t1, &t2); iv_sub(&w_rb, &one, &t1);
    iv_require(mpfr_sgn(w_rb.lo) > 0 && mpfr_cmp_ui(w_rb.hi, 1) < 0, "0 < w(rb) < 1");

    /* Solve 2x2 coupled linear inequality for (A_0125, U_045) using U_005 <= U_045:
     *   (1 - gain_045*orb_cU[2])*U_045 <= ((rb^2 - r045^2)/7 + gain_045*orb_c0[2]) + (1/w_rb + gain_045*orb_cA[2])*A_0125
     *   => U_045 <= gam_0 + gam_A * A_0125, and A_0125 <= a0125_const + a0125_u045_coef * U_045! */
    iv_div(&t1, &Br045, &Brs); iv_mul(&t1, &t1, &c1_trans); iv_div(&gain_045, &t1, &den_trans);
    iv_mul(&t1, &gain_045, &orb_cU[2]); iv_sub(&t1, &one, &t1);
    iv_require(mpfr_sgn(t1.lo) > 0, "annulus-045 collar coupling < 1");

    iv_sqr(&t2, &rb); iv_sqr(&t3, &pad->r045); iv_sub(&t2, &t2, &t3); iv_div(&t2, &t2, &seven);
    iv_mul(&t3, &gain_045, &orb_c0[2]); iv_add(&t2, &t2, &t3);
    iv_div(&gam_0, &t2, &t1);

    iv_div(&t2, &one, &w_rb);
    iv_mul(&t3, &gain_045, &orb_cA[2]); iv_add(&t2, &t2, &t3);
    iv_div(&gam_A, &t2, &t1);

    iv_mul(&t1, &pad->a0125_u045_coef, &gam_A); iv_sub(&den_au, &one, &t1);
    iv_require(mpfr_sgn(den_au.lo) > 0, "coupled (A_0125, U_045) determinant > 0");
    iv_mul(&t1, &pad->a0125_u045_coef, &gam_0); iv_add(&t1, &pad->a0125_const, &t1);
    iv_div(&ctx->A_0125, &t1, &den_au);
    iv_up_point(&ctx->A_0125, &ctx->A_0125);

    /* Now evaluate tighter U_005, B_001, U_orb, and U_045 from certified A_0125! */
    iv_div(&base_005, &ctx->A_0125, &w_rb);
    iv_sqr(&t1, &rb); iv_sqr(&t2, &r5); iv_sub(&t1, &t1, &t2); iv_div(&t1, &t1, &seven);
    iv_add(&base_005, &base_005, &t1);
    iv_div(&t1, &Br5, &Brs); iv_mul(&t1, &t1, &c1_trans); iv_div(&gain_005, &t1, &den_trans);
    iv_mul(&t1, &gain_005, &orb_cU[2]); iv_sub(&t1, &one, &t1);
    iv_require(mpfr_sgn(t1.lo) > 0, "orbit-annulus coupling < 1");
    iv_mul(&t2, &orb_cA[2], &ctx->A_0125); iv_add(&t2, &orb_c0[2], &t2);
    iv_mul(&t2, &gain_005, &t2); iv_add(&t2, &base_005, &t2);
    iv_div(&ctx->U_005, &t2, &t1);
    iv_max_ab(&ctx->U_005, &ctx->U_005, &ctx->A_0125);
    iv_up_point(&ctx->U_005, &ctx->U_005);

    iv_mul(&t1, &orb_cA[2], &ctx->A_0125); iv_add(&t1, &orb_c0[2], &t1);
    iv_mul(&t2, &orb_cU[2], &ctx->U_005); iv_add(&ctx->B_001, &t1, &t2);
    iv_up_point(&ctx->B_001, &ctx->B_001);

    iv_set(&ctx->U_orb, &ctx->B_001);
    for (int w = 0; w < 2; w++) {
        iv_mul(&t1, &orb_cA[w], &ctx->A_0125); iv_add(&t1, &orb_c0[w], &t1);
        iv_mul(&t2, &orb_cU[w], &ctx->U_005); iv_add(&t1, &t1, &t2);
        iv_max_ab(&ctx->U_orb, &ctx->U_orb, &t1);
    }
    s5_eval_H_poly(&t1, &ri, &a);
    s5_eval_H_poly(&t2, &r5, &a);
    iv_max_ab(&t3, &ctx->U_005, &ctx->B_001); iv_div(&t3, &t3, &t2);
    s5_eval_H_poly(&t2, &a, &a);
    iv_sqr(&rlo, &r5); iv_sqr(&rhi, &ri); iv_sub(&rlo, &rlo, &rhi); iv_div(&rlo, &rlo, &eight);
    iv_mul(&t2, &t2, &rlo); iv_add(&t3, &t3, &t2); iv_mul(&t1, &t1, &t3);
    iv_max_ab(&ctx->U_orb, &ctx->U_orb, &t1);
    iv_up_point(&ctx->U_orb, &ctx->U_orb);

    iv_div(&t1, &ctx->A_0125, &w_rb);
    iv_sqr(&t2, &rb); iv_sqr(&t3, &pad->r045); iv_sub(&t2, &t2, &t3); iv_div(&t2, &t2, &seven);
    iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &gain_045, &ctx->B_001); iv_add(&t1, &t1, &t2);
    iv_max_ab(&ctx->U_045, &t1, &ctx->A_0125);
    iv_up_point(&ctx->U_045, &ctx->U_045);
    iv_clear(&gain_045); iv_clear(&gam_0); iv_clear(&gam_A); iv_clear(&den_au);

    /* 3. Padded-ball gradient |nabla u|_g on {R >= 0.05} and global torsion caps (Q_0, Q_1) */
    iv_t r_ball, t_pad, ub_pad, den_g, dx_g, tau_act;
    iv_init(&r_ball); iv_init(&t_pad); iv_init(&ub_pad); iv_init(&den_g); iv_init(&dx_g); iv_init(&tau_act);
    iv_set_frac_si(&r_ball, 3, 1250);
    iv_mul(&t1, &two, &pad->k_pad); iv_mul(&t1, &t1, &r_ball); iv_sub(&t1, &r5, &t1);
    iv_require(mpfr_cmp(t1.lo, pad->r045.hi) >= 0, "0.05 - 2*k*r_ball >= 0.045");

    iv_set_frac_si(&t_pad, 2, 3);
    iv_sqr(&t1, &pad->k_pad); iv_mul(&ub_pad, &t1, &ctx->U_045);
    iv_mul(&t1, &three, &pad->k_pad); iv_mul(&t1, &t1, &pad->B_pde);
    iv_set_si(&t2, 49); iv_mul(&t2, &t2, &pad->Lam_pde); iv_add(&t1, &t1, &t2); iv_div(&t1, &t1, &four);
    iv_mul(&t2, &two, &t_pad); iv_mul(&t2, &t2, &r_ball); iv_mul(&t2, &t2, &pad->k_pad);
    iv_sub(&t3, &one, &t_pad); iv_div(&t2, &t2, &t3); iv_mul(&t1, &t2, &t1);
    iv_sub(&den_g, &one, &t1);
    iv_require(mpfr_sgn(den_g.lo) > 0, "padded-ball gradient denominator > 0");

    iv_sqr(&t1, &pad->k_pad); iv_mul(&t2, &sq7, &t1); iv_mul(&t2, &t2, &ub_pad);
    iv_mul(&t3, &two, &t_pad); iv_mul(&t3, &t3, &r_ball); iv_div(&t2, &t2, &t3);
    iv_mul(&t3, &pad->C_pde, &ub_pad); iv_add(&t3, &t1, &t3);
    iv_mul(&rlo, &three, &t_pad); iv_mul(&rlo, &rlo, &r_ball); iv_div(&rlo, &rlo, &two);
    iv_mul(&t3, &rlo, &t3); iv_add(&t2, &t2, &t3); iv_div(&dx_g, &t2, &den_g);

    iv_mul(&t1, &two, &pad->G_pad); iv_mul(&t1, &t1, &ub_pad); iv_add(&t1, &dx_g, &t1);
    iv_pow_ui(&t2, &pad->k_pad, 3); iv_mul(&ctx->grad_u_005, &t2, &t1); iv_up_point(&ctx->grad_u_005, &ctx->grad_u_005);

    iv_sqrt(&tau_act, &ctx->tau2_ext_all);
    iv_mul(&ctx->Q0_max, &tau_act, &ctx->U_005); iv_up_point(&ctx->Q0_max, &ctx->Q0_max);
    iv_mul(&t1, &pad->dtau_p, &ctx->U_005);
    iv_mul(&t2, &tau_act, &ctx->grad_u_005);
    iv_add(&t1, &t1, &t2); iv_mul(&ctx->Q1_max, &ctx->k_ext_all, &t1); iv_up_point(&ctx->Q1_max, &ctx->Q1_max);

    iv_clear(&r_ball); iv_clear(&t_pad); iv_clear(&ub_pad); iv_clear(&den_g); iv_clear(&dx_g); iv_clear(&tau_act);
    iv_clear(&w_rb); iv_clear(&base_005); iv_clear(&gain_005);
    iv_clear(&Brs); iv_clear(&Br5); iv_clear(&Br045); iv_clear(&c200); iv_clear(&c1600);
    iv_clear(&c1_trans); iv_clear(&den_trans);
    iv_clear(&ri); iv_clear(&rs); iv_clear(&r5); iv_clear(&rb); iv_clear(&C_ann); iv_clear(&hmin);
    iv_clear(&aa_err); iv_clear(&bb_err); iv_clear(&pot_ext);
    iv_clear(&hmargin); iv_clear(&src_floor); iv_clear(&core_B_mar); iv_clear(&out_B_mar);
    for (int w = 0; w < 3; w++) { iv_clear(&orb_c0[w]); iv_clear(&orb_cA[w]); iv_clear(&orb_cU[w]); }
    iv_clear(&k_home); iv_clear(&p_home); iv_clear(&g_home); iv_clear(&v_home);
    iv_clear(&gam_home); iv_clear(&L_home); iv_clear(&Lg_home);
    iv_clear(&M_heat); iv_clear(&dt_h); iv_clear(&c32pi2); iv_clear(&c16pi2);
    iv_clear(&rlo); iv_clear(&rhi); iv_clear(&x_eh); iv_clear(&F_eh);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
    iv_clear(&a); iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four);
    iv_clear(&five); iv_clear(&six); iv_clear(&seven); iv_clear(&eight); iv_clear(&pi);
    iv_clear(&sq2); iv_clear(&sq3); iv_clear(&sq7);
}

static inline void s5_certify_primitive_and_scalar(s5_ctx_t *ctx) {
    s5_pde_pad_t pad;
    s5_pde_pad_init(&pad);
    s5_certify_collar_and_A0125(ctx, &pad);
    s5_certify_orbit_annulus_and_q(ctx, &pad);
    s5_pde_pad_clear(&pad);
}

#endif /* G2_A300_STEP05_ORBIT_ANNULUS_H */
