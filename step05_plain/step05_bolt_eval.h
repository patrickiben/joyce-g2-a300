/*
 * Clean-Room Outward-Rounded MPFR-192 Step 5 Nonbulk Principal, Signed Excision, & 97-Cell Bolt Evaluator (a = 1/300).
 *
 * Certifies 100% from scratch (ZERO archived inputs):
 *   1. met_nonbulk_Mc and met_contact_T with torus shell cutoff N = 150, J = 86 (DEGREE_ONE / PRINCIPAL),
 *   2. ex_P over 12 signed excision panels on [19/4800, 1/240] (EXCISION_FACE),
 *   3. 97 contiguous bolt cell quadruples on w in [1, 49/25] with w_b = 144, C_Z = S_part / 2,
 *   4. s5_eval_bolt_point: evaluates P_bolt(P_K, T_face) across all 97 cells.
 */

#ifndef G2_A300_STEP05_BOLT_EVAL_H
#define G2_A300_STEP05_BOLT_EVAL_H

#include "step05_axial_pre.h"

static inline void s5_precompute_axial_and_97cells(
    const s5_ctx_t *ctx, const s5_face_pre_t *fp, s5_bolt_pre_t *bp
) {
    s5_precompute_axial_bulk(ctx, fp, bp);

    iv_t a, b, r_max, lo_c, hi_c, F_b, one, two, three, four, six, seven, eight, pi;
    iv_t sq2, sq3, sq5, sq7, L_tor, common, prim, t1, t2, t3;
    iv_init(&a); iv_init(&b); iv_init(&r_max); iv_init(&lo_c); iv_init(&hi_c); iv_init(&F_b);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four);
    iv_init(&six); iv_init(&seven); iv_init(&eight); iv_init(&pi);
    iv_init(&sq2); iv_init(&sq3); iv_init(&sq5); iv_init(&sq7);
    iv_init(&L_tor); iv_init(&common); iv_init(&prim); iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&a, 1, 300); iv_set_frac_si(&b, 1, 25); iv_set_frac_si(&r_max, 7, 1500);
    iv_set_frac_si(&lo_c, 19, 4800); iv_set_frac_si(&hi_c, 1, 240);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&six, 6); iv_set_si(&seven, 7); iv_set_si(&eight, 8);
    iv_pi(&pi);
    iv_sqrt(&sq2, &two); iv_sqrt(&sq3, &three);
    iv_set_si(&t1, 5); iv_sqrt(&sq5, &t1);
    iv_sqrt(&sq7, &seven);

    iv_div(&t1, &a, &b); iv_pow_ui(&t1, &t1, 4); iv_sub(&F_b, &one, &t1);
    iv_sqr(&L_tor, &pi); iv_set_si(&t1, 16); iv_mul(&L_tor, &t1, &L_tor);
    iv_mul(&t1, &two, &sq2); iv_mul(&t2, &b, &F_b); iv_div(&common, &t1, &t2);
    iv_mul(&prim, &two, &bp->Tg_torus);

    /* 1. met_nonbulk_Mc and met_contact_T (degree_one.py + principal.py at N = 150, J = 86) */
    {
        enum { N_NB = 150, MAX_I = 22500, J_NB = 86 };
        long *cnt_nb = (long *)calloc(MAX_I + 1, sizeof(long));
        long *nxt_nb = (long *)calloc(MAX_I + 1, sizeof(long));
        iv_require(cnt_nb != NULL && nxt_nb != NULL, "alloc nonbulk torus counts");
        cnt_nb[0] = 1;
        for (int d = 0; d < 3; d++) {
            memset(nxt_nb, 0, (MAX_I + 1) * sizeof(long));
            for (int i = 0; i <= MAX_I; i++) {
                if (cnt_nb[i] == 0) continue;
                for (int k = 0; i + k * k <= MAX_I; k++)
                    nxt_nb[i + k * k] += ((k == 0) ? 1L : 2L) * cnt_nb[i];
            }
            memcpy(cnt_nb, nxt_nb, (MAX_I + 1) * sizeof(long));
        }

        iv_t c_v, F_cv, z_fac, c6, tail1, tail2, energyN, E0, ser1, w1, w2, eHaar_nb, per_l2;
        iv_init(&c_v); iv_init(&F_cv); iv_init(&z_fac); iv_init(&c6); iv_init(&tail1); iv_init(&tail2);
        iv_init(&energyN); iv_init(&E0); iv_init(&ser1); iv_init(&w1); iv_init(&w2);
        iv_init(&eHaar_nb); iv_init(&per_l2);

        iv_sqr(&t1, &r_max); iv_mul(&t1, &t1, &L_tor);
        iv_set_si(&t2, (long)(J_NB + 1) * (long)(J_NB + 1)); iv_mul(&t1, &t1, &t2);
        iv_require(mpfr_cmp_ui(t1.lo, 24) >= 0, "degree_one N=150 tail threshold >= 24 at a=1/300");

        iv_mul(&c_v, &two, &a);
        iv_div(&t1, &a, &c_v); iv_pow_ui(&t1, &t1, 4); iv_sub(&F_cv, &one, &t1);
        iv_sub(&t2, &b, &c_v); iv_sqr(&t2, &t2); iv_mul(&z_fac, &F_cv, &t2);

        iv_pow_ui(&t1, &z_fac, 6);
        mpz_t den_c6; mpz_init_set_ui(den_c6, 2048UL);
        mpz_mul_ui(den_c6, den_c6, 720UL); mpz_mul_ui(den_c6, den_c6, 40320UL);
        mpq_t qc6; mpq_init(qc6); mpq_set_ui(qc6, 1, 1); mpz_set(mpq_denref(qc6), den_c6);
        iv_set_q(&t2, qc6); iv_mul(&c6, &t1, &t2);
        mpq_clear(qc6); mpz_clear(den_c6);

        iv_sqr(&t1, &r_max); iv_set_si(&t2, 24); iv_mul(&t2, &t2, &c6); iv_div(&t1, &t1, &t2);
        iv_sqr(&t1, &t1); iv_set_si(&t2, 26); iv_mul(&t1, &t2, &t1);

        iv_set_si(&t2, J_NB); iv_pow_ui(&t3, &t2, 19); iv_set_si(&t2, 19); iv_mul(&t3, &t2, &t3);
        iv_pow_ui(&t2, &L_tor, 11); iv_mul(&t3, &t2, &t3); iv_div(&tail1, &t1, &t3);

        iv_set_si(&t2, J_NB); iv_pow_ui(&t3, &t2, 17); iv_set_si(&t2, 17); iv_mul(&t3, &t2, &t3);
        iv_pow_ui(&t2, &L_tor, 10); iv_mul(&t3, &t2, &t3); iv_div(&tail2, &t1, &t3);

        iv_pow_ui(&t1, &b, 4); iv_sqr(&t2, &pi); iv_mul(&t1, &t1, &t2); iv_div(&t1, &t1, &two);
        iv_set_frac_si(&t2, 1, 16); iv_div(&t1, &t2, &t1);
        iv_sqr(&t3, &b); iv_mul(&t3, &t3, &t2);
        iv_mul(&E0, &t3, &t1);
        iv_sub(&t1, &t1, &one); iv_mul(&energyN, &t3, &t1);

        iv_set_si(&ser1, 0); iv_set_si(&w1, 0); iv_set_si(&w2, 0);
        for (int i = 1; i <= MAX_I; i++) {
            if (cnt_nb[i] == 0) continue;
            iv_t lv, zv, den_s, term_d, num_m, m2_v, en_i, ci_v;
            iv_init(&lv); iv_init(&zv); iv_init(&den_s); iv_init(&term_d);
            iv_init(&num_m); iv_init(&m2_v); iv_init(&en_i); iv_init(&ci_v);

            iv_set_si(&ci_v, cnt_nb[i]);
            iv_set_si(&t1, i); iv_mul(&lv, &L_tor, &t1);
            iv_mul(&zv, &z_fac, &lv);
            iv_set_si(&den_s, 1); iv_set_si(&term_d, 1);
            for (int j = 1; j <= 6; j++) {
                iv_set_si(&t2, 4L * j * (j + 2));
                iv_mul(&term_d, &term_d, &zv); iv_div(&term_d, &term_d, &t2);
                iv_add(&den_s, &den_s, &term_d);
            }
            iv_sqr(&t2, &r_max); iv_mul(&t2, &t2, &lv); iv_set_si(&t3, 24); iv_div(&num_m, &t2, &t3);
            if (mpfr_cmp_ui(num_m.lo, 1) < 0) {
                if (mpfr_cmp_ui(num_m.hi, 1) <= 0) iv_set_si(&num_m, 1);
                else mpfr_set_si(num_m.lo, 1, MPFR_RNDD);
            }
            iv_div(&m2_v, &num_m, &den_s);
            if (mpfr_cmp_ui(m2_v.hi, 1) > 0) iv_set_si(&m2_v, 1);
            iv_sqr(&m2_v, &m2_v);

            iv_sqrt(&t2, &lv); iv_mul(&t2, &b, &t2);
            iv_mul(&t3, &two, &E0); iv_div(&t3, &t3, &t2);
            iv_min(&en_i, &energyN, &t3);

            iv_mul(&t1, &ci_v, &m2_v);
            iv_div(&t2, &t1, &lv); iv_add(&ser1, &ser1, &t2);
            iv_mul(&t3, &t2, &en_i); iv_add(&w1, &w1, &t3);
            iv_mul(&t3, &t1, &en_i); iv_add(&w2, &w2, &t3);

            iv_clear(&lv); iv_clear(&zv); iv_clear(&den_s); iv_clear(&term_d);
            iv_clear(&num_m); iv_clear(&m2_v); iv_clear(&en_i); iv_clear(&ci_v);
        }
        iv_add(&ser1, &ser1, &tail1);
        {
            iv_t en_J; iv_init(&en_J);
            iv_set_si(&t1, (long)(J_NB + 1) * (long)(J_NB + 1)); iv_mul(&t1, &L_tor, &t1);
            iv_sqrt(&t1, &t1); iv_mul(&t1, &b, &t1);
            iv_mul(&t2, &two, &E0); iv_div(&t2, &t2, &t1);
            iv_min(&en_J, &energyN, &t2);
            iv_mul(&t1, &en_J, &tail1); iv_add(&w1, &w1, &t1);
            iv_mul(&t1, &en_J, &tail2); iv_add(&w2, &w2, &t1);
            iv_clear(&en_J);
        }

        {
            iv_t sq18, S3, rho_p, near_l2, far_m, far_s, acc_s;
            iv_init(&sq18); iv_init(&S3); iv_init(&rho_p); iv_init(&near_l2);
            iv_init(&far_m); iv_init(&far_s); iv_init(&acc_s);
            iv_set_si(&t1, 18); iv_sqrt(&sq18, &t1);
            iv_sqr(&t1, &pi); iv_mul(&S3, &two, &t1);
            iv_set_frac_si(&rho_p, 1, 4);

            iv_pow_ui(&t1, &b, 6); iv_div(&t1, &one, &t1);
            iv_pow_ui(&t2, &rho_p, 6); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
            iv_sqr(&t2, &b); iv_mul(&t1, &t2, &t1); iv_set_si(&t2, 3); iv_mul(&t1, &t2, &t1);
            iv_div(&t1, &t1, &S3); iv_sqrt(&near_l2, &t1);

            iv_mul(&t1, &sq18, &b); iv_div(&far_m, &t1, &rho_p);
            iv_pow_ui(&t1, &rho_p, 5); iv_div(&acc_s, &one, &t1);
            for (int j = 1; j <= 6; j++) {
                long num_j = 64L * j * j * j + 16L * j;
                iv_set_frac_si(&t1, 2 * j - 1, 4); iv_pow_ui(&t1, &t1, 5);
                iv_set_si(&t2, num_j); iv_div(&t1, &t2, &t1);
                iv_add(&acc_s, &acc_s, &t1);
            }
            iv_set_frac_si(&t1, 13, 28); iv_pow_ui(&t1, &t1, 5); iv_mul(&t1, &six, &t1);
            iv_set_si(&t2, 80); iv_div(&t1, &t2, &t1); iv_add(&acc_s, &acc_s, &t1);
            iv_mul(&t1, &sq18, &b); iv_div(&t1, &t1, &S3); iv_mul(&far_s, &t1, &acc_s);

            iv_mul(&t1, &far_m, &far_s); iv_sqrt(&t1, &t1); iv_add(&t1, &near_l2, &t1);
            iv_div(&per_l2, &t1, &four);
            iv_clear(&sq18); iv_clear(&S3); iv_clear(&rho_p); iv_clear(&near_l2);
            iv_clear(&far_m); iv_clear(&far_s); iv_clear(&acc_s);
        }

        iv_set_si(&t1, 128); iv_sqrt(&eHaar_nb, &t1);
        iv_pow_ui(&t1, &ctx->k_guard, 13); iv_sqrt(&t1, &t1); iv_mul(&eHaar_nb, &eHaar_nb, &t1);
        iv_mul(&t1, &three, &ctx->lam); iv_div(&t1, &ctx->tau2_ext_all, &t1); iv_add(&t1, &one, &t1);
        iv_sqrt(&t1, &t1); iv_mul(&eHaar_nb, &eHaar_nb, &t1);
        iv_mul(&eHaar_nb, &eHaar_nb, &ctx->sqrt_q_plain_cell);

        iv_mul(&t1, &three, &w1); iv_sqrt(&t1, &t1); iv_mul(&t1, &common, &t1);
        iv_mul(&t1, &t1, &ctx->gmax_first_ext); iv_mul(&t1, &t1, &eHaar_nb);

        iv_mul(&t2, &three, &ser1); iv_sqrt(&t2, &t2); iv_mul(&t2, &t2, &per_l2);
        iv_mul(&t3, &six, &w2); iv_sqrt(&t3, &t3); iv_add(&t2, &t2, &t3);
        iv_mul(&t2, &common, &t2); iv_mul(&t2, &t2, &ctx->az_princ_ext); iv_mul(&t2, &t2, &eHaar_nb);
        iv_add(&bp->met_nonbulk_Mc, &t1, &t2);
        iv_up_point(&bp->met_nonbulk_Mc, &bp->met_nonbulk_Mc);

        iv_div(&t1, &a, &b); iv_pow_ui(&t1, &t1, 4);
        iv_mul(&t1, &t1, &bp->Tg_torus); iv_mul(&t1, &sq5, &t1);
        iv_mul(&bp->met_contact_T, &common, &t1);
        iv_up_point(&bp->met_contact_T, &bp->met_contact_T);

        free(cnt_nb); free(nxt_nb);
        iv_clear(&c_v); iv_clear(&F_cv); iv_clear(&z_fac); iv_clear(&c6); iv_clear(&tail1); iv_clear(&tail2);
        iv_clear(&energyN); iv_clear(&E0); iv_clear(&ser1); iv_clear(&w1); iv_clear(&w2);
        iv_clear(&eHaar_nb); iv_clear(&per_l2);
    }

    /* 2. ex_P (excision_face.py over 12 signed panels on [19/4800, 1/240]) */
    {
        long C4[49], C3[49];
        s5_build_sos_counts48(C4, C3);
        int i3[35], p3 = 0;
        for (int m = 0; m < 128; m++) if (s5_popcnt7(m) == 3) i3[p3++] = m;
        iv_require(p3 == 35, "35 three-form masks");

        iv_t src, rem, tpart, mass, pi2, sB, best_ef;
        iv_init(&src); iv_init(&rem); iv_init(&tpart); iv_init(&mass);
        iv_init(&pi2); iv_init(&sB); iv_init(&best_ef);
        iv_set_si(&src, 0); iv_set_si(&rem, 0); iv_set_si(&tpart, 0); iv_set_si(&mass, 0);
        iv_sqr(&pi2, &pi); iv_div(&sB, &one, &F_b);

        mpq_t lq_base, hq_base, dq_step, lq, uq;
        mpq_init(lq_base); mpq_init(hq_base); mpq_init(dq_step); mpq_init(lq); mpq_init(uq);
        mpq_set_si(lq_base, 19, 4800); mpq_set_si(hq_base, 1, 240);
        mpq_sub(dq_step, hq_base, lq_base);
        mpq_set_si(lq, 1, 12); mpq_mul(dq_step, dq_step, lq);

        for (int j = 0; j < 12; j++) {
            mpq_set_si(lq, j, 1); mpq_mul(lq, lq, dq_step); mpq_add(lq, lq_base, lq);
            mpq_add(uq, lq, dq_step);
            iv_t L, U, vv, dens, c0p, c1p, ctp, c0m, c1m, ctm, g1, h1, FL, contr;
            iv_init(&L); iv_init(&U); iv_init(&vv); iv_init(&dens);
            iv_init(&c0p); iv_init(&c1p); iv_init(&ctp); iv_init(&c0m); iv_init(&c1m); iv_init(&ctm);
            iv_init(&g1); iv_init(&h1); iv_init(&FL); iv_init(&contr);

            iv_set_q(&L, lq); iv_set_q(&U, uq);
            iv_div(&vv, &U, &b);
            iv_pow_ui(&t1, &U, 4); iv_pow_ui(&t2, &L, 4); iv_sub(&t1, &t1, &t2);
            iv_mul(&t1, &pi2, &t1);
            iv_sub(&t2, &hi_c, &lo_c); iv_mul(&t2, &two, &t2); iv_div(&dens, &t1, &t2);

            s5_excision_panel_norms(&c0p, &c1p, &ctp,  1, &L, &U, &a, &b, i3);
            s5_excision_panel_norms(&c0m, &c1m, &ctm, -1, &L, &U, &a, &b, i3);
            iv_max_ab(&c0p, &c0p, &c0m);
            iv_max_ab(&c1p, &c1p, &c1m);
            iv_max_ab(&ctp, &ctp, &ctm);

            iv_pow_ui(&t1, &b, 3); iv_mul(&t1, &t1, &pi2); iv_mul(&t1, &eight, &t1);
            iv_div(&g1, &U, &t1);
            iv_sqr(&t1, &vv); iv_sub(&t1, &one, &t1);
            iv_pow_ui(&t2, &b, 4); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &pi2);
            iv_div(&h1, &vv, &t1);

            iv_div(&t1, &a, &L); iv_pow_ui(&t1, &t1, 4); iv_sub(&FL, &one, &t1);
            iv_add(&t2, &one, &sq2); iv_add(&t2, &t2, &t1); iv_div(&contr, &t2, &FL);

            iv_pow_ui(&t1, &b, 3); iv_mul(&t1, &t1, &pi2); iv_mul(&t1, &eight, &t1);
            iv_mul(&t2, &dens, &c0p); iv_div(&t2, &t2, &t1); iv_add(&src, &src, &t2);

            iv_mul(&t1, &b, &vv); iv_add(&t1, &t1, &U); iv_mul(&t1, &t1, &h1); iv_div(&t1, &t1, &two);
            iv_mul(&t1, &t1, &c1p); iv_mul(&t1, &dens, &t1); iv_add(&rem, &rem, &t1);

            iv_mul(&t1, &g1, &h1); iv_sqrt(&t1, &t1); iv_mul(&t1, &two, &t1); iv_div(&t1, &t1, &pi);
            iv_mul(&t1, &t1, &ctp); iv_mul(&t1, &dens, &t1); iv_add(&tpart, &tpart, &t1);

            iv_mul(&t1, &dens, &contr); iv_add(&mass, &mass, &t1);

            iv_clear(&L); iv_clear(&U); iv_clear(&vv); iv_clear(&dens);
            iv_clear(&c0p); iv_clear(&c1p); iv_clear(&ctp); iv_clear(&c0m); iv_clear(&c1m); iv_clear(&ctm);
            iv_clear(&g1); iv_clear(&h1); iv_clear(&FL); iv_clear(&contr);
        }
        mpq_clear(lq_base); mpq_clear(hq_base); mpq_clear(dq_step); mpq_clear(lq); mpq_clear(uq);

        const long ex_ts[7] = { 30, 40, 50, 60, 70, 85, 100 };
        for (int ti = 0; ti < 7; ti++) {
            iv_t Tv, r0_e, r1_e, lt_e, e_term, f_term, tot_t;
            iv_init(&Tv); iv_init(&r0_e); iv_init(&r1_e); iv_init(&lt_e);
            iv_init(&e_term); iv_init(&f_term); iv_init(&tot_t);
            iv_set_frac_si(&Tv, ex_ts[ti], 10000);

            s5_axial_remote_early(&r0_e, &r1_e, &Tv, &b, &hi_c, &pi);
            iv_mul(&e_term, &mass, &prim); iv_mul(&e_term, &e_term, &sq7);
            iv_mul(&e_term, &e_term, &sB); iv_mul(&e_term, &e_term, &r0_e);

            s5_axial_late(&lt_e, &Tv, 1, &b, &pi, C4, C3);
            iv_mul(&t1, &four, &pi); iv_div(&lt_e, &lt_e, &t1);
            iv_mul(&f_term, &three, &mass); iv_div(&f_term, &f_term, &eight);
            iv_mul(&f_term, &f_term, &common); iv_mul(&f_term, &f_term, &sq7);
            iv_mul(&f_term, &f_term, &sB); iv_mul(&f_term, &f_term, &lt_e);

            iv_add(&tot_t, &e_term, &f_term);
            if (ti == 0 || mpfr_less_p(tot_t.hi, best_ef.hi)) iv_set(&best_ef, &tot_t);
            iv_clear(&Tv); iv_clear(&r0_e); iv_clear(&r1_e); iv_clear(&lt_e);
            iv_clear(&e_term); iv_clear(&f_term); iv_clear(&tot_t);
        }

        iv_add(&t1, &src, &rem); iv_add(&t1, &t1, &tpart); iv_mul(&t1, &prim, &t1);
        iv_add(&bp->ex_P, &t1, &best_ef);
        iv_up_point(&bp->ex_P, &bp->ex_P);

        iv_clear(&src); iv_clear(&rem); iv_clear(&tpart); iv_clear(&mass);
        iv_clear(&pi2); iv_clear(&sB); iv_clear(&best_ef);
    }

    /* 3. Precompute 97 bolt cells on w in [1, 49/25] with w_b = 144, C_Z = S_part / 2, mid = 13/1200 */
    {
        mpq_t U_ev[13], V_ev[13], q4925, one_q;
        mpq_init(q4925); mpq_init(one_q);
        mpq_set_si(q4925, 49, 25); mpq_set_ui(one_q, 1, 1);
        for (int i = 0; i < 13; i++) {
            mpq_init(U_ev[i]); mpq_init(V_ev[i]);
            mpq_set_si(U_ev[i], S5_A_UNIV[i] * 103L, 1000000000UL); mpq_canonicalize(U_ev[i]);
            mpq_set_si(V_ev[i], S5_B_UNIV[13 + i] * 103L, 1000000000UL); mpq_canonicalize(V_ev[i]);
        }

        iv_t wb, H1_b, H2_b, Zb_b, vb_b, ang12, ang21, ang22, Fq_b, mid_iv, phi_x, phi_m, odd_iv, C_Z, q1225, q1414214;
        iv_init(&wb); iv_init(&H1_b); iv_init(&H2_b); iv_init(&Zb_b); iv_init(&vb_b);
        iv_init(&ang12); iv_init(&ang21); iv_init(&ang22); iv_init(&Fq_b);
        iv_init(&mid_iv); iv_init(&phi_x); iv_init(&phi_m); iv_init(&odd_iv);
        iv_init(&C_Z); iv_init(&q1225); iv_init(&q1414214);

        iv_set_si(&wb, 144);
        iv_sqr(&t1, &wb); iv_div(&t1, &one, &t1);
        iv_add(&H1_b, &one, &t1);
        iv_sub(&t2, &one, &t1); iv_mul(&t2, &two, &t2); iv_sqrt(&H2_b, &t2);
        s5_z_bef(&Zb_b, &wb); s5_v_bef(&vb_b, &wb);

        iv_mul(&t1, &three, &pi); iv_mul(&t2, &four, &sq2); iv_div(&ang12, &t1, &t2);
        iv_div(&ang21, &t1, &eight);
        iv_set_frac_si(&t1, 3, 2); iv_sqrt(&ang22, &t1);
        iv_sqrt(&t1, &pi); iv_add(&t1, &t1, &sq3); iv_add(&t1, &t1, &sq2);
        iv_mul(&t1, &two, &t1); iv_mul(&t2, &two, &sq2); iv_div(&Fq_b, &t1, &t2);

        iv_set_frac_si(&mid_iv, 13, 1200);
        iv_pow_ui(&t1, &r_max, 4); iv_pow_ui(&t2, &a, 4); iv_sub(&t1, &t1, &t2); iv_sqrt(&phi_x, &t1);
        iv_pow_ui(&t1, &mid_iv, 4); iv_sub(&t1, &t1, &t2); iv_sqrt(&phi_m, &t1);
        iv_div(&t1, &phi_x, &phi_m); iv_mul(&t1, &b, &t1); iv_add(&t1, &mid_iv, &t1);
        iv_mul(&odd_iv, &ang22, &Fq_b); iv_mul(&odd_iv, &odd_iv, &t1); iv_up_point(&odd_iv, &odd_iv);

        iv_div(&C_Z, &fp->S_part, &two); iv_up_point(&C_Z, &C_Z);
        iv_set_frac_si(&q1225, 1225, 1000);
        iv_set_frac_si(&q1414214, 1414214, 1000000);

        for (int b_idx = -1; b_idx < 96; b_idx++) {
            int ci = b_idx + 1;
            mpq_t lc, hc, wl, wr, num, den, capU, capV;
            mpq_init(lc); mpq_init(hc); mpq_init(wl); mpq_init(wr);
            mpq_init(num); mpq_init(den); mpq_init(capU); mpq_init(capV);

            if (b_idx < 0) { mpq_set_ui(lc, 0, 1); mpq_set_ui(hc, 0, 1); }
            else {
                mpq_set_si(lc, 571L * b_idx, 96000UL); mpq_canonicalize(lc);
                mpq_set_si(hc, 571L * (b_idx + 1), 96000UL); mpq_canonicalize(hc);
            }
            mpq_mul(num, lc, lc); mpq_add(den, one_q, num); mpq_sub(num, one_q, num); mpq_div(wl, den, num);
            mpq_mul(num, hc, hc); mpq_add(den, one_q, num); mpq_sub(num, one_q, num); mpq_div(wr, den, num);
            if (mpq_cmp(wr, q4925) > 0) mpq_set(wr, q4925);
            iv_require(mpq_cmp(wl, wr) <= 0, "bolt cell wl <= wr");

            s5_cap_b12(capU, U_ev, lc, hc);
            s5_cap_b12(capV, V_ev, lc, hc);

            iv_t w_lo, w_hi, w_iv, h1, zw, vw, t2_v, t1_v, alpha_v, be_v, bo_v, bebo_v, h2_r, capU_iv, capV_iv;
            iv_init(&w_lo); iv_init(&w_hi); iv_init(&w_iv); iv_init(&h1); iv_init(&zw); iv_init(&vw);
            iv_init(&t2_v); iv_init(&t1_v); iv_init(&alpha_v); iv_init(&be_v); iv_init(&bo_v);
            iv_init(&bebo_v); iv_init(&h2_r); iv_init(&capU_iv); iv_init(&capV_iv);

            iv_set_q(&w_lo, wl); iv_set_q(&w_hi, wr); iv_union(&w_iv, &w_lo, &w_hi);
            iv_set_q(&capU_iv, capU); iv_set_q(&capV_iv, capV);

            iv_sqr(&t1, &w_iv); iv_div(&t1, &one, &t1); iv_add(&h1, &one, &t1);
            s5_z_bef(&zw, &w_iv); s5_v_bef(&vw, &w_iv);
            iv_sub(&t1, &vw, &vb_b); iv_div(&t2_v, &t1, &Zb_b);
            iv_mul(&t1, &h1, &Zb_b); iv_div(&t1, &zw, &t1); iv_add(&t1_v, &t2_v, &t1);

            iv_div(&t1, &ang12, &H2_b);
            iv_mul(&t2, &ang12, &H1_b); iv_div(&t2, &t2, &H2_b);
            iv_set_frac_si(&t3, 3, 2); iv_sub(&t2, &t3, &t2); iv_mul(&t2, &t2, &t1_v);
            iv_add(&alpha_v, &t1, &t2);

            iv_div(&t1, &ang22, &H2_b);
            iv_mul(&t2, &ang22, &H1_b); iv_div(&t2, &t2, &H2_b);
            iv_sub(&t2, &ang21, &t2); iv_mul(&t2, &t2, &t2_v);
            iv_add(&be_v, &t1, &t2);

            iv_mul(&t1, &ang22, &w_iv); iv_mul(&t2, &wb, &H2_b); iv_div(&bo_v, &t1, &t2);
            iv_add(&bebo_v, &be_v, &bo_v);
            iv_require(mpfr_sgn(alpha_v.lo) > 0 && mpfr_sgn(be_v.lo) > 0, "bolt cell alpha & be > 0 at w_b = 144");

            iv_up_point(&alpha_v, &alpha_v);
            iv_up_point(&be_v, &be_v);
            iv_up_point(&bebo_v, &bebo_v);

            iv_sqr(&t1, &w_hi); iv_div(&t1, &one, &t1); iv_sub(&t1, &one, &t1);
            iv_mul(&t1, &two, &t1); iv_sqrt(&h2_r, &t1); iv_up_point(&h2_r, &h2_r);

            iv_sqr(&t1, &w_lo); iv_div(&t1, &one, &t1); iv_add(&t1, &one, &t1);
            iv_mul(&bp->cells[ci][0], &t1, &alpha_v);
            iv_mul(&bp->cells[ci][1], &bebo_v, &h2_r);

            iv_set_frac_si(&t1, 3, 2); iv_add(&t1, &bp->cells[ci][0], &t1); iv_add(&t1, &t1, &capU_iv);
            iv_mul(&bp->cells[ci][2], &C_Z, &t1);

            iv_mul(&t1, &h2_r, &be_v); iv_add(&t1, &t1, &q1225);
            iv_mul(&t2, &q1414214, &capV_iv); iv_add(&t1, &t1, &t2);
            iv_mul(&t1, &C_Z, &t1); iv_add(&bp->cells[ci][3], &t1, &odd_iv);

            for (int j = 0; j < 4; j++) iv_up_point(&bp->cells[ci][j], &bp->cells[ci][j]);

            iv_clear(&w_lo); iv_clear(&w_hi); iv_clear(&w_iv); iv_clear(&h1); iv_clear(&zw); iv_clear(&vw);
            iv_clear(&t2_v); iv_clear(&t1_v); iv_clear(&alpha_v); iv_clear(&be_v); iv_clear(&bo_v);
            iv_clear(&bebo_v); iv_clear(&h2_r); iv_clear(&capU_iv); iv_clear(&capV_iv);
            mpq_clear(lc); mpq_clear(hc); mpq_clear(wl); mpq_clear(wr);
            mpq_clear(num); mpq_clear(den); mpq_clear(capU); mpq_clear(capV);
        }

        for (int i = 0; i < 13; i++) { mpq_clear(U_ev[i]); mpq_clear(V_ev[i]); }
        mpq_clear(q4925); mpq_clear(one_q);
        iv_clear(&wb); iv_clear(&H1_b); iv_clear(&H2_b); iv_clear(&Zb_b); iv_clear(&vb_b);
        iv_clear(&ang12); iv_clear(&ang21); iv_clear(&ang22); iv_clear(&Fq_b);
        iv_clear(&mid_iv); iv_clear(&phi_x); iv_clear(&phi_m); iv_clear(&odd_iv);
        iv_clear(&C_Z); iv_clear(&q1225); iv_clear(&q1414214);
    }

    iv_clear(&a); iv_clear(&b); iv_clear(&r_max); iv_clear(&lo_c); iv_clear(&hi_c); iv_clear(&F_b);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four);
    iv_clear(&six); iv_clear(&seven); iv_clear(&eight); iv_clear(&pi);
    iv_clear(&sq2); iv_clear(&sq3); iv_clear(&sq5); iv_clear(&sq7);
    iv_clear(&L_tor); iv_clear(&common); iv_clear(&prim); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s5_eval_bolt_point(
    const s5_face_pre_t *fp, const s5_bolt_pre_t *bp,
    const iv_t *P_K, const iv_t *T_face,
    iv_t *P_bolt_out, iv_t *ax_out, int *worst_cell_out
) {
    iv_t ax, rank_v, pos_v, max_chg, c1, c2, chg, t1;
    iv_init(&ax); iv_init(&rank_v); iv_init(&pos_v); iv_init(&max_chg);
    iv_init(&c1); iv_init(&c2); iv_init(&chg); iv_init(&t1);

    iv_add(&ax, T_face, &bp->mu_radial);
    iv_add(&ax, &ax, &bp->volM);
    iv_add(&ax, &ax, &bp->volN);
    iv_add(&ax, &ax, &bp->ordin_Mc);
    iv_add(&ax, &ax, &bp->bolt_scalar);
    iv_add(&ax, &ax, &bp->met_nonbulk_Mc);
    iv_add(&t1, &bp->met_bulk_P, &bp->ex_P); iv_mul(&t1, &t1, P_K); iv_add(&ax, &ax, &t1);
    iv_mul(&t1, &bp->met_contact_T, T_face); iv_add(&ax, &ax, &t1);
    iv_set(ax_out, &ax);

    iv_add(&rank_v, T_face, &fp->S_part);
    iv_mul(&t1, &bp->pos_T, T_face); iv_add(&pos_v, &bp->pos_src, &t1);

    iv_set_si(&max_chg, 0);
    int worst = 0;
    for (int i = 0; i < 97; i++) {
        iv_mul(&c1, &bp->cells[i][0], T_face); iv_add(&c1, &c1, &bp->cells[i][2]); iv_add(&c1, &c1, &ax);
        iv_mul(&c2, &bp->cells[i][1], T_face); iv_add(&c2, &c2, &bp->cells[i][3]);
        iv_hypot(&chg, &c1, &c2);
        if (i == 0 || mpfr_greater_p(chg.hi, max_chg.hi)) {
            iv_set(&max_chg, &chg);
            worst = i;
        }
    }
    if (worst_cell_out) *worst_cell_out = worst;
    iv_add(&c2, &pos_v, &max_chg);
    iv_hypot(P_bolt_out, &rank_v, &c2);

    iv_clear(&ax); iv_clear(&rank_v); iv_clear(&pos_v); iv_clear(&max_chg);
    iv_clear(&c1); iv_clear(&c2); iv_clear(&chg); iv_clear(&t1);
}

#endif /* G2_A300_STEP05_BOLT_EVAL_H */
