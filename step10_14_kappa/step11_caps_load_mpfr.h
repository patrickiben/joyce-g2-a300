#ifndef G2_STEP11_CAPS_LOAD_MPFR_H
#define G2_STEP11_CAPS_LOAD_MPFR_H

#include "step11_rel_collar_mpfr.h"

static inline void s11_ctx_init_and_load(
    s11_ctx_t *ctx,
    const char *step06_json_path,
    const char *step10_json_path,
    const char *step02_jets_path,
    const char *collar_coeffs_path
) {
    s11_selfcheck_bessel();

    iv_init(&ctx->a); iv_init(&ctx->s_chord); iv_init(&ctx->pi_iv);
    iv_init(&ctx->S6); iv_init(&ctx->om7); iv_init(&ctx->V7);
    iv_init(&ctx->sq2); iv_init(&ctx->sq3); iv_init(&ctx->sq6);
    iv_init(&ctx->sq7); iv_init(&ctx->sq42); iv_init(&ctx->sq2646); iv_init(&ctx->g57);
    iv_init(&ctx->C3); iv_init(&ctx->C4a); iv_init(&ctx->C4b);
    iv_init(&ctx->d_4nn); iv_init(&ctx->d_i4); iv_init(&ctx->bochner_omega); iv_init(&ctx->g_flat);
    for (int i = 0; i < 25; i++) iv_init(&ctx->h_poly[i]);
    iv_init(&ctx->k_ext); iv_init(&ctx->k_far); iv_init(&ctx->gamma_ext);
    iv_init(&ctx->rm_336); iv_init(&ctx->tau2_336); iv_init(&ctx->tau2_all);
    iv_init(&ctx->tau_global); iv_init(&ctx->q_proj); iv_init(&ctx->p2_hess);
    iv_init(&ctx->vm_lt01); iv_init(&ctx->vm_all); iv_init(&ctx->vex);
    iv_init(&ctx->exrel_c0); iv_init(&ctx->exrel_c1);
    iv_init(&ctx->S0_rel); iv_init(&ctx->S1_rel);
    iv_init(&ctx->c_home); iv_init(&ctx->j_home);
    iv_init(&ctx->row_flat); iv_init(&ctx->row_X);

    iv_set_frac_si(&ctx->a, 1, 300);
    iv_set_frac_si(&ctx->s_chord, 1, 12000);
    iv_pi(&ctx->pi_iv);
    iv_t t1, t2; iv_init(&t1); iv_init(&t2);
    iv_pow_ui(&t1, &ctx->pi_iv, 3);
    iv_set_frac_si(&t2, 16, 15); iv_mul(&ctx->S6, &t2, &t1);
    iv_set_frac_si(&t2, 16, 105); iv_mul(&ctx->om7, &t2, &t1);
    iv_set_frac_si(&ctx->V7, 1, 128);
    iv_set_si(&t1, 2); iv_sqrt(&ctx->sq2, &t1);
    iv_set_si(&t1, 3); iv_sqrt(&ctx->sq3, &t1);
    iv_set_si(&t1, 6); iv_sqrt(&ctx->sq6, &t1);
    iv_set_si(&t1, 7); iv_sqrt(&ctx->sq7, &t1);
    iv_set_si(&t1, 42); iv_sqrt(&ctx->sq42, &t1);
    iv_set_si(&t1, 2646); iv_sqrt(&ctx->sq2646, &t1);
    iv_set_frac_si(&t1, 5, 7); iv_sqrt(&ctx->g57, &t1);

    /* Analytical row_flat = sqrt(5/7)*(7/32) + (1/(4*pi))*sqrt(V7/|B_{1/4}| - 1) */
    iv_set_frac_si(&t1, 1, 4); iv_pow_ui(&t1, &t1, 7); iv_mul(&t1, &ctx->om7, &t1);
    iv_div(&t1, &ctx->V7, &t1); iv_set_si(&t2, 1); iv_sub(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
    iv_set_si(&t2, 4); iv_mul(&t2, &t2, &ctx->pi_iv); iv_div(&t1, &t1, &t2);
    iv_set_frac_si(&t2, 7, 32); iv_mul(&t2, &ctx->g57, &t2);
    iv_add(&ctx->row_flat, &t2, &t1); iv_up_point(&ctx->row_flat, &ctx->row_flat);

    /* Analytical row_X = 27 * pi / 128 (unfolding T^3_{1/2} to R^3 + symmetric decreasing rearrangement) */
    iv_set_frac_si(&t2, 27, 128); iv_mul(&ctx->row_X, &t2, &ctx->pi_iv); iv_up_point(&ctx->row_X, &ctx->row_X);

    memset(ctx->R3_cnt, 0, sizeof(ctx->R3_cnt));
    for (int i = -51; i <= 51; i++) {
        for (int j = -51; j <= 51; j++) {
            for (int k = -51; k <= 51; k++) {
                int n = i * i + j * j + k * k;
                if (n < 2600) ctx->R3_cnt[n]++;
            }
        }
    }

    /* Load exact rational constants from step06_exact_a300.json and step10_exact_a300.json */
    char *j6 = s11_slurp_file(step06_json_path);
    char tok[256];
    s11_json_get_q_str(j6, "scale", tok, sizeof(tok));
    iv_require(strcmp(tok, "1/300") == 0, "step06 scale == 1/300");
    s11_json_get_q_str(j6, "G_FLAT_CAP_Q", tok, sizeof(tok));
    iv_set_str(&ctx->g_flat, tok);
    free(j6);

    char *j10 = s11_slurp_file(step10_json_path);
    s11_json_get_q_str(j10, "scale", tok, sizeof(tok));
    iv_require(strcmp(tok, "1/300") == 0, "step10 scale == 1/300");
    s11_json_get_q_str(j10, "C3_ALL_CAP_Q", tok, sizeof(tok));      iv_set_str(&ctx->C3, tok);
    s11_json_get_q_str(j10, "C4A_CAP_Q", tok, sizeof(tok));         iv_set_str(&ctx->C4a, tok);
    s11_json_get_q_str(j10, "C4B_ALL35_CAP_Q", tok, sizeof(tok));   iv_set_str(&ctx->C4b, tok);
    s11_json_get_q_str(j10, "D_4NN_M_I4_CAP_Q", tok, sizeof(tok));  iv_set_str(&ctx->d_4nn, tok);
    s11_json_get_q_str(j10, "D_I4_CAP_Q", tok, sizeof(tok));        iv_set_str(&ctx->d_i4, tok);
    s11_json_get_q_str(j10, "BOCHNER_OMEGA_Q", tok, sizeof(tok));   iv_set_str(&ctx->bochner_omega, tok);
    s11_json_get_q_array(j10, "h_poly_coeffs_q", ctx->h_poly, 25);
    free(j10);

    /* Load 602 certified JET rows from data/step02_jets_a300.dat */
    FILE *fp = fopen(step02_jets_path, "r");
    iv_require(fp != NULL, "open step02_jets_a300.dat");
    char key[64], s_vals[12][128];
    mpq_t k_far_q, tau2_all_q, outer1_d0_q;
    mpq_init(k_far_q); mpq_init(tau2_all_q); mpq_init(outer1_d0_q);
    int jet_idx = 0, n_jets_hdr = -1;
    while (fscanf(fp, "%63s", key) == 1) {
        if (strcmp(key, "A_SCALE") == 0) { iv_require(fscanf(fp, "%127s", tok) == 1 && strcmp(tok, "1/300") == 0, "A_SCALE"); }
        else if (strcmp(key, "B_CORE") == 0) { iv_require(fscanf(fp, "%127s", tok) == 1 && strcmp(tok, "1/20") == 0, "B_CORE"); }
        else if (strcmp(key, "K_EXT_ALL") == 0) { iv_require(fscanf(fp, "%127s", tok) == 1, key); iv_set_str(&ctx->k_ext, tok); }
        else if (strcmp(key, "K_FAR") == 0) { iv_require(fscanf(fp, "%127s", tok) == 1, key); iv_set_str(&ctx->k_far, tok); mpq_set_exact_str(k_far_q, tok); }
        else if (strcmp(key, "GAMMA_EXT_ALL") == 0) { iv_require(fscanf(fp, "%127s", tok) == 1, key); iv_set_str(&ctx->gamma_ext, tok); }
        else if (strcmp(key, "RM_EXT_ALL") == 0) { iv_require(fscanf(fp, "%127s", tok) == 1, key); }
        else if (strcmp(key, "TAU2_EXT_ALL") == 0) { iv_require(fscanf(fp, "%127s", tok) == 1, key); iv_set_str(&ctx->tau2_all, tok); mpq_set_exact_str(tau2_all_q, tok); }
        else if (strcmp(key, "DELTA_FAR") == 0) { iv_require(fscanf(fp, "%127s", tok) == 1, key); }
        else if (strcmp(key, "N_JETS") == 0) { iv_require(fscanf(fp, "%d", &n_jets_hdr) == 1 && n_jets_hdr == 602, "N_JETS 602"); }
        else if (strcmp(key, "JET") == 0) {
            iv_require(jet_idx < 602, "too many JET rows");
            for (int c = 0; c < 12; c++) iv_require(fscanf(fp, "%127s", s_vals[c]) == 1, "JET cols");
            s11_flat_cell_t *dst = (jet_idx < S11_N_COLLAR_CELLS) ? &ctx->flat_cells[jet_idx] : &ctx->outer_cells[jet_idx - S11_N_COLLAR_CELLS];
            mpq_init(dst->lo_q); mpq_init(dst->hi_q);
            iv_init(&dst->lo); iv_init(&dst->hi);
            iv_init(&dst->d0_phi); iv_init(&dst->d1_phi); iv_init(&dst->d2_phi);
            iv_init(&dst->rm); iv_init(&dst->tau2); iv_init(&dst->vof);
            mpq_set_exact_str(dst->lo_q, s_vals[0]);
            mpq_set_exact_str(dst->hi_q, s_vals[1]);
            iv_require(mpq_cmp(dst->lo_q, dst->hi_q) < 0, "JET lo < hi");
            if (jet_idx > 0) {
                s11_flat_cell_t *prev = (jet_idx - 1 < S11_N_COLLAR_CELLS) ? &ctx->flat_cells[jet_idx - 1] : &ctx->outer_cells[jet_idx - 1 - S11_N_COLLAR_CELLS];
                iv_require(mpq_equal(prev->hi_q, dst->lo_q), "JET contiguity");
            }
            iv_set_q(&dst->lo, dst->lo_q);
            iv_set_q(&dst->hi, dst->hi_q);
            iv_set_str(&dst->d0_phi, s_vals[2]);
            iv_set_str(&dst->d1_phi, s_vals[3]);
            iv_set_str(&dst->d2_phi, s_vals[4]);
            iv_set_str(&dst->rm, s_vals[10]);
            iv_set_str(&dst->tau2, s_vals[11]);
            if (jet_idx == 601) mpq_set_exact_str(outer1_d0_q, s_vals[2]);
            jet_idx++;
        } else {
            iv_require(0, "unknown key in step02_jets_a300.dat");
        }
    }
    fclose(fp);
    iv_require(jet_idx == 602, "loaded all 602 JET rows");

    /* Check contiguity endpoints [1/20, 11/100], [11/100, 3/25], [3/25, 8/1] */
    mpq_t q05, q10, q11, q12, q8;
    mpq_init(q05); mpq_init(q10); mpq_init(q11); mpq_init(q12); mpq_init(q8);
    mpq_set_exact_str(q05, "1/20"); mpq_set_exact_str(q10, "1/10");
    mpq_set_exact_str(q11, "11/100"); mpq_set_exact_str(q12, "3/25"); mpq_set_exact_str(q8, "8/1");
    iv_require(mpq_equal(ctx->flat_cells[0].lo_q, q05) &&
               mpq_equal(ctx->flat_cells[S11_N_COLLAR_CELLS - 1].hi_q, q11) &&
               mpq_equal(ctx->outer_cells[0].hi_q, q12) &&
               mpq_equal(ctx->outer_cells[1].hi_q, q8), "602 cells span [1/20, 8]");

    /* Derive RM336, TAU2_336, Vof, P2_HESS, TAU_GLOBAL, Q_PROJ, and verify exact rational relations */
    iv_set_si(&ctx->rm_336, 0); iv_set_si(&ctx->tau2_336, 0);
    iv_set_si(&ctx->vm_lt01, 0); iv_set_si(&ctx->vm_all, 0); iv_set_si(&ctx->p2_hess, 0);
    for (int i = 0; i < S11_N_COLLAR_CELLS; i++) {
        s11_flat_cell_t *c = &ctx->flat_cells[i];
        s11_vof(&c->vof, ctx, &c->d1_phi, &c->d2_phi);
        iv_max(&ctx->rm_336, &ctx->rm_336, &c->rm);
        iv_max(&ctx->tau2_336, &ctx->tau2_336, &c->tau2);
        iv_max(&ctx->vm_all, &ctx->vm_all, &c->vof);
        if (mpq_cmp(c->hi_q, q10) <= 0) iv_max(&ctx->vm_lt01, &ctx->vm_lt01, &c->vof);
        s11_physical_hessian(&t1, ctx, &c->d0_phi, &c->d1_phi, &c->d2_phi);
        iv_max(&ctx->p2_hess, &ctx->p2_hess, &t1);
    }
    for (int i = 0; i < 2; i++) {
        s11_flat_cell_t *c = &ctx->outer_cells[i];
        s11_vof(&c->vof, ctx, &c->d1_phi, &c->d2_phi);
        if (i == 0) iv_max(&ctx->vm_all, &ctx->vm_all, &c->vof);
        else iv_set(&ctx->vex, &c->vof);
        s11_physical_hessian(&t1, ctx, &c->d0_phi, &c->d1_phi, &c->d2_phi);
        iv_max(&ctx->p2_hess, &ctx->p2_hess, &t1);
    }
    iv_up_point(&ctx->p2_hess, &ctx->p2_hess);

    /* TAU_GLOBAL and Q_PROJ as exact rational ceilings satisfying TAU_GLOBAL^2 >= TAU2_ALL and 3*Q_PROJ^2 >= 4*TAU_GLOBAL^2 */
    iv_sqrt(&t1, &ctx->tau2_all);
    char q_tau_s[128], q_proj_s[128];
    iv_format_q_ceil(&t1, 15, q_tau_s, sizeof(q_tau_s));
    iv_set_str(&ctx->tau_global, q_tau_s);
    iv_set_si(&t2, 2); iv_div(&t2, &t2, &ctx->sq3); iv_mul(&t2, &t2, &ctx->tau_global);
    iv_format_q_ceil(&t2, 15, q_proj_s, sizeof(q_proj_s));
    iv_set_str(&ctx->q_proj, q_proj_s);

    {
        mpq_t q_tau, q_pr, lhs, rhs, coef;
        mpq_init(q_tau); mpq_init(q_pr); mpq_init(lhs); mpq_init(rhs); mpq_init(coef);
        mpq_set_exact_str(q_tau, q_tau_s);
        mpq_set_exact_str(q_pr, q_proj_s);
        mpq_mul(lhs, q_tau, q_tau);
        iv_require(mpq_cmp(lhs, tau2_all_q) >= 0, "TAU_GLOBAL^2 >= TAU2_ALL");
        mpq_mul(lhs, q_pr, q_pr); mpq_set_ui(coef, 3, 1); mpq_mul(lhs, lhs, coef);
        mpq_mul(rhs, q_tau, q_tau); mpq_set_ui(coef, 4, 1); mpq_mul(rhs, rhs, coef);
        iv_require(mpq_cmp(lhs, rhs) >= 0, "3*Q_PROJ^2 >= 4*TAU_GLOBAL^2");
        /* k_far^3 * (1 - 2*outer1_d0) >= 1 */
        mpq_mul(lhs, k_far_q, k_far_q); mpq_mul(lhs, lhs, k_far_q);
        mpq_set_ui(coef, 2, 1); mpq_mul(rhs, outer1_d0_q, coef);
        mpq_set_ui(coef, 1, 1); mpq_sub(rhs, coef, rhs);
        iv_require(mpq_sgn(outer1_d0_q) > 0 && mpq_sgn(rhs) > 0, "0 < 2*outer1_d0 < 1");
        mpq_mul(lhs, lhs, rhs);
        iv_require(mpq_cmp(lhs, coef) >= 0, "K_FAR^3 * (1 - 2*outer1_d0) >= 1");
        mpq_clear(q_tau); mpq_clear(q_pr); mpq_clear(lhs); mpq_clear(rhs); mpq_clear(coef);
    }

    /* Evaluate zero-cancellation relative-to-EH caps across [1/20, 3/20] (600 collar + 40 outer subcells) */
    collar_cfg_t ccfg;
    ewald_ctx_t ew;
    collar_cfg_load(&ccfg, collar_coeffs_path);
    ewald_init(&ew);
    iv_set_si(&ctx->c_home, 0); iv_set_si(&ctx->j_home, 0);

    for (int i = 0; i < S11_N_COLLAR_CELLS; i++) {
        s11_rel_cell_t *rc = &ctx->rel_cells[i];
        mpq_init(rc->lo_q); mpq_init(rc->hi_q);
        mpq_set(rc->lo_q, ctx->flat_cells[i].lo_q);
        mpq_set(rc->hi_q, ctx->flat_cells[i].hi_q);
        iv_init(&rc->lo); iv_init(&rc->hi);
        iv_init(&rc->c0_rel); iv_init(&rc->c1_rel);
        iv_set(&rc->lo, &ctx->flat_cells[i].lo);
        iv_set(&rc->hi, &ctx->flat_cells[i].hi);
        s11_certify_collar_rel_cell(&rc->c0_rel, &rc->c1_rel, ctx, &ccfg, &ew, rc->lo_q, rc->hi_q);
        iv_max(&ctx->c_home, &ctx->c_home, &rc->c0_rel);
    }

    /* Max flat (d0, d1) over {R > 0.10} for points at home radius [0.14, 0.15] (distance >= 0.10 to neighbor bolt) */
    iv_t flat_gt10_d0, flat_gt10_d1, flat_gt11_d0, flat_gt11_d1;
    iv_init(&flat_gt10_d0); iv_init(&flat_gt10_d1); iv_init(&flat_gt11_d0); iv_init(&flat_gt11_d1);
    iv_max(&flat_gt11_d0, &ctx->outer_cells[0].d0_phi, &ctx->outer_cells[1].d0_phi);
    iv_max(&flat_gt11_d1, &ctx->outer_cells[0].d1_phi, &ctx->outer_cells[1].d1_phi);
    iv_set(&flat_gt10_d0, &flat_gt11_d0);
    iv_set(&flat_gt10_d1, &flat_gt11_d1);
    for (int i = 0; i < S11_N_COLLAR_CELLS; i++) {
        if (mpq_cmp(ctx->flat_cells[i].hi_q, q10) > 0) {
            iv_max(&flat_gt10_d0, &flat_gt10_d0, &ctx->flat_cells[i].d0_phi);
            iv_max(&flat_gt10_d1, &flat_gt10_d1, &ctx->flat_cells[i].d1_phi);
        }
    }

    /* EXREL on R >= 0.12 (away from all collars) */
    {
        iv_t r12, c0r, c1r;
        iv_init(&r12); iv_init(&c0r); iv_init(&c1r);
        iv_set_frac_si(&r12, 3, 25);
        s11_c0E(&c0r, ctx, &r12); iv_add(&c0r, &c0r, &ctx->outer_cells[1].d0_phi);
        s11_sE(&c1r, ctx, &r12);  iv_add(&c1r, &c1r, &ctx->outer_cells[1].d1_phi);
        s11_rel_eh_frame_conv(&ctx->exrel_c0, &ctx->exrel_c1, ctx, &r12, &c0r, &c1r);
        iv_clear(&r12); iv_clear(&c0r); iv_clear(&c1r);
    }

    /* 40 cells of width 1/1000 spanning [11/100, 3/20] */
    for (int m = 0; m < 40; m++) {
        int idx = S11_N_COLLAR_CELLS + m;
        s11_rel_cell_t *rc = &ctx->rel_cells[idx];
        mpq_init(rc->lo_q); mpq_init(rc->hi_q);
        mpq_set_si(rc->lo_q, 110 + m, 1000); mpq_canonicalize(rc->lo_q);
        mpq_set_si(rc->hi_q, 111 + m, 1000); mpq_canonicalize(rc->hi_q);
        iv_init(&rc->lo); iv_init(&rc->hi);
        iv_init(&rc->c0_rel); iv_init(&rc->c1_rel);
        iv_set_q(&rc->lo, rc->lo_q); iv_set_q(&rc->hi, rc->hi_q);

        const iv_t *fd0, *fd1;
        if (m < 10) { /* [0.11, 0.12]: neighbor distance >= 0.13 */
            fd0 = &ctx->outer_cells[0].d0_phi; fd1 = &ctx->outer_cells[0].d1_phi;
        } else if (m < 20) { /* [0.12, 0.13]: neighbor distance >= 0.12 */
            fd0 = &ctx->outer_cells[1].d0_phi; fd1 = &ctx->outer_cells[1].d1_phi;
        } else if (m < 30) { /* [0.13, 0.14]: neighbor distance >= 0.11 */
            fd0 = &flat_gt11_d0; fd1 = &flat_gt11_d1;
        } else { /* [0.14, 0.15]: neighbor distance >= 0.10 */
            fd0 = &flat_gt10_d0; fd1 = &flat_gt10_d1;
        }
        iv_t c0r, c1r; iv_init(&c0r); iv_init(&c1r);
        s11_c0E(&c0r, ctx, &rc->lo); iv_add(&c0r, &c0r, fd0);
        s11_sE(&c1r, ctx, &rc->lo);  iv_add(&c1r, &c1r, fd1);
        s11_rel_eh_frame_conv(&rc->c0_rel, &rc->c1_rel, ctx, &rc->lo, &c0r, &c1r);
        iv_max(&ctx->c_home, &ctx->c_home, &rc->c0_rel);
        iv_clear(&c0r); iv_clear(&c1r);
    }

    /* S0_rel, S1_rel over all 640 cells + exrel, and J_HOME = L^inf cap sup_{[1/20, 1/10]} c1_rel */
    iv_set(&ctx->S0_rel, &ctx->exrel_c0);
    iv_set(&ctx->S1_rel, &ctx->exrel_c1);
    iv_set_si(&ctx->j_home, 0);
    for (int i = 0; i < S11_N_CAPS_CELLS; i++) {
        s11_rel_cell_t *rc = &ctx->rel_cells[i];
        if (i > 0) iv_require(mpq_equal(ctx->rel_cells[i - 1].hi_q, rc->lo_q), "rel_cells contiguous");
        iv_max(&ctx->S0_rel, &ctx->S0_rel, &rc->c0_rel);
        iv_max(&ctx->S1_rel, &ctx->S1_rel, &rc->c1_rel);
        if (mpq_cmp(rc->hi_q, q10) <= 0) {
            iv_max(&ctx->j_home, &ctx->j_home, &rc->c1_rel);
        }
    }
    iv_up_point(&ctx->j_home, &ctx->j_home);
    iv_up_point(&ctx->c_home, &ctx->c_home);

    iv_clear(&flat_gt10_d0); iv_clear(&flat_gt10_d1); iv_clear(&flat_gt11_d0); iv_clear(&flat_gt11_d1);
    ewald_clear(&ew);
    collar_cfg_clear(&ccfg);
    mpq_clear(q05); mpq_clear(q10); mpq_clear(q11); mpq_clear(q12); mpq_clear(q8);
    mpq_clear(k_far_q); mpq_clear(tau2_all_q); mpq_clear(outer1_d0_q);
    iv_clear(&t1); iv_clear(&t2);
}

#endif /* G2_STEP11_CAPS_LOAD_MPFR_H */
