/*
 * Clean-Room Phase 4 (Steps 7, 8, 9) Core Model Field du_X Point & Pair Certifier
 * at a = 1/300, s = 1/12000 (bolt units a = 1, s/a = 1/40, b = 3/80, PER = 150, R_MAX = 180):
 *
 *  - Step 7: On-the-fly 1D radial Chebyshev resolvent + 192-bit outward-rounded MPFR
 *    residual, spin-tail, time-rule, distance-cut, late-time, and Peter-Weyl block-energy
 *    certifier across all 7 poles q in {1.02, 1.1, 1.5, 3, 5, 12.5, 29} and kinds {2, 0, 1}
 *    (zero .npz blobs, zero binary64 rounding allowances, zero region error).
 *  - Step 8: Exact GMP mpz_t Bernstein polynomial heat growth supersolutions + 192-bit MPFR
 *    late supersolutions + 240-box hypergeometric Green continuum comparison on [1, Rp(29)]
 *    (zero external 3.935/787 receipt).
 *  - Step 9: Exact integer 35x35 & 245x245 G_2 contact/Bochner algebra + 192-bit MPFR LDL^T +
 *    zero-citation Duhamel EH scalar heat-kernel supremum certifying PAIR_MODEL_CORE,
 *    BETA_BALL_PT, and BETA_BALL_PR.
 *
 * Compile:
 *   clang -std=c11 -D_POSIX_C_SOURCE=200809L -O3 -Wall -Wextra -Werror \
 *     -I. -I/opt/homebrew/include step06_09_core_model/cert_step07_09_model_a300.c \
 *     -L/opt/homebrew/lib -lmpfr -lgmp -lpthread -lm -o build/cert_step07_09_model_a300
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "step07_pole_pipeline_mpfr.h"
#include "step09_pair_beta_mpfr.h"

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void mb_hi_to_mpq_str(const mb_t *b, char *buf, size_t cap) {
    iv_t iv; iv_init(&iv);
    mb_to_iv(&iv, b);
    iv_require(!mpfr_nan_p(iv.hi) && !mpfr_inf_p(iv.hi), "mb_hi_to_mpq_str non-finite");
    mpq_t q; mpq_init(q);
    mpfr_get_q(q, iv.hi);
    mpq_canonicalize(q);
    char *qs = mpq_get_str(NULL, 10, q);
    iv_require(qs != NULL && strlen(qs) + 1 < cap, "mb_hi_to_mpq_str overflow");
    snprintf(buf, cap, "%s", qs);
    free(qs);
    mpq_clear(q);
    iv_clear(&iv);
}

static void mb_lo_to_mpq_str(const mb_t *b, char *buf, size_t cap) {
    iv_t iv; iv_init(&iv);
    mb_to_iv(&iv, b);
    iv_require(!mpfr_nan_p(iv.lo) && !mpfr_inf_p(iv.lo), "mb_lo_to_mpq_str non-finite");
    mpq_t q; mpq_init(q);
    mpfr_get_q(q, iv.lo);
    mpq_canonicalize(q);
    char *qs = mpq_get_str(NULL, 10, q);
    iv_require(qs != NULL && strlen(qs) + 1 < cap, "mb_lo_to_mpq_str overflow");
    snprintf(buf, cap, "%s", qs);
    free(qs);
    mpq_clear(q);
    iv_clear(&iv);
}

static void mb_format_ceil_dec(const mb_t *b, int digits, char *buf, size_t cap) {
    iv_t iv; iv_init(&iv);
    mb_to_iv(&iv, b);
    iv_format_ceil(&iv, digits, buf, cap);
    iv_clear(&iv);
}

int main(int argc, char **argv) {
    double t_start = wall_sec();
    int smoke_pole = -1;
    int n_threads = 12;
    const char *mom_path = "data/step06_08_exact_a300.dat";
    const char *dat_out  = "data/step07_09_model_a300.dat";
    const char *json_out = "data/step07_09_summary_a300.json";

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--smoke-pole") == 0 && i + 1 < argc) {
            smoke_pole = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            n_threads = atoi(argv[++i]);
            iv_require(n_threads >= 1 && n_threads <= 64, "threads range");
        } else if (strcmp(argv[i], "--mom") == 0 && i + 1 < argc) {
            mom_path = argv[++i];
        } else if (strcmp(argv[i], "--dat-out") == 0 && i + 1 < argc) {
            dat_out = argv[++i];
        } else if (strcmp(argv[i], "--json-out") == 0 && i + 1 < argc) {
            json_out = argv[++i];
        } else {
            iv_require(0, "unknown CLI argument to cert_step07_09_model_a300");
        }
    }

    printf("[Step 7-9 Clean-Room Core Model Certifier | a=1/300, s=1/12000, PER=150, R_MAX=180, threads=%d]\n",
           n_threads);
    fflush(stdout);

    /* 7-pole schedule matching rows2.py & table_frozen.json */
    static const long Q_NUM[7]  = {102,  110,  150,  300,  500, 1250, 2900};
    static const long Q_DEN[7]  = {100,  100,  100,  100,  100,  100,  100};
    static const long TC_NUM[7] = {  1,    1,    1,    9,    1,   31,   25};
    static const long TC_DEN[7] = {200,  200,  200,   50,    2,   10,    2};
    static const int  NP_ARR[7] = { 12,   12,   12,    9,    9,    8,    7};
    static const int  JS_ARR[7] = {  1,    1,    1,    0,    0,    0,    0};
    static const long TC_MIC[7] = {20000, 20000, 20000, 180000, 500000, 3100000, 12500000};
    static const int  KINDS[3]  = {2, 0, 1};

    double t0 = wall_sec();
    s7_tables_t *tb = (s7_tables_t *)calloc(1, sizeof(*tb));
    s7_dop_t *dop   = (s7_dop_t *)calloc(1, sizeof(*dop));
    s7_en_kind_op_t *kops = (s7_en_kind_op_t *)calloc(3, sizeof(*kops));
    iv_require(tb && dop && kops, "calloc Step 7 tables/operators");

    s7_tables_init(tb);
    s7_dop_init(dop);
    for (int ik = 0; ik < 3; ik++) s7_en_kind_op_init(&kops[ik], dop, KINDS[ik]);
    printf("  [Step 7 init] Chebyshev/Legendre/contour/differential operators built in %.2fs\n",
           wall_sec() - t0);
    fflush(stdout);

    if (smoke_pole >= 0) {
        iv_require(smoke_pole >= 0 && smoke_pole < 7, "smoke_pole out of 0..6");
        double ts = wall_sec();
        s7_pole_kind_res_t r; s7_pole_kind_res_init(&r);
        /* Fast kind=0 smoke check on requested pole */
        s7_certify_pole_kind_mpfr(&r, tb, &kops[1],
                                  Q_NUM[smoke_pole], Q_DEN[smoke_pole], 0,
                                  TC_NUM[smoke_pole], TC_DEN[smoke_pole],
                                  NP_ARR[smoke_pole], JS_ARR[smoke_pole], n_threads);
        char d_en[64], d_col[64], d_tot[64];
        mb_format_ceil_dec(&r.energy, 10, d_en, sizeof(d_en));
        mb_format_ceil_dec(&r.col_total, 10, d_col, sizeof(d_col));
        mb_format_ceil_dec(&r.row_total, 10, d_tot, sizeof(d_tot));
        printf("  [SMOKE pole=%d q=%.2f kind=0] energy=%s col=%s row=%s in %.2fs\n",
               smoke_pole, (double)Q_NUM[smoke_pole] / (double)Q_DEN[smoke_pole],
               d_en, d_col, d_tot, wall_sec() - ts);
        s7_pole_kind_res_clear(&r);
        printf("STEP07_SMOKE_CHECK=PASSED\n");
        return 0;
    }

    mb_t Rp_poles[7], N_poles[7], row_kind[7][3], sq_acc;
    mb_init(&sq_acc);
    for (int m = 0; m < 7; m++) {
        mb_init(&Rp_poles[m]);
        mb_init(&N_poles[m]);
        mb_set_si(&sq_acc, 0);
        for (int ik = 0; ik < 3; ik++) {
            int kd = KINDS[ik];
            mb_init(&row_kind[m][ik]);
            double tp = wall_sec();
            s7_pole_kind_res_t r; s7_pole_kind_res_init(&r);
            s7_certify_pole_kind_mpfr(&r, tb, &kops[ik],
                                      Q_NUM[m], Q_DEN[m], kd,
                                      TC_NUM[m], TC_DEN[m], NP_ARR[m], JS_ARR[m], n_threads);
            if (ik == 0) mb_set(&Rp_poles[m], &r.Rp_ball);
            mb_set(&row_kind[m][ik], &r.row_total);
            mb_fma(&sq_acc, &r.row_total, &r.row_total);

            char d_en[64], d_col[64], d_tot[64];
            mb_format_ceil_dec(&r.energy, 8, d_en, sizeof(d_en));
            mb_format_ceil_dec(&r.col_total, 8, d_col, sizeof(d_col));
            mb_format_ceil_dec(&r.row_total, 8, d_tot, sizeof(d_tot));
            printf("  [Step 7 pole %d/7 q=%5.2f kind=%d] energy=%s col=%s row=%s (%.2fs)\n",
                   m + 1, (double)Q_NUM[m] / (double)Q_DEN[m], kd,
                   d_en, d_col, d_tot, wall_sec() - tp);
            fflush(stdout);
            s7_pole_kind_res_clear(&r);
        }
        mb_sqrt(&N_poles[m], &sq_acc);
        mb_up_point(&N_poles[m], &N_poles[m]);
        char d_np[64];
        mb_format_ceil_dec(&N_poles[m], 10, d_np, sizeof(d_np));
        printf("  ==> Pole %d/7 (q=%.2f, tc=%.3f): N_pole <= %s\n",
               m + 1, (double)Q_NUM[m] / (double)Q_DEN[m],
               (double)TC_MIC[m] / 1000000.0, d_np);
        fflush(stdout);
    }
    mb_clear(&sq_acc);

    /* Step 8: Moments, Bernstein growth + MPFR late table, 240-box hypergeometric comparison */
    double t8 = wall_sec();
    s8_mom_t M;
    s8_moments_load(&M, mom_path);
    s8_table_t *T = (s8_table_t *)calloc(1, sizeof(*T));
    iv_require(T != NULL, "calloc s8_table_t");
    s8_build_growth_and_late_table(T, &M);

    s8_cmp_res_t cmp; s8_cmp_res_init(&cmp);
    s8_run_comparison(&cmp, &M, T, Rp_poles, N_poles, TC_MIC);
    char d_xc[64], d_xa[64], d_n005[64];
    mb_format_ceil_dec(&cmp.X_max_core, 10, d_xc, sizeof(d_xc));
    mb_format_ceil_dec(&cmp.X_max_all, 10, d_xa, sizeof(d_xa));
    mb_format_ceil_dec(&cmp.N005_max_all, 10, d_n005, sizeof(d_n005));
    printf("  [Step 8 comparison] X_MODEL_CORE <= %s | X_MAX_ALL <= %s | N005_MAX <= %s (%.2fs)\n",
           d_xc, d_xa, d_n005, wall_sec() - t8);
    fflush(stdout);

    /* Step 9: Core model pair functional [du_X]_{1/2, s} & ball charge beta_b */
    double t9 = wall_sec();
    s9_res_t r9; s9_res_init(&r9);
    s9_certify_pair_and_beta(&r9, &M, &cmp.N005_max_all, &cmp.Rout_lo);
    char d_phi[64], d_pr[64], d_bpt[64], d_bpr[64];
    mb_format_ceil_dec(&r9.phi_eh, 10, d_phi, sizeof(d_phi));
    mb_format_ceil_dec(&r9.pair_model_core, 10, d_pr, sizeof(d_pr));
    mb_format_ceil_dec(&r9.beta_ball_pt, 10, d_bpt, sizeof(d_bpt));
    mb_format_ceil_dec(&r9.beta_ball_pr, 10, d_bpr, sizeof(d_bpr));
    printf("  [Step 9 pair & beta] phi_EH <= %s | PAIR_MODEL_CORE <= %s | beta_pt <= %s | beta_pr <= %s (%.2fs)\n",
           d_phi, d_pr, d_bpt, d_bpr, wall_sec() - t9);
    fflush(stdout);

    /* Export exact canonical mpq strings to dat_out and summary to json_out */
    char q_xc[256], q_xa[256], q_n005[256], q_rlo[256], q_phi[256], q_pr[256], q_bpt[256], q_bpr[256];
    mb_hi_to_mpq_str(&cmp.X_max_core, q_xc, sizeof(q_xc));
    mb_hi_to_mpq_str(&cmp.X_max_all, q_xa, sizeof(q_xa));
    mb_hi_to_mpq_str(&cmp.N005_max_all, q_n005, sizeof(q_n005));
    mb_lo_to_mpq_str(&cmp.Rout_lo, q_rlo, sizeof(q_rlo));
    mb_hi_to_mpq_str(&r9.phi_eh, q_phi, sizeof(q_phi));
    mb_hi_to_mpq_str(&r9.pair_model_core, q_pr, sizeof(q_pr));
    mb_hi_to_mpq_str(&r9.beta_ball_pt, q_bpt, sizeof(q_bpt));
    mb_hi_to_mpq_str(&r9.beta_ball_pr, q_bpr, sizeof(q_bpr));

    FILE *dfp = fopen(dat_out, "w");
    iv_require(dfp != NULL, "open step07_09_model_a300.dat for write");
    fprintf(dfp, "A_SCALE 1/300\n");
    fprintf(dfp, "S_CHORD 1/12000\n");
    fprintf(dfp, "PER_BOLT 150/1\n");
    fprintf(dfp, "R_MAX_BOLT 180/1\n");
    fprintf(dfp, "X_MODEL_CORE_Q %s\n", q_xc);
    fprintf(dfp, "X_MAX_ALL_Q %s\n", q_xa);
    fprintf(dfp, "N005_MAX_ALL_Q %s\n", q_n005);
    fprintf(dfp, "ROUT_LO_Q %s\n", q_rlo);
    fprintf(dfp, "PHI_EH_Q %s\n", q_phi);
    fprintf(dfp, "PAIR_MODEL_CORE_Q %s\n", q_pr);
    fprintf(dfp, "BETA_BALL_PT_Q %s\n", q_bpt);
    fprintf(dfp, "BETA_BALL_PR_Q %s\n", q_bpr);
    for (int m = 0; m < 7; m++) {
        char q_np[256];
        mb_hi_to_mpq_str(&N_poles[m], q_np, sizeof(q_np));
        fprintf(dfp, "POLE_%d_N_Q %s\n", m, q_np);
    }
    fclose(dfp);

    FILE *jfp = fopen(json_out, "w");
    iv_require(jfp != NULL, "open step07_09_summary_a300.json for write");
    fprintf(jfp, "{\n");
    fprintf(jfp, "  \"scale\": \"1/300\",\n");
    fprintf(jfp, "  \"s_chord\": \"1/12000\",\n");
    fprintf(jfp, "  \"per_bolt\": 150,\n");
    fprintf(jfp, "  \"r_max_bolt\": 180,\n");
    fprintf(jfp, "  \"archived_receipts_used\": 0,\n");
    fprintf(jfp, "  \"X_MODEL_CORE_Q\": \"%s\",\n  \"X_MODEL_CORE_dec\": \"%s\",\n", q_xc, d_xc);
    fprintf(jfp, "  \"X_MAX_ALL_Q\": \"%s\",\n  \"X_MAX_ALL_dec\": \"%s\",\n", q_xa, d_xa);
    fprintf(jfp, "  \"N005_MAX_ALL_Q\": \"%s\",\n  \"N005_MAX_ALL_dec\": \"%s\",\n", q_n005, d_n005);
    fprintf(jfp, "  \"ROUT_LO_Q\": \"%s\",\n", q_rlo);
    fprintf(jfp, "  \"PHI_EH_Q\": \"%s\",\n  \"PHI_EH_dec\": \"%s\",\n", q_phi, d_phi);
    fprintf(jfp, "  \"PAIR_MODEL_CORE_Q\": \"%s\",\n  \"PAIR_MODEL_CORE_dec\": \"%s\",\n", q_pr, d_pr);
    fprintf(jfp, "  \"BETA_BALL_PT_Q\": \"%s\",\n  \"BETA_BALL_PT_dec\": \"%s\",\n", q_bpt, d_bpt);
    fprintf(jfp, "  \"BETA_BALL_PR_Q\": \"%s\",\n  \"BETA_BALL_PR_dec\": \"%s\",\n", q_bpr, d_bpr);
    fprintf(jfp, "  \"poles\": [\n");
    for (int m = 0; m < 7; m++) {
        char d_r2[64], d_r0[64], d_r1[64], d_np[64];
        mb_format_ceil_dec(&row_kind[m][0], 10, d_r2, sizeof(d_r2));
        mb_format_ceil_dec(&row_kind[m][1], 10, d_r0, sizeof(d_r0));
        mb_format_ceil_dec(&row_kind[m][2], 10, d_r1, sizeof(d_r1));
        mb_format_ceil_dec(&N_poles[m], 10, d_np, sizeof(d_np));
        fprintf(jfp, "    {\"q\": \"%ld/%ld\", \"tc_micro\": %ld, \"kind2\": \"%s\", \"kind0\": \"%s\", \"kind1\": \"%s\", \"N_pole\": \"%s\"}%s\n",
                Q_NUM[m], Q_DEN[m], TC_MIC[m], d_r2, d_r0, d_r1, d_np, (m < 6) ? "," : "");
    }
    fprintf(jfp, "  ],\n");
    fprintf(jfp, "  \"intervals\": [\n");
    for (int m = 0; m < 7; m++) {
        char d_xi[64], d_ni[64];
        mb_format_ceil_dec(&cmp.X_iv[m], 10, d_xi, sizeof(d_xi));
        mb_format_ceil_dec(&cmp.N005_iv[m], 10, d_ni, sizeof(d_ni));
        fprintf(jfp, "    {\"idx\": %d, \"X_ceil\": \"%s\", \"N005_ceil\": \"%s\"}%s\n",
                m, d_xi, d_ni, (m < 6) ? "," : "");
    }
    fprintf(jfp, "  ],\n");
    fprintf(jfp, "  \"wall_sec\": %.3f\n", wall_sec() - t_start);
    fprintf(jfp, "}\n");
    fclose(jfp);

    printf("STEP07_09_MODEL_A300=CERTIFIED (wall=%.2fs)\n", wall_sec() - t_start);
    return 0;
}
