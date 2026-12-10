/*
 * Clean-Room Outward-Rounded MPFR-192 Step 5 Plain Inverse Certifier (a = 1/300, s = 1/12000).
 *
 * Certifies N_s(dAc) <= K ||c||_{inf, g} with K = K_inf + K_{1/2} 100% from scratch
 * (ZERO archived inputs, ZERO trial seams, ZERO floating-point shortcuts).
 *
 * Consumes ONLY:
 *   - data/step02_jets_a300.dat
 *   - data/step01_03_summary_a300.json
 *   - data/step04_summary_a300.json (for Banach linear defect product check K * D_0)
 *
 * Exports:
 *   - data/step05_plain_a300.dat
 *   - data/step05_summary_a300.json
 */

#include "step05_bolt_eval.h"
#include <time.h>

static void s5_ceil_mpq_dec(mpq_t qout, const iv_t *x, int places, long add_units) {
    iv_check(x, "s5_ceil_mpq_dec");
    mpq_t q;
    mpz_t m, scale, num;
    mpq_init(q); mpz_init(m); mpz_init(scale); mpz_init(num);
    if (mpfr_zero_p(x->hi)) {
        mpq_set_ui(q, 0, 1);
    } else {
        mpfr_exp_t e = mpfr_get_z_2exp(m, x->hi);
        mpq_set_z(q, m);
        if (e >= 0) mpq_mul_2exp(q, q, (mp_bitcnt_t)e);
        else mpq_div_2exp(q, q, (mp_bitcnt_t)(-e));
    }
    mpz_ui_pow_ui(scale, 10, (unsigned long)places);
    mpz_mul(num, mpq_numref(q), scale);
    mpz_cdiv_q(num, num, mpq_denref(q));
    if (add_units > 0) mpz_add_ui(num, num, (unsigned long)add_units);
    mpq_set_num(qout, num);
    mpq_set_den(qout, scale);
    mpq_canonicalize(qout);
    iv_require(mpfr_cmp_q(x->hi, qout) <= 0, "s5_ceil_mpq_dec soundness");
    mpz_clear(m); mpz_clear(scale); mpz_clear(num); mpq_clear(q);
}

static void s5_mpq_to_str(const mpq_t q, char *buf, size_t bufsz) {
    char *ns = mpz_get_str(NULL, 10, mpq_numref(q));
    char *ds = mpz_get_str(NULL, 10, mpq_denref(q));
    int n = snprintf(buf, bufsz, "%s/%s", ns, ds);
    iv_require(n > 0 && (size_t)n < bufsz, "s5_mpq_to_str buffer");
    free(ns); free(ds);
}

int main(int argc, char **argv) {
    struct timespec ts0, ts1, ts_pre;
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    const char *jets_path   = (argc >= 2) ? argv[1] : "data/step02_jets_a300.dat";
    const char *s13_path    = (argc >= 3) ? argv[2] : "data/step01_03_summary_a300.json";
    const char *s04_path    = (argc >= 4) ? argv[3] : "data/step04_summary_a300.json";
    const char *out_dat     = (argc >= 5) ? argv[4] : "data/step05_plain_a300.dat";
    const char *out_json    = (argc >= 6) ? argv[5] : "data/step05_summary_a300.json";

    s5_ctx_t *ctx = (s5_ctx_t *)calloc(1, sizeof(s5_ctx_t));
    iv_require(ctx != NULL, "alloc s5_ctx_t");
    s5_ctx_init(ctx);
    s5_face_pre_t fp;
    s5_bolt_pre_t bp;
    s5_face_pre_init(&fp);
    s5_bolt_pre_init(&bp);

    /* Stage 1: Load Phase 1 certified inputs and certify primitive & torsion scalar caps */
    s5_load_phase1_inputs(ctx, jets_path, s13_path);
    s5_certify_primitive_and_scalar(ctx);

    /* Stage 2: Precompute face, noncore, core-pair, axial, and 97-cell bolt constants */
    s5_precompute_face_and_core_pair(ctx, &fp);
    s5_precompute_axial_and_97cells(ctx, &fp, &bp);
    clock_gettime(CLOCK_MONOTONIC, &ts_pre);

    /* Stage 3: Monotone contraction from initial box (15, 5) to locate tight rational witness,
     * followed by ONE NON-ITERATIVE STRICT SCALING-BOX VERIFICATION at exact (K_inf_q, K_half_q)! */
    iv_t P_box, H_box, T_face, P_ann, P_nc, H_nc, H_core, P_bolt, ax_val, P_sup, H_sup;
    iv_init(&P_box); iv_init(&H_box); iv_init(&T_face); iv_init(&P_ann); iv_init(&P_nc);
    iv_init(&H_nc); iv_init(&H_core); iv_init(&P_bolt); iv_init(&ax_val);
    iv_init(&P_sup); iv_init(&H_sup);

    iv_set_si(&P_box, 15);
    iv_set_si(&H_box, 5);
    int worst_cell = -1;
    for (int it = 0; it < 30; it++) {
        s5_eval_face_ann_noncore_pair(ctx, &fp, &P_box, &H_box, &T_face, &P_ann, &P_nc, &H_nc, &H_core);
        s5_eval_bolt_point(&fp, &bp, &P_box, &T_face, &P_bolt, &ax_val, &worst_cell);
        iv_max_ab(&P_sup, &P_bolt, &P_ann);
        iv_max_ab(&P_sup, &P_sup, &P_nc);
        iv_max_ab(&H_sup, &H_core, &H_nc);
        iv_require(mpfr_lessequal_p(P_sup.hi, P_box.lo) && mpfr_lessequal_p(H_sup.hi, H_box.lo),
                   "monotone scaling-box contraction invariant");
        if (mpfr_equal_p(P_sup.hi, P_box.lo) && mpfr_equal_p(H_sup.hi, H_box.lo)) break;
        iv_up_point(&P_box, &P_sup);
        iv_up_point(&H_box, &H_sup);
    }

    /* Lock exact 12-decimal rational caps K_inf_q and K_half_q (+1000 units = +10^-9 strict margin) */
    mpq_t K_inf_q, K_half_q, K_tot_q;
    mpq_init(K_inf_q); mpq_init(K_half_q); mpq_init(K_tot_q);
    s5_ceil_mpq_dec(K_inf_q,  &P_box, 12, 1000L);
    s5_ceil_mpq_dec(K_half_q, &H_box, 12, 1000L);
    mpq_add(K_tot_q, K_inf_q, K_half_q);

    /* NON-ITERATIVE STRICT SCALING-BOX CERTIFICATE EVALUATION AT EXACT (K_inf_q, K_half_q) */
    iv_set_q(&P_box, K_inf_q);
    iv_set_q(&H_box, K_half_q);
    s5_eval_face_ann_noncore_pair(ctx, &fp, &P_box, &H_box, &T_face, &P_ann, &P_nc, &H_nc, &H_core);
    s5_eval_bolt_point(&fp, &bp, &P_box, &T_face, &P_bolt, &ax_val, &worst_cell);

    iv_max_ab(&P_sup, &P_bolt, &P_ann);
    iv_max_ab(&P_sup, &P_sup, &P_nc);
    iv_max_ab(&H_sup, &H_core, &H_nc);

    /* Exact fail-loud strict inequality check against mpq_t caps! */
    iv_require(mpfr_cmp_q(P_bolt.hi, K_inf_q) < 0,  "STRICT BOX: P_bolt < K_inf_q");
    iv_require(mpfr_cmp_q(P_ann.hi,  K_inf_q) < 0,  "STRICT BOX: P_ann < K_inf_q");
    iv_require(mpfr_cmp_q(P_nc.hi,   K_inf_q) < 0,  "STRICT BOX: P_nc < K_inf_q");
    iv_require(mpfr_cmp_q(H_core.hi, K_half_q) < 0, "STRICT BOX: H_core < K_half_q");
    iv_require(mpfr_cmp_q(H_nc.hi,   K_half_q) < 0, "STRICT BOX: H_nc < K_half_q");

    /* Load D_0 from Phase 2 and verify Banach linear budget L = K * D_0 < 0.00050 (< 0.000784 ceiling) */
    FILE *s4fp = fopen(s04_path, "r");
    iv_require(s4fp != NULL, "open step04_summary_a300.json");
    char s4buf[4096];
    size_t nr4 = fread(s4buf, 1, sizeof(s4buf) - 1, s4fp);
    fclose(s4fp);
    s4buf[nr4] = '\0';
    iv_t D0_iv, K_tot_iv, L_iv, P_mar, H_mar;
    iv_init(&D0_iv); iv_init(&K_tot_iv); iv_init(&L_iv); iv_init(&P_mar); iv_init(&H_mar);
    s5_find_json_q(&D0_iv, s4buf, "\"D0_CERT_Q\"");
    iv_set_q(&K_tot_iv, K_tot_q);
    iv_mul(&L_iv, &K_tot_iv, &D0_iv);
    iv_require_lt_exact(&L_iv, "1/2000", "Banach linear correction L = K * D_0 < 1/2000 = 0.00050");

    iv_sub(&P_mar, &P_box, &P_sup);
    iv_sub(&H_mar, &H_box, &H_sup);
    iv_require(mpfr_sgn(P_mar.lo) > 0 && mpfr_sgn(H_mar.lo) > 0, "strictly positive point and pair margins");

    /* Format exact rational & decimal strings */
    char q_kinf[96], q_khalf[96], q_ktot[96], q_tface[96], q_q0[96], q_q1[96];
    char q_pbolt[96], q_pann[96], q_pnc[96], q_hcore[96], q_hnc[96];
    s5_mpq_to_str(K_inf_q,  q_kinf,  sizeof(q_kinf));
    s5_mpq_to_str(K_half_q, q_khalf, sizeof(q_khalf));
    s5_mpq_to_str(K_tot_q,  q_ktot,  sizeof(q_ktot));
    iv_format_q_ceil(&T_face,      15, q_tface, sizeof(q_tface));
    iv_format_q_ceil(&ctx->Q0_max, 15, q_q0,    sizeof(q_q0));
    iv_format_q_ceil(&ctx->Q1_max, 15, q_q1,    sizeof(q_q1));
    iv_format_q_ceil(&P_bolt,      15, q_pbolt, sizeof(q_pbolt));
    iv_format_q_ceil(&P_ann,       15, q_pann,  sizeof(q_pann));
    iv_format_q_ceil(&P_nc,        15, q_pnc,   sizeof(q_pnc));
    iv_format_q_ceil(&H_core,      15, q_hcore, sizeof(q_hcore));
    iv_format_q_ceil(&H_nc,        15, q_hnc,   sizeof(q_hnc));

    char d_kinf[64], d_khalf[64], d_ktot[64], d_tface[64], d_ax[64], d_a0125[64], d_u005[64], d_uorb[64];
    char d_q0[64], d_q1[64], d_pbolt[64], d_pann[64], d_pnc[64], d_hcore[64], d_hnc[64];
    char d_pmar[64], d_hmar[64], d_L[64], d_psrc[64], d_pT[64];
    iv_format_ceil(&P_box,        12, d_kinf,  sizeof(d_kinf));
    iv_format_ceil(&H_box,        12, d_khalf, sizeof(d_khalf));
    iv_format_ceil(&K_tot_iv,     12, d_ktot,  sizeof(d_ktot));
    iv_format_ceil(&T_face,       15, d_tface, sizeof(d_tface));
    iv_format_ceil(&ax_val,       15, d_ax,    sizeof(d_ax));
    iv_format_ceil(&ctx->A_0125,  12, d_a0125, sizeof(d_a0125));
    iv_format_ceil(&ctx->U_005,   12, d_u005,  sizeof(d_u005));
    iv_format_ceil(&ctx->U_orb,   12, d_uorb,  sizeof(d_uorb));
    iv_format_ceil(&ctx->Q0_max,  15, d_q0,    sizeof(d_q0));
    iv_format_ceil(&ctx->Q1_max,  15, d_q1,    sizeof(d_q1));
    iv_format_ceil(&P_bolt,       15, d_pbolt, sizeof(d_pbolt));
    iv_format_ceil(&P_ann,        15, d_pann,  sizeof(d_pann));
    iv_format_ceil(&P_nc,         15, d_pnc,   sizeof(d_pnc));
    iv_format_ceil(&H_core,       15, d_hcore, sizeof(d_hcore));
    iv_format_ceil(&H_nc,         15, d_hnc,   sizeof(d_hnc));
    iv_format_floor(&P_mar,       15, d_pmar,  sizeof(d_pmar));
    iv_format_floor(&H_mar,       15, d_hmar,  sizeof(d_hmar));
    iv_format_ceil(&L_iv,         15, d_L,     sizeof(d_L));
    iv_format_ceil(&bp.pos_src,   12, d_psrc,  sizeof(d_psrc));
    iv_format_ceil(&bp.pos_T,     12, d_pT,    sizeof(d_pT));

    /* Write data/step05_plain_a300.dat */
    FILE *dfp = fopen(out_dat, "w");
    iv_require(dfp != NULL, "open step05_plain_a300.dat for write");
    fprintf(dfp, "A_SCALE 1/300\n");
    fprintf(dfp, "S_CHORD 1/12000\n");
    fprintf(dfp, "K_INF_Q %s\n",       q_kinf);
    fprintf(dfp, "K_HALF_Q %s\n",      q_khalf);
    fprintf(dfp, "K_TOTAL_Q %s\n",     q_ktot);
    fprintf(dfp, "T_FACE_Q %s\n",      q_tface);
    fprintf(dfp, "Q0_MAX_Q %s\n",      q_q0);
    fprintf(dfp, "Q1_MAX_Q %s\n",      q_q1);
    fprintf(dfp, "PT_BOLT_Q %s\n",     q_pbolt);
    fprintf(dfp, "PT_ANNULUS_Q %s\n",  q_pann);
    fprintf(dfp, "PT_NONCORE_Q %s\n",  q_pnc);
    fprintf(dfp, "PAIR_CORE_Q %s\n",   q_hcore);
    fprintf(dfp, "PAIR_NONCORE_Q %s\n", q_hnc);
    fclose(dfp);

    /* Write data/step05_summary_a300.json */
    FILE *jfp = fopen(out_json, "w");
    iv_require(jfp != NULL, "open step05_summary_a300.json for write");
    fprintf(jfp, "{\n");
    fprintf(jfp, "  \"scale\": \"1/300\",\n");
    fprintf(jfp, "  \"s_chord\": \"1/12000\",\n");
    fprintf(jfp, "  \"archived_receipts_used\": 0,\n");
    fprintf(jfp, "  \"K_inf_q\": \"%s\",\n",   q_kinf);
    fprintf(jfp, "  \"K_half_q\": \"%s\",\n",  q_khalf);
    fprintf(jfp, "  \"K_total_q\": \"%s\",\n", q_ktot);
    fprintf(jfp, "  \"K_inf_dec\": \"%s\",\n", d_kinf);
    fprintf(jfp, "  \"K_half_dec\": \"%s\",\n", d_khalf);
    fprintf(jfp, "  \"K_total_dec\": \"%s\",\n", d_ktot);
    fprintf(jfp, "  \"primitive_and_scalar\": {\n");
    fprintf(jfp, "    \"A_0125_ceil\": \"%s\",\n", d_a0125);
    fprintf(jfp, "    \"U_005_ceil\": \"%s\",\n", d_u005);
    fprintf(jfp, "    \"U_orb_ceil\": \"%s\",\n", d_uorb);
    fprintf(jfp, "    \"Q0_max_ceil\": \"%s\",\n", d_q0);
    fprintf(jfp, "    \"Q1_max_ceil\": \"%s\"\n",  d_q1);
    fprintf(jfp, "  },\n");
    fprintf(jfp, "  \"regional_bounds_at_box\": {\n");
    fprintf(jfp, "    \"T_face_ceil\": \"%s\",\n", d_tface);
    fprintf(jfp, "    \"axial_all_ceil\": \"%s\",\n", d_ax);
    fprintf(jfp, "    \"pos_ang_src_ceil\": \"%s\",\n", d_psrc);
    fprintf(jfp, "    \"pos_ang_T_ceil\": \"%s\",\n", d_pT);
    fprintf(jfp, "    \"worst_bolt_cell\": %d,\n", worst_cell);
    fprintf(jfp, "    \"pt_bolt_ceil\": \"%s\",\n", d_pbolt);
    fprintf(jfp, "    \"pt_annulus_ceil\": \"%s\",\n", d_pann);
    fprintf(jfp, "    \"pt_noncore_ceil\": \"%s\",\n", d_pnc);
    fprintf(jfp, "    \"pair_core_ceil\": \"%s\",\n", d_hcore);
    fprintf(jfp, "    \"pair_noncore_ceil\": \"%s\",\n", d_hnc);
    fprintf(jfp, "    \"pt_margin_floor\": \"%s\",\n", d_pmar);
    fprintf(jfp, "    \"pair_margin_floor\": \"%s\"\n", d_hmar);
    fprintf(jfp, "  },\n");
    fprintf(jfp, "  \"banach_linear_correction_L_ceil\": \"%s\"\n", d_L);
    fprintf(jfp, "}\n");
    fclose(jfp);

    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double dt_pre = (double)(ts_pre.tv_sec - ts0.tv_sec) + 1e-9 * (double)(ts_pre.tv_nsec - ts0.tv_nsec);
    double dt_tot = (double)(ts1.tv_sec - ts0.tv_sec) + 1e-9 * (double)(ts1.tv_nsec - ts0.tv_nsec);

    printf("[Step 5 Clean-Room MPFR-192, a=1/300, s=1/12000 | pre=%.3fs, total=%.3fs]\n", dt_pre, dt_tot);
    printf("  Primitive/Scalar: A_0125 <= %s | U_005 <= %s | U_orb <= %s | Q_0 <= %s | Q_1 <= %s\n",
           d_a0125, d_u005, d_uorb, d_q0, d_q1);
    printf("  Face/Axial:       T_face <= %s | axial <= %s | pos_ang=(%s + %s*T) | worst_cell=%d\n",
           d_tface, d_ax, d_psrc, d_pT, worst_cell);
    printf("  Point rows:       bolt <= %s | annulus <= %s | noncore <= %s < K_inf = %s (margin >= %s)\n",
           d_pbolt, d_pann, d_pnc, d_kinf, d_pmar);
    printf("  Pair rows:        core <= %s | noncore <= %s < K_half = %s (margin >= %s)\n",
           d_hcore, d_hnc, d_khalf, d_hmar);
    printf("  Certified Plain Inverse: K = K_inf + K_half = %s (%s) | L = K * D_0 <= %s < 0.00050\n",
           d_ktot, q_ktot, d_L);
    printf("STEP5_CLEANROOM_A300=CERTIFIED\n");

    mpq_clear(K_inf_q); mpq_clear(K_half_q); mpq_clear(K_tot_q);
    iv_clear(&D0_iv); iv_clear(&K_tot_iv); iv_clear(&L_iv); iv_clear(&P_mar); iv_clear(&H_mar);
    iv_clear(&P_box); iv_clear(&H_box); iv_clear(&T_face); iv_clear(&P_ann); iv_clear(&P_nc);
    iv_clear(&H_nc); iv_clear(&H_core); iv_clear(&P_bolt); iv_clear(&ax_val);
    iv_clear(&P_sup); iv_clear(&H_sup);
    s5_bolt_pre_clear(&bp);
    s5_face_pre_clear(&fp);
    s5_ctx_clear(ctx);
    free(ctx);
    return 0;
}
