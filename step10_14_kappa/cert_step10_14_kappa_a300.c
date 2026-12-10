/*
 * Clean-Room Phase 4 (Steps 10, 11, 12, 13, 14) Differentiated Inverse & Banach Gate Certifier
 * at a = 1/300, s = 1/12000:
 *
 *  - Step 11: Zero-receipt outward-rounded MPFR-192 certification of undifferentiated
 *    field envelopes FAR_FIELD, A_M, ANN_A05, AU_04, CI_FIELD, U_CORE on M and
 *    A1_X, A_X, B_X on X = EH_1 x T^3_{150}, plus periodic annulus Kato barriers.
 *  - Step 10: Zero-receipt outward-rounded MPFR-192 compact-model discrepancy
 *    E = d(u - u_X) on [1/300, 498/10000] (PRICE_CORE) and [1/300, 499/10000]
 *    (PAIR_EXT_CORE) via collar corrector y_chi, Green spheres R in {9/100, 1/10},
 *    (0, 0) Bessel channel E_00, Wigner/Kato core transfer, and Bernstein heat gradient.
 *  - Step 12: Zero-receipt (R9 = 0) normal-ball harmonic-replacement staircase
 *    enclosures PT_LOW, PT_ADJ, PT_FAR, PAIR_LOW, PAIR_ADJ, PAIR_FAR.
 *  - Steps 13-14: Exact GMP mpq_t four-zone assembly of KAPPA_P_Q, KAPPA_H_Q, KAPPA_Q
 *    and strict Banach contraction gate + Stokes gauge-removal gate at WITNESS_R_Q.
 *
 * Compile:
 *   clang -std=c11 -D_POSIX_C_SOURCE=200809L -O3 -Wall -Wextra -Werror \
 *     -I. -I/opt/homebrew/include step10_14_kappa/cert_step10_14_kappa_a300.c \
 *     -L/opt/homebrew/lib -lmpfr -lgmp -lm -o build/cert_step10_14_kappa_a300
 * NEVER compile with -ffast-math.
 */

#define _POSIX_C_SOURCE 200809L
#include "step10_close_heat_mpfr.h"
#include <time.h>

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void print_iv_line(const char *label, const iv_t *x) {
    char buf[64];
    iv_format_ceil(x, 10, buf, sizeof(buf));
    printf("  %-26s <= %s\n", label, buf);
}

/* Canonical string "num/den" from mpq_t */
static void mpq_to_cstr(const mpq_t q, char *buf, size_t cap) {
    char *s = mpq_get_str(NULL, 10, q);
    iv_require(s != NULL && strlen(s) + 1 < cap, "mpq_to_cstr buffer");
    if (strchr(s, '/') == NULL) {
        int n = snprintf(buf, cap, "%s/1", s);
        iv_require(n > 0 && (size_t)n < cap, "mpq_to_cstr /1 buffer");
    } else {
        snprintf(buf, cap, "%s", s);
    }
    free(s);
}

/* Round exact rational q_in UP to ceil(q_in * 10^places) / 10^places and verify q_in <= q_out */
static void mpq_ceil_10pow(mpq_t q_out, const mpq_t q_in, unsigned long places) {
    mpz_t scale, num;
    mpz_init(scale); mpz_init(num);
    mpz_ui_pow_ui(scale, 10UL, places);
    mpz_mul(num, mpq_numref(q_in), scale);
    mpz_cdiv_q(num, num, mpq_denref(q_in));
    mpq_set_num(q_out, num);
    mpq_set_den(q_out, scale);
    mpq_canonicalize(q_out);
    iv_require(mpq_cmp(q_in, q_out) <= 0, "mpq_ceil_10pow soundness");
    mpz_clear(scale); mpz_clear(num);
}

/* Format exact mpq_t as upward-rounded fixed decimal string with `digits` fractional places */
static void mpq_format_ceil_dec(const mpq_t q, int digits, char *buf, size_t cap) {
    iv_t iv; iv_init(&iv);
    iv_set_q(&iv, q);
    iv_format_ceil(&iv, digits, buf, cap);
    iv_clear(&iv);
}

/* Format exact signed mpq_t as downward-rounded fixed decimal string (for positive margins) */
static void mpq_format_floor_dec(const mpq_t q, int digits, char *buf, size_t cap) {
    iv_t iv; iv_init(&iv);
    iv_set_q(&iv, q);
    iv_format_floor(&iv, digits, buf, cap);
    iv_clear(&iv);
}

static void iv_to_mpq_ceil12(mpq_t q_out, const iv_t *x, char *qbuf, size_t cap) {
    iv_format_q_ceil(x, 12, qbuf, cap);
    mpq_set_exact_str(q_out, qbuf);
    iv_require(mpfr_cmp_q(x->hi, q_out) <= 0, "iv_to_mpq_ceil12 soundness");
}

static void mpq_max2(mpq_t out, const mpq_t a, const mpq_t b) {
    if (mpq_cmp(a, b) >= 0) mpq_set(out, a);
    else                    mpq_set(out, b);
}

typedef struct {
    mpq_t x_core_raw, x_all_raw, n005_raw, phi_eh_raw;
    mpq_t pair_core_raw, beta_pt_raw, beta_pr_raw;
    mpq_t pole_N_raw[7];
    mpq_t x_core_q, pair_core_q, beta_pt_q, beta_pr_q;
} s79_loaded_t;

static void load_step07_09_dat(s79_loaded_t *m, const char *path) {
    FILE *fp = fopen(path, "r");
    iv_require(fp != NULL, "open step07_09_model_a300.dat");
    mpq_init(m->x_core_raw); mpq_init(m->x_all_raw); mpq_init(m->n005_raw); mpq_init(m->phi_eh_raw);
    mpq_init(m->pair_core_raw); mpq_init(m->beta_pt_raw); mpq_init(m->beta_pr_raw);
    for (int i = 0; i < 7; i++) mpq_init(m->pole_N_raw[i]);
    mpq_init(m->x_core_q); mpq_init(m->pair_core_q); mpq_init(m->beta_pt_q); mpq_init(m->beta_pr_q);

    char key[64], val[512];
    unsigned int mask = 0U;
    while (fscanf(fp, "%63s %511s", key, val) == 2) {
        if (strcmp(key, "A_SCALE") == 0)         { iv_require(strcmp(val, "1/300") == 0, "s79 A_SCALE"); mask |= 1U << 0; }
        else if (strcmp(key, "S_CHORD") == 0)    { iv_require(strcmp(val, "1/12000") == 0, "s79 S_CHORD"); mask |= 1U << 1; }
        else if (strcmp(key, "PER_BOLT") == 0)   { iv_require(strcmp(val, "150/1") == 0, "s79 PER_BOLT"); mask |= 1U << 2; }
        else if (strcmp(key, "R_MAX_BOLT") == 0) { iv_require(strcmp(val, "180/1") == 0, "s79 R_MAX_BOLT"); mask |= 1U << 3; }
        else if (strcmp(key, "X_MODEL_CORE_Q") == 0)    { mpq_set_exact_str(m->x_core_raw, val); mask |= 1U << 4; }
        else if (strcmp(key, "X_MAX_ALL_Q") == 0)       { mpq_set_exact_str(m->x_all_raw, val); mask |= 1U << 5; }
        else if (strcmp(key, "N005_MAX_ALL_Q") == 0)    { mpq_set_exact_str(m->n005_raw, val); mask |= 1U << 6; }
        else if (strcmp(key, "ROUT_LO_Q") == 0)         { mask |= 1U << 7; }
        else if (strcmp(key, "PHI_EH_Q") == 0)          { mpq_set_exact_str(m->phi_eh_raw, val); mask |= 1U << 8; }
        else if (strcmp(key, "PAIR_MODEL_CORE_Q") == 0) { mpq_set_exact_str(m->pair_core_raw, val); mask |= 1U << 9; }
        else if (strcmp(key, "BETA_BALL_PT_Q") == 0)    { mpq_set_exact_str(m->beta_pt_raw, val); mask |= 1U << 10; }
        else if (strcmp(key, "BETA_BALL_PR_Q") == 0)    { mpq_set_exact_str(m->beta_pr_raw, val); mask |= 1U << 11; }
        else if (strncmp(key, "POLE_", 5) == 0 && strlen(key) == 10 && strcmp(key + 6, "_N_Q") == 0) {
            int idx = key[5] - '0';
            iv_require(idx >= 0 && idx < 7, "s79 POLE index");
            mpq_set_exact_str(m->pole_N_raw[idx], val);
            mask |= 1U << (12 + idx);
        } else {
            iv_require(0, "unexpected key in step07_09_model_a300.dat");
        }
    }
    fclose(fp);
    iv_require(mask == ((1U << 19) - 1U), "all 19 keys in step07_09_model_a300.dat required");

    mpq_ceil_10pow(m->x_core_q,    m->x_core_raw,    12UL);
    mpq_ceil_10pow(m->pair_core_q, m->pair_core_raw, 12UL);
    mpq_ceil_10pow(m->beta_pt_q,   m->beta_pt_raw,   12UL);
    mpq_ceil_10pow(m->beta_pr_q,   m->beta_pr_raw,   12UL);
}

static void load_dat_key_q(mpq_t out, const char *path, const char *want_key) {
    FILE *fp = fopen(path, "r");
    iv_require(fp != NULL, path);
    char key[64], val[512];
    int found = 0;
    while (fscanf(fp, "%63s %511s", key, val) == 2) {
        if (strcmp(key, "A_SCALE") == 0) iv_require(strcmp(val, "1/300") == 0, "upstream A_SCALE == 1/300");
        if (strcmp(key, want_key) == 0) {
            mpq_set_exact_str(out, val);
            found = 1;
        }
    }
    fclose(fp);
    iv_require(found, want_key);
}

static void verify_four_zone_cover_exact(void) {
    mpq_t a, p_core_hi, p_low_hi, p_adj_hi, p_far_lo, p_half;
    mpq_t c_adj_hi, s_q, q1001, core_end, r499;
    mpq_init(a); mpq_init(p_core_hi); mpq_init(p_low_hi); mpq_init(p_adj_hi);
    mpq_init(p_far_lo); mpq_init(p_half); mpq_init(c_adj_hi);
    mpq_init(s_q); mpq_init(q1001); mpq_init(core_end); mpq_init(r499);

    mpq_set_exact_str(a,         "1/300");
    mpq_set_exact_str(p_core_hi, "498/10000");
    mpq_set_exact_str(p_low_hi,  "999/10000");
    mpq_set_exact_str(p_adj_hi,  "144003/1000000");
    mpq_set_exact_str(p_far_lo,  "18/125");
    mpq_set_exact_str(p_half,    "1/2");
    mpq_set_exact_str(c_adj_hi,  "120002/1000000");
    mpq_set_exact_str(s_q,       "1/12000");
    mpq_set_exact_str(q1001,     "1001/1000");
    mpq_set_exact_str(r499,      "499/10000");

    /* Point cover of [1/300, 1/2] with exact joins and positive outer overlap */
    iv_require(mpq_cmp(a, p_core_hi) < 0, "point core non-empty");
    iv_require(mpq_cmp(p_core_hi, p_low_hi) < 0, "point low non-empty");
    iv_require(mpq_cmp(p_low_hi, p_adj_hi) < 0, "point adj non-empty");
    iv_require(mpq_cmp(p_far_lo, p_adj_hi) < 0, "point adj-far positive overlap");
    iv_require(mpq_cmp(p_far_lo, p_half) < 0, "point far covers to 1/2");

    /* Chord r_- cover and core chord endpoint containment inside R <= 499/10000 */
    iv_require(mpq_cmp(p_low_hi, c_adj_hi) < 0 && mpq_cmp(c_adj_hi, p_half) < 0, "chord r_- partition");
    mpq_mul(core_end, q1001, s_q);
    mpq_add(core_end, p_core_hi, core_end);
    iv_require(mpq_cmp(core_end, r499) < 0, "core chord endpoints strictly inside 499/10000");

    mpq_clear(a); mpq_clear(p_core_hi); mpq_clear(p_low_hi); mpq_clear(p_adj_hi);
    mpq_clear(p_far_lo); mpq_clear(p_half); mpq_clear(c_adj_hi);
    mpq_clear(s_q); mpq_clear(q1001); mpq_clear(core_end); mpq_clear(r499);
}

int main(int argc, char **argv) {
    double t_start = wall_sec();
    int probe_only = 0;
    const char *witness_r_str = "1/1250";
    const char *s79_dat_path  = "data/step07_09_model_a300.dat";
    const char *dat_out       = "data/step06_14_kappa_a300.dat";
    const char *json_out      = "data/step06_14_summary_a300.json";

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--probe-steps10-12") == 0) {
            probe_only = 1;
        } else if (strcmp(argv[i], "--witness-r") == 0 && i + 1 < argc) {
            witness_r_str = argv[++i];
        } else if (strcmp(argv[i], "--s79-dat") == 0 && i + 1 < argc) {
            s79_dat_path = argv[++i];
        } else if (strcmp(argv[i], "--dat-out") == 0 && i + 1 < argc) {
            dat_out = argv[++i];
        } else if (strcmp(argv[i], "--json-out") == 0 && i + 1 < argc) {
            json_out = argv[++i];
        } else {
            iv_require(0, "unknown CLI argument to cert_step10_14_kappa_a300");
        }
    }

    printf("[Steps 10-14 Clean-Room Kappa & Banach Gate Certifier | a=1/300, s=1/12000, R9=0, receipts=0]\n");
    fflush(stdout);

    /* 1. Step 11: Collar/Bessel caps, ucert integrals, U2 & XU fixed points, periodic annulus */
    double t11 = wall_sec();
    s11_ctx_t *ctx = (s11_ctx_t *)calloc(1, sizeof(*ctx));
    iv_require(ctx != NULL, "calloc s11_ctx_t");
    s11_ctx_init_and_load(
        ctx,
        "data/step06_exact_a300.json",
        "data/step10_exact_a300.json",
        "data/step02_jets_a300.dat",
        "data/phi_a300_collar_coeffs.dat"
    );
    s11_ucert_t u11;
    s11_ucert_compute_all(&u11, ctx);
    s11_field_caps_t fc;
    s11_certify_u_M_and_X(&fc, ctx, &u11);
    s11_annulus_t ann;
    s11_init_annulus(&ann, ctx, &fc);
    printf("[Step 11 Undifferentiated Field Envelopes & Annulus] (%.2fs)\n", wall_sec() - t11);
    print_iv_line("FAR_FIELD (A1_M)", &fc.A1_M);
    print_iv_line("A_M (U2)",         &fc.A_M);
    print_iv_line("ANN_A05",          &ann.a05);
    print_iv_line("AU_04",            &ann.AU_04);
    print_iv_line("CI_FIELD (3a)",    &fc.Bin_M);
    print_iv_line("U_CORE [2a,0.05]", &fc.Uc_M);
    print_iv_line("A1_X",             &fc.A1_X);
    print_iv_line("A_X",              &fc.A_X);
    print_iv_line("B_X",              &fc.B_X);
    fflush(stdout);

    /* 2. Step 10: Compact-model core discrepancy PRICE_CORE & PAIR_EXT_CORE */
    double t10 = wall_sec();
    s10_core_res_t r10;
    s10_certify_core_discrepancy(&r10, ctx, &u11, &fc, &ann);
    printf("[Step 10 Core Model-to-Manifold Discrepancy] (%.2fs)\n", wall_sec() - t10);
    print_iv_line("EN = E(y_chi)^(1/2)", &r10.EN);
    print_iv_line("ech |dy_chi(0.0498)|",&r10.ech);
    print_iv_line("rc rms(dy_chi,0.045)",&r10.rc);
    print_iv_line("E00(dy)",             &r10.E00);
    print_iv_line("E00(dy_chi)",         &r10.E00c);
    print_iv_line("yb fixed point",      &r10.yb);
    print_iv_line("D  fixed point",      &r10.D);
    print_iv_line("e10 (R=0.10)",        &r10.e10);
    print_iv_line("e09 (R=0.09)",        &r10.e09);
    print_iv_line("PRICE_CORE",          &r10.price_core);
    print_iv_line("PAIR_EXT_CORE",       &r10.pair_ext_core);
    fflush(stdout);

    /* 3. Step 12: Noncore 7D point & pair enclosures (R9 = 0) */
    double t12 = wall_sec();
    s12_noncore_res_t nc;
    s12_certify_all_noncore(&nc, ctx, &ann, &fc);
    printf("[Step 12 Noncore 7D Enclosures (R9 = 0)] (%.2fs)\n", wall_sec() - t12);
    print_iv_line("PT_LOW",   &nc.pt_low);
    print_iv_line("PT_ADJ",   &nc.pt_adj);
    print_iv_line("PT_FAR",   &nc.pt_far);
    print_iv_line("PAIR_LOW", &nc.pair_low);
    print_iv_line("PAIR_ADJ", &nc.pair_adj);
    print_iv_line("PAIR_FAR", &nc.pair_far);
    fflush(stdout);

    if (probe_only) {
        printf("STEP10_12_PROBE=PASSED (total=%.2fs)\n", wall_sec() - t_start);
        return 0;
    }

    /* 4. Steps 13-14: Exact rational four-zone assembly of kappa & Banach contraction gate */
    verify_four_zone_cover_exact();

    s79_loaded_t m79;
    load_step07_09_dat(&m79, s79_dat_path);

    mpq_t price_core_q, pair_ext_core_q, pt_low_q, pt_adj_q, pt_far_q, pair_low_q, pair_adj_q, pair_far_q;
    mpq_init(price_core_q); mpq_init(pair_ext_core_q);
    mpq_init(pt_low_q); mpq_init(pt_adj_q); mpq_init(pt_far_q);
    mpq_init(pair_low_q); mpq_init(pair_adj_q); mpq_init(pair_far_q);

    char s_price[128], s_pext[128], s_ptl[128], s_pta[128], s_ptf[128], s_prl[128], s_pra[128], s_prf[128];
    iv_to_mpq_ceil12(price_core_q,    &r10.price_core,    s_price, sizeof(s_price));
    iv_to_mpq_ceil12(pair_ext_core_q, &r10.pair_ext_core, s_pext,  sizeof(s_pext));
    iv_to_mpq_ceil12(pt_low_q,        &nc.pt_low,         s_ptl,   sizeof(s_ptl));
    iv_to_mpq_ceil12(pt_adj_q,        &nc.pt_adj,         s_pta,   sizeof(s_pta));
    iv_to_mpq_ceil12(pt_far_q,        &nc.pt_far,         s_ptf,   sizeof(s_ptf));
    iv_to_mpq_ceil12(pair_low_q,      &nc.pair_low,       s_prl,   sizeof(s_prl));
    iv_to_mpq_ceil12(pair_adj_q,      &nc.pair_adj,       s_pra,   sizeof(s_pra));
    iv_to_mpq_ceil12(pair_far_q,      &nc.pair_far,       s_prf,   sizeof(s_prf));

    /* Load Step 6 exact rationals */
    mpq_t gl_base_q, singlet_q, gl_id_q, holder_col_q, cdiff_pt_q, cdiff_pr_q, qtmp;
    mpq_init(gl_base_q); mpq_init(singlet_q); mpq_init(gl_id_q);
    mpq_init(holder_col_q); mpq_init(cdiff_pt_q); mpq_init(cdiff_pr_q); mpq_init(qtmp);
    {
        char *j6 = s11_slurp_file("data/step06_exact_a300.json");
        char tok[256];
        s11_json_get_q_str(j6, "GLOBAL_LOCAL_BASE_Q",  tok, sizeof(tok)); mpq_set_exact_str(gl_base_q, tok);
        s11_json_get_q_str(j6, "SINGLET_COST_Q",       tok, sizeof(tok)); mpq_set_exact_str(singlet_q, tok);
        s11_json_get_q_str(j6, "GLOBAL_LOCAL_ID_Q",    tok, sizeof(tok)); mpq_set_exact_str(gl_id_q, tok);
        s11_json_get_q_str(j6, "HOLDER_COLUMN_Q",      tok, sizeof(tok)); mpq_set_exact_str(holder_col_q, tok);
        s11_json_get_q_str(j6, "CORE_LOCAL_DIFF_PT_Q", tok, sizeof(tok)); mpq_set_exact_str(cdiff_pt_q, tok);
        s11_json_get_q_str(j6, "CORE_LOCAL_DIFF_PR_Q", tok, sizeof(tok)); mpq_set_exact_str(cdiff_pr_q, tok);
        free(j6);
    }
    mpq_add(qtmp, gl_base_q, singlet_q);
    iv_require(mpq_cmp(qtmp, gl_id_q) <= 0, "GLOBAL_LOCAL_BASE_Q + SINGLET_COST_Q <= GLOBAL_LOCAL_ID_Q");

    /* Exact 4-summand core totals (zero padding/receipt terms) and 4-zone suprema */
    mpq_t pt_core_q, pair_core_q, kappa_p_q, kappa_h_q, kappa_sum_q, kappa_q;
    mpq_init(pt_core_q); mpq_init(pair_core_q);
    mpq_init(kappa_p_q); mpq_init(kappa_h_q); mpq_init(kappa_sum_q); mpq_init(kappa_q);

    mpq_add(pt_core_q, m79.x_core_q, price_core_q);
    mpq_add(pt_core_q, pt_core_q, cdiff_pt_q);
    mpq_add(pt_core_q, pt_core_q, m79.beta_pt_q);

    mpq_add(pair_core_q, m79.pair_core_q, pair_ext_core_q);
    mpq_add(pair_core_q, pair_core_q, cdiff_pr_q);
    mpq_add(pair_core_q, pair_core_q, m79.beta_pr_q);

    mpq_max2(kappa_p_q, pt_core_q, pt_low_q);
    mpq_max2(kappa_p_q, kappa_p_q, pt_adj_q);
    mpq_max2(kappa_p_q, kappa_p_q, pt_far_q);

    mpq_max2(kappa_h_q, pair_core_q, pair_low_q);
    mpq_max2(kappa_h_q, kappa_h_q, pair_adj_q);
    mpq_max2(kappa_h_q, kappa_h_q, pair_far_q);

    mpq_add(kappa_sum_q, gl_id_q, kappa_p_q);
    mpq_add(kappa_sum_q, kappa_sum_q, kappa_h_q);
    mpq_max2(kappa_q, holder_col_q, kappa_sum_q);

    /* Load Phase 1-3 exact rationals and verify Banach contraction + Stokes gauge gates */
    mpq_t w_q, d0_q, k_tot_q, c_ceil_q, c_paid_q, h3_q, beta_q, tau2_q;
    mpq_t s_q, a0_q, b0_q, r_q, L_q, rad_q, nl_q, margin_q, slope_q, q2_lo, q3_lo, q_one, q_100;
    mpq_init(w_q); mpq_init(d0_q); mpq_init(k_tot_q); mpq_init(c_ceil_q);
    mpq_init(c_paid_q); mpq_init(h3_q); mpq_init(beta_q); mpq_init(tau2_q);
    mpq_init(s_q); mpq_init(a0_q); mpq_init(b0_q); mpq_init(r_q); mpq_init(L_q);
    mpq_init(rad_q); mpq_init(nl_q); mpq_init(margin_q); mpq_init(slope_q);
    mpq_init(q2_lo); mpq_init(q3_lo); mpq_init(q_one); mpq_init(q_100);

    load_dat_key_q(w_q,     "data/step04_trial_a300.dat", "W_EXACT_Q");
    load_dat_key_q(d0_q,    "data/step04_trial_a300.dat", "D0_CERT_Q");
    load_dat_key_q(k_tot_q, "data/step05_plain_a300.dat", "K_TOTAL_Q");
    load_dat_key_q(tau2_q,  "data/step02_jets_a300.dat",  "TAU2_EXT_ALL");
    {
        char *j13 = s11_slurp_file("data/step01_03_summary_a300.json");
        char tok[256];
        s11_json_get_q_str(j13, "scale", tok, sizeof(tok));
        iv_require(strcmp(tok, "1/300") == 0, "step01_03 scale == 1/300");
        s11_json_get_q_str(j13, "step1_c_ceil",     tok, sizeof(tok)); mpq_set_exact_str(c_ceil_q, tok);
        s11_json_get_q_str(j13, "step1_H3_cap_q",   tok, sizeof(tok)); mpq_set_exact_str(h3_q, tok);
        s11_json_get_q_str(j13, "step1_beta_min_q", tok, sizeof(tok)); mpq_set_exact_str(beta_q, tok);
        free(j13);
    }

    mpq_set_exact_str(c_paid_q, "3448027/1000000");
    mpq_set_exact_str(s_q,      "1/12000");
    mpq_set_exact_str(r_q,      witness_r_str);
    mpq_set_exact_str(q2_lo,    "1414/1000");
    mpq_set_exact_str(q3_lo,    "1732/1000");
    mpq_set_si(q_one, 1, 1);
    mpq_set_si(q_100, 1, 100);

    /* Soundness checks on c_paid, H3, and beta */
    iv_require(mpq_cmp(c_ceil_q, c_paid_q) <= 0, "step1_c_ceil <= c_paid");
    mpq_mul(qtmp, c_paid_q, c_paid_q);
    mpq_set_si(nl_q, 107, 9);
    iv_require(mpq_cmp(qtmp, nl_q) > 0, "c_paid^2 > 107/9");
    mpq_set_si(nl_q, 15, 1);
    iv_require(mpq_cmp(h3_q, nl_q) >= 0, "H3_cap_q >= 15");
    mpq_mul(qtmp, beta_q, beta_q);
    iv_require(mpq_cmp(qtmp, tau2_q) >= 0, "beta_q^2 >= TAU2_EXT_ALL");

    /* a0 = c_paid + s * H3 * beta, b0 = (5/8) * H3 */
    mpq_mul(a0_q, s_q, h3_q);
    mpq_mul(a0_q, a0_q, beta_q);
    mpq_add(a0_q, c_paid_q, a0_q);
    mpq_set_si(qtmp, 5, 8);
    mpq_mul(b0_q, qtmp, h3_q);

    /* BANACH_L_Q = W_EXACT_Q + K_TOTAL_Q * D0_CERT_Q */
    mpq_mul(L_q, k_tot_q, d0_q);
    mpq_add(L_q, w_q, L_q);

    /* Positivity ball: r > 0 and r + s * beta < 1/100 */
    iv_require(mpq_sgn(r_q) > 0, "WITNESS_R_Q > 0");
    mpq_mul(rad_q, s_q, beta_q);
    mpq_add(rad_q, r_q, rad_q);
    iv_require(mpq_cmp(rad_q, q_100) < 0, "r + s * beta < 1/100");

    /* Self-map margin: r - L - (kappa/2) * (a0 + b0*r) * r^2 > 0 */
    mpq_mul(nl_q, b0_q, r_q);
    mpq_add(nl_q, a0_q, nl_q);
    mpq_mul(slope_q, kappa_q, nl_q);
    mpq_mul(slope_q, slope_q, r_q);         /* BANACH_SLOPE_Q = kappa * (a0 + b0*r) * r */

    mpq_mul(qtmp, slope_q, r_q);
    mpq_div_2exp(qtmp, qtmp, 1);            /* (kappa/2) * (a0 + b0*r) * r^2 */
    mpq_add(qtmp, L_q, qtmp);
    mpq_sub(margin_q, r_q, qtmp);           /* BANACH_MARGIN_Q */

    iv_require(mpq_sgn(margin_q) > 0, "BANACH_MARGIN_Q > 0 (self-map holds)");
    iv_require(mpq_cmp(slope_q, q_one) < 0, "BANACH_SLOPE_Q < 1 (contraction holds)");

    /* Section 6 Stokes gauge-removal strict positivity: r < q2_lo * (q3_lo - r) */
    iv_require(mpq_cmp(r_q, q3_lo) < 0, "r < 1732/1000 < sqrt(3)");
    mpq_sub(qtmp, q3_lo, r_q);
    mpq_mul(qtmp, q2_lo, qtmp);
    iv_require(mpq_cmp(r_q, qtmp) < 0, "Stokes gauge removal r < q2*(q3 - r) holds");

    /* Format strings for console, .dat, and .json */
    char q_sing[256], q_ptc[256], q_ptl[256], q_pta[256], q_ptf[256];
    char q_prc[256], q_prl[256], q_pra[256], q_prf[256];
    char q_kp[256], q_kh[256], q_k[256], q_r[256], q_L[512], q_mrg[1024], q_slp[1024];
    char q_xmc[256], q_pmc[256], q_bpt[256], q_bpr[256], q_glid[256], q_hcol[256], q_a0[512], q_b0[256];
    char q_cdpt[256], q_cdpr[256], q_cp[256], q_h3[256];

    mpq_to_cstr(singlet_q,   q_sing, sizeof(q_sing));
    mpq_to_cstr(pt_core_q,   q_ptc,  sizeof(q_ptc));
    mpq_to_cstr(pt_low_q,    q_ptl,  sizeof(q_ptl));
    mpq_to_cstr(pt_adj_q,    q_pta,  sizeof(q_pta));
    mpq_to_cstr(pt_far_q,    q_ptf,  sizeof(q_ptf));
    mpq_to_cstr(pair_core_q, q_prc,  sizeof(q_prc));
    mpq_to_cstr(pair_low_q,  q_prl,  sizeof(q_prl));
    mpq_to_cstr(pair_adj_q,  q_pra,  sizeof(q_pra));
    mpq_to_cstr(pair_far_q,  q_prf,  sizeof(q_prf));
    mpq_to_cstr(kappa_p_q,   q_kp,   sizeof(q_kp));
    mpq_to_cstr(kappa_h_q,   q_kh,   sizeof(q_kh));
    mpq_to_cstr(kappa_q,     q_k,    sizeof(q_k));
    mpq_to_cstr(r_q,         q_r,    sizeof(q_r));
    mpq_to_cstr(L_q,         q_L,    sizeof(q_L));
    mpq_to_cstr(margin_q,    q_mrg,  sizeof(q_mrg));
    mpq_to_cstr(slope_q,     q_slp,  sizeof(q_slp));

    mpq_to_cstr(m79.x_core_q,    q_xmc,  sizeof(q_xmc));
    mpq_to_cstr(m79.pair_core_q, q_pmc,  sizeof(q_pmc));
    mpq_to_cstr(m79.beta_pt_q,   q_bpt,  sizeof(q_bpt));
    mpq_to_cstr(m79.beta_pr_q,   q_bpr,  sizeof(q_bpr));
    mpq_to_cstr(gl_id_q,         q_glid, sizeof(q_glid));
    mpq_to_cstr(holder_col_q,    q_hcol, sizeof(q_hcol));
    mpq_to_cstr(a0_q,            q_a0,   sizeof(q_a0));
    mpq_to_cstr(b0_q,            q_b0,   sizeof(q_b0));
    mpq_to_cstr(cdiff_pt_q,      q_cdpt, sizeof(q_cdpt));
    mpq_to_cstr(cdiff_pr_q,      q_cdpr, sizeof(q_cdpr));
    mpq_to_cstr(c_paid_q,        q_cp,   sizeof(q_cp));
    mpq_to_cstr(h3_q,            q_h3,   sizeof(q_h3));

    char d_ptc[64], d_prc[64], d_kp[64], d_kh[64], d_k[64], d_L[64], d_mrg[64], d_slp[64];
    mpq_format_ceil_dec(pt_core_q,   10, d_ptc, sizeof(d_ptc));
    mpq_format_ceil_dec(pair_core_q, 10, d_prc, sizeof(d_prc));
    mpq_format_ceil_dec(kappa_p_q,   10, d_kp,  sizeof(d_kp));
    mpq_format_ceil_dec(kappa_h_q,   10, d_kh,  sizeof(d_kh));
    mpq_format_ceil_dec(kappa_q,     10, d_k,   sizeof(d_k));
    mpq_format_ceil_dec(L_q,         12, d_L,   sizeof(d_L));
    mpq_format_floor_dec(margin_q,   12, d_mrg, sizeof(d_mrg));
    mpq_format_ceil_dec(slope_q,     10, d_slp, sizeof(d_slp));

    printf("[Steps 13-14 Exact Rational Assembly & Banach Fixed-Point Gate]\n");
    printf("  PT_CORE                    <= %s\n", d_ptc);
    printf("  PAIR_CORE                  <= %s\n", d_prc);
    printf("  KAPPA_P (4-zone point max) <= %s\n", d_kp);
    printf("  KAPPA_H (4-zone pair max)  <= %s\n", d_kh);
    printf("  KAPPA                      <= %s\n", d_k);
    printf("  WITNESS_R                  == %s\n", q_r);
    printf("  BANACH_L                   <= %s\n", d_L);
    printf("  BANACH_MARGIN (self-map)   >= %s (> 0)\n", d_mrg);
    printf("  BANACH_SLOPE (contraction) <= %s (< 1)\n", d_slp);

    /* Export contract file data/step06_14_kappa_a300.dat */
    FILE *dfp = fopen(dat_out, "w");
    iv_require(dfp != NULL, "open step06_14_kappa_a300.dat for write");
    fprintf(dfp, "A_SCALE 1/300\n");
    fprintf(dfp, "S_CHORD 1/12000\n");
    fprintf(dfp, "SINGLET_COST_Q %s\n", q_sing);
    fprintf(dfp, "PT_CORE_Q %s\n",      q_ptc);
    fprintf(dfp, "PT_LOW_Q %s\n",       q_ptl);
    fprintf(dfp, "PT_ADJ_Q %s\n",       q_pta);
    fprintf(dfp, "PT_FAR_Q %s\n",       q_ptf);
    fprintf(dfp, "PAIR_CORE_Q %s\n",    q_prc);
    fprintf(dfp, "PAIR_LOW_Q %s\n",     q_prl);
    fprintf(dfp, "PAIR_ADJ_Q %s\n",     q_pra);
    fprintf(dfp, "PAIR_FAR_Q %s\n",     q_prf);
    fprintf(dfp, "KAPPA_P_Q %s\n",      q_kp);
    fprintf(dfp, "KAPPA_H_Q %s\n",      q_kh);
    fprintf(dfp, "KAPPA_Q %s\n",        q_k);
    fprintf(dfp, "WITNESS_R_Q %s\n",    q_r);
    fprintf(dfp, "BANACH_L_Q %s\n",     q_L);
    fprintf(dfp, "BANACH_MARGIN_Q %s\n",q_mrg);
    fprintf(dfp, "BANACH_SLOPE_Q %s\n", q_slp);
    fclose(dfp);

    /* Export full summary JSON data/step06_14_summary_a300.json */
    char d_ff[64], d_am[64], d_a05[64], d_au04[64], d_ci[64], d_uc[64], d_a1x[64], d_ax[64], d_bx[64];
    iv_format_ceil(&fc.A1_M,  10, d_ff,   sizeof(d_ff));
    iv_format_ceil(&fc.A_M,   10, d_am,   sizeof(d_am));
    iv_format_ceil(&ann.a05,  10, d_a05,  sizeof(d_a05));
    iv_format_ceil(&ann.AU_04,10, d_au04, sizeof(d_au04));
    iv_format_ceil(&fc.Bin_M, 10, d_ci,   sizeof(d_ci));
    iv_format_ceil(&fc.Uc_M,  10, d_uc,   sizeof(d_uc));
    iv_format_ceil(&fc.A1_X,  10, d_a1x,  sizeof(d_a1x));
    iv_format_ceil(&fc.A_X,   10, d_ax,   sizeof(d_ax));
    iv_format_ceil(&fc.B_X,   10, d_bx,   sizeof(d_bx));

    FILE *jfp = fopen(json_out, "w");
    iv_require(jfp != NULL, "open step06_14_summary_a300.json for write");
    fprintf(jfp, "{\n");
    fprintf(jfp, "  \"scale\": \"1/300\",\n");
    fprintf(jfp, "  \"s_chord\": \"1/12000\",\n");
    fprintf(jfp, "  \"archived_receipts_used\": 0,\n");
    fprintf(jfp, "  \"R9\": \"0/1\",\n");
    fprintf(jfp, "  \"step11_fields\": {\n");
    fprintf(jfp, "    \"FAR_FIELD\": \"%s\", \"A_M\": \"%s\", \"ANN_A05\": \"%s\", \"AU_04\": \"%s\",\n", d_ff, d_am, d_a05, d_au04);
    fprintf(jfp, "    \"CI_FIELD\": \"%s\", \"U_CORE\": \"%s\", \"A1_X\": \"%s\", \"A_X\": \"%s\", \"B_X\": \"%s\"\n", d_ci, d_uc, d_a1x, d_ax, d_bx);
    fprintf(jfp, "  },\n");
    fprintf(jfp, "  \"core_summands_q\": {\n");
    fprintf(jfp, "    \"X_MODEL_CORE_Q\": \"%s\",\n", q_xmc);
    fprintf(jfp, "    \"PRICE_CORE_Q\": \"%s\",\n", s_price);
    fprintf(jfp, "    \"CORE_LOCAL_DIFF_PT_Q\": \"%s\",\n", q_cdpt);
    fprintf(jfp, "    \"BETA_BALL_PT_Q\": \"%s\",\n", q_bpt);
    fprintf(jfp, "    \"PAIR_MODEL_CORE_Q\": \"%s\",\n", q_pmc);
    fprintf(jfp, "    \"PAIR_EXT_CORE_Q\": \"%s\",\n", s_pext);
    fprintf(jfp, "    \"CORE_LOCAL_DIFF_PR_Q\": \"%s\",\n", q_cdpr);
    fprintf(jfp, "    \"BETA_BALL_PR_Q\": \"%s\"\n", q_bpr);
    fprintf(jfp, "  },\n");
    fprintf(jfp, "  \"zones_q\": {\n");
    fprintf(jfp, "    \"PT_CORE_Q\": \"%s\", \"PT_LOW_Q\": \"%s\", \"PT_ADJ_Q\": \"%s\", \"PT_FAR_Q\": \"%s\",\n", q_ptc, q_ptl, q_pta, q_ptf);
    fprintf(jfp, "    \"PAIR_CORE_Q\": \"%s\", \"PAIR_LOW_Q\": \"%s\", \"PAIR_ADJ_Q\": \"%s\", \"PAIR_FAR_Q\": \"%s\"\n", q_prc, q_prl, q_pra, q_prf);
    fprintf(jfp, "  },\n");
    fprintf(jfp, "  \"assembly_q\": {\n");
    fprintf(jfp, "    \"GLOBAL_LOCAL_ID_Q\": \"%s\",\n", q_glid);
    fprintf(jfp, "    \"SINGLET_COST_Q\": \"%s\",\n", q_sing);
    fprintf(jfp, "    \"HOLDER_COLUMN_Q\": \"%s\",\n", q_hcol);
    fprintf(jfp, "    \"KAPPA_P_Q\": \"%s\", \"KAPPA_P_dec\": \"%s\",\n", q_kp, d_kp);
    fprintf(jfp, "    \"KAPPA_H_Q\": \"%s\", \"KAPPA_H_dec\": \"%s\",\n", q_kh, d_kh);
    fprintf(jfp, "    \"KAPPA_Q\": \"%s\", \"KAPPA_dec\": \"%s\"\n", q_k, d_k);
    fprintf(jfp, "  },\n");
    fprintf(jfp, "  \"banach_gate_q\": {\n");
    fprintf(jfp, "    \"c_paid_q\": \"%s\",\n", q_cp);
    fprintf(jfp, "    \"H3_q\": \"%s\",\n", q_h3);
    fprintf(jfp, "    \"a0_q\": \"%s\",\n", q_a0);
    fprintf(jfp, "    \"b0_q\": \"%s\",\n", q_b0);
    fprintf(jfp, "    \"WITNESS_R_Q\": \"%s\",\n", q_r);
    fprintf(jfp, "    \"BANACH_L_Q\": \"%s\", \"BANACH_L_dec\": \"%s\",\n", q_L, d_L);
    fprintf(jfp, "    \"BANACH_MARGIN_Q\": \"%s\", \"BANACH_MARGIN_dec\": \"%s\",\n", q_mrg, d_mrg);
    fprintf(jfp, "    \"BANACH_SLOPE_Q\": \"%s\", \"BANACH_SLOPE_dec\": \"%s\"\n", q_slp, d_slp);
    fprintf(jfp, "  },\n");
    fprintf(jfp, "  \"wall_sec\": %.3f\n", wall_sec() - t_start);
    fprintf(jfp, "}\n");
    fclose(jfp);

    printf("STEP06_14_KAPPA_A300=CERTIFIED (wall=%.2fs)\n", wall_sec() - t_start);
    return 0;
}
