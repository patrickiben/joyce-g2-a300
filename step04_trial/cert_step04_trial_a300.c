/*
 * Clean-Room Outward-Rounded MPFR-192 Step 4 Smooth Trial & Defect Certifier (a = 1/300).
 *
 * At bolt scale a = 1/300 (B_a = a^4/4 = 1/32,400,000,000), selects the exact globally smooth
 * zero trial two-form:
 *     \tilde{u} \equiv 0 \in C^\infty_{\mathrm{inv}}(M, E),
 * eliminating all radial/chart seams, warped coordinates, Hermite bridges, B-splines,
 * binary64 modal caches, and interface-regularity premises.
 *
 * Certifies in outward-rounded 192-bit MPFR across a 100% contiguous closed partition of M:
 *   - Transported C^{0,1/2} norm:  W = N_s(d\tilde{u}) = 0/1 (exact)
 *   - Pointwise PDE defect:        ||\tau(\phi_a) - \mathcal{L}\tilde{u}||_{\infty,g}
 *                                    = \sup_{x \in M} |\tau(\phi_a)(x)|_{g(x)} <= D0_CERT_Q < 3/100000
 *   - Four global strata covering M:
 *       1. Core C = {1/300 <= R <= 1/20}: exact 0/1 (\phi_a = \phi_{EH,a} torsion-free)
 *       2. Transition collar {1/20 <= R <= 11/100}: 600 contiguous closed cells (adaptive union)
 *       3. Outer tube {11/100 <= R <= 3/25}: harmonic-solenoidal quadratic exterior enclosure
 *       4. Far exterior {R >= 3/25} (split [3/25, 1/8] U [1/8, 1/2]): quadratic exterior enclosure
 *   - Contiguity & consistency cross-check against data/step02_jets_a300.dat.
 *
 * Writes:
 *   - data/step04_trial_a300.dat (matching contracts/step04_contract.md)
 *   - data/step04_summary_a300.json
 *
 * Compile: clang -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/include \
 *          step04_trial/cert_step04_trial_a300.c -o /tmp/cert_step04_trial_a300 -L/opt/homebrew/lib -lmpfr -lgmp
 * NEVER compile with -ffast-math.
 */

#define _POSIX_C_SOURCE 200809L
#include "../step02_jets/collar_phi_jets.h"
#include <time.h>

/* Verify iv_t tightly encloses exact rational q_str (x.lo <= q <= x.hi with width <= q * 2^-188) */
static void require_tight_enclosure_q(const iv_t *x, const char *q_str, const char *msg) {
    mpq_t q;
    mpq_init(q);
    iv_require(mpq_set_str(q, q_str, 10) == 0, "parse rational in require_tight_enclosure_q");
    mpq_canonicalize(q);
    iv_require(mpfr_cmp_q(x->lo, q) <= 0 && mpfr_cmp_q(x->hi, q) >= 0, msg);
    mpfr_t w, lim;
    mpfr_init2(w, IV_PREC); mpfr_init2(lim, IV_PREC);
    mpfr_sub(w, x->hi, x->lo, MPFR_RNDU);
    mpfr_set_q(lim, q, MPFR_RNDU);
    mpfr_div_2ui(lim, lim, 188UL, MPFR_RNDU);
    iv_require(mpfr_lessequal_p(w, lim) != 0, "1-ULP tight MPFR-192 rational enclosure");
    mpfr_clear(w); mpfr_clear(lim);
    mpq_clear(q);
}

#define N_COLLAR_CELLS 600

/* Verify data/step02_jets_a300.dat contiguity on [1/20, 8/1] and return sqrt(TAU2_EXT_ALL) */
static void verify_step2_jets_contiguity_and_tau(iv_t *step2_tau_out, const char *step2_path) {
    FILE *fp = fopen(step2_path, "r");
    iv_require(fp != NULL, "open step02_jets_a300.dat");

    char key[64], s1[256];
    iv_t tau2_hdr, max_row_tau2;
    iv_init(&tau2_hdr);
    iv_init(&max_row_tau2);
    iv_set_si(&max_row_tau2, 0);

    int n_jets = -1;
    unsigned int mask = 0U;
    while (fscanf(fp, "%63s", key) == 1) {
        if (strcmp(key, "A_SCALE") == 0) {
            iv_require(fscanf(fp, "%255s", s1) == 1 && strcmp(s1, "1/300") == 0, "Step 2 A_SCALE == 1/300");
            mask |= 1U << 0;
        } else if (strcmp(key, "B_CORE") == 0) {
            iv_require(fscanf(fp, "%255s", s1) == 1 && strcmp(s1, "1/20") == 0, "Step 2 B_CORE == 1/20");
            mask |= 1U << 1;
        } else if (strcmp(key, "TAU2_EXT_ALL") == 0) {
            iv_require(fscanf(fp, "%255s", s1) == 1, "Step 2 TAU2_EXT_ALL");
            iv_set_str(&tau2_hdr, s1);
            mask |= 1U << 2;
        } else if (strcmp(key, "N_JETS") == 0) {
            iv_require(fscanf(fp, "%d", &n_jets) == 1 && n_jets == N_COLLAR_CELLS + 2, "Step 2 N_JETS == 602");
            mask |= 1U << 3;
            break;
        } else {
            iv_require(fscanf(fp, "%255s", s1) == 1, "skip Step 2 header value");
        }
    }
    iv_require(mask == ((1U << 4) - 1U), "Step 2 required header fields verified");

    mpq_t prev_hi, cur_lo, cur_hi, want_end;
    mpq_init(prev_hi); mpq_init(cur_lo); mpq_init(cur_hi); mpq_init(want_end);
    mpq_set_si(prev_hi, 1, 20);
    mpq_set_si(want_end, 8, 1);

    iv_t row_tau2;
    iv_init(&row_tau2);
    for (int i = 0; i < n_jets; i++) {
        char slo[64], shi[64], sd0[128], sd1[128], sd2[128], sc0[128], sc1[128], sc2[128];
        char sk[128], sG[128], sR[128], st2[128];
        int nr = fscanf(fp, "%63s %63s %63s %127s %127s %127s %127s %127s %127s %127s %127s %127s %127s",
                        key, slo, shi, sd0, sd1, sd2, sc0, sc1, sc2, sk, sG, sR, st2);
        iv_require(nr == 13 && strcmp(key, "JET") == 0, "parse Step 2 JET row");
        iv_require(mpq_set_str(cur_lo, slo, 10) == 0 && mpq_set_str(cur_hi, shi, 10) == 0, "parse JET endpoints");
        mpq_canonicalize(cur_lo);
        mpq_canonicalize(cur_hi);
        iv_require(mpq_equal(cur_lo, prev_hi) != 0, "Step 2 JET cells contiguous with zero gap");
        iv_require(mpq_cmp(cur_lo, cur_hi) < 0, "Step 2 JET cell non-degenerate");
        mpq_set(prev_hi, cur_hi);

        iv_set_str(&row_tau2, st2);
        iv_max(&max_row_tau2, &max_row_tau2, &row_tau2);
    }
    fclose(fp);

    iv_require(mpq_equal(prev_hi, want_end) != 0, "Step 2 JET cover reaches 8/1");
    iv_require(mpfr_lessequal_p(max_row_tau2.hi, tau2_hdr.hi), "Step 2 max_row_tau2 <= TAU2_EXT_ALL header");
    iv_sqrt(step2_tau_out, &max_row_tau2);
    iv_up_point(step2_tau_out, step2_tau_out);

    iv_clear(&row_tau2);
    mpq_clear(prev_hi); mpq_clear(cur_lo); mpq_clear(cur_hi); mpq_clear(want_end);
    iv_clear(&tau2_hdr); iv_clear(&max_row_tau2);
}

int main(int argc, char **argv) {
    const char *cfg_path   = (argc >= 2) ? argv[1] : "data/phi_a300_collar_coeffs.dat";
    const char *step2_path = (argc >= 3) ? argv[2] : "data/step02_jets_a300.dat";
    const char *dat_out    = (argc >= 4) ? argv[3] : "data/step04_trial_a300.dat";
    const char *json_out   = (argc >= 5) ? argv[4] : "data/step04_summary_a300.json";

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    /* 1. Load collar coefficients and verify exact scale a = 1/300, Ba = 1/32400000000 */
    collar_cfg_t cfg;
    ewald_ctx_t ew;
    collar_cfg_load(&cfg, cfg_path);
    ewald_init(&ew);
    require_tight_enclosure_q(&cfg.a,  "1/300",         "cfg.a tightly encloses 1/300");
    require_tight_enclosure_q(&cfg.Ba, "1/32400000000", "cfg.Ba tightly encloses 1/32400000000");

    /* 2. Cross-check Step 2 jet cover contiguity */
    iv_t step2_tau;
    iv_init(&step2_tau);
    verify_step2_jets_contiguity_and_tau(&step2_tau, step2_path);

    /* 3. Independently certify sharp continuum torsion across all 4 strata partitioning M */
    iv_t tau_core, tau_collar, tau_outer, tau_far, d0_cert;
    iv_init(&tau_core); iv_init(&tau_collar); iv_init(&tau_outer); iv_init(&tau_far); iv_init(&d0_cert);
    iv_set_si(&tau_core, 0);   /* Exact 0 on core C = {1/300 <= R <= 1/20} */
    iv_set_si(&tau_collar, 0);

    step2_cell_bounds_t cell, outer_b, far_a, far_b;
    cell_bounds_init(&cell);
    cell_bounds_init(&outer_b);
    cell_bounds_init(&far_a);
    cell_bounds_init(&far_b);

    mpq_t rlo_q, rhi_q;
    mpq_init(rlo_q); mpq_init(rhi_q);
    int worst_collar_idx = -1;
    for (int i = 0; i < N_COLLAR_CELLS; i++) {
        mpq_set_si(rlo_q, 500 + i, 10000); mpq_canonicalize(rlo_q);
        mpq_set_si(rhi_q, 501 + i, 10000); mpq_canonicalize(rhi_q);
        step2_certify_collar_cell_adaptive(&cell, &cfg, &ew, rlo_q, rhi_q, 4);
        if (i == 0 || mpfr_greater_p(cell.tau.hi, tau_collar.hi)) {
            worst_collar_idx = i;
        }
        iv_max(&tau_collar, &tau_collar, &cell.tau);
    }
    mpq_clear(rlo_q); mpq_clear(rhi_q);

    /* Stratum: Outer tube [11/100, 3/25] (d1 >= 11/100, d2,d3 >= 13/100) */
    iv_t d1_m, d2_m;
    iv_init(&d1_m); iv_init(&d2_m);
    iv_set_frac_si(&d1_m, 11, 100);
    iv_set_frac_si(&d2_m, 13, 100);
    step2_certify_exterior_band(&outer_b, &cfg, &ew, &d1_m, &d2_m);
    iv_set(&tau_outer, &outer_b.tau);

    /* Stratum: Far exterior R >= 3/25 (split [3/25, 1/8] U [1/8, 1/2]) */
    iv_set_frac_si(&d1_m, 3, 25);
    iv_set_frac_si(&d2_m, 1, 8);
    step2_certify_exterior_band(&far_a, &cfg, &ew, &d1_m, &d2_m);

    iv_set_frac_si(&d1_m, 1, 8);
    iv_set_frac_si(&d2_m, 1, 8);
    step2_certify_exterior_band(&far_b, &cfg, &ew, &d1_m, &d2_m);

    iv_max(&tau_far, &far_a.tau, &far_b.tau);

    /* Global defect D_0 = max(tau_core, tau_collar, tau_outer, tau_far) for \tilde{u} \equiv 0 */
    iv_max(&d0_cert, &tau_core, &tau_collar);
    iv_max(&d0_cert, &d0_cert, &tau_outer);
    iv_max(&d0_cert, &d0_cert, &tau_far);
    iv_up_point(&d0_cert, &d0_cert);

    /* Also verify Step 2 recorded sqrt(TAU2_EXT_ALL) satisfies the same target cap 3/100000 */
    iv_require_lt_exact(&d0_cert,   "3/100000", "Step 4 D0_cert < 3/100000");
    iv_require_lt_exact(&step2_tau, "3/100000", "Step 2 sqrt(TAU2_EXT_ALL) < 3/100000");

    /* 4. Format exact upward-rounded canonical rationals and decimals */
    char q_d0[96], q_col[96], q_out[96], q_far[96];
    char d_d0[64], d_col[64], d_out[64], d_far[64], d_s2[64];
    iv_format_q_ceil(&d0_cert,    18, q_d0,  sizeof(q_d0));
    iv_format_q_ceil(&tau_collar, 18, q_col, sizeof(q_col));
    iv_format_q_ceil(&tau_outer,  18, q_out, sizeof(q_out));
    iv_format_q_ceil(&tau_far,    18, q_far, sizeof(q_far));

    /* Re-verify formatted canonical rational q_d0 itself satisfies q_d0 <= 3/100000! */
    {
        mpq_t q_emitted, q_cap;
        mpq_init(q_emitted); mpq_init(q_cap);
        iv_require(mpq_set_str(q_emitted, q_d0, 10) == 0, "parse emitted D0_CERT_Q");
        mpq_canonicalize(q_emitted);
        mpq_set_si(q_cap, 3, 100000);
        mpq_canonicalize(q_cap);
        iv_require(mpq_cmp(q_emitted, q_cap) <= 0, "emitted D0_CERT_Q <= D0_CAP_Q");
        mpq_clear(q_emitted); mpq_clear(q_cap);
    }

    iv_format_ceil(&d0_cert,    15, d_d0,  sizeof(d_d0));
    iv_format_ceil(&tau_collar, 15, d_col, sizeof(d_col));
    iv_format_ceil(&tau_outer,  15, d_out, sizeof(d_out));
    iv_format_ceil(&tau_far,    15, d_far, sizeof(d_far));
    iv_format_ceil(&step2_tau,  15, d_s2,  sizeof(d_s2));

    /* 5. Write data/step04_trial_a300.dat matching contracts/step04_contract.md */
    FILE *dfp = fopen(dat_out, "w");
    iv_require(dfp != NULL, "open step04_trial_a300.dat for write");
    fprintf(dfp, "A_SCALE 1/300\n");
    fprintf(dfp, "TRIAL_KIND ZERO_SMOOTH_EXACT\n");
    fprintf(dfp, "W_EXACT_Q 0/1\n");
    fprintf(dfp, "D0_CERT_Q %s\n", q_d0);
    fprintf(dfp, "D0_CAP_Q 3/100000\n");
    fprintf(dfp, "STRATUM_CORE_Q 0/1\n");
    fprintf(dfp, "STRATUM_COLLAR_Q %s\n", q_col);
    fprintf(dfp, "STRATUM_OUTER_TUBE_Q %s\n", q_out);
    fprintf(dfp, "STRATUM_FAR_EXT_Q %s\n", q_far);
    fclose(dfp);

    /* 6. Write human-readable JSON summary */
    FILE *jfp = fopen(json_out, "w");
    iv_require(jfp != NULL, "open step04_summary_a300.json for write");
    fprintf(jfp, "{\n");
    fprintf(jfp, "  \"scale\": \"1/300\",\n");
    fprintf(jfp, "  \"trial_kind\": \"ZERO_SMOOTH_EXACT\",\n");
    fprintf(jfp, "  \"interface_premises_count\": 0,\n");
    fprintf(jfp, "  \"W_EXACT_Q\": \"0/1\",\n");
    fprintf(jfp, "  \"D0_CERT_Q\": \"%s\",\n", q_d0);
    fprintf(jfp, "  \"D0_CERT_dec\": \"%s\",\n", d_d0);
    fprintf(jfp, "  \"D0_CAP_Q\": \"3/100000\",\n");
    fprintf(jfp, "  \"D0_CAP_dec\": \"0.000030\",\n");
    fprintf(jfp, "  \"step2_sqrt_tau2_dec\": \"%s\",\n", d_s2);
    fprintf(jfp, "  \"worst_collar_cell_index\": %d,\n", worst_collar_idx);
    fprintf(jfp, "  \"strata\": {\n");
    fprintf(jfp, "    \"core_q\": \"0/1\",\n");
    fprintf(jfp, "    \"collar_q\": \"%s\",\n", q_col);
    fprintf(jfp, "    \"collar_dec\": \"%s\",\n", d_col);
    fprintf(jfp, "    \"outer_tube_q\": \"%s\",\n", q_out);
    fprintf(jfp, "    \"outer_tube_dec\": \"%s\",\n", d_out);
    fprintf(jfp, "    \"far_ext_q\": \"%s\",\n", q_far);
    fprintf(jfp, "    \"far_ext_dec\": \"%s\"\n", d_far);
    fprintf(jfp, "  }\n");
    fprintf(jfp, "}\n");
    fclose(jfp);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double elapsed = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);

    printf("[Step 4 Clean-Room Zero-Trial MPFR-192, a=1/300, %.3fs]\n", elapsed);
    printf("  Trial two-form:  u_tilde === 0 in C^inf_inv(M, E) (0 seams, 0 premises)\n");
    printf("  W = N_s(du_tilde) == 0/1 (exact)\n");
    printf("  Stratum Core       [1/300, 1/20]   : |tau|_g == 0\n");
    printf("  Stratum Collar     [1/20, 11/100]  : |tau|_g <= %s (worst cell %d)\n", d_col, worst_collar_idx);
    printf("  Stratum Outer Tube [11/100, 3/25]  : |tau|_g <= %s\n", d_out);
    printf("  Stratum Far Ext    [3/25, 1/2]     : |tau|_g <= %s\n", d_far);
    printf("  D0_cert            sup_M |tau|_g   <= %s < 0.000030 (3/100000)\n", d_d0);
    printf("STEP4_CLEANROOM_A300=CERTIFIED\n");

    iv_clear(&d1_m); iv_clear(&d2_m);
    cell_bounds_clear(&cell); cell_bounds_clear(&outer_b);
    cell_bounds_clear(&far_a); cell_bounds_clear(&far_b);
    iv_clear(&tau_core); iv_clear(&tau_collar); iv_clear(&tau_outer); iv_clear(&tau_far);
    iv_clear(&d0_cert); iv_clear(&step2_tau);
    ewald_clear(&ew);
    collar_cfg_clear(&cfg);
    return 0;
}
