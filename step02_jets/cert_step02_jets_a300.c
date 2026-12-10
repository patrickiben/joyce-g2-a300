/*
 * Clean-Room Outward-Rounded MPFR-192 Step 2 Physical Jet Cover Certifier (a = 1/300).
 *
 * Certifies strict positivity and physical metric/Christoffel/Riemann/torsion caps
 * across 100% of Omega = {R >= 1/20} using:
 *   - 600 contiguous closed collar cells partitioning [1/20, 11/100] (width 1/10000)
 *   - Outer tube cell [11/100, 3/25] (d1 >= 11/100, d2,d3 >= 13/100)
 *   - Far exterior cell [3/25, 8/1] (split rigorously into [3/25, 1/8] and [1/8, 1/2])
 *
 * Writes exact upward-rounded canonical rational outputs to:
 *   - data/step02_jets_a300.dat
 *   - data/step02_summary_a300.json
 *
 * Compile: clang -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/include \
 *          step02_jets/cert_step02_jets_a300.c -o /tmp/cert_step02_jets_a300 -L/opt/homebrew/lib -lmpfr -lgmp
 * NEVER compile with -ffast-math.
 */

#define _POSIX_C_SOURCE 200809L
#include "collar_phi_jets.h"
#include <time.h>

#define N_COLLAR_CELLS 600

static void write_cell_row(FILE *fp, const char *lo_s, const char *hi_s, const step2_cell_bounds_t *b) {
    char q_d0[96], q_d1[96], q_d2[96], q_c0[96], q_c1[96], q_c2[96], q_k[96], q_G[96], q_R[96], q_t2[96];
    iv_format_q_ceil(&b->d0_phi, 18, q_d0, sizeof(q_d0));
    iv_format_q_ceil(&b->d1_phi, 18, q_d1, sizeof(q_d1));
    iv_format_q_ceil(&b->d2_phi, 15, q_d2, sizeof(q_d2));
    iv_format_q_ceil(&b->c0_g,   18, q_c0, sizeof(q_c0));
    iv_format_q_ceil(&b->c1_g,   18, q_c1, sizeof(q_c1));
    iv_format_q_ceil(&b->c2_g,   15, q_c2, sizeof(q_c2));
    iv_format_q_ceil(&b->k_g,    15, q_k,  sizeof(q_k));
    iv_format_q_ceil(&b->Gamma,  15, q_G,  sizeof(q_G));
    iv_format_q_ceil(&b->Rm,     15, q_R,  sizeof(q_R));
    iv_format_q_ceil(&b->tau2,   18, q_t2, sizeof(q_t2));
    fprintf(fp, "JET %s %s %s %s %s %s %s %s %s %s %s %s\n",
            lo_s, hi_s, q_d0, q_d1, q_d2, q_c0, q_c1, q_c2, q_k, q_G, q_R, q_t2);
}

int main(int argc, char **argv) {
    const char *cfg_path = (argc >= 2) ? argv[1] : "data/phi_a300_collar_coeffs.dat";
    const char *dat_out  = (argc >= 3) ? argv[2] : "data/step02_jets_a300.dat";
    const char *json_out = (argc >= 4) ? argv[3] : "data/step02_summary_a300.json";

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    collar_cfg_t cfg;
    ewald_ctx_t ew;
    collar_cfg_load(&cfg, cfg_path);
    ewald_init(&ew);

    step2_cell_bounds_t collar_cells[N_COLLAR_CELLS];
    step2_cell_bounds_t outer_cell, far_cell, far_a, far_b, glob_max;
    for (int i = 0; i < N_COLLAR_CELLS; i++) cell_bounds_init(&collar_cells[i]);
    cell_bounds_init(&outer_cell);
    cell_bounds_init(&far_cell);
    cell_bounds_init(&far_a);
    cell_bounds_init(&far_b);
    cell_bounds_init(&glob_max);

    /* 1. Sweep all 600 contiguous collar cells [500/10000, 1100/10000] */
    mpq_t rlo_q, rhi_q;
    mpq_init(rlo_q); mpq_init(rhi_q);
    int worst_k_idx = -1, worst_G_idx = -1, worst_R_idx = -1, worst_t_idx = -1;
    for (int i = 0; i < N_COLLAR_CELLS; i++) {
        mpq_set_si(rlo_q, 500 + i, 10000); mpq_canonicalize(rlo_q);
        mpq_set_si(rhi_q, 501 + i, 10000); mpq_canonicalize(rhi_q);
        step2_certify_collar_cell_adaptive(&collar_cells[i], &cfg, &ew, rlo_q, rhi_q, 4);
        if (i == 0 || mpfr_greater_p(collar_cells[i].k_g.hi, glob_max.k_g.hi)) worst_k_idx = i;
        if (i == 0 || mpfr_greater_p(collar_cells[i].Gamma.hi, glob_max.Gamma.hi)) worst_G_idx = i;
        if (i == 0 || mpfr_greater_p(collar_cells[i].Rm.hi, glob_max.Rm.hi)) worst_R_idx = i;
        if (i == 0 || mpfr_greater_p(collar_cells[i].tau2.hi, glob_max.tau2.hi)) worst_t_idx = i;
        cell_bounds_max_into(&glob_max, &collar_cells[i]);
    }
    mpq_clear(rlo_q); mpq_clear(rhi_q);

    /* 2. Outer tube [11/100, 3/25]: d1 >= 11/100, d2,d3 >= 1/4 - 3/25 = 13/100 */
    iv_t d1_m, d2_m;
    iv_init(&d1_m); iv_init(&d2_m);
    iv_set_frac_si(&d1_m, 11, 100);
    iv_set_frac_si(&d2_m, 13, 100);
    step2_certify_exterior_band(&outer_cell, &cfg, &ew, &d1_m, &d2_m);
    cell_bounds_max_into(&glob_max, &outer_cell);

    /* 3. Far exterior R >= 3/25: split rigorously into [3/25, 1/8] (d1>=3/25, d2>=1/8)
     *    and [1/8, 1/2] (d1>=1/8, d2>=1/8) and take componentwise max! */
    iv_set_frac_si(&d1_m, 3, 25);
    iv_set_frac_si(&d2_m, 1, 8);
    step2_certify_exterior_band(&far_a, &cfg, &ew, &d1_m, &d2_m);

    iv_set_frac_si(&d1_m, 1, 8);
    iv_set_frac_si(&d2_m, 1, 8);
    step2_certify_exterior_band(&far_b, &cfg, &ew, &d1_m, &d2_m);

    cell_bounds_max_into(&far_cell, &far_a);
    cell_bounds_max_into(&far_cell, &far_b);
    cell_bounds_max_into(&glob_max, &far_cell);

    /* 4. Write exact canonical rational .dat output */
    FILE *fp = fopen(dat_out, "w");
    iv_require(fp != NULL, "open step02_jets_a300.dat for write");

    char q_kg[96], q_kf[96], q_G[96], q_R[96], q_t2[96], q_df[96];
    iv_format_q_ceil(&glob_max.k_g,   15, q_kg, sizeof(q_kg));
    iv_format_q_ceil(&far_cell.k_g,   15, q_kf, sizeof(q_kf));
    iv_format_q_ceil(&glob_max.Gamma, 15, q_G,  sizeof(q_G));
    iv_format_q_ceil(&glob_max.Rm,    15, q_R,  sizeof(q_R));
    iv_format_q_ceil(&glob_max.tau2,  18, q_t2, sizeof(q_t2));
    iv_format_q_ceil(&far_cell.d0_phi,18, q_df, sizeof(q_df));

    fprintf(fp, "A_SCALE 1/300\n");
    fprintf(fp, "B_CORE 1/20\n");
    fprintf(fp, "K_EXT_ALL %s\n", q_kg);
    fprintf(fp, "K_FAR %s\n", q_kf);
    fprintf(fp, "GAMMA_EXT_ALL %s\n", q_G);
    fprintf(fp, "RM_EXT_ALL %s\n", q_R);
    fprintf(fp, "TAU2_EXT_ALL %s\n", q_t2);
    fprintf(fp, "DELTA_FAR %s\n", q_df);
    fprintf(fp, "N_JETS %d\n", N_COLLAR_CELLS + 2);
    for (int i = 0; i < N_COLLAR_CELLS; i++) {
        char sl[32], sh[32];
        snprintf(sl, sizeof(sl), "%d/10000", 500 + i);
        snprintf(sh, sizeof(sh), "%d/10000", 501 + i);
        write_cell_row(fp, sl, sh, &collar_cells[i]);
    }
    write_cell_row(fp, "11/100", "3/25", &outer_cell);
    write_cell_row(fp, "3/25", "8/1", &far_cell);
    fclose(fp);

    /* 5. Write human-readable JSON summary */
    char d_kg[64], d_kf[64], d_G[64], d_R[64], d_t2[64], d_df[64], d_d0[64], d_d1[64], d_d2[64];
    iv_format_ceil(&glob_max.k_g,    15, d_kg, sizeof(d_kg));
    iv_format_ceil(&far_cell.k_g,    15, d_kf, sizeof(d_kf));
    iv_format_ceil(&glob_max.Gamma,  15, d_G,  sizeof(d_G));
    iv_format_ceil(&glob_max.Rm,     15, d_R,  sizeof(d_R));
    iv_format_ceil(&glob_max.tau2,   18, d_t2, sizeof(d_t2));
    iv_format_ceil(&far_cell.d0_phi, 18, d_df, sizeof(d_df));
    iv_format_ceil(&glob_max.d0_phi, 18, d_d0, sizeof(d_d0));
    iv_format_ceil(&glob_max.d1_phi, 15, d_d1, sizeof(d_d1));
    iv_format_ceil(&glob_max.d2_phi, 12, d_d2, sizeof(d_d2));

    FILE *jfp = fopen(json_out, "w");
    iv_require(jfp != NULL, "open step02_summary_a300.json for write");
    fprintf(jfp, "{\n");
    fprintf(jfp, "  \"scale\": \"1/300\",\n");
    fprintf(jfp, "  \"n_cells\": %d,\n", N_COLLAR_CELLS + 2);
    fprintf(jfp, "  \"K_EXT_ALL_q\": \"%s\",\n", q_kg);
    fprintf(jfp, "  \"K_EXT_ALL_dec\": \"%s\",\n", d_kg);
    fprintf(jfp, "  \"K_FAR_q\": \"%s\",\n", q_kf);
    fprintf(jfp, "  \"K_FAR_dec\": \"%s\",\n", d_kf);
    fprintf(jfp, "  \"GAMMA_EXT_ALL_q\": \"%s\",\n", q_G);
    fprintf(jfp, "  \"GAMMA_EXT_ALL_dec\": \"%s\",\n", d_G);
    fprintf(jfp, "  \"RM_EXT_ALL_q\": \"%s\",\n", q_R);
    fprintf(jfp, "  \"RM_EXT_ALL_dec\": \"%s\",\n", d_R);
    fprintf(jfp, "  \"TAU2_EXT_ALL_q\": \"%s\",\n", q_t2);
    fprintf(jfp, "  \"TAU2_EXT_ALL_dec\": \"%s\",\n", d_t2);
    fprintf(jfp, "  \"DELTA_FAR_q\": \"%s\",\n", q_df);
    fprintf(jfp, "  \"DELTA_FAR_dec\": \"%s\",\n", d_df);
    fprintf(jfp, "  \"worst_collar_cell_indices\": {\"k_g\": %d, \"Gamma\": %d, \"Rm\": %d, \"tau2\": %d}\n",
            worst_k_idx, worst_G_idx, worst_R_idx, worst_t_idx);
    fprintf(jfp, "}\n");
    fclose(jfp);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double elapsed = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);

    printf("[Step 2 Clean-Room MPFR-192, a=1/300, %d cells, %.3fs]\n", N_COLLAR_CELLS + 2, elapsed);
    printf("  max |phi-phi0|_0 <= %s | max |Dphi|_0 <= %s | max |D^2phi|_0 <= %s\n", d_d0, d_d1, d_d2);
    printf("  K_EXT_ALL        <= %s (worst collar cell %d)\n", d_kg, worst_k_idx);
    printf("  K_FAR            <= %s (DELTA_FAR <= %s)\n", d_kf, d_df);
    printf("  GAMMA_EXT_ALL    <= %s (worst collar cell %d)\n", d_G, worst_G_idx);
    printf("  RM_EXT_ALL       <= %s (worst collar cell %d)\n", d_R, worst_R_idx);
    printf("  TAU2_EXT_ALL     <= %s (worst collar cell %d)\n", d_t2, worst_t_idx);
    printf("STEP2_CLEANROOM_A300=CERTIFIED\n");

    iv_clear(&d1_m); iv_clear(&d2_m);
    for (int i = 0; i < N_COLLAR_CELLS; i++) cell_bounds_clear(&collar_cells[i]);
    cell_bounds_clear(&outer_cell); cell_bounds_clear(&far_cell);
    cell_bounds_clear(&far_a); cell_bounds_clear(&far_b); cell_bounds_clear(&glob_max);
    ewald_clear(&ew);
    collar_cfg_clear(&cfg);
    return 0;
}
