/*
 * Clean-Room Outward-Rounded MPFR-192 Step 1 & Step 3 Certifier for a = 1/300.
 *
 * Reads ALL Step 2 geometry caps directly from data/step02_jets_a300.dat (freshly produced
 * by step02_jets/cert_step02_jets_a300.c; ZERO legacy archived inputs!) and certifies:
 *   1. Step 1 exact Taylor constants: c = sqrt(107/9), GL^+(7) k^13 bound < 15 (= H3_a300),
 *      and directional parallel-transport rate |tau|_g = sqrt(TAU2_EXT_ALL) < beta_a300.
 *   2. Step 3 global L^2-coercivity Q(u,u) >= 76.5 ||u||_{L^2(g)}^2
 *      (core floor 16*pi^2 - 256/675 and exterior Bochner floor).
 *   3. Step 3 volumes (V_cell, V_quot) and all Corollary 3.3(a) and 3.3(b) H^1/L^2/L^1 bounds.
 *
 * Writes data/step01_03_summary_a300.json with exact canonical rationals for downstream steps.
 *
 * Compile: clang -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/include -Icommon \
 *          step01_03_mpfr/cert_step01_03_a300.c -o /tmp/cert_step01_03_a300 -L/opt/homebrew/lib -lmpfr -lgmp
 * NEVER compile with -ffast-math.
 */

#define _POSIX_C_SOURCE 200809L
#include "../common/mpfr_iv.h"
#include <time.h>

typedef struct {
    iv_t a_scale, b_core;
    iv_t kg, kf, Gamma, Rm, tau2, delta_far;
    int n_jets;
} step2_header_t;

static void load_step2_header(step2_header_t *h, const char *path) {
    FILE *fp = fopen(path, "r");
    iv_require(fp != NULL, "open step02_jets_a300.dat");
    iv_init(&h->a_scale); iv_init(&h->b_core);
    iv_init(&h->kg); iv_init(&h->kf); iv_init(&h->Gamma);
    iv_init(&h->Rm); iv_init(&h->tau2); iv_init(&h->delta_far);
    h->n_jets = 0;

    char key[64], s1[256];
    unsigned int mask = 0U;
    while (fscanf(fp, "%63s", key) == 1) {
        if (strcmp(key, "A_SCALE") == 0)       { iv_require(fscanf(fp, "%255s", s1) == 1, key); iv_set_str(&h->a_scale, s1); mask |= 1U << 0; }
        else if (strcmp(key, "B_CORE") == 0)   { iv_require(fscanf(fp, "%255s", s1) == 1, key); iv_set_str(&h->b_core, s1); mask |= 1U << 1; }
        else if (strcmp(key, "K_EXT_ALL") == 0){ iv_require(fscanf(fp, "%255s", s1) == 1, key); iv_set_str(&h->kg, s1); mask |= 1U << 2; }
        else if (strcmp(key, "K_FAR") == 0)    { iv_require(fscanf(fp, "%255s", s1) == 1, key); iv_set_str(&h->kf, s1); mask |= 1U << 3; }
        else if (strcmp(key, "GAMMA_EXT_ALL") == 0){ iv_require(fscanf(fp, "%255s", s1) == 1, key); iv_set_str(&h->Gamma, s1); mask |= 1U << 4; }
        else if (strcmp(key, "RM_EXT_ALL") == 0)   { iv_require(fscanf(fp, "%255s", s1) == 1, key); iv_set_str(&h->Rm, s1); mask |= 1U << 5; }
        else if (strcmp(key, "TAU2_EXT_ALL") == 0) { iv_require(fscanf(fp, "%255s", s1) == 1, key); iv_set_str(&h->tau2, s1); mask |= 1U << 6; }
        else if (strcmp(key, "DELTA_FAR") == 0)    { iv_require(fscanf(fp, "%255s", s1) == 1, key); iv_set_str(&h->delta_far, s1); mask |= 1U << 7; }
        else if (strcmp(key, "N_JETS") == 0)       { iv_require(fscanf(fp, "%d", &h->n_jets) == 1, key); mask |= 1U << 8; break; }
        else { iv_require(0, "unexpected header key in step02 dat"); }
    }
    fclose(fp);
    iv_require(mask == ((1U << 9) - 1U), "all Step 2 header keys loaded");
    iv_require(h->n_jets == 602, "expected 602 contiguous cells");
}

static void clear_step2_header(step2_header_t *h) {
    iv_clear(&h->a_scale); iv_clear(&h->b_core);
    iv_clear(&h->kg); iv_clear(&h->kf); iv_clear(&h->Gamma);
    iv_clear(&h->Rm); iv_clear(&h->tau2); iv_clear(&h->delta_far);
}

int main(int argc, char **argv) {
    const char *step2_path = (argc >= 2) ? argv[1] : "data/step02_jets_a300.dat";
    const char *json_out   = (argc >= 3) ? argv[2] : "data/step01_03_summary_a300.json";

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    step2_header_t h;
    load_step2_header(&h, step2_path);

    /* Verify exact far-region positivity relation k_f^3 * (1 - 2*delta_far) >= 1 */
    iv_t one, two, kf3, om2df, chk;
    iv_init(&one); iv_init(&two); iv_init(&kf3); iv_init(&om2df); iv_init(&chk);
    iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_pow_ui(&kf3, &h.kf, 3);
    iv_mul(&om2df, &two, &h.delta_far); iv_sub(&om2df, &one, &om2df);
    iv_mul(&chk, &kf3, &om2df);
    iv_require_ge_exact(&chk, "1", "k_f^3 * (1 - 2*delta_far) >= 1");

    /* ---------------- STEP 1: Taylor Constants ---------------- */
    iv_t gram2, c_val, gram3, q4950, gl_fac, gl_h3, tau_norm;
    iv_init(&gram2); iv_init(&c_val); iv_init(&gram3);
    iv_init(&q4950); iv_init(&gl_fac); iv_init(&gl_h3); iv_init(&tau_norm);

    iv_set_frac_si(&gram2, 107, 9);
    iv_sqrt(&c_val, &gram2);
    iv_require_lt_exact(&c_val, "3448027/1000000", "c = sqrt(107/9) < 3.448027");

    iv_set_frac_si(&gram3, 4618, 27);
    iv_sqrt(&gl_h3, &gram3);
    iv_set_frac_si(&q4950, 49, 50);
    iv_pow_frac_si(&gl_fac, &q4950, -13, 3);
    iv_mul(&gl_h3, &gl_h3, &gl_fac);
    iv_require_lt_exact(&gl_h3, "15", "GL^+(7) k^13 transfer < 15");

    iv_sqrt(&tau_norm, &h.tau2);
    iv_require_lt_exact(&tau_norm, "3/100000", "|tau|_g < 0.000030 at a=1/300");

    /* ---------------- STEP 3: Global L^2-Coercivity ---------------- */
    iv_t pi, c3, c4, c48, c128, s2, s7, c52, s52;
    iv_t a4, b6, shift, core_lo, charge, tau2_3, q_flat, g_term, bracket, kg24, ext_lo, lam;
    iv_init(&pi); iv_init(&c3); iv_init(&c4); iv_init(&c48); iv_init(&c128);
    iv_init(&s2); iv_init(&s7); iv_init(&c52); iv_init(&s52);
    iv_init(&a4); iv_init(&b6); iv_init(&shift); iv_init(&core_lo);
    iv_init(&charge); iv_init(&tau2_3); iv_init(&q_flat); iv_init(&g_term);
    iv_init(&bracket); iv_init(&kg24); iv_init(&ext_lo); iv_init(&lam);

    iv_pi(&pi);
    iv_set_si(&c3, 3); iv_set_si(&c4, 4); iv_set_si(&c48, 48); iv_set_si(&c128, 128);
    iv_sqrt(&s2, &two);
    iv_set_si(&s7, 7); iv_sqrt(&s7, &s7);
    iv_set_frac_si(&c52, 5, 2); iv_sqrt(&s52, &c52);

    /* Core floor: 16*pi^2 - 48*a^4/b^6 */
    iv_mul(&core_lo, &c4, &pi); iv_sqr(&core_lo, &core_lo);
    iv_pow_ui(&a4, &h.a_scale, 4);
    iv_pow_ui(&b6, &h.b_core, 6);
    iv_mul(&shift, &c48, &a4); iv_div(&shift, &shift, &b6);
    iv_sub(&core_lo, &core_lo, &shift);

    /* Exterior floor: kg^-24 * (4*pi/sqrt(2) - 2*sqrt(7)*Gamma)^2 - (sqrt(5/2)*Rm + tau2/3) */
    iv_mul(&charge, &s52, &h.Rm);
    iv_div(&tau2_3, &h.tau2, &c3);
    iv_add(&charge, &charge, &tau2_3);

    iv_mul(&q_flat, &c4, &pi); iv_div(&q_flat, &q_flat, &s2);
    iv_mul(&g_term, &two, &s7); iv_mul(&g_term, &g_term, &h.Gamma);
    iv_sub(&bracket, &q_flat, &g_term);
    iv_require(mpfr_sgn(bracket.lo) > 0, "4*pi/sqrt(2) - 2*sqrt(7)*Gamma > 0");
    iv_sqr(&bracket, &bracket);
    iv_pow_ui(&kg24, &h.kg, 24);
    iv_div(&ext_lo, &bracket, &kg24);
    iv_sub(&ext_lo, &ext_lo, &charge);

    /* Certify coercivity floor lambda = 76.5 = 153/2 */
    iv_set_frac_si(&lam, 153, 2);
    iv_require(mpfr_greater_p(core_lo.lo, ext_lo.hi), "core_lo > ext_lo");
    iv_require_ge_exact(&ext_lo, "153/2", "Step 3 exterior coercivity floor >= 76.5");

    /* ---------------- STEP 3: Volumes & Corollary 3.3(a),(b) ---------------- */
    iv_t kg7, kf7, v_cell, r_far, r_far4, c24, pi2, f_tube, c8, diff7, v_quot;
    iv_t dup, du_l2, sqrt_q_a, u_l2_a, grad_ext_a;
    iv_t sqrt_q_b, u_l2_b, u_l1_b, tmp;
    iv_init(&kg7); iv_init(&kf7); iv_init(&v_cell);
    iv_init(&r_far); iv_init(&r_far4); iv_init(&c24); iv_init(&pi2); iv_init(&f_tube);
    iv_init(&c8); iv_init(&diff7); iv_init(&v_quot);
    iv_init(&dup); iv_init(&du_l2); iv_init(&sqrt_q_a); iv_init(&u_l2_a); iv_init(&grad_ext_a);
    iv_init(&sqrt_q_b); iv_init(&u_l2_b); iv_init(&u_l1_b); iv_init(&tmp);

    iv_pow_ui(&kg7, &h.kg, 7);
    iv_pow_ui(&kf7, &h.kf, 7);
    iv_div(&v_cell, &kg7, &c128);

    /* 8 * V_quot <= kf^7 + 24*pi^2*(3/25)^4 * (kg^7 - kf^7) */
    iv_set_frac_si(&r_far, 3, 25); iv_pow_ui(&r_far4, &r_far, 4);
    iv_set_si(&c24, 24); iv_sqr(&pi2, &pi);
    iv_mul(&f_tube, &c24, &pi2); iv_mul(&f_tube, &f_tube, &r_far4);
    iv_sub(&diff7, &kg7, &kf7);
    iv_mul(&tmp, &f_tube, &diff7);
    iv_add(&v_quot, &kf7, &tmp);
    iv_set_si(&c8, 8);
    iv_div(&v_quot, &v_quot, &c8);

    /* Cor. 3.3(a): unit differentiated load ||omega||_inf <= 1 on lifted half-period cell:
     *   dup = 1 + tau2 / (3 * lam)
     *   ||du||_2 <= sqrt(dup * V_cell)  ?  Wait: exact Lax-Milgram derivation!
     *   Q(u, u) = -(omega, du)_g <= sqrt(V_cell) * ||du||_2 <= sqrt(V_cell) * sqrt(dup * Q(u,u))
     *   => sqrt(Q(u,u)) <= sqrt(dup * V_cell),
     *   => ||du||_2 <= sqrt(dup) * sqrt(Q(u,u)) <= dup * sqrt(V_cell),
     *   => ||u||_2 <= sqrt(Q(u,u)) / sqrt(lam),
     *   => ||nabla u||_{L^2(Omega)} <= sqrt(Q(u,u) + charge * ||u||_2^2). */
    iv_mul(&tmp, &c3, &lam);
    iv_div(&dup, &h.tau2, &tmp);
    iv_add(&dup, &one, &dup);

    iv_mul(&tmp, &dup, &v_cell);
    iv_sqrt(&sqrt_q_a, &tmp);
    iv_sqrt(&tmp, &dup); iv_mul(&du_l2, &tmp, &sqrt_q_a);
    iv_sqrt(&tmp, &lam); iv_div(&u_l2_a, &sqrt_q_a, &tmp);
    iv_sqr(&tmp, &u_l2_a); iv_mul(&tmp, &charge, &tmp);
    iv_sqr(&grad_ext_a, &sqrt_q_a); iv_add(&grad_ext_a, &grad_ext_a, &tmp);
    iv_sqrt(&grad_ext_a, &grad_ext_a);

    /* Cor. 3.3(b): unit plain load ||c||_inf <= 1 on full quotient M:
     *   Q(u, u) = (c, u)_g <= sqrt(V_quot) * ||u||_2 <= sqrt(V_quot / lam) * sqrt(Q(u,u))
     *   => sqrt(Q(u,u)) <= sqrt(V_quot / lam),
     *   => ||u||_2 <= sqrt(V_quot) / lam,
     *   => ||u||_1 <= sqrt(V_quot) * ||u||_2 <= V_quot / lam. */
    iv_div(&tmp, &v_quot, &lam); iv_sqrt(&sqrt_q_b, &tmp);
    iv_sqrt(&tmp, &v_quot); iv_div(&u_l2_b, &tmp, &lam);
    iv_div(&u_l1_b, &v_quot, &lam);

    /* Print & write summary JSON */
    char dc[64], dh3[64], dtau[64], dcore[64], dext[64], dvcell[64], dvquot[64];
    char dqa[64], dua[64], ddua[64], dga[64], dqb[64], dub[64], du1b[64];
    char qtau[96], qvcell[96], qvquot[96];
    iv_format_ceil(&c_val, 15, dc, sizeof(dc));
    iv_format_ceil(&gl_h3, 15, dh3, sizeof(dh3));
    iv_format_ceil(&tau_norm, 15, dtau, sizeof(dtau));
    iv_format_floor(&core_lo, 15, dcore, sizeof(dcore));
    iv_format_floor(&ext_lo, 15, dext, sizeof(dext));
    iv_format_ceil(&v_cell, 15, dvcell, sizeof(dvcell));
    iv_format_ceil(&v_quot, 15, dvquot, sizeof(dvquot));
    iv_format_ceil(&sqrt_q_a, 15, dqa, sizeof(dqa));
    iv_format_ceil(&u_l2_a, 15, dua, sizeof(dua));
    iv_format_ceil(&du_l2, 15, ddua, sizeof(ddua));
    iv_format_ceil(&grad_ext_a, 15, dga, sizeof(dga));
    iv_format_ceil(&sqrt_q_b, 15, dqb, sizeof(dqb));
    iv_format_ceil(&u_l2_b, 15, dub, sizeof(dub));
    iv_format_ceil(&u_l1_b, 15, du1b, sizeof(du1b));
    iv_format_q_ceil(&tau_norm, 15, qtau, sizeof(qtau));
    iv_format_q_ceil(&v_cell, 15, qvcell, sizeof(qvcell));
    iv_format_q_ceil(&v_quot, 15, qvquot, sizeof(qvquot));

    FILE *jfp = fopen(json_out, "w");
    iv_require(jfp != NULL, "open step01_03_summary_a300.json");
    fprintf(jfp, "{\n");
    fprintf(jfp, "  \"scale\": \"1/300\",\n");
    fprintf(jfp, "  \"step1_c_ceil\": \"%s\",\n", dc);
    fprintf(jfp, "  \"step1_H3_GL7_ceil\": \"%s\",\n", dh3);
    fprintf(jfp, "  \"step1_H3_cap_q\": \"15/1\",\n");
    fprintf(jfp, "  \"step1_tau_norm_ceil\": \"%s\",\n", dtau);
    fprintf(jfp, "  \"step1_beta_min_q\": \"%s\",\n", qtau);
    fprintf(jfp, "  \"step3_core_floor\": \"%s\",\n", dcore);
    fprintf(jfp, "  \"step3_ext_floor\": \"%s\",\n", dext);
    fprintf(jfp, "  \"step3_lambda_certified_q\": \"153/2\",\n");
    fprintf(jfp, "  \"V_cell_ceil\": \"%s\",\n", dvcell);
    fprintf(jfp, "  \"V_cell_q\": \"%s\",\n", qvcell);
    fprintf(jfp, "  \"V_quot_ceil\": \"%s\",\n", dvquot);
    fprintf(jfp, "  \"V_quot_q\": \"%s\",\n", qvquot);
    fprintf(jfp, "  \"cor33a_diff_load\": {\"sqrt_Q\": \"%s\", \"u_L2\": \"%s\", \"du_L2\": \"%s\", \"grad_ext_L2\": \"%s\"},\n",
            dqa, dua, ddua, dga);
    fprintf(jfp, "  \"cor33b_plain_load\": {\"sqrt_Q\": \"%s\", \"u_L2\": \"%s\", \"u_L1\": \"%s\"}\n",
            dqb, dub, du1b);
    fprintf(jfp, "}\n");
    fclose(jfp);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double elapsed = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);

    printf("[Step 1 Taylor MPFR-192, a=1/300, %.4fs]\n", elapsed);
    printf("  c <= %s < 3.448027 | H3_GL7 <= %s < 15 | |tau|_g <= %s < 0.000030\n", dc, dh3, dtau);
    printf("[Step 3 Coercivity & Energy MPFR-192, a=1/300]\n");
    printf("  core_floor >= %s | ext_floor >= %s > 76.5 (CERTIFIED!)\n", dcore, dext);
    printf("  V_cell <= %s | V_quot <= %s\n", dvcell, dvquot);
    printf("  Cor 3.3(a): sqrtQ <= %s | ||u||_2 <= %s | ||du||_2 <= %s | ||grad_ext||_2 <= %s\n", dqa, dua, ddua, dga);
    printf("  Cor 3.3(b): sqrtQ <= %s | ||u||_2 <= %s | ||u||_1 <= %s\n", dqb, dub, du1b);
    printf("STEP1_AND_STEP3_CLEANROOM_A300=CERTIFIED\n");

    clear_step2_header(&h);
    iv_clear(&one); iv_clear(&two); iv_clear(&kf3); iv_clear(&om2df); iv_clear(&chk);
    iv_clear(&gram2); iv_clear(&c_val); iv_clear(&gram3);
    iv_clear(&q4950); iv_clear(&gl_fac); iv_clear(&gl_h3); iv_clear(&tau_norm);
    iv_clear(&pi); iv_clear(&c3); iv_clear(&c4); iv_clear(&c48); iv_clear(&c128);
    iv_clear(&s2); iv_clear(&s7); iv_clear(&c52); iv_clear(&s52);
    iv_clear(&a4); iv_clear(&b6); iv_clear(&shift); iv_clear(&core_lo);
    iv_clear(&charge); iv_clear(&tau2_3); iv_clear(&q_flat); iv_clear(&g_term);
    iv_clear(&bracket); iv_clear(&kg24); iv_clear(&ext_lo); iv_clear(&lam);
    iv_clear(&kg7); iv_clear(&kf7); iv_clear(&v_cell);
    iv_clear(&r_far); iv_clear(&r_far4); iv_clear(&c24); iv_clear(&pi2); iv_clear(&f_tube);
    iv_clear(&c8); iv_clear(&diff7); iv_clear(&v_quot);
    iv_clear(&dup); iv_clear(&du_l2); iv_clear(&sqrt_q_a); iv_clear(&u_l2_a); iv_clear(&grad_ext_a);
    iv_clear(&sqrt_q_b); iv_clear(&u_l2_b); iv_clear(&u_l1_b); iv_clear(&tmp);
    return 0;
}
