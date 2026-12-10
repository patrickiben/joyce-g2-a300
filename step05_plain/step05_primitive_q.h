/*
 * Clean-Room Outward-Rounded MPFR-192 Step 5 Primitive & Collar/Exterior Bounds (a = 1/300).
 *
 * Consumes ONLY:
 *   - data/step02_jets_a300.dat (Phase 1 certified 602-cell cover of Omega = {R >= 1/20})
 *   - data/step01_03_summary_a300.json (Phase 1 certified lambda = 153/2, V_quot, V_cell)
 *
 * Certifies 100% from scratch (ZERO archived inputs):
 *   1. Home-relative collar caps (c_*, j_*, j_2(0.10), j_2(1/8)) via outward-rounded
 *      triangle inequality against exact closed-form Eguchi-Hanson phi_EH(R) on [1/20, 1/8],
 *      where R_global == R_home identically by Prop. 2.1 (axis separation >= 1/4).
 *   2. Padded-domain PDE coefficients (B_pde, C_pde, Lambda_pde, tau_*, dtau_*) on {R >= 9/200}.
 *   3. Exact flat-torus Green representation on T^7_{1/2} = (R/(1/2 Z))^7 for x_* in {R_global >= 1/8},
 *      certifying A_{1/8} = sup_{R_global >= 1/8} |Ac|_g from Corollary 3.3(b) and U_{0.045}.
 */

#ifndef G2_A300_STEP05_PRIMITIVE_Q_H
#define G2_A300_STEP05_PRIMITIVE_Q_H

#include "../common/mpfr_iv.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static inline void iv_set_q_str(iv_t *r, const char *s) {
    iv_set_str(r, s);
}

static inline void iv_max_ab(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_max(r, a, b);
}

static inline void iv_cbrt_inv(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_cbrt_inv");
    iv_require(mpfr_sgn(a->lo) > 0, "iv_cbrt_inv domain > 0");
    iv_t cb, one;
    iv_init(&cb); iv_init(&one);
    mpfr_cbrt(cb.lo, a->lo, MPFR_RNDD);
    mpfr_cbrt(cb.hi, a->hi, MPFR_RNDU);
    iv_set_si(&one, 1);
    iv_div(r, &one, &cb);
    iv_clear(&cb); iv_clear(&one);
}

static inline void iv_hypot(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_t sa, sb, s;
    iv_init(&sa); iv_init(&sb); iv_init(&s);
    iv_sqr(&sa, a);
    iv_sqr(&sb, b);
    iv_add(&s, &sa, &sb);
    iv_sqrt(r, &s);
    iv_clear(&sa); iv_clear(&sb); iv_clear(&s);
}

#define STEP5_MAX_JETS 610

typedef struct {
    mpq_t rlo_q, rhi_q;
    iv_t d0_phi, d1_phi, d2_phi;
    iv_t c0_g, c1_g, c2_g;
    iv_t k_g, Gamma, Rm, tau2;
} s5_jet_row_t;

typedef struct {
    iv_t r045, k_pad, G_pad, dtau_p, B_pde, C_pde, Lam_pde;
    iv_t a0125_const, a0125_u045_coef;
} s5_pde_pad_t;

typedef struct {
    int n_jets;
    s5_jet_row_t rows[STEP5_MAX_JETS];
    iv_t k_ext_all, k_far, gamma_ext_all, rm_ext_all, tau2_ext_all;
    iv_t lam, v_cell, v_quot;
    iv_t u_l2_quot, du_l2_cell, grad_ext_l2_cell, sqrt_q_plain_cell;
    /* Certified Step 5 primitive & scalar outputs */
    iv_t c_home, j_home, j2_010, j2_0125;
    iv_t A_0125, B_001, U_orb, U_005, U_045;
    iv_t grad_u_005, Q0_max, Q1_max;
    iv_t gmax_first_ext, az_princ_ext, k_guard, gamma_guard, amp_guard, dgInv_guard;
} s5_ctx_t;

static inline void s5_pde_pad_init(s5_pde_pad_t *p) {
    iv_init(&p->r045); iv_init(&p->k_pad); iv_init(&p->G_pad); iv_init(&p->dtau_p);
    iv_init(&p->B_pde); iv_init(&p->C_pde); iv_init(&p->Lam_pde);
    iv_init(&p->a0125_const); iv_init(&p->a0125_u045_coef);
}

static inline void s5_pde_pad_clear(s5_pde_pad_t *p) {
    iv_clear(&p->r045); iv_clear(&p->k_pad); iv_clear(&p->G_pad); iv_clear(&p->dtau_p);
    iv_clear(&p->B_pde); iv_clear(&p->C_pde); iv_clear(&p->Lam_pde);
    iv_clear(&p->a0125_const); iv_clear(&p->a0125_u045_coef);
}

static inline void s5_ctx_init(s5_ctx_t *ctx) {
    ctx->n_jets = 0;
    for (int i = 0; i < STEP5_MAX_JETS; i++) {
        mpq_init(ctx->rows[i].rlo_q); mpq_init(ctx->rows[i].rhi_q);
        iv_init(&ctx->rows[i].d0_phi); iv_init(&ctx->rows[i].d1_phi); iv_init(&ctx->rows[i].d2_phi);
        iv_init(&ctx->rows[i].c0_g); iv_init(&ctx->rows[i].c1_g); iv_init(&ctx->rows[i].c2_g);
        iv_init(&ctx->rows[i].k_g); iv_init(&ctx->rows[i].Gamma);
        iv_init(&ctx->rows[i].Rm); iv_init(&ctx->rows[i].tau2);
    }
    iv_init(&ctx->k_ext_all); iv_init(&ctx->k_far);
    iv_init(&ctx->gamma_ext_all); iv_init(&ctx->rm_ext_all); iv_init(&ctx->tau2_ext_all);
    iv_init(&ctx->lam); iv_init(&ctx->v_cell); iv_init(&ctx->v_quot);
    iv_init(&ctx->u_l2_quot); iv_init(&ctx->du_l2_cell);
    iv_init(&ctx->grad_ext_l2_cell); iv_init(&ctx->sqrt_q_plain_cell);
    iv_init(&ctx->c_home); iv_init(&ctx->j_home); iv_init(&ctx->j2_010); iv_init(&ctx->j2_0125);
    iv_init(&ctx->A_0125); iv_init(&ctx->B_001); iv_init(&ctx->U_orb);
    iv_init(&ctx->U_005); iv_init(&ctx->U_045);
    iv_init(&ctx->grad_u_005); iv_init(&ctx->Q0_max); iv_init(&ctx->Q1_max);
    iv_init(&ctx->gmax_first_ext); iv_init(&ctx->az_princ_ext);
    iv_init(&ctx->k_guard); iv_init(&ctx->gamma_guard);
    iv_init(&ctx->amp_guard); iv_init(&ctx->dgInv_guard);
}

static inline void s5_ctx_clear(s5_ctx_t *ctx) {
    for (int i = 0; i < STEP5_MAX_JETS; i++) {
        mpq_clear(ctx->rows[i].rlo_q); mpq_clear(ctx->rows[i].rhi_q);
        iv_clear(&ctx->rows[i].d0_phi); iv_clear(&ctx->rows[i].d1_phi); iv_clear(&ctx->rows[i].d2_phi);
        iv_clear(&ctx->rows[i].c0_g); iv_clear(&ctx->rows[i].c1_g); iv_clear(&ctx->rows[i].c2_g);
        iv_clear(&ctx->rows[i].k_g); iv_clear(&ctx->rows[i].Gamma);
        iv_clear(&ctx->rows[i].Rm); iv_clear(&ctx->rows[i].tau2);
    }
    iv_clear(&ctx->k_ext_all); iv_clear(&ctx->k_far);
    iv_clear(&ctx->gamma_ext_all); iv_clear(&ctx->rm_ext_all); iv_clear(&ctx->tau2_ext_all);
    iv_clear(&ctx->lam); iv_clear(&ctx->v_cell); iv_clear(&ctx->v_quot);
    iv_clear(&ctx->u_l2_quot); iv_clear(&ctx->du_l2_cell);
    iv_clear(&ctx->grad_ext_l2_cell); iv_clear(&ctx->sqrt_q_plain_cell);
    iv_clear(&ctx->c_home); iv_clear(&ctx->j_home); iv_clear(&ctx->j2_010); iv_clear(&ctx->j2_0125);
    iv_clear(&ctx->A_0125); iv_clear(&ctx->B_001); iv_clear(&ctx->U_orb);
    iv_clear(&ctx->U_005); iv_clear(&ctx->U_045);
    iv_clear(&ctx->grad_u_005); iv_clear(&ctx->Q0_max); iv_clear(&ctx->Q1_max);
    iv_clear(&ctx->gmax_first_ext); iv_clear(&ctx->az_princ_ext);
    iv_clear(&ctx->k_guard); iv_clear(&ctx->gamma_guard);
    iv_clear(&ctx->amp_guard); iv_clear(&ctx->dgInv_guard);
}

static inline void s5_find_json_q(iv_t *out, const char *buf, const char *key) {
    const char *p = strstr(buf, key);
    iv_require(p != NULL, "missing required key in summary JSON");
    p += strlen(key);
    while (*p && (*p == ' ' || *p == ':' || *p == '"')) p++;
    char tok[128];
    int k = 0;
    while (*p && *p != '"' && *p != ',' && *p != '}' && k < 126) tok[k++] = *p++;
    tok[k] = '\0';
    iv_set_q_str(out, tok);
}

static inline void s5_load_phase1_inputs(
    s5_ctx_t *ctx, const char *jets_path, const char *s13_json_path
) {
    FILE *fp = fopen(jets_path, "r");
    iv_require(fp != NULL, "open step02_jets_a300.dat");
    char key[64], s[12][128];
    int idx = 0;
    while (fscanf(fp, "%63s", key) == 1) {
        if (strcmp(key, "A_SCALE") == 0) {
            iv_require(fscanf(fp, "%127s", s[0]) == 1 && strcmp(s[0], "1/300") == 0, "A_SCALE == 1/300");
        } else if (strcmp(key, "B_CORE") == 0) {
            iv_require(fscanf(fp, "%127s", s[0]) == 1 && strcmp(s[0], "1/20") == 0, "B_CORE == 1/20");
        } else if (strcmp(key, "K_EXT_ALL") == 0) {
            iv_require(fscanf(fp, "%127s", s[0]) == 1, key); iv_set_q_str(&ctx->k_ext_all, s[0]);
        } else if (strcmp(key, "K_FAR") == 0) {
            iv_require(fscanf(fp, "%127s", s[0]) == 1, key); iv_set_q_str(&ctx->k_far, s[0]);
        } else if (strcmp(key, "GAMMA_EXT_ALL") == 0) {
            iv_require(fscanf(fp, "%127s", s[0]) == 1, key); iv_set_q_str(&ctx->gamma_ext_all, s[0]);
        } else if (strcmp(key, "RM_EXT_ALL") == 0) {
            iv_require(fscanf(fp, "%127s", s[0]) == 1, key); iv_set_q_str(&ctx->rm_ext_all, s[0]);
        } else if (strcmp(key, "TAU2_EXT_ALL") == 0) {
            iv_require(fscanf(fp, "%127s", s[0]) == 1, key); iv_set_q_str(&ctx->tau2_ext_all, s[0]);
        } else if (strcmp(key, "DELTA_FAR") == 0) {
            iv_require(fscanf(fp, "%127s", s[0]) == 1, key);
        } else if (strcmp(key, "N_JETS") == 0) {
            iv_require(fscanf(fp, "%d", &ctx->n_jets) == 1 && ctx->n_jets == 602, "N_JETS == 602");
        } else if (strcmp(key, "JET") == 0) {
            iv_require(idx < STEP5_MAX_JETS, "JET index overflow");
            for (int j = 0; j < 12; j++) iv_require(fscanf(fp, "%127s", s[j]) == 1, "JET fields");
            mpq_set_exact_str(ctx->rows[idx].rlo_q, s[0]);
            mpq_set_exact_str(ctx->rows[idx].rhi_q, s[1]);
            iv_set_q_str(&ctx->rows[idx].d0_phi, s[2]);
            iv_set_q_str(&ctx->rows[idx].d1_phi, s[3]);
            iv_set_q_str(&ctx->rows[idx].d2_phi, s[4]);
            iv_set_q_str(&ctx->rows[idx].c0_g,   s[5]);
            iv_set_q_str(&ctx->rows[idx].c1_g,   s[6]);
            iv_set_q_str(&ctx->rows[idx].c2_g,   s[7]);
            iv_set_q_str(&ctx->rows[idx].k_g,    s[8]);
            iv_set_q_str(&ctx->rows[idx].Gamma,  s[9]);
            iv_set_q_str(&ctx->rows[idx].Rm,     s[10]);
            iv_set_q_str(&ctx->rows[idx].tau2,   s[11]);
            if (idx > 0) {
                iv_require(mpq_equal(ctx->rows[idx - 1].rhi_q, ctx->rows[idx].rlo_q), "JET contiguity");
            }
            idx++;
        } else {
            iv_require(0, "unknown token in step02_jets_a300.dat");
        }
    }
    fclose(fp);
    iv_require(idx == 602, "loaded all 602 JET rows");
    {
        mpq_t q_start, q_end;
        mpq_init(q_start); mpq_init(q_end);
        mpq_set_si(q_start, 1, 20); mpq_set_si(q_end, 8, 1);
        iv_require(mpq_equal(ctx->rows[0].rlo_q, q_start) != 0, "JET[0].rlo == 1/20");
        iv_require(mpq_equal(ctx->rows[601].rhi_q, q_end) != 0, "JET[601].rhi == 8/1");
        mpq_clear(q_start); mpq_clear(q_end);
    }

    FILE *jfp = fopen(s13_json_path, "r");
    iv_require(jfp != NULL, "open step01_03_summary_a300.json");
    char jbuf[4096];
    size_t nr = fread(jbuf, 1, sizeof(jbuf) - 1, jfp);
    fclose(jfp);
    jbuf[nr] = '\0';
    s5_find_json_q(&ctx->lam, jbuf, "\"step3_lambda_certified_q\"");
    s5_find_json_q(&ctx->v_cell, jbuf, "\"V_cell_q\"");
    s5_find_json_q(&ctx->v_quot, jbuf, "\"V_quot_q\"");

    iv_t one, three, tmp, dup;
    iv_init(&one); iv_init(&three); iv_init(&tmp); iv_init(&dup);
    iv_set_si(&one, 1); iv_set_si(&three, 3);
    iv_sqrt(&tmp, &ctx->v_quot); iv_div(&ctx->u_l2_quot, &tmp, &ctx->lam);
    iv_div(&tmp, &ctx->v_cell, &ctx->lam); iv_sqrt(&ctx->sqrt_q_plain_cell, &tmp);

    iv_mul(&tmp, &three, &ctx->lam); iv_div(&dup, &ctx->tau2_ext_all, &tmp); iv_add(&dup, &one, &dup);
    iv_mul(&tmp, &dup, &ctx->v_cell); iv_sqrt(&tmp, &tmp);
    iv_t sq_dup, u_a, charge, sq52;
    iv_init(&sq_dup); iv_init(&u_a); iv_init(&charge); iv_init(&sq52);
    iv_sqrt(&sq_dup, &dup); iv_mul(&ctx->du_l2_cell, &sq_dup, &tmp);
    iv_sqrt(&sq_dup, &ctx->lam); iv_div(&u_a, &tmp, &sq_dup);
    iv_set_frac_si(&sq52, 5, 2); iv_sqrt(&sq52, &sq52);
    iv_mul(&charge, &sq52, &ctx->rm_ext_all);
    iv_div(&sq_dup, &ctx->tau2_ext_all, &three); iv_add(&charge, &charge, &sq_dup);
    iv_sqr(&sq_dup, &u_a); iv_mul(&sq_dup, &charge, &sq_dup);
    iv_sqr(&tmp, &tmp); iv_add(&tmp, &tmp, &sq_dup); iv_sqrt(&ctx->grad_ext_l2_cell, &tmp);
    iv_clear(&sq_dup); iv_clear(&u_a); iv_clear(&charge); iv_clear(&sq52);
    iv_clear(&one); iv_clear(&three); iv_clear(&tmp); iv_clear(&dup);
}

/* Exact-Q certified polynomial H(y) = 1 + 2y + (1/2)y^3 + (1/4)y^5 + (1/6)y^7 at y = (a/R)^2 */
static inline void s5_eval_H_poly(iv_t *out, const iv_t *r_iv, const iv_t *a_iv) {
    iv_t y, y2, acc, c;
    iv_init(&y); iv_init(&y2); iv_init(&acc); iv_init(&c);
    iv_div(&y, a_iv, r_iv); iv_sqr(&y, &y); iv_sqr(&y2, &y);
    iv_set_frac_si(&acc, 1, 6);
    iv_mul(&acc, &acc, &y2); iv_set_frac_si(&c, 1, 4); iv_add(&acc, &acc, &c);
    iv_mul(&acc, &acc, &y2); iv_set_frac_si(&c, 1, 2); iv_add(&acc, &acc, &c);
    iv_mul(&acc, &acc, &y2); iv_set_si(&c, 2); iv_add(&acc, &acc, &c);
    iv_mul(&acc, &acc, &y); iv_set_si(&c, 1); iv_add(out, &acc, &c);
    iv_clear(&y); iv_clear(&y2); iv_clear(&acc); iv_clear(&c);
}

/* Exact outward-rounded enclosure of theta(alpha)^7 - 1 = (1 + 2 sum_{j>=1} exp(-alpha j^2))^7 - 1 */
static inline void s5_theta7_m1(iv_t *out, const iv_t *v_exp) {
    iv_t one, two, acc, t1, t2;
    iv_init(&one); iv_init(&two); iv_init(&acc); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&acc, 0);
    for (int j = 1; j <= 10; j++) {
        iv_pow_ui(&t1, v_exp, (unsigned long)(j * j));
        iv_add(&acc, &acc, &t1);
    }
    iv_pow_ui(&t1, v_exp, 121); iv_pow_ui(&t2, v_exp, 23); iv_sub(&t2, &one, &t2);
    iv_require(mpfr_sgn(t2.lo) > 0, "s5_theta7_m1 geometric denominator > 0");
    iv_div(&t1, &t1, &t2); iv_add(&acc, &acc, &t1);
    iv_mul(&acc, &two, &acc); iv_add(&acc, &one, &acc);
    iv_pow_ui(&acc, &acc, 7); iv_sub(out, &acc, &one);
    iv_clear(&one); iv_clear(&two); iv_clear(&acc); iv_clear(&t1); iv_clear(&t2);
}

/* Exact closed-form EH coordinate metric derivative caps (k_eh, g1_eh, g2_eh) at radius r_iv */
static inline void s5_eval_eh_g1g2(
    iv_t *k_out, iv_t *g1_out, iv_t *g2_out, const iv_t *r_iv, const iv_t *a_iv
) {
    iv_t one, two, four, six, sq3, sq6, x_eh, F_eh, sF_eh, z0, z1, z2, proj2, t1, t2, t3;
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&six); iv_init(&sq3); iv_init(&sq6);
    iv_init(&x_eh); iv_init(&F_eh); iv_init(&sF_eh); iv_init(&z0); iv_init(&z1); iv_init(&z2);
    iv_init(&proj2); iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4); iv_set_si(&six, 6);
    iv_set_si(&t1, 3); iv_sqrt(&sq3, &t1); iv_sqrt(&sq6, &six);
    iv_div(&t1, a_iv, r_iv); iv_pow_ui(&x_eh, &t1, 4);
    iv_sub(&F_eh, &one, &x_eh); iv_sqrt(&sF_eh, &F_eh); iv_div(k_out, &one, &sF_eh);
    iv_div(&z0, &x_eh, &F_eh);
    iv_sqr(&t1, &F_eh); iv_div(&z1, &x_eh, &t1); iv_mul(&z1, &four, &z1);
    iv_mul(&t2, &four, &sq3); iv_set_si(&t3, 20); iv_add(&t2, &t2, &t3);
    iv_div(&t3, &x_eh, &t1); iv_mul(&t2, &t2, &t3);
    iv_sqr(&t3, &x_eh); iv_mul(&t1, &t1, &F_eh); iv_div(&t3, &t3, &t1);
    iv_set_si(&t1, 32); iv_mul(&t3, &t1, &t3); iv_add(&z2, &t2, &t3);
    iv_mul(&proj2, &six, &sq3); iv_add(&proj2, &proj2, &six);
    iv_mul(&t2, &sq6, &z0); iv_add(&t2, &z1, &t2); iv_mul(&t2, &two, &t2); iv_div(g1_out, &t2, r_iv);
    iv_mul(&t2, &two, &sq6); iv_mul(&t2, &t2, &z1); iv_add(&t2, &z2, &t2);
    iv_mul(&t3, &proj2, &z0); iv_add(&t2, &t2, &t3); iv_mul(&t2, &two, &t2);
    iv_sqr(&t3, r_iv); iv_div(g2_out, &t2, &t3);
    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&six); iv_clear(&sq3); iv_clear(&sq6);
    iv_clear(&x_eh); iv_clear(&F_eh); iv_clear(&sF_eh); iv_clear(&z0); iv_clear(&z1); iv_clear(&z2);
    iv_clear(&proj2); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

/* Part A: Certify home-relative collar jets on [1/20, 1/8], padded PDE coefficients on {R >= 9/200}, and A_{1/8} */
static inline void s5_certify_collar_and_A0125(s5_ctx_t *ctx, s5_pde_pad_t *pad) {
    iv_t a, one, two, three, four, five, six, seven, pi, sq2, sq3, sq5, sq6, sq7, sq42;
    iv_init(&a); iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four);
    iv_init(&five); iv_init(&six); iv_init(&seven); iv_init(&pi);
    iv_init(&sq2); iv_init(&sq3); iv_init(&sq5); iv_init(&sq6); iv_init(&sq7); iv_init(&sq42);

    iv_set_frac_si(&a, 1, 300);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&five, 5); iv_set_si(&six, 6); iv_set_si(&seven, 7);
    iv_pi(&pi);
    iv_sqrt(&sq2, &two); iv_sqrt(&sq3, &three); iv_sqrt(&sq5, &five);
    iv_sqrt(&sq6, &six); iv_sqrt(&sq7, &seven);
    iv_set_si(&sq42, 42); iv_sqrt(&sq42, &sq42);

    iv_set_si(&ctx->c_home, 0); iv_set_si(&ctx->j_home, 0);
    iv_t j2_sq_010, j2_sq_0125, d0_max, d1_max, d2_max, c1g_max;
    iv_init(&j2_sq_010); iv_init(&j2_sq_0125);
    iv_init(&d0_max); iv_init(&d1_max); iv_init(&d2_max); iv_init(&c1g_max);
    iv_set_si(&j2_sq_010, 0); iv_set_si(&j2_sq_0125, 0);
    iv_set_si(&d0_max, 0); iv_set_si(&d1_max, 0); iv_set_si(&d2_max, 0); iv_set_si(&c1g_max, 0);
    iv_set_si(&ctx->gmax_first_ext, 0); iv_set_si(&ctx->az_princ_ext, 0);

    mpq_t q010, q0125;
    mpq_init(q010); mpq_init(q0125);
    mpq_set_si(q010, 1, 10); mpq_set_si(q0125, 1, 8);

    iv_t rlo, rhi, x_eh, F_eh, sF_eh, k_eh, phi_eh0, dphi_eh0, g1_eh, Gam_eh, c_cell, j_cell, vol_h, t1, t2, t3;
    iv_init(&rlo); iv_init(&rhi); iv_init(&x_eh); iv_init(&F_eh); iv_init(&sF_eh); iv_init(&k_eh);
    iv_init(&phi_eh0); iv_init(&dphi_eh0); iv_init(&g1_eh); iv_init(&Gam_eh);
    iv_init(&c_cell); iv_init(&j_cell); iv_init(&vol_h); iv_init(&t1); iv_init(&t2); iv_init(&t3);

    for (int i = 0; i < ctx->n_jets; i++) {
        const s5_jet_row_t *row = &ctx->rows[i];
        iv_max_ab(&d0_max, &d0_max, &row->d0_phi);
        iv_max_ab(&d1_max, &d1_max, &row->d1_phi);
        iv_max_ab(&d2_max, &d2_max, &row->d2_phi);
        iv_max_ab(&c1g_max, &c1g_max, &row->c1_g);

        iv_pow_ui(&t1, &row->k_g, 10); iv_mul(&t1, &t1, &sq42); iv_div(&t1, &t1, &two);
        iv_mul(&t1, &t1, &row->c1_g);
        iv_sqr(&t2, &row->k_g); iv_sqrt(&t3, &row->tau2); iv_mul(&t2, &t2, &t3);
        iv_add(&t1, &t1, &t2);
        iv_max_ab(&ctx->gmax_first_ext, &ctx->gmax_first_ext, &t1);

        iv_pow_ui(&t1, &row->k_g, 7); iv_mul(&t1, &t1, &sq5); iv_mul(&t1, &t1, &row->c0_g);
        iv_max_ab(&ctx->az_princ_ext, &ctx->az_princ_ext, &t1);

        if (mpq_cmp(row->rlo_q, q0125) < 0) {
            iv_set_q(&rlo, row->rlo_q);
            mpq_t rhi_clip; mpq_init(rhi_clip);
            if (mpq_cmp(row->rhi_q, q0125) > 0) mpq_set(rhi_clip, q0125);
            else mpq_set(rhi_clip, row->rhi_q);
            iv_set_q(&rhi, rhi_clip);
            mpq_clear(rhi_clip);

            iv_div(&t1, &a, &rlo); iv_pow_ui(&x_eh, &t1, 4);
            iv_sub(&F_eh, &one, &x_eh); iv_sqrt(&sF_eh, &F_eh); iv_div(&k_eh, &one, &sF_eh);
            iv_div(&t1, &one, &F_eh); iv_add(&t1, &one, &t1); iv_mul(&t1, &two, &t1); iv_sqrt(&t1, &t1);
            iv_sub(&t2, &one, &sF_eh); iv_mul(&phi_eh0, &t2, &t1);
            iv_sqr(&t1, &F_eh); iv_mul(&t1, &two, &t1); iv_add(&t1, &t1, &one); iv_sqrt(&t1, &t1);
            iv_mul(&t1, &t1, &x_eh); iv_mul(&t1, &t1, &two); iv_mul(&t1, &t1, &sq2);
            iv_mul(&t2, &F_eh, &sF_eh); iv_mul(&t2, &t2, &rlo);
            iv_div(&dphi_eh0, &t1, &t2);
            iv_sqr(&t1, &F_eh); iv_div(&t1, &x_eh, &t1); iv_mul(&t1, &four, &t1);
            iv_div(&t2, &x_eh, &F_eh); iv_mul(&t2, &sq6, &t2); iv_add(&t1, &t1, &t2);
            iv_mul(&t1, &two, &t1); iv_div(&g1_eh, &t1, &rlo);
            iv_sqr(&t1, &k_eh); iv_mul(&t1, &t1, &g1_eh); iv_mul(&t1, &three, &t1); iv_div(&Gam_eh, &t1, &two);

            iv_add(&t1, &row->d0_phi, &phi_eh0);
            iv_pow_ui(&t2, &k_eh, 3); iv_mul(&c_cell, &t2, &t1);
            iv_mul(&t2, &three, &Gam_eh); iv_mul(&t2, &t2, &t1);
            iv_add(&t2, &t2, &row->d1_phi); iv_add(&t2, &t2, &dphi_eh0);
            iv_pow_ui(&t3, &k_eh, 4); iv_mul(&j_cell, &t3, &t2);

            iv_max_ab(&ctx->c_home, &ctx->c_home, &c_cell);
            iv_max_ab(&ctx->j_home, &ctx->j_home, &j_cell);

            iv_pow_ui(&t1, &rhi, 4); iv_pow_ui(&t2, &rlo, 4); iv_sub(&t1, &t1, &t2);
            iv_sqr(&t2, &pi); iv_mul(&t1, &t1, &t2);
            iv_set_si(&t3, 32); iv_div(&vol_h, &t1, &t3);
            iv_sqr(&t2, &j_cell); iv_mul(&t2, &t2, &vol_h);
            iv_add(&j2_sq_0125, &j2_sq_0125, &t2);
            if (mpq_cmp(row->rlo_q, q010) < 0) iv_add(&j2_sq_010, &j2_sq_010, &t2);
        }
    }
    iv_sqrt(&ctx->j2_010, &j2_sq_010);
    iv_sqrt(&ctx->j2_0125, &j2_sq_0125);
    mpq_clear(q010); mpq_clear(q0125);

    /* Exact EH [0.04, 0.05] & guard [0.0385, 0.05] caps */
    iv_t b_face, r_guard, r_039;
    iv_init(&b_face); iv_init(&r_guard); iv_init(&r_039);
    iv_set_frac_si(&b_face, 1, 25);
    iv_set_frac_si(&r_guard, 385, 10000);
    iv_set_frac_si(&r_039, 39, 1000);
    iv_div(&t1, &a, &b_face); iv_pow_ui(&x_eh, &t1, 4);
    iv_sub(&F_eh, &one, &x_eh); iv_sqrt(&sF_eh, &F_eh);
    iv_mul(&t1, &two, &sq2); iv_mul(&t1, &t1, &x_eh);
    iv_mul(&t2, &b_face, &sF_eh); iv_div(&t1, &t1, &t2);
    iv_max_ab(&ctx->gmax_first_ext, &ctx->gmax_first_ext, &t1);

    iv_div(&t1, &a, &r_039); iv_pow_ui(&x_eh, &t1, 4);
    iv_sub(&F_eh, &one, &x_eh); iv_sqrt(&sF_eh, &F_eh);
    iv_mul(&t1, &sq5, &sq2); iv_mul(&t1, &t1, &x_eh);
    iv_mul(&t2, &F_eh, &sF_eh); iv_div(&t1, &t1, &t2);
    iv_max_ab(&ctx->az_princ_ext, &ctx->az_princ_ext, &t1);

    iv_div(&t1, &a, &r_guard); iv_pow_ui(&x_eh, &t1, 4);
    iv_sub(&F_eh, &one, &x_eh); iv_sqrt(&sF_eh, &F_eh);
    iv_div(&k_eh, &one, &sF_eh);
    iv_max_ab(&ctx->k_guard, &k_eh, &ctx->k_ext_all);
    iv_sqr(&t1, &F_eh); iv_div(&t1, &x_eh, &t1); iv_mul(&t1, &four, &t1);
    iv_div(&t2, &x_eh, &F_eh); iv_mul(&t2, &sq6, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &two, &t1); iv_div(&g1_eh, &t1, &r_guard);
    iv_sqr(&t1, &k_eh); iv_mul(&t1, &t1, &g1_eh); iv_mul(&t1, &three, &t1); iv_div(&Gam_eh, &t1, &two);
    iv_max_ab(&ctx->gamma_guard, &Gam_eh, &ctx->gamma_ext_all);
    iv_mul(&t1, &sq2, &x_eh); iv_div(&t1, &t1, &F_eh);
    iv_sqr(&t2, &ctx->k_ext_all); iv_sub(&t2, &t2, &one); iv_mul(&t2, &sq7, &t2);
    iv_max_ab(&ctx->amp_guard, &t1, &t2);
    iv_pow_ui(&t1, &k_eh, 4); iv_mul(&t1, &t1, &g1_eh);
    iv_pow_ui(&t2, &ctx->k_ext_all, 4); iv_mul(&t2, &t2, &c1g_max);
    iv_max_ab(&ctx->dgInv_guard, &t1, &t2);
    iv_clear(&b_face); iv_clear(&r_guard); iv_clear(&r_039);

    /* 2. Padded-domain PDE coefficients on {R >= 9/200} */
    iv_t g1_pad, g2_pad, DG_pad, rm_pad, v1_p, v2_p, tau_p, b_tau, g1_ehp, g2_ehp;
    iv_init(&g1_pad); iv_init(&g2_pad); iv_init(&DG_pad); iv_init(&rm_pad);
    iv_init(&v1_p); iv_init(&v2_p); iv_init(&tau_p); iv_init(&b_tau);
    iv_init(&g1_ehp); iv_init(&g2_ehp);

    iv_set_frac_si(&pad->r045, 9, 200);
    s5_eval_eh_g1g2(&k_eh, &g1_ehp, &g2_ehp, &pad->r045, &a);
    iv_max_ab(&pad->k_pad, &k_eh, &ctx->k_ext_all);
    iv_up_point(&pad->k_pad, &pad->k_pad);

    iv_pow_ui(&t1, &pad->k_pad, 5); iv_mul(&t1, &t1, &sq2); iv_mul(&t1, &t1, &d1_max);
    iv_max_ab(&g1_pad, &t1, &g1_ehp); iv_up_point(&g1_pad, &g1_pad);

    iv_pow_ui(&t1, &pad->k_pad, 8); iv_mul(&t1, &five, &t1); iv_sqr(&t2, &d1_max); iv_mul(&t1, &t1, &t2);
    iv_pow_ui(&t2, &pad->k_pad, 5); iv_mul(&t2, &sq2, &t2); iv_mul(&t2, &t2, &d2_max); iv_add(&t1, &t1, &t2);
    iv_max_ab(&g2_pad, &t1, &g2_ehp); iv_up_point(&g2_pad, &g2_pad);

    iv_sqr(&t1, &pad->k_pad); iv_mul(&t2, &t1, &g1_pad); iv_mul(&t2, &three, &t2); iv_div(&pad->G_pad, &t2, &two);
    iv_up_point(&pad->G_pad, &pad->G_pad);
    iv_mul(&t2, &t1, &g2_pad);
    iv_sqr(&t3, &t1); iv_mul(&t3, &t3, &g1_pad); iv_mul(&t3, &t3, &g1_pad);
    iv_add(&t2, &t2, &t3); iv_mul(&t2, &three, &t2); iv_div(&DG_pad, &t2, &two);
    iv_up_point(&DG_pad, &DG_pad);

    iv_mul(&t2, &three, &g1_pad); iv_div(&t2, &t2, &two); iv_sqr(&t2, &t2);
    iv_mul(&t2, &t2, &t1); iv_mul(&t2, &two, &t2);
    iv_mul(&t3, &two, &g2_pad); iv_add(&t2, &t3, &t2);
    iv_sqr(&t3, &t1); iv_mul(&rm_pad, &t3, &t2); iv_up_point(&rm_pad, &rm_pad);

    iv_pow_ui(&t1, &pad->k_pad, 7); iv_mul(&t1, &four, &t1); iv_div(&t1, &t1, &three);
    iv_mul(&v1_p, &t1, &d1_max);
    iv_mul(&v2_p, &t1, &d2_max);
    iv_pow_ui(&t2, &pad->k_pad, 10); iv_mul(&t2, &seven, &t2); iv_sqr(&t3, &d1_max); iv_mul(&t2, &t2, &t3);
    iv_add(&v2_p, &v2_p, &t2);

    iv_pow_ui(&t1, &pad->k_pad, 5); iv_mul(&t1, &t1, &sq5); iv_mul(&tau_p, &t1, &v1_p); iv_up_point(&tau_p, &tau_p);
    iv_mul(&t2, &five, &pad->G_pad); iv_mul(&t2, &t2, &v1_p); iv_add(&t2, &v2_p, &t2);
    iv_mul(&t1, &t1, &pad->k_pad); iv_mul(&pad->dtau_p, &t1, &t2); iv_up_point(&pad->dtau_p, &pad->dtau_p);

    iv_pow_ui(&t1, &pad->k_pad, 5); iv_mul(&t1, &four, &t1); iv_mul(&t1, &t1, &tau_p); iv_div(&b_tau, &t1, &sq3);
    iv_add(&t1, &four, &sq7); iv_sqr(&t2, &pad->k_pad); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &pad->G_pad);
    iv_add(&pad->B_pde, &t1, &b_tau); iv_up_point(&pad->B_pde, &pad->B_pde);

    iv_mul(&t1, &two, &sq7); iv_mul(&t2, &t1, &DG_pad);
    iv_add(&t3, &four, &t1); iv_sqr(&rlo, &pad->G_pad); iv_mul(&t3, &t3, &rlo); iv_add(&t2, &t2, &t3);
    iv_sqr(&rlo, &pad->k_pad); iv_mul(&pad->C_pde, &rlo, &t2);
    iv_add(&t3, &t1, &two); iv_mul(&t3, &t3, &rm_pad);
    iv_sqr(&rhi, &tau_p); iv_div(&rhi, &rhi, &three); iv_add(&t3, &t3, &rhi);
    iv_div(&rhi, &pad->dtau_p, &sq3); iv_add(&t3, &t3, &rhi);
    iv_sqr(&rhi, &rlo); iv_mul(&t3, &rhi, &t3); iv_add(&pad->C_pde, &pad->C_pde, &t3);
    iv_mul(&t3, &two, &pad->G_pad); iv_mul(&t3, &t3, &b_tau); iv_add(&pad->C_pde, &pad->C_pde, &t3);
    iv_up_point(&pad->C_pde, &pad->C_pde);

    iv_pow_ui(&t1, &pad->k_pad, 7); iv_mul(&pad->Lam_pde, &t1, &g1_pad); iv_up_point(&pad->Lam_pde, &pad->Lam_pde);

    /* 3. Exact flat-torus Green representation on T^7_{1/2} = (R/(1/2 Z))^7 for x_* in {R_global >= 1/8}:
     *    By Prop. 2.1 (axis separation >= 1/4), R_home <= 1/8 => R_other >= 1/4 - R_home >= 1/8 >= R_home,
     *    so R_global == R_home identically on {R_home <= 1/8} and on its outer face {R_home = 1/8}.
     *    Radial ramp eta on [3/100, 9/200] (exact EH core; clearance d = 2/25 to all 3 half-period axes),
     *    heat split Ts = 1/250, near ball delta = 1/20 (subset {R >= 3/40}), and padded gradient r75 = 1/75:
     *      A_{1/8} <= a0125_const + a0125_u045_coef * U_045! */
    {
        iv_t r0, r1, w_rmp, d_cl, delta, r75, Ts, t_pad, den75, g75_0, g75_1, k2p;
        iv_init(&r0); iv_init(&r1); iv_init(&w_rmp); iv_init(&d_cl); iv_init(&delta);
        iv_init(&r75); iv_init(&Ts); iv_init(&t_pad); iv_init(&den75);
        iv_init(&g75_0); iv_init(&g75_1); iv_init(&k2p);

        iv_set_frac_si(&r0, 3, 100); iv_set_frac_si(&r1, 9, 200);
        iv_sub(&w_rmp, &r1, &r0);
        iv_set_frac_si(&d_cl, 1, 8); iv_sub(&d_cl, &d_cl, &r1);
        iv_set_frac_si(&delta, 1, 20); iv_set_frac_si(&r75, 1, 75);
        iv_set_frac_si(&Ts, 1, 250); iv_set_frac_si(&t_pad, 2, 3);
        iv_sqr(&k2p, &pad->k_pad);

        iv_set_frac_si(&t1, 3, 40);
        iv_mul(&t2, &two, &pad->k_pad); iv_mul(&t2, &t2, &r75); iv_sub(&t1, &t1, &t2);
        iv_require(mpfr_cmp(t1.lo, pad->r045.hi) >= 0, "3/40 - 2*k_pad*(1/75) >= 9/200");

        iv_sqr(&t1, &pi); iv_set_si(&t2, 16); iv_mul(&t1, &t2, &t1);
        iv_pow_ui(&t2, &a, 4); iv_set_si(&t3, 48); iv_mul(&t2, &t3, &t2);
        iv_pow_ui(&t3, &r0, 6); iv_div(&t2, &t2, &t3); iv_sub(&t1, &t1, &t2);
        iv_require(mpfr_cmp_ui(t1.lo, 140) > 0, "core coercivity floor on {a <= R <= 3/100} > 140");

        iv_mul(&t1, &three, &pad->k_pad); iv_mul(&t1, &t1, &pad->B_pde);
        iv_set_si(&t2, 49); iv_mul(&t2, &t2, &pad->Lam_pde); iv_add(&t1, &t1, &t2); iv_div(&t1, &t1, &four);
        iv_mul(&t2, &two, &t_pad); iv_mul(&t2, &t2, &r75); iv_mul(&t2, &t2, &pad->k_pad);
        iv_sub(&t3, &one, &t_pad); iv_div(&t2, &t2, &t3); iv_mul(&t1, &t2, &t1);
        iv_sub(&den75, &one, &t1);
        iv_require(mpfr_sgn(den75.lo) > 0, "padded-ball gradient denominator on {R >= 3/40} > 0");

        iv_mul(&t1, &three, &t_pad); iv_mul(&t1, &t1, &r75); iv_div(&t1, &t1, &two);
        iv_mul(&t2, &t1, &k2p); iv_mul(&t2, &t2, &pad->k_pad); iv_div(&g75_0, &t2, &den75);

        iv_mul(&t2, &two, &t_pad); iv_mul(&t2, &t2, &r75);
        iv_sqr(&t3, &k2p); iv_mul(&t3, &sq7, &t3); iv_div(&t3, &t3, &t2);
        iv_mul(&t2, &t1, &pad->C_pde); iv_mul(&t2, &t2, &k2p);
        iv_add(&t3, &t3, &t2); iv_div(&g75_1, &t3, &den75);
        iv_mul(&g75_1, &g75_1, &k2p);

        iv_t k0, g1_0, g2_0, G0, DG0, rm0_coord, B0, C0, amp0, rm0_hs;
        iv_init(&k0); iv_init(&g1_0); iv_init(&g2_0); iv_init(&G0); iv_init(&DG0);
        iv_init(&rm0_coord); iv_init(&B0); iv_init(&C0); iv_init(&amp0); iv_init(&rm0_hs);

        s5_eval_eh_g1g2(&k0, &g1_0, &g2_0, &r0, &a);
        iv_max_ab(&k0, &k0, &pad->k_pad); iv_up_point(&k0, &k0);
        iv_sqr(&t1, &k0); iv_sub(&amp0, &t1, &one);
        iv_mul(&t2, &t1, &g1_0); iv_mul(&t2, &three, &t2); iv_div(&G0, &t2, &two);
        iv_mul(&t2, &t1, &g2_0);
        iv_sqr(&t3, &t1); iv_mul(&t3, &t3, &g1_0); iv_mul(&t3, &t3, &g1_0);
        iv_add(&t2, &t2, &t3); iv_mul(&t2, &three, &t2); iv_div(&DG0, &t2, &two);
        iv_sqr(&t2, &G0); iv_div(&t2, &t2, &t1); iv_mul(&t2, &two, &t2);
        iv_mul(&t3, &two, &g2_0); iv_add(&t2, &t3, &t2);
        iv_sqr(&t3, &t1); iv_mul(&rm0_coord, &t3, &t2);
        iv_add(&t2, &four, &sq7); iv_mul(&t2, &t2, &t1); iv_mul(&B0, &t2, &G0);
        iv_mul(&t2, &two, &sq7); iv_mul(&t3, &t2, &DG0);
        iv_add(&rlo, &four, &t2); iv_sqr(&rhi, &G0); iv_mul(&rlo, &rlo, &rhi); iv_add(&t3, &t3, &rlo);
        iv_mul(&C0, &t1, &t3);
        iv_add(&t3, &t2, &two); iv_mul(&t3, &t3, &rm0_coord);
        iv_sqr(&rhi, &t1); iv_mul(&t3, &rhi, &t3); iv_add(&C0, &C0, &t3);

        iv_set_si(&t1, 384); iv_sqrt(&t1, &t1); iv_pow_ui(&t2, &a, 4); iv_mul(&t1, &t1, &t2);
        iv_pow_ui(&t2, &r0, 6); iv_div(&rm0_hs, &t1, &t2);
        iv_max_ab(&rm0_hs, &rm0_hs, &ctx->rm_ext_all);

        iv_t u0_l2, du0_l2, u1_l2, du1_l2, q_plain, u2_cell_g, sq52;
        iv_init(&u0_l2); iv_init(&du0_l2); iv_init(&u1_l2); iv_init(&du1_l2);
        iv_init(&q_plain); iv_init(&u2_cell_g); iv_init(&sq52);
        iv_div(&q_plain, &ctx->v_quot, &ctx->lam);
        iv_div(&u2_cell_g, &ctx->u_l2_quot, &four);
        iv_set_frac_si(&sq52, 5, 2); iv_sqrt(&sq52, &sq52);

        iv_mul(&t1, &sq52, &rm0_hs); iv_div(&t2, &ctx->tau2_ext_all, &three); iv_add(&t1, &t1, &t2);
        iv_sqr(&t2, &ctx->u_l2_quot); iv_mul(&t1, &t1, &t2); iv_add(&t1, &q_plain, &t1);
        iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &four);
        iv_pow_ui(&t2, &k0, 11); iv_sqrt(&t2, &t2); iv_mul(&u0_l2, &t2, &u2_cell_g);
        iv_mul(&t2, &t2, &k0); iv_mul(&du0_l2, &t2, &t1);
        iv_mul(&t3, &two, &G0); iv_mul(&t3, &t3, &u0_l2); iv_add(&du0_l2, &du0_l2, &t3);

        iv_set_si(&t1, 384); iv_sqrt(&t1, &t1); iv_pow_ui(&t2, &a, 4); iv_mul(&t1, &t1, &t2);
        iv_pow_ui(&t2, &r1, 6); iv_div(&t1, &t1, &t2); iv_max_ab(&t1, &t1, &ctx->rm_ext_all);
        iv_mul(&t1, &sq52, &t1); iv_div(&t2, &ctx->tau2_ext_all, &three); iv_add(&t1, &t1, &t2);
        iv_sqr(&t2, &ctx->u_l2_quot); iv_mul(&t1, &t1, &t2); iv_add(&t1, &q_plain, &t1);
        iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &four);
        iv_pow_ui(&t2, &pad->k_pad, 11); iv_sqrt(&t2, &t2); iv_mul(&u1_l2, &t2, &u2_cell_g);
        iv_mul(&t2, &t2, &pad->k_pad); iv_mul(&du1_l2, &t2, &t1);
        iv_mul(&t3, &two, &pad->G_pad); iv_mul(&t3, &t3, &u1_l2); iv_add(&du1_l2, &du1_l2, &t3);

        long cnt7[65];
        memset(cnt7, 0, sizeof(cnt7));
        cnt7[0] = 1;
        for (int dim = 0; dim < 7; dim++) {
            long nxt[65]; memset(nxt, 0, sizeof(nxt));
            for (int m = 0; m <= 64; m++)
                for (int j = 0; j * j <= m; j++) nxt[m] += ((j == 0) ? 1L : 2L) * cnt7[m - j * j];
            memcpy(cnt7, nxt, sizeof(cnt7));
        }

        iv_t c_lat, M0, M1, pi72, sqpi, gam52_c, gam72_c, S6, lam1, Glate_L2, dGlate_L2;
        iv_init(&c_lat); iv_init(&M0); iv_init(&M1); iv_init(&pi72); iv_init(&sqpi);
        iv_init(&gam52_c); iv_init(&gam72_c); iv_init(&S6); iv_init(&lam1);
        iv_init(&Glate_L2); iv_init(&dGlate_L2);
        iv_sqrt(&sqpi, &pi);
        iv_pow_ui(&t1, &pi, 3); iv_mul(&pi72, &t1, &sqpi);
        iv_set_si(&t2, 16); iv_mul(&t1, &t1, &t2); iv_set_si(&t2, 15); iv_div(&S6, &t1, &t2);
        iv_sqr(&lam1, &pi); iv_set_si(&t1, 16); iv_mul(&lam1, &t1, &lam1);
        iv_set_frac_si(&gam52_c, 3, 4); iv_mul(&gam52_c, &gam52_c, &sqpi);
        iv_set_frac_si(&gam72_c, 15, 8); iv_mul(&gam72_c, &gam72_c, &sqpi);

        iv_set_si(&t1, 64); iv_mul(&t1, &t1, &Ts); iv_div(&c_lat, &one, &t1);
        iv_set_si(&M0, 0); iv_set_si(&M1, 0);
        for (int m = 1; m <= 64; m++) {
            iv_t mv, rv, Xv, sqX, exX, g52, g72, cm;
            iv_init(&mv); iv_init(&rv); iv_init(&Xv); iv_init(&sqX); iv_init(&exX);
            iv_init(&g52); iv_init(&g72); iv_init(&cm);
            iv_set_si(&mv, m); iv_set_si(&cm, cnt7[m]);
            iv_sqrt(&rv, &mv); iv_div(&rv, &rv, &four);
            iv_mul(&Xv, &c_lat, &mv); iv_sqrt(&sqX, &Xv);
            iv_neg(&t1, &Xv); iv_exp(&exX, &t1);

            iv_add(&t1, &Xv, &two); iv_mul(&t1, &t1, &Xv); iv_add(&t1, &t1, &two);
            iv_div(&t1, &t1, &sqX); iv_mul(&g52, &t1, &exX); iv_min(&g52, &g52, &gam52_c);
            iv_pow_ui(&t2, &rv, 5); iv_mul(&t2, &four, &t2); iv_mul(&t2, &pi72, &t2);
            iv_div(&t1, &g52, &t2); iv_mul(&t1, &cm, &t1); iv_add(&M0, &M0, &t1);

            iv_add(&t1, &Xv, &three); iv_mul(&t1, &t1, &Xv); iv_add(&t1, &t1, &six);
            iv_mul(&t1, &t1, &Xv); iv_add(&t1, &t1, &six);
            iv_div(&t1, &t1, &sqX); iv_mul(&g72, &t1, &exX); iv_min(&g72, &g72, &gam72_c);
            iv_pow_ui(&t2, &rv, 6); iv_mul(&t2, &two, &t2); iv_mul(&t2, &pi72, &t2);
            iv_div(&t1, &g72, &t2); iv_mul(&t1, &cm, &t1); iv_add(&M1, &M1, &t1);

            iv_clear(&mv); iv_clear(&rv); iv_clear(&Xv); iv_clear(&sqX); iv_clear(&exX);
            iv_clear(&g52); iv_clear(&g72); iv_clear(&cm);
        }
        {
            iv_t X65, sqX65, exH, r65, th_t, v_lat, s0_l, s1_l, th_l;
            iv_init(&X65); iv_init(&sqX65); iv_init(&exH); iv_init(&r65); iv_init(&th_t);
            iv_init(&v_lat); iv_init(&s0_l); iv_init(&s1_l); iv_init(&th_l);

            iv_set_si(&t1, 65); iv_mul(&X65, &c_lat, &t1);
            iv_require(mpfr_cmp_ui(X65.lo, 10) > 0, "X65 > 10 for monotone tail");
            iv_sqrt(&sqX65, &X65); iv_div(&t2, &X65, &two); iv_neg(&t2, &t2); iv_exp(&exH, &t2);
            iv_sqrt(&r65, &t1); iv_div(&r65, &r65, &four);
            iv_div(&t2, &c_lat, &two); iv_neg(&t2, &t2); iv_exp(&t2, &t2);
            s5_theta7_m1(&th_t, &t2);

            iv_add(&t1, &X65, &two); iv_mul(&t1, &t1, &X65); iv_add(&t1, &t1, &two);
            iv_div(&t1, &t1, &sqX65); iv_mul(&t1, &t1, &exH); iv_mul(&t1, &t1, &th_t);
            iv_pow_ui(&t2, &r65, 5); iv_mul(&t2, &four, &t2); iv_mul(&t2, &pi72, &t2);
            iv_div(&t1, &t1, &t2); iv_add(&M0, &M0, &t1);

            iv_add(&t1, &X65, &three); iv_mul(&t1, &t1, &X65); iv_add(&t1, &t1, &six);
            iv_mul(&t1, &t1, &X65); iv_add(&t1, &t1, &six);
            iv_div(&t1, &t1, &sqX65); iv_mul(&t1, &t1, &exH); iv_mul(&t1, &t1, &th_t);
            iv_pow_ui(&t2, &r65, 6); iv_mul(&t2, &two, &t2); iv_mul(&t2, &pi72, &t2);
            iv_div(&t1, &t1, &t2); iv_add(&M1, &M1, &t1);

            iv_mul(&t1, &two, &lam1); iv_mul(&t1, &t1, &Ts); iv_neg(&t1, &t1); iv_exp(&v_lat, &t1);
            iv_set_si(&s0_l, 0); iv_set_si(&s1_l, 0);
            for (int m = 1; m <= 64; m++) {
                iv_pow_ui(&t1, &v_lat, (unsigned long)m);
                iv_set_si(&t2, cnt7[m]); iv_mul(&t1, &t2, &t1);
                iv_set_si(&t2, m); iv_div(&t3, &t1, &t2); iv_add(&s1_l, &s1_l, &t3);
                iv_div(&t3, &t3, &t2); iv_add(&s0_l, &s0_l, &t3);
            }
            s5_theta7_m1(&th_l, &v_lat);
            iv_set_si(&t2, 65); iv_div(&t3, &th_l, &t2); iv_add(&s1_l, &s1_l, &t3);
            iv_div(&t3, &t3, &t2); iv_add(&s0_l, &s0_l, &t3);
            iv_set_si(&t1, 128);
            iv_mul(&t2, &t1, &s0_l); iv_sqrt(&t2, &t2); iv_div(&Glate_L2, &t2, &lam1);
            iv_mul(&t2, &t1, &s1_l); iv_div(&t2, &t2, &lam1); iv_sqrt(&dGlate_L2, &t2);

            iv_clear(&X65); iv_clear(&sqX65); iv_clear(&exH); iv_clear(&r65); iv_clear(&th_t);
            iv_clear(&v_lat); iv_clear(&s0_l); iv_clear(&s1_l); iv_clear(&th_l);
        }

        iv_t sq128, pi2, vol4_rmp, V_col, sqV_col, G_col, dG_col, G_out, dG_out, volB, sqVB, G_B, dG_B;
        iv_t t_src, t_ramp, t_out, amp1, g_div0, g_div1, k2_far;
        iv_init(&sq128); iv_init(&pi2); iv_init(&vol4_rmp); iv_init(&V_col); iv_init(&sqV_col);
        iv_init(&G_col); iv_init(&dG_col); iv_init(&G_out); iv_init(&dG_out);
        iv_init(&volB); iv_init(&sqVB); iv_init(&G_B); iv_init(&dG_B);
        iv_init(&t_src); iv_init(&t_ramp); iv_init(&t_out);
        iv_init(&amp1); iv_init(&g_div0); iv_init(&g_div1); iv_init(&k2_far);

        iv_set_si(&t1, 128); iv_sqrt(&sq128, &t1); iv_sqr(&pi2, &pi); iv_sqr(&k2_far, &ctx->k_far);

        iv_div(&t1, &Glate_L2, &sq128); iv_add(&t1, &Ts, &t1);
        iv_sqr(&t2, &k0); iv_mul(&t_src, &t2, &t1);

        iv_pow_ui(&t1, &r1, 4); iv_pow_ui(&t2, &r0, 4); iv_sub(&t1, &t1, &t2);
        iv_mul(&t1, &pi2, &t1); iv_div(&vol4_rmp, &t1, &two);
        iv_set_frac_si(&t1, 3, 8); iv_mul(&V_col, &t1, &vol4_rmp); iv_sqrt(&sqV_col, &V_col);

        iv_set_si(&t1, 15); iv_mul(&t1, &t1, &vol4_rmp); iv_mul(&t1, &t1, &pi2);
        iv_sqr(&t2, &S6); iv_set_si(&t3, 1600); iv_mul(&t2, &t3, &t2);
        iv_pow_ui(&t3, &d_cl, 7); iv_mul(&t2, &t2, &t3); iv_div(&t1, &t1, &t2); iv_sqrt(&G_col, &t1);
        iv_mul(&t2, &M0, &sqV_col); iv_add(&G_col, &G_col, &t2); iv_add(&G_col, &G_col, &Glate_L2);

        iv_set_si(&t1, 21); iv_mul(&t1, &t1, &vol4_rmp); iv_mul(&t1, &t1, &pi2);
        iv_sqr(&t2, &S6); iv_set_si(&t3, 128); iv_mul(&t2, &t3, &t2);
        iv_pow_ui(&t3, &d_cl, 9); iv_mul(&t2, &t2, &t3); iv_div(&t1, &t1, &t2); iv_sqrt(&dG_col, &t1);
        iv_mul(&t2, &M1, &sqV_col); iv_add(&dG_col, &dG_col, &t2); iv_add(&dG_col, &dG_col, &dGlate_L2);

        iv_pow_ui(&t1, &k0, 4); iv_mul(&t1, &sq7, &t1); iv_mul(&g_div0, &t1, &g1_0);
        iv_add(&t1, &one, &amp0); iv_div(&t1, &t1, &w_rmp);
        iv_add(&t1, &t1, &B0); iv_add(&t1, &t1, &g_div0); iv_mul(&t1, &t1, &du0_l2);
        iv_mul(&t2, &C0, &u0_l2); iv_add(&t1, &t1, &t2); iv_mul(&t_ramp, &G_col, &t1);
        iv_div(&t1, &u0_l2, &w_rmp); iv_mul(&t2, &amp0, &du0_l2); iv_add(&t1, &t1, &t2);
        iv_mul(&t1, &dG_col, &t1); iv_add(&t_ramp, &t_ramp, &t1);

        iv_set_si(&t1, 75); iv_mul(&t1, &t1, &S6); iv_pow_ui(&t2, &delta, 3); iv_mul(&t1, &t1, &t2);
        iv_div(&t1, &one, &t1); iv_sqrt(&G_out, &t1);
        iv_div(&t2, &M0, &sq128); iv_add(&G_out, &G_out, &t2); iv_add(&G_out, &G_out, &Glate_L2);

        iv_mul(&t1, &five, &S6); iv_pow_ui(&t2, &delta, 5); iv_mul(&t1, &t1, &t2);
        iv_div(&t1, &one, &t1); iv_sqrt(&dG_out, &t1);
        iv_div(&t2, &M1, &sq128); iv_add(&dG_out, &dG_out, &t2); iv_add(&dG_out, &dG_out, &dGlate_L2);

        iv_sub(&amp1, &k2p, &one);
        iv_sqr(&t1, &k2p); iv_mul(&t1, &sq7, &t1); iv_mul(&g_div1, &t1, &g1_pad);
        iv_add(&t1, &pad->B_pde, &g_div1); iv_mul(&t1, &t1, &du1_l2);
        iv_mul(&t2, &pad->C_pde, &u1_l2); iv_add(&t1, &t1, &t2); iv_mul(&t_out, &G_out, &t1);
        iv_mul(&t1, &dG_out, &amp1); iv_mul(&t1, &t1, &du1_l2); iv_add(&t_out, &t_out, &t1);

        iv_pow_ui(&t1, &delta, 7); iv_mul(&t1, &S6, &t1); iv_div(&volB, &t1, &seven); iv_sqrt(&sqVB, &volB);
        iv_sqr(&t1, &delta); iv_set_si(&t2, 10); iv_div(&G_B, &t1, &t2);
        iv_mul(&t2, &M0, &volB); iv_add(&G_B, &G_B, &t2);
        iv_mul(&t2, &sqVB, &Glate_L2); iv_add(&G_B, &G_B, &t2);

        iv_set(&dG_B, &delta);
        iv_mul(&t2, &M1, &volB); iv_add(&dG_B, &dG_B, &t2);
        iv_mul(&t2, &sqVB, &dGlate_L2); iv_add(&dG_B, &dG_B, &t2);

        iv_add(&t1, &pad->B_pde, &g_div1); iv_mul(&t1, &G_B, &t1);
        iv_mul(&t2, &dG_B, &amp1); iv_add(&t1, &t1, &t2);

        iv_mul(&t2, &t1, &g75_0);
        iv_add(&t3, &t_src, &t_ramp); iv_add(&t3, &t3, &t_out); iv_add(&t3, &t3, &t2);
        iv_mul(&pad->a0125_const, &k2_far, &t3); iv_up_point(&pad->a0125_const, &pad->a0125_const);

        iv_mul(&t2, &G_B, &pad->C_pde); iv_mul(&t2, &t2, &k2p);
        iv_mul(&t3, &t1, &g75_1); iv_add(&t2, &t2, &t3);
        iv_mul(&pad->a0125_u045_coef, &k2_far, &t2); iv_up_point(&pad->a0125_u045_coef, &pad->a0125_u045_coef);
        iv_require(mpfr_cmp_ui(pad->a0125_u045_coef.hi, 1) < 0, "torus-Green feedback coefficient < 1");

        iv_clear(&sq128); iv_clear(&pi2); iv_clear(&vol4_rmp); iv_clear(&V_col); iv_clear(&sqV_col);
        iv_clear(&G_col); iv_clear(&dG_col); iv_clear(&G_out); iv_clear(&dG_out);
        iv_clear(&volB); iv_clear(&sqVB); iv_clear(&G_B); iv_clear(&dG_B);
        iv_clear(&t_src); iv_clear(&t_ramp); iv_clear(&t_out);
        iv_clear(&amp1); iv_clear(&g_div0); iv_clear(&g_div1); iv_clear(&k2_far);
        iv_clear(&c_lat); iv_clear(&M0); iv_clear(&M1); iv_clear(&pi72); iv_clear(&sqpi);
        iv_clear(&gam52_c); iv_clear(&gam72_c); iv_clear(&S6); iv_clear(&lam1);
        iv_clear(&Glate_L2); iv_clear(&dGlate_L2);
        iv_clear(&u0_l2); iv_clear(&du0_l2); iv_clear(&u1_l2); iv_clear(&du1_l2);
        iv_clear(&q_plain); iv_clear(&u2_cell_g); iv_clear(&sq52);
        iv_clear(&k0); iv_clear(&g1_0); iv_clear(&g2_0); iv_clear(&G0); iv_clear(&DG0);
        iv_clear(&rm0_coord); iv_clear(&B0); iv_clear(&C0); iv_clear(&amp0); iv_clear(&rm0_hs);
        iv_clear(&r0); iv_clear(&r1); iv_clear(&w_rmp); iv_clear(&d_cl); iv_clear(&delta);
        iv_clear(&r75); iv_clear(&Ts); iv_clear(&t_pad); iv_clear(&den75);
        iv_clear(&g75_0); iv_clear(&g75_1); iv_clear(&k2p);
    }

    iv_clear(&g1_pad); iv_clear(&g2_pad); iv_clear(&DG_pad); iv_clear(&rm_pad);
    iv_clear(&v1_p); iv_clear(&v2_p); iv_clear(&tau_p); iv_clear(&b_tau);
    iv_clear(&g1_ehp); iv_clear(&g2_ehp);
    iv_clear(&rlo); iv_clear(&rhi); iv_clear(&x_eh); iv_clear(&F_eh); iv_clear(&sF_eh); iv_clear(&k_eh);
    iv_clear(&phi_eh0); iv_clear(&dphi_eh0); iv_clear(&g1_eh); iv_clear(&Gam_eh);
    iv_clear(&c_cell); iv_clear(&j_cell); iv_clear(&vol_h); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
    iv_clear(&j2_sq_010); iv_clear(&j2_sq_0125);
    iv_clear(&d0_max); iv_clear(&d1_max); iv_clear(&d2_max); iv_clear(&c1g_max);
    iv_clear(&a); iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four);
    iv_clear(&five); iv_clear(&six); iv_clear(&seven); iv_clear(&pi);
    iv_clear(&sq2); iv_clear(&sq3); iv_clear(&sq5); iv_clear(&sq6); iv_clear(&sq7); iv_clear(&sq42);
}

#endif /* G2_A300_STEP05_PRIMITIVE_Q_H */
