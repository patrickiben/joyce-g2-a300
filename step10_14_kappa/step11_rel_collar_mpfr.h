#ifndef G2_STEP11_REL_COLLAR_MPFR_H
#define G2_STEP11_REL_COLLAR_MPFR_H

#include "step11_bessel_mpfr.h"

/* ---------------- 2. Exact JSON/DAT Parsers & Zero-Receipt Caps Context ---------------- */

static inline char *s11_slurp_file(const char *path) {
    FILE *fp = fopen(path, "rb");
    iv_require(fp != NULL, "s11_slurp_file open");
    iv_require(fseek(fp, 0, SEEK_END) == 0, "fseek end");
    long sz = ftell(fp);
    iv_require(sz > 0 && sz < 10000000L, "file size");
    iv_require(fseek(fp, 0, SEEK_SET) == 0, "fseek set");
    char *buf = (char *)malloc((size_t)sz + 1);
    iv_require(buf != NULL, "malloc slurp");
    iv_require(fread(buf, 1, (size_t)sz, fp) == (size_t)sz, "fread slurp");
    buf[sz] = '\0';
    fclose(fp);
    return buf;
}

static inline void s11_json_get_q_str(const char *json, const char *key, char *out, size_t outsz) {
    char pat[128];
    int n = snprintf(pat, sizeof(pat), "\"%s\"", key);
    iv_require(n > 0 && (size_t)n < sizeof(pat), "pat len");
    const char *p = strstr(json, pat);
    iv_require(p != NULL, key);
    p += strlen(pat);
    while (*p && isspace((unsigned char)*p)) p++;
    iv_require(*p == ':', "json colon");
    p++;
    while (*p && isspace((unsigned char)*p)) p++;
    iv_require(*p == '"', "json quote open");
    p++;
    const char *q = strchr(p, '"');
    iv_require(q != NULL && (size_t)(q - p) < outsz, "json quote close");
    memcpy(out, p, (size_t)(q - p));
    out[q - p] = '\0';
}

static inline void s11_json_get_q_array(const char *json, const char *key, iv_t *dst, int expected_n) {
    char pat[128];
    snprintf(pat, sizeof(pat), "\"%s\"", key);
    const char *p = strstr(json, pat);
    iv_require(p != NULL, key);
    p = strchr(p, '[');
    iv_require(p != NULL, "json array [");
    p++;
    for (int i = 0; i < expected_n; i++) {
        while (*p && isspace((unsigned char)*p)) p++;
        iv_require(*p == '"', "array elem quote");
        p++;
        const char *q = strchr(p, '"');
        iv_require(q != NULL && (q - p) < 250, "array elem close");
        char tok[256];
        memcpy(tok, p, (size_t)(q - p));
        tok[q - p] = '\0';
        iv_set_str(&dst[i], tok);
        p = q + 1;
        while (*p && isspace((unsigned char)*p)) p++;
        if (i + 1 < expected_n) {
            iv_require(*p == ',', "array comma");
            p++;
        }
    }
    while (*p && isspace((unsigned char)*p)) p++;
    iv_require(*p == ']', "json array ]");
}

#define S11_N_COLLAR_CELLS 600
#define S11_N_CAPS_CELLS   640

typedef struct {
    mpq_t lo_q, hi_q;
    iv_t lo, hi;
    iv_t d0_phi, d1_phi, d2_phi, rm, tau2, vof;
} s11_flat_cell_t;

typedef struct {
    mpq_t lo_q, hi_q;
    iv_t lo, hi;
    iv_t c0_rel, c1_rel; /* max of home() and eh_conv() relative-to-EH caps */
} s11_rel_cell_t;

typedef struct {
    iv_t a, s_chord, pi_iv, S6, om7, V7;
    iv_t sq2, sq3, sq6, sq7, sq42, sq2646, g57;
    /* Exact-Q constants loaded from step10_exact_a300.json and step06_exact_a300.json */
    iv_t C3, C4a, C4b, d_4nn, d_i4, bochner_omega, g_flat;
    iv_t h_poly[25];
    /* Step 2 jet summary & cells (600 collar + 2 outer) */
    iv_t k_ext, k_far, gamma_ext, rm_336, tau2_336, tau2_all;
    iv_t tau_global, q_proj, p2_hess;
    s11_flat_cell_t flat_cells[S11_N_COLLAR_CELLS];
    s11_flat_cell_t outer_cells[2]; /* 0: [11/100, 3/25], 1: [3/25, 8/1] */
    iv_t vm_lt01, vm_all, vex;
    /* Zero-receipt relative-to-EH caps across [1/20, 3/20] (640 contiguous cells) */
    s11_rel_cell_t rel_cells[S11_N_CAPS_CELLS];
    iv_t exrel_c0, exrel_c1, S0_rel, S1_rel, c_home, j_home;
    /* Analytical row bounds & lattice tables */
    iv_t row_flat, row_X;
    int R3_cnt[2600];
} s11_ctx_t;

static inline long s11_R4(int n) {
    long s = 0;
    for (int d = 1; d * d <= n; d++) {
        if (n % d == 0) {
            if (d % 4 != 0) s += d;
            int q = n / d;
            if (q != d && (q % 4 != 0)) s += q;
        }
    }
    return 8L * s;
}

static inline void s11_eh_x(iv_t *out, const s11_ctx_t *ctx, const iv_t *R) {
    iv_t q; iv_init(&q);
    iv_div(&q, &ctx->a, R);
    iv_pow_ui(out, &q, 4);
    iv_clear(&q);
}

static inline void s11_hp(iv_t *out, const s11_ctx_t *ctx, const iv_t *R) {
    iv_t y, yp, acc, t;
    iv_init(&y); iv_init(&yp); iv_init(&acc); iv_init(&t);
    iv_div(&y, &ctx->a, R);
    iv_sqr(&y, &y);
    iv_set_si(&yp, 1);
    iv_set_si(&acc, 0);
    for (int i = 0; i < 25; i++) {
        iv_mul(&t, &ctx->h_poly[i], &yp);
        iv_add(&acc, &acc, &t);
        if (i < 24) iv_mul(&yp, &yp, &y);
    }
    iv_set(out, &acc);
    iv_clear(&y); iv_clear(&yp); iv_clear(&acc); iv_clear(&t);
}

static inline void s11_hq(iv_t *out, const s11_ctx_t *ctx, const iv_t *q) {
    iv_t y, yp, acc, t, one;
    iv_init(&y); iv_init(&yp); iv_init(&acc); iv_init(&t); iv_init(&one);
    iv_set_si(&one, 1);
    iv_sqr(&y, q);
    iv_div(&y, &one, &y);
    iv_set_si(&yp, 1);
    iv_set_si(&acc, 0);
    for (int i = 0; i < 25; i++) {
        iv_mul(&t, &ctx->h_poly[i], &yp);
        iv_add(&acc, &acc, &t);
        if (i < 24) iv_mul(&yp, &yp, &y);
    }
    iv_set(out, &acc);
    iv_clear(&y); iv_clear(&yp); iv_clear(&acc); iv_clear(&t); iv_clear(&one);
}

static inline void s11_c0E(iv_t *out, const s11_ctx_t *ctx, const iv_t *R) {
    iv_t x, two, one, t;
    iv_init(&x); iv_init(&two); iv_init(&one); iv_init(&t);
    iv_set_si(&one, 1); iv_set_si(&two, 2);
    s11_eh_x(&x, ctx, R);
    iv_mul(&t, &two, &x); iv_add(&t, &one, &t); iv_mul(out, &x, &t);
    iv_clear(&x); iv_clear(&two); iv_clear(&one); iv_clear(&t);
}

static inline void s11_sE(iv_t *out, const s11_ctx_t *ctx, const iv_t *R) {
    iv_t x, c1, c2, t;
    iv_init(&x); iv_init(&c1); iv_init(&c2); iv_init(&t);
    iv_set_str(&c1, "5.2917"); iv_set_str(&c2, "1.01");
    s11_eh_x(&x, ctx, R);
    iv_mul(&t, &c1, &c2); iv_mul(&t, &t, &x); iv_div(out, &t, R);
    iv_clear(&x); iv_clear(&c1); iv_clear(&c2); iv_clear(&t);
}

/* Vof(d1_phi, d2_phi) = 2.59 * 1.01 * (sqrt(3)*(sqrt(2)*d2 + 27*d1^2) + 8*d1^2) + 0.48 * tau2_all */
static inline void s11_vof(iv_t *out, const s11_ctx_t *ctx, const iv_t *d1, const iv_t *d2) {
    iv_t c259, c101, c27, c8, c48, d1sq, t1, t2;
    iv_init(&c259); iv_init(&c101); iv_init(&c27); iv_init(&c8); iv_init(&c48);
    iv_init(&d1sq); iv_init(&t1); iv_init(&t2);
    iv_set_str(&c259, "2.59"); iv_set_str(&c101, "1.01");
    iv_set_si(&c27, 27); iv_set_si(&c8, 8); iv_set_str(&c48, "0.48");
    iv_sqr(&d1sq, d1);
    iv_mul(&t1, &ctx->sq2, d2);
    iv_mul(&t2, &c27, &d1sq);
    iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &ctx->sq3, &t1);
    iv_mul(&t2, &c8, &d1sq);
    iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &c259, &t1);
    iv_mul(&t1, &c101, &t1);
    iv_mul(&t2, &c48, &ctx->tau2_all);
    iv_add(out, &t1, &t2);
    iv_up_point(out, out);
    iv_clear(&c259); iv_clear(&c101); iv_clear(&c27); iv_clear(&c8); iv_clear(&c48);
    iv_clear(&d1sq); iv_clear(&t1); iv_clear(&t2);
}

/* Physical ordered Hessian |nabla^2 P_14| from (d0_phi, d1_phi, d2_phi) (projection.py:22-33) */
static inline void s11_physical_hessian(iv_t *out, const s11_ctx_t *ctx,
                                        const iv_t *d0, const iv_t *d1, const iv_t *d2) {
    iv_t one, two, three, four, c5, c9, c14, c20, k, k2, k4, k5, k6, k7, k8, k10;
    iv_t mf, ms, gam, dgam, proj, dproj, ddproj, d1sq, t1, t2;
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&c5);
    iv_init(&c9); iv_init(&c14); iv_init(&c20);
    iv_init(&k); iv_init(&k2); iv_init(&k4); iv_init(&k5); iv_init(&k6);
    iv_init(&k7); iv_init(&k8); iv_init(&k10);
    iv_init(&mf); iv_init(&ms); iv_init(&gam); iv_init(&dgam);
    iv_init(&proj); iv_init(&dproj); iv_init(&ddproj); iv_init(&d1sq);
    iv_init(&t1); iv_init(&t2);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&c5, 5); iv_set_si(&c9, 9); iv_set_si(&c14, 14); iv_set_si(&c20, 20);

    iv_mul(&t1, &two, d0);
    iv_sub(&t1, &one, &t1);
    iv_pow_frac_si(&k, &t1, -1, 3);
    iv_sqr(&k2, &k); iv_sqr(&k4, &k2); iv_mul(&k5, &k4, &k);
    iv_mul(&k6, &k4, &k2); iv_mul(&k7, &k6, &k); iv_sqr(&k8, &k4); iv_mul(&k10, &k8, &k2);
    iv_sqr(&d1sq, d1);

    iv_mul(&t1, &ctx->sq2, &k5); iv_mul(&mf, &t1, d1);
    iv_mul(&t1, &t1, d2);
    iv_mul(&t2, &c5, &k8); iv_mul(&t2, &t2, &d1sq);
    iv_add(&ms, &t1, &t2);

    iv_mul(&t1, &three, &k2); iv_mul(&t1, &t1, &mf); iv_div(&gam, &t1, &two);
    iv_mul(&t1, &k2, &ms); iv_sqr(&t2, &mf); iv_mul(&t2, &k4, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &three, &t1); iv_div(&dgam, &t1, &two);

    iv_set(&proj, &k4);
    iv_div(&t1, &four, &ctx->sq2); iv_mul(&t1, &t1, &k7);
    iv_mul(&dproj, &t1, d1);
    iv_mul(&t1, &t1, d2);
    iv_mul(&t2, &c14, &k10); iv_mul(&t2, &t2, &d1sq);
    iv_add(&ddproj, &t1, &t2);

    iv_mul(&t1, &four, &dgam); iv_mul(&t1, &t1, &proj); iv_add(&t1, &ddproj, &t1);
    iv_mul(&t2, &c9, &gam); iv_mul(&t2, &t2, &dproj); iv_add(&t1, &t1, &t2);
    iv_sqr(&t2, &gam); iv_mul(&t2, &c20, &t2); iv_mul(&t2, &t2, &proj); iv_add(&t1, &t1, &t2);
    iv_mul(out, &k6, &t1);
    iv_up_point(out, out);

    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&c5);
    iv_clear(&c9); iv_clear(&c14); iv_clear(&c20);
    iv_clear(&k); iv_clear(&k2); iv_clear(&k4); iv_clear(&k5); iv_clear(&k6);
    iv_clear(&k7); iv_clear(&k8); iv_clear(&k10);
    iv_clear(&mf); iv_clear(&ms); iv_clear(&gam); iv_clear(&dgam);
    iv_clear(&proj); iv_clear(&dproj); iv_clear(&ddproj); iv_clear(&d1sq);
    iv_clear(&t1); iv_clear(&t2);
}

/* Envelope of both home() (jets.py:19-25) and eh_conv() (caps2_repaired.py:58-61) */
static inline void s11_rel_eh_frame_conv(iv_t *c_out, iv_t *d_out, const s11_ctx_t *ctx,
                                         const iv_t *R0, const iv_t *c_flat, const iv_t *d_flat) {
    iv_t one, two, three, c6, c16, x, F, dg, gam, ch1, dh1, ch2, dh2, t1, t2;
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&c6); iv_init(&c16);
    iv_init(&x); iv_init(&F); iv_init(&dg); iv_init(&gam);
    iv_init(&ch1); iv_init(&dh1); iv_init(&ch2); iv_init(&dh2);
    iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3);
    iv_set_si(&c6, 6); iv_set_si(&c16, 16);

    s11_eh_x(&x, ctx, R0);
    iv_sub(&F, &one, &x);
    /* home(): dg = (x/R0) * sqrt(16*(F^-4 + 1) + 6*(1/F + 1)^2), gam = 3*dg/(2*F) */
    iv_pow_ui(&t1, &F, 4); iv_div(&t1, &one, &t1); iv_add(&t1, &t1, &one); iv_mul(&t1, &c16, &t1);
    iv_div(&t2, &one, &F); iv_add(&t2, &t2, &one); iv_sqr(&t2, &t2); iv_mul(&t2, &c6, &t2);
    iv_add(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
    iv_div(&t2, &x, R0); iv_mul(&dg, &t2, &t1);
    iv_mul(&t1, &three, &dg); iv_mul(&t2, &two, &F); iv_div(&gam, &t1, &t2);

    iv_pow_frac_si(&t1, &F, 3, 2); iv_div(&ch1, c_flat, &t1);
    iv_mul(&t1, &three, &gam); iv_mul(&t1, &t1, c_flat); iv_add(&t1, d_flat, &t1);
    iv_sqr(&t2, &F); iv_div(&dh1, &t1, &t2);

    /* eh_conv(): (1 + 1.6*x)*c, (1 + 2.1*x)*(d + 10.5*(x/R0)*c) */
    iv_set_str(&t1, "1.6"); iv_mul(&t1, &t1, &x); iv_add(&t1, &one, &t1); iv_mul(&ch2, &t1, c_flat);
    iv_set_str(&t1, "10.5"); iv_div(&t2, &x, R0); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, c_flat);
    iv_add(&t1, d_flat, &t1);
    iv_set_str(&t2, "2.1"); iv_mul(&t2, &t2, &x); iv_add(&t2, &one, &t2); iv_mul(&dh2, &t2, &t1);

    iv_max(c_out, &ch1, &ch2); iv_up_point(c_out, c_out);
    iv_max(d_out, &dh1, &dh2); iv_up_point(d_out, d_out);

    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&c6); iv_clear(&c16);
    iv_clear(&x); iv_clear(&F); iv_clear(&dg); iv_clear(&gam);
    iv_clear(&ch1); iv_clear(&dh1); iv_clear(&ch2); iv_clear(&dh2);
    iv_clear(&t1); iv_clear(&t2);
}

/* Cancellation-free radial jet3 of (phi_rad - phi_h) on [rlo_q, rhi_q] subset [1/20, 11/100]:
 *   h1_rel = P1 - (q - k_EH) = +S0 * k_EH - (1/3) * urad * b1_old * l_old
 *   h3_rel = P3 - q = +(2/3) * urad * b3_old * l_old^(-2)
 *Note: g1_flat - g1_rel = -2 * k_EH / R^2! So we get g1_rel directly by adding +2*k_EH/R^2 to g1_flat! */
static inline void s11_collar_eval_radial_rel_raw(
    const collar_cfg_t *cfg, const mpq_t rlo_q, const mpq_t rhi_q,
    jet3_t *g1_rel_out, jet3_t *g3_rel_out, jet3_t *chi_out,
    jet3_t *s0_out, jet3_t *s1_out, jet3_t *s3_out, jet3_t *t1_out, jet3_t *t3_out
) {
    jet3_t g1_flat;
    jet3_init(&g1_flat);
    collar_eval_radial_raw(cfg, rlo_q, rhi_q, &g1_flat, g3_rel_out, chi_out,
                           s0_out, s1_out, s3_out, t1_out, t3_out);
    /* Recompute 2*k_EH(R)/R^2 in jet3: since g1_flat = 2*(-((1-S0)*k_EH) - ...)/R^2,
     * adding +2*k_EH/R^2 cancels -2*k_EH/R^2: wait! Adding after would have cancellation on [0.05, 0.06]!
     * Therefore compute h1_rel = +S0*k_EH - (1/3)*urad*b1_old*l_old directly WITHOUT forming -k_EH + k_EH! */
    iv_t R_iv_val, x_iv;
    iv_init(&R_iv_val); iv_init(&x_iv);
    mpfr_set_q(R_iv_val.lo, rlo_q, MPFR_RNDD);
    mpfr_set_q(R_iv_val.hi, rhi_q, MPFR_RNDU);
    mpq_t c100, c8, c3, xlo_q, xhi_q;
    mpq_init(c100); mpq_init(c8); mpq_init(c3); mpq_init(xlo_q); mpq_init(xhi_q);
    mpq_set_si(c100, 100, 1); mpq_set_si(c8, 8, 1); mpq_set_si(c3, 3, 1);
    mpq_mul(xlo_q, c100, rlo_q); mpq_sub(xlo_q, xlo_q, c8); mpq_div(xlo_q, xlo_q, c3);
    mpq_mul(xhi_q, c100, rhi_q); mpq_sub(xhi_q, xhi_q, c8); mpq_div(xhi_q, xhi_q, c3);
    mpfr_set_q(x_iv.lo, xlo_q, MPFR_RNDD);
    mpfr_set_q(x_iv.hi, xhi_q, MPFR_RNDU);
    mpq_clear(c100); mpq_clear(c8); mpq_clear(c3); mpq_clear(xlo_q); mpq_clear(xhi_q);

    jet3_t R3, R2_3, R3_3, R4_3, a4_3, diff3, sq3j, den3, Ba3, kEH3, S0_3;
    jet3_t Bsm_u, Bsm, Pfit_u, Pfit, urad, b1_old, h1_rel, tmp, tmp2;
    jet3_init(&R3); jet3_init(&R2_3); jet3_init(&R3_3); jet3_init(&R4_3); jet3_init(&a4_3);
    jet3_init(&diff3); jet3_init(&sq3j); jet3_init(&den3); jet3_init(&Ba3);
    jet3_init(&kEH3); jet3_init(&S0_3); jet3_init(&Bsm_u); jet3_init(&Bsm);
    jet3_init(&Pfit_u); jet3_init(&Pfit); jet3_init(&urad); jet3_init(&b1_old);
    jet3_init(&h1_rel); jet3_init(&tmp); jet3_init(&tmp2);

    jet3_set_var(&R3, &R_iv_val);
    jet3_mul(&R2_3, &R3, &R3);
    jet3_mul(&R3_3, &R2_3, &R3);
    jet3_mul(&R4_3, &R2_3, &R2_3);
    jet3_set_const(&a4_3, &cfg->a4);
    jet3_sub(&diff3, &R4_3, &a4_3);
    jet3_pow_frac_si(&sq3j, &diff3, 1, 2);
    jet3_add(&den3, &sq3j, &R2_3);
    jet3_set_const(&Ba3, &cfg->Ba);
    jet3_div(&kEH3, &Ba3, &den3);
    jet3_smooth_step(&S0_3, &R_iv_val, &cfg->s0_l, &cfg->s0_r);

    iv_t inv_bh, half, third, c2;
    iv_init(&inv_bh); iv_init(&half); iv_init(&third); iv_init(&c2);
    iv_set_frac_si(&inv_bh, 100, 3);
    iv_set_frac_si(&half, 1, 2);
    iv_set_frac_si(&third, 1, 3);
    iv_set_si(&c2, 2);

    jet3_smooth_bump_unit(&Bsm_u, &x_iv);
    jet3_affine_chain(&Bsm, &Bsm_u, &inv_bh);
    jet3_cheb_poly_eval(&Pfit_u, &cfg->fit_poly, &x_iv);
    jet3_affine_chain(&Pfit, &Pfit_u, &inv_bh);
    jet3_scale(&tmp, &cfg->Ba, &S0_3);
    jet3_div(&tmp, &tmp, &R3_3);
    jet3_mul(&tmp2, &Bsm, &Pfit);
    jet3_add(&urad, &tmp, &tmp2);

    /* b1_old = (1/2) * R * l_old, where l_old = s1_out! */
    jet3_scale(&tmp, &half, &R3);
    jet3_mul(&b1_old, &tmp, s1_out);

    /* h1_rel = +S0_3 * kEH3 - (1/3) * urad * b1_old * l_old (identically 0 S0_3 on [0.05, 0.06]!) */
    jet3_mul(&tmp, &S0_3, &kEH3);
    jet3_mul(&tmp2, &urad, &b1_old);
    jet3_mul(&tmp2, &tmp2, s1_out);
    jet3_scale(&tmp2, &third, &tmp2);
    jet3_sub(&h1_rel, &tmp, &tmp2);
    jet3_scale(&tmp, &c2, &h1_rel);
    jet3_div(g1_rel_out, &tmp, &R2_3);

    iv_clear(&inv_bh); iv_clear(&half); iv_clear(&third); iv_clear(&c2);
    jet3_clear(&R3); jet3_clear(&R2_3); jet3_clear(&R3_3); jet3_clear(&R4_3); jet3_clear(&a4_3);
    jet3_clear(&diff3); jet3_clear(&sq3j); jet3_clear(&den3); jet3_clear(&Ba3);
    jet3_clear(&kEH3); jet3_clear(&S0_3); jet3_clear(&Bsm_u); jet3_clear(&Bsm);
    jet3_clear(&Pfit_u); jet3_clear(&Pfit); jet3_clear(&urad); jet3_clear(&b1_old);
    jet3_clear(&h1_rel); jet3_clear(&tmp); jet3_clear(&tmp2);
    iv_clear(&R_iv_val); iv_clear(&x_iv);
    jet3_clear(&g1_flat);
}

/* Certify relative-to-EH (c0_rel, c1_rel) on one collar cell [rlo_q, rhi_q] subset [1/20, 11/100] */
static inline void s11_certify_collar_rel_cell(
    iv_t *c0_rel_out, iv_t *c1_rel_out, const s11_ctx_t *ctx,
    const collar_cfg_t *cfg, const ewald_ctx_t *ew,
    const mpq_t rlo_q, const mpq_t rhi_q
) {
    iv_t R_hi, quarter, d_for, two, B_reg[4], DB_reg[3], h_p, f_p, tmp;
    iv_init(&R_hi); iv_init(&quarter); iv_init(&d_for); iv_init(&two);
    iv_init(&h_p); iv_init(&f_p); iv_init(&tmp);
    for (int k = 0; k < 4; k++) iv_init(&B_reg[k]);
    for (int k = 0; k < 3; k++) iv_init(&DB_reg[k]);
    iv_set_si(&two, 2);
    iv_set_q(&R_hi, rhi_q);
    iv_set_frac_si(&quarter, 1, 4);
    iv_sub(&d_for, &quarter, &R_hi);
    iv_require(mpfr_sgn(d_for.lo) > 0, "rel collar d_for > 0");

    for (int k = 0; k < 4; k++) {
        ewald_bound_Dk_pot_home_reg(&h_p, ew, k, &R_hi);
        ewald_bound_Dk_pot_foreign(&f_p, ew, k, &d_for);
        iv_mul(&tmp, &two, &f_p); iv_add(&tmp, &h_p, &tmp);
        iv_mul(&B_reg[k], &cfg->Ba, &tmp); iv_up_point(&B_reg[k], &B_reg[k]);
    }
    for (int k = 0; k < 3; k++) {
        ewald_bound_Dk_dpot_home_reg(&h_p, ew, k, &R_hi);
        ewald_bound_Dk_dpot_foreign(&f_p, ew, k, &d_for);
        iv_mul(&tmp, &two, &f_p); iv_add(&tmp, &h_p, &tmp);
        iv_mul(&DB_reg[k], &cfg->Ba, &tmp); iv_up_point(&DB_reg[k], &DB_reg[k]);
    }

    /* Subdivide into 2 subcells of width 1/20000 with midpoint-Taylor tightening */
    const int nsub = 2;
    iv_set_si(c0_rel_out, 0);
    iv_set_si(c1_rel_out, 0);
    mpq_t sub_lo, sub_hi, rmid_q, hw_q, step_q, q2, qn;
    mpq_init(sub_lo); mpq_init(sub_hi); mpq_init(rmid_q); mpq_init(hw_q);
    mpq_init(step_q); mpq_init(q2); mpq_init(qn);
    mpq_set_si(q2, 2, 1); mpq_set_si(qn, nsub, 1);
    mpq_sub(step_q, rhi_q, rlo_q); mpq_div(step_q, step_q, qn);

    for (int h = 0; h < nsub; h++) {
        if (h == 0) mpq_set(sub_lo, rlo_q);
        else mpq_set(sub_lo, sub_hi);
        if (h + 1 == nsub) mpq_set(sub_hi, rhi_q);
        else mpq_add(sub_hi, sub_lo, step_q);

        mpq_add(rmid_q, sub_lo, sub_hi); mpq_div(rmid_q, rmid_q, q2);
        mpq_sub(hw_q, sub_hi, sub_lo); mpq_div(hw_q, hw_q, q2);
        iv_t R_iv, R_lo_pt, half_w;
        iv_init(&R_iv); iv_init(&R_lo_pt); iv_init(&half_w);
        mpfr_set_q(R_iv.lo, sub_lo, MPFR_RNDD);
        mpfr_set_q(R_iv.hi, sub_hi, MPFR_RNDU);
        iv_set_q(&R_lo_pt, sub_lo);
        iv_set_q(&half_w, hw_q); iv_up_point(&half_w, &half_w);

        jet3_t g1_m, g3_m, chi_m, s0_m, s1_m, s3_m, t1_m, t3_m;
        jet3_t g1_i, g3_i, chi_i, s0_i, s1_i, s3_i, t1_i, t3_i;
        jet3_t g1, g3, chi, s0, s1, s3, t1, t3;
        jet3_init(&g1_m); jet3_init(&g3_m); jet3_init(&chi_m);
        jet3_init(&s0_m); jet3_init(&s1_m); jet3_init(&s3_m); jet3_init(&t1_m); jet3_init(&t3_m);
        jet3_init(&g1_i); jet3_init(&g3_i); jet3_init(&chi_i);
        jet3_init(&s0_i); jet3_init(&s1_i); jet3_init(&s3_i); jet3_init(&t1_i); jet3_init(&t3_i);
        jet3_init(&g1); jet3_init(&g3); jet3_init(&chi);
        jet3_init(&s0); jet3_init(&s1); jet3_init(&s3); jet3_init(&t1); jet3_init(&t3);

        s11_collar_eval_radial_rel_raw(cfg, rmid_q, rmid_q, &g1_m, &g3_m, &chi_m, &s0_m, &s1_m, &s3_m, &t1_m, &t3_m);
        s11_collar_eval_radial_rel_raw(cfg, sub_lo, sub_hi, &g1_i, &g3_i, &chi_i, &s0_i, &s1_i, &s3_i, &t1_i, &t3_i);
        jet3_tighten_midpoint(&g1,  &g1_m,  &g1_i,  &half_w);
        jet3_tighten_midpoint(&g3,  &g3_m,  &g3_i,  &half_w);
        jet3_tighten_midpoint(&chi, &chi_m, &chi_i, &half_w);
        jet3_tighten_midpoint(&s0,  &s0_m,  &s0_i,  &half_w);
        jet3_tighten_midpoint(&s1,  &s1_m,  &s1_i,  &half_w);
        jet3_tighten_midpoint(&s3,  &s3_m,  &s3_i,  &half_w);
        jet3_tighten_midpoint(&t1,  &t1_m,  &t1_i,  &half_w);
        jet3_tighten_midpoint(&t3,  &t3_m,  &t3_i,  &half_w);

        iv_t a0, a1, a2, b0, b1, b2, rad0, rad1;
        iv_init(&a0); iv_init(&a1); iv_init(&a2); iv_init(&b0); iv_init(&b1); iv_init(&b2);
        iv_init(&rad0); iv_init(&rad1);
        eval_omega_i_sq_norms(&g1, &R_iv, &a0, &a1, &a2);
        eval_omega_i_sq_norms(&g3, &R_iv, &b0, &b1, &b2);
        iv_mul(&tmp, &two, &a0); iv_add(&tmp, &tmp, &b0); iv_sqrt(&rad0, &tmp);
        iv_mul(&tmp, &two, &a1); iv_add(&tmp, &tmp, &b1); iv_sqrt(&rad1, &tmp);

        iv_t C_chi[4], z0, z1, cf;
        for (int k = 0; k < 4; k++) iv_init(&C_chi[k]);
        iv_init(&z0); iv_init(&z1); iv_init(&cf);
        eval_scalar_radial_norms(&chi, &R_iv, C_chi);

        jet3_t onej, is0, is1, is3, it1, it3;
        jet3_init(&onej); jet3_init(&is0); jet3_init(&is1); jet3_init(&is3);
        jet3_init(&it1); jet3_init(&it3);
        jet3_set_const_si(&onej, 1);
        jet3_div(&is0, &onej, &s0); jet3_div(&is1, &onej, &s1); jet3_div(&is3, &onej, &s3);
        jet3_div(&it1, &onej, &t1); jet3_div(&it3, &onej, &t3);

        iv_t E_m[4], F_m[4], E2[4], F2[4], A_m[4], Ainv[4], DP[4], CB[4], DPCB[4];
        for (int k = 0; k < 4; k++) {
            iv_init(&E_m[k]); iv_init(&F_m[k]); iv_init(&E2[k]); iv_init(&F2[k]);
            iv_init(&A_m[k]); iv_init(&Ainv[k]); iv_init(&DP[k]); iv_init(&CB[k]); iv_init(&DPCB[k]);
        }
        eval_M_minus_I_norms(&s0,  &s1,  &s3,  &t1,  &t3,  &R_iv, E_m);
        eval_M_minus_I_norms(&is0, &is1, &is3, &it1, &it3, &R_iv, F_m);
        leibniz_mul4(E2, E_m, E_m);
        leibniz_mul4(F2, F_m, F_m);
        for (int k = 0; k < 4; k++) {
            iv_mul(&tmp, &two, &E_m[k]); iv_add(&A_m[k], &tmp, &E2[k]);
            iv_mul(&tmp, &two, &F_m[k]); iv_add(&Ainv[k], &tmp, &F2[k]);
            if (k == 0) { iv_set_si(&cf, 1); iv_add(&Ainv[k], &Ainv[k], &cf); }
        }
        leibniz_mul4(DP, A_m, Ainv);
        for (int k = 0; k < 4; k++) iv_mul(&DP[k], &two, &DP[k]);
        leibniz_mul4(CB, C_chi, B_reg);
        leibniz_mul4(DPCB, DP, CB);

        /* z0 = C_chi[1]*B_reg[0] + C_chi[0]*DB_reg[0] + sqrt(3)*DPCB[1] */
        iv_mul(&z0, &C_chi[1], &B_reg[0]);
        iv_mul(&tmp, &C_chi[0], &DB_reg[0]); iv_add(&z0, &z0, &tmp);
        iv_mul(&tmp, &ew->sq3, &DPCB[1]); iv_add(&z0, &z0, &tmp);

        /* z1 = C_chi[1]*B_reg[1] + C_chi[2]*B_reg[0] + C_chi[0]*DB_reg[1] + C_chi[1]*DB_reg[0] + sqrt(3)*DPCB[2] */
        iv_mul(&z1, &C_chi[1], &B_reg[1]);
        iv_mul(&tmp, &C_chi[2], &B_reg[0]); iv_add(&z1, &z1, &tmp);
        iv_mul(&tmp, &C_chi[0], &DB_reg[1]); iv_add(&z1, &z1, &tmp);
        iv_mul(&tmp, &C_chi[1], &DB_reg[0]); iv_add(&z1, &z1, &tmp);
        iv_mul(&tmp, &ew->sq3, &DPCB[2]); iv_add(&z1, &z1, &tmp);

        iv_add(&rad0, &rad0, &z0);
        iv_add(&rad1, &rad1, &z1);

        iv_t ch, dh;
        iv_init(&ch); iv_init(&dh);
        s11_rel_eh_frame_conv(&ch, &dh, ctx, &R_lo_pt, &rad0, &rad1);
        iv_max(c0_rel_out, c0_rel_out, &ch);
        iv_max(c1_rel_out, c1_rel_out, &dh);

        iv_clear(&ch); iv_clear(&dh);
        for (int k = 0; k < 4; k++) {
            iv_clear(&E_m[k]); iv_clear(&F_m[k]); iv_clear(&E2[k]); iv_clear(&F2[k]);
            iv_clear(&A_m[k]); iv_clear(&Ainv[k]); iv_clear(&DP[k]); iv_clear(&CB[k]); iv_clear(&DPCB[k]);
        }
        jet3_clear(&onej); jet3_clear(&is0); jet3_clear(&is1); jet3_clear(&is3);
        jet3_clear(&it1); jet3_clear(&it3);
        for (int k = 0; k < 4; k++) iv_clear(&C_chi[k]);
        iv_clear(&z0); iv_clear(&z1); iv_clear(&cf);
        iv_clear(&a0); iv_clear(&a1); iv_clear(&a2); iv_clear(&b0); iv_clear(&b1); iv_clear(&b2);
        iv_clear(&rad0); iv_clear(&rad1);
        jet3_clear(&g1_m); jet3_clear(&g3_m); jet3_clear(&chi_m);
        jet3_clear(&s0_m); jet3_clear(&s1_m); jet3_clear(&s3_m); jet3_clear(&t1_m); jet3_clear(&t3_m);
        jet3_clear(&g1_i); jet3_clear(&g3_i); jet3_clear(&chi_i);
        jet3_clear(&s0_i); jet3_clear(&s1_i); jet3_clear(&s3_i); jet3_clear(&t1_i); jet3_clear(&t3_i);
        jet3_clear(&g1); jet3_clear(&g3); jet3_clear(&chi);
        jet3_clear(&s0); jet3_clear(&s1); jet3_clear(&s3); jet3_clear(&t1); jet3_clear(&t3);
        iv_clear(&R_iv); iv_clear(&R_lo_pt); iv_clear(&half_w);
    }

    mpq_clear(sub_lo); mpq_clear(sub_hi); mpq_clear(rmid_q); mpq_clear(hw_q);
    mpq_clear(step_q); mpq_clear(q2); mpq_clear(qn);
    for (int k = 0; k < 4; k++) iv_clear(&B_reg[k]);
    for (int k = 0; k < 3; k++) iv_clear(&DB_reg[k]);
    iv_clear(&R_hi); iv_clear(&quarter); iv_clear(&d_for); iv_clear(&two);
    iv_clear(&h_p); iv_clear(&f_p); iv_clear(&tmp);
}


#endif /* G2_STEP11_REL_COLLAR_MPFR_H */
