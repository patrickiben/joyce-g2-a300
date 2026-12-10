#ifndef G2_COLLAR_PHI_JETS_H
#define G2_COLLAR_PHI_JETS_H

/*
 * Clean-Room Outward-Rounded MPFR-192 Evaluator for phi_a on Omega = {R >= 1/20}:
 *   - Transition collar R in [1/20, 11/100]: phi_a = phi_rad + d(P_old(chi * beta_reg))
 *   - Outer tube R in [11/100, 3/25] and Far exterior R >= 3/25: phi_a = phi_canon + d(eta_B)
 *
 * Uses proved U(2)-equivariant sum-of-squares formulas for phi_rad, exact Cartesian
 * rank-2 decomposition for M_old - I_7 and M_old^(-1) - I_7, midpoint-Taylor tightening,
 * and proved Prop. 2.5 + exact C_Gamma=1, C_R=sqrt(3) metric/curvature/torsion conversion.
 */

#include "../common/mpfr_jet4.h"
#include "ewald_bounds.h"
#include "sharp_torsion.h"

#define MAX_FIT_COEFFS 80
#define MAX_CHI_COEFFS 20

typedef struct {
    iv_t a, a4, Ba;
    iv_t r_lo, r_hi;
    iv_t s0_l, s0_r;
    iv_t b_mid, b_half;
    int n_fit, n_chi;
    iv_t fit[MAX_FIT_COEFFS];
    iv_t chi[MAX_CHI_COEFFS];
    cheb_poly_t fit_poly, chi_poly;
} collar_cfg_t;

typedef struct {
    iv_t d0_phi, d1_phi, d2_phi;
    iv_t c0_g, c1_g, c2_g;
    iv_t k_g, Gamma, Rm, tau, tau2;
} step2_cell_bounds_t;

static inline void cell_bounds_init(step2_cell_bounds_t *b) {
    iv_init(&b->d0_phi); iv_init(&b->d1_phi); iv_init(&b->d2_phi);
    iv_init(&b->c0_g); iv_init(&b->c1_g); iv_init(&b->c2_g);
    iv_init(&b->k_g); iv_init(&b->Gamma); iv_init(&b->Rm);
    iv_init(&b->tau); iv_init(&b->tau2);
    iv_set_si(&b->d0_phi, 0); iv_set_si(&b->d1_phi, 0); iv_set_si(&b->d2_phi, 0);
    iv_set_si(&b->c0_g, 0); iv_set_si(&b->c1_g, 0); iv_set_si(&b->c2_g, 0);
    iv_set_si(&b->k_g, 0); iv_set_si(&b->Gamma, 0); iv_set_si(&b->Rm, 0);
    iv_set_si(&b->tau, 0); iv_set_si(&b->tau2, 0);
}

static inline void cell_bounds_clear(step2_cell_bounds_t *b) {
    iv_clear(&b->d0_phi); iv_clear(&b->d1_phi); iv_clear(&b->d2_phi);
    iv_clear(&b->c0_g); iv_clear(&b->c1_g); iv_clear(&b->c2_g);
    iv_clear(&b->k_g); iv_clear(&b->Gamma); iv_clear(&b->Rm);
    iv_clear(&b->tau); iv_clear(&b->tau2);
}

static inline void cell_bounds_max(step2_cell_bounds_t *o, const step2_cell_bounds_t *a, const step2_cell_bounds_t *b) {
    iv_max(&o->d0_phi, &a->d0_phi, &b->d0_phi); iv_max(&o->d1_phi, &a->d1_phi, &b->d1_phi); iv_max(&o->d2_phi, &a->d2_phi, &b->d2_phi);
    iv_max(&o->c0_g,   &a->c0_g,   &b->c0_g);   iv_max(&o->c1_g,   &a->c1_g,   &b->c1_g);   iv_max(&o->c2_g,   &a->c2_g,   &b->c2_g);
    iv_max(&o->k_g,    &a->k_g,    &b->k_g);    iv_max(&o->Gamma,  &a->Gamma,  &b->Gamma);  iv_max(&o->Rm,     &a->Rm,     &b->Rm);
    iv_max(&o->tau,    &a->tau,    &b->tau);    iv_max(&o->tau2,   &a->tau2,   &b->tau2);
}

static inline void cell_bounds_max_into(step2_cell_bounds_t *acc, const step2_cell_bounds_t *b) { cell_bounds_max(acc, acc, b); }

static inline void collar_cfg_load(collar_cfg_t *cfg, const char *path) {
    FILE *fp = fopen(path, "r");
    iv_require(fp != NULL, "open collar coeffs dat");
    iv_init(&cfg->a); iv_init(&cfg->a4); iv_init(&cfg->Ba);
    iv_init(&cfg->r_lo); iv_init(&cfg->r_hi);
    iv_init(&cfg->s0_l); iv_init(&cfg->s0_r);
    iv_init(&cfg->b_mid); iv_init(&cfg->b_half);
    for (int i = 0; i < MAX_FIT_COEFFS; i++) iv_init(&cfg->fit[i]);
    for (int i = 0; i < MAX_CHI_COEFFS; i++) iv_init(&cfg->chi[i]);
    cfg->n_fit = 0; cfg->n_chi = 0;

    char key[64], s1[256];
    int idx;
    while (fscanf(fp, "%63s", key) == 1) {
        if (strcmp(key, "A") == 0) { iv_require(fscanf(fp, "%255s", s1) == 1, "A"); iv_set_str(&cfg->a, s1); }
        else if (strcmp(key, "BA") == 0) { iv_require(fscanf(fp, "%255s", s1) == 1, "BA"); iv_set_str(&cfg->Ba, s1); }
        else if (strcmp(key, "R_LO") == 0) { iv_require(fscanf(fp, "%255s", s1) == 1, "R_LO"); iv_set_str(&cfg->r_lo, s1); }
        else if (strcmp(key, "R_HI") == 0) { iv_require(fscanf(fp, "%255s", s1) == 1, "R_HI"); iv_set_str(&cfg->r_hi, s1); }
        else if (strcmp(key, "N_FIT") == 0) { iv_require(fscanf(fp, "%d", &cfg->n_fit) == 1 && cfg->n_fit <= MAX_FIT_COEFFS, "N_FIT"); }
        else if (strcmp(key, "FIT") == 0) {
            iv_require(fscanf(fp, "%d %255s", &idx, s1) == 2 && idx >= 0 && idx < cfg->n_fit, "FIT");
            iv_set_str(&cfg->fit[idx], s1);
        } else if (strcmp(key, "N_CHI") == 0) { iv_require(fscanf(fp, "%d", &cfg->n_chi) == 1 && cfg->n_chi <= MAX_CHI_COEFFS, "N_CHI"); }
        else if (strcmp(key, "CHI") == 0) {
            iv_require(fscanf(fp, "%d %255s", &idx, s1) == 2 && idx >= 0 && idx < cfg->n_chi, "CHI");
            iv_set_str(&cfg->chi[idx], s1);
        } else {
            iv_require(0, "unknown key in collar dat");
        }
    }
    fclose(fp);
    iv_require(cfg->n_fit > 0 && cfg->n_chi > 0, "loaded collar coeffs");
    iv_pow_ui(&cfg->a4, &cfg->a, 4);
    iv_set_frac_si(&cfg->s0_l, 3, 50);
    iv_set_frac_si(&cfg->s0_r, 1, 10);
    iv_set_frac_si(&cfg->b_mid, 2, 25);   /* 0.08 */
    iv_set_frac_si(&cfg->b_half, 3, 100); /* 0.03 */
    cheb_poly_init(&cfg->fit_poly, cfg->fit, cfg->n_fit);
    cheb_poly_init(&cfg->chi_poly, cfg->chi, cfg->n_chi);
}

static inline void collar_cfg_clear(collar_cfg_t *cfg) {
    cheb_poly_clear(&cfg->fit_poly);
    cheb_poly_clear(&cfg->chi_poly);
    iv_clear(&cfg->a); iv_clear(&cfg->a4); iv_clear(&cfg->Ba);
    iv_clear(&cfg->r_lo); iv_clear(&cfg->r_hi);
    iv_clear(&cfg->s0_l); iv_clear(&cfg->s0_r);
    iv_clear(&cfg->b_mid); iv_clear(&cfg->b_half);
    for (int i = 0; i < MAX_FIT_COEFFS; i++) iv_clear(&cfg->fit[i]);
    for (int i = 0; i < MAX_CHI_COEFFS; i++) iv_clear(&cfg->chi[i]);
}

/* Convert certified flat 3-form bounds (d0, d1, d2) -> physical metric/Gamma/Rm/tau2 via Prop. 2.5 */
static inline void step2_convert_phi_to_geom(step2_cell_bounds_t *b) {
    iv_t one, two, sq2, sq3, c5, two_d0, om2d0, k2, k4, k5, k6, k8;
    iv_t d1_2, g_sq, t1, t2;
    iv_init(&one); iv_init(&two); iv_init(&sq2); iv_init(&sq3); iv_init(&c5);
    iv_init(&two_d0); iv_init(&om2d0);
    iv_init(&k2); iv_init(&k4); iv_init(&k5); iv_init(&k6); iv_init(&k8);
    iv_init(&d1_2); iv_init(&g_sq); iv_init(&t1); iv_init(&t2);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&c5, 5);
    iv_sqrt(&sq2, &two);
    iv_set_si(&t1, 3); iv_sqrt(&sq3, &t1);

    iv_mul(&two_d0, &two, &b->d0_phi);
    iv_require_lt_exact(&two_d0, "1", "Prop. 2.5 positivity requires 2*d0_phi < 1");
    iv_sub(&om2d0, &one, &two_d0);
    /* k_g <= (1 - 2*d0_phi)^(-1/3) */
    iv_pow_frac_si(&b->k_g, &om2d0, -1, 3);
    iv_up_point(&b->k_g, &b->k_g);

    iv_pow_ui(&k2, &b->k_g, 2);
    iv_pow_ui(&k4, &b->k_g, 4);
    iv_pow_ui(&k5, &b->k_g, 5);
    iv_pow_ui(&k6, &b->k_g, 6);
    iv_pow_ui(&k8, &b->k_g, 8);
    iv_sqr(&d1_2, &b->d1_phi);

    /* c0_g <= sqrt(2) * k^5 * d0_phi */
    iv_mul(&t1, &sq2, &k5); iv_mul(&b->c0_g, &t1, &b->d0_phi); iv_up_point(&b->c0_g, &b->c0_g);
    /* c1_g <= sqrt(2) * k^5 * d1_phi */
    iv_mul(&b->c1_g, &t1, &b->d1_phi); iv_up_point(&b->c1_g, &b->c1_g);
    /* c2_g <= sqrt(2) * k^5 * d2_phi + 5 * k^8 * d1_phi^2 */
    iv_mul(&t1, &t1, &b->d2_phi);
    iv_mul(&t2, &c5, &k8); iv_mul(&t2, &t2, &d1_2);
    iv_add(&b->c2_g, &t1, &t2); iv_up_point(&b->c2_g, &b->c2_g);

    /* Gamma <= k^2 * c1_g (exact proved C_Gamma = 1!) */
    iv_mul(&b->Gamma, &k2, &b->c1_g); iv_up_point(&b->Gamma, &b->Gamma);

    /* Rm <= sqrt(3) * k^4 * c2_g + 2 * k^6 * Gamma^2 (exact proved C_R = sqrt(3)!) */
    iv_mul(&t1, &sq3, &k4); iv_mul(&t1, &t1, &b->c2_g);
    iv_sqr(&g_sq, &b->Gamma);
    iv_mul(&t2, &two, &k6); iv_mul(&t2, &t2, &g_sq);
    iv_add(&b->Rm, &t1, &t2); iv_up_point(&b->Rm, &b->Rm);

    /* tau <= sqrt(5) * k^4 * d1_phi, tau^2 <= 5 * k^8 * d1_phi^2 (Prop. 2.5(c)) */
    iv_sqrt(&t1, &c5);
    iv_mul(&t1, &t1, &k4);
    iv_mul(&b->tau, &t1, &b->d1_phi);
    iv_up_point(&b->tau, &b->tau);
    iv_mul(&b->tau2, &c5, &k8); iv_mul(&b->tau2, &b->tau2, &d1_2); iv_up_point(&b->tau2, &b->tau2);

    iv_clear(&one); iv_clear(&two); iv_clear(&sq2); iv_clear(&sq3); iv_clear(&c5);
    iv_clear(&two_d0); iv_clear(&om2d0);
    iv_clear(&k2); iv_clear(&k4); iv_clear(&k5); iv_clear(&k6); iv_clear(&k8);
    iv_clear(&d1_2); iv_clear(&g_sq); iv_clear(&t1); iv_clear(&t2);
}

/* Raw radial collar jet3 evaluation on exact rational closed interval [rlo_q, rhi_q] subset [1/20, 11/100].
 * Computes x_iv = (100*R - 8)/3 in exact mpq_t BEFORE outward rounding so endpoints +-1 are exact (0 ULP). */
static inline void collar_eval_radial_raw(
    const collar_cfg_t *cfg, const mpq_t rlo_q, const mpq_t rhi_q,
    jet3_t *g1_out, jet3_t *g3_out, jet3_t *chi_out,
    jet3_t *s0_out, jet3_t *s1_out, jet3_t *s3_out, jet3_t *t1_out, jet3_t *t3_out
) {
    iv_t R_iv_val, x_iv;
    iv_init(&R_iv_val); iv_init(&x_iv);
    mpfr_set_q(R_iv_val.lo, rlo_q, MPFR_RNDD);
    mpfr_set_q(R_iv_val.hi, rhi_q, MPFR_RNDU);
    iv_check(&R_iv_val, "collar R_iv_val");
    const iv_t *R_iv = &R_iv_val;

    /* Exact mpq computation of x_lo = (100*rlo_q - 8)/3 and x_hi = (100*rhi_q - 8)/3 */
    mpq_t c100, c8, c3, xlo_q, xhi_q;
    mpq_init(c100); mpq_init(c8); mpq_init(c3); mpq_init(xlo_q); mpq_init(xhi_q);
    mpq_set_si(c100, 100, 1); mpq_set_si(c8, 8, 1); mpq_set_si(c3, 3, 1);
    mpq_mul(xlo_q, c100, rlo_q); mpq_sub(xlo_q, xlo_q, c8); mpq_div(xlo_q, xlo_q, c3);
    mpq_mul(xhi_q, c100, rhi_q); mpq_sub(xhi_q, xhi_q, c8); mpq_div(xhi_q, xhi_q, c3);
    mpfr_set_q(x_iv.lo, xlo_q, MPFR_RNDD);
    mpfr_set_q(x_iv.hi, xhi_q, MPFR_RNDU);
    iv_check(&x_iv, "collar x_iv exact mpq");
    mpq_clear(c100); mpq_clear(c8); mpq_clear(c3); mpq_clear(xlo_q); mpq_clear(xhi_q);
    /* 1. Compute jet4 of p_old(R) = q(R) - (1 - S_0(R)) * k_EH(R) */
    jet4_t R4, R2_4, R4_4, a4_4, diff4, sq4, den4, Ba4, kEH4, S0_4, one4, omS0_4, dk4, q4, pold4;
    jet4_init(&R4); jet4_init(&R2_4); jet4_init(&R4_4); jet4_init(&a4_4);
    jet4_init(&diff4); jet4_init(&sq4); jet4_init(&den4); jet4_init(&Ba4);
    jet4_init(&kEH4); jet4_init(&S0_4); jet4_init(&one4); jet4_init(&omS0_4);
    jet4_init(&dk4); jet4_init(&q4); jet4_init(&pold4);

    jet4_set_var(&R4, R_iv);
    jet4_mul(&R2_4, &R4, &R4);
    jet4_mul(&R4_4, &R2_4, &R2_4);
    jet4_set_const(&a4_4, &cfg->a4);
    jet4_sub(&diff4, &R4_4, &a4_4);
    jet4_pow_frac_si(&sq4, &diff4, 1, 2);
    jet4_add(&den4, &sq4, &R2_4);
    jet4_set_const(&Ba4, &cfg->Ba);
    jet4_div(&kEH4, &Ba4, &den4);

    jet4_smooth_step(&S0_4, R_iv, &cfg->s0_l, &cfg->s0_r);
    jet4_set_const_si(&one4, 1);
    jet4_sub(&omS0_4, &one4, &S0_4);
    jet4_mul(&dk4, &omS0_4, &kEH4); /* = q - p_old */

    iv_t q14; iv_init(&q14); iv_set_frac_si(&q14, 1, 4);
    jet4_scale(&q4, &q14, &R2_4);
    jet4_sub(&pold4, &q4, &dk4);

    /* Extract jet3 of p_old, p_old', dk = q - p_old, S_0 */
    jet3_t pold, pold_p, dk3, S0_3;
    jet3_init(&pold); jet3_init(&pold_p); jet3_init(&dk3); jet3_init(&S0_3);
    jet4_to_jet3(&pold, &pold4);
    jet4_deriv_to_jet3(&pold_p, &pold4);
    jet4_to_jet3(&dk3, &dk4);
    jet4_to_jet3(&S0_3, &S0_4);

    /* 2. Build R, R^2, R^3, q, q', a1 = 2 p_old'/R, c1 = 4 p_old/R^2, l_old, b1_old, b3_old */
    jet3_t R3, R2_3, R3_3, a1, c1, ac, l_old, b1_old, b3_old, tmp, tmp2;
    jet3_init(&R3); jet3_init(&R2_3); jet3_init(&R3_3);
    jet3_init(&a1); jet3_init(&c1); jet3_init(&ac);
    jet3_init(&l_old); jet3_init(&b1_old); jet3_init(&b3_old);
    jet3_init(&tmp); jet3_init(&tmp2);

    iv_t c2, c4, half, third, two3;
    iv_init(&c2); iv_init(&c4); iv_init(&half); iv_init(&third); iv_init(&two3);
    iv_set_si(&c2, 2); iv_set_si(&c4, 4);
    iv_set_frac_si(&half, 1, 2);
    iv_set_frac_si(&third, 1, 3);
    iv_set_frac_si(&two3, 2, 3);

    jet3_set_var(&R3, R_iv);
    jet3_mul(&R2_3, &R3, &R3);
    jet3_mul(&R3_3, &R2_3, &R3);

    jet3_scale(&tmp, &c2, &pold_p);
    jet3_div(&a1, &tmp, &R3);
    jet3_scale(&tmp, &c4, &pold);
    jet3_div(&c1, &tmp, &R2_3);
    jet3_mul(&ac, &a1, &c1);
    jet3_pow_frac_si(&l_old, &ac, 1, 6);

    jet3_scale(&tmp, &half, &R3);
    jet3_mul(&b1_old, &tmp, &l_old);
    jet3_mul(&tmp, &l_old, &b1_old);
    jet3_div(&b3_old, &pold, &tmp);

    /* Diagonal scaling factors of phi_old: s0 = a1^(2/3) c1^(-1/3), s1 = t1 = l_old,
     * s3 = a1^(-1/3) c1^(2/3), t3 = l_old^(-2) */
    jet3_pow_frac_si(&tmp, &a1, 2, 3);
    jet3_pow_frac_si(&tmp2, &c1, -1, 3);
    jet3_mul(s0_out, &tmp, &tmp2);
    jet3_set(s1_out, &l_old);
    jet3_set(t1_out, &l_old);
    jet3_pow_frac_si(&tmp, &a1, -1, 3);
    jet3_pow_frac_si(&tmp2, &c1, 2, 3);
    jet3_mul(s3_out, &tmp, &tmp2);
    jet3_pow_frac_si(t3_out, &l_old, -2, 1);

    /* 3. Smooth bump B_sm, Chebyshev P_fit(x) & P_chi(x), u_rad, h1 = P1-q, h3 = P3-q, chi */
    iv_t inv_bh;
    iv_init(&inv_bh);
    iv_set_frac_si(&inv_bh, 100, 3); /* exact 1 / 0.03 = 100/3 */

    jet3_t Bsm, Pfit_u, Pfit, Pchi_u, Pchi, urad, h1, h3, S_chi;
    jet3_init(&Bsm); jet3_init(&Pfit_u); jet3_init(&Pfit);
    jet3_init(&Pchi_u); jet3_init(&Pchi); jet3_init(&urad);
    jet3_init(&h1); jet3_init(&h3); jet3_init(&S_chi);

    jet3_t Bsm_u;
    jet3_init(&Bsm_u);
    jet3_smooth_bump_unit(&Bsm_u, &x_iv);
    jet3_affine_chain(&Bsm, &Bsm_u, &inv_bh);
    jet3_clear(&Bsm_u);
    jet3_cheb_poly_eval(&Pfit_u, &cfg->fit_poly, &x_iv);
    jet3_affine_chain(&Pfit, &Pfit_u, &inv_bh);
    jet3_cheb_poly_eval(&Pchi_u, &cfg->chi_poly, &x_iv);
    jet3_affine_chain(&Pchi, &Pchi_u, &inv_bh);

    /* u_rad = Ba * S0 / R^3 + B_sm * P_fit */
    jet3_scale(&tmp, &cfg->Ba, &S0_3);
    jet3_div(&tmp, &tmp, &R3_3);
    jet3_mul(&tmp2, &Bsm, &Pfit);
    jet3_add(&urad, &tmp, &tmp2);

    /* h1 = P1 - q = -dk3 - (1/3) * urad * b1_old * l_old (zero O(1)-O(1) cancellation!) */
    jet3_mul(&tmp, &urad, &b1_old);
    jet3_mul(&tmp, &tmp, &l_old);
    jet3_scale(&tmp, &third, &tmp);
    jet3_neg(&tmp2, &dk3);
    jet3_sub(&h1, &tmp2, &tmp);

    /* h3 = P3 - q = +(2/3) * urad * b3_old * l_old^(-2) */
    jet3_mul(&tmp, &urad, &b3_old);
    jet3_mul(&tmp, &tmp, t3_out);
    jet3_scale(&h3, &two3, &tmp);

    /* g1 = 2 h1 / R^2, g3 = 2 h3 / R^2 */
    jet3_scale(&tmp, &c2, &h1); jet3_div(g1_out, &tmp, &R2_3);
    jet3_scale(&tmp, &c2, &h3); jet3_div(g3_out, &tmp, &R2_3);

    /* chi = S(R; 1/20, 11/100) + B_sm * P_chi */
    jet3_smooth_step(&S_chi, R_iv, &cfg->r_lo, &cfg->r_hi);
    jet3_mul(&tmp, &Bsm, &Pchi);
    jet3_add(chi_out, &S_chi, &tmp);

    jet3_clear(&Bsm); jet3_clear(&Pfit_u); jet3_clear(&Pfit);
    jet3_clear(&Pchi_u); jet3_clear(&Pchi); jet3_clear(&urad);
    jet3_clear(&h1); jet3_clear(&h3); jet3_clear(&S_chi);
    iv_clear(&inv_bh); iv_clear(&x_iv); iv_clear(&R_iv_val);
    iv_clear(&c2); iv_clear(&c4); iv_clear(&half); iv_clear(&third); iv_clear(&two3);
    jet3_clear(&R3); jet3_clear(&R2_3); jet3_clear(&R3_3);
    jet3_clear(&a1); jet3_clear(&c1); jet3_clear(&ac);
    jet3_clear(&l_old); jet3_clear(&b1_old); jet3_clear(&b3_old);
    jet3_clear(&tmp); jet3_clear(&tmp2);
    jet3_clear(&pold); jet3_clear(&pold_p); jet3_clear(&dk3); jet3_clear(&S0_3);
    iv_clear(&q14);
    jet4_clear(&R4); jet4_clear(&R2_4); jet4_clear(&R4_4); jet4_clear(&a4_4);
    jet4_clear(&diff4); jet4_clear(&sq4); jet4_clear(&den4); jet4_clear(&Ba4);
    jet4_clear(&kEH4); jet4_clear(&S0_4); jet4_clear(&one4); jet4_clear(&omS0_4);
    jet4_clear(&dk4); jet4_clear(&q4); jet4_clear(&pold4);
}

/* Exact U(2)-invariant Cartesian norms |D^k Omega_i|_0^2 from jet3 of g_i(R) = 2 h_i(R)/R^2 */
static inline void eval_omega_i_sq_norms(
    const jet3_t *g_j, const iv_t *R_iv, iv_t *n0_sq, iv_t *n1_sq, iv_t *n2_sq
) {
    iv_t d0, d1, d2, d3, v0, v1, v2, v3, R2, R3, R4;
    iv_t t1, t2, t3, t4, cf;
    iv_init(&d0); iv_init(&d1); iv_init(&d2); iv_init(&d3);
    iv_init(&v0); iv_init(&v1); iv_init(&v2); iv_init(&v3);
    iv_init(&R2); iv_init(&R3); iv_init(&R4);
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&t4); iv_init(&cf);

    jet3_get_deriv(&d0, g_j, 0);
    jet3_get_deriv(&d1, g_j, 1);
    jet3_get_deriv(&d2, g_j, 2);
    jet3_get_deriv(&d3, g_j, 3);
    iv_sqr(&R2, R_iv); iv_mul(&R3, &R2, R_iv); iv_sqr(&R4, &R2);

    iv_set(&v0, &d0);
    iv_mul(&v1, R_iv, &d1);
    iv_mul(&v2, &R2, &d2);
    iv_mul(&v3, &R3, &d3);

    /* n0_sq = 4*v0^2 + (2*v0 + v1)^2 */
    iv_sqr(&t1, &v0); iv_set_si(&cf, 4); iv_mul(&t1, &cf, &t1);
    iv_set_si(&cf, 2); iv_mul(&t2, &cf, &v0); iv_add(&t2, &t2, &v1); iv_sqr(&t2, &t2);
    iv_add(n0_sq, &t1, &t2);

    /* n1_sq = (8*v1^2 + (3*v1 + v2)^2) / R^2 */
    iv_sqr(&t1, &v1); iv_set_si(&cf, 8); iv_mul(&t1, &cf, &t1);
    iv_set_si(&cf, 3); iv_mul(&t2, &cf, &v1); iv_add(&t2, &t2, &v2); iv_sqr(&t2, &t2);
    iv_add(&t1, &t1, &t2);
    iv_div(n1_sq, &t1, &R2);

    /* n2_sq = (50*v1^2 + 5*(v1 + v2)^2 + 10*v2^2 + (4*v2 + v3)^2) / R^4 */
    iv_sqr(&t1, &v1); iv_set_si(&cf, 50); iv_mul(&t1, &cf, &t1);
    iv_add(&t2, &v1, &v2); iv_sqr(&t2, &t2); iv_set_si(&cf, 5); iv_mul(&t2, &cf, &t2);
    iv_sqr(&t3, &v2); iv_set_si(&cf, 10); iv_mul(&t3, &cf, &t3);
    iv_set_si(&cf, 4); iv_mul(&t4, &cf, &v2); iv_add(&t4, &t4, &v3); iv_sqr(&t4, &t4);
    iv_add(&t1, &t1, &t2); iv_add(&t1, &t1, &t3); iv_add(&t1, &t1, &t4);
    iv_div(n2_sq, &t1, &R4);

    iv_clear(&d0); iv_clear(&d1); iv_clear(&d2); iv_clear(&d3);
    iv_clear(&v0); iv_clear(&v1); iv_clear(&v2); iv_clear(&v3);
    iv_clear(&R2); iv_clear(&R3); iv_clear(&R4);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&t4); iv_clear(&cf);
}

/* Exact Cartesian Frobenius norms |D^k (a(R) P_q)|_F (k=0..3) using proved integer Cholesky SOS! */
static inline void eval_proj_tensor_norms(const jet3_t *a_j, const iv_t *R_iv, iv_t out[4]) {
    iv_t d0, d1, d2, d3, v0, v1, v2, v3, R2, R3, R4, R6;
    iv_t t1, t2, t3, cf, s;
    iv_init(&d0); iv_init(&d1); iv_init(&d2); iv_init(&d3);
    iv_init(&v0); iv_init(&v1); iv_init(&v2); iv_init(&v3);
    iv_init(&R2); iv_init(&R3); iv_init(&R4); iv_init(&R6);
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&cf); iv_init(&s);

    jet3_get_deriv(&d0, a_j, 0);
    jet3_get_deriv(&d1, a_j, 1);
    jet3_get_deriv(&d2, a_j, 2);
    jet3_get_deriv(&d3, a_j, 3);
    iv_sqr(&R2, R_iv); iv_mul(&R3, &R2, R_iv); iv_sqr(&R4, &R2); iv_mul(&R6, &R4, &R2);

    iv_set(&v0, &d0); iv_mul(&v1, R_iv, &d1); iv_mul(&v2, &R2, &d2); iv_mul(&v3, &R3, &d3);

    /* k=0: |v0| */
    iv_mag_up(&out[0], &v0);

    /* k=1: sqrt((6 v0^2 + v1^2) / R^2) */
    iv_sqr(&t1, &v0); iv_set_si(&cf, 6); iv_mul(&t1, &cf, &t1);
    iv_sqr(&t2, &v1); iv_add(&s, &t1, &t2); iv_div(&s, &s, &R2);
    iv_sqrt(&out[1], &s); iv_up_point(&out[1], &out[1]);

    /* k=2: sqrt((3*(8 v0 - 3 v1)^2 / 4 + 33 v1^2 / 4 + v2^2) / R^4) */
    iv_set_si(&cf, 8); iv_mul(&t1, &cf, &v0);
    iv_set_si(&cf, 3); iv_mul(&t2, &cf, &v1);
    iv_sub(&t1, &t1, &t2); iv_sqr(&t1, &t1);
    iv_set_frac_si(&cf, 3, 4); iv_mul(&t1, &cf, &t1);
    iv_sqr(&t2, &v1); iv_set_frac_si(&cf, 33, 4); iv_mul(&t2, &cf, &t2);
    iv_sqr(&t3, &v2);
    iv_add(&s, &t1, &t2); iv_add(&s, &s, &t3); iv_div(&s, &s, &R4);
    iv_sqrt(&out[2], &s); iv_up_point(&out[2], &out[2]);

    /* k=3: sqrt((6*(12 v0 - 7 v1 + v2)^2 + 21*(v1 - v2)^2 + v3^2) / R^6) */
    iv_set_si(&cf, 12); iv_mul(&t1, &cf, &v0);
    iv_set_si(&cf, 7);  iv_mul(&t2, &cf, &v1);
    iv_sub(&t1, &t1, &t2); iv_add(&t1, &t1, &v2); iv_sqr(&t1, &t1);
    iv_set_si(&cf, 6);  iv_mul(&t1, &cf, &t1);
    iv_sub(&t2, &v1, &v2); iv_sqr(&t2, &t2);
    iv_set_si(&cf, 21); iv_mul(&t2, &cf, &t2);
    iv_sqr(&t3, &v3);
    iv_add(&s, &t1, &t2); iv_add(&s, &s, &t3); iv_div(&s, &s, &R6);
    iv_sqrt(&out[3], &s); iv_up_point(&out[3], &out[3]);

    iv_clear(&d0); iv_clear(&d1); iv_clear(&d2); iv_clear(&d3);
    iv_clear(&v0); iv_clear(&v1); iv_clear(&v2); iv_clear(&v3);
    iv_clear(&R2); iv_clear(&R3); iv_clear(&R4); iv_clear(&R6);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&cf); iv_clear(&s);
}

/* Exact Cartesian norms |D^k f(R)|_0 for radial scalar f (k=0..3) */
static inline void eval_scalar_radial_norms(const jet3_t *f_j, const iv_t *R_iv, iv_t out[4]) {
    iv_t d0, d1, d2, d3, t1, t2, R2, cf;
    iv_init(&d0); iv_init(&d1); iv_init(&d2); iv_init(&d3);
    iv_init(&t1); iv_init(&t2); iv_init(&R2); iv_init(&cf);

    jet3_get_deriv(&d0, f_j, 0);
    jet3_get_deriv(&d1, f_j, 1);
    jet3_get_deriv(&d2, f_j, 2);
    jet3_get_deriv(&d3, f_j, 3);
    iv_sqr(&R2, R_iv);

    iv_mag_up(&out[0], &d0);
    iv_mag_up(&out[1], &d1);

    /* |D^2 f| = sqrt(f''^2 + 3*(f'/R)^2) */
    iv_sqr(&t1, &d2);
    iv_div(&t2, &d1, R_iv); iv_sqr(&t2, &t2); iv_set_si(&cf, 3); iv_mul(&t2, &cf, &t2);
    iv_add(&t1, &t1, &t2); iv_sqrt(&out[2], &t1); iv_up_point(&out[2], &out[2]);

    /* |D^3 f| = sqrt(f'''^2 + 9*(f''/R - f'/R^2)^2) */
    iv_div(&t1, &d2, R_iv);
    iv_div(&t2, &d1, &R2);
    iv_sub(&t1, &t1, &t2); iv_sqr(&t1, &t1); iv_set_si(&cf, 9); iv_mul(&t1, &cf, &t1);
    iv_sqr(&t2, &d3); iv_add(&t1, &t1, &t2); iv_sqrt(&out[3], &t1); iv_up_point(&out[3], &out[3]);

    iv_clear(&d0); iv_clear(&d1); iv_clear(&d2); iv_clear(&d3);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&R2); iv_clear(&cf);
}

/* Bound |D^k (M - I_7)|_F (k=0..3) for M = diag(s1 I4, t1, t1, t3) + (s0-s1) P_q + (s3-s1) P_J */
static inline void eval_M_minus_I_norms(
    const jet3_t *s0, const jet3_t *s1, const jet3_t *s3, const jet3_t *t1, const jet3_t *t3,
    const iv_t *R_iv, iv_t E_out[4]
) {
    jet3_t onej, ds1, dt1, dt3, a0, a3;
    jet3_init(&onej); jet3_init(&ds1); jet3_init(&dt1); jet3_init(&dt3);
    jet3_init(&a0); jet3_init(&a3);
    jet3_set_const_si(&onej, 1);
    jet3_sub(&ds1, s1, &onej);
    jet3_sub(&dt1, t1, &onej);
    jet3_sub(&dt3, t3, &onej);
    jet3_sub(&a0, s0, s1);
    jet3_sub(&a3, s3, s1);

    iv_t ns1[4], nt1[4], nt3[4], np0[4], np3[4], sq, tmp, c2, c4;
    for (int k = 0; k < 4; k++) {
        iv_init(&ns1[k]); iv_init(&nt1[k]); iv_init(&nt3[k]); iv_init(&np0[k]); iv_init(&np3[k]);
    }
    iv_init(&sq); iv_init(&tmp); iv_init(&c2); iv_init(&c4);
    iv_set_si(&c2, 2); iv_set_si(&c4, 4);

    eval_scalar_radial_norms(&ds1, R_iv, ns1);
    eval_scalar_radial_norms(&dt1, R_iv, nt1);
    eval_scalar_radial_norms(&dt3, R_iv, nt3);
    eval_proj_tensor_norms(&a0, R_iv, np0);
    eval_proj_tensor_norms(&a3, R_iv, np3);

    for (int k = 0; k < 4; k++) {
        /* Diagonal Frobenius norm: sqrt(4*ns1^2 + 2*nt1^2 + nt3^2) + np0 + np3 */
        iv_sqr(&sq, &ns1[k]); iv_mul(&sq, &c4, &sq);
        iv_sqr(&tmp, &nt1[k]); iv_mul(&tmp, &c2, &tmp); iv_add(&sq, &sq, &tmp);
        iv_sqr(&tmp, &nt3[k]); iv_add(&sq, &sq, &tmp);
        iv_sqrt(&sq, &sq);
        iv_add(&sq, &sq, &np0[k]);
        iv_add(&sq, &sq, &np3[k]);
        iv_up_point(&E_out[k], &sq);
    }

    for (int k = 0; k < 4; k++) {
        iv_clear(&ns1[k]); iv_clear(&nt1[k]); iv_clear(&nt3[k]); iv_clear(&np0[k]); iv_clear(&np3[k]);
    }
    iv_clear(&sq); iv_clear(&tmp); iv_clear(&c2); iv_clear(&c4);
    jet3_clear(&onej); jet3_clear(&ds1); jet3_clear(&dt1); jet3_clear(&dt3);
    jet3_clear(&a0); jet3_clear(&a3);
}

/* Leibniz product rule upper bound for |D^k (X * Y)| (k=0..3) from nonnegative upper arrays */
static inline void leibniz_mul4(iv_t out[4], const iv_t X[4], const iv_t Y[4]) {
    static const long binom[4][4] = {
        {1, 0, 0, 0},
        {1, 1, 0, 0},
        {1, 2, 1, 0},
        {1, 3, 3, 1}
    };
    iv_t acc, term, cf;
    iv_init(&acc); iv_init(&term); iv_init(&cf);
    for (int k = 0; k < 4; k++) {
        iv_set_si(&acc, 0);
        for (int j = 0; j <= k; j++) {
            iv_set_si(&cf, binom[k][j]);
            iv_mul(&term, &X[j], &Y[k - j]);
            iv_mul(&term, &cf, &term);
            iv_add(&acc, &acc, &term);
        }
        iv_up_point(&out[k], &acc);
    }
    iv_clear(&acc); iv_clear(&term); iv_clear(&cf);
}

/* Certify a single closed collar cell [rlo_q, rhi_q] subset [1/20, 11/100] */
static inline void step2_certify_collar_cell(
    step2_cell_bounds_t *out, const collar_cfg_t *cfg, const ewald_ctx_t *ew,
    const mpq_t rlo_q, const mpq_t rhi_q
) {
    iv_t R_iv, R_hi_iv, half_w, two;
    iv_init(&R_iv); iv_init(&R_hi_iv); iv_init(&half_w); iv_init(&two);
    iv_set_si(&two, 2);
    mpfr_set_q(R_iv.lo, rlo_q, MPFR_RNDD);
    mpfr_set_q(R_iv.hi, rhi_q, MPFR_RNDU);
    iv_check(&R_iv, "collar cell R_iv");
    iv_set_q(&R_hi_iv, rhi_q);
    const iv_t *R_hi = &R_hi_iv;

    mpq_t rmid_q, hw_q, q2;
    mpq_init(rmid_q); mpq_init(hw_q); mpq_init(q2);
    mpq_set_si(q2, 2, 1);
    mpq_add(rmid_q, rlo_q, rhi_q); mpq_div(rmid_q, rmid_q, q2);
    mpq_sub(hw_q, rhi_q, rlo_q);   mpq_div(hw_q, hw_q, q2);
    iv_set_q(&half_w, hw_q);
    iv_up_point(&half_w, &half_w);

    /* Evaluate midpoint and interval radial jets and apply midpoint-Taylor tightening */
    jet3_t g1_m, g3_m, chi_m, s0_m, s1_m, s3_m, t1_m, t3_m;
    jet3_t g1_i, g3_i, chi_i, s0_i, s1_i, s3_i, t1_i, t3_i;
    jet3_t g1, g3, chi, s0, s1, s3, t1, t3;
    jet3_init(&g1_m); jet3_init(&g3_m); jet3_init(&chi_m);
    jet3_init(&s0_m); jet3_init(&s1_m); jet3_init(&s3_m); jet3_init(&t1_m); jet3_init(&t3_m);
    jet3_init(&g1_i); jet3_init(&g3_i); jet3_init(&chi_i);
    jet3_init(&s0_i); jet3_init(&s1_i); jet3_init(&s3_i); jet3_init(&t1_i); jet3_init(&t3_i);
    jet3_init(&g1); jet3_init(&g3); jet3_init(&chi);
    jet3_init(&s0); jet3_init(&s1); jet3_init(&s3); jet3_init(&t1); jet3_init(&t3);

    collar_eval_radial_raw(cfg, rmid_q, rmid_q, &g1_m, &g3_m, &chi_m, &s0_m, &s1_m, &s3_m, &t1_m, &t3_m);
    collar_eval_radial_raw(cfg, rlo_q,  rhi_q,  &g1_i, &g3_i, &chi_i, &s0_i, &s1_i, &s3_i, &t1_i, &t3_i);
    mpq_clear(rmid_q); mpq_clear(hw_q); mpq_clear(q2);

    jet3_tighten_midpoint(&g1,  &g1_m,  &g1_i,  &half_w);
    jet3_tighten_midpoint(&g3,  &g3_m,  &g3_i,  &half_w);
    jet3_tighten_midpoint(&chi, &chi_m, &chi_i, &half_w);
    jet3_tighten_midpoint(&s0,  &s0_m,  &s0_i,  &half_w);
    jet3_tighten_midpoint(&s1,  &s1_m,  &s1_i,  &half_w);
    jet3_tighten_midpoint(&s3,  &s3_m,  &s3_i,  &half_w);
    jet3_tighten_midpoint(&t1,  &t1_m,  &t1_i,  &half_w);
    jet3_tighten_midpoint(&t3,  &t3_m,  &t3_i,  &half_w);

    /* 1. Exact radial contribution |D^k (phi_rad - phi_local)|_0 (k=0,1,2) */
    iv_t a0, a1, a2, b0, b1, b2, rad[3], tmp;
    iv_init(&a0); iv_init(&a1); iv_init(&a2); iv_init(&b0); iv_init(&b1); iv_init(&b2);
    for (int k = 0; k < 3; k++) iv_init(&rad[k]);
    iv_init(&tmp);

    eval_omega_i_sq_norms(&g1, &R_iv, &a0, &a1, &a2);
    eval_omega_i_sq_norms(&g3, &R_iv, &b0, &b1, &b2);
    iv_mul(&tmp, &two, &a0); iv_add(&tmp, &tmp, &b0); iv_sqrt(&rad[0], &tmp); iv_up_point(&rad[0], &rad[0]);
    iv_mul(&tmp, &two, &a1); iv_add(&tmp, &tmp, &b1); iv_sqrt(&rad[1], &tmp); iv_up_point(&rad[1], &rad[1]);
    iv_mul(&tmp, &two, &a2); iv_add(&tmp, &tmp, &b2); iv_sqrt(&rad[2], &tmp); iv_up_point(&rad[2], &rad[2]);

    /* 2. Ewald interaction beta_reg & d(beta_reg): home_reg at R_hi, 2 foreign families at d_for = 1/4 - R_hi */
    iv_t quarter, d_for, B_reg[4], DB_reg[3], h_p, f_p;
    iv_init(&quarter); iv_init(&d_for); iv_init(&h_p); iv_init(&f_p);
    for (int k = 0; k < 4; k++) iv_init(&B_reg[k]);
    for (int k = 0; k < 3; k++) iv_init(&DB_reg[k]);
    iv_set_frac_si(&quarter, 1, 4);
    iv_sub(&d_for, &quarter, R_hi);
    iv_require(mpfr_sgn(d_for.lo) > 0, "collar d_for = 1/4 - R_hi > 0");

    for (int k = 0; k < 4; k++) {
        ewald_bound_Dk_pot_home_reg(&h_p, ew, k, R_hi);
        ewald_bound_Dk_pot_foreign(&f_p, ew, k, &d_for);
        iv_mul(&tmp, &two, &f_p); iv_add(&tmp, &h_p, &tmp);
        iv_mul(&B_reg[k], &cfg->Ba, &tmp); iv_up_point(&B_reg[k], &B_reg[k]);
    }
    for (int k = 0; k < 3; k++) {
        ewald_bound_Dk_dpot_home_reg(&h_p, ew, k, R_hi);
        ewald_bound_Dk_dpot_foreign(&f_p, ew, k, &d_for);
        iv_mul(&tmp, &two, &f_p); iv_add(&tmp, &h_p, &tmp);
        iv_mul(&DB_reg[k], &cfg->Ba, &tmp); iv_up_point(&DB_reg[k], &DB_reg[k]);
    }

    /* 3. Cutoff scalar norms C_chi[0..3] = |D^k chi|_0 and d(chi ^ beta_reg) + chi * d(beta_reg) */
    iv_t C_chi[4], term_a[3], term_b[3];
    for (int k = 0; k < 4; k++) iv_init(&C_chi[k]);
    for (int k = 0; k < 3; k++) { iv_init(&term_a[k]); iv_init(&term_b[k]); }
    eval_scalar_radial_norms(&chi, &R_iv, C_chi);

    /* d(chi) ^ beta_reg: D^k(d chi ^ beta_reg) <= sum_{j=0}^k C(k,j) C_chi[j+1] * B_reg[k-j] */
    static const long bin3[3][3] = {{1,0,0},{1,1,0},{1,2,1}};
    iv_t cf; iv_init(&cf);
    for (int k = 0; k < 3; k++) {
        iv_set_si(&term_a[k], 0);
        iv_set_si(&term_b[k], 0);
        for (int j = 0; j <= k; j++) {
            iv_set_si(&cf, bin3[k][j]);
            iv_mul(&tmp, &C_chi[j + 1], &B_reg[k - j]); iv_mul(&tmp, &cf, &tmp);
            iv_add(&term_a[k], &term_a[k], &tmp);
            iv_mul(&tmp, &C_chi[j], &DB_reg[k - j]); iv_mul(&tmp, &cf, &tmp);
            iv_add(&term_b[k], &term_b[k], &tmp);
        }
    }

    /* 4. Exact projection correction d(Delta P_old (chi * beta_reg)) */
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
        /* ||D^k(A - I)||_op <= 2*E_m[k] + E2[k] */
        iv_mul(&tmp, &two, &E_m[k]); iv_add(&A_m[k], &tmp, &E2[k]); iv_up_point(&A_m[k], &A_m[k]);
        /* ||D^k(A^-1)||_op <= delta_{k,0} + 2*F_m[k] + F2[k] */
        iv_mul(&tmp, &two, &F_m[k]); iv_add(&Ainv[k], &tmp, &F2[k]);
        if (k == 0) { iv_set_si(&cf, 1); iv_add(&Ainv[k], &Ainv[k], &cf); }
        iv_up_point(&Ainv[k], &Ainv[k]);
    }
    /* ||D^k(Delta P_old)||_op <= 2 * ||D^k((A - I) * A^-1)||_op */
    leibniz_mul4(DP, A_m, Ainv);
    for (int k = 0; k < 4; k++) { iv_mul(&DP[k], &two, &DP[k]); iv_up_point(&DP[k], &DP[k]); }

    leibniz_mul4(CB, C_chi, B_reg);
    leibniz_mul4(DPCB, DP, CB);

    /* |D^k d(Delta P_old (chi * beta_reg))|_0 <= sqrt(3) * DPCB[k + 1] */
    iv_t proj_corr[3];
    for (int k = 0; k < 3; k++) {
        iv_init(&proj_corr[k]);
        iv_mul(&proj_corr[k], &ew->sq3, &DPCB[k + 1]);
        iv_up_point(&proj_corr[k], &proj_corr[k]);
    }

    /* Combine all pieces -> d0_phi, d1_phi, d2_phi */
    iv_add(&out->d0_phi, &rad[0], &term_a[0]);
    iv_add(&out->d0_phi, &out->d0_phi, &term_b[0]);
    iv_add(&out->d0_phi, &out->d0_phi, &proj_corr[0]);
    iv_up_point(&out->d0_phi, &out->d0_phi);

    iv_add(&out->d1_phi, &rad[1], &term_a[1]);
    iv_add(&out->d1_phi, &out->d1_phi, &term_b[1]);
    iv_add(&out->d1_phi, &out->d1_phi, &proj_corr[1]);
    iv_up_point(&out->d1_phi, &out->d1_phi);

    iv_add(&out->d2_phi, &rad[2], &term_a[2]);
    iv_add(&out->d2_phi, &out->d2_phi, &term_b[2]);
    iv_add(&out->d2_phi, &out->d2_phi, &proj_corr[2]);
    iv_up_point(&out->d2_phi, &out->d2_phi);

    /* Convert flat 3-form bounds -> physical metric/Gamma/Rm/tau2, then tighten torsion via sharp continuum decomposition */
    step2_convert_phi_to_geom(out);
    {
        iv_t wreg_0, wreg_1, tau_sharp, tau2_sharp;
        iv_init(&wreg_0); iv_init(&wreg_1); iv_init(&tau_sharp); iv_init(&tau2_sharp);
        iv_add(&wreg_0, &term_a[0], &term_b[0]); iv_add(&wreg_0, &wreg_0, &proj_corr[0]); iv_up_point(&wreg_0, &wreg_0);
        iv_add(&wreg_1, &term_a[1], &term_b[1]); iv_add(&wreg_1, &wreg_1, &proj_corr[1]); iv_up_point(&wreg_1, &wreg_1);
        sharp_torsion_collar_cell(
            &tau_sharp, &tau2_sharp, &cfg->Ba, ew, &R_iv, R_hi,
            &g1, &g3, &chi, rad, &wreg_0, &wreg_1, &proj_corr[1], &out->d0_phi, &out->k_g
        );
        iv_min(&out->tau,  &out->tau,  &tau_sharp);  iv_up_point(&out->tau,  &out->tau);
        iv_min(&out->tau2, &out->tau2, &tau2_sharp); iv_up_point(&out->tau2, &out->tau2);
        iv_clear(&wreg_0); iv_clear(&wreg_1); iv_clear(&tau_sharp); iv_clear(&tau2_sharp);
    }

    /* Cleanup */
    for (int k = 0; k < 3; k++) iv_clear(&proj_corr[k]);
    for (int k = 0; k < 4; k++) {
        iv_clear(&E_m[k]); iv_clear(&F_m[k]); iv_clear(&E2[k]); iv_clear(&F2[k]);
        iv_clear(&A_m[k]); iv_clear(&Ainv[k]); iv_clear(&DP[k]); iv_clear(&CB[k]); iv_clear(&DPCB[k]);
    }
    jet3_clear(&onej); jet3_clear(&is0); jet3_clear(&is1); jet3_clear(&is3);
    jet3_clear(&it1); jet3_clear(&it3);
    iv_clear(&cf);
    for (int k = 0; k < 4; k++) iv_clear(&C_chi[k]);
    for (int k = 0; k < 3; k++) { iv_clear(&term_a[k]); iv_clear(&term_b[k]); }
    iv_clear(&quarter); iv_clear(&d_for); iv_clear(&h_p); iv_clear(&f_p);
    for (int k = 0; k < 4; k++) iv_clear(&B_reg[k]);
    for (int k = 0; k < 3; k++) iv_clear(&DB_reg[k]);
    iv_clear(&a0); iv_clear(&a1); iv_clear(&a2); iv_clear(&b0); iv_clear(&b1); iv_clear(&b2);
    for (int k = 0; k < 3; k++) iv_clear(&rad[k]);
    iv_clear(&tmp);
    jet3_clear(&g1_m); jet3_clear(&g3_m); jet3_clear(&chi_m);
    jet3_clear(&s0_m); jet3_clear(&s1_m); jet3_clear(&s3_m); jet3_clear(&t1_m); jet3_clear(&t3_m);
    jet3_clear(&g1_i); jet3_clear(&g3_i); jet3_clear(&chi_i);
    jet3_clear(&s0_i); jet3_clear(&s1_i); jet3_clear(&s3_i); jet3_clear(&t1_i); jet3_clear(&t3_i);
    jet3_clear(&g1); jet3_clear(&g3); jet3_clear(&chi);
    jet3_clear(&s0); jet3_clear(&s1); jet3_clear(&s3); jet3_clear(&t1); jet3_clear(&t3);
    iv_clear(&R_iv); iv_clear(&R_hi_iv); iv_clear(&half_w); iv_clear(&two);
}

/* Certify an exterior region {d1 >= d1_min, d2 >= d2_min, d3 >= d2_min} where phi_a = phi_canon + d(eta_B).
 * Uses subharmonicity on each family separately! */
static inline void step2_certify_exterior_band(
    step2_cell_bounds_t *out, const collar_cfg_t *cfg, const ewald_ctx_t *ew,
    const iv_t *d1_min, const iv_t *d2_min
) {
    iv_t f1, f2, two, tmp;
    iv_init(&f1); iv_init(&f2); iv_init(&two); iv_init(&tmp);
    iv_set_si(&two, 2);

    iv_t *dst[3] = {&out->d0_phi, &out->d1_phi, &out->d2_phi};
    for (int k = 0; k < 3; k++) {
        ewald_bound_Dk_dpot_foreign(&f1, ew, k, d1_min);
        ewald_bound_Dk_dpot_foreign(&f2, ew, k, d2_min);
        iv_mul(&tmp, &two, &f2);
        iv_add(&tmp, &f1, &tmp);
        iv_mul(dst[k], &cfg->Ba, &tmp);
        iv_up_point(dst[k], dst[k]);
    }
    step2_convert_phi_to_geom(out);
    {
        iv_t tau_sharp, tau2_sharp;
        iv_init(&tau_sharp); iv_init(&tau2_sharp);
        sharp_torsion_exterior(&tau_sharp, &tau2_sharp, &out->d0_phi, &out->d1_phi, &out->k_g);
        iv_min(&out->tau,  &out->tau,  &tau_sharp);  iv_up_point(&out->tau,  &out->tau);
        iv_min(&out->tau2, &out->tau2, &tau2_sharp); iv_up_point(&out->tau2, &out->tau2);
        iv_clear(&tau_sharp); iv_clear(&tau2_sharp);
    }
    iv_clear(&f1); iv_clear(&f2); iv_clear(&two); iv_clear(&tmp);
}

/* Exact rigorous subdivision union on [rlo_q, rhi_q]: bisect if Rm > 63/100 (up to depth 4) or tau > 3/100000 (depth > 2). */
static inline void step2_certify_collar_cell_adaptive(
    step2_cell_bounds_t *out, const collar_cfg_t *cfg, const ewald_ctx_t *ew, const mpq_t rlo_q, const mpq_t rhi_q, int depth
) {
    step2_certify_collar_cell(out, cfg, ew, rlo_q, rhi_q);
    if (depth <= 0) return;
    mpq_t th_rm, th_tau; mpq_init(th_rm); mpq_init(th_tau);
    mpq_set_si(th_rm, 63, 100); mpq_set_si(th_tau, 3, 100000);
    int need_split = (mpfr_cmp_q(out->Rm.hi, th_rm) > 0) || (depth > 2 && mpfr_cmp_q(out->tau.hi, th_tau) > 0);
    mpq_clear(th_rm); mpq_clear(th_tau);
    if (!need_split) return;
    mpq_t rmid_q, q2; mpq_init(rmid_q); mpq_init(q2);
    mpq_set_si(q2, 2, 1); mpq_add(rmid_q, rlo_q, rhi_q); mpq_div(rmid_q, rmid_q, q2);
    step2_cell_bounds_t left, right; cell_bounds_init(&left); cell_bounds_init(&right);
    step2_certify_collar_cell_adaptive(&left,  cfg, ew, rlo_q,  rmid_q, depth - 1);
    step2_certify_collar_cell_adaptive(&right, cfg, ew, rmid_q, rhi_q,  depth - 1);
    cell_bounds_max(out, &left, &right);
    cell_bounds_clear(&left); cell_bounds_clear(&right);
    mpq_clear(rmid_q); mpq_clear(q2);
}

#endif /* G2_COLLAR_PHI_JETS_H */
