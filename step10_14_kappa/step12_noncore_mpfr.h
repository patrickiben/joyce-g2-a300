#ifndef G2_STEP12_NONCORE_MPFR_H
#define G2_STEP12_NONCORE_MPFR_H

/*
 * Step 12 Outward-Rounded MPFR-192 Zero-Receipt Noncore 7D Point & Pair Enclosures
 * at a = 1/300, s = 1/12000, R9 = 0:
 *   - Point bands:
 *       PT_LOW on [498/10000, 999/10000]  with band (498/10000, 23/1000, 26/1000)
 *       PT_ADJ on [999/10000, 144003/1000000] with band (999/10000, 9/200, 99/2000)
 *       PT_FAR on [144/1000, 1/2]         with band (18/125, 3/40, 11/125)
 *   - Full-length pair bands (all chord scales 0 < d_g(x,y) <= s = 1/12000):
 *       PAIR_LOW on r_- in [498/10000, 999/10000)      (75/10000, 1992/100000, 24/1000)
 *       PAIR_ADJ on r_- in [999/10000, 120002/1000000) (125/10000, 25/1000, 37/1000)
 *       PAIR_FAR on r_- in [120002/1000000, 1/2]       (125/10000, 25/1000, 37/1000)
 *
 * NEVER compile with -ffast-math.
 */

#include "step11_annulus_mpfr.h"

typedef struct {
    iv_t pt_low, pt_adj, pt_far;
    iv_t pair_low, pair_adj, pair_far;
} s12_noncore_res_t;

static inline void s12_local_error(
    iv_t *out, const s11_ctx_t *ctx, const iv_t *radius, const iv_t *N,
    const iv_t *G, const iv_t *U, const iv_t *C, const iv_t *gamma,
    const iv_t *pot, int flux
) {
    iv_t k2, k1, r1, r2, r3, r2m, z1, z0, t1, t2, t3, alpha;
    iv_init(&k2); iv_init(&k1); iv_init(&r1); iv_init(&r2); iv_init(&r3);
    iv_init(&r2m); iv_init(&z1); iv_init(&z0); iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&alpha);

    iv_set_frac_si(&alpha, 7, 3); iv_sqrt(&alpha, &alpha);
    iv_set_si(&t1, 14 * 127); iv_sqrt(&t1, &t1);
    iv_set_str(&t2, "1.081"); iv_mul(&k2, &t2, &t1);
    iv_set_si(&t1, 7); iv_div(&k2, &k2, &t1);
    iv_set_frac_si(&t1, 31, 105); iv_sqrt(&k1, &t1);

    iv_set_si(&t1, 2); iv_mul(&r1, &t1, radius);
    iv_sqr(&t2, radius); iv_set_frac_si(&t1, 4, 3); iv_mul(&r2, &t2, &t1);
    iv_pow_ui(&t3, radius, 3); iv_set_frac_si(&t1, 8, 7); iv_mul(&r3, &t3, &t1);

    iv_set_frac_si(&t1, 4, 3); iv_mul(&t1, N, &t1);
    iv_set_frac_si(&t3, 16, 9); iv_mul(&t3, G, &t3);
    iv_add(&t1, &t1, &t3); iv_mul(&r2m, &t2, &t1);

    iv_set_str(&t1, "1.4"); iv_mul(&t1, &t1, C); iv_mul(&z1, &t1, &r2m);
    iv_set_str(&t1, "1.01"); iv_mul(&t1, &t1, gamma); iv_mul(&t1, &t1, &r1); iv_mul(&t1, &t1, U);
    iv_add(&z1, &z1, &t1);

    iv_set_str(&t1, "1.01"); iv_mul(&z0, &t1, gamma); iv_mul(&z0, &z0, &r2m);
    iv_mul(&t2, pot, &r1); iv_sqr(&t3, gamma); iv_mul(&t3, &t3, &r3); iv_add(&t2, &t2, &t3);
    iv_mul(&t2, &t2, U); iv_mul(&t2, &t1, &t2);
    iv_add(&z0, &z0, &t2);

    if (flux) {
        iv_set_si(&t1, 2); iv_mul(&t1, &t1, C); iv_mul(&t1, &t1, &r2);
        iv_set_str(&t2, "1.8"); iv_mul(&t2, &t2, &ctx->q_proj); iv_mul(&t2, &t2, &r1);
        iv_add(&z1, &z1, &t1); iv_add(&z1, &z1, &t2);

        iv_set_str(&t1, "1.01"); iv_mul(&t1, &t1, &alpha); iv_mul(&t1, &t1, gamma); iv_mul(&t1, &t1, &r2);
        iv_set_str(&t2, "1.75"); iv_mul(&t2, &t2, &ctx->q_proj); iv_mul(&t2, &t2, &r1);
        iv_add(&z0, &z0, &t1); iv_add(&z0, &z0, &t2);
    }

    iv_mul(&t1, &k2, &z1);
    iv_mul(&t2, &k1, &z0);
    iv_add(out, &t1, &t2);

    iv_clear(&k2); iv_clear(&k1); iv_clear(&r1); iv_clear(&r2); iv_clear(&r3);
    iv_clear(&r2m); iv_clear(&z1); iv_clear(&z0); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&alpha);
}

static inline void s12_certify_point_band(
    iv_t *out, const s11_ctx_t *ctx, const s11_annulus_t *ann,
    const s11_field_caps_t *fc, const char *lo_s, const char *b_s, const char *b1_s
) {
    mpq_t band[3], q1001, q01, q05, q14, zq, tmp;
    mpq_init(band[0]); mpq_init(band[1]); mpq_init(band[2]);
    mpq_init(q1001); mpq_init(q01); mpq_init(q05); mpq_init(q14); mpq_init(zq); mpq_init(tmp);
    mpq_set_exact_str(band[0], lo_s);
    mpq_set_exact_str(band[1], b_s);
    mpq_set_exact_str(band[2], b1_s);
    mpq_set_exact_str(q1001, "1001/1000");
    mpq_set_exact_str(q01, "1/100");
    mpq_set_exact_str(q05, "1/20");
    mpq_set_exact_str(q14, "1/4");

    iv_t Gext_sc, u_vals[2], rm_vals[2], pot_vals[2];
    iv_init(&Gext_sc);
    for (int i = 0; i < 2; i++) { iv_init(&u_vals[i]); iv_init(&rm_vals[i]); iv_init(&pot_vals[i]); }
    iv_pow_ui(&Gext_sc, &ctx->k_ext, 3); iv_mul(&Gext_sc, &ctx->gamma_ext, &Gext_sc);

    int rad_idx[2] = {2, 1};
    for (int i = 0; i < 2; i++) {
        mpq_mul(tmp, q1001, band[rad_idx[i]]);
        iv_require(mpq_cmp(tmp, band[0]) < 0 && mpq_cmp(tmp, q14) < 0, "point lift guard");
        mpq_sub(zq, band[0], tmp);
        iv_require(mpq_cmp(zq, q01) > 0, "point z > 0.01 (> a = 1/300)");

        iv_t lo_iv, c0, c1, r_iv, K, Gam, delta, dev, one, two, six, lim, t1, t2;
        iv_init(&lo_iv); iv_init(&c0); iv_init(&c1); iv_init(&r_iv); iv_init(&K); iv_init(&Gam);
        iv_init(&delta); iv_init(&dev); iv_init(&one); iv_init(&two); iv_init(&six);
        iv_init(&lim); iv_init(&t1); iv_init(&t2);
        iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&six, 6);
        iv_set_q(&lo_iv, zq); iv_set_q(&r_iv, band[rad_idx[i]]);

        if (mpq_cmp(zq, q05) >= 0) {
            iv_set(&K, &ctx->k_ext);
            iv_set(&Gam, &Gext_sc);
        } else {
            iv_t x, poly, c18, c12, c7;
            iv_init(&x); iv_init(&poly); iv_init(&c18); iv_init(&c12); iv_init(&c7);
            iv_set_si(&c18, 18); iv_set_si(&c12, 12); iv_set_si(&c7, 7);
            s11_eh_x(&x, ctx, &lo_iv);
            iv_sub(&t1, &one, &x); iv_sqrt(&t2, &t1); iv_div(&t2, &one, &t2);
            iv_max(&K, &ctx->k_ext, &t2);

            iv_sub(&poly, &x, &two); iv_mul(&poly, &poly, &x); iv_add(&poly, &poly, &c7);
            iv_mul(&poly, &poly, &x); iv_sub(&poly, &poly, &c12); iv_mul(&poly, &poly, &x);
            iv_add(&poly, &poly, &c18);
            iv_sqrt(&poly, &poly); iv_mul(&poly, &x, &poly);
            iv_mul(&t2, &t1, &lo_iv); iv_div(&poly, &poly, &t2);
            iv_max(&Gam, &Gext_sc, &poly);
            iv_clear(&x); iv_clear(&poly); iv_clear(&c18); iv_clear(&c12); iv_clear(&c7);
        }

        s11_physical_geom(&rm_vals[i], &pot_vals[i], &c0, &c1, ctx, zq);
        iv_sqr(&t1, &r_iv); iv_mul(&delta, &rm_vals[i], &t1); iv_div(&delta, &delta, &two);
        iv_mul(&t1, &Gam, &K); iv_mul(&t1, &t1, &r_iv); iv_exp(&t1, &t1); iv_sub(&t1, &t1, &one);
        iv_sub(&t2, &six, &delta); iv_div(&t2, &delta, &t2); iv_add(&t1, &t1, &t2);
        iv_mul(&t1, &K, &t1); iv_sub(&t2, &K, &one); iv_add(&dev, &t2, &t1);

        iv_set_str(&lim, "1.001"); iv_require(mpfr_less_p(K.hi, lim.lo), "point K < 1.001");
        iv_set_str(&lim, "0.006"); iv_require(mpfr_less_p(delta.hi, lim.lo), "point delta < 0.006");
        iv_set_str(&lim, "0.02");  iv_require(mpfr_less_p(dev.hi, lim.lo), "point dev < 0.02");
        iv_set_str(&lim, "0.001"); iv_require(mpfr_less_p(c0.hi, lim.lo), "point c0 < 0.001");
        iv_set_str(&t1, "1.01"); iv_mul(&t1, &ctx->sq2, &t1); iv_mul(&t1, &t1, &c1); iv_mul(&t1, &t1, &r_iv);
        iv_set_str(&t2, "1.001"); iv_mul(&t1, &t1, &t2);
        iv_set_str(&lim, "0.006"); iv_require(mpfr_less_p(t1.hi, lim.lo), "point chart coeff < 0.006");
        iv_set_str(&t1, "1.01"); iv_set_str(&t2, "0.17"); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &delta);
        iv_set_str(&lim, "0.001"); iv_require(mpfr_less_p(t1.hi, lim.lo), "point coframe/density < 0.001");

        s11_field_at(&u_vals[i], ctx, ann, fc, zq);

        iv_clear(&lo_iv); iv_clear(&c0); iv_clear(&c1); iv_clear(&r_iv); iv_clear(&K); iv_clear(&Gam);
        iv_clear(&delta); iv_clear(&dev); iv_clear(&one); iv_clear(&two); iv_clear(&six);
        iv_clear(&lim); iv_clear(&t1); iv_clear(&t2);
    }

    iv_t b, b1, uo, ub, w1, rm, w0, C, gamma, mean, gm, D_iv, p_iv, alpha, den, rest, eps;
    iv_t one, two, t1, t2, t3, t4, terms[5], total;
    iv_init(&b); iv_init(&b1); iv_init(&uo); iv_init(&ub); iv_init(&w1); iv_init(&rm); iv_init(&w0);
    iv_init(&C); iv_init(&gamma); iv_init(&mean); iv_init(&gm); iv_init(&D_iv); iv_init(&p_iv);
    iv_init(&alpha); iv_init(&den); iv_init(&rest); iv_init(&eps);
    iv_init(&one); iv_init(&two); iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&t4);
    for (int i = 0; i < 5; i++) iv_init(&terms[i]);
    iv_init(&total);

    iv_set_q(&b, band[1]); iv_set_q(&b1, band[2]);
    iv_set(&uo, &u_vals[0]); iv_set(&w1, &pot_vals[0]);
    iv_set(&ub, &u_vals[1]); iv_set(&rm, &rm_vals[1]); iv_set(&w0, &pot_vals[1]);

    iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_set_frac_si(&alpha, 7, 3); iv_sqrt(&alpha, &alpha);
    iv_set_frac_si(&p_iv, 2, 7);
    iv_set_frac_si(&t1, 4, 5); iv_pow_frac_si(&D_iv, &t1, -7, 2);

    iv_div(&C, &rm, &two);
    iv_sqr(&t1, &ctx->q_proj); iv_mul(&t1, &two, &t1); iv_add(&t1, &rm, &t1);
    iv_set_str(&t2, "0.51"); iv_mul(&gamma, &t2, &t1);

    iv_div(&t1, &b1, &b); iv_pow_frac_si(&t1, &t1, 7, 2);
    iv_set_str(&t2, "1.01"); iv_mul(&t1, &t2, &t1);
    iv_sub(&t2, &b1, &b); iv_div(&t2, &uo, &t2);
    iv_sqrt(&t3, &w1); iv_mul(&t3, &t3, &uo);
    iv_add(&t2, &t2, &one); iv_add(&t2, &t2, &t3);
    iv_mul(&mean, &t1, &t2);
    iv_mul(&t1, &gamma, &b); iv_mul(&t1, &t1, &uo);
    iv_add(&mean, &mean, &t1);

    iv_set_str(&t1, "1.4"); iv_mul(&t1, &t1, &C);
    iv_set_str(&t2, "1.01"); iv_mul(&t2, &p_iv, &t2); iv_mul(&t2, &t2, &gamma);
    iv_add(&gm, &t1, &t2);
    iv_sqr(&t1, &b); iv_mul(&t1, &gm, &t1); iv_mul(&t1, &t1, &D_iv);
    iv_sub(&den, &one, &t1);
    iv_require(mpfr_sgn(den.lo) > 0, "point staircase den > 0");

    iv_sqr(&t2, &b);
    iv_set_str(&t1, "1.2"); iv_mul(&t1, &t1, &C); iv_mul(&t1, &t1, &t2); iv_add(&t1, &one, &t1);
    iv_mul(&rest, &alpha, &t1);
    iv_set_str(&t1, "1.01"); iv_mul(&t1, &t1, &alpha); iv_mul(&t1, &t1, &gamma); iv_mul(&t1, &t1, &b);
    iv_set_str(&t3, "1.75"); iv_mul(&t3, &t3, &ctx->q_proj); iv_add(&t1, &t1, &t3);
    iv_mul(&t3, &p_iv, &b); iv_mul(&t1, &t3, &t1); iv_add(&rest, &rest, &t1);
    iv_set_str(&t1, "1.01"); iv_mul(&t3, &t1, &gamma);
    iv_mul(&t4, &p_iv, &t1); iv_mul(&t4, &t4, &w0); iv_add(&t3, &t3, &t4); iv_mul(&t3, &t3, &b);
    iv_sqr(&t4, &gamma); iv_mul(&t4, &t4, &t2); iv_mul(&t4, &t4, &b);
    iv_mul(&t4, &t4, &p_iv); iv_mul(&t4, &t4, &t1); iv_add(&t3, &t3, &t4);
    iv_mul(&t3, &t3, &uo); iv_add(&rest, &rest, &t3);

    iv_mul(&t1, &gm, &t2); iv_mul(&t1, &t1, &mean); iv_add(&t1, &rest, &t1);
    iv_div(&eps, &t1, &den);

    /* Smallest integer n_steps with (5/4)^(n_steps - 1) * s >= b, s = 1/12000 */
    int n_steps = 1;
    mpq_t q54, p54;
    mpq_init(q54); mpq_init(p54);
    mpq_set_si(q54, 5, 4);
    mpq_set_si(p54, 1, 12000);
    while (mpq_cmp(p54, band[1]) < 0) {
        mpq_mul(p54, p54, q54);
        n_steps++;
    }
    mpq_clear(q54); mpq_clear(p54);

    iv_set_si(&t1, 7); iv_mul(&t1, &t1, &ub); iv_mul(&t2, &ctx->sq3, &b); iv_div(&terms[0], &t1, &t2);
    iv_div(&t1, &b, &ctx->s_chord); iv_log(&t1, &t1); iv_set_frac_si(&t2, 28, 9); iv_mul(&t1, &t2, &t1);
    iv_div(&t2, &ctx->s_chord, &b); iv_pow_ui(&t2, &t2, 7); iv_sub(&t2, &one, &t2);
    iv_set_frac_si(&t3, 2, 3); iv_mul(&t2, &t3, &t2); iv_add(&terms[1], &t1, &t2);

    iv_set_si(&t1, 4); iv_mul(&t1, &t1, &D_iv); iv_mul(&t1, &t1, &eps);
    s12_local_error(&terms[2], ctx, &b, &mean, &t1, &ub, &C, &gamma, &w0, 1);

    iv_set_si(&t2, n_steps); iv_mul(&t2, &t2, &D_iv); iv_mul(&t2, &t2, &eps);
    iv_add(&t2, &mean, &t2); iv_set_si(&t3, 6); iv_add(&t2, &t2, &t3);
    iv_set_si(&t3, 16); iv_add(&t3, &t1, &t3);
    iv_set_si(&t4, 8); iv_mul(&t4, &t4, &ctx->s_chord); iv_add(&t4, &ub, &t4);
    s12_local_error(&terms[3], ctx, &ctx->s_chord, &t2, &t3, &t4, &C, &gamma, &w0, 0);

    iv_mul(&terms[4], &ctx->sq3, &ctx->q_proj); iv_mul(&terms[4], &terms[4], &t4);

    /* Zero-receipt R9 = 0! */
    iv_set_si(&total, 0);
    for (int i = 0; i < 5; i++) iv_add(&total, &total, &terms[i]);
    iv_up_point(out, &total);

    for (int i = 0; i < 5; i++) iv_clear(&terms[i]);
    iv_clear(&total);
    iv_clear(&b); iv_clear(&b1); iv_clear(&uo); iv_clear(&ub); iv_clear(&w1); iv_clear(&rm); iv_clear(&w0);
    iv_clear(&C); iv_clear(&gamma); iv_clear(&mean); iv_clear(&gm); iv_clear(&D_iv); iv_clear(&p_iv);
    iv_clear(&alpha); iv_clear(&den); iv_clear(&rest); iv_clear(&eps);
    iv_clear(&one); iv_clear(&two); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&t4);
    iv_clear(&Gext_sc);
    for (int i = 0; i < 2; i++) { iv_clear(&u_vals[i]); iv_clear(&rm_vals[i]); iv_clear(&pot_vals[i]); }
    mpq_clear(band[0]); mpq_clear(band[1]); mpq_clear(band[2]);
    mpq_clear(q1001); mpq_clear(q01); mpq_clear(q05); mpq_clear(q14); mpq_clear(zq); mpq_clear(tmp);
}

static inline void s12_certify_pair_band(
    iv_t *out, const s11_ctx_t *ctx, const s11_annulus_t *ann,
    const s11_field_caps_t *fc, const char *origin_s, const char *beta_s,
    const char *b0_s, const char *b1_s
) {
    mpq_t origin, beta_q, b0_q, b1_q, centre, q1001, q_s_shift, q14, qa;
    mpq_init(origin); mpq_init(beta_q); mpq_init(b0_q); mpq_init(b1_q); mpq_init(centre);
    mpq_init(q1001); mpq_init(q_s_shift); mpq_init(q14); mpq_init(qa);
    mpq_set_exact_str(origin, origin_s);
    mpq_set_exact_str(beta_q, beta_s);
    mpq_set_exact_str(b0_q, b0_s);
    mpq_set_exact_str(b1_q, b1_s);
    mpq_set_exact_str(q1001, "1001/1000");
    mpq_set_exact_str(q_s_shift, "1001/12000000"); /* 1.001 * s at s = 1/12000 */
    mpq_set_exact_str(q14, "1/4");
    mpq_set_exact_str(qa, "1/300");
    mpq_sub(centre, origin, q_s_shift);

    mpq_t *rs[3] = { &b1_q, &b0_q, &beta_q };
    mpq_t los[3], tmp;
    mpq_init(tmp);
    iv_t Gext_sc; iv_init(&Gext_sc);
    iv_pow_ui(&Gext_sc, &ctx->k_ext, 3); iv_mul(&Gext_sc, &ctx->gamma_ext, &Gext_sc);

    for (int i = 0; i < 3; i++) {
        mpq_init(los[i]);
        mpq_mul(tmp, q1001, *rs[i]);
        iv_require(mpq_cmp(tmp, centre) < 0 && mpq_cmp(tmp, q14) < 0, "pair lift guard");
        mpq_sub(los[i], centre, tmp);
        iv_require(mpq_cmp(los[i], qa) > 0, "pair lo > a = 1/300");

        iv_t lo_iv, r_iv, x, K, Gam, rm, W, c0, c1, z, dev, one, two, six, lim, t1, t2;
        iv_init(&lo_iv); iv_init(&r_iv); iv_init(&x); iv_init(&K); iv_init(&Gam);
        iv_init(&rm); iv_init(&W); iv_init(&c0); iv_init(&c1); iv_init(&z); iv_init(&dev);
        iv_init(&one); iv_init(&two); iv_init(&six); iv_init(&lim); iv_init(&t1); iv_init(&t2);
        iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&six, 6);
        iv_set_q(&lo_iv, los[i]); iv_set_q(&r_iv, *rs[i]);

        s11_eh_x(&x, ctx, &lo_iv);
        iv_sub(&t1, &one, &x); iv_sqrt(&t2, &t1); iv_div(&t2, &one, &t2);
        iv_max(&K, &ctx->k_ext, &t2);

        iv_t poly, c18, c12, c7;
        iv_init(&poly); iv_init(&c18); iv_init(&c12); iv_init(&c7);
        iv_set_si(&c18, 18); iv_set_si(&c12, 12); iv_set_si(&c7, 7);
        iv_sub(&poly, &x, &two); iv_mul(&poly, &poly, &x); iv_add(&poly, &poly, &c7);
        iv_mul(&poly, &poly, &x); iv_sub(&poly, &poly, &c12); iv_mul(&poly, &poly, &x);
        iv_add(&poly, &poly, &c18);
        iv_sqrt(&poly, &poly); iv_mul(&poly, &x, &poly);
        iv_mul(&t2, &t1, &lo_iv); iv_div(&poly, &poly, &t2);
        iv_max(&Gam, &Gext_sc, &poly);
        iv_clear(&poly); iv_clear(&c18); iv_clear(&c12); iv_clear(&c7);

        s11_physical_geom(&rm, &W, &c0, &c1, ctx, los[i]);
        iv_sqr(&t1, &r_iv); iv_mul(&z, &rm, &t1); iv_div(&z, &z, &two);
        iv_mul(&t1, &Gam, &K); iv_mul(&t1, &t1, &r_iv); iv_exp(&t1, &t1); iv_sub(&t1, &t1, &one);
        iv_sub(&t2, &six, &z); iv_div(&t2, &z, &t2); iv_add(&t1, &t1, &t2);
        iv_mul(&t1, &K, &t1); iv_sub(&t2, &K, &one); iv_add(&dev, &t2, &t1);

        iv_set_str(&lim, "1.001"); iv_require(mpfr_less_p(K.hi, lim.lo), "pair K < 1.001");
        iv_set_str(&lim, "0.006"); iv_require(mpfr_less_p(z.hi, lim.lo), "pair z < 0.006");
        iv_set_str(&t1, "1.01"); iv_set_str(&t2, "0.17"); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &z);
        iv_set_str(&lim, "0.001"); iv_require(mpfr_less_p(t1.hi, lim.lo), "pair density-coframe < 0.001");
        iv_require(mpfr_less_p(dev.hi, one.lo), "pair dev < 1");

        iv_clear(&lo_iv); iv_clear(&r_iv); iv_clear(&x); iv_clear(&K); iv_clear(&Gam);
        iv_clear(&rm); iv_clear(&W); iv_clear(&c0); iv_clear(&c1); iv_clear(&z); iv_clear(&dev);
        iv_clear(&one); iv_clear(&two); iv_clear(&six); iv_clear(&lim); iv_clear(&t1); iv_clear(&t2);
    }

    iv_t rm1, w1, c01, c11, rm0, w0, rmi, wi, dum1, dum2, U0, Ui, B0, B1, bb;
    iv_init(&rm1); iv_init(&w1); iv_init(&c01); iv_init(&c11);
    iv_init(&rm0); iv_init(&w0); iv_init(&rmi); iv_init(&wi);
    iv_init(&dum1); iv_init(&dum2); iv_init(&U0); iv_init(&Ui);
    iv_init(&B0); iv_init(&B1); iv_init(&bb);

    s11_physical_geom(&rm1, &w1, &c01, &c11, ctx, los[0]);
    s11_physical_geom(&rm0, &w0, &dum1, &dum2, ctx, los[1]);
    s11_physical_geom(&rmi, &wi, &dum1, &dum2, ctx, los[2]);
    s11_field_at(&U0, ctx, ann, fc, los[0]);
    s11_field_at(&Ui, ctx, ann, fc, los[2]);
    iv_set_q(&B1, b1_q); iv_set_q(&B0, b0_q); iv_set_q(&bb, beta_q);

    iv_t one, two, alpha, p_iv, step, D_iv, T_c, Savg, kmean;
    iv_t C0, Ci, gamma0, gammai, m0, gm0, den, ep, growth, jo, cf, unit_q, Dep;
    iv_t t1, t2, t3, t4;
    iv_init(&one); iv_init(&two); iv_init(&alpha); iv_init(&p_iv); iv_init(&step);
    iv_init(&D_iv); iv_init(&T_c); iv_init(&Savg); iv_init(&kmean);
    iv_init(&C0); iv_init(&Ci); iv_init(&gamma0); iv_init(&gammai);
    iv_init(&m0); iv_init(&gm0); iv_init(&den); iv_init(&ep); iv_init(&growth);
    iv_init(&jo); iv_init(&cf); iv_init(&unit_q); iv_init(&Dep);
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&t4);

    iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_set_frac_si(&alpha, 7, 3); iv_sqrt(&alpha, &alpha);
    iv_set_frac_si(&p_iv, 2, 7);
    iv_set_frac_si(&step, 4, 5);
    iv_pow_frac_si(&D_iv, &step, -7, 2);
    iv_set_frac_si(&T_c, 7, 3);
    iv_set_frac_si(&Savg, 28, 9);

    iv_set_frac_si(&t1, 1, 512 * 7);
    iv_set_frac_si(&t2, 1, 7); iv_set_frac_si(&t3, 1, 4); iv_sub(&t2, &t2, &t3);
    iv_set_frac_si(&t3, 1, 9); iv_add(&t2, &t2, &t3); iv_add(&t1, &t1, &t2);
    iv_set_frac_si(&t2, 1, 128 * 7); iv_set_frac_si(&t3, 1, 256 * 4); iv_sub(&t2, &t2, &t3);
    iv_set_frac_si(&t3, 1, 512 * 9); iv_add(&t2, &t2, &t3); iv_sub(&t1, &t1, &t2);
    iv_set_frac_si(&t2, 2048, 255); iv_sqr(&t2, &t2); iv_set_si(&t3, 7); iv_mul(&t2, &t3, &t2);
    iv_mul(&t1, &t2, &t1); iv_sqrt(&kmean, &t1);
    iv_set_str(&t2, "1.5"); iv_require(mpfr_less_p(kmean.hi, t2.lo), "kmean < 1.5");

    iv_sqr(&t1, &B1); iv_mul(&t1, &rm1, &t1); iv_div(&t1, &t1, &two);
    iv_set_str(&t2, "0.006"); iv_require(mpfr_less_p(t1.hi, t2.lo), "Jacobi window");
    iv_set_str(&t1, "1.01"); iv_mul(&t1, &ctx->sq2, &t1); iv_mul(&t1, &t1, &c11); iv_mul(&t1, &t1, &B1);
    iv_set_str(&t3, "1.001"); iv_mul(&t1, &t1, &t3);
    iv_require(mpfr_less_p(t1.hi, t2.lo), "affine transport window");
    iv_set_str(&t2, "0.001"); iv_require(mpfr_less_p(c01.hi, t2.lo), "comparison window");

    iv_div(&C0, &rm0, &two); iv_div(&Ci, &rmi, &two);
    iv_sqr(&t1, &ctx->q_proj); iv_mul(&t1, &two, &t1);
    iv_add(&t2, &rm0, &t1); iv_set_str(&t3, "0.51"); iv_mul(&gamma0, &t3, &t2);
    iv_add(&t2, &rmi, &t1); iv_mul(&gammai, &t3, &t2);

    iv_div(&t1, &B1, &B0); iv_pow_frac_si(&t1, &t1, 7, 2); iv_set_str(&t2, "1.01"); iv_mul(&t1, &t2, &t1);
    iv_sub(&t2, &B1, &B0); iv_div(&t2, &U0, &t2); iv_sqrt(&t3, &w1); iv_mul(&t3, &t3, &U0);
    iv_add(&t2, &t2, &one); iv_add(&t2, &t2, &t3); iv_mul(&m0, &t1, &t2);
    iv_mul(&t1, &gamma0, &B0); iv_mul(&t1, &t1, &U0); iv_add(&m0, &m0, &t1);
    iv_up_point(&m0, &m0);

    iv_set_str(&t1, "1.4"); iv_mul(&t1, &t1, &C0);
    iv_set_str(&t2, "1.01"); iv_mul(&t2, &p_iv, &t2); iv_mul(&t2, &t2, &gamma0);
    iv_add(&gm0, &t1, &t2);
    iv_sqr(&t2, &B0); iv_mul(&t1, &gm0, &t2); iv_mul(&t1, &t1, &D_iv); iv_sub(&den, &one, &t1);
    iv_require(mpfr_sgn(den.lo) > 0, "pair staircase den > 0");

    iv_t rest0; iv_init(&rest0);
    iv_set_str(&t1, "1.2"); iv_mul(&t1, &t1, &C0); iv_mul(&t1, &t1, &t2); iv_add(&t1, &one, &t1);
    iv_mul(&rest0, &alpha, &t1);
    iv_set_str(&t1, "1.01"); iv_mul(&t3, &t1, &alpha); iv_mul(&t3, &t3, &gamma0); iv_mul(&t3, &t3, &B0);
    iv_set_str(&t4, "1.75"); iv_mul(&t4, &t4, &ctx->q_proj); iv_add(&t3, &t3, &t4);
    iv_mul(&t4, &p_iv, &B0); iv_mul(&t3, &t4, &t3); iv_add(&rest0, &rest0, &t3);
    iv_mul(&t3, &t1, &gamma0); iv_mul(&t4, &p_iv, &t1); iv_mul(&t4, &t4, &w0);
    iv_add(&t3, &t3, &t4); iv_mul(&t3, &t3, &B0);
    iv_sqr(&t4, &gamma0); iv_mul(&t4, &t4, &t2); iv_mul(&t4, &t4, &B0);
    iv_mul(&t4, &t4, &p_iv); iv_mul(&t4, &t4, &t1); iv_add(&t3, &t3, &t4);
    iv_mul(&t3, &t3, &U0); iv_add(&rest0, &rest0, &t3);

    iv_mul(&t1, &gm0, &t2); iv_mul(&t1, &t1, &m0); iv_add(&t1, &rest0, &t1);
    iv_div(&ep, &t1, &den); iv_up_point(&ep, &ep);
    iv_clear(&rest0);

    iv_mul(&Dep, &D_iv, &ep);
    iv_require(mpfr_less_p(Dep.hi, m0.lo), "D*ep < m0");
    iv_set_si(&t1, 4); iv_mul(&growth, &t1, &Dep);
    iv_set_str(&t1, "1.01"); iv_mul(&jo, &t1, &Ci);
    iv_set_str(&t1, "0.17"); iv_mul(&cf, &t1, &Ci);
    iv_mul(&unit_q, &ctx->sq3, &ctx->q_proj);

    mpq_t step_q, rho_q, q1e10, q_s, inv_step_q, lhs_q, rhs_q;
    mpq_init(step_q); mpq_init(rho_q); mpq_init(q1e10); mpq_init(q_s);
    mpq_init(inv_step_q); mpq_init(lhs_q); mpq_init(rhs_q);
    mpq_set_si(step_q, 4, 5);
    mpq_set_si(inv_step_q, 5, 4);
    mpq_set_exact_str(q1e10, "1/10000000000");
    mpq_set_si(q_s, 1, 12000);

    /* Verify steps_to_L = 24 satisfies (5/4)^(steps_to_L - 1) * s >= beta_q */
    const int steps_to_L = 24;
    mpq_set(lhs_q, q_s);
    for (int j = 0; j < steps_to_L - 1; j++) mpq_mul(lhs_q, lhs_q, inv_step_q);
    iv_require(mpq_cmp(lhs_q, beta_q) >= 0, "(5/4)^(steps_to_L - 1) * s >= beta");

    mpq_set(rho_q, b0_q);
    int k = 0;
    while (mpq_cmp(rho_q, beta_q) > 0) {
        mpq_mul(rho_q, rho_q, step_q);
        k++;
    }
    iv_t worst; iv_init(&worst); iv_set_si(&worst, 0);

    for (;;) {
        mpq_div(tmp, rho_q, beta_q);
        int is_tail = mpq_cmp(tmp, q1e10) < 0;
        iv_t rho, tm, tn, m, o, sk, Hm, Hg, E_h, local_t, conv, motion, chain, proj, psum;
        iv_init(&rho); iv_init(&tm); iv_init(&tn); iv_init(&m); iv_init(&o); iv_init(&sk);
        iv_init(&Hm); iv_init(&Hg); iv_init(&E_h); iv_init(&local_t); iv_init(&conv);
        iv_init(&motion); iv_init(&chain); iv_init(&proj); iv_init(&psum);

        iv_set_q(&rho, rho_q);
        iv_set_q(&tn, tmp);
        mpq_div(lhs_q, tmp, step_q);
        if (mpq_cmp_ui(lhs_q, 1, 1) >= 0) iv_set_si(&tm, 1);
        else iv_set_q(&tm, lhs_q);

        iv_set_si(&t1, k); iv_mul(&t1, &t1, &Dep); iv_add(&m, &m0, &t1); iv_up_point(&m, &m);
        iv_pow_ui(&sk, &step, (unsigned long)k);
        iv_mul(&t1, &sk, &m0);
        iv_sub(&t2, &one, &sk); iv_sub(&t3, &one, &step); iv_div(&t2, &t2, &t3);
        iv_mul(&t2, &Dep, &t2); iv_add(&o, &t1, &t2); iv_up_point(&o, &o);
        if (is_tail) {
            iv_set_si(&t1, 5); iv_mul(&t1, &t1, &Dep); iv_max(&o, &o, &t1);
            iv_mul(&t1, &two, &Dep); iv_add(&t1, &m, &t1); iv_mul(&t1, &step, &t1);
            iv_require(mpfr_less_p(t1.hi, m.lo), "decreasing tail radius times RMS");
        }

        int nd = 2;
        mpq_mul(rhs_q, beta_q, beta_q);
        mpq_div(rhs_q, rhs_q, q_s);
        mpq_div(rhs_q, rhs_q, rho_q);
        mpq_set(lhs_q, inv_step_q);
        while (mpq_cmp(lhs_q, rhs_q) < 0) {
            mpq_mul(lhs_q, lhs_q, inv_step_q);
            nd++;
        }

        iv_set_si(&t1, steps_to_L); iv_mul(&t1, &t1, &Dep); iv_add(&Hm, &m, &t1);
        iv_set_si(&t1, 6); iv_add(&Hm, &Hm, &t1);
        iv_set_si(&t1, 16); iv_add(&Hg, &growth, &t1);

        iv_t s_tm, common, rho2;
        iv_init(&s_tm); iv_init(&common); iv_init(&rho2);
        iv_mul(&s_tm, &ctx->s_chord, &tm);
        iv_set_si(&t1, 8); iv_mul(&t1, &t1, &s_tm); iv_add(&t1, &Ui, &t1);
        s12_local_error(&E_h, ctx, &s_tm, &Hm, &Hg, &t1, &Ci, &gammai, &wi, 0);
        iv_mul(&E_h, &two, &E_h); iv_div(&E_h, &E_h, &tm);

        s12_local_error(&local_t, ctx, &rho, &m, &growth, &Ui, &Ci, &gammai, &wi, 1);
        iv_mul(&local_t, &two, &local_t); iv_div(&local_t, &local_t, &tn);

        iv_sqr(&rho2, &rho);
        iv_set_str(&t1, "0.001"); iv_mul(&t1, &t1, &Ci); iv_add(&t1, &jo, &t1); iv_add(&t1, &t1, &cf);
        iv_mul(&t1, &t1, &rho2); iv_mul(&t1, &t1, &m);
        iv_set_str(&t2, "1.01"); iv_mul(&t2, &t2, &gammai); iv_mul(&t2, &t2, &rho); iv_mul(&t2, &t2, &Ui);
        iv_add(&common, &t1, &t2);

        iv_mul(&conv, &two, &alpha); iv_mul(&conv, &conv, &kmean); iv_mul(&conv, &conv, &common);
        iv_div(&conv, &conv, &tn);

        iv_div(&t1, &s_tm, &rho); iv_set_si(&t2, 8); iv_div(&t2, &t2, &ctx->sq7);
        iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &alpha);
        iv_add(&t2, &o, &common); iv_mul(&motion, &t1, &t2);

        iv_mul(&t1, &two, &Ci); iv_add(&t1, &t1, &gammai); iv_mul(&t1, &alpha, &t1);
        iv_mul(&t1, &t1, &rho); iv_add(&t1, &t1, &unit_q);
        iv_mul(&t2, &gammai, &rho); iv_mul(&t2, &t2, &Ui); iv_add(&t2, &m, &t2);
        iv_set_str(&t3, "1.01"); iv_mul(&t2, &t3, &t2);
        iv_mul(&t1, &t1, &t2); iv_mul(&t1, &kmean, &t1); iv_mul(&t1, &s_tm, &t1);
        iv_add(&motion, &motion, &t1);

        iv_mul(&t1, &jo, &rho2); iv_add(&t2, &one, &t1); iv_mul(&chain, &ctx->g_flat, &t2);
        iv_set_si(&t2, 16); iv_mul(&t2, &t2, &Ci); iv_mul(&t2, &t2, &rho);
        iv_div(&t3, &bb, &ctx->s_chord); iv_log(&t3, &t3); iv_set_si(&t4, 10);
        iv_mul(&t4, &t4, &ctx->q_proj); iv_mul(&t3, &t4, &t3); iv_add(&t2, &t2, &t3);
        iv_set_si(&t3, 6); iv_mul(&t3, &t3, &ctx->q_proj); iv_add(&t2, &t2, &t3);
        iv_set_si(&t3, 3); iv_mul(&t3, &t3, &Ci); iv_mul(&t3, &t3, &T_c); iv_mul(&t3, &t3, &rho);
        iv_add(&t2, &t2, &t3); iv_mul(&t2, &s_tm, &t2); iv_add(&chain, &chain, &t2);
        iv_mul(&t2, &two, &t1); iv_div(&t2, &t2, &tn); iv_add(&t3, &Savg, &T_c);
        iv_mul(&t2, &t2, &t3); iv_add(&chain, &chain, &t2);

        iv_mul(&t1, &ctx->p2_hess, &s_tm); iv_mul(&t1, &t1, &Ui);
        iv_set_si(&t2, nd + 5); iv_mul(&t2, &t2, &Dep); iv_add(&t2, &m, &t2); iv_add(&t2, &t2, &Ui);
        iv_set_si(&t3, 40); iv_mul(&t3, &t3, &s_tm); iv_mul(&t2, &t3, &t2);
        iv_mul(&t3, &ctx->q_proj, &s_tm); iv_mul(&t3, &t3, &Ui); iv_add(&t2, &t2, &t3);
        iv_set_si(&t3, 16); iv_mul(&t3, &t3, &ctx->s_chord); iv_add(&t2, &t2, &t3);
        iv_mul(&t2, &ctx->q_proj, &t2); iv_add(&t1, &t1, &t2); iv_mul(&proj, &ctx->sq3, &t1);

        iv_add(&psum, &chain, &motion); iv_add(&psum, &psum, &local_t);
        iv_add(&psum, &psum, &E_h); iv_add(&psum, &psum, &conv); iv_add(&psum, &psum, &proj);
        if (mpfr_greater_p(psum.hi, worst.hi)) iv_set(&worst, &psum);

        iv_clear(&s_tm); iv_clear(&common); iv_clear(&rho2);
        iv_clear(&rho); iv_clear(&tm); iv_clear(&tn); iv_clear(&m); iv_clear(&o); iv_clear(&sk);
        iv_clear(&Hm); iv_clear(&Hg); iv_clear(&E_h); iv_clear(&local_t); iv_clear(&conv);
        iv_clear(&motion); iv_clear(&chain); iv_clear(&proj); iv_clear(&psum);
        if (is_tail) break;
        mpq_mul(rho_q, rho_q, step_q);
        k++;
    }
    /* Zero-receipt R9 = 0! */
    iv_up_point(out, &worst);

    iv_clear(&worst); iv_clear(&Dep);
    mpq_clear(step_q); mpq_clear(rho_q); mpq_clear(q1e10); mpq_clear(q_s);
    mpq_clear(inv_step_q); mpq_clear(lhs_q); mpq_clear(rhs_q);
    for (int i = 0; i < 3; i++) mpq_clear(los[i]);
    mpq_clear(tmp); iv_clear(&Gext_sc);
    iv_clear(&rm1); iv_clear(&w1); iv_clear(&c01); iv_clear(&c11);
    iv_clear(&rm0); iv_clear(&w0); iv_clear(&rmi); iv_clear(&wi);
    iv_clear(&dum1); iv_clear(&dum2); iv_clear(&U0); iv_clear(&Ui);
    iv_clear(&B0); iv_clear(&B1); iv_clear(&bb);
    iv_clear(&one); iv_clear(&two); iv_clear(&alpha); iv_clear(&p_iv); iv_clear(&step);
    iv_clear(&D_iv); iv_clear(&T_c); iv_clear(&Savg); iv_clear(&kmean);
    iv_clear(&C0); iv_clear(&Ci); iv_clear(&gamma0); iv_clear(&gammai);
    iv_clear(&m0); iv_clear(&gm0); iv_clear(&den); iv_clear(&ep); iv_clear(&growth);
    iv_clear(&jo); iv_clear(&cf); iv_clear(&unit_q);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&t4);
    mpq_clear(origin); mpq_clear(beta_q); mpq_clear(b0_q); mpq_clear(b1_q); mpq_clear(centre);
    mpq_clear(q1001); mpq_clear(q_s_shift); mpq_clear(q14); mpq_clear(qa);
}

static inline void s12_certify_all_noncore(
    s12_noncore_res_t *res, const s11_ctx_t *ctx,
    const s11_annulus_t *ann, const s11_field_caps_t *fc
) {
    iv_init(&res->pt_low); iv_init(&res->pt_adj); iv_init(&res->pt_far);
    iv_init(&res->pair_low); iv_init(&res->pair_adj); iv_init(&res->pair_far);

    s12_certify_point_band(&res->pt_low, ctx, ann, fc, "498/10000", "23/1000", "26/1000");
    s12_certify_point_band(&res->pt_adj, ctx, ann, fc, "999/10000", "9/200",   "99/2000");
    s12_certify_point_band(&res->pt_far, ctx, ann, fc, "18/125",    "3/40",    "11/125");

    s12_certify_pair_band(&res->pair_low, ctx, ann, fc, "498/10000",     "75/10000",  "1992/100000", "24/1000");
    s12_certify_pair_band(&res->pair_adj, ctx, ann, fc, "999/10000",     "125/10000", "25/1000",     "37/1000");
    s12_certify_pair_band(&res->pair_far, ctx, ann, fc, "120002/1000000","125/10000", "25/1000",     "37/1000");
}

#endif /* G2_STEP12_NONCORE_MPFR_H */
