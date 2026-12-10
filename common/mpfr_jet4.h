#ifndef G2_MPFR_JET4_H
#define G2_MPFR_JET4_H

/*
 * Outward-Rounded MPFR-192 Univariate Taylor-Jet Arithmetic (order <= 4).
 * Needed so p_old'(R) = d/dR [q - (1 - S_0) k_EH] has a full order-3 jet
 * for computing D^2_flat phi_rad (which requires 3rd derivatives of P_1, P_3).
 *
 * Stores Taylor coefficients c[k] = f^(k) / k! for k = 0, 1, 2, 3, 4.
 * NEVER compile with -ffast-math.
 */

#include "mpfr_jet3.h"

typedef struct {
    iv_t c[5]; /* c[k] encloses f^(k) / k! */
} jet4_t;

static inline void jet4_init(jet4_t *a) {
    for (int k = 0; k < 5; k++) iv_init(&a->c[k]);
}

static inline void jet4_clear(jet4_t *a) {
    for (int k = 0; k < 5; k++) iv_clear(&a->c[k]);
}

static inline void jet4_set(jet4_t *r, const jet4_t *a) {
    for (int k = 0; k < 5; k++) iv_set(&r->c[k], &a->c[k]);
}

static inline void jet4_set_const(jet4_t *r, const iv_t *v) {
    iv_set(&r->c[0], v);
    for (int k = 1; k < 5; k++) iv_set_si(&r->c[k], 0);
}

static inline void jet4_set_const_si(jet4_t *r, long v) {
    iv_set_si(&r->c[0], v);
    for (int k = 1; k < 5; k++) iv_set_si(&r->c[k], 0);
}

static inline void jet4_set_var(jet4_t *r, const iv_t *x) {
    iv_set(&r->c[0], x);
    iv_set_si(&r->c[1], 1);
    for (int k = 2; k < 5; k++) iv_set_si(&r->c[k], 0);
}

/* Truncate jet4 of f to jet3 of f */
static inline void jet4_to_jet3(jet3_t *out, const jet4_t *a) {
    for (int k = 0; k < 4; k++) iv_set(&out->c[k], &a->c[k]);
}

/* Extract jet3 of f' from jet4 of f: (f')^(k)/k! = (k+1) * f^(k+1)/(k+1)! */
static inline void jet4_deriv_to_jet3(jet3_t *out, const jet4_t *a) {
    iv_t fac;
    iv_init(&fac);
    for (int k = 0; k < 4; k++) {
        iv_set_si(&fac, k + 1);
        iv_mul(&out->c[k], &fac, &a->c[k + 1]);
    }
    iv_clear(&fac);
}

static inline void jet4_add(jet4_t *r, const jet4_t *a, const jet4_t *b) {
    for (int k = 0; k < 5; k++) iv_add(&r->c[k], &a->c[k], &b->c[k]);
}

static inline void jet4_sub(jet4_t *r, const jet4_t *a, const jet4_t *b) {
    for (int k = 0; k < 5; k++) iv_sub(&r->c[k], &a->c[k], &b->c[k]);
}

static inline void jet4_scale(jet4_t *r, const iv_t *s, const jet4_t *a) {
    for (int k = 0; k < 5; k++) iv_mul(&r->c[k], s, &a->c[k]);
}

static inline void jet4_mul(jet4_t *r, const jet4_t *a, const jet4_t *b) {
    jet4_t out;
    jet4_init(&out);
    iv_t p;
    iv_init(&p);
    for (int k = 0; k < 5; k++) {
        iv_set_si(&out.c[k], 0);
        for (int j = 0; j <= k; j++) {
            iv_mul(&p, &a->c[j], &b->c[k - j]);
            iv_add(&out.c[k], &out.c[k], &p);
        }
    }
    jet4_set(r, &out);
    iv_clear(&p);
    jet4_clear(&out);
}

static inline void jet4_div(jet4_t *r, const jet4_t *a, const jet4_t *b) {
    jet4_t out;
    jet4_init(&out);
    iv_t acc, p;
    iv_init(&acc); iv_init(&p);
    for (int k = 0; k < 5; k++) {
        iv_set(&acc, &a->c[k]);
        for (int j = 1; j <= k; j++) {
            iv_mul(&p, &b->c[j], &out.c[k - j]);
            iv_sub(&acc, &acc, &p);
        }
        iv_div(&out.c[k], &acc, &b->c[0]);
    }
    jet4_set(r, &out);
    iv_clear(&acc); iv_clear(&p);
    jet4_clear(&out);
}

static inline void jet4_pow_frac_si(jet4_t *r, const jet4_t *a, long num, long den) {
    iv_require(den > 0 && mpfr_sgn(a->c[0].lo) > 0, "jet4_pow_frac_si domain");
    jet4_t out;
    jet4_init(&out);
    iv_t al, t1, t2, t3, t4, coef, denom;
    iv_init(&al); iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&t4);
    iv_init(&coef); iv_init(&denom);

    iv_set_frac_si(&al, num, den);
    iv_log(&t1, &a->c[0]);
    iv_mul(&t2, &al, &t1);
    iv_exp(&out.c[0], &t2);

    iv_mul(&t1, &al, &a->c[1]); iv_mul(&t1, &t1, &out.c[0]);
    iv_div(&out.c[1], &t1, &a->c[0]);

    iv_set_frac_si(&coef, 2 * num, den); iv_mul(&t1, &coef, &a->c[2]); iv_mul(&t1, &t1, &out.c[0]);
    iv_set_frac_si(&coef, num - den, den); iv_mul(&t2, &coef, &a->c[1]); iv_mul(&t2, &t2, &out.c[1]);
    iv_add(&t1, &t1, &t2);
    iv_set_si(&denom, 2); iv_mul(&denom, &denom, &a->c[0]);
    iv_div(&out.c[2], &t1, &denom);

    iv_set_frac_si(&coef, 3 * num, den); iv_mul(&t1, &coef, &a->c[3]); iv_mul(&t1, &t1, &out.c[0]);
    iv_set_frac_si(&coef, 2 * num - den, den); iv_mul(&t2, &coef, &a->c[2]); iv_mul(&t2, &t2, &out.c[1]);
    iv_set_frac_si(&coef, num - 2 * den, den); iv_mul(&t3, &coef, &a->c[1]); iv_mul(&t3, &t3, &out.c[2]);
    iv_add(&t1, &t1, &t2); iv_add(&t1, &t1, &t3);
    iv_set_si(&denom, 3); iv_mul(&denom, &denom, &a->c[0]);
    iv_div(&out.c[3], &t1, &denom);

    /* c4 = (4*al*a4*c0 + (3*al-1)*a3*c1 + (2*al-2)*a2*c2 + (al-3)*a1*c3) / (4*a0) */
    iv_set_frac_si(&coef, 4 * num, den); iv_mul(&t1, &coef, &a->c[4]); iv_mul(&t1, &t1, &out.c[0]);
    iv_set_frac_si(&coef, 3 * num - den, den); iv_mul(&t2, &coef, &a->c[3]); iv_mul(&t2, &t2, &out.c[1]);
    iv_set_frac_si(&coef, 2 * num - 2 * den, den); iv_mul(&t3, &coef, &a->c[2]); iv_mul(&t3, &t3, &out.c[2]);
    iv_set_frac_si(&coef, num - 3 * den, den); iv_mul(&t4, &coef, &a->c[1]); iv_mul(&t4, &t4, &out.c[3]);
    iv_add(&t1, &t1, &t2); iv_add(&t1, &t1, &t3); iv_add(&t1, &t1, &t4);
    iv_set_si(&denom, 4); iv_mul(&denom, &denom, &a->c[0]);
    iv_div(&out.c[4], &t1, &denom);

    jet4_set(r, &out);
    iv_clear(&al); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&t4);
    iv_clear(&coef); iv_clear(&denom);
    jet4_clear(&out);
}

static inline void jet4_exp(jet4_t *r, const jet4_t *a) {
    jet4_t out;
    jet4_init(&out);
    iv_t t1, t2, t3, t4, c2, c3, c4;
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&t4);
    iv_init(&c2); iv_init(&c3); iv_init(&c4);
    iv_set_si(&c2, 2); iv_set_si(&c3, 3); iv_set_si(&c4, 4);

    iv_exp(&out.c[0], &a->c[0]);
    iv_mul(&out.c[1], &a->c[1], &out.c[0]);

    iv_mul(&t1, &a->c[1], &out.c[1]);
    iv_mul(&t2, &c2, &a->c[2]); iv_mul(&t2, &t2, &out.c[0]);
    iv_add(&t1, &t1, &t2);
    iv_div(&out.c[2], &t1, &c2);

    iv_mul(&t1, &a->c[1], &out.c[2]);
    iv_mul(&t2, &c2, &a->c[2]); iv_mul(&t2, &t2, &out.c[1]);
    iv_mul(&t3, &c3, &a->c[3]); iv_mul(&t3, &t3, &out.c[0]);
    iv_add(&t1, &t1, &t2); iv_add(&t1, &t1, &t3);
    iv_div(&out.c[3], &t1, &c3);

    iv_mul(&t1, &a->c[1], &out.c[3]);
    iv_mul(&t2, &c2, &a->c[2]); iv_mul(&t2, &t2, &out.c[2]);
    iv_mul(&t3, &c3, &a->c[3]); iv_mul(&t3, &t3, &out.c[1]);
    iv_mul(&t4, &c4, &a->c[4]); iv_mul(&t4, &t4, &out.c[0]);
    iv_add(&t1, &t1, &t2); iv_add(&t1, &t1, &t3); iv_add(&t1, &t1, &t4);
    iv_div(&out.c[4], &t1, &c4);

    jet4_set(r, &out);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&t4);
    iv_clear(&c2); iv_clear(&c3); iv_clear(&c4);
    jet4_clear(&out);
}

static inline void jet4_affine_chain(jet4_t *r, const jet4_t *fu, const iv_t *alpha) {
    iv_t a2, a3, a4;
    iv_init(&a2); iv_init(&a3); iv_init(&a4);
    iv_sqr(&a2, alpha);
    iv_mul(&a3, &a2, alpha);
    iv_sqr(&a4, &a2);
    iv_set(&r->c[0], &fu->c[0]);
    iv_mul(&r->c[1], &fu->c[1], alpha);
    iv_mul(&r->c[2], &fu->c[2], &a2);
    iv_mul(&r->c[3], &fu->c[3], &a3);
    iv_mul(&r->c[4], &fu->c[4], &a4);
    iv_clear(&a2); iv_clear(&a3); iv_clear(&a4);
}

/* Bound t^(-k)*exp(-1/t) on [0, tmax] for k <= 8 and tmax <= 1/10 (monotone on (0, 1/8] >= (0, 1/10]). */
static inline void iv_bound_tk_exp_neg_inv8(iv_t *out, const iv_t *tmax, unsigned long k) {
    iv_require(k <= 8, "iv_bound_tk_exp_neg_inv8 k <= 8");
    iv_require(mpfr_sgn(tmax->lo) > 0, "tmax > 0");
    mpq_t tenth; mpq_init(tenth); mpq_set_ui(tenth, 1, 10);
    iv_require(mpfr_cmp_q(tmax->hi, tenth) <= 0, "tmax <= 1/10");
    mpq_clear(tenth);
    iv_t pt, invt, neg_invt, ex, tk;
    iv_init(&pt); iv_init(&invt); iv_init(&neg_invt); iv_init(&ex); iv_init(&tk);
    iv_up_point(&pt, tmax);
    iv_set_si(&invt, 1); iv_div(&invt, &invt, &pt);
    iv_neg(&neg_invt, &invt);
    iv_exp(&ex, &neg_invt);
    iv_pow_ui(&tk, &invt, k);
    iv_mul(out, &tk, &ex);
    iv_clear(&pt); iv_clear(&invt); iv_clear(&neg_invt); iv_clear(&ex); iv_clear(&tk);
}

/* Smooth step S(t) as jet4 in t (handles endpoint touches without division by zero). */
static inline void jet4_smooth_step_unit(jet4_t *out, const iv_t *t_iv) {
    iv_check(t_iv, "jet4_smooth_step_unit");
    if (mpfr_sgn(t_iv->hi) <= 0) { jet4_set_const_si(out, 0); return; }
    if (mpfr_cmp_si(t_iv->lo, 1) >= 0) { jet4_set_const_si(out, 1); return; }

    mpq_t tiny_q, near1_q, eps_q, one_minus_eps_q;
    mpq_init(tiny_q); mpq_init(near1_q); mpq_init(eps_q); mpq_init(one_minus_eps_q);
    mpq_set_ui(tiny_q, 1, 30);
    mpq_set_ui(near1_q, 29, 30);
    mpq_set_ui(eps_q, 1, 10);
    mpq_set_ui(one_minus_eps_q, 9, 10);

    if (mpfr_cmp_q(t_iv->lo, tiny_q) >= 0 && mpfr_cmp_q(t_iv->hi, near1_q) <= 0) {
        jet4_t tj, onej, omt, inv_t, inv_omt, g, ex, den;
        jet4_init(&tj); jet4_init(&onej); jet4_init(&omt);
        jet4_init(&inv_t); jet4_init(&inv_omt); jet4_init(&g);
        jet4_init(&ex); jet4_init(&den);
        jet4_set_var(&tj, t_iv);
        jet4_set_const_si(&onej, 1);
        jet4_sub(&omt, &onej, &tj);
        jet4_div(&inv_t, &onej, &tj);
        jet4_div(&inv_omt, &onej, &omt);
        jet4_sub(&g, &inv_t, &inv_omt);
        jet4_exp(&ex, &g);
        jet4_add(&den, &onej, &ex);
        jet4_div(out, &onej, &den);
        jet4_clear(&tj); jet4_clear(&onej); jet4_clear(&omt);
        jet4_clear(&inv_t); jet4_clear(&inv_omt); jet4_clear(&g);
        jet4_clear(&ex); jet4_clear(&den);
        mpq_clear(tiny_q); mpq_clear(near1_q); mpq_clear(eps_q); mpq_clear(one_minus_eps_q);
        return;
    }

    if (mpfr_cmp_q(t_iv->hi, eps_q) <= 0) {
        /* First fill orders 0..3 via jet3_smooth_step_unit, then bound order 4 via:
         * |S^(4)| <= w * (a^4 + 6 a^2 |b| + 3 b^2 + 4 a c + |d_g|) <= e_omt * bound(tmax),
         * where for t in (0, tmax] <= 1/10: a = t^-2 + q^2 <= (1 + q^2 t^2) t^-2 <= 2 t^-2 (since q*t <= 1/9),
         * |b| <= 2(t^-3 + q^3) <= 4 t^-3, c <= 6(t^-4 + q^4) <= 12 t^-4, |d_g| <= 24(t^-5 + q^5) <= 48 t^-5!
         * Check q = 1/(1 - 1/10) = 10/9, q*tmax <= 1/9 < 1, so q^m <= t^-m for EVERY m >= 1!
         * Therefore:
         *   a <= 2 t^-2, |b| <= 4 t^-3, c <= 12 t^-4, |d_g| <= 48 t^-5 ->
         *   a^4 + 6 a^2 |b| + 3 b^2 + 4 a c + |d_g|
         *     <= 16 t^-8 + 96 t^-7 + (48 + 96) t^-6 + 48 t^-5 = 16 t^-8 + 96 t^-7 + 144 t^-6 + 48 t^-5!
         * Clean, 100% rigorous, and at tmax = 1/400 is < 10^-150! */
        jet3_t j3;
        jet3_init(&j3);
        jet3_smooth_step_unit(&j3, t_iv);
        for (int k = 0; k < 4; k++) iv_set(&out->c[k], &j3.c[k]);
        jet3_clear(&j3);

        iv_t tmax, one, omt, inv_omt, e_omt, e5, e6, e7, e8, d4, tmp, cf;
        iv_init(&tmax); iv_init(&one); iv_init(&omt); iv_init(&inv_omt); iv_init(&e_omt);
        iv_init(&e5); iv_init(&e6); iv_init(&e7); iv_init(&e8);
        iv_init(&d4); iv_init(&tmp); iv_init(&cf);

        iv_up_point(&tmax, t_iv);
        iv_set_si(&one, 1);
        iv_sub(&omt, &one, &tmax);
        iv_div(&inv_omt, &one, &omt);
        /* Verify q * tmax <= 1 (guaranteed since tmax <= 1/10 => q*tmax <= 1/9 < 1) */
        iv_mul(&tmp, &inv_omt, &tmax);
        iv_require_le_exact(&tmp, "1", "q*tmax <= 1");
        iv_exp(&e_omt, &inv_omt);

        iv_bound_tk_exp_neg_inv8(&e5, &tmax, 5);
        iv_bound_tk_exp_neg_inv8(&e6, &tmax, 6);
        iv_bound_tk_exp_neg_inv8(&e7, &tmax, 7);
        iv_bound_tk_exp_neg_inv8(&e8, &tmax, 8);

        iv_set_si(&cf, 16);  iv_mul(&d4, &cf, &e8);
        iv_set_si(&cf, 96);  iv_mul(&tmp, &cf, &e7); iv_add(&d4, &d4, &tmp);
        iv_set_si(&cf, 144); iv_mul(&tmp, &cf, &e6); iv_add(&d4, &d4, &tmp);
        iv_set_si(&cf, 48);  iv_mul(&tmp, &cf, &e5); iv_add(&d4, &d4, &tmp);
        iv_mul(&d4, &e_omt, &d4);
        /* c[4] = S^(4) / 24 */
        iv_set_si(&cf, 24);
        iv_div(&d4, &d4, &cf);
        iv_set_sym(&out->c[4], &d4);

        iv_clear(&tmax); iv_clear(&one); iv_clear(&omt); iv_clear(&inv_omt); iv_clear(&e_omt);
        iv_clear(&e5); iv_clear(&e6); iv_clear(&e7); iv_clear(&e8);
        iv_clear(&d4); iv_clear(&tmp); iv_clear(&cf);
        mpq_clear(tiny_q); mpq_clear(near1_q); mpq_clear(eps_q); mpq_clear(one_minus_eps_q);
        return;
    }

    if (mpfr_cmp_q(t_iv->lo, one_minus_eps_q) >= 0) {
        iv_t one, s_iv;
        iv_init(&one); iv_init(&s_iv);
        iv_set_si(&one, 1);
        iv_sub(&s_iv, &one, t_iv);
        jet4_t ref;
        jet4_init(&ref);
        jet4_smooth_step_unit(&ref, &s_iv);
        iv_sub(&out->c[0], &one, &ref.c[0]);
        iv_set(&out->c[1], &ref.c[1]);
        iv_neg(&out->c[2], &ref.c[2]);
        iv_set(&out->c[3], &ref.c[3]);
        iv_neg(&out->c[4], &ref.c[4]);
        jet4_clear(&ref);
        iv_clear(&one); iv_clear(&s_iv);
        mpq_clear(tiny_q); mpq_clear(near1_q); mpq_clear(eps_q); mpq_clear(one_minus_eps_q);
        return;
    }

    mpq_clear(tiny_q); mpq_clear(near1_q); mpq_clear(eps_q); mpq_clear(one_minus_eps_q);
    iv_require(0, "jet4_smooth_step_unit interval too wide across endpoint");
}

static inline void jet4_smooth_step(jet4_t *out, const iv_t *R_iv, const iv_t *l, const iv_t *r) {
    iv_t width, inv_w, num, t_iv;
    iv_init(&width); iv_init(&inv_w); iv_init(&num); iv_init(&t_iv);
    iv_sub(&width, r, l);
    iv_require(mpfr_sgn(width.lo) > 0, "jet4_smooth_step r > l");
    iv_set_si(&inv_w, 1); iv_div(&inv_w, &inv_w, &width);
    iv_sub(&num, R_iv, l); iv_mul(&t_iv, &num, &inv_w);
    jet4_t fu;
    jet4_init(&fu);
    jet4_smooth_step_unit(&fu, &t_iv);
    jet4_affine_chain(out, &fu, &inv_w);
    jet4_clear(&fu);
    iv_clear(&width); iv_clear(&inv_w); iv_clear(&num); iv_clear(&t_iv);
}

#endif /* G2_MPFR_JET4_H */
