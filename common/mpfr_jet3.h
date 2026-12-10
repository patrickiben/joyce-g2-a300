#ifndef G2_MPFR_JET3_H
#define G2_MPFR_JET3_H

/*
 * Outward-Rounded MPFR-192 Univariate Taylor-Jet Arithmetic (order <= 3).
 * Stores Taylor coefficients c[k] = f^(k) / k! for k = 0, 1, 2, 3.
 * Actual derivatives are: f = c[0], f' = c[1], f'' = 2*c[2], f''' = 6*c[3].
 *
 * Includes singularity-free analytic endpoint enclosures for:
 *   - S(R; l, r) = 1 / (1 + exp(1/t - 1/(1-t))),  t = (R - l) / (r - l)
 *   - B_sm(R)    = exp(1 - 1/(1 - x^2)),          x = (R - mid) / half
 *
 * NEVER compile with -ffast-math.
 */

#include "mpfr_iv.h"

typedef struct {
    iv_t c[4]; /* c[k] encloses f^(k) / k! */
} jet3_t;

static inline void jet3_init(jet3_t *a) {
    for (int k = 0; k < 4; k++) iv_init(&a->c[k]);
}

static inline void jet3_clear(jet3_t *a) {
    for (int k = 0; k < 4; k++) iv_clear(&a->c[k]);
}

static inline void jet3_set(jet3_t *r, const jet3_t *a) {
    for (int k = 0; k < 4; k++) iv_set(&r->c[k], &a->c[k]);
}

static inline void jet3_set_const(jet3_t *r, const iv_t *v) {
    iv_set(&r->c[0], v);
    for (int k = 1; k < 4; k++) iv_set_si(&r->c[k], 0);
}

static inline void jet3_set_const_si(jet3_t *r, long v) {
    iv_set_si(&r->c[0], v);
    for (int k = 1; k < 4; k++) iv_set_si(&r->c[k], 0);
}

static inline void jet3_set_var(jet3_t *r, const iv_t *x) {
    iv_set(&r->c[0], x);
    iv_set_si(&r->c[1], 1);
    iv_set_si(&r->c[2], 0);
    iv_set_si(&r->c[3], 0);
}

static inline void jet3_get_deriv(iv_t *out, const jet3_t *a, int k) {
    iv_require(k >= 0 && k <= 3, "jet3_get_deriv k in 0..3");
    static const long fact[4] = {1, 1, 2, 6};
    iv_t f;
    iv_init(&f);
    iv_set_si(&f, fact[k]);
    iv_mul(out, &f, &a->c[k]);
    iv_clear(&f);
}

static inline void jet3_neg(jet3_t *r, const jet3_t *a) {
    for (int k = 0; k < 4; k++) iv_neg(&r->c[k], &a->c[k]);
}

static inline void jet3_add(jet3_t *r, const jet3_t *a, const jet3_t *b) {
    for (int k = 0; k < 4; k++) iv_add(&r->c[k], &a->c[k], &b->c[k]);
}

static inline void jet3_sub(jet3_t *r, const jet3_t *a, const jet3_t *b) {
    for (int k = 0; k < 4; k++) iv_sub(&r->c[k], &a->c[k], &b->c[k]);
}

static inline void jet3_scale(jet3_t *r, const iv_t *s, const jet3_t *a) {
    for (int k = 0; k < 4; k++) iv_mul(&r->c[k], s, &a->c[k]);
}

static inline void jet3_mul(jet3_t *r, const jet3_t *a, const jet3_t *b) {
    jet3_t out;
    jet3_init(&out);
    iv_t p;
    iv_init(&p);
    for (int k = 0; k < 4; k++) {
        iv_set_si(&out.c[k], 0);
        for (int j = 0; j <= k; j++) {
            iv_mul(&p, &a->c[j], &b->c[k - j]);
            iv_add(&out.c[k], &out.c[k], &p);
        }
    }
    jet3_set(r, &out);
    iv_clear(&p);
    jet3_clear(&out);
}

static inline void jet3_div(jet3_t *r, const jet3_t *a, const jet3_t *b) {
    jet3_t out;
    jet3_init(&out);
    iv_t acc, p;
    iv_init(&acc);
    iv_init(&p);
    for (int k = 0; k < 4; k++) {
        iv_set(&acc, &a->c[k]);
        for (int j = 1; j <= k; j++) {
            iv_mul(&p, &b->c[j], &out.c[k - j]);
            iv_sub(&acc, &acc, &p);
        }
        iv_div(&out.c[k], &acc, &b->c[0]);
    }
    jet3_set(r, &out);
    iv_clear(&acc);
    iv_clear(&p);
    jet3_clear(&out);
}

/* C = A^(num/den) for A.c[0] > 0 */
static inline void jet3_pow_frac_si(jet3_t *r, const jet3_t *a, long num, long den) {
    iv_require(den > 0 && mpfr_sgn(a->c[0].lo) > 0, "jet3_pow_frac_si domain");
    jet3_t out;
    jet3_init(&out);
    iv_t al, t1, t2, t3, coef, denom;
    iv_init(&al); iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&coef); iv_init(&denom);

    iv_set_frac_si(&al, num, den);
    /* c0 = a0^(num/den) */
    iv_log(&t1, &a->c[0]);
    iv_mul(&t2, &al, &t1);
    iv_exp(&out.c[0], &t2);

    /* c1 = al * a1 * c0 / a0 */
    iv_mul(&t1, &al, &a->c[1]);
    iv_mul(&t1, &t1, &out.c[0]);
    iv_div(&out.c[1], &t1, &a->c[0]);

    /* c2 = (2*al*a2*c0 + (al - 1)*a1*c1) / (2*a0) */
    iv_set_frac_si(&coef, 2 * num, den);
    iv_mul(&t1, &coef, &a->c[2]);
    iv_mul(&t1, &t1, &out.c[0]);
    iv_set_frac_si(&coef, num - den, den);
    iv_mul(&t2, &coef, &a->c[1]);
    iv_mul(&t2, &t2, &out.c[1]);
    iv_add(&t1, &t1, &t2);
    iv_set_si(&denom, 2);
    iv_mul(&denom, &denom, &a->c[0]);
    iv_div(&out.c[2], &t1, &denom);

    /* c3 = (3*al*a3*c0 + (2*al - 1)*a2*c1 + (al - 2)*a1*c2) / (3*a0) */
    iv_set_frac_si(&coef, 3 * num, den);
    iv_mul(&t1, &coef, &a->c[3]);
    iv_mul(&t1, &t1, &out.c[0]);
    iv_set_frac_si(&coef, 2 * num - den, den);
    iv_mul(&t2, &coef, &a->c[2]);
    iv_mul(&t2, &t2, &out.c[1]);
    iv_set_frac_si(&coef, num - 2 * den, den);
    iv_mul(&t3, &coef, &a->c[1]);
    iv_mul(&t3, &t3, &out.c[2]);
    iv_add(&t1, &t1, &t2);
    iv_add(&t1, &t1, &t3);
    iv_set_si(&denom, 3);
    iv_mul(&denom, &denom, &a->c[0]);
    iv_div(&out.c[3], &t1, &denom);

    jet3_set(r, &out);
    iv_clear(&al); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&coef); iv_clear(&denom);
    jet3_clear(&out);
}

static inline void jet3_sqrt(jet3_t *r, const jet3_t *a) {
    jet3_pow_frac_si(r, a, 1, 2);
}

static inline void jet3_exp(jet3_t *r, const jet3_t *a) {
    jet3_t out;
    jet3_init(&out);
    iv_t t1, t2, t3, c2, c3;
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&c2); iv_init(&c3);
    iv_set_si(&c2, 2);
    iv_set_si(&c3, 3);

    iv_exp(&out.c[0], &a->c[0]);
    iv_mul(&out.c[1], &a->c[1], &out.c[0]);

    iv_mul(&t1, &a->c[1], &out.c[1]);
    iv_mul(&t2, &c2, &a->c[2]);
    iv_mul(&t2, &t2, &out.c[0]);
    iv_add(&t1, &t1, &t2);
    iv_div(&out.c[2], &t1, &c2);

    iv_mul(&t1, &a->c[1], &out.c[2]);
    iv_mul(&t2, &c2, &a->c[2]);
    iv_mul(&t2, &t2, &out.c[1]);
    iv_mul(&t3, &c3, &a->c[3]);
    iv_mul(&t3, &t3, &out.c[0]);
    iv_add(&t1, &t1, &t2);
    iv_add(&t1, &t1, &t3);
    iv_div(&out.c[3], &t1, &c3);

    jet3_set(r, &out);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&c2); iv_clear(&c3);
    jet3_clear(&out);
}

/* Rescale variable: given f(u) as jet3 in u, and affine u = alpha * R + beta, produce jet3 in R */
static inline void jet3_affine_chain(jet3_t *r, const jet3_t *fu, const iv_t *alpha) {
    iv_t a2, a3;
    iv_init(&a2); iv_init(&a3);
    iv_sqr(&a2, alpha);
    iv_mul(&a3, &a2, alpha);
    iv_set(&r->c[0], &fu->c[0]);
    iv_mul(&r->c[1], &fu->c[1], alpha);
    iv_mul(&r->c[2], &fu->c[2], &a2);
    iv_mul(&r->c[3], &fu->c[3], &a3);
    iv_clear(&a2); iv_clear(&a3);
}

/* Helper: symmetric interval [-M, +M] from nonnegative upper bound M.hi */
static inline void iv_set_sym(iv_t *r, const iv_t *m_nonneg) {
    iv_check(m_nonneg, "iv_set_sym");
    iv_require(mpfr_sgn(m_nonneg->hi) >= 0, "iv_set_sym nonneg");
    mpfr_neg(r->lo, m_nonneg->hi, MPFR_RNDD);
    mpfr_set(r->hi, m_nonneg->hi, MPFR_RNDU);
    iv_check(r, "iv_set_sym out");
}

/* Helper: upper bound on t^(-k) * exp(-1/t) for t in [0, tmax], requiring 0 < tmax <= 1/8 and k in 0..6.
 * Strictly increasing on (0, 1/k) >= (0, 1/6) > (0, 1/8], so max is attained at tmax. */
static inline void iv_bound_tk_exp_neg_inv(iv_t *out, const iv_t *tmax, unsigned long k) {
    iv_require(k <= 6, "iv_bound_tk_exp_neg_inv k <= 6");
    iv_require(mpfr_sgn(tmax->lo) > 0, "tmax > 0");
    mpq_t eighth;
    mpq_init(eighth);
    mpq_set_ui(eighth, 1, 8);
    iv_require(mpfr_cmp_q(tmax->hi, eighth) <= 0, "tmax <= 1/8");
    mpq_clear(eighth);

    iv_t pt, invt, neg_invt, ex, tk;
    iv_init(&pt); iv_init(&invt); iv_init(&neg_invt); iv_init(&ex); iv_init(&tk);
    iv_up_point(&pt, tmax);
    iv_set_si(&invt, 1);
    iv_div(&invt, &invt, &pt);
    iv_neg(&neg_invt, &invt);
    iv_exp(&ex, &neg_invt);
    iv_pow_ui(&tk, &invt, k);
    iv_mul(out, &tk, &ex);
    iv_clear(&pt); iv_clear(&invt); iv_clear(&neg_invt); iv_clear(&ex); iv_clear(&tk);
}

/* Smooth step S(t) = 1 / (1 + exp(1/t - 1/(1-t))) on any interval t_iv (in u = t coords).
 * Handles t <= 0, t >= 1, and endpoint touches [0, eps] / [1-eps, 1] without division by zero. */
static inline void jet3_smooth_step_unit(jet3_t *out, const iv_t *t_iv) {
    iv_check(t_iv, "jet3_smooth_step_unit");
    /* Entirely <= 0 */
    if (mpfr_sgn(t_iv->hi) <= 0) {
        jet3_set_const_si(out, 0);
        return;
    }
    /* Entirely >= 1 */
    if (mpfr_cmp_si(t_iv->lo, 1) >= 0) {
        jet3_set_const_si(out, 1);
        return;
    }

    mpq_t eps_q, one_minus_eps_q;
    mpq_init(eps_q); mpq_init(one_minus_eps_q);
    mpq_set_ui(eps_q, 1, 10);
    mpq_set_ui(one_minus_eps_q, 9, 10);

    /* Case 1: interior strictly inside (0, 1) */
    if (mpfr_sgn(t_iv->lo) > 0 && mpfr_cmp_si(t_iv->hi, 1) < 0) {
        /* Use direct jet3 only when bounded away from 0 and 1 (t in [1/30, 29/30]) so exp(1/t) never wraps! */
        mpq_t tiny_q, near1_q;
        mpq_init(tiny_q); mpq_init(near1_q);
        mpq_set_ui(tiny_q, 1, 30);
        mpq_set_ui(near1_q, 29, 30);
        int ok_direct = (mpfr_cmp_q(t_iv->lo, tiny_q) >= 0 && mpfr_cmp_q(t_iv->hi, near1_q) <= 0);
        mpq_clear(tiny_q); mpq_clear(near1_q);
        if (ok_direct) {
            jet3_t tj, onej, omt, inv_t, inv_omt, g, ex, den;
            jet3_init(&tj); jet3_init(&onej); jet3_init(&omt);
            jet3_init(&inv_t); jet3_init(&inv_omt); jet3_init(&g);
            jet3_init(&ex); jet3_init(&den);
            jet3_set_var(&tj, t_iv);
            jet3_set_const_si(&onej, 1);
            jet3_sub(&omt, &onej, &tj);
            jet3_div(&inv_t, &onej, &tj);
            jet3_div(&inv_omt, &onej, &omt);
            jet3_sub(&g, &inv_t, &inv_omt);
            jet3_exp(&ex, &g);
            jet3_add(&den, &onej, &ex);
            jet3_div(out, &onej, &den);
            jet3_clear(&tj); jet3_clear(&onej); jet3_clear(&omt);
            jet3_clear(&inv_t); jet3_clear(&inv_omt); jet3_clear(&g);
            jet3_clear(&ex); jet3_clear(&den);
            mpq_clear(eps_q); mpq_clear(one_minus_eps_q);
            return;
        }
    }

    /* Case 2: touches or lies near t = 0, with t_iv.hi <= 1/10 */
    if (mpfr_cmp_q(t_iv->hi, eps_q) <= 0) {
        iv_t tmax, one, omt, inv_omt, e_omt;
        iv_t e0, e2, e3, e4, e5, e6;
        iv_t d0, d1, d2, d3, tmp, tmp2, c2, c3, c6;
        iv_init(&tmax); iv_init(&one); iv_init(&omt); iv_init(&inv_omt); iv_init(&e_omt);
        iv_init(&e0); iv_init(&e2); iv_init(&e3); iv_init(&e4); iv_init(&e5); iv_init(&e6);
        iv_init(&d0); iv_init(&d1); iv_init(&d2); iv_init(&d3); iv_init(&tmp); iv_init(&tmp2);
        iv_init(&c2); iv_init(&c3); iv_init(&c6);

        iv_up_point(&tmax, t_iv);
        iv_set_si(&one, 1);
        iv_sub(&omt, &one, &tmax);
        iv_div(&inv_omt, &one, &omt); /* 1/(1 - tmax) */
        iv_exp(&e_omt, &inv_omt);     /* exp(1/(1 - tmax)) */

        iv_bound_tk_exp_neg_inv(&e0, &tmax, 0);
        iv_bound_tk_exp_neg_inv(&e2, &tmax, 2);
        iv_bound_tk_exp_neg_inv(&e3, &tmax, 3);
        iv_bound_tk_exp_neg_inv(&e4, &tmax, 4);
        iv_bound_tk_exp_neg_inv(&e5, &tmax, 5);
        iv_bound_tk_exp_neg_inv(&e6, &tmax, 6);

        /* Powers of q = 1/(1 - tmax) */
        iv_t q2, q3, q4, q6;
        iv_init(&q2); iv_init(&q3); iv_init(&q4); iv_init(&q6);
        iv_pow_ui(&q2, &inv_omt, 2);
        iv_pow_ui(&q3, &inv_omt, 3);
        iv_pow_ui(&q4, &inv_omt, 4);
        iv_pow_ui(&q6, &inv_omt, 6);

        iv_set_si(&c2, 2); iv_set_si(&c3, 3); iv_set_si(&c6, 6);

        /* d0 = e_omt * e0  -> S in [0, d0] */
        iv_mul(&d0, &e_omt, &e0);

        /* d1 = e_omt * (e2 + q2 * e0) -> S' in [0, d1] */
        iv_mul(&tmp, &q2, &e0);
        iv_add(&d1, &e2, &tmp);
        iv_mul(&d1, &e_omt, &d1);

        /* |S''| <= e_omt * [ (e4 + 2*q2*e2 + q4*e0) + (2*e3 + 2*q3*e0) ] */
        iv_mul(&tmp, &c2, &q2); iv_mul(&tmp, &tmp, &e2);
        iv_add(&d2, &e4, &tmp);
        iv_mul(&tmp, &q4, &e0); iv_add(&d2, &d2, &tmp);
        iv_mul(&tmp, &c2, &e3); iv_add(&d2, &d2, &tmp);
        iv_mul(&tmp, &c2, &q3); iv_mul(&tmp, &tmp, &e0); iv_add(&d2, &d2, &tmp);
        iv_mul(&d2, &e_omt, &d2);

        /* |S'''| <= e_omt * [ a^3 + 3*a*|b| + c ] expanded termwise with w:
         * a^3*w <= e6 + 3*q2*e4 + 3*q4*e2 + q6*e0
         * 3*a*|b|*w <= 6*(e5 + q2*e3 + q3*e2 + q5*e0), q5 = q2*q3
         * c*w <= 6*(e4 + q4*e0) */
        iv_t q5; iv_init(&q5); iv_mul(&q5, &q2, &q3);
        iv_set(&d3, &e6);
        iv_mul(&tmp, &c3, &q2); iv_mul(&tmp, &tmp, &e4); iv_add(&d3, &d3, &tmp);
        iv_mul(&tmp, &c3, &q4); iv_mul(&tmp, &tmp, &e2); iv_add(&d3, &d3, &tmp);
        iv_mul(&tmp, &q6, &e0); iv_add(&d3, &d3, &tmp);

        iv_set(&tmp2, &e5);
        iv_mul(&tmp, &q2, &e3); iv_add(&tmp2, &tmp2, &tmp);
        iv_mul(&tmp, &q3, &e2); iv_add(&tmp2, &tmp2, &tmp);
        iv_mul(&tmp, &q5, &e0); iv_add(&tmp2, &tmp2, &tmp);
        iv_mul(&tmp2, &c6, &tmp2);
        iv_add(&d3, &d3, &tmp2);

        iv_mul(&tmp, &q4, &e0); iv_add(&tmp, &e4, &tmp);
        iv_mul(&tmp, &c6, &tmp);
        iv_add(&d3, &d3, &tmp);
        iv_mul(&d3, &e_omt, &d3);

        /* Store Taylor coefficients c[k] = f^(k) / k! */
        mpfr_set_si(out->c[0].lo, 0, MPFR_RNDD); mpfr_set(out->c[0].hi, d0.hi, MPFR_RNDU);
        mpfr_set_si(out->c[1].lo, 0, MPFR_RNDD); mpfr_set(out->c[1].hi, d1.hi, MPFR_RNDU);
        iv_div(&d2, &d2, &c2); iv_set_sym(&out->c[2], &d2);
        iv_div(&d3, &d3, &c6); iv_set_sym(&out->c[3], &d3);

        iv_clear(&q5); iv_clear(&q2); iv_clear(&q3); iv_clear(&q4); iv_clear(&q6);
        iv_clear(&tmax); iv_clear(&one); iv_clear(&omt); iv_clear(&inv_omt); iv_clear(&e_omt);
        iv_clear(&e0); iv_clear(&e2); iv_clear(&e3); iv_clear(&e4); iv_clear(&e5); iv_clear(&e6);
        iv_clear(&d0); iv_clear(&d1); iv_clear(&d2); iv_clear(&d3); iv_clear(&tmp); iv_clear(&tmp2);
        iv_clear(&c2); iv_clear(&c3); iv_clear(&c6);
        mpq_clear(eps_q); mpq_clear(one_minus_eps_q);
        return;
    }

    /* Case 3: touches or lies near t = 1, with t_iv.lo >= 9/10 -> use S(t) = 1 - S(1 - t) */
    if (mpfr_cmp_q(t_iv->lo, one_minus_eps_q) >= 0) {
        iv_t one, s_iv;
        iv_init(&one); iv_init(&s_iv);
        iv_set_si(&one, 1);
        iv_sub(&s_iv, &one, t_iv);
        jet3_t ref;
        jet3_init(&ref);
        jet3_smooth_step_unit(&ref, &s_iv);
        iv_sub(&out->c[0], &one, &ref.c[0]);
        iv_set(&out->c[1], &ref.c[1]);
        iv_neg(&out->c[2], &ref.c[2]);
        iv_set(&out->c[3], &ref.c[3]);
        jet3_clear(&ref);
        iv_clear(&one); iv_clear(&s_iv);
        mpq_clear(eps_q); mpq_clear(one_minus_eps_q);
        return;
    }

    mpq_clear(eps_q); mpq_clear(one_minus_eps_q);
    iv_require(0, "jet3_smooth_step_unit interval too wide across endpoint");
}

/* Smooth step S(R; l, r) as jet3 in R */
static inline void jet3_smooth_step(jet3_t *out, const iv_t *R_iv, const iv_t *l, const iv_t *r) {
    iv_t width, inv_w, num, t_iv;
    iv_init(&width); iv_init(&inv_w); iv_init(&num); iv_init(&t_iv);
    iv_sub(&width, r, l);
    iv_require(mpfr_sgn(width.lo) > 0, "jet3_smooth_step r > l");
    iv_set_si(&inv_w, 1);
    iv_div(&inv_w, &inv_w, &width);
    iv_sub(&num, R_iv, l);
    iv_mul(&t_iv, &num, &inv_w);
    jet3_t fu;
    jet3_init(&fu);
    jet3_smooth_step_unit(&fu, &t_iv);
    jet3_affine_chain(out, &fu, &inv_w);
    jet3_clear(&fu);
    iv_clear(&width); iv_clear(&inv_w); iv_clear(&num); iv_clear(&t_iv);
}

/* Smooth bump B(x) = exp(1 - 1/(1 - x^2)) on any interval x_iv (in u = x coords). */
static inline void jet3_smooth_bump_unit(jet3_t *out, const iv_t *x_iv) {
    iv_check(x_iv, "jet3_smooth_bump_unit");
    /* Entirely outside (-1, 1) */
    if (mpfr_cmp_si(x_iv->lo, 1) >= 0 || mpfr_cmp_si(x_iv->hi, -1) <= 0) {
        jet3_set_const_si(out, 0);
        return;
    }

    /* Direct interior case if |x| <= 98/100 (so 1 - x^2 >= 0.0396, zero exp(-1/u) wrapping!) */
    mpq_t lim_q;
    mpq_init(lim_q);
    mpq_set_ui(lim_q, 98, 100);
    iv_t ax; iv_init(&ax);
    mpfr_t a1, a2; mpfr_init2(a1, IV_PREC); mpfr_init2(a2, IV_PREC);
    mpfr_abs(a1, x_iv->lo, MPFR_RNDU);
    mpfr_abs(a2, x_iv->hi, MPFR_RNDU);
    mpfr_max(ax.hi, a1, a2, MPFR_RNDU);
    mpfr_set(ax.lo, ax.hi, MPFR_RNDD);
    int ok_direct = (mpfr_cmp_q(ax.hi, lim_q) <= 0);
    mpfr_clear(a1); mpfr_clear(a2);
    mpq_clear(lim_q);

    if (ok_direct) {
        jet3_t xj, x2, onej, omx2, inv_u, expo;
        jet3_init(&xj); jet3_init(&x2); jet3_init(&onej);
        jet3_init(&omx2); jet3_init(&inv_u); jet3_init(&expo);
        jet3_set_var(&xj, x_iv);
        jet3_mul(&x2, &xj, &xj);
        jet3_set_const_si(&onej, 1);
        jet3_sub(&omx2, &onej, &x2);
        jet3_div(&inv_u, &onej, &omx2);
        jet3_sub(&expo, &onej, &inv_u);
        jet3_exp(out, &expo);
        jet3_clear(&xj); jet3_clear(&x2); jet3_clear(&onej);
        jet3_clear(&omx2); jet3_clear(&inv_u); jet3_clear(&expo);
        iv_clear(&ax);
        return;
    }

    /* Endpoint case: compute u_max = max_{x in x_iv \cap [-1,1]} (1 - x^2).
     * Requires u_max <= 1/10 (so |x| >= sqrt(0.9) ~ 0.9487 on the whole interval). */
    iv_t min_absx, one, sq_min, umax;
    iv_init(&min_absx); iv_init(&one); iv_init(&sq_min); iv_init(&umax);
    iv_set_si(&one, 1);
    if (mpfr_sgn(x_iv->lo) > 0) {
        mpfr_set(min_absx.lo, x_iv->lo, MPFR_RNDD);
        mpfr_set(min_absx.hi, x_iv->lo, MPFR_RNDU);
    } else if (mpfr_sgn(x_iv->hi) < 0) {
        mpfr_neg(min_absx.lo, x_iv->hi, MPFR_RNDD);
        mpfr_neg(min_absx.hi, x_iv->hi, MPFR_RNDU);
    } else {
        iv_require(0, "jet3_smooth_bump_unit interval straddles 0 and +-1");
    }
    iv_sqr(&sq_min, &min_absx);
    iv_sub(&umax, &one, &sq_min);
    iv_require(mpfr_sgn(umax.hi) > 0, "umax > 0");
    mpq_t tenth; mpq_init(tenth); mpq_set_ui(tenth, 1, 10);
    iv_require(mpfr_cmp_q(umax.hi, tenth) <= 0, "jet3_smooth_bump_unit umax <= 1/10");
    mpq_clear(tenth);

    iv_t e1, m0, m1, m2, m3, u0, u2, u3, u4, u5, u6, tmp;
    iv_t c2, c4, c6, c8, c12, d0, d1, d2, d3;
    iv_init(&e1); iv_init(&m0); iv_init(&m1); iv_init(&m2); iv_init(&m3);
    iv_init(&u0); iv_init(&u2); iv_init(&u3); iv_init(&u4); iv_init(&u5); iv_init(&u6); iv_init(&tmp);
    iv_init(&c2); iv_init(&c4); iv_init(&c6); iv_init(&c8); iv_init(&c12);
    iv_init(&d0); iv_init(&d1); iv_init(&d2); iv_init(&d3);
    iv_exp(&e1, &one);
    iv_set_si(&c2, 2); iv_set_si(&c4, 4); iv_set_si(&c6, 6); iv_set_si(&c8, 8); iv_set_si(&c12, 12);

    iv_bound_tk_exp_neg_inv(&u0, &umax, 0);
    iv_bound_tk_exp_neg_inv(&u2, &umax, 2);
    iv_bound_tk_exp_neg_inv(&u3, &umax, 3);
    iv_bound_tk_exp_neg_inv(&u4, &umax, 4);
    iv_bound_tk_exp_neg_inv(&u5, &umax, 5);
    iv_bound_tk_exp_neg_inv(&u6, &umax, 6);

    iv_set(&m0, &u0);
    iv_set(&m1, &u2);
    iv_mul(&tmp, &c2, &u3); iv_add(&m2, &u4, &tmp);
    iv_mul(&tmp, &c6, &u5); iv_add(&m3, &u6, &tmp);
    iv_mul(&tmp, &c6, &u4); iv_add(&m3, &m3, &tmp);

    /* |B| <= e*m0, |B'| <= 2*e*m1, |B''| <= e*(4*m2 + 2*m1), |B'''| <= e*(8*m3 + 12*m2) */
    iv_mul(&d0, &e1, &m0);
    iv_mul(&d1, &c2, &m1); iv_mul(&d1, &e1, &d1);
    iv_mul(&d2, &c4, &m2); iv_mul(&tmp, &c2, &m1); iv_add(&d2, &d2, &tmp); iv_mul(&d2, &e1, &d2);
    iv_mul(&d3, &c8, &m3); iv_mul(&tmp, &c12, &m2); iv_add(&d3, &d3, &tmp); iv_mul(&d3, &e1, &d3);

    mpfr_set_si(out->c[0].lo, 0, MPFR_RNDD); mpfr_set(out->c[0].hi, d0.hi, MPFR_RNDU);
    iv_set_sym(&out->c[1], &d1);
    iv_div(&d2, &d2, &c2); iv_set_sym(&out->c[2], &d2);
    iv_div(&d3, &d3, &c6); iv_set_sym(&out->c[3], &d3);

    iv_clear(&e1); iv_clear(&m0); iv_clear(&m1); iv_clear(&m2); iv_clear(&m3);
    iv_clear(&u0); iv_clear(&u2); iv_clear(&u3); iv_clear(&u4); iv_clear(&u5); iv_clear(&u6); iv_clear(&tmp);
    iv_clear(&c2); iv_clear(&c4); iv_clear(&c6); iv_clear(&c8); iv_clear(&c12);
    iv_clear(&d0); iv_clear(&d1); iv_clear(&d2); iv_clear(&d3);
    iv_clear(&min_absx); iv_clear(&one); iv_clear(&sq_min); iv_clear(&umax);
    iv_clear(&ax);
}

/* Smooth bump B_sm(R) with x = (R - mid) / half as jet3 in R */
static inline void jet3_smooth_bump(jet3_t *out, const iv_t *R_iv, const iv_t *mid, const iv_t *half) {
    iv_t inv_h, diff, x_iv;
    iv_init(&inv_h); iv_init(&diff); iv_init(&x_iv);
    iv_set_si(&inv_h, 1);
    iv_div(&inv_h, &inv_h, half);
    iv_sub(&diff, R_iv, mid);
    iv_mul(&x_iv, &diff, &inv_h);
    jet3_t fu;
    jet3_init(&fu);
    jet3_smooth_bump_unit(&fu, &x_iv);
    jet3_affine_chain(out, &fu, &inv_h);
    jet3_clear(&fu);
    iv_clear(&inv_h); iv_clear(&diff); iv_clear(&x_iv);
}

/* Precomputed exact Chebyshev derivative table (orders 0..CHEB_TAYLOR_ORD) for zero-wrapping
 * order-12 midpoint-Taylor evaluation of jet3 (f, f', f''/2, f'''/6) on any interval x_iv in [-1, 1].
 * For any Chebyshev sum sum c_n T_n(x), the exact derivative sum d_k T_k(x) satisfies:
 *   d_{N-1} = 2*N*c_N,  d_{k-1} = d_{k+1} + 2*k*c_k (k=N-1..1),  d_0 /= 2.
 * At any point x in [-1, 1], |P^(M)(x)| <= sum_k |d_k^(M)| since |T_k(x)| <= 1. */
#define CHEB_MAX_COEFFS 80
#define CHEB_TAYLOR_ORD 12

typedef struct {
    int ncoef;
    int deg[CHEB_TAYLOR_ORD + 1]; /* number of coefficients in m-th derivative */
    iv_t d[CHEB_TAYLOR_ORD + 1][CHEB_MAX_COEFFS];
    iv_t M_rem; /* exact L1 upper bound on |P^(CHEB_TAYLOR_ORD)(x)| over [-1, 1] */
} cheb_poly_t;

static inline void cheb_poly_init(cheb_poly_t *p, const iv_t *coef, int ncoef) {
    iv_require(ncoef >= 1 && ncoef <= CHEB_MAX_COEFFS, "cheb_poly_init ncoef");
    p->ncoef = ncoef;
    iv_init(&p->M_rem);
    for (int m = 0; m <= CHEB_TAYLOR_ORD; m++) {
        for (int k = 0; k < CHEB_MAX_COEFFS; k++) iv_init(&p->d[m][k]);
    }
    p->deg[0] = ncoef;
    for (int k = 0; k < ncoef; k++) iv_set(&p->d[0][k], &coef[k]);

    iv_t cf, half, term;
    iv_init(&cf); iv_init(&half); iv_init(&term);
    iv_set_frac_si(&half, 1, 2);

    for (int m = 1; m <= CHEB_TAYLOR_ORD; m++) {
        int prev_n = p->deg[m - 1];
        if (prev_n <= 1) {
            p->deg[m] = 1;
            iv_set_si(&p->d[m][0], 0);
            continue;
        }
        int cur_n = prev_n - 1;
        p->deg[m] = cur_n;
        /* d[cur_n - 1] = 2 * cur_n * c[cur_n] */
        iv_set_si(&cf, 2L * (long)cur_n);
        iv_mul(&p->d[m][cur_n - 1], &cf, &p->d[m - 1][cur_n]);
        for (int k = cur_n - 1; k >= 1; k--) {
            iv_set_si(&cf, 2L * (long)k);
            iv_mul(&term, &cf, &p->d[m - 1][k]);
            if (k + 1 < cur_n) iv_add(&p->d[m][k - 1], &p->d[m][k + 1], &term);
            else iv_set(&p->d[m][k - 1], &term);
        }
        iv_mul(&p->d[m][0], &p->d[m][0], &half);
    }

    iv_set_si(&p->M_rem, 0);
    for (int k = 0; k < p->deg[CHEB_TAYLOR_ORD]; k++) {
        iv_mag_up(&term, &p->d[CHEB_TAYLOR_ORD][k]);
        iv_add(&p->M_rem, &p->M_rem, &term);
    }
    iv_up_point(&p->M_rem, &p->M_rem);

    iv_clear(&cf); iv_clear(&half); iv_clear(&term);
}

static inline void cheb_poly_clear(cheb_poly_t *p) {
    iv_clear(&p->M_rem);
    for (int m = 0; m <= CHEB_TAYLOR_ORD; m++) {
        for (int k = 0; k < CHEB_MAX_COEFFS; k++) iv_clear(&p->d[m][k]);
    }
}

/* Evaluate precomputed Chebyshev polynomial as jet3 on any x_iv subset [-1, 1] using order-12 midpoint Taylor. */
static inline void jet3_cheb_poly_eval(jet3_t *out, const cheb_poly_t *p, const iv_t *x_iv) {
    iv_require(mpfr_cmp_si(x_iv->lo, -1) >= 0 && mpfr_cmp_si(x_iv->hi, 1) <= 0,
               "jet3_cheb_poly_eval requires x_iv subset [-1, 1]");

    iv_t x_m, delta, two, two_xm, term, cf;
    iv_init(&x_m); iv_init(&delta); iv_init(&two); iv_init(&two_xm); iv_init(&term); iv_init(&cf);
    iv_set_si(&two, 2);

    mpfr_t mid_f, hw_f, d1, d2;
    mpfr_init2(mid_f, IV_PREC); mpfr_init2(hw_f, IV_PREC);
    mpfr_init2(d1, IV_PREC); mpfr_init2(d2, IV_PREC);
    mpfr_add(mid_f, x_iv->lo, x_iv->hi, MPFR_RNDN);
    mpfr_div_ui(mid_f, mid_f, 2, MPFR_RNDN);
    mpfr_set(x_m.lo, mid_f, MPFR_RNDD); mpfr_set(x_m.hi, mid_f, MPFR_RNDU);
    mpfr_sub(d1, x_iv->hi, mid_f, MPFR_RNDU);
    mpfr_sub(d2, mid_f, x_iv->lo, MPFR_RNDU);
    mpfr_max(hw_f, d1, d2, MPFR_RNDU);
    mpfr_set(delta.lo, hw_f, MPFR_RNDD); mpfr_set(delta.hi, hw_f, MPFR_RNDU);
    mpfr_clear(mid_f); mpfr_clear(hw_f); mpfr_clear(d1); mpfr_clear(d2);

    /* Compute T_0(x_m), ..., T_{ncoef-1}(x_m) once at the point x_m */
    iv_t T[CHEB_MAX_COEFFS];
    for (int k = 0; k < p->ncoef; k++) iv_init(&T[k]);
    iv_set_si(&T[0], 1);
    if (p->ncoef >= 2) iv_set(&T[1], &x_m);
    iv_mul(&two_xm, &two, &x_m);
    for (int k = 2; k < p->ncoef; k++) {
        iv_mul(&term, &two_xm, &T[k - 1]);
        iv_sub(&T[k], &term, &T[k - 2]);
    }

    /* Evaluate exact derivatives f^(m)(x_m) for m = 0 .. CHEB_TAYLOR_ORD - 1 */
    iv_t fm[CHEB_TAYLOR_ORD];
    for (int m = 0; m < CHEB_TAYLOR_ORD; m++) {
        iv_init(&fm[m]);
        iv_set_si(&fm[m], 0);
        for (int k = 0; k < p->deg[m]; k++) {
            iv_mul(&term, &p->d[m][k], &T[k]);
            iv_add(&fm[m], &fm[m], &term);
        }
    }

    static const long fact_j[4] = {1, 1, 2, 6};
    if (mpfr_zero_p(delta.hi)) {
        for (int j = 0; j < 4; j++) {
            iv_set_si(&cf, fact_j[j]);
            iv_div(&out->c[j], &fm[j], &cf);
        }
    } else {
        /* Precompute interval powers h^r for r = 0..CHEB_TAYLOR_ORD where h = [-delta, +delta]:
         * even r: [0, delta^r]; odd r: [-delta^r, +delta^r]. */
        iv_t hp[CHEB_TAYLOR_ORD + 1], dp, inv_f, rem;
        for (int r = 0; r <= CHEB_TAYLOR_ORD; r++) iv_init(&hp[r]);
        iv_init(&dp); iv_init(&inv_f); iv_init(&rem);
        iv_set_si(&hp[0], 1);
        iv_set_si(&dp, 1);
        for (int r = 1; r <= CHEB_TAYLOR_ORD; r++) {
            iv_mul(&dp, &dp, &delta);
            iv_up_point(&dp, &dp);
            if (r % 2 == 0) {
                mpfr_set_si(hp[r].lo, 0, MPFR_RNDD);
                mpfr_set(hp[r].hi, dp.hi, MPFR_RNDU);
            } else {
                iv_set_sym(&hp[r], &dp);
            }
        }

        /* For each j = 0..3: f^(j)(x) in sum_{r=0}^{M-1-j} (f^(j+r)(x_m)/r!) h^r + (M_rem / (M-j)!) * sym(delta^(M-j)) */
        for (int j = 0; j < 4; j++) {
            iv_t acc; iv_init(&acc);
            iv_set(&acc, &fm[j]);
            long rfact = 1;
            for (int r = 1; r <= CHEB_TAYLOR_ORD - 1 - j; r++) {
                rfact *= (long)r;
                iv_set_si(&cf, rfact);
                iv_div(&term, &fm[j + r], &cf);
                iv_mul(&term, &term, &hp[r]);
                iv_add(&acc, &acc, &term);
            }
            int rem_r = CHEB_TAYLOR_ORD - j;
            rfact *= (long)rem_r;
            iv_set_si(&cf, rfact);
            iv_div(&rem, &p->M_rem, &cf);
            iv_mul(&rem, &rem, &hp[rem_r]);
            iv_set_sym(&rem, &rem);
            iv_add(&acc, &acc, &rem);
            /* Convert derivative f^(j) to Taylor coeff c[j] = f^(j) / j! */
            iv_set_si(&cf, fact_j[j]);
            iv_div(&out->c[j], &acc, &cf);
            iv_clear(&acc);
        }

        for (int r = 0; r <= CHEB_TAYLOR_ORD; r++) iv_clear(&hp[r]);
        iv_clear(&dp); iv_clear(&inv_f); iv_clear(&rem);
    }

    for (int m = 0; m < CHEB_TAYLOR_ORD; m++) iv_clear(&fm[m]);
    for (int k = 0; k < p->ncoef; k++) iv_clear(&T[k]);
    iv_clear(&x_m); iv_clear(&delta); iv_clear(&two); iv_clear(&two_xm); iv_clear(&term); iv_clear(&cf);
}

/* Convenience wrapper for one-off Chebyshev evaluation (unit tests) */
static inline void jet3_chebyshev_unit(jet3_t *out, const iv_t *x_iv, const iv_t *coef, int ncoef) {
    cheb_poly_t p;
    cheb_poly_init(&p, coef, ncoef);
    jet3_cheb_poly_eval(out, &p, x_iv);
    cheb_poly_clear(&p);
}

/* Midpoint-Taylor-tightened enclosure of (c[0], c[1], c[2]) on [R_lo, R_hi]
 * given point jet3 at midpoint R_m and interval jet3 over [R_lo, R_hi].
 * Valid because for |h| <= delta:
 *   f(R_m+h)    in f(R_m) + c1_m*h + c2_m*h^2 + c3_iv*h^3
 *   f'(R_m+h)   in c1_m + 2*c2_m*h + 3*c3_iv*h^2
 *   f''(R_m+h)  in 2*c2_m + 6*c3_iv*h  => c2(R_m+h) in c2_m + 3*c3_iv*h.
 * Intersects with direct interval bounds to get the tightest rigorous enclosure! */
static inline void jet3_tighten_midpoint(jet3_t *out, const jet3_t *mid_j, const jet3_t *iv_j, const iv_t *half_w) {
    iv_t h, h2, h3, t1, t2, t3, c2, c3, box0, box1, box2;
    iv_init(&h); iv_init(&h2); iv_init(&h3);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_init(&c2); iv_init(&c3);
    iv_init(&box0); iv_init(&box1); iv_init(&box2);
    iv_set_si(&c2, 2); iv_set_si(&c3, 3);

    iv_set_sym(&h, half_w);
    mpfr_set_si(h2.lo, 0, MPFR_RNDD);
    mpfr_mul(h2.hi, half_w->hi, half_w->hi, MPFR_RNDU);
    iv_mul(&h3, &h2, &h);

    /* c0 */
    iv_mul(&t1, &mid_j->c[1], &h);
    iv_mul(&t2, &mid_j->c[2], &h2);
    iv_mul(&t3, &iv_j->c[3], &h3);
    iv_add(&box0, &mid_j->c[0], &t1);
    iv_add(&box0, &box0, &t2);
    iv_add(&box0, &box0, &t3);

    /* c1 */
    iv_mul(&t1, &c2, &mid_j->c[2]); iv_mul(&t1, &t1, &h);
    iv_mul(&t2, &c3, &iv_j->c[3]);  iv_mul(&t2, &t2, &h2);
    iv_add(&box1, &mid_j->c[1], &t1);
    iv_add(&box1, &box1, &t2);

    /* c2 */
    iv_mul(&t1, &c3, &iv_j->c[3]); iv_mul(&t1, &t1, &h);
    iv_add(&box2, &mid_j->c[2], &t1);

    /* Exact intersection with iv_j (fail loud if empty!) */
    mpfr_max(out->c[0].lo, box0.lo, iv_j->c[0].lo, MPFR_RNDD);
    mpfr_min(out->c[0].hi, box0.hi, iv_j->c[0].hi, MPFR_RNDU);
    iv_check(&out->c[0], "jet3_tighten c0 intersection");

    mpfr_max(out->c[1].lo, box1.lo, iv_j->c[1].lo, MPFR_RNDD);
    mpfr_min(out->c[1].hi, box1.hi, iv_j->c[1].hi, MPFR_RNDU);
    iv_check(&out->c[1], "jet3_tighten c1 intersection");

    mpfr_max(out->c[2].lo, box2.lo, iv_j->c[2].lo, MPFR_RNDD);
    mpfr_min(out->c[2].hi, box2.hi, iv_j->c[2].hi, MPFR_RNDU);
    iv_check(&out->c[2], "jet3_tighten c2 intersection");

    iv_set(&out->c[3], &iv_j->c[3]);

    iv_clear(&h); iv_clear(&h2); iv_clear(&h3);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
    iv_clear(&c2); iv_clear(&c3);
    iv_clear(&box0); iv_clear(&box1); iv_clear(&box2);
}

#endif /* G2_MPFR_JET3_H */
