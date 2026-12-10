#ifndef G2_STEP11_UCERT_BASE_MPFR_H
#define G2_STEP11_UCERT_BASE_MPFR_H

/*
 * Step 11 Outward-Rounded MPFR-192 Kernel, Torus, & Hypergeometric Integrals
 * for both M (U2_final) and X = EH_1 x T^3_{1/2} (xu_repaired) at a = 1/300.
 *
 * All cell partitions use exact dyadic/rational endpoints so every integral
 * covers 100% of its continuous domain with zero floating-point gaps.
 * NEVER compile with -ffast-math.
 */

#include "step11_caps_load_mpfr.h"

/* Proved d-dimensional lattice sum over m in Z^dim \ {0} of f(16 pi^2 |m|^2):
 * explicit shell count for 1 <= |m|^2 <= nmax + proved log-concave geometric tail (base_repaired.py:64-72). */
typedef void (*s11_lat_fn)(iv_t *out, const iv_t *k_val, int p_param);

static inline void s11_lat_exp_pow_fn(iv_t *out, const iv_t *k_val, const iv_t *T, int num_pow_half, int div_k) {
    /* (-k * T).exp() * (sqrt(k))^num_pow_half / (k if div_k else 1) */
    iv_t kt, ekt, sqk, pw;
    iv_init(&kt); iv_init(&ekt); iv_init(&sqk); iv_init(&pw);
    iv_mul(&kt, k_val, T); iv_neg(&kt, &kt); iv_exp(&ekt, &kt);
    if (num_pow_half > 0) {
        iv_sqrt(&sqk, k_val);
        iv_pow_ui(&pw, &sqk, (unsigned long)num_pow_half);
        iv_mul(&ekt, &ekt, &pw);
    }
    if (div_k) iv_div(out, &ekt, k_val);
    else iv_set(out, &ekt);
    iv_clear(&kt); iv_clear(&ekt); iv_clear(&sqk); iv_clear(&pw);
}

static inline void s11_lat_sum(
    iv_t *out, const s11_ctx_t *ctx, int dim, const iv_t *T,
    int powr, int nmax, int num_pow_half, int div_k
) {
    iv_require(dim >= 1 && dim <= 7 && nmax >= 10 && nmax <= 200, "s11_lat_sum params");
    long *r1 = (long *)calloc((size_t)(nmax + 1), sizeof(long));
    long *p  = (long *)calloc((size_t)(nmax + 1), sizeof(long));
    long *np = (long *)calloc((size_t)(nmax + 1), sizeof(long));
    iv_require(r1 && p && np, "s11_lat_sum calloc");
    for (int n = 0; n * n <= nmax; n++) r1[n * n] = (n == 0) ? 1L : 2L;
    p[0] = 1L;
    for (int d = 0; d < dim; d++) {
        memset(np, 0, (size_t)(nmax + 1) * sizeof(long));
        for (int m = 0; m <= nmax; m++) {
            long acc = 0;
            for (int k = 0; k <= m; k++) {
                if (r1[k]) acc += p[m - k] * r1[k];
            }
            np[m] = acc;
        }
        memcpy(p, np, (size_t)(nmax + 1) * sizeof(long));
    }

    iv_t c16pi2, acc, kval, fval, cm, t1, t2, r, one, lim;
    iv_init(&c16pi2); iv_init(&acc); iv_init(&kval); iv_init(&fval); iv_init(&cm);
    iv_init(&t1); iv_init(&t2); iv_init(&r); iv_init(&one); iv_init(&lim);
    iv_sqr(&c16pi2, &ctx->pi_iv);
    iv_set_si(&one, 16); iv_mul(&c16pi2, &one, &c16pi2);
    iv_set_si(&one, 1);
    iv_set_si(&acc, 0);

    for (int m = 1; m <= nmax; m++) {
        if (p[m] > 0) {
            iv_set_si(&cm, m);
            iv_mul(&kval, &c16pi2, &cm);
            s11_lat_exp_pow_fn(&fval, &kval, T, num_pow_half, div_k);
            iv_set_si(&cm, p[m]);
            iv_mul(&fval, &cm, &fval);
            iv_add(&acc, &acc, &fval);
        }
    }
    free(r1); free(p); free(np);

    /* Geometric tail t(N) = (2*sqrt(N)+1)^dim * exp(-16*pi^2*N*T) * (16*pi^2*N)^powr */
    iv_t tn[2]; iv_init(&tn[0]); iv_init(&tn[1]);
    for (int j = 0; j < 2; j++) {
        int N = nmax + 1 + j;
        iv_t vN, sqN, two;
        iv_init(&vN); iv_init(&sqN); iv_init(&two);
        iv_set_si(&vN, N); iv_set_si(&two, 2);
        iv_sqrt(&sqN, &vN); iv_mul(&sqN, &two, &sqN); iv_add(&sqN, &sqN, &one);
        iv_pow_ui(&sqN, &sqN, (unsigned long)dim);
        iv_mul(&kval, &c16pi2, &vN);
        iv_mul(&fval, &kval, T); iv_neg(&fval, &fval); iv_exp(&fval, &fval);
        iv_mul(&tn[j], &sqN, &fval);
        if (powr > 0) {
            iv_pow_ui(&fval, &kval, (unsigned long)powr);
            iv_mul(&tn[j], &tn[j], &fval);
        } else if (powr < 0) {
            iv_pow_ui(&fval, &kval, (unsigned long)(-powr));
            iv_div(&tn[j], &tn[j], &fval);
        }
        iv_clear(&vN); iv_clear(&sqN); iv_clear(&two);
    }
    iv_div(&r, &tn[1], &tn[0]);
    iv_set_str(&lim, "0.9");
    iv_require(mpfr_less_p(r.hi, lim.lo), "s11_lat_sum tail ratio < 0.9");
    iv_sub(&t1, &one, &r);
    iv_div(&t2, &tn[1], &t1);
    iv_add(&acc, &acc, &tn[0]);
    iv_add(&acc, &acc, &t2);
    iv_up_point(out, &acc);

    iv_clear(&tn[0]); iv_clear(&tn[1]);
    iv_clear(&c16pi2); iv_clear(&acc); iv_clear(&kval); iv_clear(&fval); iv_clear(&cm);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&r); iv_clear(&one); iv_clear(&lim);
}

/* Orbit means fs4(d, R, t) of r^-10, r^-12, r^-14, r^-16 over S^3 in positive form */
static inline void s11_fs4(iv_t out[4], const iv_t *d, const iv_t *R, const iv_t *t) {
    iv_t d2, R2, t2, A, A2, A4, B2, B4, diff, s2, s, s7, s9, s11, s13;
    iv_t two, three, four, five, eight, c12, c20, u, v;
    iv_init(&d2); iv_init(&R2); iv_init(&t2); iv_init(&A); iv_init(&A2); iv_init(&A4);
    iv_init(&B2); iv_init(&B4); iv_init(&diff); iv_init(&s2); iv_init(&s);
    iv_init(&s7); iv_init(&s9); iv_init(&s11); iv_init(&s13);
    iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&five); iv_init(&eight);
    iv_init(&c12); iv_init(&c20); iv_init(&u); iv_init(&v);

    iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4); iv_set_si(&five, 5);
    iv_set_si(&eight, 8); iv_set_si(&c12, 12); iv_set_si(&c20, 20);

    iv_sqr(&d2, d); iv_sqr(&R2, R); iv_sqr(&t2, t);
    iv_add(&u, &d2, &R2);
    iv_add(&A, &u, &t2);
    iv_sqr(&A2, &A); iv_sqr(&A4, &A2);
    iv_mul(&B2, &four, &d2); iv_mul(&B2, &B2, &R2); iv_sqr(&B4, &B2);

    iv_sub(&diff, &d2, &R2); iv_sqr(&diff, &diff);
    iv_mul(&v, &two, &u); iv_add(&v, &v, &t2); iv_mul(&v, &t2, &v);
    iv_add(&s2, &diff, &v);
    iv_sqrt(&s, &s2);
    iv_pow_ui(&u, &s2, 3); iv_mul(&s7, &s, &u);
    iv_mul(&s9, &s7, &s2); iv_mul(&s11, &s9, &s2); iv_mul(&s13, &s11, &s2);

    /* out[0] = (4*A^2 + B2) / (4*s7) */
    iv_mul(&u, &four, &A2); iv_add(&u, &u, &B2);
    iv_mul(&v, &four, &s7); iv_div(&out[0], &u, &v);

    /* out[1] = A*(4*A^2 + 3*B2) / (4*s9) */
    iv_mul(&u, &four, &A2); iv_mul(&v, &three, &B2); iv_add(&u, &u, &v); iv_mul(&u, &A, &u);
    iv_mul(&v, &four, &s9); iv_div(&out[1], &u, &v);

    /* out[2] = (8*A^4 + 12*A^2*B2 + B4) / (8*s11) */
    iv_mul(&u, &eight, &A4);
    iv_mul(&v, &c12, &A2); iv_mul(&v, &v, &B2); iv_add(&u, &u, &v); iv_add(&u, &u, &B4);
    iv_mul(&v, &eight, &s11); iv_div(&out[2], &u, &v);

    /* out[3] = A*(8*A^4 + 20*A^2*B2 + 5*B4) / (8*s13) */
    iv_mul(&u, &eight, &A4);
    iv_mul(&v, &c20, &A2); iv_mul(&v, &v, &B2); iv_add(&u, &u, &v);
    iv_mul(&v, &five, &B4); iv_add(&u, &u, &v); iv_mul(&u, &A, &u);
    iv_mul(&v, &eight, &s13); iv_div(&out[3], &u, &v);

    iv_clear(&d2); iv_clear(&R2); iv_clear(&t2); iv_clear(&A); iv_clear(&A2); iv_clear(&A4);
    iv_clear(&B2); iv_clear(&B4); iv_clear(&diff); iv_clear(&s2); iv_clear(&s);
    iv_clear(&s7); iv_clear(&s9); iv_clear(&s11); iv_clear(&s13);
    iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&five); iv_clear(&eight);
    iv_clear(&c12); iv_clear(&c20); iv_clear(&u); iv_clear(&v);
}

/* Build strictly increasing exact point grid te[0..n]: te[0]=0, te[i+1]=d*c0*r^i, r=(tmax/c0)^(1/(n-1)) */
static inline void s11_build_tgrid(iv_t *te, const iv_t *d, int n, const char *c0_str, const char *tmax_str) {
    iv_require(n >= 2, "s11_build_tgrid n >= 2");
    iv_t c0, tmax, ratio, r, cur;
    iv_init(&c0); iv_init(&tmax); iv_init(&ratio); iv_init(&r); iv_init(&cur);
    iv_set_str(&c0, c0_str);
    iv_set_str(&tmax, tmax_str);
    iv_div(&ratio, &tmax, &c0);
    iv_pow_frac_si(&r, &ratio, 1, n - 1);
    iv_up_point(&r, &r);
    iv_set_si(&te[0], 0);
    iv_mul(&cur, d, &c0);
    iv_up_point(&te[1], &cur);
    for (int i = 1; i < n; i++) {
        iv_mul(&cur, &te[i], &r);
        iv_up_point(&te[i + 1], &cur);
        iv_require(mpfr_less_p(te[i].hi, te[i + 1].lo), "tgrid strictly increasing");
    }
    iv_clear(&c0); iv_clear(&tmax); iv_clear(&ratio); iv_clear(&r); iv_clear(&cur);
}

/* Piecewise-linear radial cutoff profile on [r1, r2] (in bolt units), nr=14, np_=40 (68 cells) */
#define S11_PROF_NCELLS 68
typedef struct {
    iv_t h, c;
    mpq_t p_q[S11_PROF_NCELLS], q_q[S11_PROF_NCELLS];
    iv_t p_iv[S11_PROF_NCELLS], q_iv[S11_PROF_NCELLS], w_max[S11_PROF_NCELLS];
    int in_ramp[S11_PROF_NCELLS];
} s11_prof_t;

static inline void s11_prof_init(s11_prof_t *pr, const s11_ctx_t *ctx, long r1_si, long r2_si) {
    const int nr = 14, np_ = 40;
    iv_init(&pr->h); iv_init(&pr->c);
    mpq_t r1, r2, hq, e[S11_PROF_NCELLS + 1], step, tmp, w_p, w_q, w_min, w_mx, q1;
    mpq_init(r1); mpq_init(r2); mpq_init(hq); mpq_init(step); mpq_init(tmp);
    mpq_init(w_p); mpq_init(w_q); mpq_init(w_min); mpq_init(w_mx); mpq_init(q1);
    for (int i = 0; i <= S11_PROF_NCELLS; i++) mpq_init(e[i]);
    mpq_set_si(r1, r1_si, 1); mpq_set_si(r2, r2_si, 1); mpq_set_si(q1, 1, 1);
    mpq_sub(hq, r2, r1);
    mpq_set_si(tmp, 3, 25); /* ramp = 0.12 = 3/25 */
    mpq_mul(hq, hq, tmp);
    iv_set_q(&pr->h, hq);

    /* Segment 1: [r1, r1+h] in nr=14 steps */
    mpq_set_si(tmp, nr, 1); mpq_div(step, hq, tmp);
    for (int i = 0; i <= nr; i++) {
        mpq_set_si(tmp, i, 1); mpq_mul(tmp, tmp, step); mpq_add(e[i], r1, tmp);
    }
    /* Segment 2: [r1+h, r2-h] in np_=40 steps */
    mpq_sub(step, r2, r1); mpq_sub(step, step, hq); mpq_sub(step, step, hq);
    mpq_set_si(tmp, np_, 1); mpq_div(step, step, tmp);
    for (int i = 1; i <= np_; i++) {
        mpq_set_si(tmp, i, 1); mpq_mul(tmp, tmp, step); mpq_add(e[nr + i], e[nr], tmp);
    }
    /* Segment 3: [r2-h, r2] in nr=14 steps */
    mpq_set_si(tmp, nr, 1); mpq_div(step, hq, tmp);
    for (int i = 1; i <= nr; i++) {
        mpq_set_si(tmp, i, 1); mpq_mul(tmp, tmp, step); mpq_add(e[nr + np_ + i], e[nr + np_], tmp);
    }
    iv_require(mpq_equal(e[S11_PROF_NCELLS], r2), "profile end == r2");

    iv_t lo_acc, term, p2, q2, one, two, w_iv;
    iv_init(&lo_acc); iv_init(&term); iv_init(&p2); iv_init(&q2);
    iv_init(&one); iv_init(&two); iv_init(&w_iv);
    iv_set_si(&lo_acc, 0); iv_set_si(&one, 1); iv_set_si(&two, 2);

    for (int idx = 0; idx < S11_PROF_NCELLS; idx++) {
        mpq_init(pr->p_q[idx]); mpq_init(pr->q_q[idx]);
        mpq_set(pr->p_q[idx], e[idx]); mpq_set(pr->q_q[idx], e[idx + 1]);
        iv_init(&pr->p_iv[idx]); iv_init(&pr->q_iv[idx]); iv_init(&pr->w_max[idx]);
        iv_set_q(&pr->p_iv[idx], pr->p_q[idx]);
        iv_set_q(&pr->q_iv[idx], pr->q_q[idx]);
        pr->in_ramp[idx] = (idx < nr || idx >= nr + np_) ? 1 : 0;

        /* Exact rational w(x) = min(1, max(0, min((x - r1)/h, (r2 - x)/h))) */
        mpq_sub(w_p, pr->p_q[idx], r1); mpq_div(w_p, w_p, hq);
        mpq_sub(tmp, r2, pr->p_q[idx]); mpq_div(tmp, tmp, hq);
        if (mpq_cmp(tmp, w_p) < 0) mpq_set(w_p, tmp);
        if (mpq_cmp_si(w_p, 0, 1) < 0) mpq_set_si(w_p, 0, 1);
        if (mpq_cmp(w_p, q1) > 0) mpq_set(w_p, q1);

        mpq_sub(w_q, pr->q_q[idx], r1); mpq_div(w_q, w_q, hq);
        mpq_sub(tmp, r2, pr->q_q[idx]); mpq_div(tmp, tmp, hq);
        if (mpq_cmp(tmp, w_q) < 0) mpq_set(w_q, tmp);
        if (mpq_cmp_si(w_q, 0, 1) < 0) mpq_set_si(w_q, 0, 1);
        if (mpq_cmp(w_q, q1) > 0) mpq_set(w_q, q1);

        mpq_set(w_min, (mpq_cmp(w_p, w_q) < 0) ? w_p : w_q);
        mpq_set(w_mx,  (mpq_cmp(w_p, w_q) > 0) ? w_p : w_q);
        iv_set_q(&pr->w_max[idx], w_mx);
        iv_up_point(&pr->w_max[idx], &pr->w_max[idx]);

        iv_set_q(&w_iv, w_min);
        iv_sqr(&p2, &pr->p_iv[idx]); iv_div(&p2, &one, &p2);
        iv_sqr(&q2, &pr->q_iv[idx]); iv_div(&q2, &one, &q2);
        iv_sub(&term, &p2, &q2);
        iv_div(&term, &term, &two);
        iv_mul(&term, &w_iv, &term);
        iv_add(&lo_acc, &lo_acc, &term);
    }
    iv_require(mpfr_sgn(lo_acc.lo) > 0, "profile lo_acc > 0");
    /* c = a^2 / [lo_acc.lo, lo_acc.lo] */
    mpfr_set(lo_acc.hi, lo_acc.lo, MPFR_RNDU);
    iv_sqr(&term, &ctx->a);
    iv_div(&pr->c, &term, &lo_acc);
    iv_up_point(&pr->c, &pr->c);

    iv_clear(&lo_acc); iv_clear(&term); iv_clear(&p2); iv_clear(&q2);
    iv_clear(&one); iv_clear(&two); iv_clear(&w_iv);
    for (int i = 0; i <= S11_PROF_NCELLS; i++) mpq_clear(e[i]);
    mpq_clear(r1); mpq_clear(r2); mpq_clear(hq); mpq_clear(step); mpq_clear(tmp);
    mpq_clear(w_p); mpq_clear(w_q); mpq_clear(w_min); mpq_clear(w_mx); mpq_clear(q1);
}

static inline void s11_prof_clear(s11_prof_t *pr) {
    iv_clear(&pr->h); iv_clear(&pr->c);
    for (int idx = 0; idx < S11_PROF_NCELLS; idx++) {
        mpq_clear(pr->p_q[idx]); mpq_clear(pr->q_q[idx]);
        iv_clear(&pr->p_iv[idx]); iv_clear(&pr->q_iv[idx]); iv_clear(&pr->w_max[idx]);
    }
}

/* Step 11 precomputed torus/core integral bundle */
typedef struct {
    iv_t M1;
    iv_t tor_200, tor_225, tor_250, tor_300;
    iv_t T1_01, T1_0125, mass, gmass;
    iv_t EH_01, EH_0125;
    iv_t rest_M_c0, rest_M_c1;
    iv_t rest_X0, rest_X1, rest_X2;
    iv_t zX0, zX1, zX2;
    iv_t core_rem_X, core_rem_M_per_core;
    iv_t CR_bessel;
} s11_ucert_t;

/* 1D heat kernel theta_s(x) on R / (1/2 Z) for x in [0, 1/4] */
static inline void s11_th1(iv_t *out, const s11_ctx_t *ctx, const iv_t *s, const iv_t *x) {
    iv_t lim, acc, term, n_iv, half, two, four, four_pi, t1, t2, rem;
    iv_init(&lim); iv_init(&acc); iv_init(&term); iv_init(&n_iv); iv_init(&half);
    iv_init(&two); iv_init(&four); iv_init(&four_pi); iv_init(&t1); iv_init(&t2); iv_init(&rem);
    iv_set_str(&lim, "0.03");
    iv_set_frac_si(&half, 1, 2); iv_set_si(&two, 2); iv_set_si(&four, 4);
    iv_mul(&four_pi, &four, &ctx->pi_iv);

    if (mpfr_less_p(s->hi, lim.lo)) {
        iv_set_si(&acc, 0);
        iv_mul(&t2, &four, s);
        for (int n = -7; n <= 7; n++) {
            iv_set_si(&n_iv, n); iv_mul(&t1, &n_iv, &half);
            iv_sub(&t1, x, &t1); iv_sqr(&t1, &t1);
            iv_div(&t1, &t1, &t2); iv_neg(&t1, &t1); iv_exp(&term, &t1);
            iv_add(&acc, &acc, &term);
        }
        iv_mul(&t1, &four_pi, s); iv_sqrt(&t1, &t1);
        iv_div(&acc, &acc, &t1);
        /* Tail |n| >= 8: > 0 for lower bound, < 10^-45 for upper bound */
        mpfr_set_si(rem.lo, 0, MPFR_RNDD);
        mpfr_set_str(rem.hi, "1e-40", 10, MPFR_RNDU);
        iv_add(out, &acc, &rem);
    } else {
        iv_set_si(&acc, 0);
        for (int n = 1; n <= 15; n++) {
            iv_set_si(&n_iv, n);
            iv_mul(&t1, &four_pi, &n_iv);
            iv_sqr(&t2, &t1); iv_mul(&t2, &t2, s); iv_neg(&t2, &t2); iv_exp(&t2, &t2);
            iv_mul(&t1, &t1, x); s11_cos(&term, &t1);
            iv_mul(&term, &t2, &term);
            iv_add(&acc, &acc, &term);
        }
        iv_mul(&acc, &four, &acc);
        iv_add(&acc, &two, &acc);
        mpfr_set_str(rem.lo, "-1e-35", 10, MPFR_RNDD);
        mpfr_set_str(rem.hi, "1e-35", 10, MPFR_RNDU);
        iv_add(out, &acc, &rem);
    }
    iv_clear(&lim); iv_clear(&acc); iv_clear(&term); iv_clear(&n_iv); iv_clear(&half);
    iv_clear(&two); iv_clear(&four); iv_clear(&four_pi); iv_clear(&t1); iv_clear(&t2); iv_clear(&rem);
}

/* Certified upper bound of ||P_s - 8||_{L^1(T)} on NG=40^3 octant cells */
static inline void s11_mrel(iv_t *out, const s11_ctx_t *ctx, const iv_t *s) {
    const int NG = 40;
    iv_t p[40], x, tot, q, v, one, two, eight, mult, ng3;
    for (int i = 0; i < NG; i++) iv_init(&p[i]);
    iv_init(&x); iv_init(&tot); iv_init(&q); iv_init(&v);
    iv_init(&one); iv_init(&two); iv_init(&eight); iv_init(&mult); iv_init(&ng3);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&eight, 8);
    iv_set_si(&ng3, NG * NG * NG);

    for (int i = 0; i < NG; i++) {
        iv_set_frac_si(&x, i + 1, 4 * NG);
        s11_th1(&v, ctx, s, &x);
        /* Point lower bound >= 0 of theta_s at far corner */
        if (mpfr_sgn(v.lo) <= 0) {
            iv_set_si(&p[i], 0);
        } else {
            mpfr_set(p[i].lo, v.lo, MPFR_RNDD);
            mpfr_set(p[i].hi, v.lo, MPFR_RNDU);
        }
    }
    iv_set_si(&tot, 0);
    for (int i = 0; i < NG; i++) {
        for (int j = i; j < NG; j++) {
            iv_mul(&q, &p[i], &p[j]);
            for (int k = j; k < NG; k++) {
                iv_mul(&v, &q, &p[k]);
                iv_div(&v, &v, &eight);
                iv_sub(&v, &one, &v);
                if (mpfr_sgn(v.hi) > 0) {
                    iv_up_point(&v, &v);
                    long m = (i == j && j == k) ? 1L : ((i == j || j == k) ? 3L : 6L);
                    iv_set_si(&mult, m);
                    iv_mul(&v, &mult, &v);
                    iv_add(&tot, &tot, &v);
                }
            }
        }
    }
    iv_mul(&tot, &two, &tot);
    iv_div(&tot, &tot, &ng3);
    iv_min(out, &two, &tot);
    iv_up_point(out, out);

    for (int i = 0; i < NG; i++) iv_clear(&p[i]);
    iv_clear(&x); iv_clear(&tot); iv_clear(&q); iv_clear(&v);
    iv_clear(&one); iv_clear(&two); iv_clear(&eight); iv_clear(&mult); iv_clear(&ng3);
}

static inline void s11_T1_core(
    iv_t *tot_out, iv_t *mass_out, iv_t *gm_out,
    const s11_ctx_t *ctx, const char *d_str, int nt
) {
    s11_prof_t pr;
    s11_prof_init(&pr, ctx, 2, 5);
    iv_t d, *te = (iv_t *)calloc((size_t)(nt + 1), sizeof(iv_t));
    iv_require(te != NULL, "calloc te");
    iv_init(&d); iv_set_str(&d, d_str);
    for (int i = 0; i <= nt; i++) iv_init(&te[i]);
    s11_build_tgrid(te, &d, nt, "0.04", "40");

    iv_t tot, mass, gm, R, vR, lap, th1, a4, pi2_2, f3_4pi, S6_5, two, three, four, five;
    iv_t p4, q4, ap, aq, t1, t2, t0_3, t1_3, fs[4], T;
    iv_init(&tot); iv_init(&mass); iv_init(&gm); iv_init(&R); iv_init(&vR);
    iv_init(&lap); iv_init(&th1); iv_init(&a4); iv_init(&pi2_2); iv_init(&f3_4pi);
    iv_init(&S6_5); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&five);
    iv_init(&p4); iv_init(&q4); iv_init(&ap); iv_init(&aq); iv_init(&t1); iv_init(&t2);
    iv_init(&t0_3); iv_init(&t1_3); iv_init(&T);
    for (int k = 0; k < 4; k++) iv_init(&fs[k]);

    iv_set_si(&tot, 0); iv_set_si(&mass, 0); iv_set_si(&gm, 0);
    iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4); iv_set_si(&five, 5);
    iv_pow_ui(&a4, &ctx->a, 4);
    iv_sqr(&pi2_2, &ctx->pi_iv); iv_div(&pi2_2, &pi2_2, &two); /* 2*pi^2/4 = pi^2/2 */
    iv_mul(&f3_4pi, &four, &ctx->pi_iv); iv_div(&f3_4pi, &f3_4pi, &three);
    iv_mul(&S6_5, &five, &ctx->S6);
    iv_set(&T, &te[nt]);

    for (int idx = 0; idx < S11_PROF_NCELLS; idx++) {
        iv_mul(&ap, &ctx->a, &pr.p_iv[idx]);
        iv_mul(&aq, &ctx->a, &pr.q_iv[idx]);
        s11_iv_from_d_interval(&R, &ap, &aq);
        iv_pow_ui(&p4, &pr.p_iv[idx], 4);
        iv_pow_ui(&q4, &pr.q_iv[idx], 4);
        iv_sub(&vR, &q4, &p4); iv_mul(&vR, &vR, &a4); iv_mul(&vR, &vR, &pi2_2);

        iv_pow_ui(&t1, &ap, 3);
        if (pr.in_ramp[idx]) {
            iv_mul(&t2, &pr.h, &ctx->a); iv_mul(&t2, &t2, &t1);
            iv_div(&lap, &pr.c, &t2);
        } else {
            iv_set_si(&lap, 0);
        }
        iv_mul(&th1, &pr.c, &pr.w_max[idx]);
        iv_div(&th1, &th1, &t1);

        iv_mul(&t1, &vR, &lap); iv_add(&mass, &mass, &t1);
        iv_mul(&t1, &two, &th1); iv_mul(&t1, &vR, &t1); iv_add(&gm, &gm, &t1);

        for (int i = 0; i < nt; i++) {
            s11_fs4(fs, &d, &R, &te[i]);
            iv_pow_ui(&t0_3, &te[i], 3); iv_pow_ui(&t1_3, &te[i + 1], 3);
            iv_sub(&t1, &t1_3, &t0_3); iv_mul(&t1, &t1, &f3_4pi); iv_mul(&t1, &t1, &vR);

            iv_sqrt(&t2, &fs[0]); iv_div(&t2, &t2, &S6_5); iv_mul(&t2, &lap, &t2);
            iv_sqrt(&p4, &fs[1]); iv_div(&p4, &p4, &ctx->S6);
            iv_mul(&p4, &two, &p4); iv_mul(&p4, &th1, &p4);
            iv_add(&t2, &t2, &p4);
            iv_mul(&t1, &t1, &t2);
            iv_add(&tot, &tot, &t1);
        }
        /* Tail t >= T */
        iv_sub(&t1, &T, &aq);
        iv_require(mpfr_sgn(t1.lo) > 0, "T1_core tail T > a*q");
        iv_sqr(&t2, &t1); iv_mul(&t2, &two, &t2); iv_mul(&t2, &S6_5, &t2);
        iv_mul(&p4, &four, &ctx->pi_iv); iv_div(&t2, &p4, &t2); iv_mul(&t2, &lap, &t2);

        iv_pow_ui(&q4, &t1, 3); iv_mul(&q4, &three, &q4); iv_mul(&q4, &ctx->S6, &q4);
        iv_div(&q4, &p4, &q4); iv_mul(&q4, &two, &q4); iv_mul(&q4, &th1, &q4);
        iv_add(&t2, &t2, &q4); iv_mul(&t2, &vR, &t2);
        iv_add(&tot, &tot, &t2);
    }

    iv_up_point(tot_out, &tot);
    iv_up_point(mass_out, &mass);
    iv_up_point(gm_out, &gm);

    for (int k = 0; k < 4; k++) iv_clear(&fs[k]);
    iv_clear(&tot); iv_clear(&mass); iv_clear(&gm); iv_clear(&R); iv_clear(&vR);
    iv_clear(&lap); iv_clear(&th1); iv_clear(&a4); iv_clear(&pi2_2); iv_clear(&f3_4pi);
    iv_clear(&S6_5); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&five);
    iv_clear(&p4); iv_clear(&q4); iv_clear(&ap); iv_clear(&aq); iv_clear(&t1); iv_clear(&t2);
    iv_clear(&t0_3); iv_clear(&t1_3); iv_clear(&T);
    for (int i = 0; i <= nt; i++) iv_clear(&te[i]);
    free(te); iv_clear(&d);
    s11_prof_clear(&pr);
}


#endif /* G2_STEP11_UCERT_BASE_MPFR_H */
