#ifndef G2_STEP11_U2_HELPERS_MPFR_H
#define G2_STEP11_U2_HELPERS_MPFR_H

/*
 * Step 11 Outward-Rounded MPFR-192 Hypergeometric, Barrier, and Surface Helpers
 * shared by U2_final (on M) and xu_repaired (on X = EH_1 x T^3_{1/2}) at a = 1/300.
 *
 * NEVER compile with -ffast-math.
 */

#include "step11_ucert_all_mpfr.h"

/* Gaussian hypergeometric 2F1(a_, b_; c; x) for 0 < x < 1 (here x <= 1/81) */
static inline void s11_F_hyp(iv_t *out, const iv_t *a_, const iv_t *b_, const iv_t *c, const iv_t *x) {
    iv_t t, s, an, bn, cn, n1, num, den, eps, one, two, rem;
    iv_init(&t); iv_init(&s); iv_init(&an); iv_init(&bn); iv_init(&cn); iv_init(&n1);
    iv_init(&num); iv_init(&den); iv_init(&eps); iv_init(&one); iv_init(&two); iv_init(&rem);
    iv_set_si(&t, 1); iv_set_si(&s, 1); iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_set_str(&eps, "1e-35");
    iv_require_lt_exact(x, "1/2", "s11_F_hyp x < 1/2");
    iv_require(mpfr_sgn(c->lo) > 0, "s11_F_hyp c > 0");
    /* Verify 0 < (m+a)(m+b)/((m+c)(m+1)) <= 1 for all m >= 18 via a+18>0, b+18>0, a+b<=c+1, a*b<=c */
    {
        iv_t c18, a18, b18, ab_s, ab_p, cp1;
        iv_init(&c18); iv_init(&a18); iv_init(&b18); iv_init(&ab_s); iv_init(&ab_p); iv_init(&cp1);
        iv_set_si(&c18, 18); iv_add(&a18, a_, &c18); iv_add(&b18, b_, &c18);
        iv_add(&ab_s, a_, b_); iv_add(&cp1, c, &one); iv_mul(&ab_p, a_, b_);
        iv_require(mpfr_sgn(a18.lo) > 0 && mpfr_sgn(b18.lo) > 0
                   && mpfr_lessequal_p(ab_s.hi, cp1.lo) && mpfr_lessequal_p(ab_p.hi, c->lo),
                   "s11_F_hyp tail ratio in (0, x] for all m >= 18");
        iv_clear(&c18); iv_clear(&a18); iv_clear(&b18); iv_clear(&ab_s); iv_clear(&ab_p); iv_clear(&cp1);
    }

    for (int n = 0; n < 200; n++) {
        iv_set_si(&n1, n);
        iv_add(&an, a_, &n1); iv_add(&bn, b_, &n1); iv_add(&cn, c, &n1);
        iv_set_si(&n1, n + 1);
        iv_mul(&num, &an, &bn); iv_mul(&num, &num, x);
        iv_mul(&den, &cn, &n1);
        iv_div(&num, &num, &den);
        iv_mul(&t, &t, &num);
        iv_add(&s, &s, &t);
        iv_abs(&rem, &t);
        if (n >= 18 && mpfr_lessequal_p(rem.hi, eps.lo)) break;
        iv_require(n < 199, "s11_F_hyp convergence");
    }
    /* Geometric remainder |sum_{m > n} t_m| <= 2 * |t| * x / (1 - x) */
    iv_sub(&den, &one, x);
    iv_mul(&num, &two, &rem); iv_mul(&num, &num, x); iv_div(&num, &num, &den);
    iv_neg(&an, &num);
    mpfr_set(rem.lo, an.lo, MPFR_RNDD);
    mpfr_set(rem.hi, num.hi, MPFR_RNDU);
    iv_add(out, &s, &rem);

    iv_clear(&t); iv_clear(&s); iv_clear(&an); iv_clear(&bn); iv_clear(&cn); iv_clear(&n1);
    iv_clear(&num); iv_clear(&den); iv_clear(&eps); iv_clear(&one); iv_clear(&two); iv_clear(&rem);
}

static inline void s11_pF_qF(iv_t *p_out, iv_t *q_out, const s11_ctx_t *ctx, const iv_t *R) {
    iv_t s17, hA, hB, half, three2, four, one, x, y, f1, f2;
    iv_init(&s17); iv_init(&hA); iv_init(&hB); iv_init(&half); iv_init(&three2);
    iv_init(&four); iv_init(&one); iv_init(&x); iv_init(&y); iv_init(&f1); iv_init(&f2);
    iv_set_si(&one, 1); iv_set_si(&four, 4);
    iv_set_frac_si(&half, 1, 2); iv_set_frac_si(&three2, 3, 2);
    iv_set_si(&s17, 17); iv_sqrt(&s17, &s17);
    iv_add(&hA, &one, &s17); iv_div(&hA, &hA, &four);
    iv_sub(&hB, &one, &s17); iv_div(&hB, &hB, &four);

    iv_div(&y, &ctx->a, R); iv_sqr(&y, &y); iv_sqr(&x, &y);
    s11_F_hyp(&f1, &hA, &hB, &half, &x);
    iv_set(p_out, &f1);
    iv_add(&hA, &hA, &half); iv_add(&hB, &hB, &half);
    s11_F_hyp(&f2, &hA, &hB, &three2, &x);
    iv_mul(q_out, &y, &f2);

    iv_clear(&s17); iv_clear(&hA); iv_clear(&hB); iv_clear(&half); iv_clear(&three2);
    iv_clear(&four); iv_clear(&one); iv_clear(&x); iv_clear(&y); iv_clear(&f1); iv_clear(&f2);
}

static inline void s11_ratio_po(iv_t *out, const s11_ctx_t *ctx, const iv_t *Ri, const iv_t *Rs, const iv_t *Ro) {
    iv_t pi_, qi_, ps, qs, po, qo, num, den, t1, t2;
    iv_init(&pi_); iv_init(&qi_); iv_init(&ps); iv_init(&qs); iv_init(&po); iv_init(&qo);
    iv_init(&num); iv_init(&den); iv_init(&t1); iv_init(&t2);
    s11_pF_qF(&pi_, &qi_, ctx, Ri);
    s11_pF_qF(&ps,  &qs,  ctx, Rs);
    s11_pF_qF(&po,  &qo,  ctx, Ro);
    iv_mul(&t1, &ps, &qi_); iv_mul(&t2, &qs, &pi_); iv_sub(&num, &t1, &t2);
    iv_mul(&t1, &po, &qi_); iv_mul(&t2, &qo, &pi_); iv_sub(&den, &t1, &t2);
    iv_div(out, &num, &den);
    iv_up_point(out, out);
    iv_clear(&pi_); iv_clear(&qi_); iv_clear(&ps); iv_clear(&qs); iv_clear(&po); iv_clear(&qo);
    iv_clear(&num); iv_clear(&den); iv_clear(&t1); iv_clear(&t2);
}

/* Poisson factor c_1 on [Ri, Ro] = [0.01, 0.05] at Rs = 0.04 */
static inline void s11_c1_of(iv_t *out, const s11_ctx_t *ctx, const iv_t *Ri, const iv_t *Rs, const iv_t *Ro) {
    static const char *rms_radii[7] = {"0.013", "0.014", "0.015", "0.016", "0.017", "0.018", "0.02"};
    iv_t z, c0, xs, Fs, be, one, two, four, eight, c16, pi2, a2, t1, t2, t3;
    iv_init(&z); iv_init(&c0); iv_init(&xs); iv_init(&Fs); iv_init(&be);
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&eight); iv_init(&c16);
    iv_init(&pi2); iv_init(&a2); iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4); iv_set_si(&eight, 8); iv_set_si(&c16, 16);
    iv_set_str(&c0, "2.06"); iv_set_str(&be, "2.2");
    iv_sqr(&pi2, &ctx->pi_iv); iv_sqr(&a2, &ctx->a);

    s11_eh_x(&z, ctx, Ri);
    iv_sub(&t1, &one, &z); iv_div(&t1, &two, &t1);
    iv_div(&t2, &one, &z);
    iv_require(mpfr_less_p(t1.hi, c0.lo) && mpfr_less_p(c0.hi, t2.lo), "c1_of: 2/(1-z) < c0 < 1/z");
    s11_eh_x(&xs, ctx, Rs);
    iv_sub(&Fs, &one, &xs);

    /* Subsolution check on 800 contiguous subintervals of [Ri, Ro] for l = 1, 2 */
    for (int l = 1; l <= 2; l++) {
        long res = (l == 1) ? 16L : 8L;
        long n_l = 2L * l - 4L;
        long nn = n_l * (n_l - 2L);
        for (int i = 0; i < 800; i++) {
            iv_t R_lo, R_hi, R_iv, x, v;
            iv_init(&R_lo); iv_init(&R_hi); iv_init(&R_iv); iv_init(&x); iv_init(&v);
            iv_sub(&t1, Ro, Ri);
            iv_set_frac_si(&t2, i, 800); iv_mul(&R_lo, &t1, &t2); iv_add(&R_lo, Ri, &R_lo);
            iv_set_frac_si(&t2, i + 1, 800); iv_mul(&R_hi, &t1, &t2); iv_add(&R_hi, Ri, &R_hi);
            s11_iv_from_d_interval(&R_iv, &R_lo, &R_hi);
            s11_eh_x(&x, ctx, &R_iv);
            /* v = x*res + be*x*(8 - 16*l - x*nn + 16*x) < 0 */
            iv_set_si(&t1, 16L - nn); iv_mul(&t1, &t1, &x);
            iv_set_si(&t2, 8L - 16L * l); iv_add(&t1, &t2, &t1);
            iv_mul(&t1, &be, &t1);
            iv_set_si(&t2, res); iv_add(&t1, &t2, &t1);
            iv_mul(&v, &x, &t1);
            iv_require(mpfr_sgn(v.hi) < 0, "c1_of subsolution v < 0");
            iv_clear(&R_lo); iv_clear(&R_hi); iv_clear(&R_iv); iv_clear(&x); iv_clear(&v);
        }
    }

    iv_t best, hRi, Li;
    iv_init(&best); iv_init(&hRi); iv_init(&Li);
    s11_hp(&hRi, ctx, Ri);
    /* L_(R) = log((R^2 - a^2)/(R^2 + a^2)) */
    iv_sqr(&t1, Ri); iv_sub(&t2, &t1, &a2); iv_add(&t3, &t1, &a2); iv_div(&t2, &t2, &t3); iv_log(&Li, &t2);

    for (int ri = 0; ri < 7; ri++) {
        iv_t Rm, y0, xRm, S, B, sm, sc, hRm, Lm, Rs_inv2, Rs_Ro, cur;
        iv_init(&Rm); iv_init(&y0); iv_init(&xRm); iv_init(&S); iv_init(&B);
        iv_init(&sm); iv_init(&sc); iv_init(&hRm); iv_init(&Lm);
        iv_init(&Rs_inv2); iv_init(&Rs_Ro); iv_init(&cur);

        iv_set_str(&Rm, rms_radii[ri]);
        iv_div(&y0, &Rm, Rs); iv_sqr(&y0, &y0);
        s11_eh_x(&xRm, ctx, &Rm);
        iv_sqr(&t1, Rs); iv_div(&Rs_inv2, &one, &t1);
        iv_div(&Rs_Ro, Rs, Ro);
        iv_set_si(&S, 0);

        for (int l = 0; l < 60; l++) {
            iv_pow_ui(&t1, &Rs_Ro, (unsigned long)(4 * l + 2));
            iv_sub(&t1, &one, &t1); iv_mul(&t1, &Rs_inv2, &t1);
            iv_set_si(&t2, 4 * l + 2); iv_mul(&t2, &t2, &Fs);
            iv_div(&B, &t1, &t2);

            if (l == 0) {
                iv_mul(&t1, &c0, &xRm); iv_sub(&t1, &one, &t1);
                iv_mul(&t2, &c0, &xs);  iv_sub(&t2, &one, &t2);
                iv_div(&sm, &t1, &t2);
                iv_set_si(&sc, 1);
            } else {
                iv_pow_ui(&sm, &y0, (unsigned long)l);
                if (l < 3) {
                    iv_mul(&t1, &be, &xRm); iv_add(&t1, &one, &t1);
                    iv_mul(&t2, &be, &xs);  iv_add(&t2, &one, &t2);
                    iv_div(&t1, &t1, &t2); iv_mul(&sm, &sm, &t1);
                    iv_sqr(&sc, &t2);
                } else {
                    iv_set_si(&sc, 1);
                }
            }
            iv_set_si(&t1, 2 * l + 1);
            iv_mul(&t1, &t1, &sm); iv_mul(&t1, &t1, &sc); iv_mul(&t1, &t1, &B);
            iv_div(&t1, &t1, &pi2);
            iv_add(&S, &S, &t1);
        }
        iv_pow_ui(&t1, &y0, 60); iv_sub(&t2, &one, &y0); iv_div(&t1, &t1, &t2);
        iv_mul(&t1, &t1, &Rs_inv2);
        iv_mul(&t2, &two, &pi2); iv_mul(&t2, &t2, &Fs);
        iv_div(&t1, &t1, &t2); iv_add(&S, &S, &t1);

        s11_hp(&hRm, ctx, &Rm);
        iv_sqr(&t1, &Rm); iv_sub(&t2, &t1, &a2); iv_add(&t3, &t1, &a2); iv_div(&t2, &t2, &t3); iv_log(&Lm, &t2);
        iv_sub(&t2, &Lm, &Li);
        iv_div(&t1, &hRi, &hRm); iv_mul(&t1, &pi2, &t1);
        iv_mul(&t3, &four, &a2); iv_mul(&t1, &t1, &t3);
        iv_div(&t1, &t1, &t2); iv_mul(&cur, &t1, &S);
        iv_up_point(&cur, &cur);
        if (ri == 0 || mpfr_less_p(cur.hi, best.hi)) iv_set(&best, &cur);

        iv_clear(&Rm); iv_clear(&y0); iv_clear(&xRm); iv_clear(&S); iv_clear(&B);
        iv_clear(&sm); iv_clear(&sc); iv_clear(&hRm); iv_clear(&Lm);
        iv_clear(&Rs_inv2); iv_clear(&Rs_Ro); iv_clear(&cur);
    }
    iv_set(out, &best);

    iv_clear(&best); iv_clear(&hRi); iv_clear(&Li);
    iv_clear(&z); iv_clear(&c0); iv_clear(&xs); iv_clear(&Fs); iv_clear(&be);
    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&eight); iv_clear(&c16);
    iv_clear(&pi2); iv_clear(&a2); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

/* Cube constants near_const(q0, q1) on [q0, q1] subset [2, 3] */
static inline void s11_near_const(
    iv_t *Ph_out, iv_t *Qs_out, iv_t *Ss_out, iv_t *b2_out,
    const char *q0_str, const char *q1_str
) {
    const int n = 200;
    iv_t q0, q1, q, r0, F0, sqF0, Ph, Qs, Ss, one, two, four, five, seven, c35, c1125;
    iv_t lo_r, span_r, t1, t2, t3;
    iv_init(&q0); iv_init(&q1); iv_init(&q); iv_init(&r0); iv_init(&F0); iv_init(&sqF0);
    iv_init(&Ph); iv_init(&Qs); iv_init(&Ss);
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&five); iv_init(&seven);
    iv_init(&c35); iv_init(&c1125); iv_init(&lo_r); iv_init(&span_r);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_str(&q0, q0_str); iv_set_str(&q1, q1_str);
    s11_iv_from_d_interval(&q, &q0, &q1);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4);
    iv_set_si(&five, 5); iv_set_si(&seven, 7); iv_set_si(&c35, 35);
    iv_set_str(&c1125, "0.1125"); iv_set_str(&lo_r, "0.7"); iv_set_str(&span_r, "0.6");

    iv_pow_ui(&t1, &q0, 4); iv_div(&t1, &one, &t1); iv_sub(&F0, &one, &t1); iv_sqrt(&sqF0, &F0);
    iv_pow_ui(&t1, &q, 4);  iv_div(&r0, &one, &t1);
    iv_set_si(&Ph, 0); iv_set_si(&Qs, 0); iv_set_si(&Ss, 0);

    for (int i = 0; i < n; i++) {
        iv_t rho_lo, rho_hi, rho, x, F, w, v;
        iv_init(&rho_lo); iv_init(&rho_hi); iv_init(&rho); iv_init(&x); iv_init(&F); iv_init(&w); iv_init(&v);
        iv_set_frac_si(&t1, i, n);     iv_mul(&rho_lo, &span_r, &t1); iv_add(&rho_lo, &lo_r, &rho_lo);
        iv_set_frac_si(&t1, i + 1, n); iv_mul(&rho_hi, &span_r, &t1); iv_add(&rho_hi, &lo_r, &rho_hi);
        s11_iv_from_d_interval(&rho, &rho_lo, &rho_hi);

        iv_mul(&t1, &q, &rho); iv_pow_ui(&t1, &t1, 4); iv_div(&x, &one, &t1);
        iv_sub(&F, &one, &x);
        iv_sub(&t1, &one, &r0); iv_div(&t1, &t1, &F); iv_sqrt(&t1, &t1); iv_sqrt(&t1, &t1);
        iv_sqr(&t2, &rho); iv_sqrt(&t3, &rho); iv_mul(&t2, &t2, &t3); iv_mul(&w, &t2, &t1);

        /* Ph: ((2 - rho)/5 + 0.1125/q) * w */
        iv_sub(&t1, &two, &rho); iv_div(&t1, &t1, &five);
        iv_div(&t2, &c1125, &q); iv_add(&t1, &t1, &t2); iv_mul(&v, &t1, &w);
        iv_up_point(&v, &v); iv_max(&Ph, &Ph, &v);

        /* Qs: |(5 - 7x)^2/(4F) + (35x - 5 - 2x(5-7x)/F)/2| / rho^2 */
        iv_mul(&t1, &seven, &x); iv_sub(&t1, &five, &t1); /* 5 - 7x */
        iv_sqr(&t2, &t1); iv_mul(&t3, &four, &F); iv_div(&t2, &t2, &t3);
        iv_mul(&t3, &two, &x); iv_mul(&t3, &t3, &t1); iv_div(&t3, &t3, &F);
        iv_mul(&v, &c35, &x); iv_sub(&v, &v, &five); iv_sub(&v, &v, &t3); iv_div(&v, &v, &two);
        iv_add(&v, &t2, &v); iv_abs(&v, &v); iv_sqr(&t2, &rho); iv_div(&v, &v, &t2);
        iv_up_point(&v, &v); iv_max(&Qs, &Qs, &v);

        /* Ss: sqrt(F) / rho * w */
        iv_sqrt(&t1, &F); iv_div(&t1, &t1, &rho); iv_mul(&v, &t1, &w);
        iv_up_point(&v, &v); iv_max(&Ss, &Ss, &v);

        iv_clear(&rho_lo); iv_clear(&rho_hi); iv_clear(&rho); iv_clear(&x); iv_clear(&F); iv_clear(&w); iv_clear(&v);
    }
    iv_set(Ph_out, &Ph); iv_set(Qs_out, &Qs); iv_set(Ss_out, &Ss);
    iv_mul(&t1, &seven, &r0); iv_sub(&t1, &five, &t1);
    iv_mul(&t2, &two, &sqF0); iv_div(&t1, &t1, &t2);
    iv_up_point(b2_out, &t1);

    iv_clear(&q0); iv_clear(&q1); iv_clear(&q); iv_clear(&r0); iv_clear(&F0); iv_clear(&sqF0);
    iv_clear(&Ph); iv_clear(&Qs); iv_clear(&Ss);
    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&five); iv_clear(&seven);
    iv_clear(&c35); iv_clear(&c1125); iv_clear(&lo_r); iv_clear(&span_r);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

/* KD(R) = (7/12) * log(c7 / (c7 - 12 * (pi^2 * R^4 / 32)^(1/7))), c7 = 7 * (om7 / 2)^(1/7) */
static inline void s11_KD(iv_t *out, const s11_ctx_t *ctx, const iv_t *R) {
    iv_t c7, two, seven, c12, c32, t1, t2;
    iv_init(&c7); iv_init(&two); iv_init(&seven); iv_init(&c12); iv_init(&c32);
    iv_init(&t1); iv_init(&t2);
    iv_set_si(&two, 2); iv_set_si(&seven, 7); iv_set_si(&c12, 12); iv_set_si(&c32, 32);
    iv_div(&t1, &ctx->om7, &two); iv_pow_frac_si(&t1, &t1, 1, 7); iv_mul(&c7, &seven, &t1);
    iv_sqr(&t1, &ctx->pi_iv); iv_pow_ui(&t2, R, 4); iv_mul(&t1, &t1, &t2); iv_div(&t1, &t1, &c32);
    iv_pow_frac_si(&t1, &t1, 1, 7); iv_mul(&t1, &c12, &t1);
    iv_sub(&t2, &c7, &t1);
    iv_require(mpfr_sgn(t2.lo) > 0, "KD denominator > 0");
    iv_div(&t1, &c7, &t2); iv_log(&t1, &t1);
    iv_div(&t2, &seven, &c12); iv_mul(out, &t2, &t1);
    iv_clear(&c7); iv_clear(&two); iv_clear(&seven); iv_clear(&c12); iv_clear(&c32);
    iv_clear(&t1); iv_clear(&t2);
}

/* Exact Voronoi-cube bijection m in Z^4 \ {0} <-> k in Z_{>=0}^4 \ {0}:
 * For any q_* in [-1/4, 1/4]^4, put s_i = +1 if q_{*,i} >= 0 else -1 (so s_i*q_{*,i} in [0, 1/4]),
 * and map each coordinate m_i in Z bijectively onto k_i in Z_{>=0} by:
 *   k_i = 0 (m_i = 0),  2*(s_i*m_i) - 1 (s_i*m_i >= 1),  2*(-s_i*m_i) (s_i*m_i <= -1).
 * Then |q_{*,i} - m_i/2| >= k_i/4 in all three cases (so the 4 signed unit vectors +s_i*e_i map to
 * k_i = 1, N = 1 with cnt[1] = 4, while the 4 opposite vectors -s_i*e_i have distance >= 1/2 = 2/4
 * and map to k_i = 2, N = 4). Summing squares gives |q_* - m/2| >= sqrt(N)/4 (N = sum k_i^2 >= 1). */
static inline void s11_nonneg4_counts(long c[81]) {
    long nc[81];
    memset(c, 0, 81 * sizeof(long));
    c[0] = 1;
    for (int dim = 0; dim < 4; dim++) {
        memset(nc, 0, 81 * sizeof(long));
        for (int m = 0; m <= 80; m++) {
            for (int q = 0; q * q <= m; q++) nc[m] += c[m - q * q];
        }
        memcpy(c, nc, 81 * sizeof(long));
    }
}

/* Outward-rounded enclosure of (sum_{q >= 0} v^{q^2})^4 - 1 for 0 < v < 1 */
static inline void s11_theta_pos4_m1(iv_t *out, const iv_t *v) {
    iv_t one, acc, t1, t2;
    iv_init(&one); iv_init(&acc); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&acc, 1);
    for (int q = 1; q <= 10; q++) {
        iv_pow_ui(&t1, v, (unsigned long)(q * q));
        iv_add(&acc, &acc, &t1);
    }
    iv_pow_ui(&t1, v, 121);
    iv_pow_ui(&t2, v, 23); iv_sub(&t2, &one, &t2);
    iv_require(mpfr_sgn(t2.lo) > 0, "s11_theta_pos4_m1 denominator > 0");
    iv_div(&t1, &t1, &t2); iv_add(&acc, &acc, &t1);
    iv_pow_ui(&acc, &acc, 4); iv_sub(out, &acc, &one);
    iv_clear(&one); iv_clear(&acc); iv_clear(&t1); iv_clear(&t2);
}

/* Rigorous Voronoi-cube 4D periodic image sum sum_{m in Z^4 \ {0}} [K_0(rho_m), K_1(rho_m)]
 * for image collar balls of radius R <= 1/20 and arbitrary evaluation point q_* in [-1/4, 1/4]^4. */
static inline void s11_voronoi_imgs_01(iv_t *im0, iv_t *im1, const s11_ctx_t *ctx, const iv_t *R) {
    long cnt[81];
    s11_nonneg4_counts(cnt);

    iv_t c08, c04, c16, one, two, four, pi2, rho, rho2, rho3, e, m_iv, v_tail, th4, t1, t2, t3;
    iv_init(&c08); iv_init(&c04); iv_init(&c16); iv_init(&one); iv_init(&two); iv_init(&four);
    iv_init(&pi2); iv_init(&rho); iv_init(&rho2); iv_init(&rho3); iv_init(&e); iv_init(&m_iv);
    iv_init(&v_tail); iv_init(&th4); iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(im0, 0); iv_set_si(im1, 0);
    iv_set_frac_si(&c08, 2, 25); iv_set_frac_si(&c04, 1, 25); iv_set_frac_si(&c16, 4, 25);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4);
    iv_sqr(&pi2, &ctx->pi_iv);

    for (int N = 1; N <= 80; N++) {
        if (cnt[N] == 0) continue;
        iv_set_si(&m_iv, cnt[N]);
        iv_set_si(&t1, N); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &four);
        iv_sub(&rho, &t1, R);
        iv_require(mpfr_sgn(rho.lo) > 0, "s11_voronoi_imgs_01 rho > 0");
        iv_sqr(&rho2, &rho); iv_mul(&rho3, &rho2, &rho);
        iv_div(&t1, &rho2, &c08); iv_neg(&t1, &t1); iv_exp(&e, &t1);

        iv_mul(&t1, &four, &pi2); iv_mul(&t1, &t1, &rho2);
        iv_div(&t2, &e, &t1); iv_mul(&t2, &m_iv, &t2); iv_add(im0, im0, &t2);

        iv_mul(&t2, &two, &pi2); iv_mul(&t2, &t2, &rho3); iv_div(&t2, &one, &t2);
        iv_div(&t3, &rho, &t1); iv_mul(&t3, &two, &t3); iv_div(&t3, &t3, &c04);
        iv_add(&t2, &t2, &t3); iv_mul(&t2, &t2, &e); iv_mul(&t2, &m_iv, &t2); iv_add(im1, im1, &t2);
    }

    /* Monotone infinite tail N >= 81: R <= 1/16 => rho_N >= (35/144)*sqrt(N) > sqrt(N)/5,
     * so rho_N^2 / 0.08 > rho_81^2 / 0.16 + N / 4 and rho_N >= rho_81 = 9/4 - R. */
    iv_set_frac_si(&t1, 1, 16);
    iv_require(mpfr_cmp(R->hi, t1.lo) <= 0, "s11_voronoi_imgs_01 R <= 1/16");
    iv_set_frac_si(&t1, 9, 4); iv_sub(&rho, &t1, R);
    iv_sqr(&rho2, &rho); iv_mul(&rho3, &rho2, &rho);
    iv_div(&t1, &rho2, &c16); iv_neg(&t1, &t1); iv_exp(&e, &t1);
    iv_set_frac_si(&t1, -1, 4); iv_exp(&v_tail, &t1);
    s11_theta_pos4_m1(&th4, &v_tail);
    iv_mul(&e, &e, &th4);

    iv_mul(&t1, &four, &pi2); iv_mul(&t1, &t1, &rho2);
    iv_div(&t2, &e, &t1); iv_add(im0, im0, &t2);

    iv_mul(&t2, &two, &pi2); iv_mul(&t2, &t2, &rho3); iv_div(&t2, &one, &t2);
    iv_div(&t3, &rho, &t1); iv_mul(&t3, &two, &t3); iv_div(&t3, &t3, &c04);
    iv_add(&t2, &t2, &t3); iv_mul(&t2, &t2, &e); iv_add(im1, im1, &t2);

    iv_clear(&c08); iv_clear(&c04); iv_clear(&c16); iv_clear(&one); iv_clear(&two); iv_clear(&four);
    iv_clear(&pi2); iv_clear(&rho); iv_clear(&rho2); iv_clear(&rho3); iv_clear(&e); iv_clear(&m_iv);
    iv_clear(&v_tail); iv_clear(&th4); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

/* Surface & image terms for U2_final (on M) and xu_repaired (on X) */
static inline void s11_imgs_M(iv_t *out, const s11_ctx_t *ctx, const s11_ucert_t *u, const iv_t *d) {
    (void)d;
    iv_t r02, im0, im1, t1, t2;
    iv_init(&r02); iv_init(&im0); iv_init(&im1); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&r02, 1, 50);
    s11_voronoi_imgs_01(&im0, &im1, ctx, &r02);
    iv_mul(&t1, &im0, &u->mass);
    iv_mul(&t2, &im1, &u->gmass);
    iv_add(&t1, &t1, &t2);
    iv_up_point(out, &t1);
    iv_clear(&r02); iv_clear(&im0); iv_clear(&im1); iv_clear(&t1); iv_clear(&t2);
}

static inline void s11_surf_common(
    iv_t *out, const s11_ctx_t *ctx, const s11_ucert_t *u,
    const char *d_str, const iv_t *cq, const iv_t *sO, int on_M
) {
    const int nt = 120;
    iv_t d, r05, *te = (iv_t *)calloc((size_t)(nt + 1), sizeof(iv_t));
    iv_require(te != NULL, "calloc te surf");
    iv_init(&d); iv_init(&r05);
    iv_set_str(&d, d_str); iv_set_frac_si(&r05, 1, 20);
    for (int i = 0; i <= nt; i++) iv_init(&te[i]);
    s11_build_tgrid(te, &d, nt, "0.04", "40");

    iv_t I5, I6, fs[4], f3_4pi, S6_5, two, three, four, five, eight, pi2, t1, t2, t3;
    iv_init(&I5); iv_init(&I6); iv_init(&f3_4pi); iv_init(&S6_5);
    iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&five); iv_init(&eight); iv_init(&pi2);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);
    for (int k = 0; k < 4; k++) iv_init(&fs[k]);
    iv_set_si(&I5, 0); iv_set_si(&I6, 0);
    iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4); iv_set_si(&five, 5); iv_set_si(&eight, 8);
    iv_sqr(&pi2, &ctx->pi_iv);
    iv_mul(&f3_4pi, &four, &ctx->pi_iv); iv_div(&f3_4pi, &f3_4pi, &three);
    iv_mul(&S6_5, &five, &ctx->S6);

    for (int i = 0; i < nt; i++) {
        s11_fs4(fs, &d, &r05, &te[i]);
        iv_pow_ui(&t1, &te[i + 1], 3); iv_pow_ui(&t2, &te[i], 3);
        iv_sub(&t1, &t1, &t2); iv_mul(&t1, &t1, &f3_4pi);
        iv_sqrt(&t2, &fs[0]); iv_div(&t2, &t2, &S6_5); iv_mul(&t2, &t1, &t2); iv_add(&I5, &I5, &t2);
        iv_sqrt(&t2, &fs[1]); iv_div(&t2, &t2, &ctx->S6); iv_mul(&t2, &t1, &t2); iv_add(&I6, &I6, &t2);
    }
    iv_sub(&t1, &te[nt], &r05);
    iv_mul(&t3, &four, &ctx->pi_iv);
    iv_sqr(&t2, &t1); iv_mul(&t2, &two, &t2); iv_mul(&t2, &S6_5, &t2); iv_div(&t2, &t3, &t2); iv_add(&I5, &I5, &t2);
    iv_pow_ui(&t2, &t1, 3); iv_mul(&t2, &three, &t2); iv_mul(&t2, &ctx->S6, &t2); iv_div(&t2, &t3, &t2); iv_add(&I6, &I6, &t2);

    if (on_M) {
        iv_div(&t1, &u->rest_M_c0, &eight); iv_add(&I5, &I5, &t1);
        iv_div(&t1, &u->rest_M_c1, &eight); iv_add(&I6, &I6, &t1);
        /* Rigorous Voronoi-cube 4D periodic image sum over Z^4 \ {0} for R = 1/20 */
        iv_t im0, im1;
        iv_init(&im0); iv_init(&im1);
        s11_voronoi_imgs_01(&im0, &im1, ctx, &r05);
        iv_add(&I5, &I5, &im0); iv_add(&I6, &I6, &im1);
        iv_clear(&im0); iv_clear(&im1);

        s11_c0E(&t1, ctx, &r05);
    } else {
        iv_div(&t1, &u->rest_X0, &eight); iv_add(&I5, &I5, &t1);
        iv_div(&t1, &u->rest_X1, &eight); iv_add(&I6, &I6, &t1);
        s11_c0E(&t1, ctx, &r05);
    }
    iv_add(&t1, &t1, cq);
    iv_set_str(&t2, "4.5"); iv_add(&t2, &ctx->C3, &t2); iv_add(&t2, &t2, &ctx->C4b);
    iv_mul(&t1, &t2, &t1); iv_mul(&t1, &t1, &I6);
    iv_mul(&t2, &ctx->C4a, sO); iv_mul(&t2, &t2, &I5);
    iv_add(&t1, &t1, &t2);

    iv_pow_ui(&t2, &r05, 3); iv_mul(&t2, &two, &t2); iv_mul(&t2, &pi2, &t2);
    iv_set_str(&t3, "1.01"); iv_mul(&t2, &t3, &t2);
    iv_mul(out, &t2, &t1);
    iv_up_point(out, out);

    for (int k = 0; k < 4; k++) iv_clear(&fs[k]);
    iv_clear(&I5); iv_clear(&I6); iv_clear(&f3_4pi); iv_clear(&S6_5);
    iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&five); iv_clear(&eight); iv_clear(&pi2);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
    for (int i = 0; i <= nt; i++) iv_clear(&te[i]);
    free(te); iv_clear(&d); iv_clear(&r05);
}

/* Certified Ewald T^7 Green difference bounds Z[0]=||G_T7-G_R7||, Z[1]=||grad(G_T7-G_R7)||, Z[2]=||D^2(G_T7-G_R7)|| */
static inline void s11_zeta_t7(iv_t best[3], const s11_ctx_t *ctx) {
    static const char *T_tab[4] = {"0.004", "0.006", "0.01", "0.02"};
    long c[121], nc[121], one_s[121];
    memset(one_s, 0, sizeof(one_s));
    for (int n = 0; n * n <= 120; n++) one_s[n * n] = 1;
    memset(c, 0, sizeof(c)); c[0] = 1;
    for (int d = 0; d < 7; d++) {
        memset(nc, 0, sizeof(nc));
        for (int m = 0; m <= 120; m++) {
            long s = 0;
            for (int k = 0; k <= m; k++) if (one_s[k]) s += c[m - k];
            nc[m] = s;
        }
        memcpy(c, nc, sizeof(c));
    }

    for (int ti = 0; ti < 4; ti++) {
        iv_t T, Im[3], per[3], fr[3], P0, r, q, c128, four, five, seven, t1, t2;
        iv_init(&T); iv_init(&P0); iv_init(&r); iv_init(&q);
        iv_init(&c128); iv_init(&four); iv_init(&five); iv_init(&seven); iv_init(&t1); iv_init(&t2);
        for (int j = 0; j < 3; j++) { iv_init(&Im[j]); iv_init(&per[j]); iv_init(&fr[j]); iv_set_si(&Im[j], 0); }
        iv_set_str(&T, T_tab[ti]);
        iv_set_si(&c128, 128); iv_set_si(&four, 4); iv_set_si(&five, 5); iv_set_si(&seven, 7);

        for (int N = 1; N <= 120; N++) {
            if (!c[N]) continue;
            iv_set_si(&t1, N); iv_sqrt(&t1, &t1); iv_div(&r, &t1, &four);
            iv_sqr(&t1, &r); iv_mul(&t2, &four, &T); iv_div(&t1, &t1, &t2);
            s11_gam_norm(&q, 4, &t1);
            iv_set_si(&t1, c[N]); iv_mul(&q, &q, &t1); iv_div(&q, &q, &ctx->S6);

            iv_pow_ui(&t1, &r, 5); iv_mul(&t2, &five, &t1); iv_div(&t2, &q, &t2); iv_add(&Im[0], &Im[0], &t2);
            iv_mul(&t1, &t1, &r); iv_div(&t2, &q, &t1); iv_add(&Im[1], &Im[1], &t2);
            iv_mul(&t1, &t1, &r); iv_mul(&t2, &seven, &q); iv_div(&t2, &t2, &t1); iv_add(&Im[2], &Im[2], &t2);
        }
        iv_set_si(&t1, 64); iv_mul(&t1, &t1, &T); iv_set_si(&t2, 121); iv_div(&t1, &t2, &t1);
        s11_gam_norm(&t2, 4, &t1); iv_set_str(&t1, "1e12"); iv_mul(&t2, &t2, &t1);
        iv_require_lt_exact(&t2, "1e-3", "s11_zeta_t7 tail < 1e-3");

        for (int p = 0; p < 3; p++) {
            s11_lat_sum(&t1, ctx, 7, &T, 1, 120, p, 1);
            iv_mul(&t1, &c128, &t1);
            if (p == 0) { iv_mul(&t2, &c128, &T); iv_add(&t1, &t1, &t2); }
            iv_up_point(&per[p], &t1);
        }
        iv_mul(&t1, &four, &ctx->pi_iv); iv_pow_frac_si(&P0, &t1, -7, 2);

        iv_pow_frac_si(&t1, &T, -5, 2); iv_set_frac_si(&t2, 2, 5); iv_mul(&t1, &t2, &t1); iv_mul(&fr[0], &P0, &t1);
        iv_mul(&t2, &c128, &T); iv_add(&fr[0], &fr[0], &t2);

        iv_set_frac_si(&t1, -1, 2); iv_exp(&t1, &t1); iv_div(&t1, &t1, &ctx->sq2);
        iv_pow_ui(&t2, &T, 3); iv_set_si(&r, 3); iv_mul(&t2, &r, &t2);
        iv_div(&t1, &t1, &t2); iv_mul(&fr[1], &P0, &t1);

        iv_set_si(&t1, -1); iv_exp(&t1, &t1);
        iv_set_si(&r, 2); iv_div(&t2, &ctx->sq7, &r); iv_add(&t1, &t1, &t2);
        iv_pow_frac_si(&t2, &T, -7, 2); iv_mul(&t1, &t1, &t2);
        iv_set_frac_si(&t2, 2, 7); iv_mul(&t1, &t2, &t1); iv_mul(&fr[2], &P0, &t1);

        iv_set_str(&r, "1e-2");
        for (int j = 0; j < 3; j++) {
            iv_add(&t1, &Im[j], &per[j]); iv_add(&t1, &t1, &fr[j]); iv_add(&t1, &t1, &r);
            iv_up_point(&t1, &t1);
            if (ti == 0 || mpfr_less_p(t1.hi, best[j].hi)) iv_set(&best[j], &t1);
            iv_clear(&Im[j]); iv_clear(&per[j]); iv_clear(&fr[j]);
        }
        iv_clear(&T); iv_clear(&P0); iv_clear(&r); iv_clear(&q);
        iv_clear(&c128); iv_clear(&four); iv_clear(&five); iv_clear(&seven); iv_clear(&t1); iv_clear(&t2);
    }
}

#endif /* G2_STEP11_U2_HELPERS_MPFR_H */
