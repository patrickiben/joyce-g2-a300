#ifndef G2_EWALD_BOUNDS_H
#define G2_EWALD_BOUNDS_H

/*
 * Rigorous Outward-Rounded MPFR-192 Bounds on the 4D Periodic Dipole Field
 * F_fam(q) = sum_{q_c in {0, 1/2}^4} F(q - q_c) = 8 F(2q) = q/|q|^4 + 8 F_reg(2q)
 * and its potential pot(F_fam) and exterior derivative d(pot(F_fam)).
 *
 * Proved analytic foundations:
 *  1. Exact harmonic-norm recurrence in R^4:
 *       |D^p (x / |x|^4)|_F^2 = 2^(p-1) (p+1)! (p+2)! / |x|^(2p+6)   (all p >= 0).
 *  2. Jacobi's four-square theorem:
 *       Z_4(s) = sum_{m in Z^4 \ {0}} |m|^(-2s) = 8 (1 - 4^(1-s)) zeta(s) zeta(s-1)  (s >= 3).
 *  3. Exact shell-grouped harmonic expansion of F_reg(u) on |u| <= rho < 1/sqrt(2):
 *       F_reg(u) = -(pi^2/2) u + sum_{d >= 3, odd} (1/d!) (sum_{m!=0} D^d h(m)) [u^d],
 *     with exact elementary integral-test upper bounds on zeta(s) and geometric tail for d > 41.
 *  4. Exact U(2)_{J_j}-equivariant singular 3-form norms:
 *       |D^0 d(pot(q/|q|^4))|_0 = (4/sqrt(3)) |q|^(-4),
 *       |D^1 d(pot(q/|q|^4))|_0 = 8*sqrt(2)   |q|^(-5),
 *       |D^2 d(pot(q/|q|^4))|_0 = 32*sqrt(5)  |q|^(-6).
 *  5. Exact trace-free operator norm ||D_pot||_{F->3form} = sqrt(8/9) = 2*sqrt(2)/3
 *     (and exact trace norm |D_pot(I_4)|_0 = 4/sqrt(3)), plus |pot(V)|_0 = sqrt(2/3) |V|.
 *  6. Subharmonic maximum principle on {dist(q, (1/2 Z)^4) >= d_0} for all d_0 in (0, 1/4].
 */

#include "../common/mpfr_iv.h"

#define EWALD_DMAX 41
#define EWALD_SMAX 25 /* (DMAX + 3) / 2 = 22 <= 25 */

typedef struct {
    iv_t z4[EWALD_SMAX + 1]; /* rigorous upper bounds on Z_4(s) for s = 3..EWALD_SMAX */
    iv_t pi, pi2;            /* pi and pi^2 */
    iv_t sq2, sq3, sq5;
    iv_t c_pot;              /* sqrt(2/3) */
    iv_t c_dpot_tf;          /* sqrt(8/9) = 2*sqrt(2)/3 */
    iv_t c_dpot_trace;       /* 32*pi^2 / sqrt(3) = |D_pot(-8*pi^2 I_4)|_0 */
    iv_t for_bg_pot[2];      /* sharp Gaussian Ewald (m!=0 + recip + exact tails)*sqrt(2/3) for k=0,1 on [0,1/2]^4 */
} ewald_ctx_t;

/* Evaluate exact strictly-decreasing single-lattice Gaussian Ewald radial kernels at r >= r_lo > 0:
 *   psi0(r) = 8 * (1 + pi*r^2) * exp(-pi*r^2) / r^3,
 *   psi1(r) = 16 * exp(-pi*r^2) / r^4 * sqrt(3*(1 + pi*r^2)^2 + (3 + 3*pi*r^2 + 2*pi^2*r^4)^2). */
static inline void ewald_eval_psi01(iv_t *p0, iv_t *p1, const iv_t *r_lo_in, const iv_t *pi) {
    iv_t r, r2, r3, r4, s, ex, one, two, three, c8, c16, a, b, t1, t2;
    iv_init(&r); iv_init(&r2); iv_init(&r3); iv_init(&r4); iv_init(&s); iv_init(&ex);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&c8); iv_init(&c16);
    iv_init(&a); iv_init(&b); iv_init(&t1); iv_init(&t2);

    mpfr_set(r.lo, r_lo_in->lo, MPFR_RNDD);
    mpfr_set(r.hi, r_lo_in->lo, MPFR_RNDU);
    iv_require(mpfr_sgn(r.lo) > 0, "ewald_eval_psi01 requires r_lo > 0");
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3);
    iv_set_si(&c8, 8); iv_set_si(&c16, 16);

    iv_sqr(&r2, &r); iv_mul(&r3, &r2, &r); iv_sqr(&r4, &r2);
    iv_mul(&s, pi, &r2);
    iv_neg(&t1, &s); iv_exp(&ex, &t1);
    iv_add(&a, &one, &s);

    iv_mul(&t1, &c8, &a); iv_mul(&t1, &t1, &ex); iv_div(p0, &t1, &r3); iv_up_point(p0, p0);

    iv_mul(&b, &three, &a);
    iv_sqr(&t1, &s); iv_mul(&t1, &two, &t1); iv_add(&b, &b, &t1);
    iv_sqr(&t1, &a); iv_mul(&t1, &three, &t1);
    iv_sqr(&t2, &b); iv_add(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
    iv_mul(&t2, &c16, &ex); iv_div(&t2, &t2, &r4); iv_mul(p1, &t2, &t1); iv_up_point(p1, p1);

    iv_clear(&r); iv_clear(&r2); iv_clear(&r3); iv_clear(&r4); iv_clear(&s); iv_clear(&ex);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&c8); iv_clear(&c16);
    iv_clear(&a); iv_clear(&b); iv_clear(&t1); iv_clear(&t2);
}

/* Rigorous upper bound on zeta(s) for integer s >= 2 via sum_{j=1}^N j^(-s) + N^(1-s)/(s-1) */
static inline void iv_zeta_up(iv_t *out, int s, int N) {
    iv_require(s >= 2 && N >= 10, "iv_zeta_up args");
    iv_t sum, term, jiv, one, num, den;
    iv_init(&sum); iv_init(&term); iv_init(&jiv); iv_init(&one); iv_init(&num); iv_init(&den);
    iv_set_si(&sum, 0);
    iv_set_si(&one, 1);
    for (int j = 1; j <= N; j++) {
        iv_set_si(&jiv, j);
        iv_pow_ui(&den, &jiv, (unsigned long)s);
        iv_div(&term, &one, &den);
        iv_add(&sum, &sum, &term);
    }
    /* Tail <= integral_N^inf x^(-s) dx = N^(1-s) / (s - 1) */
    iv_set_si(&jiv, N);
    iv_pow_ui(&den, &jiv, (unsigned long)(s - 1));
    iv_set_si(&num, s - 1);
    iv_mul(&den, &den, &num);
    iv_div(&term, &one, &den);
    iv_add(&sum, &sum, &term);
    iv_up_point(out, &sum);
    iv_clear(&sum); iv_clear(&term); iv_clear(&jiv); iv_clear(&one); iv_clear(&num); iv_clear(&den);
}

static inline void ewald_init(ewald_ctx_t *ctx) {
    iv_t pi, one, c4, c8, c32, tmp, zs, zsm1, p4, fac;
    iv_init(&pi); iv_init(&one); iv_init(&c4); iv_init(&c8); iv_init(&c32);
    iv_init(&tmp); iv_init(&zs); iv_init(&zsm1); iv_init(&p4); iv_init(&fac);
    iv_init(&ctx->pi); iv_init(&ctx->pi2); iv_init(&ctx->sq2); iv_init(&ctx->sq3); iv_init(&ctx->sq5);
    iv_init(&ctx->c_pot); iv_init(&ctx->c_dpot_tf); iv_init(&ctx->c_dpot_trace);
    iv_init(&ctx->for_bg_pot[0]); iv_init(&ctx->for_bg_pot[1]);

    iv_pi(&pi);
    iv_set(&ctx->pi, &pi);
    iv_sqr(&ctx->pi2, &pi);
    iv_set_si(&tmp, 2); iv_sqrt(&ctx->sq2, &tmp);
    iv_set_si(&tmp, 3); iv_sqrt(&ctx->sq3, &tmp);
    iv_set_si(&tmp, 5); iv_sqrt(&ctx->sq5, &tmp);
    iv_set_frac_si(&tmp, 2, 3); iv_sqrt(&ctx->c_pot, &tmp);
    iv_set_frac_si(&tmp, 8, 9); iv_sqrt(&ctx->c_dpot_tf, &tmp);
    iv_set_si(&c32, 32);
    iv_mul(&tmp, &c32, &ctx->pi2);
    iv_div(&ctx->c_dpot_trace, &tmp, &ctx->sq3);

    iv_set_si(&one, 1); iv_set_si(&c4, 4); iv_set_si(&c8, 8);
    for (int s = 0; s <= EWALD_SMAX; s++) iv_init(&ctx->z4[s]);
    for (int s = 3; s <= EWALD_SMAX; s++) {
        iv_zeta_up(&zs, s, 200);
        iv_zeta_up(&zsm1, s - 1, 200);
        iv_pow_ui(&p4, &c4, (unsigned long)(s - 1));
        iv_div(&fac, &one, &p4);
        iv_sub(&fac, &one, &fac);
        iv_mul(&tmp, &c8, &fac);
        iv_mul(&tmp, &tmp, &zs);
        iv_mul(&tmp, &tmp, &zsm1);
        iv_up_point(&ctx->z4[s], &tmp);
    }

    /* Precompute sharp outward-rounded Gaussian Ewald background envelope on u = 2q in [0, 1/2]^4:
     *   1) Reciprocal sum over k in [-4, 4]^4 \ {0} + closed-form geometric tail for |k|_inf >= 5
     *   2) Real-space m != 0 sum over m in [-3, 2]^4 \ {0} across an exact 8^4 sub-box cover of [0, 1/2]^4
     *      + closed-form Gaussian tail for m notin [-3, 2]^4 (|u + m| >= 3). */
    {
        long cnt[65] = {0};
        for (int k1 = -4; k1 <= 4; k1++)
        for (int k2 = -4; k2 <= 4; k2++)
        for (int k3 = -4; k3 <= 4; k3++)
        for (int k4 = -4; k4 <= 4; k4++) {
            int n2 = k1*k1 + k2*k2 + k3*k3 + k4*k4;
            if (n2 > 0) cnt[n2]++;
        }
        iv_t rec0, rec1, ex, sqn, cnt_iv, eight_pi, c32_pi2, s_box, t_rec, t1, t2;
        iv_init(&rec0); iv_init(&rec1); iv_init(&ex); iv_init(&sqn); iv_init(&cnt_iv);
        iv_init(&eight_pi); iv_init(&c32_pi2); iv_init(&s_box); iv_init(&t_rec); iv_init(&t1); iv_init(&t2);
        iv_set_si(&rec0, 0); iv_set_si(&rec1, 0);
        iv_mul(&eight_pi, &c8, &pi);
        iv_mul(&c32_pi2, &c32, &ctx->pi2);
        for (int n2 = 1; n2 <= 64; n2++) {
            if (cnt[n2] == 0) continue;
            iv_set_si(&cnt_iv, cnt[n2]);
            iv_set_si(&t1, -n2); iv_mul(&t1, &t1, &pi); iv_exp(&ex, &t1);
            iv_set_si(&t1, n2); iv_sqrt(&sqn, &t1);
            iv_mul(&t1, &cnt_iv, &eight_pi); iv_mul(&t1, &t1, &ex); iv_div(&t1, &t1, &sqn);
            iv_add(&rec0, &rec0, &t1);
            iv_mul(&t2, &cnt_iv, &c32_pi2); iv_mul(&t2, &t2, &ex);
            iv_add(&rec1, &rec1, &t2);
        }
        /* Reciprocal tail |k|_inf >= 5: T_rec1d = 2*exp(-25*pi)/(1 - exp(-10*pi)) */
        iv_set_si(&s_box, 1);
        for (int n = 1; n <= 4; n++) {
            iv_set_si(&t1, -n * n); iv_mul(&t1, &t1, &pi); iv_exp(&ex, &t1);
            iv_add(&s_box, &s_box, &ex); iv_add(&s_box, &s_box, &ex);
        }
        iv_set_si(&t1, -25); iv_mul(&t1, &t1, &pi); iv_exp(&t_rec, &t1);
        iv_add(&t_rec, &t_rec, &t_rec);
        iv_set_si(&t1, -10); iv_mul(&t1, &t1, &pi); iv_exp(&t2, &t1);
        iv_sub(&t2, &one, &t2); iv_require(mpfr_sgn(t2.lo) > 0, "1 - exp(-10*pi) > 0");
        iv_div(&t_rec, &t_rec, &t2);
        iv_add(&t1, &s_box, &t_rec); iv_pow_ui(&t1, &t1, 3); iv_mul(&t1, &t1, &t_rec); /* (S+T)^3 * T */
        iv_set_frac_si(&t2, 4, 5); iv_mul(&t2, &t2, &eight_pi); iv_mul(&t2, &t2, &t1);
        iv_add(&rec0, &rec0, &t2);
        iv_mul(&t2, &c4, &c32_pi2); iv_mul(&t2, &t2, &t1);
        iv_add(&rec1, &rec1, &t2);

        /* Real-space m in [-3, 2]^4 \ {0} over 8^4 sub-boxes of [0, 1/2]^4 */
        enum { MAX_N = 8837 };
        unsigned char *used = (unsigned char *)calloc(MAX_N, 1);
        iv_t *tab0 = (iv_t *)malloc(MAX_N * sizeof(iv_t));
        iv_t *tab1 = (iv_t *)malloc(MAX_N * sizeof(iv_t));
        iv_require(used != NULL && tab0 != NULL && tab1 != NULL, "alloc Ewald table");
        int d1d[6][8];
        for (int mi = 0; mi < 6; mi++) {
            int m = mi - 3;
            for (int b = 0; b < 8; b++) {
                int d = (m >= 0) ? (b + 16 * m) : (-16 * m - (b + 1));
                d1d[mi][b] = d * d;
            }
        }
        for (int b1 = 0; b1 < 8; b1++)
        for (int b2 = 0; b2 < 8; b2++)
        for (int b3 = 0; b3 < 8; b3++)
        for (int b4 = 0; b4 < 8; b4++)
        for (int m1 = 0; m1 < 6; m1++)
        for (int m2 = 0; m2 < 6; m2++)
        for (int m3 = 0; m3 < 6; m3++)
        for (int m4 = 0; m4 < 6; m4++) {
            if (m1==3 && m2==3 && m3==3 && m4==3) continue;
            int n2 = d1d[m1][b1] + d1d[m2][b2] + d1d[m3][b3] + d1d[m4][b4];
            iv_require(n2 >= 64 && n2 < MAX_N, "Ewald n2 in [64, MAX_N)");
            used[n2] = 1;
        }
        for (int n = 64; n < MAX_N; n++) {
            if (!used[n]) continue;
            iv_init(&tab0[n]); iv_init(&tab1[n]);
            iv_set_frac_si(&t1, n, 256);
            iv_sqrt(&t2, &t1);
            ewald_eval_psi01(&tab0[n], &tab1[n], &t2, &pi);
        }
        mpfr_t max0, max1, s0, s1;
        mpfr_init2(max0, IV_PREC); mpfr_init2(max1, IV_PREC);
        mpfr_init2(s0, IV_PREC);   mpfr_init2(s1, IV_PREC);
        mpfr_set_si(max0, 0, MPFR_RNDU); mpfr_set_si(max1, 0, MPFR_RNDU);
        for (int b1 = 0; b1 < 8; b1++)
        for (int b2 = 0; b2 < 8; b2++)
        for (int b3 = 0; b3 < 8; b3++)
        for (int b4 = 0; b4 < 8; b4++) {
            mpfr_set_si(s0, 0, MPFR_RNDU);
            mpfr_set_si(s1, 0, MPFR_RNDU);
            for (int m1 = 0; m1 < 6; m1++)
            for (int m2 = 0; m2 < 6; m2++)
            for (int m3 = 0; m3 < 6; m3++)
            for (int m4 = 0; m4 < 6; m4++) {
                if (m1==3 && m2==3 && m3==3 && m4==3) continue;
                int n2 = d1d[m1][b1] + d1d[m2][b2] + d1d[m3][b3] + d1d[m4][b4];
                mpfr_add(s0, s0, tab0[n2].hi, MPFR_RNDU);
                mpfr_add(s1, s1, tab1[n2].hi, MPFR_RNDU);
            }
            mpfr_max(max0, max0, s0, MPFR_RNDU);
            mpfr_max(max1, max1, s1, MPFR_RNDU);
        }
        iv_t rbox0, rbox1, b1d, treal, tail_sum, ctail0, ctail1;
        iv_init(&rbox0); iv_init(&rbox1); iv_init(&b1d); iv_init(&treal);
        iv_init(&tail_sum); iv_init(&ctail0); iv_init(&ctail1);
        mpfr_set(rbox0.lo, max0, MPFR_RNDD); mpfr_set(rbox0.hi, max0, MPFR_RNDU);
        mpfr_set(rbox1.lo, max1, MPFR_RNDD); mpfr_set(rbox1.hi, max1, MPFR_RNDU);

        /* Real-space tail m notin [-3, 2]^4 (r >= 3): B_1D = sum_{n=-3}^2 exp(-pi * d_1D(n)^2) */
        static const long num_q[6] = {25, 9, 1, 0, 4, 16}; /* d_1D^2 * 4 for n = -3,-2,-1,0,1,2 */
        iv_set_si(&b1d, 0);
        for (int j = 0; j < 6; j++) {
            iv_set_frac_si(&t1, -num_q[j], 4); iv_mul(&t1, &t1, &pi); iv_exp(&ex, &t1);
            iv_add(&b1d, &b1d, &ex);
        }
        /* T_real1d = exp(-9*pi)/(1 - exp(-6*pi)) + exp(-49*pi/4)/(1 - exp(-7*pi)) */
        iv_set_si(&t1, -9); iv_mul(&t1, &t1, &pi); iv_exp(&t1, &t1);
        iv_set_si(&t2, -6); iv_mul(&t2, &t2, &pi); iv_exp(&t2, &t2); iv_sub(&t2, &one, &t2);
        iv_require(mpfr_sgn(t2.lo) > 0, "1 - exp(-6*pi) > 0");
        iv_div(&treal, &t1, &t2);
        iv_set_frac_si(&t1, -49, 4); iv_mul(&t1, &t1, &pi); iv_exp(&t1, &t1);
        iv_set_si(&t2, -7); iv_mul(&t2, &t2, &pi); iv_exp(&t2, &t2); iv_sub(&t2, &one, &t2);
        iv_require(mpfr_sgn(t2.lo) > 0, "1 - exp(-7*pi) > 0");
        iv_div(&t1, &t1, &t2);
        iv_add(&treal, &treal, &t1);

        iv_add(&t1, &b1d, &treal); iv_pow_ui(&t1, &t1, 3); iv_mul(&tail_sum, &c4, &t1);
        iv_mul(&tail_sum, &tail_sum, &treal);

        /* C_tail0 = 8*(1/27 + pi/3), C_tail1 = 16*(2*pi^2 + pi/3 + 4/81) */
        iv_set_frac_si(&t1, 1, 27); iv_set_si(&t2, 3); iv_div(&t2, &pi, &t2);
        iv_add(&ctail0, &t1, &t2); iv_mul(&ctail0, &c8, &ctail0);
        iv_add(&ctail1, &ctx->pi2, &ctx->pi2); iv_add(&ctail1, &ctail1, &t2);
        iv_set_frac_si(&t1, 4, 81); iv_add(&ctail1, &ctail1, &t1);
        iv_set_si(&t1, 16); iv_mul(&ctail1, &t1, &ctail1);

        iv_mul(&t1, &ctail0, &tail_sum); iv_add(&rbox0, &rbox0, &t1); iv_add(&rbox0, &rbox0, &rec0);
        iv_mul(&rbox0, &ctx->c_pot, &rbox0); iv_up_point(&ctx->for_bg_pot[0], &rbox0);

        iv_mul(&t1, &ctail1, &tail_sum); iv_add(&rbox1, &rbox1, &t1); iv_add(&rbox1, &rbox1, &rec1);
        iv_mul(&rbox1, &ctx->c_pot, &rbox1); iv_up_point(&ctx->for_bg_pot[1], &rbox1);

        for (int n = 64; n < MAX_N; n++) {
            if (used[n]) { iv_clear(&tab0[n]); iv_clear(&tab1[n]); }
        }
        free(used); free(tab0); free(tab1);
        mpfr_clear(max0); mpfr_clear(max1); mpfr_clear(s0); mpfr_clear(s1);
        iv_clear(&rbox0); iv_clear(&rbox1); iv_clear(&b1d); iv_clear(&treal);
        iv_clear(&tail_sum); iv_clear(&ctail0); iv_clear(&ctail1);
        iv_clear(&rec0); iv_clear(&rec1); iv_clear(&ex); iv_clear(&sqn); iv_clear(&cnt_iv);
        iv_clear(&eight_pi); iv_clear(&c32_pi2); iv_clear(&s_box); iv_clear(&t_rec); iv_clear(&t1); iv_clear(&t2);
    }

    iv_clear(&pi); iv_clear(&one); iv_clear(&c4); iv_clear(&c8); iv_clear(&c32);
    iv_clear(&tmp); iv_clear(&zs); iv_clear(&zsm1); iv_clear(&p4); iv_clear(&fac);
}

static inline void ewald_clear(ewald_ctx_t *ctx) {
    for (int s = 0; s <= EWALD_SMAX; s++) iv_clear(&ctx->z4[s]);
    iv_clear(&ctx->pi); iv_clear(&ctx->pi2); iv_clear(&ctx->sq2); iv_clear(&ctx->sq3); iv_clear(&ctx->sq5);
    iv_clear(&ctx->c_pot); iv_clear(&ctx->c_dpot_tf); iv_clear(&ctx->c_dpot_trace);
    iv_clear(&ctx->for_bg_pot[0]); iv_clear(&ctx->for_bg_pot[1]);
}

/* Bound |D^k F_reg_higher(u)|_F (the degree d >= 3 harmonic tail, EXCLUDING the linear -(pi^2/2) u term!)
 * for all |u| <= rho (requiring 0 <= rho <= 1/2). Exact recurrence + geometric tail beyond d = 41. */
static inline void ewald_bound_Dk_Freg_higher(iv_t *out, const ewald_ctx_t *ctx, int k, const iv_t *rho_in) {
    iv_require(k >= 0 && k <= 3, "ewald k in 0..3");
    iv_t rho, rho2, total, coeff, term, rpow, num, den, ratio, one, tail, fac;
    iv_init(&rho); iv_init(&rho2); iv_init(&total); iv_init(&coeff);
    iv_init(&term); iv_init(&rpow); iv_init(&num); iv_init(&den);
    iv_init(&ratio); iv_init(&one); iv_init(&tail); iv_init(&fac);

    iv_up_point(&rho, rho_in);
    iv_require(mpfr_sgn(rho.lo) >= 0, "rho >= 0");
    iv_require_le_exact(&rho, "1/2", "rho <= 1/2 for Jacobi Taylor convergence");
    iv_sqr(&rho2, &rho);
    iv_set_si(&total, 0);
    iv_set_si(&one, 1);

    /* Initial term at d = 3:
     *   C(3, k) = sqrt(2^2 * 4! * 5!) / (3 - k)! = sqrt(4 * 24 * 120) / (3 - k)! = sqrt(11520) / (3 - k)! */
    static const long fact3[4] = {6, 2, 1, 1};
    iv_set_si(&num, 11520);
    iv_sqrt(&coeff, &num);
    iv_set_si(&den, fact3[k]);
    iv_div(&coeff, &coeff, &den);

    iv_pow_ui(&rpow, &rho, (unsigned long)(3 - k));

    for (int d = 3; d <= EWALD_DMAX; d += 2) {
        int s = (d + 3) / 2;
        iv_mul(&term, &coeff, &ctx->z4[s]);
        iv_mul(&term, &term, &rpow);
        iv_add(&total, &total, &term);

        /* Advance coeff(d) -> coeff(d+2):
         *   C(d+2, k) / C(d, k) = 2 * (d + 3) * sqrt((d + 2)*(d + 4)) / ((d + 2 - k)*(d + 1 - k)) */
        if (d < EWALD_DMAX) {
            iv_set_si(&num, (long)(d + 2) * (long)(d + 4));
            iv_sqrt(&fac, &num);
            iv_set_si(&num, 2L * (long)(d + 3));
            iv_mul(&fac, &fac, &num);
            iv_set_si(&den, (long)(d + 2 - k) * (long)(d + 1 - k));
            iv_div(&fac, &fac, &den);
            iv_mul(&coeff, &coeff, &fac);
            iv_mul(&rpow, &rpow, &rho2);
        }
    }

    /* Exact geometric tail bound for d = DMAX + 2, DMAX + 4, ...
     * Since Z_4(s) is strictly decreasing in s and (d+3)*sqrt((d+2)(d+4))/((d+2-k)(d+1-k))
     * is strictly decreasing in d for d >= 3, k <= 3, the ratio at d = DMAX upper-bounds ALL subsequent ratios! */
    int d0 = EWALD_DMAX;
    iv_set_si(&num, (long)(d0 + 2) * (long)(d0 + 4));
    iv_sqrt(&ratio, &num);
    iv_set_si(&num, 2L * (long)(d0 + 3));
    iv_mul(&ratio, &ratio, &num);
    iv_set_si(&den, (long)(d0 + 2 - k) * (long)(d0 + 1 - k));
    iv_div(&ratio, &ratio, &den);
    iv_mul(&ratio, &ratio, &rho2);
    iv_require_lt_exact(&ratio, "1", "ewald geometric tail ratio < 1");

    iv_sub(&den, &one, &ratio);
    iv_mul(&tail, &term, &ratio);
    iv_div(&tail, &tail, &den);
    iv_add(&total, &total, &tail);
    iv_up_point(out, &total);

    iv_clear(&rho); iv_clear(&rho2); iv_clear(&total); iv_clear(&coeff);
    iv_clear(&term); iv_clear(&rpow); iv_clear(&num); iv_clear(&den);
    iv_clear(&ratio); iv_clear(&one); iv_clear(&tail); iv_clear(&fac);
}

/* Bound |D^k pot(F_fam_reg(q))|_0 for k in 0..3 on |q| <= R_max (<= 1/4), WITHOUT B_a factor.
 * Recall F_fam_reg(q) = 8 F_reg(2q), so D^k F_fam_reg(q) = 2^(k+3) D^k F_reg(2q),
 * and |pot(V)|_0 = sqrt(2/3) |V|_F. */
static inline void ewald_bound_Dk_pot_home_reg(iv_t *out, const ewald_ctx_t *ctx, int k, const iv_t *R_max) {
    iv_t rho, hi, lin, c2, scale;
    iv_init(&rho); iv_init(&hi); iv_init(&lin); iv_init(&c2); iv_init(&scale);
    iv_set_si(&c2, 2);
    iv_mul(&rho, &c2, R_max);
    ewald_bound_Dk_Freg_higher(&hi, ctx, k, &rho);
    if (k == 0) {
        /* Linear term -(pi^2/2) * u has norm <= (pi^2/2) * rho */
        iv_mul(&lin, &ctx->pi2, &rho);
        iv_div(&lin, &lin, &c2);
        iv_add(&hi, &hi, &lin);
    } else if (k == 1) {
        /* Linear term -(pi^2/2) I_4 has exact Frobenius norm pi^2 */
        iv_add(&hi, &hi, &ctx->pi2);
    }
    iv_set_si(&scale, 1L << (k + 3));
    iv_mul(&hi, &hi, &scale);
    iv_mul(&hi, &hi, &ctx->c_pot);
    iv_up_point(out, &hi);
    iv_clear(&rho); iv_clear(&hi); iv_clear(&lin); iv_clear(&c2); iv_clear(&scale);
}

/* Bound |D^k d(pot(F_fam_reg(q)))|_0 for k in 0..2 on |q| <= R_max (<= 1/4), WITHOUT B_a factor.
 * Uses exact trace norm on -(pi^2/2) I_4 for k=0 and sharp trace-free norm 2*sqrt(2)/3 on higher harmonic terms! */
static inline void ewald_bound_Dk_dpot_home_reg(iv_t *out, const ewald_ctx_t *ctx, int k, const iv_t *R_max) {
    iv_require(k >= 0 && k <= 2, "dpot_home_reg k in 0..2");
    iv_t rho, hi, c2, scale;
    iv_init(&rho); iv_init(&hi); iv_init(&c2); iv_init(&scale);
    iv_set_si(&c2, 2);
    iv_mul(&rho, &c2, R_max);
    ewald_bound_Dk_Freg_higher(&hi, ctx, k + 1, &rho);
    iv_set_si(&scale, 1L << (k + 4)); /* D^(k+1) [8 F(2q)] = 2^(k+4) (D^(k+1) F)(2q) */
    iv_mul(&hi, &hi, &scale);
    iv_mul(&hi, &hi, &ctx->c_dpot_tf);
    if (k == 0) {
        iv_add(&hi, &hi, &ctx->c_dpot_trace);
    }
    iv_up_point(out, &hi);
    iv_clear(&rho); iv_clear(&hi); iv_clear(&c2); iv_clear(&scale);
}

/* Bound |D^k pot(F_fam(q))|_0 for k in 0..3 on {dist(q, (1/2 Z)^4) >= d_min} (0 < d_min <= 1/4), WITHOUT B_a factor.
 * Valid by subharmonicity on {dist >= d_min}, attaining max on |q| = d_min! */
static inline void ewald_bound_Dk_pot_foreign(iv_t *out, const ewald_ctx_t *ctx, int k, const iv_t *d_min) {
    iv_require(k >= 0 && k <= 3, "pot_foreign k in 0..3");
    iv_t reg, sing, num, dp, dpt;
    iv_init(&reg); iv_init(&sing); iv_init(&num); iv_init(&dp); iv_init(&dpt);
    mpfr_set(dpt.lo, d_min->lo, MPFR_RNDD);
    mpfr_set(dpt.hi, d_min->lo, MPFR_RNDU); /* use exact lower endpoint d_min.lo for conservative outer sphere! */
    iv_require(mpfr_sgn(dpt.lo) > 0, "d_min > 0");
    ewald_bound_Dk_pot_home_reg(&reg, ctx, k, &dpt);

    /* Singular part |D^k (q/|q|^4)|_F = sqrt(C_k) / d^(3+k) with C_k = {1, 12, 288, 11520}, times sqrt(2/3) */
    static const long Ck[4] = {1, 12, 288, 11520};
    iv_set_si(&num, Ck[k]);
    iv_sqrt(&sing, &num);
    iv_pow_ui(&dp, &dpt, (unsigned long)(3 + k));
    iv_div(&sing, &sing, &dp);
    iv_mul(&sing, &sing, &ctx->c_pot);

    iv_add(&reg, &reg, &sing);
    iv_up_point(out, &reg);
    iv_clear(&reg); iv_clear(&sing); iv_clear(&num); iv_clear(&dp); iv_clear(&dpt);
}

/* Sharp Gaussian Ewald bound on |D^k pot(F_fam(q))|_0 for k in {0, 1} on {dist(q, (1/2 Z)^4) >= d_min}
 * for ALL d_min in (0, 1/2], WITHOUT B_a factor. Evaluates the strictly-decreasing m=0 kernel at r_0 = 2*d_min
 * and adds the precomputed outward-rounded (m != 0 + reciprocal + analytic tails) envelope! */
static inline void ewald_bound_Dk_pot_foreign_sharp(
    iv_t *out0, iv_t *out1, const ewald_ctx_t *ctx, const iv_t *d_min
) {
    iv_require(mpfr_sgn(d_min->lo) > 0, "pot_foreign_sharp d_min > 0");
    iv_require_le_exact(d_min, "1/2", "pot_foreign_sharp d_min <= 1/2");
    iv_t r0, p0, p1;
    iv_init(&r0); iv_init(&p0); iv_init(&p1);
    mpfr_mul_ui(r0.lo, d_min->lo, 2UL, MPFR_RNDD);
    mpfr_set(r0.hi, r0.lo, MPFR_RNDU);
    ewald_eval_psi01(&p0, &p1, &r0, &ctx->pi);
    iv_mul(&p0, &ctx->c_pot, &p0);
    iv_add(&p0, &p0, &ctx->for_bg_pot[0]);
    iv_up_point(out0, &p0);

    iv_mul(&p1, &ctx->c_pot, &p1);
    iv_add(&p1, &p1, &ctx->for_bg_pot[1]);
    iv_up_point(out1, &p1);
    iv_clear(&r0); iv_clear(&p0); iv_clear(&p1);
}

/* Bound |D^k d(pot(F_fam(q)))|_0 for k in 0..2 on {dist(q, (1/2 Z)^4) >= d_min} (0 < d_min <= 1/4), WITHOUT B_a factor.
 * Uses exact U(2)-invariant singular 3-form norms {sqrt(16/3), sqrt(128), sqrt(5120)} / d^(4+k)! */
static inline void ewald_bound_Dk_dpot_foreign(iv_t *out, const ewald_ctx_t *ctx, int k, const iv_t *d_min) {
    iv_require(k >= 0 && k <= 2, "dpot_foreign k in 0..2");
    iv_t reg, sing, num, dp, dpt;
    iv_init(&reg); iv_init(&sing); iv_init(&num); iv_init(&dp); iv_init(&dpt);
    mpfr_set(dpt.lo, d_min->lo, MPFR_RNDD);
    mpfr_set(dpt.hi, d_min->lo, MPFR_RNDU);
    iv_require(mpfr_sgn(dpt.lo) > 0, "d_min > 0");
    ewald_bound_Dk_dpot_home_reg(&reg, ctx, k, &dpt);

    if (k == 0) iv_set_frac_si(&num, 16, 3);
    else if (k == 1) iv_set_si(&num, 128);
    else iv_set_si(&num, 5120);
    iv_sqrt(&sing, &num);
    iv_pow_ui(&dp, &dpt, (unsigned long)(4 + k));
    iv_div(&sing, &sing, &dp);

    iv_add(&reg, &reg, &sing);
    iv_up_point(out, &reg);
    iv_clear(&reg); iv_clear(&sing); iv_clear(&num); iv_clear(&dp); iv_clear(&dpt);
}

#endif /* G2_EWALD_BOUNDS_H */
