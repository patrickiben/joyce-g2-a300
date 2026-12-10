#ifndef G2_STEP11_UCERT_ALL_MPFR_H
#define G2_STEP11_UCERT_ALL_MPFR_H

#include "step11_ucert_base_mpfr.h"

/* Et_core(d): EH-vs-flat core integral from 2*a (= 1/150) to 0.02 and 0.02 to 0.05 */
static inline void s11_Et_core(iv_t *out, const s11_ctx_t *ctx, const char *d_str) {
    const int nR = 40, nt = 110;
    iv_t d, *te = (iv_t *)calloc((size_t)(nt + 1), sizeof(iv_t));
    iv_require(te != NULL, "calloc te Et");
    iv_init(&d); iv_set_str(&d, d_str);
    for (int i = 0; i <= nt; i++) iv_init(&te[i]);
    s11_build_tgrid(te, &d, nt, "0.04", "40");

    iv_t acc, R0, R1, R, x, F, vR, c0, c1, c2, b1, b2, one, two, three, four, five, six, c16, c44;
    iv_t pi2_2, f3_4pi, S6_5, T, fs[4], t1, t2, t3, k1, k2, k3;
    iv_init(&acc); iv_init(&R0); iv_init(&R1); iv_init(&R); iv_init(&x); iv_init(&F); iv_init(&vR);
    iv_init(&c0); iv_init(&c1); iv_init(&c2); iv_init(&b1); iv_init(&b2);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&five); iv_init(&six);
    iv_init(&c16); iv_init(&c44); iv_init(&pi2_2); iv_init(&f3_4pi); iv_init(&S6_5); iv_init(&T);
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&k1); iv_init(&k2); iv_init(&k3);
    for (int k = 0; k < 4; k++) iv_init(&fs[k]);

    iv_set_si(&acc, 0);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&five, 5); iv_set_si(&six, 6); iv_set_si(&c16, 16); iv_set_si(&c44, 44);
    iv_sqr(&pi2_2, &ctx->pi_iv); iv_div(&pi2_2, &pi2_2, &two);
    iv_mul(&f3_4pi, &four, &ctx->pi_iv); iv_div(&f3_4pi, &f3_4pi, &three);
    iv_mul(&S6_5, &five, &ctx->S6);
    iv_set(&T, &te[nt]);

    /* Band 0: [2*a = 1/150, 1/50], Band 1: [1/50, 1/20] */
    mpq_t lo_q, hi_q, step_q, u_q, v_q, qn;
    mpq_init(lo_q); mpq_init(hi_q); mpq_init(step_q); mpq_init(u_q); mpq_init(v_q); mpq_init(qn);
    mpq_set_si(qn, nR, 1);
    for (int tr = 0; tr < 2; tr++) {
        if (tr == 0) { mpq_set_si(lo_q, 1, 150); mpq_set_si(hi_q, 1, 50); }
        else         { mpq_set_si(lo_q, 1, 50);  mpq_set_si(hi_q, 1, 20); }
        mpq_sub(step_q, hi_q, lo_q); mpq_div(step_q, step_q, qn);
        for (int j = 0; j < nR; j++) {
            if (j == 0) mpq_set(u_q, lo_q);
            else mpq_set(u_q, v_q);
            if (j + 1 == nR) mpq_set(v_q, hi_q);
            else mpq_add(v_q, u_q, step_q);

            iv_set_q(&R0, u_q); iv_set_q(&R1, v_q);
            s11_iv_from_d_interval(&R, &R0, &R1);
            s11_eh_x(&x, ctx, &R0);
            iv_sub(&F, &one, &x);
            iv_pow_ui(&t1, &R1, 4); iv_pow_ui(&t2, &R0, 4); iv_sub(&vR, &t1, &t2); iv_mul(&vR, &vR, &pi2_2);

            /* c0 = 16*x + 6*x^2/F, c1 = 5.2916*x/F, c2 = sqrt(2)*x/F */
            iv_mul(&c0, &c16, &x); iv_sqr(&t1, &x); iv_mul(&t1, &six, &t1); iv_div(&t1, &t1, &F); iv_add(&c0, &c0, &t1);
            iv_set_str(&t1, "5.2916"); iv_mul(&t1, &t1, &x); iv_div(&c1, &t1, &F);
            iv_mul(&t1, &ctx->sq2, &x); iv_div(&c2, &t1, &F);

            if (tr == 1) {
                iv_mul(&t1, &c44, &x); iv_add(&c0, &c0, &t1);
                iv_set_str(&t1, "13.5"); iv_mul(&t1, &t1, &x); iv_add(&c1, &c1, &t1);
                iv_set_str(&t1, "0.9");  iv_mul(&t1, &t1, &x); iv_add(&c2, &c2, &t1);
                iv_set_str(&b1, "93.75");
                iv_mul(&t1, &three, &b1); iv_div(&t1, &t1, &R0);
                iv_set_si(&t2, 14500); iv_add(&b2, &t2, &t1);

                iv_set_str(&t1, "0.515"); iv_mul(&t1, &b2, &t1); iv_mul(&t1, &t1, &x);
                iv_set_str(&t2, "2.1"); iv_mul(&t2, &two, &t2); iv_mul(&t2, &b1, &t2);
                iv_mul(&t2, &t2, &x); iv_div(&t2, &t2, &R0);
                iv_add(&t1, &t1, &t2); iv_sqr(&t2, &R1); iv_mul(&t1, &t1, &t2);
                iv_add(&c0, &c0, &t1);

                iv_set_str(&t1, "0.515"); iv_mul(&t1, &two, &t1); iv_mul(&t1, &b1, &t1);
                iv_mul(&t1, &t1, &x); iv_mul(&t1, &t1, &R1);
                iv_add(&c1, &c1, &t1);
            }

            iv_sqr(&t1, &R0); iv_div(&k1, &c0, &t1);
            iv_div(&k2, &c1, &R0);
            iv_set(&k3, &c2);

            for (int i = 0; i < nt; i++) {
                s11_fs4(fs, &d, &R, &te[i]);
                iv_pow_ui(&t1, &te[i + 1], 3); iv_pow_ui(&t2, &te[i], 3);
                iv_sub(&t1, &t1, &t2); iv_mul(&t1, &t1, &f3_4pi); iv_mul(&t1, &t1, &vR);

                iv_sqrt(&t2, &fs[0]); iv_div(&t2, &t2, &S6_5); iv_mul(&t2, &k1, &t2);
                iv_sqrt(&t3, &fs[1]); iv_div(&t3, &t3, &ctx->S6); iv_mul(&t3, &k2, &t3); iv_add(&t2, &t2, &t3);
                iv_sqrt(&t3, &fs[2]); iv_mul(&t3, &t3, &ctx->sq42); iv_div(&t3, &t3, &ctx->S6);
                iv_mul(&t3, &k3, &t3); iv_add(&t2, &t2, &t3);

                iv_mul(&t1, &t1, &t2);
                iv_add(&acc, &acc, &t1);
            }
            /* Tail t >= T */
            iv_sub(&t1, &T, &R1);
            iv_mul(&t3, &four, &ctx->pi_iv);
            iv_sqr(&t2, &t1); iv_mul(&t2, &two, &t2); iv_mul(&t2, &S6_5, &t2); iv_div(&t2, &t3, &t2); iv_mul(&t2, &k1, &t2);
            {
                iv_t u1, u2; iv_init(&u1); iv_init(&u2);
                iv_pow_ui(&u1, &t1, 3); iv_mul(&u1, &three, &u1); iv_mul(&u1, &ctx->S6, &u1); iv_div(&u1, &t3, &u1); iv_mul(&u1, &k2, &u1);
                iv_pow_ui(&u2, &t1, 4); iv_mul(&u2, &four, &u2); iv_mul(&u2, &ctx->S6, &u2);
                iv_mul(&fs[0], &t3, &ctx->sq42); iv_div(&u2, &fs[0], &u2); iv_mul(&u2, &k3, &u2);
                iv_add(&t2, &t2, &u1); iv_add(&t2, &t2, &u2); iv_mul(&t2, &vR, &t2);
                iv_clear(&u1); iv_clear(&u2);
            }
            iv_add(&acc, &acc, &t2);
        }
    }
    iv_up_point(out, &acc);

    mpq_clear(lo_q); mpq_clear(hi_q); mpq_clear(step_q); mpq_clear(u_q); mpq_clear(v_q); mpq_clear(qn);
    for (int k = 0; k < 4; k++) iv_clear(&fs[k]);
    iv_clear(&acc); iv_clear(&R0); iv_clear(&R1); iv_clear(&R); iv_clear(&x); iv_clear(&F); iv_clear(&vR);
    iv_clear(&c0); iv_clear(&c1); iv_clear(&c2); iv_clear(&b1); iv_clear(&b2);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&five); iv_clear(&six);
    iv_clear(&c16); iv_clear(&c44); iv_clear(&pi2_2); iv_clear(&f3_4pi); iv_clear(&S6_5); iv_clear(&T);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&k1); iv_clear(&k2); iv_clear(&k3);
    for (int i = 0; i <= nt; i++) iv_clear(&te[i]);
    free(te); iv_clear(&d);
}

static inline void s11_Mint(iv_t *out, const s11_ctx_t *ctx) {
    const int n = 260;
    iv_t lo, hi, r, s[260], acc, mr, two, c16pi2, t1, t2;
    iv_init(&lo); iv_init(&hi); iv_init(&r); iv_init(&acc); iv_init(&mr);
    iv_init(&two); iv_init(&c16pi2); iv_init(&t1); iv_init(&t2);
    for (int i = 0; i < n; i++) iv_init(&s[i]);
    iv_set_str(&lo, "0.0002"); iv_set_str(&hi, "0.25"); iv_set_si(&two, 2);
    iv_div(&t1, &hi, &lo);
    iv_pow_frac_si(&r, &t1, 1, n - 1); iv_up_point(&r, &r);
    iv_set(&s[0], &lo); iv_up_point(&s[0], &s[0]);
    for (int i = 1; i < n; i++) {
        iv_mul(&s[i], &s[i - 1], &r); iv_up_point(&s[i], &s[i]);
    }
    iv_mul(&acc, &two, &s[0]);
    for (int i = 0; i < n - 1; i++) {
        s11_mrel(&mr, ctx, &s[i]);
        iv_sub(&t1, &s[i + 1], &s[i]);
        iv_mul(&t1, &mr, &t1);
        iv_add(&acc, &acc, &t1);
    }
    /* Tail s >= s[n-1]: ||P_s - 8||_{L1(T)} <= sqrt(7)*exp(-16*pi^2*s), integral <= sqrt(7)*exp(-16*pi^2*s[n-1]*0.999)/(16*pi^2) */
    iv_sqr(&c16pi2, &ctx->pi_iv); iv_set_si(&t1, 16); iv_mul(&c16pi2, &t1, &c16pi2);
    iv_set_str(&t2, "0.999"); iv_mul(&t1, &c16pi2, &s[n - 1]); iv_mul(&t1, &t1, &t2);
    iv_neg(&t1, &t1); iv_exp(&t1, &t1);
    iv_mul(&t1, &ctx->sq7, &t1); iv_div(&t1, &t1, &c16pi2);
    iv_add(&acc, &acc, &t1);
    iv_up_point(out, &acc);

    for (int i = 0; i < n; i++) iv_clear(&s[i]);
    iv_clear(&lo); iv_clear(&hi); iv_clear(&r); iv_clear(&acc); iv_clear(&mr);
    iv_clear(&two); iv_clear(&c16pi2); iv_clear(&t1); iv_clear(&t2);
}

static inline void s11_A_D(iv_t *out, const s11_ctx_t *ctx, const iv_t *q, const iv_t *s, const iv_t *Rb) {
    iv_t one, three, four, c24, a2, v1, v2, v, q4, t1;
    iv_init(&one); iv_init(&three); iv_init(&four); iv_init(&c24); iv_init(&a2);
    iv_init(&v1); iv_init(&v2); iv_init(&v); iv_init(&q4); iv_init(&t1);
    iv_set_si(&one, 1); iv_set_si(&three, 3); iv_set_si(&four, 4); iv_set_si(&c24, 24);
    iv_sqr(&a2, &ctx->a);
    iv_mul(&t1, &c24, s); iv_add(&t1, &t1, &a2); iv_sqrt(&t1, &t1);
    iv_div(&t1, &t1, &ctx->a); iv_log(&t1, &t1); iv_mul(&t1, &four, &t1); iv_add(&v1, &three, &t1);
    iv_div(&t1, Rb, &ctx->a); iv_log(&t1, &t1); iv_mul(&t1, &four, &t1); iv_add(&v2, &one, &t1);
    iv_min(&v, &v1, &v2);
    iv_sub(&t1, &v, &one); iv_pow_ui(&q4, q, 4); iv_div(&t1, &t1, &q4);
    iv_add(out, &one, &t1);
    iv_clear(&one); iv_clear(&three); iv_clear(&four); iv_clear(&c24); iv_clear(&a2);
    iv_clear(&v1); iv_clear(&v2); iv_clear(&v); iv_clear(&q4); iv_clear(&t1);
}

static inline void s11_tor_int(iv_t *out, const s11_ctx_t *ctx, const char *q_str) {
    const int n = 260;
    static const char *f_tab[4] = {"0.2", "0.35", "0.5", "0.7"};
    iv_t q, Rb, lo, hi, r, s[260], lim, acc, sqpi, four_sqpi, two, one, ad, gp, mr, f_iv, t1, t2;
    iv_init(&q); iv_init(&Rb); iv_init(&lo); iv_init(&hi); iv_init(&r); iv_init(&lim);
    iv_init(&acc); iv_init(&sqpi); iv_init(&four_sqpi); iv_init(&two); iv_init(&one);
    iv_init(&ad); iv_init(&gp); iv_init(&mr); iv_init(&f_iv); iv_init(&t1); iv_init(&t2);
    for (int i = 0; i < n; i++) iv_init(&s[i]);

    iv_set_str(&q, q_str); iv_set_str(&Rb, "0.15");
    iv_set_str(&lo, "1e-7"); iv_set_str(&hi, "0.14"); iv_set_str(&lim, "0.002");
    iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_sqrt(&sqpi, &ctx->pi_iv);
    iv_set_si(&t1, 4); iv_div(&four_sqpi, &t1, &sqpi);

    iv_div(&t1, &hi, &lo);
    iv_pow_frac_si(&r, &t1, 1, n - 1); iv_up_point(&r, &r);
    iv_set(&s[0], &lo); iv_up_point(&s[0], &s[0]);
    for (int i = 1; i < n; i++) {
        iv_mul(&s[i], &s[i - 1], &r); iv_up_point(&s[i], &s[i]);
    }
    iv_sqrt(&t1, &s[0]); iv_mul(&t1, &four_sqpi, &t1);
    s11_A_D(&ad, ctx, &q, &s[0], &Rb);
    iv_mul(&acc, &t1, &ad);

    for (int i = 0; i < n - 1; i++) {
        s11_A_D(&ad, ctx, &q, &s[i + 1], &Rb);
        if (mpfr_less_p(s[i].hi, lim.lo)) {
            iv_sqrt(&t1, &s[i + 1]); iv_sqrt(&t2, &s[i]); iv_sub(&t1, &t1, &t2);
            iv_mul(&t1, &four_sqpi, &t1);
        } else {
            /* gradP(s[i]) */
            iv_mul(&t1, &ctx->pi_iv, &s[i]); iv_sqrt(&t1, &t1); iv_div(&gp, &two, &t1);
            for (int fi = 0; fi < 4; fi++) {
                iv_set_str(&f_iv, f_tab[fi]);
                iv_sub(&t1, &one, &f_iv); iv_mul(&t1, &s[i], &t1);
                /* Exact lower point of s*(1-f) so mrel decreases monotonically */
                mpfr_set(t1.hi, t1.lo, MPFR_RNDU);
                s11_mrel(&mr, ctx, &t1);
                iv_min(&mr, &one, &mr);
                iv_mul(&t2, &ctx->pi_iv, &s[i]); iv_mul(&t2, &t2, &f_iv); iv_sqrt(&t2, &t2);
                iv_div(&t2, &two, &t2); iv_mul(&t2, &t2, &mr);
                iv_min(&gp, &gp, &t2);
            }
            iv_up_point(&gp, &gp);
            iv_sub(&t1, &s[i + 1], &s[i]);
            iv_mul(&t1, &gp, &t1);
        }
        iv_mul(&t1, &t1, &ad);
        iv_add(&acc, &acc, &t1);
    }
    /* Tail s >= s[n-1]: 6 * 4*pi * exp(-16*pi^2*s[n-1]) / (16*pi^2) * 2 * A_D(q, 1, Rb) */
    s11_A_D(&ad, ctx, &q, &one, &Rb);
    iv_sqr(&t1, &ctx->pi_iv); iv_set_si(&t2, 16); iv_mul(&t1, &t2, &t1);
    iv_mul(&t2, &t1, &s[n - 1]); iv_neg(&t2, &t2); iv_exp(&t2, &t2);
    iv_div(&t2, &t2, &t1); iv_mul(&t2, &t2, &ctx->pi_iv);
    iv_set_si(&t1, 48); iv_mul(&t2, &t1, &t2); iv_mul(&t2, &t2, &ad);
    iv_add(&acc, &acc, &t2);
    iv_up_point(out, &acc);

    for (int i = 0; i < n; i++) iv_clear(&s[i]);
    iv_clear(&q); iv_clear(&Rb); iv_clear(&lo); iv_clear(&hi); iv_clear(&r); iv_clear(&lim);
    iv_clear(&acc); iv_clear(&sqpi); iv_clear(&four_sqpi); iv_clear(&two); iv_clear(&one);
    iv_clear(&ad); iv_clear(&gp); iv_clear(&mr); iv_clear(&f_iv); iv_clear(&t1); iv_clear(&t2);
}

static inline void s11_sup_GX_minus_G(iv_t *z0, iv_t *z1, iv_t *z2, const s11_ctx_t *ctx) {
    const int M = 20;
    iv_t s0, s1, s2, d, d5, d6, d7, S6_5, one, four, half_pi, R_lo, t1, t2;
    iv_init(&s0); iv_init(&s1); iv_init(&s2); iv_init(&d); iv_init(&d5); iv_init(&d6); iv_init(&d7);
    iv_init(&S6_5); iv_init(&one); iv_init(&four); iv_init(&half_pi); iv_init(&R_lo);
    iv_init(&t1); iv_init(&t2);
    iv_set_si(&s0, 0); iv_set_si(&s1, 0); iv_set_si(&s2, 0);
    iv_set_si(&one, 1); iv_set_si(&four, 4);
    iv_set_si(&t1, 5); iv_mul(&S6_5, &t1, &ctx->S6);

    for (int m1 = 0; m1 <= M; m1++) {
        for (int m2 = 0; m2 <= M; m2++) {
            for (int m3 = 0; m3 <= M; m3++) {
                int n2 = m1 * m1 + m2 * m2 + m3 * m3;
                if (n2 == 0) continue;
                iv_set_si(&t1, n2); iv_sqrt(&t1, &t1); iv_div(&d, &t1, &four);
                iv_pow_ui(&d5, &d, 5); iv_mul(&d6, &d5, &d); iv_mul(&d7, &d6, &d);
                iv_mul(&t1, &S6_5, &d5); iv_div(&t1, &one, &t1); iv_add(&s0, &s0, &t1);
                iv_mul(&t1, &ctx->S6, &d6); iv_div(&t1, &one, &t1); iv_add(&s1, &s1, &t1);
                iv_mul(&t1, &ctx->S6, &d7); iv_div(&t1, &ctx->sq42, &t1); iv_add(&s2, &s2, &t1);
            }
        }
    }
    iv_set_si(&t1, M + 1); iv_sub(&R_lo, &t1, &ctx->sq3);
    iv_require_ge_exact(&R_lo, "19", "sup_GX_minus_G tail radius > 19");
    iv_set_si(&t1, 2); iv_div(&half_pi, &ctx->pi_iv, &t1);

    /* Full disjoint octant tail for max(n_i) >= M+1: 3D interior + 3*(2D faces) + 3*(1D axes) */
    iv_t m_iv, three_iv, t3, t_sum;
    iv_init(&m_iv); iv_init(&three_iv); iv_init(&t3); iv_init(&t_sum);
    iv_set_si(&m_iv, M); iv_set_si(&three_iv, 3);

    /* p = 5: tail0 = (4^5/(5*S6)) * ((pi/2)*R_lo^-2/2 + (3*pi/2)*R_lo^-3/3 + 3*M^-4/4) */
    iv_sqr(&t2, &R_lo); iv_set_si(&d, 2); iv_mul(&t2, &d, &t2); iv_div(&t_sum, &half_pi, &t2);
    iv_pow_ui(&t2, &R_lo, 3); iv_div(&t3, &half_pi, &t2); iv_add(&t_sum, &t_sum, &t3);
    iv_pow_ui(&t2, &m_iv, 4); iv_mul(&t2, &four, &t2); iv_div(&t3, &three_iv, &t2); iv_add(&t_sum, &t_sum, &t3);
    iv_set_si(&t1, 1024); iv_div(&t1, &t1, &S6_5); iv_mul(&t1, &t1, &t_sum);
    iv_add(&s0, &s0, &t1); iv_up_point(z0, &s0);

    /* p = 6: tail1 = (4^6/S6) * ((pi/2)*R_lo^-3/3 + (3*pi/2)*R_lo^-4/4 + 3*M^-5/5) */
    iv_pow_ui(&t2, &R_lo, 3); iv_mul(&t2, &three_iv, &t2); iv_div(&t_sum, &half_pi, &t2);
    iv_pow_ui(&t2, &R_lo, 4); iv_mul(&t2, &four, &t2); iv_mul(&t3, &three_iv, &half_pi); iv_div(&t3, &t3, &t2); iv_add(&t_sum, &t_sum, &t3);
    iv_pow_ui(&t2, &m_iv, 5); iv_set_si(&d, 5); iv_mul(&t2, &d, &t2); iv_div(&t3, &three_iv, &t2); iv_add(&t_sum, &t_sum, &t3);
    iv_set_si(&t1, 4096); iv_div(&t1, &t1, &ctx->S6); iv_mul(&t1, &t1, &t_sum);
    iv_add(&s1, &s1, &t1); iv_up_point(z1, &s1);

    /* p = 7: tail2 = (4^7*sqrt(42)/S6) * ((pi/2)*R_lo^-4/4 + (3*pi/2)*R_lo^-5/5 + 3*M^-6/6) */
    iv_pow_ui(&t2, &R_lo, 4); iv_mul(&t2, &four, &t2); iv_div(&t_sum, &half_pi, &t2);
    iv_pow_ui(&t2, &R_lo, 5); iv_set_si(&d, 5); iv_mul(&t2, &d, &t2); iv_mul(&t3, &three_iv, &half_pi); iv_div(&t3, &t3, &t2); iv_add(&t_sum, &t_sum, &t3);
    iv_pow_ui(&t2, &m_iv, 6); iv_set_si(&d, 6); iv_mul(&t2, &d, &t2); iv_div(&t3, &three_iv, &t2); iv_add(&t_sum, &t_sum, &t3);
    iv_set_si(&t1, 16384); iv_mul(&t1, &t1, &ctx->sq42); iv_div(&t1, &t1, &ctx->S6); iv_mul(&t1, &t1, &t_sum);
    iv_add(&s2, &s2, &t1); iv_up_point(z2, &s2);
    iv_clear(&m_iv); iv_clear(&three_iv); iv_clear(&t3); iv_clear(&t_sum);

    iv_clear(&s0); iv_clear(&s1); iv_clear(&s2); iv_clear(&d); iv_clear(&d5); iv_clear(&d6); iv_clear(&d7);
    iv_clear(&S6_5); iv_clear(&one); iv_clear(&four); iv_clear(&half_pi); iv_clear(&R_lo);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s11_bessel_c(iv_t *out, const s11_ctx_t *ctx) {
    (void)ctx;
    const int n = 4000;
    iv_t dz, acc, z, zh, i2z, i2zh, term, q14, eight, t1, t2;
    iv_init(&dz); iv_init(&acc); iv_init(&z); iv_init(&zh);
    iv_init(&i2z); iv_init(&i2zh); iv_init(&term);
    iv_init(&q14); iv_init(&eight); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&dz, 60, n);
    iv_set_frac_si(&q14, 1, 4);
    iv_set_si(&eight, 8);
    iv_set_si(&acc, 0);

    for (int i = 0; i < n; i++) {
        if (i == 0) {
            iv_set(&term, &q14);
        } else {
            iv_set_si(&t1, i); iv_mul(&z, &dz, &t1);
            iv_set_si(&t1, 2); iv_div(&zh, &z, &t1);
            s11_bessel_i(&i2zh, 2, &zh);
            s11_bessel_i(&i2z, 2, &z);
            iv_div(&term, &i2zh, &i2z);
        }
        iv_set_si(&t1, i + 1);
        iv_mul(&t2, &dz, &eight); iv_mul(&t2, &t2, &dz); iv_mul(&t2, &t2, &t1);
        iv_mul(&t2, &t2, &term);
        iv_add(&acc, &acc, &t2);
    }
    iv_set_str(&t1, "1e-8");
    iv_add(&acc, &acc, &t1);
    iv_up_point(out, &acc);

    iv_clear(&dz); iv_clear(&acc); iv_clear(&z); iv_clear(&zh);
    iv_clear(&i2z); iv_clear(&i2zh); iv_clear(&term);
    iv_clear(&q14); iv_clear(&eight); iv_clear(&t1); iv_clear(&t2);
}

static inline void s11_ucert_compute_all(s11_ucert_t *u, const s11_ctx_t *ctx) {
    iv_init(&u->M1);
    iv_init(&u->tor_200); iv_init(&u->tor_225); iv_init(&u->tor_250); iv_init(&u->tor_300);
    iv_init(&u->T1_01); iv_init(&u->T1_0125); iv_init(&u->mass); iv_init(&u->gmass);
    iv_init(&u->EH_01); iv_init(&u->EH_0125);
    iv_init(&u->rest_M_c0); iv_init(&u->rest_M_c1);
    iv_init(&u->rest_X0); iv_init(&u->rest_X1); iv_init(&u->rest_X2);
    iv_init(&u->zX0); iv_init(&u->zX1); iv_init(&u->zX2);
    iv_init(&u->core_rem_X); iv_init(&u->core_rem_M_per_core);
    iv_init(&u->CR_bessel);

    s11_Mint(&u->M1, ctx);
    s11_tor_int(&u->tor_200, ctx, "2");
    s11_tor_int(&u->tor_225, ctx, "2.25");
    s11_tor_int(&u->tor_250, ctx, "2.5");
    s11_tor_int(&u->tor_300, ctx, "3");

    iv_t m_dummy, gm_dummy; iv_init(&m_dummy); iv_init(&gm_dummy);
    s11_T1_core(&u->T1_01, &u->mass, &u->gmass, ctx, "0.1", 260);
    s11_T1_core(&u->T1_0125, &m_dummy, &gm_dummy, ctx, "0.125", 260);
    iv_clear(&m_dummy); iv_clear(&gm_dummy);

    s11_Et_core(&u->EH_01, ctx, "0.1");
    s11_Et_core(&u->EH_0125, ctx, "0.125");
    s11_sup_GX_minus_G(&u->zX0, &u->zX1, &u->zX2, ctx);
    s11_bessel_c(&u->CR_bessel, ctx);

    /* rest_M_c0, rest_M_c1 and rest_X0, rest_X1, rest_X2 via proved s11_lat_sum at T = 0.02 */
    iv_t T, c128, eight, one, two, c, th[3], g[3], t1, t2;
    iv_init(&T); iv_init(&c128); iv_init(&eight); iv_init(&one); iv_init(&two); iv_init(&c);
    iv_init(&t1); iv_init(&t2);
    for (int j = 0; j < 3; j++) { iv_init(&th[j]); iv_init(&g[j]); }
    iv_set_str(&T, "0.02"); iv_set_si(&c128, 128); iv_set_si(&eight, 8);
    iv_set_si(&one, 1); iv_set_si(&two, 2);

    s11_lat_sum(&t1, ctx, 7, &T, 1, 60, 0, 1);
    iv_mul(&t1, &c128, &t1); iv_mul(&t2, &c128, &T); iv_add(&u->rest_M_c0, &t1, &t2);
    iv_up_point(&u->rest_M_c0, &u->rest_M_c0);

    s11_lat_sum(&t1, ctx, 7, &T, 1, 60, 1, 1);
    iv_mul(&u->rest_M_c1, &c128, &t1); iv_up_point(&u->rest_M_c1, &u->rest_M_c1);

    for (int j = 0; j < 3; j++) {
        s11_lat_sum(&t1, ctx, 3, &T, 2, 60, j, 0);
        if (j == 0) iv_add(&t1, &t1, &one);
        iv_mul(&th[j], &eight, &t1);
    }
    iv_sqr(&c, &ctx->pi_iv); iv_set_si(&t1, 16); iv_mul(&c, &t1, &c); iv_div(&c, &one, &c);
    iv_div(&g[0], &c, &T);
    iv_set_frac_si(&t1, -1, 2); iv_exp(&t1, &t1); iv_div(&t1, &t1, &ctx->sq2);
    iv_pow_frac_si(&t2, &T, -3, 2); iv_mul(&t1, &t1, &t2);
    iv_set_frac_si(&t2, 2, 3); iv_mul(&t1, &t1, &t2); iv_mul(&g[1], &c, &t1);
    iv_sqr(&t1, &T); iv_mul(&t1, &two, &t1); iv_div(&g[2], &c, &t1);

    iv_mul(&u->rest_X0, &th[0], &g[0]); iv_up_point(&u->rest_X0, &u->rest_X0);
    iv_mul(&t1, &th[0], &g[1]); iv_mul(&t2, &th[1], &g[0]); iv_add(&u->rest_X1, &t1, &t2);
    iv_up_point(&u->rest_X1, &u->rest_X1);
    iv_mul(&t1, &th[0], &g[2]); iv_mul(&t2, &th[1], &g[1]); iv_mul(&t2, &two, &t2); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &th[2], &g[0]); iv_add(&u->rest_X2, &t1, &t2); iv_up_point(&u->rest_X2, &u->rest_X2);

    /* Frozen-metric core remainder on [2*a = 1/150, 1/20] at d = 0.1 */
    {
        const int nR = 80, nt = 140;
        iv_t d, *te = (iv_t *)calloc((size_t)(nt + 1), sizeof(iv_t));
        iv_require(te != NULL, "calloc te freeze");
        iv_init(&d); iv_set_str(&d, "0.1");
        for (int i = 0; i <= nt; i++) iv_init(&te[i]);
        s11_build_tgrid(te, &d, nt, "0.04", "40");

        iv_t o, R0, R1, R, vR, pi2_2, f3_4pi, fs[4], vol_core, r05, r2a, c0q_X, c0q_M;
        iv_init(&o); iv_init(&R0); iv_init(&R1); iv_init(&R); iv_init(&vR);
        iv_init(&pi2_2); iv_init(&f3_4pi); iv_init(&vol_core);
        iv_init(&r05); iv_init(&r2a); iv_init(&c0q_X); iv_init(&c0q_M);
        for (int k = 0; k < 4; k++) iv_init(&fs[k]);
        iv_set_si(&o, 0);
        iv_sqr(&pi2_2, &ctx->pi_iv); iv_div(&pi2_2, &pi2_2, &two);
        iv_set_frac_si(&t1, 4, 3); iv_mul(&f3_4pi, &t1, &ctx->pi_iv);

        mpq_t lo_q, hi_q, step_q, u_q, v_q, qn;
        mpq_init(lo_q); mpq_init(hi_q); mpq_init(step_q); mpq_init(u_q); mpq_init(v_q); mpq_init(qn);
        mpq_set_si(lo_q, 1, 150); mpq_set_si(hi_q, 1, 20); mpq_set_si(qn, nR, 1);
        mpq_sub(step_q, hi_q, lo_q); mpq_div(step_q, step_q, qn);
        for (int j = 0; j < nR; j++) {
            if (j == 0) mpq_set(u_q, lo_q);
            else mpq_set(u_q, v_q);
            if (j + 1 == nR) mpq_set(v_q, hi_q);
            else mpq_add(v_q, u_q, step_q);
            iv_set_q(&R0, u_q); iv_set_q(&R1, v_q);
            s11_iv_from_d_interval(&R, &R0, &R1);
            iv_pow_ui(&t1, &R1, 4); iv_pow_ui(&t2, &R0, 4); iv_sub(&vR, &t1, &t2); iv_mul(&vR, &vR, &pi2_2);
            for (int i = 0; i < nt; i++) {
                s11_fs4(fs, &d, &R, &te[i]);
                iv_pow_ui(&t1, &te[i + 1], 3); iv_pow_ui(&t2, &te[i], 3);
                iv_sub(&t1, &t1, &t2); iv_mul(&t1, &t1, &f3_4pi); iv_mul(&t1, &t1, &vR);
                iv_sqrt(&t2, &fs[2]); iv_mul(&t2, &t2, &ctx->sq42); iv_div(&t2, &t2, &ctx->S6);
                iv_mul(&t1, &t1, &t2); iv_add(&o, &o, &t1);
            }
            iv_pow_ui(&t1, &te[nt], 4); iv_mul(&t1, &t1, &ctx->S6);
            iv_mul(&t2, &ctx->sq42, &ctx->pi_iv); iv_div(&t2, &t2, &t1);
            iv_mul(&t2, &vR, &t2); iv_add(&o, &o, &t2);
        }
        iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&r2a, 1, 150);
        iv_pow_ui(&t1, &r05, 4); iv_pow_ui(&t2, &r2a, 4); iv_sub(&t1, &t1, &t2);
        iv_mul(&t1, &t1, &pi2_2); iv_div(&vol_core, &t1, &eight);
        iv_mul(&t1, &vol_core, &u->zX2); iv_add(&o, &o, &t1);

        s11_c0E(&c0q_X, ctx, &d);
        iv_add(&c0q_M, &c0q_X, &ctx->S0_rel);
        iv_set_str(&t1, "1.43"); iv_set_str(&t2, "1.001"); iv_mul(&t1, &t1, &t2); iv_mul(&t1, &t1, &o);
        iv_mul(&u->core_rem_X, &t1, &c0q_X); iv_up_point(&u->core_rem_X, &u->core_rem_X);
        iv_mul(&u->core_rem_M_per_core, &t1, &c0q_M); iv_up_point(&u->core_rem_M_per_core, &u->core_rem_M_per_core);

        mpq_clear(lo_q); mpq_clear(hi_q); mpq_clear(step_q); mpq_clear(u_q); mpq_clear(v_q); mpq_clear(qn);
        for (int k = 0; k < 4; k++) iv_clear(&fs[k]);
        iv_clear(&o); iv_clear(&R0); iv_clear(&R1); iv_clear(&R); iv_clear(&vR);
        iv_clear(&pi2_2); iv_clear(&f3_4pi); iv_clear(&vol_core);
        iv_clear(&r05); iv_clear(&r2a); iv_clear(&c0q_X); iv_clear(&c0q_M);
        for (int i = 0; i <= nt; i++) iv_clear(&te[i]);
        free(te); iv_clear(&d);
    }

    for (int j = 0; j < 3; j++) { iv_clear(&th[j]); iv_clear(&g[j]); }
    iv_clear(&T); iv_clear(&c128); iv_clear(&eight); iv_clear(&one); iv_clear(&two); iv_clear(&c);
    iv_clear(&t1); iv_clear(&t2);
}

#endif /* G2_STEP11_UCERT_ALL_MPFR_H */
