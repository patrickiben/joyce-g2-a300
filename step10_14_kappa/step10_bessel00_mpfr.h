#ifndef G2_STEP10_BESSEL00_MPFR_H
#define G2_STEP10_BESSEL00_MPFR_H

/*
 * Step 10 Outward-Rounded MPFR-192 Channel (0, 0) Nonzero Torus Frequencies
 * (core_repaired.py Section 4) at a = 1/300:
 *   - psi(q), g00(n, R) (transfer from 3*a = 1/100 and 0.02), gT(n, R)
 *   - a1(R, nmax), a2(R, nmax), Sof(a2) -> E00(dy_chi)
 *   - Exact integer-grouped E00_y((1/4, 1/4)) & E00_y((1/4, 0)) -> E00(dy)
 *
 * NEVER compile with -ffast-math.
 */

#include "step10_side_mpfr.h"

static inline int s10_NF_e4(long r_e4) {
    if (r_e4 < 600)  return 2590;
    if (r_e4 < 800)  return 1400;
    if (r_e4 < 1300) return 600;
    if (r_e4 < 2300) return 250;
    if (r_e4 < 3800) return 80;
    return 30;
}

static inline int s10_NF_iv(const iv_t *R) {
    mpq_t q; mpq_init(q);
    int res = 30;
    mpq_set_si(q, 3, 50);   if (mpfr_cmp_q(R->lo, q) < 0) { mpq_clear(q); return 2590; }
    mpq_set_si(q, 2, 25);   if (mpfr_cmp_q(R->lo, q) < 0) { mpq_clear(q); return 1400; }
    mpq_set_si(q, 13, 100); if (mpfr_cmp_q(R->lo, q) < 0) { mpq_clear(q); return 600; }
    mpq_set_si(q, 23, 100); if (mpfr_cmp_q(R->lo, q) < 0) { mpq_clear(q); return 250; }
    mpq_set_si(q, 19, 50);  if (mpfr_cmp_q(R->lo, q) < 0) { mpq_clear(q); return 80; }
    mpq_clear(q);
    return res;
}

/* Certified integer r_e4 such that r_e4 / 10000 < D_iv.lo - sub_e4 / 10000 (or max with min_e4) */
static inline long s10_fl4_sub(const iv_t *D_iv, long sub_e4, long min_e4) {
    mpfr_t sc; mpfr_init2(sc, IV_PREC);
    mpfr_mul_ui(sc, D_iv->lo, 10000UL, MPFR_RNDD);
    mpfr_floor(sc, sc);
    long d_e4 = mpfr_get_si(sc, MPFR_RNDD);
    mpfr_clear(sc);

    mpq_t q_chk; mpq_init(q_chk);
    mpq_set_si(q_chk, d_e4, 10000UL);
    while (mpfr_cmp_q(D_iv->lo, q_chk) <= 0) {
        d_e4--;
        mpq_set_si(q_chk, d_e4, 10000UL);
    }
    mpq_clear(q_chk);

    long r_e4 = d_e4 - sub_e4;
    if (min_e4 > 0 && r_e4 < min_e4) r_e4 = min_e4;
    iv_require(r_e4 >= 500 && r_e4 <= 30000, "s10_fl4_sub range [0.05, 3.0]");
    return r_e4;
}

static inline void s10_psi(iv_t *out, const s11_ctx_t *ctx, const iv_t *q) {
    iv_t qa, qa2, u, v, w, one, nine, c81, t1, t2;
    iv_init(&qa); iv_init(&qa2); iv_init(&u); iv_init(&v); iv_init(&w);
    iv_init(&one); iv_init(&nine); iv_init(&c81); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&nine, 9); iv_set_si(&c81, 81);

    iv_mul(&qa, q, &ctx->a);
    iv_sqr(&qa2, &qa);

    /* u = max(1, exp(qa^2 * 728 / 24) / 81) */
    iv_set_frac_si(&t1, 91, 3); iv_mul(&t1, &qa2, &t1); iv_exp(&t1, &t1);
    iv_div(&t1, &t1, &c81); iv_max(&u, &one, &t1);

    /* v = max(1, (9/64) * exp(qa^2 * 21/8 + qa * 4/sqrt(15))) */
    iv_set_frac_si(&t1, 21, 8); iv_mul(&t1, &qa2, &t1);
    iv_set_frac_si(&t2, 15, 16); iv_sqrt(&t2, &t2); iv_div(&t2, &qa, &t2);
    iv_add(&t1, &t1, &t2); iv_exp(&t1, &t1);
    iv_set_frac_si(&t2, 9, 64); iv_mul(&t1, &t2, &t1); iv_max(&v, &one, &t1);

    /* w = 9 * exp(qa * sqrt(8)) */
    iv_set_si(&t1, 8); iv_sqrt(&t1, &t1); iv_mul(&t1, &qa, &t1);
    iv_exp(&t1, &t1); iv_mul(&w, &nine, &t1);

    iv_min(out, &u, &v); iv_min(out, out, &w);

    iv_clear(&qa); iv_clear(&qa2); iv_clear(&u); iv_clear(&v); iv_clear(&w);
    iv_clear(&one); iv_clear(&nine); iv_clear(&c81); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_g00(
    iv_t *h_out, iv_t *q_out, const s11_ctx_t *ctx, s10_state_t *st,
    int n, const iv_t *R
) {
    iv_require(n >= 1 && n < 2600, "s10_g00 n range");
    iv_t four, pi2, t1, t2;
    iv_init(&four); iv_init(&pi2); iv_init(&t1); iv_init(&t2);
    iv_set_si(&four, 4); iv_sqr(&pi2, &ctx->pi_iv);

    iv_set_si(&t1, n); iv_sqrt(&t1, &t1);
    iv_mul(q_out, &four, &ctx->pi_iv); iv_mul(q_out, q_out, &t1);

    if (!st->kz_ready[n]) {
        iv_init(&st->KZ[n]);
        iv_t r3a, r02, x3a, x02, one, ps, k3a, k02, c1, c2;
        iv_init(&r3a); iv_init(&r02); iv_init(&x3a); iv_init(&x02); iv_init(&one);
        iv_init(&ps); iv_init(&k3a); iv_init(&k02); iv_init(&c1); iv_init(&c2);
        iv_set_frac_si(&r3a, 1, 100); /* 3 * a = 1/100 at a = 1/300! */
        iv_set_frac_si(&r02, 1, 50);
        iv_set_si(&one, 1);

        s10_psi(&ps, ctx, q_out);
        s11_eh_x(&x3a, ctx, &r3a); iv_sub(&x3a, &one, &x3a);
        s11_eh_x(&x02, ctx, &r02); iv_sub(&x02, &one, &x02);

        iv_mul(&t1, q_out, &r3a); s11_bessel_k(&k3a, 3, &t1);
        iv_pow_ui(&t2, &r3a, 3); iv_mul(&t2, &t2, &k3a); iv_mul(&t2, &x3a, &t2);
        iv_div(&c1, &one, &t2);

        iv_mul(&t1, q_out, &r02); s11_bessel_k(&k02, 3, &t1);
        iv_pow_ui(&t2, &r02, 3); iv_mul(&t2, &t2, &k02); iv_mul(&t2, &x02, &t2);
        iv_div(&c2, &one, &t2);

        iv_min(&t1, &c1, &c2);
        iv_mul(&st->KZ[n], &ps, &t1);
        iv_up_point(&st->KZ[n], &st->KZ[n]);
        st->kz_ready[n] = 1;

        iv_clear(&r3a); iv_clear(&r02); iv_clear(&x3a); iv_clear(&x02); iv_clear(&one);
        iv_clear(&ps); iv_clear(&k3a); iv_clear(&k02); iv_clear(&c1); iv_clear(&c2);
    }

    /* 4 / (pi^2 * R * q^2) * K_3(q * R) * KZ[n] */
    iv_mul(&t1, q_out, R);
    s11_bessel_k(&t2, 3, &t1);
    iv_mul(&t2, &t2, &st->KZ[n]); iv_mul(&t2, &four, &t2);
    iv_sqr(&t1, q_out); iv_mul(&t1, &t1, R); iv_mul(&t1, &pi2, &t1);
    iv_div(h_out, &t2, &t1);

    iv_clear(&four); iv_clear(&pi2); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_gT(
    iv_t *h_out, iv_t *q_out, const s11_ctx_t *ctx, long n, const iv_t *R
) {
    iv_t r02, x02, one, four, pi2, ps, t1, t2, t3;
    iv_init(&r02); iv_init(&x02); iv_init(&one); iv_init(&four); iv_init(&pi2);
    iv_init(&ps); iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_frac_si(&r02, 1, 50); iv_set_si(&one, 1); iv_set_si(&four, 4);
    iv_sqr(&pi2, &ctx->pi_iv);

    iv_set_si(&t1, n); iv_sqrt(&t1, &t1);
    iv_mul(q_out, &four, &ctx->pi_iv); iv_mul(q_out, q_out, &t1);

    s10_psi(&ps, ctx, q_out);
    s11_eh_x(&x02, ctx, &r02); iv_sub(&x02, &one, &x02);
    iv_pow_ui(&t1, &r02, 3); iv_mul(&t1, &x02, &t1);
    iv_sqr(&t2, q_out); iv_mul(&t2, &t2, R); iv_mul(&t2, &pi2, &t2); iv_mul(&t1, &t1, &t2);
    iv_mul(&t2, &four, &ps); iv_div(&t2, &t2, &t1);

    iv_div(&t1, &r02, R); iv_sqrt(&t1, &t1); iv_mul(&t2, &t2, &t1);
    iv_sub(&t3, R, &r02); iv_mul(&t3, q_out, &t3); iv_neg(&t3, &t3); iv_exp(&t3, &t3);
    iv_mul(h_out, &t2, &t3);

    iv_clear(&r02); iv_clear(&x02); iv_clear(&one); iv_clear(&four); iv_clear(&pi2);
    iv_clear(&ps); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_rate(iv_t *out, const iv_t *q, const iv_t *R, int j) {
    iv_t t1, t2, t3;
    iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_str(&t1, "1.01"); iv_mul(&t1, &t1, q);
    iv_set_frac_si(&t2, 19 + 4 * j, 2); iv_div(&t2, &t2, R);
    iv_add(&t1, &t1, &t2); iv_sqr(&t1, &t1);

    iv_sqr(&t2, R); iv_set_si(&t3, 12 + 4 * j); iv_div(&t2, &t3, &t2);
    iv_add(&t1, &t1, &t2);
    iv_sqr(&t2, q); iv_add(&t1, &t1, &t2);
    iv_sqrt(out, &t1);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_a1(
    iv_t out[3], const s11_ctx_t *ctx, s10_state_t *st, const iv_t *R, int nmax
) {
    iv_t acc[3], h_, q, z, r0, r1, r02, eight, t1, t2;
    for (int p = 0; p < 3; p++) { iv_init(&acc[p]); iv_set_si(&acc[p], 0); }
    iv_init(&h_); iv_init(&q); iv_init(&z); iv_init(&r0); iv_init(&r1);
    iv_init(&r02); iv_init(&eight); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&r02, 1, 50); iv_set_si(&eight, 8);

    for (int n = 1; n < nmax; n++) {
        int r3 = ctx->R3_cnt[n];
        if (!r3) continue;
        s10_g00(&h_, &q, ctx, st, n, R);
        iv_set_si(&t1, 8L * r3);
        iv_mul(&z, &t1, &h_); iv_mul(&z, &z, &q);
        s10_rate(&r0, &q, R, 0);
        s10_rate(&r1, &q, R, 1);

        iv_add(&acc[0], &acc[0], &z);
        iv_mul(&t1, &z, &r0); iv_add(&acc[1], &acc[1], &t1);
        iv_mul(&t1, &t1, &r1); iv_add(&acc[2], &acc[2], &t1);
    }

    /* Check (R - 0.02 - a*sqrt(8)) * 4*pi*sqrt(nmax) > 12 */
    iv_sqrt(&t1, &eight); iv_mul(&t1, &ctx->a, &t1);
    iv_sub(&t2, R, &r02); iv_sub(&t2, &t2, &t1);
    iv_set_si(&t1, nmax); iv_sqrt(&t1, &t1); iv_mul(&t2, &t2, &t1);
    iv_set_si(&t1, 4); iv_mul(&t2, &t1, &t2); iv_mul(&t2, &ctx->pi_iv, &t2);
    iv_require_ge_exact(&t2, "12", "a1: frequency tail > 12");

    for (int p = 0; p < 3; p++) {
        iv_t ft_acc, ft_last; iv_init(&ft_acc); iv_init(&ft_last);
        iv_set_si(&ft_acc, 0);
        long n_cur = nmax;
        for (int j = 0; j < 14; j++) {
            s10_gT(&h_, &q, ctx, n_cur, R);
            /* n * (8 * 18 * n * h_ * q) = 144 * n^2 * h_ * q */
            iv_set_si(&t1, n_cur); iv_sqr(&t1, &t1);
            iv_set_si(&t2, 144); iv_mul(&t1, &t2, &t1);
            iv_mul(&ft_last, &t1, &h_); iv_mul(&ft_last, &ft_last, &q);
            if (p >= 1) { s10_rate(&r0, &q, R, 0); iv_mul(&ft_last, &ft_last, &r0); }
            if (p >= 2) { s10_rate(&r1, &q, R, 1); iv_mul(&ft_last, &ft_last, &r1); }
            iv_add(&ft_acc, &ft_acc, &ft_last);
            n_cur *= 2;
        }
        iv_require_lt_exact(&ft_last, "1e-30", "a1: ftail < 1e-30");
        iv_add(&ft_acc, &ft_acc, &ft_last);
        iv_add(&out[p], &acc[p], &ft_acc);
        iv_up_point(&out[p], &out[p]);
        iv_clear(&ft_acc); iv_clear(&ft_last);
        iv_clear(&acc[p]);
    }

    iv_clear(&h_); iv_clear(&q); iv_clear(&z); iv_clear(&r0); iv_clear(&r1);
    iv_clear(&r02); iv_clear(&eight); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_aa_e4(iv_t out[3], const s11_ctx_t *ctx, s10_state_t *st, long r_e4) {
    iv_require(r_e4 >= 500 && r_e4 <= 30000, "s10_aa_e4 index");
    if (!st->aa_ready[r_e4]) {
        iv_t R; iv_init(&R);
        iv_set_frac_si(&R, r_e4, 10000);
        for (int p = 0; p < 3; p++) iv_init(&st->aa_val[r_e4][p]);
        s10_a1(st->aa_val[r_e4], ctx, st, &R, s10_NF_e4(r_e4));
        st->aa_ready[r_e4] = 1;
        iv_clear(&R);
    }
    for (int p = 0; p < 3; p++) iv_set(&out[p], &st->aa_val[r_e4][p]);
}

static inline void s10_a2(
    iv_t out[2], const s11_ctx_t *ctx, s10_state_t *st, const iv_t *R, int nmax
) {
    iv_t acc[2], h_, q, z2, r0, r02, eight, t1, t2;
    iv_init(&acc[0]); iv_init(&acc[1]); iv_set_si(&acc[0], 0); iv_set_si(&acc[1], 0);
    iv_init(&h_); iv_init(&q); iv_init(&z2); iv_init(&r0);
    iv_init(&r02); iv_init(&eight); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&r02, 1, 50); iv_set_si(&eight, 8);

    for (int n = 1; n < nmax; n++) {
        int r3 = ctx->R3_cnt[n];
        if (!r3) continue;
        s10_g00(&h_, &q, ctx, st, n, R);
        iv_mul(&z2, &h_, &q); iv_sqr(&z2, &z2);
        iv_set_si(&t1, 8L * r3); iv_mul(&z2, &t1, &z2);
        s10_rate(&r0, &q, R, 0); iv_sqr(&r0, &r0);

        iv_add(&acc[0], &acc[0], &z2);
        iv_mul(&t1, &z2, &r0); iv_add(&acc[1], &acc[1], &t1);
    }

    iv_sqrt(&t1, &eight); iv_mul(&t1, &ctx->a, &t1);
    iv_sub(&t2, R, &r02); iv_sub(&t2, &t2, &t1);
    iv_set_si(&t1, nmax); iv_sqrt(&t1, &t1); iv_mul(&t2, &t2, &t1);
    iv_mul(&t2, &eight, &t2); iv_mul(&t2, &ctx->pi_iv, &t2);
    iv_require_ge_exact(&t2, "16", "a2: frequency tail > 16");

    for (int p = 0; p < 2; p++) {
        iv_t ft_acc, ft_last; iv_init(&ft_acc); iv_init(&ft_last);
        iv_set_si(&ft_acc, 0);
        long n_cur = nmax;
        for (int j = 0; j < 14; j++) {
            s10_gT(&h_, &q, ctx, n_cur, R);
            iv_mul(&ft_last, &h_, &q); iv_sqr(&ft_last, &ft_last);
            iv_set_si(&t1, n_cur); iv_sqr(&t1, &t1);
            iv_set_si(&t2, 144); iv_mul(&t1, &t2, &t1);
            iv_mul(&ft_last, &t1, &ft_last);
            if (p == 1) { s10_rate(&r0, &q, R, 0); iv_sqr(&r0, &r0); iv_mul(&ft_last, &ft_last, &r0); }
            iv_add(&ft_acc, &ft_acc, &ft_last);
            n_cur *= 2;
        }
        iv_require_lt_exact(&ft_last, "1e-30", "a2: ftail < 1e-30");
        iv_add(&ft_acc, &ft_acc, &ft_last);
        iv_add(&t1, &acc[p], &ft_acc);
        iv_sqrt(&out[p], &t1);
        iv_up_point(&out[p], &out[p]);
        iv_clear(&ft_acc); iv_clear(&ft_last);
        iv_clear(&acc[p]);
    }

    iv_clear(&h_); iv_clear(&q); iv_clear(&z2); iv_clear(&r0);
    iv_clear(&r02); iv_clear(&eight); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_Sof_a2(iv_t *out, const s11_ctx_t *ctx, s10_state_t *st) {
    /* Rg: 12 points 0.050..0.061 (step 0.001) + 45 points 0.062..0.150 (step 0.002) = 57 endpoints, 56 shells */
    long rg_e4[57];
    for (int i = 0; i < 12; i++) rg_e4[i] = 500 + 10 * i;
    for (int i = 0; i < 45; i++) rg_e4[12 + i] = 620 + 20 * i;

    iv_t s3, s4, s2, u, v, w[2], V, c0, c1, pi2_4, t1, t2;
    iv_init(&s3); iv_init(&s4); iv_init(&s2); iv_init(&u); iv_init(&v);
    iv_init(&w[0]); iv_init(&w[1]); iv_init(&V); iv_init(&c0); iv_init(&c1);
    iv_init(&pi2_4); iv_init(&t1); iv_init(&t2);
    iv_set_si(&s3, 0); iv_set_si(&s4, 0); iv_set_si(&s2, 0);
    iv_sqr(&pi2_4, &ctx->pi_iv); iv_set_si(&t1, 4); iv_div(&pi2_4, &pi2_4, &t1);

    for (int i = 0; i < 56; i++) {
        iv_set_frac_si(&u, rg_e4[i], 10000);
        iv_set_frac_si(&v, rg_e4[i + 1], 10000);
        s10_a2(w, ctx, st, &u, s10_NF_e4(rg_e4[i]));
        iv_pow_ui(&t1, &v, 4); iv_pow_ui(&t2, &u, 4); iv_sub(&t1, &t1, &t2); iv_mul(&V, &pi2_4, &t1);
        s10_cmax(&c0, ctx, &u, &v, 0);
        s10_cmax(&c1, ctx, &u, &v, 1);

        iv_mul(&t1, &c0, &w[1]); iv_sqr(&t1, &t1); iv_mul(&t1, &V, &t1); iv_add(&s3, &s3, &t1);
        iv_mul(&t1, &c1, &w[0]); iv_sqr(&t1, &t1); iv_mul(&t1, &V, &t1); iv_add(&s4, &s4, &t1);
        iv_mul(&t1, &V, &c1); iv_mul(&t1, &t1, &w[1]); iv_mul(&t1, &t1, &st->sq8); iv_add(&s2, &s2, &t1);
    }
    iv_sqrt(&s3, &s3); iv_sqrt(&s4, &s4);

    iv_mul(&t1, &ctx->C3, &ctx->sq3); iv_mul(&t1, &t1, &s3); iv_mul(&t1, &t1, &st->Dq_clamp);
    iv_mul(&t2, &ctx->C4b, &s3); iv_mul(&t2, &t2, &st->Dq); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4a, &s4); iv_mul(&t2, &t2, &st->Dq); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4b, &s3); iv_mul(&t2, &t2, &ctx->sq3); iv_mul(&t2, &t2, &st->Lgx); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4a, &st->A); iv_mul(&t2, &t2, &ctx->sq3); iv_mul(&t2, &t2, &s2); iv_add(&t1, &t1, &t2);
    iv_mul(out, &st->e1, &t1);
    iv_up_point(out, out);

    iv_clear(&s3); iv_clear(&s4); iv_clear(&s2); iv_clear(&u); iv_clear(&v);
    iv_clear(&w[0]); iv_clear(&w[1]); iv_clear(&V); iv_clear(&c0); iv_clear(&c1);
    iv_clear(&pi2_4); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_cost_D(iv_t *out, const s11_ctx_t *ctx, s10_state_t *st, const iv_t *D_iv) {
    long r1 = s10_fl4_sub(D_iv, 200, 0);
    long r2 = s10_fl4_sub(D_iv, 500, 0);
    iv_t w[3], w_[3], r02, r05, x2, t1, t2;
    for (int p = 0; p < 3; p++) { iv_init(&w[p]); iv_init(&w_[p]); }
    iv_init(&r02); iv_init(&r05); iv_init(&x2); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&r02, 1, 5); iv_set_frac_si(&r05, 1, 20);

    s10_aa_e4(w,  ctx, st, r1);
    s10_aa_e4(w_, ctx, st, r2);

    iv_set_si(out, 0);
    for (int p = 0; p < 3; p++) {
        iv_mul(&t1, &st->mi[p], &w[p]);  iv_add(out, out, &t1);
        iv_mul(&t1, &st->mo[p], &w_[p]); iv_add(out, out, &t1);
    }
    /* + 2 * x(0.2) * (pi^2 / 2) * 0.05^4 * (w_[2] + 10*w_[1]/0.2 + 20*w_[0]/0.2^2) */
    s11_eh_x(&x2, ctx, &r02);
    iv_set_si(&t1, 50);  iv_mul(&t1, &t1, &w_[1]); iv_add(&t1, &w_[2], &t1);
    iv_set_si(&t2, 500); iv_mul(&t2, &t2, &w_[0]); iv_add(&t1, &t1, &t2);
    iv_pow_ui(&t2, &r05, 4); iv_mul(&t1, &t2, &t1);
    iv_sqr(&t2, &ctx->pi_iv); iv_mul(&t1, &t2, &t1); iv_mul(&t1, &x2, &t1);
    iv_add(out, out, &t1);

    for (int p = 0; p < 3; p++) { iv_clear(&w[p]); iv_clear(&w_[p]); }
    iv_clear(&r02); iv_clear(&r05); iv_clear(&x2); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_E00_y(iv_t *out, const s11_ctx_t *ctx, s10_state_t *st, int oy_is_quarter) {
    static const long ss_e2[18] = {0, 2, 4, 6, 8, 10, 13, 16, 20, 24, 28, 33, 40, 50, 60, 80, 100, 140};
    /* Exact integer grouping of r^2 = ((1 + 2*i)^2 + (oy4 + 2*j)^2) / 16 < 2.2^2 <=> k_r2 <= 77 */
    long P_cnt[78];
    memset(P_cnt, 0, sizeof(P_cnt));
    long oy4 = oy_is_quarter ? 1L : 0L;
    for (int i = 0; i < 5; i++) {
        long xn = 1L + 2L * i;
        for (int j = -6; j <= 6; j++) {
            long yn = oy4 + 2L * j;
            long k_r2 = xn * xn + yn * yn;
            if (k_r2 <= 77) P_cnt[k_r2]++;
        }
    }

    iv_t ss[18], ss2[18], half_pi, pi2, pi2_4, tot, hi, t_tail, last, trunc, Lq, Lq_clamp;
    iv_t zL, dL, l1, far0, far1, cz, dz, Tout, src, sur, im_v, one, two, eight, r05, r15, t1, t2, t3;
    for (int i = 0; i < 18; i++) {
        iv_init(&ss[i]); iv_init(&ss2[i]);
        iv_set_frac_si(&ss[i], ss_e2[i], 100);
        iv_sqr(&ss2[i], &ss[i]);
    }
    iv_init(&half_pi); iv_init(&pi2); iv_init(&pi2_4); iv_init(&tot); iv_init(&hi);
    iv_init(&t_tail); iv_init(&last); iv_init(&trunc); iv_init(&Lq); iv_init(&Lq_clamp);
    iv_init(&zL); iv_init(&dL); iv_init(&l1); iv_init(&far0); iv_init(&far1);
    iv_init(&cz); iv_init(&dz); iv_init(&Tout); iv_init(&src); iv_init(&sur); iv_init(&im_v);
    iv_init(&one); iv_init(&two); iv_init(&eight); iv_init(&r05); iv_init(&r15);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&eight, 8);
    iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&r15, 3, 20);
    iv_div(&half_pi, &ctx->pi_iv, &two);
    iv_sqr(&pi2, &ctx->pi_iv);
    iv_set_si(&t1, 4); iv_div(&pi2_4, &pi2, &t1);

    /* 1. tot = psum(P, cost) */
    iv_set_si(&tot, 0);
    for (int kr = 0; kr <= 77; kr++) {
        if (!P_cnt[kr]) continue;
        iv_t r2_iv, cn_iv; iv_init(&r2_iv); iv_init(&cn_iv);
        iv_set_frac_si(&r2_iv, kr, 16);
        iv_set_si(&cn_iv, P_cnt[kr]);
        for (int s = 0; s < 17; s++) {
            iv_add(&t1, &r2_iv, &ss2[s]); iv_sqrt(&t1, &t1);
            s10_cost_D(&t2, ctx, st, &t1);
            iv_sub(&t3, &ss2[s + 1], &ss2[s]);
            iv_mul(&t3, &half_pi, &t3); iv_mul(&t3, &cn_iv, &t3); iv_mul(&t3, &t3, &t2);
            iv_add(&tot, &tot, &t3);
        }
        iv_clear(&r2_iv); iv_clear(&cn_iv);
    }

    /* 2. hi = sum_{n=1..16} (R4(n) / 16) * cost(sqrt(n)/2) */
    iv_set_si(&hi, 0);
    for (int n = 1; n <= 16; n++) {
        long r4 = s11_R4(n);
        if (!r4) continue;
        iv_set_si(&t1, n); iv_sqrt(&t1, &t1); iv_div(&t1, &t1, &two);
        s10_cost_D(&t2, ctx, st, &t1);
        iv_set_frac_si(&t3, r4, 16); iv_mul(&t2, &t3, &t2);
        iv_add(&hi, &hi, &t2);
    }

    /* 3. t_tail on Rg = [0.60, 2.20] in 80 steps of 0.02 + 10*last, plus decay & trunc checks */
    iv_set_si(&t_tail, 0);
    for (int i = 0; i < 80; i++) {
        long u_e4 = 6000 + 200 * i;
        iv_t u_iv, v_iv, w[3];
        iv_init(&u_iv); iv_init(&v_iv);
        for (int p = 0; p < 3; p++) iv_init(&w[p]);
        iv_set_frac_si(&u_iv, u_e4, 10000);
        iv_set_frac_si(&v_iv, u_e4 + 200, 10000);
        s10_aa_e4(w, ctx, st, u_e4);
        iv_pow_ui(&t1, &v_iv, 4); iv_pow_ui(&t2, &u_iv, 4); iv_sub(&t1, &t1, &t2);
        iv_mul(&t1, &pi2_4, &t1); iv_div(&t1, &t1, &eight);
        iv_mul(&t1, &t1, &ctx->sq3); iv_mul(&last, &t1, &w[1]);
        iv_add(&t_tail, &t_tail, &last);
        for (int p = 0; p < 3; p++) iv_clear(&w[p]);
        iv_clear(&u_iv); iv_clear(&v_iv);
    }
    iv_set_si(&t1, 10); iv_mul(&t1, &t1, &last); iv_add(&t_tail, &t_tail, &t1);

    {
        iv_t w136[3], w024[3];
        for (int p = 0; p < 3; p++) { iv_init(&w136[p]); iv_init(&w024[p]); }
        s10_aa_e4(w136, ctx, st, 13600);
        s10_aa_e4(w024, ctx, st, 2400);
        iv_div(&t1, &w136[1], &w024[1]);
        iv_require_lt_exact(&t1, "1e-6", "E00_y: aa(1.36)/aa(0.24) < 1e-6");
        for (int p = 0; p < 3; p++) { iv_clear(&w136[p]); iv_clear(&w024[p]); }
    }
    iv_set_str(&trunc, "1e-3");
    iv_set_si(&t1, 0);
    for (int k = 13; k <= 21; k++) {
        iv_t dk, ck; iv_init(&dk); iv_init(&ck);
        iv_set_frac_si(&dk, k, 10);
        s10_cost_D(&ck, ctx, st, &dk);
        iv_add(&t2, &dk, &one); iv_pow_ui(&t2, &t2, 3);
        iv_set_si(&t3, 300); iv_mul(&t2, &t3, &t2); iv_mul(&t2, &t2, &ck);
        iv_add(&t1, &t1, &t2);
        iv_clear(&dk); iv_clear(&ck);
    }
    iv_require(mpfr_less_p(t1.hi, trunc.lo), "E00_y: planes beyond 1.4 and 2.2 < 1e-3");

    /* 4. Tout: exterior R >= 0.15 + 4D cell lattice + 3 collar slabs */
    iv_mul(&Lq, &two, &st->Lu);
    iv_div(&t1, &st->CCLAMP, &ctx->C3); iv_add(&t1, &one, &t1);
    iv_sqrt(&t2, &ctx->V7); iv_mul(&t1, &t1, &t2); iv_add(&Lq_clamp, &st->Lu, &t1);

    iv_set_si(&zL, 0); iv_set_si(&dL, 0); iv_set_si(&l1, 0);
    {
        iv_t rg[90], ratio, lim05, w2[2];
        for (int i = 0; i < 90; i++) iv_init(&rg[i]);
        iv_init(&ratio); iv_init(&lim05); iv_init(&w2[0]); iv_init(&w2[1]);
        iv_set_str(&ratio, "1.03"); iv_set_frac_si(&lim05, 1, 2);
        iv_set(&rg[0], &r15); iv_lo_point(&rg[0], &rg[0]);
        for (int i = 1; i < 90; i++) { iv_mul(&rg[i], &rg[i - 1], &ratio); iv_up_point(&rg[i], &rg[i]); }

        for (int i = 0; i < 89; i++) {
            s10_a2(w2, ctx, st, &rg[i], s10_NF_iv(&rg[i]));
            iv_pow_ui(&t1, &rg[i + 1], 4); iv_pow_ui(&t2, &rg[i], 4); iv_sub(&t1, &t1, &t2);
            iv_mul(&t1, &pi2_4, &t1); /* V */
            iv_mul(&t2, &t1, &w2[1]); iv_mul(&t2, &t2, &st->sq8); iv_add(&l1, &l1, &t2);
            if (mpfr_less_p(rg[i].lo, lim05.hi)) {
                iv_sqr(&t2, &w2[0]); iv_mul(&t2, &t1, &t2); iv_add(&zL, &zL, &t2);
                iv_sqr(&t2, &w2[1]); iv_mul(&t2, &t1, &t2); iv_add(&dL, &dL, &t2);
            }
        }
        iv_clear(&w2[0]); iv_clear(&w2[1]); iv_clear(&ratio); iv_clear(&lim05);
        for (int i = 0; i < 90; i++) iv_clear(&rg[i]);
    }

    long cells4[82]; memset(cells4, 0, sizeof(cells4));
    for (int n1 = -5; n1 <= 5; n1++) {
        long s1 = (2 * abs(n1) - 1 > 0) ? (2 * abs(n1) - 1) : 0; s1 *= s1;
        for (int n2 = -5; n2 <= 5; n2++) {
            long s2 = s1 + ((2 * abs(n2) - 1 > 0) ? (2 * abs(n2) - 1) * (2 * abs(n2) - 1) : 0);
            for (int n3 = -5; n3 <= 5; n3++) {
                long s3 = s2 + ((2 * abs(n3) - 1 > 0) ? (2 * abs(n3) - 1) * (2 * abs(n3) - 1) : 0);
                for (int n4 = -5; n4 <= 5; n4++) {
                    long k_ = s3 + ((2 * abs(n4) - 1 > 0) ? (2 * abs(n4) - 1) * (2 * abs(n4) - 1) : 0);
                    if (k_ <= 81) cells4[k_]++;
                }
            }
        }
    }
    iv_set_si(&far0, 0); iv_set_si(&far1, 0);
    for (int k_ = 1; k_ <= 81; k_++) {
        if (!cells4[k_]) continue;
        iv_t dk, R_iv, w2[2];
        iv_init(&dk); iv_init(&R_iv); iv_init(&w2[0]); iv_init(&w2[1]);
        iv_set_frac_si(&dk, k_, 16); iv_sqrt(&dk, &dk);
        long r_e4 = s10_fl4_sub(&dk, 0, 1500);
        iv_set_frac_si(&R_iv, r_e4, 10000);
        s10_a2(w2, ctx, st, &R_iv, s10_NF_e4(r_e4));
        iv_set_frac_si(&t1, cells4[k_], 8);
        iv_mul(&t2, &t1, &w2[0]); iv_add(&far0, &far0, &t2);
        iv_mul(&t2, &t1, &w2[1]); iv_add(&far1, &far1, &t2);
        iv_clear(&dk); iv_clear(&R_iv); iv_clear(&w2[0]); iv_clear(&w2[1]);
    }
    {
        iv_t r25, w25[2]; iv_init(&r25); iv_init(&w25[0]); iv_init(&w25[1]);
        iv_set_frac_si(&r25, 1, 4);
        s10_a2(w25, ctx, st, &r25, 80);
        iv_mul(&t1, &trunc, &w25[0]); iv_add(&far0, &far0, &t1);
        iv_mul(&t1, &trunc, &w25[1]); iv_add(&far1, &far1, &t1);
        iv_clear(&r25); iv_clear(&w25[0]); iv_clear(&w25[1]);
    }
    iv_sqrt(&zL, &zL); iv_add(&cz, &zL, &far0); iv_up_point(&cz, &cz);
    iv_sqrt(&dL, &dL); iv_add(&dz, &dL, &far1); iv_up_point(&dz, &dz);

    {
        iv_t c_ex, s_ex; iv_init(&c_ex); iv_init(&s_ex);
        s11_c0E(&c_ex, ctx, &r15); iv_add(&c_ex, &st->EXf0, &c_ex);
        s11_sE(&s_ex, ctx, &r15);  iv_add(&s_ex, &st->EXf1, &s_ex);

        iv_mul(&t1, &ctx->C3, &c_ex); iv_mul(&t1, &t1, &Lq_clamp); iv_mul(&t1, &t1, &ctx->sq3); iv_mul(&t1, &t1, &dz);
        iv_mul(&t2, &ctx->C4a, &s_ex); iv_mul(&t2, &t2, &Lq); iv_mul(&t2, &t2, &cz); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &ctx->C4b, &c_ex); iv_mul(&t2, &t2, &Lq); iv_mul(&t2, &t2, &dz); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &ctx->C4b, &c_ex); iv_mul(&t2, &t2, &st->Lg); iv_mul(&t2, &t2, &ctx->sq3); iv_mul(&t2, &t2, &dz); iv_add(&t1, &t1, &t2);
        iv_set_str(&t3, "1.01");
        iv_mul(&t2, &ctx->C4a, &st->A); iv_mul(&t2, &t2, &ctx->sq3); iv_mul(&t2, &t2, &s_ex);
        iv_mul(&t2, &t2, &l1); iv_mul(&t2, &t2, &t3); iv_add(&t1, &t1, &t2);
        iv_mul(&Tout, &st->e1, &t1);
        iv_clear(&c_ex); iv_clear(&s_ex);
    }

    /* 2D square counts sq2d[key] for key <= 49 */
    long sq2d[50]; memset(sq2d, 0, sizeof(sq2d));
    for (int k_ = -5; k_ <= 5; k_++) {
        long s1 = (2 * abs(k_) - 1 > 0) ? (2 * abs(k_) - 1) : 0; s1 *= s1;
        for (int l_ = -5; l_ <= 5; l_++) {
            long key = s1 + ((2 * abs(l_) - 1 > 0) ? (2 * abs(l_) - 1) * (2 * abs(l_) - 1) : 0);
            if (key <= 49) sq2d[key]++;
        }
    }

    static const char *zl_s[3] = {"1/20", "62/1000", "1/10"};
    static const char *zh_s[3] = {"62/1000", "1/10", "3/25"};
    static const long zh_e4[3] = {620, 1000, 1200};
    for (int b = 0; b < 3; b++) {
        iv_t zl, zh, r13, c_b, s_b, Az, z2, d2, l_, sqAz8;
        iv_init(&zl); iv_init(&zh); iv_init(&r13); iv_init(&c_b); iv_init(&s_b);
        iv_init(&Az); iv_init(&z2); iv_init(&d2); iv_init(&l_); iv_init(&sqAz8);
        iv_set_str(&zl, zl_s[b]); iv_set_str(&zh, zh_s[b]); iv_set_frac_si(&r13, 13, 100);

        s10_flat_max(&c_b, ctx, zl_s[b], zh_s[b], 0); s11_c0E(&t1, ctx, &r13); iv_add(&c_b, &c_b, &t1);
        s10_flat_max(&s_b, ctx, zl_s[b], zh_s[b], 1); s11_sE(&t1, ctx, &r13);  iv_add(&s_b, &s_b, &t1);
        iv_pow_ui(&t1, &zh, 4); iv_pow_ui(&t2, &zl, 4); iv_sub(&t1, &t1, &t2);
        iv_mul(&Az, &two, &pi2_4); iv_mul(&Az, &Az, &t1);
        iv_div(&t1, &Az, &eight); iv_sqrt(&sqAz8, &t1);

        iv_set_si(&z2, 0); iv_set_si(&d2, 0); iv_set_si(&l_, 0);
        for (int kr = 0; kr <= 77; kr++) {
            if (!P_cnt[kr]) continue;
            iv_t r2_iv, cn_iv, int_z, int_d, sum_z, sum_d, w[3];
            iv_init(&r2_iv); iv_init(&cn_iv); iv_init(&int_z); iv_init(&int_d); iv_init(&sum_z); iv_init(&sum_d);
            for (int p = 0; p < 3; p++) iv_init(&w[p]);
            iv_set_frac_si(&r2_iv, kr, 16);
            iv_set_si(&cn_iv, P_cnt[kr]);
            iv_set_si(&int_z, 0); iv_set_si(&int_d, 0);

            for (int s = 0; s < 17; s++) {
                iv_add(&t1, &r2_iv, &ss2[s]); iv_sqrt(&t1, &t1);
                long r_e4 = s10_fl4_sub(&t1, zh_e4[b], 1300);
                s10_aa_e4(w, ctx, st, r_e4);
                iv_sub(&t2, &ss2[s + 1], &ss2[s]);
                /* psum for l_ */
                iv_mul(&t3, &half_pi, &t2); iv_mul(&t3, &cn_iv, &t3); iv_mul(&t3, &t3, &w[1]);
                iv_add(&l_, &l_, &t3);
                if (ss_e2[s] < 36) {
                    iv_mul(&t2, &ctx->pi_iv, &t2);
                    iv_sqr(&t3, &w[0]); iv_mul(&t3, &t2, &t3); iv_add(&int_z, &int_z, &t3);
                    iv_sqr(&t3, &w[1]); iv_mul(&t3, &t2, &t3); iv_add(&int_d, &int_d, &t3);
                }
            }
            iv_mul(&int_z, &Az, &int_z); iv_div(&int_z, &int_z, &two); iv_sqrt(&int_z, &int_z);
            iv_mul(&int_d, &Az, &int_d); iv_div(&int_d, &int_d, &two); iv_sqrt(&int_d, &int_d);

            iv_set_si(&sum_z, 0); iv_set_si(&sum_d, 0);
            for (int key = 1; key <= 49; key++) {
                if (!sq2d[key]) continue;
                iv_set_frac_si(&t1, kr + key, 16); iv_sqrt(&t1, &t1);
                long r_e4 = s10_fl4_sub(&t1, zh_e4[b], 1300);
                s10_aa_e4(w, ctx, st, r_e4);
                iv_set_si(&t2, sq2d[key]);
                iv_mul(&t3, &t2, &w[0]); iv_add(&sum_z, &sum_z, &t3);
                iv_mul(&t3, &t2, &w[1]); iv_add(&sum_d, &sum_d, &t3);
            }
            iv_mul(&sum_z, &sqAz8, &sum_z); iv_add(&int_z, &int_z, &sum_z); iv_mul(&int_z, &cn_iv, &int_z);
            iv_mul(&sum_d, &sqAz8, &sum_d); iv_add(&int_d, &int_d, &sum_d); iv_mul(&int_d, &cn_iv, &int_d);
            iv_add(&z2, &z2, &int_z);
            iv_add(&d2, &d2, &int_d);

            for (int p = 0; p < 3; p++) iv_clear(&w[p]);
            iv_clear(&r2_iv); iv_clear(&cn_iv); iv_clear(&int_z); iv_clear(&int_d); iv_clear(&sum_z); iv_clear(&sum_d);
        }
        iv_set_str(&t1, "1.001"); iv_mul(&t1, &ctx->sq2, &t1);
        iv_mul(&z2, &t1, &z2);
        iv_mul(&d2, &t1, &d2);
        iv_mul(&l_, &two, &l_); iv_mul(&l_, &Az, &l_);

        iv_mul(&t1, &ctx->C3, &c_b); iv_mul(&t1, &t1, &Lq_clamp); iv_mul(&t1, &t1, &ctx->sq3); iv_mul(&t1, &t1, &d2);
        iv_mul(&t2, &ctx->C4a, &s_b); iv_mul(&t2, &t2, &Lq); iv_mul(&t2, &t2, &z2); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &ctx->C4b, &c_b); iv_mul(&t2, &t2, &Lq); iv_mul(&t2, &t2, &d2); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &ctx->C4b, &c_b); iv_mul(&t2, &t2, &st->Lg); iv_mul(&t2, &t2, &ctx->sq3); iv_mul(&t2, &t2, &d2); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &ctx->C4a, &st->A); iv_mul(&t2, &t2, &ctx->sq3); iv_mul(&t2, &t2, &s_b); iv_mul(&t2, &t2, &l_); iv_add(&t1, &t1, &t2);
        iv_mul(&t1, &st->e1, &t1);
        iv_add(&Tout, &Tout, &t1);

        iv_clear(&zl); iv_clear(&zh); iv_clear(&r13); iv_clear(&c_b); iv_clear(&s_b);
        iv_clear(&Az); iv_clear(&z2); iv_clear(&d2); iv_clear(&l_); iv_clear(&sqAz8);
    }

    /* 5. src, sur, im */
    {
        iv_t Z0_, Z1_, w[3], h0, h1, fl0, fl1, c05, s05, sv1, sv2, im0, im1;
        iv_init(&Z0_); iv_init(&Z1_); iv_init(&h0); iv_init(&h1);
        iv_init(&fl0); iv_init(&fl1); iv_init(&c05); iv_init(&s05);
        iv_init(&sv1); iv_init(&sv2); iv_init(&im0); iv_init(&im1);
        for (int p = 0; p < 3; p++) iv_init(&w[p]);
        iv_set_si(&Z0_, 0); iv_set_si(&Z1_, 0);

        for (int kr = 0; kr <= 77; kr++) {
            if (!P_cnt[kr]) continue;
            iv_t r2_iv, cn_iv; iv_init(&r2_iv); iv_init(&cn_iv);
            iv_set_frac_si(&r2_iv, kr, 16); iv_set_si(&cn_iv, P_cnt[kr]);
            for (int s = 0; s < 17; s++) {
                iv_add(&t1, &r2_iv, &ss2[s]); iv_sqrt(&t1, &t1);
                long r_e4 = s10_fl4_sub(&t1, 500, 0);
                s10_aa_e4(w, ctx, st, r_e4);
                iv_sub(&t2, &ss2[s + 1], &ss2[s]);
                iv_mul(&t2, &half_pi, &t2); iv_mul(&t2, &cn_iv, &t2);
                iv_mul(&t3, &t2, &w[0]); iv_add(&Z0_, &Z0_, &t3);
                iv_mul(&t3, &t2, &w[1]); iv_add(&Z1_, &Z1_, &t3);
            }
            iv_clear(&r2_iv); iv_clear(&cn_iv);
        }

        s10_aa_e4(w, ctx, st, 4500);
        iv_mul(&h0, &two, &w[0]); iv_mul(&h1, &two, &w[1]);

        iv_mul(&t1, &st->cg1, &Z1_); iv_mul(&t2, &st->cg0, &Z0_); iv_add(&t1, &t1, &t2);
        iv_mul(&src, &two, &t1);
        iv_mul(&t1, &st->cg1, &h1); iv_add(&src, &src, &t1);
        iv_mul(&t1, &st->cg0, &h0); iv_add(&src, &src, &t1);

        s10_flat_max(&fl0, ctx, "1/20", "505/10000", 0);
        s10_flat_max(&fl1, ctx, "1/20", "505/10000", 1);
        s10_SV(&sv1, ctx, &fl0, &fl1, &Z0_, &Z1_);
        iv_mul(&sv1, &two, &sv1); iv_mul(&sv1, &st->A, &sv1);
        s11_c0E(&c05, ctx, &r05); s11_sE(&s05, ctx, &r05);
        s10_SV(&sv2, ctx, &c05, &s05, &h0, &h1);
        iv_mul(&sv2, &st->A, &sv2);
        iv_add(&sur, &sv1, &sv2);

        iv_set_si(&im0, 0); iv_set_si(&im1, 0);
        const long im_r[3] = {3500, 5500, 7100};
        const long im_m[3] = {8, 24, 100};
        for (int k = 0; k < 3; k++) {
            s10_aa_e4(w, ctx, st, im_r[k]);
            iv_set_si(&t1, im_m[k]);
            iv_mul(&t2, &t1, &w[0]); iv_add(&im0, &im0, &t2);
            iv_mul(&t2, &t1, &w[1]); iv_add(&im1, &im1, &t2);
        }
        s10_im_T(&im_v, ctx, st, &im0, &im1);

        for (int p = 0; p < 3; p++) iv_clear(&w[p]);
        iv_clear(&Z0_); iv_clear(&Z1_); iv_clear(&h0); iv_clear(&h1);
        iv_clear(&fl0); iv_clear(&fl1); iv_clear(&c05); iv_clear(&s05);
        iv_clear(&sv1); iv_clear(&sv2); iv_clear(&im0); iv_clear(&im1);
    }

    /* up(2*B*(tot + trunc) + B*hi + t_tail + Tout + src + sur + im_v + 1e-3) */
    iv_add(&t1, &tot, &trunc); iv_mul(&t1, &two, &t1); iv_mul(&t1, &st->B, &t1);
    iv_mul(&t2, &st->B, &hi); iv_add(&t1, &t1, &t2);
    iv_add(&t1, &t1, &t_tail); iv_add(&t1, &t1, &Tout);
    iv_add(&t1, &t1, &src); iv_add(&t1, &t1, &sur); iv_add(&t1, &t1, &im_v);
    iv_add(&t1, &t1, &trunc);
    iv_up_point(out, &t1);

    for (int i = 0; i < 18; i++) { iv_clear(&ss[i]); iv_clear(&ss2[i]); }
    iv_clear(&half_pi); iv_clear(&pi2); iv_clear(&pi2_4); iv_clear(&tot); iv_clear(&hi);
    iv_clear(&t_tail); iv_clear(&last); iv_clear(&trunc); iv_clear(&Lq); iv_clear(&Lq_clamp);
    iv_clear(&zL); iv_clear(&dL); iv_clear(&l1); iv_clear(&far0); iv_clear(&far1);
    iv_clear(&cz); iv_clear(&dz); iv_clear(&Tout); iv_clear(&src); iv_clear(&sur); iv_clear(&im_v);
    iv_clear(&one); iv_clear(&two); iv_clear(&eight); iv_clear(&r05); iv_clear(&r15);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

#endif /* G2_STEP10_BESSEL00_MPFR_H */
