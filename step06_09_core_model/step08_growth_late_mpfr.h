#ifndef G2_STEP08_GROWTH_LATE_MPFR_H
#define G2_STEP08_GROWTH_LATE_MPFR_H

/*
 * Step 8 Clean-Room Heat-Semigroup Growth & Late Supersolution Certifier (a = 1):
 *  - Exact arbitrary-precision GMP mpz_t Bernstein subdivision positivity prover
 *    (s8_bern_pos, s8_cert_growth, s8_cert_step, s8_cert_ge)
 *  - 192-bit outward-rounded MPFR stage table builder for n(t, R), I(t, R), J(t, R)
 *    across t in [0.005, 12.5] and R in [1, oo) (zero external 3.935/787 receipt).
 */

#include <stdint.h>
#include "step08_short_lp_mpfr.h"

#define S8_DEG 30
#define S8_DEN 1000000000000LL /* 10^12 */
#define S8_MAX_NR 160
#define S8_MAX_STAGES 32
#define S8_MAX_NS 32
#define S8_MAX_LIB 96

static inline long s8_comb_small(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k > n - k) k = n - k;
    long r = 1;
    for (int i = 1; i <= k; i++) r = (r * (n - k + i)) / i;
    return r;
}

/* Exact GMP mpz_t Bernstein subdivision check: sum_{j=0}^{deg_in} a[j] y^j > 0 on (0, 1] */
static inline int s8_bern_pos(const mpz_t *a_in, int deg_in, int max_depth) {
    int hi = deg_in;
    while (hi >= 0 && mpz_sgn(a_in[hi]) == 0) hi--;
    if (hi < 0) return 0;
    int lo = 0;
    while (lo <= hi && mpz_sgn(a_in[lo]) == 0) lo++;
    int d = hi - lo;
    if (d == 0) return mpz_sgn(a_in[lo]) > 0;

    /* Clear denominators M = lcm_{0 <= j <= d} C(d, j); B_i = sum_{j=0}^i C(i, j) * (M / C(d, j)) * a_{lo + j} */
    mpz_t M, c_dj, scale, term;
    mpz_init_set_ui(M, 1); mpz_init(c_dj); mpz_init(scale); mpz_init(term);
    for (int j = 0; j <= d; j++) {
        mpz_bin_uiui(c_dj, (unsigned long)d, (unsigned long)j);
        mpz_lcm(M, M, c_dj);
    }

    const int stride = d + 1, cap = 512;
    mpz_t *stk = (mpz_t *)malloc((size_t)(cap * stride) * sizeof(mpz_t));
    int *dep = (int *)malloc((size_t)cap * sizeof(int));
    iv_require(stk && dep, "malloc s8_bern_pos");
    for (int i = 0; i < cap * stride; i++) mpz_init(stk[i]);

    for (int i = 0; i <= d; i++) {
        mpz_set_ui(stk[i], 0);
        for (int j = 0; j <= i; j++) {
            mpz_bin_uiui(c_dj, (unsigned long)d, (unsigned long)j);
            mpz_divexact(scale, M, c_dj);
            mpz_bin_uiui(c_dj, (unsigned long)i, (unsigned long)j);
            mpz_mul(scale, scale, c_dj);
            mpz_mul(term, scale, a_in[lo + j]);
            mpz_add(stk[i], stk[i], term);
        }
    }
    dep[0] = 0;
    int sp = 1, ok = 1;

    mpz_t cur[40], L[40], R[40];
    for (int i = 0; i <= d; i++) { mpz_init(cur[i]); mpz_init(L[i]); mpz_init(R[i]); }

    while (sp > 0) {
        sp--;
        int k = dep[sp];
        int all_pos = 1;
        for (int i = 0; i <= d; i++) {
            mpz_set(cur[i], stk[sp * stride + i]);
            if (mpz_sgn(cur[i]) <= 0) all_pos = 0;
        }
        if (all_pos) continue;
        if (mpz_sgn(cur[0]) <= 0 || mpz_sgn(cur[d]) <= 0 || k > max_depth || sp + 2 > cap) {
            ok = 0; break;
        }
        mpz_mul_2exp(L[0], cur[0], (mp_bitcnt_t)d);
        mpz_mul_2exp(R[0], cur[d], (mp_bitcnt_t)d);
        for (int r = 1; r <= d; r++) {
            for (int i = 0; i <= d - r; i++) mpz_add(cur[i], cur[i], cur[i + 1]);
            mpz_mul_2exp(L[r], cur[0], (mp_bitcnt_t)(d - r));
            mpz_mul_2exp(R[r], cur[d - r], (mp_bitcnt_t)(d - r));
        }
        for (int i = 0; i <= d; i++) {
            mpz_set(stk[sp * stride + i], L[i]);
            mpz_set(stk[(sp + 1) * stride + i], R[d - i]);
        }
        dep[sp] = k + 1;
        dep[sp + 1] = k + 1;
        sp += 2;
    }

    for (int i = 0; i <= d; i++) { mpz_clear(cur[i]); mpz_clear(L[i]); mpz_clear(R[i]); }
    for (int i = 0; i < cap * stride; i++) mpz_clear(stk[i]);
    free(stk); free(dep);
    mpz_clear(M); mpz_clear(c_dj); mpz_clear(scale); mpz_clear(term);
    return ok;
}

static inline void s8_polyint_mpz(const int64_t b[31], mpz_t g[31]) {
    mpz_t bk, mk, prod;
    mpz_init(bk); mpz_init(mk); mpz_init(prod);
    for (int j = 0; j <= S8_DEG; j++) mpz_set_ui(g[j], 0);
    for (int k = 0; k <= S8_DEG; k++) {
        mpz_set_si(bk, (long)b[k]);
        long c_nk = s8_comb_small(S8_DEG, k);
        for (int j = k; j <= S8_DEG; j++) {
            long m_kj = c_nk * s8_comb_small(S8_DEG - k, j - k) * (((j - k) & 1) ? -1L : 1L);
            mpz_set_si(mk, m_kj);
            mpz_mul(prod, bk, mk);
            mpz_add(g[j], g[j], prod);
        }
    }
    mpz_clear(bk); mpz_clear(mk); mpz_clear(prod);
}

static inline int s8_mono_ok(const int64_t b[31]) {
    if (b[0] < 0) return 0;
    for (int k = 0; k < S8_DEG; k++) if (b[k] > b[k + 1]) return 0;
    return 1;
}

static inline int s8_cert_growth(long lam_p, long lam_q, const int64_t b[31], int64_t al) {
    if (!s8_mono_ok(b) || al < 0) return 0;
    mpz_t g[31], G[36], t;
    mpz_init(t);
    for (int i = 0; i <= S8_DEG; i++) mpz_init(g[i]);
    for (int i = 0; i <= S8_DEG + 4; i++) mpz_init(G[i]);
    s8_polyint_mpz(b, g);

    for (int j = 0; j <= S8_DEG; j++) {
        mpz_mul_si(t, g[j], lam_p); mpz_add(G[j], G[j], t);
        mpz_mul_si(t, g[j], -lam_q * 4L * j * (j - 1)); mpz_add(G[j + 1], G[j + 1], t);
        mpz_mul_si(t, g[j],  lam_q * (4L * j * (j + 1) - 16L)); mpz_add(G[j + 3], G[j + 3], t);
    }
    mpz_set_si(t, (long)al); mpz_mul_si(t, t, -16L * lam_q); mpz_add(G[3], G[3], t);
    int ok = s8_bern_pos(G, S8_DEG + 3, 24);

    for (int i = 0; i <= S8_DEG; i++) mpz_clear(g[i]);
    for (int i = 0; i <= S8_DEG + 4; i++) mpz_clear(G[i]);
    mpz_clear(t);
    return ok;
}

static inline int s8_cert_step(const int64_t b0[31], const int64_t b1[31], long de_p, long de_q) {
    if (!s8_mono_ok(b0) || !s8_mono_ok(b1)) return 0;
    mpz_t g0[31], g1[31], G[36], d[36], t;
    mpz_init(t);
    for (int i = 0; i <= S8_DEG; i++) { mpz_init(g0[i]); mpz_init(g1[i]); }
    for (int i = 0; i <= S8_DEG + 4; i++) { mpz_init(G[i]); mpz_init(d[i]); }
    s8_polyint_mpz(b0, g0); s8_polyint_mpz(b1, g1);
    for (int j = 0; j <= S8_DEG; j++) {
        mpz_sub(d[j], g1[j], g0[j]);
        mpz_mul_si(d[j], d[j], de_q);
    }

    int ok = 1;
    for (int which = 0; which < 2 && ok; which++) {
        mpz_t *g = (which == 0) ? g0 : g1;
        for (int i = 0; i <= S8_DEG + 4; i++) mpz_set(G[i], d[i]);
        for (int j = 0; j <= S8_DEG; j++) {
            mpz_mul_si(t, g[j], -de_p * 4L * j * (j - 1)); mpz_add(G[j + 1], G[j + 1], t);
            mpz_mul_si(t, g[j],  de_p * (4L * j * (j + 1) - 16L)); mpz_add(G[j + 3], G[j + 3], t);
        }
        if (!s8_bern_pos(G, S8_DEG + 3, 24)) ok = 0;
    }

    for (int i = 0; i <= S8_DEG; i++) { mpz_clear(g0[i]); mpz_clear(g1[i]); }
    for (int i = 0; i <= S8_DEG + 4; i++) { mpz_clear(G[i]); mpz_clear(d[i]); }
    mpz_clear(t);
    return ok;
}

/* Exact check g1 - g0 > 0 on [y1_p / y1_q, 1] via y = 1 - ((y1_q - y1_p)/y1_q) * u, u in [0, 1] */
static inline int s8_cert_ge(const int64_t b1[31], const int64_t b0[31], long y1_p, long y1_q) {
    mpz_t g0[31], g1[31], d[31], B[31], wn_pow, q_pow, term, c_ji;
    mpz_init(wn_pow); mpz_init(q_pow); mpz_init(term); mpz_init(c_ji);
    for (int i = 0; i <= S8_DEG; i++) {
        mpz_init(g0[i]); mpz_init(g1[i]); mpz_init(d[i]); mpz_init(B[i]);
    }
    s8_polyint_mpz(b0, g0); s8_polyint_mpz(b1, g1);
    for (int j = 0; j <= S8_DEG; j++) mpz_sub(d[j], g1[j], g0[j]);

    /* Multiply B_i = sum_{j >= i} d_j C(j, i) (-w)^i by y1_q^{S8_DEG} > 0 so B_i in Z */
    long wn = -(y1_q - y1_p);
    for (int i = 0; i <= S8_DEG; i++) {
        mpz_set_si(wn_pow, wn); mpz_pow_ui(wn_pow, wn_pow, (unsigned long)i);
        mpz_set_si(q_pow, y1_q); mpz_pow_ui(q_pow, q_pow, (unsigned long)(S8_DEG - i));
        mpz_mul(wn_pow, wn_pow, q_pow);
        mpz_set_ui(B[i], 0);
        for (int j = i; j <= S8_DEG; j++) {
            if (mpz_sgn(d[j]) == 0) continue;
            mpz_bin_uiui(c_ji, (unsigned long)j, (unsigned long)i);
            mpz_mul(term, d[j], c_ji);
            mpz_mul(term, term, wn_pow);
            mpz_add(B[i], B[i], term);
        }
    }
    int ok = s8_bern_pos(B, S8_DEG, 24);

    for (int i = 0; i <= S8_DEG; i++) {
        mpz_clear(g0[i]); mpz_clear(g1[i]); mpz_clear(d[i]); mpz_clear(B[i]);
    }
    mpz_clear(wn_pow); mpz_clear(q_pow); mpz_clear(term); mpz_clear(c_ji);
    return ok;
}

static inline void s8_bern_val_mpfr(mb_t *out, const int64_t b[31], const mb_t *R) {
    mb_t one, y, z, yp[31], zp[31], acc, den, t1, t2;
    mb_init(&one); mb_init(&y); mb_init(&z); mb_init(&acc); mb_init(&den); mb_init(&t1); mb_init(&t2);
    for (int k = 0; k <= S8_DEG; k++) { mb_init(&yp[k]); mb_init(&zp[k]); }
    mb_set_si(&one, 1); mb_set_si(&den, (long)S8_DEN);

    mb_mul(&t1, R, R); mb_div(&y, &one, &t1);
    mb_sub(&z, &one, &y);
    /* Clamp negative lower endpoint if R == 1 exactly */
    iv_t ziv; iv_init(&ziv); mb_to_iv(&ziv, &z);
    if (mpfr_sgn(ziv.lo) < 0) {
        if (mpfr_sgn(ziv.hi) <= 0) mb_set_si(&z, 0);
        else { mpfr_set_si(ziv.lo, 0, MPFR_RNDD); mb_from_iv(&z, &ziv); }
    }
    iv_clear(&ziv);

    mb_set_si(&yp[0], 1); mb_set_si(&zp[0], 1);
    for (int k = 1; k <= S8_DEG; k++) {
        mb_mul(&yp[k], &yp[k - 1], &y);
        mb_mul(&zp[k], &zp[k - 1], &z);
    }
    mb_set_si(&acc, 0);
    for (int k = 0; k <= S8_DEG; k++) {
        if (b[k] == 0) continue;
        mb_set_si(&t1, (long)b[k]);
        mb_set_si(&t2, s8_comb_small(S8_DEG, k));
        mb_mul(&t1, &t1, &t2);
        mb_mul(&t1, &t1, &yp[k]);
        mb_fma(&acc, &t1, &zp[S8_DEG - k]);
    }
    mb_div(out, &acc, &den);
    mb_up_point(out, out);

    for (int k = 0; k <= S8_DEG; k++) { mb_clear(&yp[k]); mb_clear(&zp[k]); }
    mb_clear(&one); mb_clear(&y); mb_clear(&z); mb_clear(&acc); mb_clear(&den); mb_clear(&t1); mb_clear(&t2);
}

/* Certified stage table covering all R cells and all times t in [0.005, 12.5] */
typedef struct {
    int nR;
    long R_milli[S8_MAX_NR]; /* exact R_i = R_milli[i] / 1000 */
    mb_t R_ball[S8_MAX_NR];

    int n_lib;
    long lib_lam_p[S8_MAX_LIB], lib_lam_q[S8_MAX_LIB];
    int64_t lib_b[S8_MAX_LIB][31];

    int n_stages;            /* total stages covering [0.005, 12.5] */
    int n_growth_stages;     /* stages with growth polynomial substeps */
    long t_micro[S8_MAX_STAGES + 1]; /* exact t_k = t_micro[k] / 1000000 */
    mb_t t_ball[S8_MAX_STAGES + 1];

    int has_growth[S8_MAX_STAGES];
    int NS[S8_MAX_STAGES];
    mb_t n_sub[S8_MAX_STAGES][S8_MAX_NS][S8_MAX_NR];

    int has_D[S8_MAX_STAGES + 1][S8_MAX_NR];
    int has_IJ[S8_MAX_STAGES + 1][S8_MAX_NR];
    mb_t D_val[S8_MAX_STAGES + 1][S8_MAX_NR];
    mb_t I_val[S8_MAX_STAGES + 1][S8_MAX_NR];
    mb_t J_val[S8_MAX_STAGES + 1][S8_MAX_NR];

    int has_late[S8_MAX_STAGES][S8_MAX_NR];
    mb_t n_late[S8_MAX_STAGES][S8_MAX_NR];
} s8_table_t;

/* Time-independent per-cell short-heat lemma & library evaluation cache */
typedef struct {
    int n_rh;
    mb_t rhos[16];
    s8_lemma_t Ls[16];
    mb_t lib_g[16][S8_MAX_LIB];
    mb_t L3;
} s8_cell_cache_t;

static inline void s8_cell_cache_init(s8_cell_cache_t *C, const s8_mom_t *M, const s8_table_t *T, int cell_i) {
    static const long FRS_M[16] = {10, 14, 18, 22, 26, 30, 34, 38, 42, 46, 50, 55, 60, 65, 70, 75};
    const mb_t *Rp = &T->R_ball[cell_i];
    C->n_rh = 0;
    for (int f = 0; f < 16; f++) {
        mb_init(&C->rhos[f]);
        s8_lemma_init(&C->Ls[f]);
        for (int il = 0; il < T->n_lib; il++) mb_init(&C->lib_g[f][il]);
    }
    mb_init(&C->L3);

    for (int f = 0; f < 16; f++) {
        long rm_num = T->R_milli[cell_i] * FRS_M[f];
        mb_set_frac_si(&C->rhos[C->n_rh], rm_num, 100000L);
        if (!s8_lemma_eval(&C->Ls[C->n_rh], Rp, &C->rhos[C->n_rh])) break;
        for (int il = 0; il < T->n_lib; il++)
            s8_bern_val_mpfr(&C->lib_g[C->n_rh][il], T->lib_b[il], &C->Ls[C->n_rh].Rm);
        C->n_rh++;
    }

    mb_t one, F_hi, t1, t2;
    mb_init(&one); mb_init(&F_hi); mb_init(&t1); mb_init(&t2);
    mb_set_si(&one, 1);
    if (cell_i + 1 < T->nR) {
        const mb_t *hi = &T->R_ball[cell_i + 1];
        mb_mul(&t1, hi, hi); mb_mul(&t1, &t1, &t1); mb_div(&t1, &one, &t1);
        mb_sub(&t1, &one, &t1); mb_sqrt(&F_hi, &t1);
    } else mb_set_si(&F_hi, 1);
    mb_set(&t1, Rp);
    for (int p = 0; p < 6; p++) mb_mul(&t1, &t1, Rp);
    mb_mul(&t2, &M->C3c, &F_hi); mb_div(&C->L3, &t2, &t1);
    mb_clear(&one); mb_clear(&F_hi); mb_clear(&t1); mb_clear(&t2);
}

static inline void s8_cell_cache_clear(s8_cell_cache_t *C, int n_lib) {
    for (int f = 0; f < 16; f++) {
        mb_clear(&C->rhos[f]);
        s8_lemma_clear(&C->Ls[f]);
        for (int il = 0; il < n_lib; il++) mb_clear(&C->lib_g[f][il]);
    }
    mb_clear(&C->L3);
}

static inline int s8_direct_cell_cached(const s8_mom_t *M, const s8_table_t *T,
                                        const s8_cell_cache_t *C, const mb_t exp_lam[S8_MAX_LIB],
                                        const mb_t *exp_16t, int cell_i,
                                        const mb_t *t_val, mb_t *bn_out, mb_t *bj_out) {
    static const long FRS_M[16] = {10, 14, 18, 22, 26, 30, 34, 38, 42, 46, 50, 55, 60, 65, 70, 75};
    static const long Q_PCT[4] = {55, 70, 80, 87};
    if (C->n_rh == 0) return 0;

    mb_t one, two, four, c43, sq_t, t_32, r1, c0, c1, a_v, b_v, t1, t2;
    mb_t Ms[16], I_sh[16], J_sh[16];
    mb_init(&one); mb_init(&two); mb_init(&four); mb_init(&c43);
    mb_init(&sq_t); mb_init(&t_32); mb_init(&r1); mb_init(&c0); mb_init(&c1);
    mb_init(&a_v); mb_init(&b_v); mb_init(&t1); mb_init(&t2);
    mb_set_si(&one, 1); mb_set_si(&two, 2); mb_set_si(&four, 4); mb_set_frac_si(&c43, 4, 3);
    for (int j = 0; j < C->n_rh; j++) {
        mb_init(&Ms[j]); mb_init(&I_sh[j]); mb_init(&J_sh[j]);
        mb_set(&Ms[j], exp_16t);
        for (int il = 0; il < T->n_lib; il++) {
            mb_mul(&t1, &exp_lam[il], &C->lib_g[j][il]);
            mb_add(&t1, &one, &t1);
            mb_up_point(&t1, &t1);
            mb_min(&Ms[j], &Ms[j], &t1);
        }
        if (j > 0) mb_max(&Ms[j], &Ms[j], &Ms[j - 1]);
    }

    s8_shells(M, C->Ls, C->rhos, Ms, C->n_rh, t_val, I_sh, J_sh);
    mb_sqrt(&sq_t, t_val);
    mb_mul(&t_32, t_val, &sq_t);

    int have = 0;
    for (int j = 0; j < C->n_rh; j++) {
        if (j < C->n_rh - 1) {
            mb_mul(&t1, &C->rhos[j], &C->rhos[j]);
            mb_mul(&t2, &four, t_val);
            if (mb_gt_strict(&t2, &t1)) continue;
        }
        for (int iq = 0; iq < 4; iq++) {
            long r1_num = T->R_milli[cell_i] * FRS_M[j] * Q_PCT[iq];
            mb_set_frac_si(&r1, r1_num, 10000000L);
            s8_cut(M, &C->Ls[j], &r1, &C->rhos[j], t_val, 50, &c0, &c1);

            mb_mul(&t1, &two, &C->L3); mb_fma(&c0, &t1, &sq_t);
            mb_mul(&a_v, &Ms[j], &c0); mb_add(&a_v, &a_v, &I_sh[j]); mb_up_point(&a_v, &a_v);

            mb_mul(&t1, &c43, &C->L3); mb_fma(&c1, &t1, &t_32);
            mb_mul(&b_v, &Ms[j], &c1); mb_add(&b_v, &b_v, &J_sh[j]); mb_up_point(&b_v, &b_v);

            if (!have) { mb_set(bn_out, &a_v); mb_set(bj_out, &b_v); have = 1; }
            else { mb_min(bn_out, bn_out, &a_v); mb_min(bj_out, bj_out, &b_v); }
        }
    }

    for (int j = 0; j < C->n_rh; j++) {
        mb_clear(&Ms[j]); mb_clear(&I_sh[j]); mb_clear(&J_sh[j]);
    }
    mb_clear(&one); mb_clear(&two); mb_clear(&four); mb_clear(&c43);
    mb_clear(&sq_t); mb_clear(&t_32); mb_clear(&r1); mb_clear(&c0); mb_clear(&c1);
    mb_clear(&a_v); mb_clear(&b_v); mb_clear(&t1); mb_clear(&t2);
    return have;
}

/* Late basis functions (PROOF.md Section 4b): type 0='1', 1='b'(k,c), 2='p'(kap_milli, q_milli) */
typedef struct {
    int type, k, c;
    long kap_m, q_m, rate_u; /* kap = kap_m/1000, q = q_m/1000, rate = rate_u/100000 */
    mb_t rate_b;
} s8_lfun_t;

static inline void s8_ratioB_mpfr(mb_t *out, int k, int c, const mb_t *u) {
    mb_t one, u2, u3, v, v2, t1, t2;
    mb_init(&one); mb_init(&u2); mb_init(&u3); mb_init(&v); mb_init(&v2); mb_init(&t1); mb_init(&t2);
    mb_set_si(&one, 1);
    mb_mul(&u2, u, u); mb_mul(&u3, &u2, u);
    mb_set_si(&t1, (long)c * c); mb_mul(&t1, &t1, u); mb_add(&t1, &one, &t1);
    mb_div(&v, &one, &t1); mb_mul(&v2, &v, &v);

    /* (1 - u^2)*(4*k*(k+1)*u*v^2 - 2*k*u*v) - 6*k*u*v - 2*k*u^3*v */
    mb_set_si(&t1, 4L * k * (k + 1)); mb_mul(&t1, &t1, u); mb_mul(&t1, &t1, &v2);
    mb_set_si(&t2, 2L * k); mb_mul(&t2, &t2, u); mb_mul(&t2, &t2, &v);
    mb_sub(&t1, &t1, &t2);
    mb_sub(&t2, &one, &u2); mb_mul(out, &t2, &t1);

    mb_set_si(&t1, 6L * k); mb_mul(&t1, &t1, u); mb_mul(&t1, &t1, &v);
    mb_sub(out, out, &t1);
    mb_set_si(&t1, 2L * k); mb_mul(&t1, &t1, &u3); mb_mul(&t1, &t1, &v);
    mb_sub(out, out, &t1);

    mb_clear(&one); mb_clear(&u2); mb_clear(&u3); mb_clear(&v); mb_clear(&v2); mb_clear(&t1); mb_clear(&t2);
}

static inline void s8_ratioP_mpfr(mb_t *out, long kap_m, long q_m, const mb_t *y) {
    mb_t one, three, kap, q, S, y2, y4, y5, t1, t2;
    mb_init(&one); mb_init(&three); mb_init(&kap); mb_init(&q); mb_init(&S);
    mb_init(&y2); mb_init(&y4); mb_init(&y5); mb_init(&t1); mb_init(&t2);
    mb_set_si(&one, 1); mb_set_si(&three, 3);
    mb_set_frac_si(&kap, kap_m, 1000L); mb_set_frac_si(&q, q_m, 1000L);
    mb_set(&S, &kap); mb_fma(&S, &q, y);
    mb_mul(&y2, y, y); mb_mul(&y4, &y2, &y2); mb_mul(&y5, &y4, y);

    mb_mul(&t1, &S, &S); mb_fma(&t1, &q, &y2);
    mb_sub(&t2, &one, &y4); mb_mul(out, &t2, &t1);
    mb_mul(&t1, &three, y); mb_add(&t1, &t1, &y5); mb_mul(&t1, &t1, &S);
    mb_sub(out, out, &t1);

    mb_clear(&one); mb_clear(&three); mb_clear(&kap); mb_clear(&q); mb_clear(&S);
    mb_clear(&y2); mb_clear(&y4); mb_clear(&y5); mb_clear(&t1); mb_clear(&t2);
}

static inline void s8_lfun_val_mpfr(mb_t *out, const s8_lfun_t *f, const mb_t *R) {
    if (f->type == 0) { mb_set_si(out, 1); return; }
    mb_t one, t1, t2; mb_init(&one); mb_init(&t1); mb_init(&t2); mb_set_si(&one, 1);
    if (f->type == 1) {
        mb_mul(&t1, R, R); mb_set_si(&t2, (long)f->c * f->c); mb_add(&t1, &t1, &t2);
        mb_set_si(&t2, 1);
        for (int p = 0; p < f->k; p++) mb_mul(&t2, &t2, &t1);
        mb_div(out, &one, &t2);
    } else {
        mb_set_frac_si(&t1, -f->kap_m, 1000L); mb_mul(&t1, &t1, R); mb_exp(&t1, &t1);
        mb_log(&t2, R);
        mb_t qn; mb_init(&qn); mb_set_frac_si(&qn, -f->q_m, 1000L);
        mb_mul(&t2, &t2, &qn); mb_exp(&t2, &t2);
        mb_mul(out, &t1, &t2);
        mb_clear(&qn);
    }
    mb_clear(&one); mb_clear(&t1); mb_clear(&t2);
}

static inline int s8_check_lfun_mpfr(const s8_lfun_t *f) {
    if (f->type == 0) return (f->rate_u * 4096L > 16L * 100000L) ? 1 : 0;
    double st_a[4096], st_b[4096];
    const int n0 = 2048;
    double top = (f->type == 1) ? (1.0 / 16.0) : 1.0;
    int sp = 0;
    for (int i = 0; i < n0; i++) {
        st_a[sp] = top * (double)i / (double)n0;
        st_b[sp] = top * (double)(i + 1) / (double)n0;
        sp++;
    }
    mb_t U, g, sxtn, c005, t1, t2;
    iv_t uiv; iv_init(&uiv);
    mb_init(&U); mb_init(&g); mb_init(&sxtn); mb_init(&c005); mb_init(&t1); mb_init(&t2);
    mb_set_si(&sxtn, 16); mb_set_frac_si(&c005, 1, 20);
    int good = 1;
    while (sp > 0 && good) {
        sp--;
        double a = st_a[sp], b = st_b[sp];
        mpfr_set_d(uiv.lo, a, MPFR_RNDD);
        mpfr_set_d(uiv.hi, b, MPFR_RNDU);
        mb_from_iv(&U, &uiv);
        if (f->type == 1) {
            s8_ratioB_mpfr(&t1, f->k, f->c, &U);
            mb_mul(&t2, &U, &U); mb_mul(&t2, &t2, &U); mb_mul(&t2, &t2, &sxtn);
            mb_sub(&g, &f->rate_b, &t1); mb_sub(&g, &g, &t2);
        } else {
            s8_ratioP_mpfr(&t1, f->kap_m, f->q_m, &U);
            mb_mul(&t2, &U, &U); mb_mul(&t2, &t2, &U); mb_mul(&t2, &t2, &t2); mb_mul(&t2, &t2, &sxtn);
            mb_sub(&g, &f->rate_b, &t1); mb_sub(&g, &g, &t2); mb_sub(&g, &g, &c005);
        }
        if (!mb_gt_zero(&g)) {
            if (b - a < 1e-7 || sp + 2 >= 4096) good = 0;
            else {
                double m = 0.5 * (a + b);
                st_a[sp] = a; st_b[sp] = m; sp++;
                st_a[sp] = m; st_b[sp] = b; sp++;
            }
        }
    }
    iv_clear(&uiv);
    mb_clear(&U); mb_clear(&g); mb_clear(&sxtn); mb_clear(&c005); mb_clear(&t1); mb_clear(&t2);
    return good;
}

#endif /* G2_STEP08_GROWTH_LATE_MPFR_H */
