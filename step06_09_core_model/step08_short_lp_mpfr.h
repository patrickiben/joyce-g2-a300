#ifndef G2_STEP08_SHORT_LP_MPFR_H
#define G2_STEP08_SHORT_LP_MPFR_H

/*
 * Step 8 Outward-Rounded 192-bit MPFR Local Curvature / Short-Heat Parametrix Bounds
 * (short.py) + Self-Contained Revised Dual Simplex LP Candidate Generator (for c >= 0).
 * Reads certified exact rational moments from data/step06_08_exact_a300.dat (zero receipts).
 * Note: LP floats are used strictly to propose candidate integers / weights, every single
 * one of which is subsequently verified by exact GMP mpz_t Bernstein subdivision or MPFR-192.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <gmp.h>
#include "../common/mpfr_ball.h"

/* Order: 0:r4d2Q2(q=4), 1:r3dQ2(q=3), 2:r2Q2(q=2), 3:r2d2Q0(q=2), 4:rdQ0(q=1), 5:Q0(q=0), 6:r2Q0(q=2) */
typedef struct {
    mb_t c7, q2, C3c;
    int q_ord[7];
    mb_t ms[7][5];
    mb_t FULL[7];
    mb_t mo_Q2, mo_dQ2, mo_Q0, mo_dQ0;
} s8_mom_t;

static inline void s8_mb_set_mpq_up(mb_t *r, const mpq_t q) {
    iv_t iv; iv_init(&iv);
    mpfr_set_q(iv.lo, q, MPFR_RNDD);
    mpfr_set_q(iv.hi, q, MPFR_RNDU);
    mb_from_iv(r, &iv);
    mb_up_point(r, r);
    iv_clear(&iv);
}

static inline void s8_mb_lo_point(mb_t *r, const mb_t *a) {
    iv_t iv; iv_init(&iv);
    mb_to_iv(&iv, a);
    mpfr_set(r->mid, iv.lo, MPFR_RNDD);
    mpfr_set_si(r->rad, 0, MPFR_RNDU);
    iv_clear(&iv);
}

static inline void s8_ERk(mb_t *out, int k) {
    long v = 1L;
    for (int j = 0; j < k; j++) v *= 2L * (4L + 2L * j);
    mb_set_si(out, v);
}

static inline void s8_QG(mb_t *out, int m, const mb_t *u) {
    mb_t t, s, neg_u, eu, tmp;
    mb_init(&t); mb_init(&s); mb_init(&neg_u); mb_init(&eu); mb_init(&tmp);
    mb_set_si(&t, 1); mb_set_si(&s, 1);
    for (int i = 1; i < m; i++) {
        mb_mul(&t, &t, u);
        mb_set_si(&tmp, i);
        mb_div(&t, &t, &tmp);
        mb_add(&s, &s, &t);
    }
    mb_neg(&neg_u, u);
    mb_exp(&eu, &neg_u);
    mb_mul(out, &s, &eu);
    mb_clear(&t); mb_clear(&s); mb_clear(&neg_u); mb_clear(&eu); mb_clear(&tmp);
}

static inline void s8_tail(mb_t *out, const s8_mom_t *M, int idx, const mb_t *u_opt) {
    int q = M->q_ord[idx];
    mb_t best, erk, qg, v;
    mb_init(&best); mb_init(&erk); mb_init(&qg); mb_init(&v);
    for (int j = 0; j <= q; j++) {
        s8_ERk(&erk, q - j);
        if (u_opt != NULL) {
            s8_QG(&qg, q - j + 2, u_opt);
            mb_mul(&erk, &erk, &qg);
        }
        mb_sqrt(&v, &erk);
        mb_mul(&v, &v, &M->ms[idx][j]);
        mb_up_point(&v, &v);
        if (j == 0) mb_set(&best, &v);
        else mb_min(&best, &best, &v);
    }
    mb_up_point(out, &best);
    mb_clear(&best); mb_clear(&erk); mb_clear(&qg); mb_clear(&v);
}

/* Order-12 Taylor jet of f(u) = u^6 * exp(-u^2) * sqrt((25/81)*u^4 - (7/9)*u^2 + 49/36). */
static inline void s8_c7_jet12(iv_t out[13], const iv_t *u_iv) {
    iv_t u2[13], u4[13], u6[13], Qj[13], sq[13], Ej[13], prod[13];
    iv_t c25_81, c7_9, c49_36, two, acc, t1, t2;
    for (int k = 0; k <= 12; k++) {
        iv_init(&u2[k]); iv_init(&u4[k]); iv_init(&u6[k]);
        iv_init(&Qj[k]); iv_init(&sq[k]); iv_init(&Ej[k]); iv_init(&prod[k]);
        iv_set_si(&u2[k], 0); iv_set_si(&u4[k], 0); iv_set_si(&u6[k], 0);
        iv_set_si(&Qj[k], 0); iv_set_si(&sq[k], 0); iv_set_si(&Ej[k], 0); iv_set_si(&prod[k], 0);
    }
    iv_init(&c25_81); iv_init(&c7_9); iv_init(&c49_36); iv_init(&two);
    iv_init(&acc); iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&c25_81, 25, 81); iv_set_frac_si(&c7_9, 7, 9);
    iv_set_frac_si(&c49_36, 49, 36); iv_set_si(&two, 2);

    /* u2 = u^2: c0 = u^2, c1 = 2*u, c2 = 1 */
    iv_sqr(&u2[0], u_iv); iv_mul(&u2[1], &two, u_iv); iv_set_si(&u2[2], 1);
    /* u4 = u2 * u2, u6 = u4 * u2 */
    for (int k = 0; k <= 4; k++)
        for (int j = 0; j <= k; j++) { iv_mul(&t1, &u2[j], &u2[k - j]); iv_add(&u4[k], &u4[k], &t1); }
    for (int k = 0; k <= 6; k++)
        for (int j = 0; j <= k; j++) { iv_mul(&t1, &u4[j], &u2[k - j]); iv_add(&u6[k], &u6[k], &t1); }
    /* Q = (25/81)*u4 - (7/9)*u2 + 49/36 */
    for (int k = 0; k <= 4; k++) {
        iv_mul(&t1, &c25_81, &u4[k]); iv_mul(&t2, &c7_9, &u2[k]); iv_sub(&Qj[k], &t1, &t2);
    }
    iv_add(&Qj[0], &Qj[0], &c49_36);
    iv_require(mpfr_sgn(Qj[0].lo) > 0, "s8_c7_jet12 Q(u^2) > 0");

    /* sq = sqrt(Q) via 2 * s0 * sk = Qk - sum_{j=1}^{k-1} sj * s_{k-j} */
    iv_sqrt(&sq[0], &Qj[0]);
    iv_mul(&t2, &two, &sq[0]);
    for (int k = 1; k <= 12; k++) {
        iv_set(&acc, &Qj[k]);
        for (int j = 1; j < k; j++) { iv_mul(&t1, &sq[j], &sq[k - j]); iv_sub(&acc, &acc, &t1); }
        iv_div(&sq[k], &acc, &t2);
    }

    /* E = exp(-u^2) via k * Ek = -2*u * E_{k-1} - 2 * E_{k-2} */
    iv_neg(&t1, &u2[0]); iv_exp(&Ej[0], &t1);
    iv_neg(&t2, &u2[1]); /* -2*u */
    for (int k = 1; k <= 12; k++) {
        iv_mul(&acc, &t2, &Ej[k - 1]);
        if (k >= 2) { iv_mul(&t1, &two, &Ej[k - 2]); iv_sub(&acc, &acc, &t1); }
        iv_set_si(&t1, k); iv_div(&Ej[k], &acc, &t1);
    }

    /* prod = u6 * E, out = prod * sq */
    for (int k = 0; k <= 12; k++)
        for (int j = 0; j <= k && j <= 6; j++) { iv_mul(&t1, &u6[j], &Ej[k - j]); iv_add(&prod[k], &prod[k], &t1); }
    for (int k = 0; k <= 12; k++) {
        iv_set_si(&out[k], 0);
        for (int j = 0; j <= k; j++) { iv_mul(&t1, &prod[j], &sq[k - j]); iv_add(&out[k], &out[k], &t1); }
    }

    for (int k = 0; k <= 12; k++) {
        iv_clear(&u2[k]); iv_clear(&u4[k]); iv_clear(&u6[k]);
        iv_clear(&Qj[k]); iv_clear(&sq[k]); iv_clear(&Ej[k]); iv_clear(&prod[k]);
    }
    iv_clear(&c25_81); iv_clear(&c7_9); iv_clear(&c49_36); iv_clear(&two);
    iv_clear(&acc); iv_clear(&t1); iv_clear(&t2);
}

/* Outward-rounded 192-bit MPFR certification of c_7 <= c7_cap_q (< 10^-29 enclosure width). */
static inline void s8_certify_c7_cap(const mpq_t c7_cap_q) {
    const int N_PAN = 2048;
    iv_t h, hpow[14], total, u_mid, u_pan, fj_mid[13], fj_iv[13], tail, pref, pi_iv, t1, t2;
    iv_init(&h); iv_init(&total); iv_init(&u_mid); iv_init(&u_pan);
    iv_init(&tail); iv_init(&pref); iv_init(&pi_iv); iv_init(&t1); iv_init(&t2);
    for (int k = 0; k <= 13; k++) iv_init(&hpow[k]);
    for (int k = 0; k <= 12; k++) { iv_init(&fj_mid[k]); iv_init(&fj_iv[k]); }

    /* Panel half-width h = 12 / (2 * 2048) = 3/1024 (exact dyadic) */
    iv_set_frac_si(&h, 3, 1024);
    iv_set_si(&hpow[0], 1);
    for (int k = 1; k <= 13; k++) iv_mul(&hpow[k], &hpow[k - 1], &h);

    iv_set_si(&total, 0);
    for (int i = 0; i < N_PAN; i++) {
        iv_set_frac_si(&u_mid, 3L * (2L * i + 1L), 1024L);
        iv_set_frac_si(&t1, 3L * (2L * i), 1024L);
        iv_set_frac_si(&t2, 3L * (2L * i + 2L), 1024L);
        mpfr_set(u_pan.lo, t1.lo, MPFR_RNDD);
        mpfr_set(u_pan.hi, t2.hi, MPFR_RNDU);
        s8_c7_jet12(fj_mid, &u_mid);
        s8_c7_jet12(fj_iv, &u_pan);
        for (int k = 0; k <= 10; k += 2) {
            iv_set_frac_si(&t1, 2, k + 1);
            iv_mul(&t1, &t1, &hpow[k + 1]);
            iv_mul(&t1, &t1, &fj_mid[k]);
            iv_add(&total, &total, &t1);
        }
        iv_set_frac_si(&t1, 2, 13);
        iv_mul(&t1, &t1, &hpow[13]);
        iv_mul(&t1, &t1, &fj_iv[12]);
        iv_add(&total, &total, &t1);
    }

    /* Analytic tail on [12, inf): (5/18) * (144^4 + 4*144^3 + 12*144^2 + 24*144 + 24) * exp(-144) */
    iv_set_si(&t1, -144); iv_exp(&t1, &t1);
    {
        /* Exact Horner evaluation of w^4 + 4*w^3 + 12*w^2 + 24*w + 24 at w = 144 (== 442177944) */
        iv_t w_iv, c_iv;
        iv_init(&w_iv); iv_init(&c_iv);
        iv_set_si(&w_iv, 144L);
        iv_set_si(&t2, 148L); /* w + 4 */
        iv_mul(&t2, &t2, &w_iv); iv_set_si(&c_iv, 12L); iv_add(&t2, &t2, &c_iv);
        iv_mul(&t2, &t2, &w_iv); iv_set_si(&c_iv, 24L); iv_add(&t2, &t2, &c_iv);
        iv_mul(&t2, &t2, &w_iv); iv_add(&t2, &t2, &c_iv);
        iv_require(mpfr_cmp_si(t2.lo, 442177944L) == 0 && mpfr_cmp_si(t2.hi, 442177944L) == 0,
                   "s8_certify_c7_cap: exact tail polynomial == 442177944");
        iv_clear(&w_iv); iv_clear(&c_iv);
    }
    iv_mul(&tail, &t1, &t2);
    iv_set_frac_si(&t1, 5, 18); iv_mul(&tail, &tail, &t1);
    iv_add(&total, &total, &tail);

    iv_pi(&pi_iv); iv_sqrt(&t1, &pi_iv);
    iv_set_frac_si(&t2, 16, 15); iv_div(&pref, &t2, &t1);
    iv_mul(&total, &pref, &total);
    iv_require(mpfr_cmp_q(total.hi, c7_cap_q) <= 0, "s8_certify_c7_cap: certified c7 exceeds C7_CAP_Q");

    for (int k = 0; k <= 12; k++) { iv_clear(&fj_mid[k]); iv_clear(&fj_iv[k]); }
    for (int k = 0; k <= 13; k++) iv_clear(&hpow[k]);
    iv_clear(&h); iv_clear(&total); iv_clear(&u_mid); iv_clear(&u_pan);
    iv_clear(&tail); iv_clear(&pref); iv_clear(&pi_iv); iv_clear(&t1); iv_clear(&t2);
}

static inline void s8_moments_load(s8_mom_t *M, const char *dat_path) {
    static const int Q_ORD[7] = {4, 3, 2, 2, 1, 0, 2};
    static const char *NMS[7] = {"r4d2Q2", "r3dQ2", "r2Q2", "r2d2Q0", "rdQ0", "Q0", "r2Q0"};
    mb_init(&M->c7); mb_init(&M->q2); mb_init(&M->C3c);
    mb_init(&M->mo_Q2); mb_init(&M->mo_dQ2); mb_init(&M->mo_Q0); mb_init(&M->mo_dQ0);
    for (int i = 0; i < 7; i++) {
        M->q_ord[i] = Q_ORD[i];
        mb_init(&M->FULL[i]);
        for (int j = 0; j < 5; j++) mb_init(&M->ms[i][j]);
    }

    FILE *fp = fopen(dat_path, "r");
    iv_require(fp != NULL, "s8_moments_load: cannot open step06_08_exact_a300.dat");
    int got_c7 = 0, got_q2 = 0, got_c3 = 0, got_ms[7][5] = {{0}}, got_aux[4] = {0};
    char key[128], val[512];
    mpq_t qv, c7_q; mpq_init(qv); mpq_init(c7_q);
    while (fscanf(fp, "%127s %511s", key, val) == 2) {
        if (mpq_set_str(qv, val, 10) != 0) continue;
        mpq_canonicalize(qv);
        if (strcmp(key, "C7_CAP_Q") == 0) { s8_mb_set_mpq_up(&M->c7, qv); mpq_set(c7_q, qv); got_c7 = 1; }
        else if (strcmp(key, "Q2_POLE_CAP_Q") == 0) { s8_mb_set_mpq_up(&M->q2, qv); got_q2 = 1; }
        else if (strcmp(key, "C3_CUBIC_CAP_Q") == 0) { s8_mb_set_mpq_up(&M->C3c, qv); got_c3 = 1; }
        else if (strcmp(key, "MOM_STANDARD_Q2_0_Q") == 0) { s8_mb_set_mpq_up(&M->mo_Q2, qv); got_aux[0] = 1; }
        else if (strcmp(key, "MOM_STANDARD_dQ2_0_Q") == 0) { s8_mb_set_mpq_up(&M->mo_dQ2, qv); got_aux[1] = 1; }
        else if (strcmp(key, "MOM_STANDARD_Q0_0_Q") == 0) {
            s8_mb_set_mpq_up(&M->mo_Q0, qv); got_aux[2] = 1;
            s8_mb_set_mpq_up(&M->ms[5][0], qv); got_ms[5][0] = 1;
        }
        else if (strcmp(key, "MOM_STANDARD_dQ0_0_Q") == 0) { s8_mb_set_mpq_up(&M->mo_dQ0, qv); got_aux[3] = 1; }
        else {
            for (int i = 0; i < 7; i++) {
                for (int j = 0; j <= Q_ORD[i]; j++) {
                    char want[128];
                    snprintf(want, sizeof(want), "MOM_STANDARD_%s_%d_Q", NMS[i], 2 * j);
                    if (strcmp(key, want) == 0) {
                        s8_mb_set_mpq_up(&M->ms[i][j], qv);
                        got_ms[i][j] = 1;
                    }
                }
            }
        }
    }
    fclose(fp);
    iv_require(got_c7 && got_q2 && got_c3 && got_aux[0] && got_aux[1] && got_aux[2] && got_aux[3],
               "s8_moments_load missing core caps");
    s8_certify_c7_cap(c7_q);
    mpq_clear(qv); mpq_clear(c7_q);
    for (int i = 0; i < 7; i++) {
        for (int j = 0; j <= Q_ORD[i]; j++)
            iv_require(got_ms[i][j], "s8_moments_load missing MOM_STANDARD entry");
        s8_tail(&M->FULL[i], M, i, NULL);
    }
}

static inline void s8_moments_clear(s8_mom_t *M) {
    mb_clear(&M->c7); mb_clear(&M->q2); mb_clear(&M->C3c);
    mb_clear(&M->mo_Q2); mb_clear(&M->mo_dQ2); mb_clear(&M->mo_Q0); mb_clear(&M->mo_dQ0);
    for (int i = 0; i < 7; i++) {
        mb_clear(&M->FULL[i]);
        for (int j = 0; j < 5; j++) mb_clear(&M->ms[i][j]);
    }
}

static inline void s8_Rmin(mb_t *out, const mb_t *Rp, const mb_t *rho, int n_steps) {
    mb_t one_b, st, d, hi, lo, g, t1, t2;
    mb_init(&one_b); mb_init(&st); mb_init(&d); mb_init(&hi);
    mb_init(&lo); mb_init(&g); mb_init(&t1); mb_init(&t2);
    mb_set_si(&one_b, 1); mb_set_si(&d, 0);
    mb_sub(&t1, Rp, &one_b);
    if (!mb_gt_zero(&t1)) { mb_set_si(out, 1); goto done_rmin; }
    mb_set_si(&t2, n_steps); mb_div(&st, &t1, &t2);

    for (int k = 0; k < n_steps; k++) {
        mb_set_si(&t1, k); mb_mul(&t1, &st, &t1); mb_sub(&hi, Rp, &t1);
        mb_set_si(&t1, k + 1); mb_mul(&t1, &st, &t1); mb_sub(&lo, Rp, &t1);
        if (!mb_gt_strict(&lo, &one_b)) { mb_set_si(out, 1); goto done_rmin; }
        mb_mul(&t1, &hi, &hi); mb_mul(&t1, &t1, &t1);
        mb_div(&t1, &one_b, &t1); mb_sub(&t1, &one_b, &t1);
        mb_sqrt(&t1, &t1); mb_div(&g, &st, &t1);
        mb_add(&t2, &d, &g);
        if (mb_le_cert(rho, &t2)) {
            s8_mb_lo_point(out, &lo);
            goto done_rmin;
        }
        mb_set(&d, &t2);
    }
    mb_set_si(out, 1);
done_rmin:
    mb_clear(&one_b); mb_clear(&st); mb_clear(&d); mb_clear(&hi);
    mb_clear(&lo); mb_clear(&g); mb_clear(&t1); mb_clear(&t2);
}

typedef struct {
    int ok;
    mb_t Rm, sc, co[6], co5;
} s8_lemma_t;

static inline void s8_lemma_init(s8_lemma_t *L) {
    L->ok = 0;
    mb_init(&L->Rm); mb_init(&L->sc); mb_init(&L->co5);
    for (int i = 0; i < 6; i++) mb_init(&L->co[i]);
}

static inline void s8_lemma_clear(s8_lemma_t *L) {
    mb_clear(&L->Rm); mb_clear(&L->sc); mb_clear(&L->co5);
    for (int i = 0; i < 6; i++) mb_clear(&L->co[i]);
}

static inline int s8_lemma_eval(s8_lemma_t *L, const mb_t *Rp, const mb_t *rho) {
    L->ok = 0;
    mb_t one, two, three, five, six, eight, twlv, z, zz, c79, K, s3, r18;
    mb_t k1, k2, w, sg, x, de, y, rho2, ch, eps, eta, al, at, a3, etaA;
    mb_t u, cth, cA, T1, U, den, den3, Dth, T2, bb, ze, c1, t1, t2, t3;
    mb_init(&one); mb_init(&two); mb_init(&three); mb_init(&five); mb_init(&six);
    mb_init(&eight); mb_init(&twlv); mb_init(&z); mb_init(&zz); mb_init(&c79);
    mb_init(&K); mb_init(&s3); mb_init(&r18); mb_init(&k1); mb_init(&k2);
    mb_init(&w); mb_init(&sg); mb_init(&x); mb_init(&de); mb_init(&y); mb_init(&rho2);
    mb_init(&ch); mb_init(&eps); mb_init(&eta); mb_init(&al); mb_init(&at); mb_init(&a3);
    mb_init(&etaA); mb_init(&u); mb_init(&cth); mb_init(&cA); mb_init(&T1); mb_init(&U);
    mb_init(&den); mb_init(&den3); mb_init(&Dth); mb_init(&T2); mb_init(&bb);
    mb_init(&ze); mb_init(&c1); mb_init(&t1); mb_init(&t2); mb_init(&t3);

    mb_set_si(&one, 1); mb_set_si(&two, 2); mb_set_si(&three, 3); mb_set_si(&five, 5);
    mb_set_si(&six, 6); mb_set_si(&eight, 8); mb_set_si(&twlv, 12);
    mb_set_frac_si(&c79, 7, 9);
    mb_sqrt(&s3, &three); mb_set_si(&t1, 18); mb_sqrt(&r18, &t1);

    s8_Rmin(&L->Rm, Rp, rho, 400);
    mb_mul(&t1, &L->Rm, &L->Rm); mb_mul(&t2, &t1, &t1); mb_div(&z, &one, &t2);
    mb_mul(&t2, &t2, &t1); mb_div(&K, &eight, &t2);
    if (!mb_gt_strict(&c79, &z)) mb_set(&zz, &c79); else mb_set(&zz, &z);

    mb_div(&t1, &two, &three); mb_sqrt(&t1, &t1);
    mb_sub(&t2, &one, &zz); mb_set_si(&t3, 5760); mb_mul(&t2, &t2, &t3);
    mb_mul(&t3, &zz, &zz); mb_mul(&t3, &t3, &zz); mb_mul(&t2, &t2, &t3);
    mb_sqrt(&t3, &zz); mb_mul(&t2, &t2, &t3); mb_sqrt(&t2, &t2);
    mb_mul(&k1, &t1, &t2);

    mb_mul(&t2, &z, &z);
    mb_set_si(&t3, 29); mb_mul(&t3, &t3, &t2);
    mb_set_si(&u, 48); mb_mul(&u, &u, &z); mb_sub(&t3, &t3, &u);
    mb_set_si(&u, 21); mb_add(&t3, &t3, &u);
    mb_set_si(&u, 23040); mb_mul(&t3, &t3, &u); mb_sqrt(&t3, &t3);
    mb_mul(&k2, &t1, &t3); mb_mul(&k2, &k2, &t2);

    mb_div(&t1, &K, &two); mb_sqrt(&w, &t1);
    mb_mul(&t1, &w, rho); mb_sinh(&t2, &t1); mb_div(&sg, &t2, &t1);
    mb_mul(&rho2, rho, rho);
    mb_mul(&t1, &K, &sg); mb_div(&x, &t1, &twlv);
    mb_mul(&de, &x, &rho2);
    mb_mul(&t1, &x, &x); mb_mul(&t1, &t1, &rho2);
    mb_mul(&y, &two, &x); mb_add(&y, &y, &t1);

    mb_mul(&t1, &y, &rho2); mb_sub(&t1, &one, &t1);
    mb_sub(&t2, &one, &de);
    if (!mb_gt_zero(&t1) || !mb_gt_zero(&t2)) goto done_lem;
    mb_mul(&t3, &K, &sg); mb_div(&t3, &t3, &six); mb_mul(&t3, &t3, &rho2); mb_div(&t3, &t3, &t2);
    if (!mb_gt_strict(&one, &t3)) goto done_lem;

    mb_div(&ch, &y, &t1);
    mb_set_si(&t3, 80); mb_div(&eps, &k2, &t3);
    mb_div(&t3, &K, &two); mb_mul(&t3, &t3, &t3); mb_mul(&t3, &t3, &sg);
    mb_set_si(&u, 120); mb_div(&t3, &t3, &u); mb_add(&eps, &eps, &t3);

    mb_mul(&eta, &two, &eps); mb_fma(&eta, &x, &x);
    mb_mul(&t3, &y, &y); mb_div(&t3, &t3, &t1); mb_add(&eta, &eta, &t3);

    mb_add(&t3, &one, &de);
    mb_div(&t1, &K, &two); mb_mul(&al, &t1, &t3); mb_div(&at, &al, &two);
    mb_mul(&t1, &K, &x); mb_set_si(&u, 4); mb_div(&a3, &t1, &u);
    mb_div(&t1, &k2, &eight); mb_add(&a3, &a3, &t1);
    mb_mul(&etaA, &ch, &al); mb_add(&etaA, &etaA, &a3);

    mb_div(&t1, &K, &eight); mb_mul(&t1, &t1, &rho2); mb_sub(&den3, &three, &t1);
    mb_div(&t1, &K, &twlv);  mb_mul(&t1, &t1, &rho2); mb_sub(&den, &five, &t1);
    if (!mb_gt_zero(&den3) || !mb_gt_zero(&den)) goto done_lem;

    mb_set_si(&t1, 4); mb_div(&u, &K, &t1); mb_mul(&u, &u, &t3);
    mb_mul(&t1, &t3, &t3); mb_mul(&t1, &t1, &k1); mb_mul(&t1, &t1, rho);
    mb_div(&t1, &t1, &six); mb_add(&u, &u, &t1);
    mb_div(&t1, &K, &two); mb_mul(&t1, &t1, &at); mb_mul(&t1, &t1, &t3); mb_fma(&u, &t1, &rho2);
    mb_add(&t1, &u, &at); mb_div(&cth, &t1, &den3);

    mb_div(&cA, &K, &two); mb_mul(&cA, &cA, &t3);
    mb_set_si(&t1, 4); mb_div(&t1, &K, &t1); mb_mul(&t1, &t1, &cth); mb_fma(&cA, &t1, &rho2);
    mb_mul(&t1, &t3, &t3); mb_mul(&t1, &t1, &k1); mb_mul(&t1, &t1, rho);
    mb_div(&t1, &t1, &three); mb_add(&cA, &cA, &t1);
    mb_set_frac_si(&t1, 3, 4); mb_mul(&t1, &t1, &K); mb_mul(&t1, &t1, &al);
    mb_mul(&t1, &t1, &t3); mb_fma(&cA, &t1, &rho2);

    mb_set_frac_si(&t1, 3, 8); mb_mul(&t1, &t1, &K); mb_mul(&T1, &t1, &x);
    mb_set_frac_si(&t1, 3, 2); mb_mul(&t1, &t1, &K); mb_mul(&t1, &t1, &at); mb_mul(&U, &t1, &t3);
    mb_set_frac_si(&t1, 3, 10); mb_mul(&t1, &t1, &y); mb_mul(&t1, &t1, &k1); mb_fma(&U, &t1, rho);
    mb_div(&t1, &K, &twlv); mb_mul(&t1, &t1, &r18); mb_mul(&t1, &t1, &eps); mb_fma(&U, &t1, &rho2);
    mb_add(&t1, &U, &T1); mb_div(&Dth, &t1, &den);

    mb_set_frac_si(&t1, 9, 4); mb_mul(&t1, &t1, &K); mb_mul(&t1, &t1, &al); mb_mul(&T2, &t1, &t3);
    mb_set_frac_si(&t1, 3, 5); mb_mul(&t1, &t1, &y); mb_mul(&t1, &t1, &k1); mb_fma(&T2, &t1, rho);
    mb_div(&t1, &K, &six); mb_mul(&t2, &t1, &r18); mb_mul(&t2, &t2, &eps);
    mb_fma(&t2, &t1, &Dth); mb_fma(&T2, &t2, &rho2);

    mb_mul(&t1, &at, &t3); mb_add(&t1, &cth, &t1); mb_mul(&t1, &t1, &three); mb_mul(&t1, &t1, &ch);
    mb_add(&t1, &t1, &Dth); mb_add(&t1, &t1, &T1);
    mb_mul(&t2, &three, &at); mb_fma(&t1, &t2, &x);
    mb_sub(&t2, &one, &de); mb_div(&bb, &t1, &t2);

    mb_set(&t1, &T2);
    mb_mul(&t2, &three, &ch); mb_fma(&t1, &t2, &cA);
    mb_mul(&t2, &ch, &rho2); mb_add(&t2, &one, &t2); mb_mul(&t2, &t2, &three);
    mb_mul(&t3, &al, &al); mb_fma(&t1, &t2, &t3);
    mb_mul(&t2, &bb, &al); mb_fma(&t1, &t2, &rho2);
    mb_add(&ze, &k2, &t1);

    mb_mul(&c1, &two, &s3); mb_mul(&c1, &c1, &etaA); mb_add(&c1, &c1, &bb);
    mb_mul(&t2, Rp, Rp); mb_mul(&t3, &t2, &t2); mb_mul(&t3, &t3, &t2);
    mb_div(&L->sc, &one, &t3);

    mb_mul(&L->co[0], &s3, &eta);
    mb_set(&L->co[1], &c1);
    mb_set(&L->co[2], &ze);
    mb_mul(&t2, &L->sc, &s3); mb_mul(&L->co[3], &t2, &ch);
    mb_mul(&t2, &ch, &rho2); mb_add(&t2, &one, &t2);
    mb_mul(&t2, &t2, &al); mb_mul(&t2, &t2, &s3); mb_mul(&t2, &t2, &two);
    mb_fma(&t2, &bb, &rho2); mb_mul(&L->co[4], &L->sc, &t2);
    mb_mul(&t2, &two, &K); mb_mul(&L->co[5], &L->sc, &t2);
    mb_mul(&L->co5, &L->sc, &t1);
    L->ok = 1;

done_lem:
    mb_clear(&one); mb_clear(&two); mb_clear(&three); mb_clear(&five); mb_clear(&six);
    mb_clear(&eight); mb_clear(&twlv); mb_clear(&z); mb_clear(&zz); mb_clear(&c79);
    mb_clear(&K); mb_clear(&s3); mb_clear(&r18); mb_clear(&k1); mb_clear(&k2);
    mb_clear(&w); mb_clear(&sg); mb_clear(&x); mb_clear(&de); mb_clear(&y); mb_clear(&rho2);
    mb_clear(&ch); mb_clear(&eps); mb_clear(&eta); mb_clear(&al); mb_clear(&at); mb_clear(&a3);
    mb_clear(&etaA); mb_clear(&u); mb_clear(&cth); mb_clear(&cA); mb_clear(&T1); mb_clear(&U);
    mb_clear(&den); mb_clear(&den3); mb_clear(&Dth); mb_clear(&T2); mb_clear(&bb);
    mb_clear(&ze); mb_clear(&c1); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
    return L->ok;
}

static inline void s8_cut(const s8_mom_t *M, const s8_lemma_t *L,
                          const mb_t *r1, const mb_t *r2, const mb_t *t, int n_box,
                          mb_t *I0_out, mb_t *I1_out) {
    mb_t D, c1, c2, I0, I1, one, two, three, four, sxtn, r1_2, st, dt, t1, t2, t3;
    mb_init(&D); mb_init(&c1); mb_init(&c2); mb_init(&I0); mb_init(&I1);
    mb_init(&one); mb_init(&two); mb_init(&three); mb_init(&four); mb_init(&sxtn);
    mb_init(&r1_2); mb_init(&st); mb_init(&dt); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_set_si(&one, 1); mb_set_si(&two, 2); mb_set_si(&three, 3);
    mb_set_si(&four, 4); mb_set_si(&sxtn, 16);
    mb_set_si(&I0, 0); mb_set_si(&I1, 0);

    mb_sub(&D, r2, r1);
    mb_set_frac_si(&t1, 15, 8); mb_div(&c1, &t1, &D);
    mb_sqrt(&t1, &three); mb_mul(&t1, &t1, &D); mb_mul(&t1, &t1, &D);
    mb_set_si(&t2, 10); mb_div(&c2, &t2, &t1);
    mb_div(&t1, &three, r1); mb_fma(&c2, &t1, &c1);

    mb_mul(&r1_2, r1, r1);
    mb_div(&t1, &r1_2, &sxtn); s8_mb_lo_point(&st, &t1);
    mb_set_si(&t1, n_box); mb_div(&dt, t, &t1);

    mb_t s0, s1, u, P_v, sb, f;
    mb_init(&s0); mb_init(&s1); mb_init(&u); mb_init(&P_v); mb_init(&sb); mb_init(&f);
    for (int k = 0; k < n_box; k++) {
        mb_set_si(&t1, k); mb_mul(&s0, t, &t1); mb_set_si(&t2, n_box); mb_div(&s0, &s0, &t2);
        mb_set_si(&t1, k + 1); mb_mul(&s1, t, &t1); mb_div(&s1, &s1, &t2);
        mb_mul(&t1, &four, &s1); mb_div(&u, &r1_2, &t1);
        mb_add(&t1, &one, &u); mb_neg(&t2, &u); mb_exp(&t2, &t2);
        mb_mul(&t1, &t1, &t2); mb_sqrt(&P_v, &t1);

        if (!mb_gt_strict(&s1, &st)) mb_set(&sb, &s1);
        else if (mb_gt_strict(&st, &s0)) mb_set(&sb, &st);
        else mb_set(&sb, &s0);

        mb_div(&t1, &M->mo_Q2, &sb); mb_fma(&t1, &L->sc, &M->mo_Q0); mb_mul(&f, &c2, &t1);
        mb_div(&t1, &M->mo_dQ2, &sb); mb_fma(&t1, &L->sc, &M->mo_dQ0);
        mb_sqrt(&t2, &sb); mb_div(&t1, &t1, &t2);
        mb_mul(&t2, &two, &c1); mb_fma(&f, &t2, &t1);
        mb_mul(&f, &f, &P_v);

        mb_sub(&t1, &s1, &s0);
        mb_fma(&I0, &f, &t1);
        mb_sub(&t2, t, &s0); mb_mul(&t1, &t1, &t2);
        mb_fma(&I1, &f, &t1);
    }
    mb_up_point(I0_out, &I0);
    mb_up_point(I1_out, &I1);

    mb_clear(&s0); mb_clear(&s1); mb_clear(&u); mb_clear(&P_v); mb_clear(&sb); mb_clear(&f);
    mb_clear(&D); mb_clear(&c1); mb_clear(&c2); mb_clear(&I0); mb_clear(&I1);
    mb_clear(&one); mb_clear(&two); mb_clear(&three); mb_clear(&four); mb_clear(&sxtn);
    mb_clear(&r1_2); mb_clear(&st); mb_clear(&dt); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

static inline void s8_shells(const s8_mom_t *M, const s8_lemma_t *Ls,
                             const mb_t *rhos, const mb_t *Ms, int n_rh,
                             const mb_t *t, mb_t *I_out, mb_t *J_out) {
    mb_t s1, s0, c075, two, three, four, w, wj, w2, wj2, acc, a5, co[7], pr[7], u, tl, t1, t2;
    mb_init(&s1); mb_init(&s0); mb_init(&c075); mb_init(&two); mb_init(&three); mb_init(&four);
    mb_init(&w); mb_init(&wj); mb_init(&w2); mb_init(&wj2); mb_init(&acc); mb_init(&a5);
    mb_init(&u); mb_init(&tl); mb_init(&t1); mb_init(&t2);
    for (int p = 0; p < 7; p++) { mb_init(&co[p]); mb_init(&pr[p]); }
    mb_set_frac_si(&c075, 3, 4); mb_set_si(&two, 2); mb_set_si(&three, 3); mb_set_si(&four, 4);

    for (int j = 0; j < n_rh; j++) { mb_set_si(&I_out[j], 0); mb_set_si(&J_out[j], 0); }
    mb_set(&s1, t);
    for (int k = 0; k < 8; k++) {
        if (k == 7) mb_set_si(&s0, 0);
        else { mb_mul(&s0, &s1, &c075); mb_up_point(&s0, &s0); }
        mb_sub(&w, &s1, &s0);
        mb_add(&t1, &s0, &s1); mb_div(&t1, &t1, &two); mb_sub(&t1, t, &t1); mb_mul(&wj, &w, &t1);
        mb_mul(&t1, &s1, &s1); mb_mul(&t2, &s0, &s0); mb_sub(&t1, &t1, &t2); mb_div(&w2, &t1, &two);
        mb_mul(&t1, &s1, &s1); mb_mul(&t1, &t1, &s1);
        mb_mul(&t2, &s0, &s0); mb_mul(&t2, &t2, &s0);
        mb_sub(&t1, &t1, &t2); mb_div(&t1, &t1, &three);
        mb_mul(&wj2, t, &w2); mb_sub(&wj2, &wj2, &t1);

        mb_set_si(&acc, 0); mb_set_si(&a5, 0);
        for (int j = 0; j < n_rh; j++) {
            for (int p = 0; p < 6; p++) mb_mul(&co[p], &Ls[j].co[p], &Ms[j]);
            mb_mul(&co[6], &Ls[j].co5, &Ms[j]);
            if (j == 0) {
                mb_set_si(&acc, 0);
                for (int p = 0; p < 6; p++) mb_fma(&acc, &co[p], &M->FULL[p]);
                mb_mul(&a5, &co[6], &M->FULL[6]);
            } else {
                mb_mul(&t1, &rhos[j - 1], &rhos[j - 1]);
                mb_mul(&t2, &four, &s1); mb_div(&u, &t1, &t2);
                for (int p = 0; p < 6; p++) {
                    s8_tail(&tl, M, p, &u);
                    mb_sub(&t1, &co[p], &pr[p]);
                    mb_fma(&acc, &t1, &tl);
                }
                s8_tail(&tl, M, 6, &u);
                mb_sub(&t1, &co[6], &pr[6]);
                mb_fma(&a5, &t1, &tl);
            }
            for (int p = 0; p < 7; p++) mb_set(&pr[p], &co[p]);
            mb_fma(&I_out[j], &acc, &w);  mb_fma(&I_out[j], &a5, &w2);
            mb_fma(&J_out[j], &acc, &wj); mb_fma(&J_out[j], &a5, &wj2);
        }
        mb_set(&s1, &s0);
    }
    for (int j = 0; j < n_rh; j++) {
        mb_up_point(&I_out[j], &I_out[j]);
        mb_up_point(&J_out[j], &J_out[j]);
    }
    for (int p = 0; p < 7; p++) { mb_clear(&co[p]); mb_clear(&pr[p]); }
    mb_clear(&s1); mb_clear(&s0); mb_clear(&c075); mb_clear(&two); mb_clear(&three); mb_clear(&four);
    mb_clear(&w); mb_clear(&wj); mb_clear(&w2); mb_clear(&wj2); mb_clear(&acc); mb_clear(&a5);
    mb_clear(&u); mb_clear(&tl); mb_clear(&t1); mb_clear(&t2);
}

static inline int s8_lu_factor(int n, double lu[80][80], int piv[80]) {
    for (int i = 0; i < n; i++) piv[i] = i;
    for (int k = 0; k < n; k++) {
        int best = k;
        double mx = fabs(lu[k][k]);
        for (int i = k + 1; i < n; i++) {
            double v = fabs(lu[i][k]);
            if (v > mx) { mx = v; best = i; }
        }
        if (mx < 1e-14) return 0;
        if (best != k) {
            int tp = piv[k]; piv[k] = piv[best]; piv[best] = tp;
            for (int j = 0; j < n; j++) {
                double tv = lu[k][j]; lu[k][j] = lu[best][j]; lu[best][j] = tv;
            }
        }
        double inv = 1.0 / lu[k][k];
        for (int i = k + 1; i < n; i++) {
            double f = lu[i][k] * inv;
            lu[i][k] = f;
            for (int j = k + 1; j < n; j++) lu[i][j] -= f * lu[k][j];
        }
    }
    return 1;
}

static inline void s8_lu_solve(int n, const double lu[80][80], const int piv[80],
                               const double *rhs, double *x) {
    double y[80];
    for (int i = 0; i < n; i++) {
        double s = rhs[piv[i]];
        for (int j = 0; j < i; j++) s -= lu[i][j] * y[j];
        y[i] = s;
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = y[i];
        for (int j = i + 1; j < n; j++) s -= lu[i][j] * x[j];
        x[i] = s / lu[i][i];
    }
}

static inline void s8_lu_solve_T(int n, const double lu[80][80], const int piv[80],
                                 const double *rhs, double *pi) {
    double w[80], y[80];
    for (int i = 0; i < n; i++) {
        double s = rhs[i];
        for (int k = 0; k < i; k++) s -= lu[k][i] * w[k];
        w[i] = s / lu[i][i];
    }
    for (int i = n - 1; i >= 0; i--) {
        double s = w[i];
        for (int k = i + 1; k < n; k++) s -= lu[k][i] * y[k];
        y[i] = s;
    }
    for (int i = 0; i < n; i++) pi[piv[i]] = y[i];
}

/*
 * Self-contained C11 Revised Dual Simplex LP candidate solver (refactorized nv x nv LU every step):
 *   minimize c^T x  subject to  A_ub x <= b_ub,  x >= 0  (with c >= 0, nv <= 80, m_ub <= 4096).
 * Solves dual LP: min_{y >= 0, s >= 0} b_ub^T y  s.t.  -A_ub^T y + I s = c,
 * starting from exact Phase-I-free basic feasible solution y = 0, s = c >= 0.
 */
static inline int s8_linprog_min_ub_core(int nv, int m_ub, const double *c,
                                          const double *A_ub, const double *b_ub,
                                          double *x_out) {
    if (nv == 0) {
        for (int i = 0; i < m_ub; i++) if (b_ub[i] < -1e-12) return 0;
        return 1;
    }
    if (nv < 0 || nv > 80 || m_ub < 0 || m_ub > 4096) return 0;
    const int n_tot = m_ub + nv;
    double *cost = (double *)calloc((size_t)n_tot, sizeof(double));
    double *cnrm = (double *)calloc((size_t)n_tot, sizeof(double));
    unsigned char *in_b = (unsigned char *)calloc((size_t)n_tot, 1);
    if (!cost || !cnrm || !in_b) { free(cost); free(cnrm); free(in_b); return 0; }

    for (int i = 0; i < m_ub; i++) {
        cost[i] = b_ub[i];
        double s = 1.0;
        for (int r = 0; r < nv; r++) s += fabs(A_ub[i * nv + r]);
        cnrm[i] = sqrt(s);
    }
    int basis[80], piv[80];
    double rhs_d[80], zB[80], cb[80], pi[80], aq[80], d[80], lu[80][80];
    for (int r = 0; r < nv; r++) {
        cost[m_ub + r] = 0.0;
        cnrm[m_ub + r] = 1.0;
        rhs_d[r] = (c[r] > 0.0 ? c[r] : 0.0) + 1e-12 * (1.0 + 0.013 * (double)r);
        basis[r] = m_ub + r;
        in_b[m_ub + r] = 1;
    }

    int ok = 0;
    for (int iter = 0; iter < 10000; iter++) {
        for (int j = 0; j < nv; j++) {
            int bj = basis[j];
            cb[j] = cost[bj];
            if (bj < m_ub) {
                for (int r = 0; r < nv; r++) lu[r][j] = -A_ub[bj * nv + r];
            } else {
                for (int r = 0; r < nv; r++) lu[r][j] = (r == bj - m_ub) ? 1.0 : 0.0;
            }
        }
        if (!s8_lu_factor(nv, lu, piv)) { ok = 0; break; }
        s8_lu_solve(nv, lu, piv, rhs_d, zB);
        for (int r = 0; r < nv; r++) if (zB[r] < 0.0 && zB[r] > -1e-9) zB[r] = 0.0;
        s8_lu_solve_T(nv, lu, piv, cb, pi);

        int q_ent = -1;
        double best_score = 0.0;
        for (int q = 0; q < n_tot; q++) {
            if (in_b[q]) continue;
            double rc = cost[q];
            if (q < m_ub) {
                const double *ar = &A_ub[q * nv];
                for (int r = 0; r < nv; r++) rc += pi[r] * ar[r];
            } else {
                rc -= pi[q - m_ub];
            }
            if (rc < -1e-9) {
                if (iter > 600) { q_ent = q; break; } /* Bland anti-cycling fallback */
                double sc = rc / cnrm[q];
                if (sc < best_score) { best_score = sc; q_ent = q; }
            }
        }
        if (q_ent < 0) { ok = 1; break; }

        if (q_ent < m_ub) {
            for (int r = 0; r < nv; r++) aq[r] = -A_ub[q_ent * nv + r];
        } else {
            for (int r = 0; r < nv; r++) aq[r] = (r == q_ent - m_ub) ? 1.0 : 0.0;
        }
        s8_lu_solve(nv, lu, piv, aq, d);

        double dmax = 0.0;
        for (int r = 0; r < nv; r++) if (d[r] > dmax) dmax = d[r];
        double dtol = (1e-8 * dmax > 1e-10) ? (1e-8 * dmax) : 1e-10;
        int p_lv = -1;
        double min_rat = 1e300;
        for (int r = 0; r < nv; r++) {
            if (d[r] > dtol) {
                double zb = (zB[r] > 0.0) ? zB[r] : 0.0;
                double rat = (zb + 1e-11) / d[r];
                if (rat < min_rat) { min_rat = rat; p_lv = r; }
            }
        }
        if (p_lv < 0) { ok = 0; break; }
        if (iter <= 600) {
            double best_piv = 0.0;
            for (int r = 0; r < nv; r++) {
                if (d[r] > dtol) {
                    double zb = (zB[r] > 0.0) ? zB[r] : 0.0;
                    if (zb / d[r] <= min_rat + 1e-13 && d[r] > best_piv) {
                        best_piv = d[r]; p_lv = r;
                    }
                }
            }
        }
        in_b[basis[p_lv]] = 0;
        basis[p_lv] = q_ent;
        in_b[q_ent] = 1;
    }

    if (ok) {
        for (int j = 0; j < nv; j++) x_out[j] = (-pi[j] > 0.0) ? (-pi[j]) : 0.0;
    }
    free(cost); free(cnrm); free(in_b);
    return ok;
}

static inline int s8_linprog_min_ub(int nv, int m_ub, const double *c,
                                    const double *A_ub, const double *b_ub,
                                    const int *zero_var, double *x_out) {
    if (nv <= 0 || nv > 80 || m_ub < 0 || m_ub > 4096) return 0;
    if (!zero_var) return s8_linprog_min_ub_core(nv, m_ub, c, A_ub, b_ub, x_out);

    int act[80], na = 0;
    for (int r = 0; r < nv; r++) if (!zero_var[r]) act[na++] = r;
    double c_a[80], x_a[80];
    for (int k = 0; k < na; k++) c_a[k] = c[act[k]];
    double *A_a = (double *)calloc((size_t)(m_ub * (na > 0 ? na : 1)), sizeof(double));
    if (!A_a) return 0;
    for (int i = 0; i < m_ub; i++)
        for (int k = 0; k < na; k++) A_a[i * na + k] = A_ub[i * nv + act[k]];
    int ok = s8_linprog_min_ub_core(na, m_ub, c_a, A_a, b_ub, x_a);
    free(A_a);
    if (ok) {
        for (int r = 0; r < nv; r++) x_out[r] = 0.0;
        for (int k = 0; k < na; k++) x_out[act[k]] = x_a[k];
    }
    return ok;
}

#endif /* G2_STEP08_SHORT_LP_MPFR_H */
