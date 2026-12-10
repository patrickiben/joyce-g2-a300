#ifndef G2_STEP10_TIY_TRANS_MPFR_H
#define G2_STEP10_TIY_TRANS_MPFR_H

/*
 * Step 10 Outward-Rounded MPFR-192 Discrepancy T-Terms tiy/conv & Core l-Mode Transfer
 * (core_repaired.py Sections 3.14 & 5.2) at a = 1/300 (3*a = 1/100, 2.5*a = 1/120):
 *   - Yrms, Yo, tiy_, tiy, conv
 *   - bars, trans, best (R1 in {1.75a .. 3.0a}), tail_l_bound (R1 = 2.5a = 1/120)
 *   - rest2, rest1, rest0, supy (on [3a, 0.05] = [1/100, 1/20]), ext3a
 *
 * NEVER compile with -ffast-math.
 */

#include "step10_bessel00_mpfr.h"

static inline void s10_Yo(iv_t *out, const s11_ctx_t *ctx, s10_state_t *st, const mpq_t rho_q) {
    int J = 0;
    mpq_t r_test; mpq_init(r_test);
    for (;;) {
        mpq_set_si(r_test, 45, 1000L << J);
        if (mpq_cmp(r_test, rho_q) <= 0) break;
        J++;
        iv_require(J < 30, "s10_Yo J < 30");
    }
    mpq_clear(r_test);

    if (!st->yo_ready[J]) {
        iv_init(&st->yo_val[J]);
        iv_t r045, bv, o, rJ, m0_A, tot, one, two, c101, c120, c576, t1, t2, t3;
        iv_init(&r045); iv_init(&bv); iv_init(&o); iv_init(&rJ); iv_init(&m0_A); iv_init(&tot);
        iv_init(&one); iv_init(&two); iv_init(&c101); iv_init(&c120); iv_init(&c576);
        iv_init(&t1); iv_init(&t2); iv_init(&t3);

        iv_set_si(&one, 1); iv_set_si(&two, 2);
        iv_set_str(&c101, "1.01"); iv_set_si(&c120, 120); iv_set_str(&c576, "5.76");
        iv_set_frac_si(&r045, 45, 1000);
        iv_set_frac_si(&rJ, 45, 1000L << J);

        s10_Bv(&bv, ctx, &r045); iv_sqrt(&bv, &bv);
        iv_mul(&o, &st->L2V_195, &st->EN); iv_div(&o, &o, &bv);
        iv_set_str(&t1, "1.0002"); iv_mul(&m0_A, &t1, &st->A); iv_add(&m0_A, &m0_A, &st->AX);

        if (J == 0) {
            iv_add(&t1, &m0_A, &o);
            iv_mul(&st->yo_val[0], &st->ka, &t1);
            iv_up_point(&st->yo_val[0], &st->yo_val[0]);
        } else {
            /* grow(r) = (1 - rJ/r)^(-7/2) */
            iv_div(&t1, &rJ, &r045); iv_sub(&t1, &one, &t1); iv_pow_frac_si(&t1, &t1, -7, 2);
            iv_mul(&tot, &st->ka, &t1); iv_mul(&tot, &tot, &o);

            for (int j = 0; j <= J; j++) {
                iv_t r, m, m1, G_, v_step, mult;
                iv_init(&r); iv_init(&m); iv_init(&m1); iv_init(&G_); iv_init(&v_step); iv_init(&mult);
                iv_set_frac_si(&r, 45, 1000L << j);

                iv_mul(&t1, &st->AU, &st->VP); iv_add(&t1, &one, &t1); iv_mul(&m, &st->l35, &t1);
                iv_mul(&t1, &st->AU, &st->l7); iv_div(&t1, &t1, &r); iv_add(&m, &m, &t1);
                iv_mul(&t1, &c120, &st->AU); iv_mul(&t1, &t1, &st->l35); iv_add(&m, &m, &t1);
                iv_add(&m1, &m, &one);
                const iv_t *w = (j == 0) ? &st->W5 : &st->W2;

                iv_add(&t1, &ctx->C3, &ctx->C4b); iv_mul(&t1, &t1, &m);
                iv_add(&t2, &ctx->C3, &st->CCLAMP); iv_add(&t1, &t1, &t2);
                iv_mul(&t2, &ctx->C4b, &m1); iv_mul(&t2, &t2, w); iv_add(&t1, &t1, &t2);
                iv_mul(&G_, &st->C0m, &t1);

                iv_mul(&t1, &ctx->C4a, &st->C1m); iv_mul(&t2, &t1, &st->AU); iv_add(&G_, &G_, &t2);
                iv_div(&t2, &r, &c576); iv_mul(&t3, &t2, &t1); iv_mul(&t3, &t3, &m1); iv_mul(&t3, &t3, w);
                iv_add(&G_, &G_, &t3);
                iv_mul(&G_, &st->e1, &G_); iv_mul(&G_, &c101, &G_);

                iv_mul(&v_step, &t2, w); iv_mul(&v_step, &v_step, &G_);

                if (j == J) {
                    iv_set_si(&mult, 1);
                } else {
                    iv_div(&t1, &rJ, &r); iv_sub(&t1, &one, &t1); iv_pow_frac_si(&t1, &t1, -7, 2);
                    iv_mul(&mult, &st->ka, &t1);
                    if (j + 1 == J) {
                        iv_add(&mult, &mult, &st->tw);
                    } else {
                        iv_div(&t2, &r, &two);
                        iv_div(&t1, &rJ, &t2); iv_sub(&t1, &one, &t1); iv_pow_frac_si(&t1, &t1, -7, 2);
                        iv_mul(&t1, &st->ka, &t1); iv_mul(&t1, &t1, &st->tw);
                        iv_add(&mult, &mult, &t1);
                    }
                }
                iv_mul(&v_step, &v_step, &mult);
                iv_add(&tot, &tot, &v_step);

                iv_clear(&r); iv_clear(&m); iv_clear(&m1); iv_clear(&G_); iv_clear(&v_step); iv_clear(&mult);
            }
            iv_add(&t1, &m0_A, &tot);
            iv_mul(&st->yo_val[J], &st->ka, &t1);
            iv_up_point(&st->yo_val[J], &st->yo_val[J]);
        }
        st->yo_ready[J] = 1;

        iv_clear(&r045); iv_clear(&bv); iv_clear(&o); iv_clear(&rJ); iv_clear(&m0_A); iv_clear(&tot);
        iv_clear(&one); iv_clear(&two); iv_clear(&c101); iv_clear(&c120); iv_clear(&c576);
        iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
    }
    iv_set(out, &st->yo_val[J]);
}

static inline void s10_tiy_one(
    iv_t *out, const s11_ctx_t *ctx, s10_state_t *st,
    int m, const iv_t *Rp, const iv_t *D, const iv_t *ys,
    long Rc_e3, long rs_e2
) {
    /* 36 subcells of [0.05, 0.14]: u_i = (20+i)/400, v_i = (21+i)/400 */
    mpq_t Rc_q, q02, q10, q15, q976, q2, u_q, v_q, rho_q, rho2_q, tq;
    mpq_init(Rc_q); mpq_init(q02); mpq_init(q10); mpq_init(q15); mpq_init(q976); mpq_init(q2);
    mpq_init(u_q); mpq_init(v_q); mpq_init(rho_q); mpq_init(rho2_q); mpq_init(tq);
    mpq_set_si(Rc_q, Rc_e3, 1000); mpq_canonicalize(Rc_q);
    mpq_set_si(q02, 1, 50); mpq_set_si(q10, 1, 10); mpq_set_si(q15, 3, 20);
    mpq_set_si(q976, 976, 10000); mpq_set_si(q2, 2, 1);

    iv_t cl_u[36], cl_v[36], cl_val[36][4];
    int n_cl = 0;
    iv_t t1, t2, t3, two, c10, c14_sq, c28_9, c5774, r05, r15, Rc_iv, rs_iv;
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&two); iv_init(&c10);
    iv_init(&c14_sq); iv_init(&c28_9); iv_init(&c5774);
    iv_init(&r05); iv_init(&r15); iv_init(&Rc_iv); iv_init(&rs_iv);
    iv_set_si(&two, 2); iv_set_si(&c10, 10);
    iv_set_si(&t1, 14); iv_sqrt(&c14_sq, &t1);
    iv_set_frac_si(&c28_9, 28, 9); iv_set_str(&c5774, "0.5774");
    iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&r15, 3, 20);
    iv_set_q(&Rc_iv, Rc_q); iv_set_frac_si(&rs_iv, rs_e2, 100);

    for (int i = 0; i < 36; i++) {
        mpq_set_si(u_q, 20 + i, 400); mpq_canonicalize(u_q);
        if (mpq_cmp(u_q, Rc_q) >= 0) continue;
        mpq_set_si(v_q, 21 + i, 400); mpq_canonicalize(v_q);

        iv_init(&cl_u[n_cl]); iv_init(&cl_v[n_cl]);
        for (int k = 0; k < 4; k++) iv_init(&cl_val[n_cl][k]);
        iv_set_q(&cl_u[n_cl], u_q); iv_set_q(&cl_v[n_cl], v_q);

        mpq_sub(rho_q, u_q, q02);
        mpq_sub(tq, q15, v_q); mpq_div(tq, tq, q2);
        if (mpq_cmp(tq, rho_q) < 0) mpq_set(rho_q, tq);

        iv_t yo, M2, rho_iv, rm_iv, gy, dy, yv, c, s1;
        iv_init(&yo); iv_init(&M2); iv_init(&rho_iv); iv_init(&rm_iv);
        iv_init(&gy); iv_init(&dy); iv_init(&yv); iv_init(&c); iv_init(&s1);

        s10_Yo(&yo, ctx, st, rho_q);
        iv_max(&M2, ys, &yo);
        iv_set_q(&rho_iv, rho_q);
        iv_sub(&rm_iv, &cl_u[n_cl], &rho_iv);
        s10_cB(&t1, ctx, &rm_iv, &rho_iv);
        iv_div(&t1, &t1, &rho_iv); iv_mul(&gy, &t1, &M2);

        if (mpq_cmp(v_q, q976) <= 0) {
            mpq_sub(rho2_q, u_q, q02);
            mpq_sub(tq, q10, v_q);
            if (mpq_cmp(tq, rho2_q) < 0) mpq_set(rho2_q, tq);
            iv_set_q(&rho_iv, rho2_q);
            iv_sub(&rm_iv, &cl_u[n_cl], &rho_iv);
            s10_cB(&t1, ctx, &rm_iv, &rho_iv);
            iv_div(&t1, &t1, &rho_iv); iv_mul(&t1, &t1, ys);
            iv_min(&gy, &gy, &t1);
        }
        iv_mul(&dy, &ctx->sq3, &gy);
        if (mpq_cmp(v_q, q10) <= 0) {
            iv_min(&dy, D, &dy);
            iv_set(&yv, ys);
        } else {
            iv_set(&yv, &M2);
        }
        s11_c0E(&c, ctx, &cl_u[n_cl]);
        s11_sE(&s1, ctx, &cl_u[n_cl]);
        iv_mul(&cl_val[n_cl][0], &c, &dy);
        iv_mul(&cl_val[n_cl][1], &c, &gy);
        iv_mul(&cl_val[n_cl][2], &s1, &yv);
        iv_mul(&cl_val[n_cl][3], &s1, &dy);
        n_cl++;

        iv_clear(&yo); iv_clear(&M2); iv_clear(&rho_iv); iv_clear(&rm_iv);
        iv_clear(&gy); iv_clear(&dy); iv_clear(&yv); iv_clear(&c); iv_clear(&s1);
    }

    /* Radial grid e_ from 0, RH = 3/20000, RH*1.35^i < rs, rs */
    iv_t e_[64], te_acc, b[4], L, Ld, Lg_, Lz, l2[4], nx[3], Ly, V_far;
    for (int i = 0; i < 64; i++) iv_init(&e_[i]);
    iv_init(&te_acc); iv_init(&L); iv_init(&Ld); iv_init(&Lg_); iv_init(&Lz); iv_init(&Ly); iv_init(&V_far);
    for (int k = 0; k < 4; k++) { iv_init(&b[k]); iv_init(&l2[k]); iv_set_si(&l2[k], 0); }
    for (int k = 0; k < 3; k++) iv_init(&nx[k]);

    iv_set_si(&e_[0], 0);
    iv_set_frac_si(&e_[1], 3, 20000); iv_up_point(&e_[1], &e_[1]);
    int cnt = 2;
    for (int i = 1; i < 60; i++) {
        iv_mul(&t1, &e_[cnt - 1], &st->lam); iv_up_point(&t1, &t1);
        if (!mpfr_less_p(t1.hi, rs_iv.lo)) break;
        iv_set(&e_[cnt++], &t1);
    }
    iv_set(&e_[cnt++], &rs_iv);

    iv_set_si(&te_acc, 0);
    for (int s = 0; s < cnt - 1; s++) {
        const iv_t *r0 = &e_[s], *r1 = &e_[s + 1];
        for (int k = 0; k < 4; k++) iv_set_si(&b[k], 0);
        iv_sub(&t1, Rp, r1); iv_add(&t2, Rp, r1);
        for (int i = 0; i < n_cl; i++) {
            if (mpfr_greater_p(cl_v[i].hi, t1.lo) && mpfr_less_p(cl_u[i].lo, t2.hi)) {
                for (int k = 0; k < 4; k++) iv_max(&b[k], &b[k], &cl_val[i][k]);
            }
        }
        if (m) {
            if (s == 0) iv_set_si(&L, 1);
            else { iv_div(&t1, r1, r0); iv_log(&L, &t1); }
            iv_mul(&Ld, &c28_9, &L);
            iv_mul(&Lg_, &c14_sq, &L);
            iv_sub(&t1, r1, r0); iv_mul(&Lz, &c5774, &t1);
        } else {
            iv_sub(&L, r1, r0);
            iv_mul(&Ld, &ctx->g57, &L);
            iv_set(&Lg_, &L);
            iv_sqr(&t1, r1); iv_sqr(&t2, r0); iv_sub(&t1, &t1, &t2); iv_div(&Lz, &t1, &c10);
        }
        iv_mul(&t1, &ctx->C3, &b[0]);  iv_mul(&t1, &t1, &Ld);  iv_add(&te_acc, &te_acc, &t1);
        iv_mul(&t1, &ctx->C4b, &b[1]); iv_mul(&t1, &t1, &Ld);  iv_add(&te_acc, &te_acc, &t1);
        iv_mul(&t1, &ctx->C4b, &b[0]); iv_mul(&t1, &t1, &Lg_); iv_add(&te_acc, &te_acc, &t1);
        iv_mul(&t1, &ctx->C4a, &b[2]); iv_mul(&t1, &t1, &Ld);  iv_add(&te_acc, &te_acc, &t1);
        iv_mul(&t1, &ctx->C4a, &b[3]); iv_mul(&t1, &t1, &Lz);  iv_add(&te_acc, &te_acc, &t1);
    }

    for (int i = 0; i < n_cl; i++) {
        s10_vq(&t1, ctx, &cl_u[i], &cl_v[i]); iv_mul(&t1, &two, &t1);
        for (int k = 0; k < 4; k++) {
            iv_sqr(&t2, &cl_val[i][k]); iv_mul(&t2, &t2, &t1);
            iv_add(&l2[k], &l2[k], &t2);
            iv_clear(&cl_val[i][k]);
        }
        iv_clear(&cl_u[i]); iv_clear(&cl_v[i]);
    }
    for (int k = 0; k < 4; k++) iv_sqrt(&l2[k], &l2[k]);

    s10_vq(&t1, ctx, &r05, &Rc_iv); iv_mul(&t1, &two, &t1);
    s10_NX_vol(nx, ctx, st, m, &rs_iv, &t1);
    iv_mul(&t1, &ctx->C3, &l2[0]);
    iv_mul(&t2, &ctx->C4b, &l2[1]); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4a, &l2[2]); iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &t1, &nx[0]);
    iv_mul(&t2, &ctx->C4b, &l2[0]); iv_mul(&t2, &t2, &nx[1]); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4a, &l2[3]); iv_mul(&t2, &t2, &nx[2]); iv_add(&t1, &t1, &t2);
    iv_add(&te_acc, &te_acc, &t1);

    /* Far shell [Rc, 0.15] */
    s11_c0E(&b[0], ctx, &Rc_iv); s11_sE(&b[1], ctx, &Rc_iv);
    s10_vq(&t1, ctx, &Rc_iv, &r15); iv_mul(&t1, &two, &t1);
    iv_sub(&t2, &Rc_iv, Rp);
    s10_NX_vol(nx, ctx, st, m, &t2, &t1);
    iv_sqrt(&V_far, &t1);

    iv_add(&Ly, &st->Lx, &st->Lxx); iv_add(&Ly, &Ly, &st->EN);
    iv_set_str(&t3, "1.01"); iv_mul(&Ly, &Ly, &ctx->sq2); iv_mul(&Ly, &Ly, &t3);

    iv_mul(&t1, &ctx->C3, &b[0]);  iv_mul(&t1, &t1, &nx[0]);
    iv_mul(&t2, &ctx->C4a, &b[1]); iv_mul(&t2, &t2, &nx[2]); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4b, &b[0]); iv_mul(&t2, &t2, &nx[1]); iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &t1, &Ly);

    iv_set_str(&t2, "1.0002"); iv_mul(&t2, &t2, &st->A); iv_add(&t2, &t2, &st->AX);
    iv_mul(&t2, &t2, &V_far);
    iv_mul(&L, &r15, &st->h5); iv_mul(&L, &L, &ctx->sq2); iv_mul(&L, &L, &st->EN);
    iv_add(&t2, &t2, &L);
    iv_mul(&t2, &ctx->C4a, &t2); iv_mul(&t2, &b[1], &t2); iv_mul(&t2, &t2, &nx[0]);
    iv_add(&t1, &t1, &t2);

    iv_mul(&t2, &st->Lg, &t3); iv_add(&t2, &t2, &st->LgX);
    iv_mul(&L, &ctx->sq2, &st->EN); iv_mul(&L, &L, &st->gV); iv_add(&t2, &t2, &L);
    iv_mul(&t2, &ctx->C4b, &t2); iv_mul(&t2, &b[0], &t2); iv_mul(&t2, &t2, &nx[0]);
    iv_add(&t1, &t1, &t2);

    iv_add(&te_acc, &te_acc, &t1);
    iv_mul(out, &st->e1, &te_acc);
    iv_up_point(out, out);

    for (int i = 0; i < 64; i++) iv_clear(&e_[i]);
    for (int k = 0; k < 4; k++) { iv_clear(&b[k]); iv_clear(&l2[k]); }
    for (int k = 0; k < 3; k++) iv_clear(&nx[k]);
    iv_clear(&te_acc); iv_clear(&L); iv_clear(&Ld); iv_clear(&Lg_); iv_clear(&Lz); iv_clear(&Ly); iv_clear(&V_far);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&two); iv_clear(&c10);
    iv_clear(&c14_sq); iv_clear(&c28_9); iv_clear(&c5774);
    iv_clear(&r05); iv_clear(&r15); iv_clear(&Rc_iv); iv_clear(&rs_iv);
    mpq_clear(Rc_q); mpq_clear(q02); mpq_clear(q10); mpq_clear(q15); mpq_clear(q976); mpq_clear(q2);
    mpq_clear(u_q); mpq_clear(v_q); mpq_clear(rho_q); mpq_clear(rho2_q); mpq_clear(tq);
}

static inline void s10_tiy(
    iv_t *out, const s11_ctx_t *ctx, s10_state_t *st,
    int m, const iv_t *Rp, const iv_t *D, const iv_t *ys
) {
    static const long Rc_tab[5] = {120, 125, 130, 135, 140};
    static const long rs_tab[3] = {6, 8, 12};
    iv_t best, cur; iv_init(&best); iv_init(&cur);
    int first = 1;
    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < 3; j++) {
            s10_tiy_one(&cur, ctx, st, m, Rp, D, ys, Rc_tab[i], rs_tab[j]);
            if (first || mpfr_less_p(cur.hi, best.hi)) {
                iv_set(&best, &cur);
                first = 0;
            }
        }
    }
    iv_set(out, &best);
    iv_clear(&best); iv_clear(&cur);
}

static inline void s10_conv(
    iv_t *out, const s11_ctx_t *ctx, s10_state_t *st,
    int m, const mpq_t Rp_q, const iv_t *ys
) {
    mpq_t q02, q15, q2, rho_q, r2_q, tq;
    mpq_init(q02); mpq_init(q15); mpq_init(q2); mpq_init(rho_q); mpq_init(r2_q); mpq_init(tq);
    mpq_set_si(q02, 1, 50); mpq_set_si(q15, 3, 20); mpq_set_si(q2, 2, 1);
    mpq_sub(rho_q, Rp_q, q02);
    mpq_sub(tq, q15, Rp_q); mpq_div(tq, tq, q2);
    if (mpq_cmp(tq, rho_q) < 0) mpq_set(rho_q, tq);
    mpq_div(r2_q, rho_q, q2);

    iv_t Rp, rho, r2, rp_sh, r05, RH, yo, gy, c, s1, dy, sc, gdy, fb, two, t1, t2, t3;
    iv_init(&Rp); iv_init(&rho); iv_init(&r2); iv_init(&rp_sh); iv_init(&r05); iv_init(&RH);
    iv_init(&yo); iv_init(&gy); iv_init(&c); iv_init(&s1);
    iv_init(&dy); iv_init(&sc); iv_init(&gdy); iv_init(&fb); iv_init(&two);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_q(&Rp, Rp_q); iv_set_q(&rho, rho_q); iv_set_q(&r2, r2_q);
    iv_set_frac_si(&t1, 1, 5000); iv_sub(&rp_sh, &Rp, &t1);
    iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&RH, 3, 20000); iv_set_si(&two, 2);

    s11_c0E(&c, ctx, &rp_sh);
    s11_sE(&s1, ctx, &rp_sh);

    if (m == 0) {
        iv_mul(out, &ctx->C4b, &c); iv_mul(out, out, ys);
        iv_set_str(&t1, "1e-3"); iv_add(out, out, &t1);
        iv_up_point(out, out);
    } else {
        s10_Yo(&yo, ctx, st, rho_q); iv_max(&yo, ys, &yo);
        iv_sub(&t1, &Rp, &rho);
        s10_cB(&t2, ctx, &t1, &rho); iv_div(&t2, &t2, &rho); iv_mul(&gy, &t2, &yo);
        iv_mul(&dy, &ctx->sq3, &gy);

        s11_c0E(&t1, ctx, &r05); s11_sE(&t2, ctx, &r05);
        s10_Mg(&t3, st, &Rp, &RH);
        iv_mul(&sc, &st->C0m, &t1); iv_mul(&sc, &sc, &t3);
        iv_mul(&t1, &st->C1m, &t1); iv_mul(&t2, &st->C0m, &t2); iv_add(&t1, &t1, &t2);
        iv_mul(&t1, &t1, &st->AU); iv_add(&sc, &sc, &t1);

        s10_Yo(&yo, ctx, st, r2_q); iv_max(&yo, ys, &yo);
        iv_sub(&t1, &Rp, &rho);
        s10_cB(&t2, ctx, &t1, &r2); iv_div(&t2, &t2, &r2);
        iv_sub(&t1, &t1, &r2);
        s10_cB(&t3, ctx, &t1, &r2); iv_div(&t3, &t3, &r2);
        iv_mul(&gdy, &two, &t2); iv_mul(&gdy, &gdy, &ctx->sq3);
        iv_mul(&gdy, &gdy, &t3); iv_mul(&gdy, &gdy, &yo);

        /* fb = (35/4)*RH*(c*gdy + s1*dy) + (50/9)*RH^2*(s1*gdy + s1^2*dy + x(rp_sh)/rp_sh^2*dy) */
        iv_mul(&t1, &c, &gdy); iv_mul(&t2, &s1, &dy); iv_add(&t1, &t1, &t2);
        iv_set_frac_si(&t2, 35, 4); iv_mul(&t2, &t2, &RH); iv_mul(&fb, &t2, &t1);

        iv_mul(&t1, &s1, &gdy);
        iv_sqr(&t2, &s1); iv_mul(&t2, &t2, &dy); iv_add(&t1, &t1, &t2);
        s11_eh_x(&t2, ctx, &rp_sh); iv_sqr(&t3, &rp_sh); iv_div(&t2, &t2, &t3);
        iv_mul(&t2, &t2, &dy); iv_add(&t1, &t1, &t2);
        iv_sqr(&t2, &RH); iv_set_frac_si(&t3, 50, 9); iv_mul(&t2, &t3, &t2);
        iv_mul(&t1, &t2, &t1); iv_add(&fb, &fb, &t1);

        iv_mul(out, &ctx->C4a, &s1); iv_mul(out, out, ys);
        iv_mul(&t1, &ctx->C4b, &c); iv_mul(&t1, &t1, &gy); iv_add(out, out, &t1);
        iv_set_si(&t1, 245); iv_mul(&t1, &t1, &sc); iv_add(out, out, &t1);
        iv_add(out, out, &fb);
        iv_up_point(out, out);
    }

    iv_clear(&Rp); iv_clear(&rho); iv_clear(&r2); iv_clear(&rp_sh); iv_clear(&r05); iv_clear(&RH);
    iv_clear(&yo); iv_clear(&gy); iv_clear(&c); iv_clear(&s1);
    iv_clear(&dy); iv_clear(&sc); iv_clear(&gdy); iv_clear(&fb); iv_clear(&two);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
    mpq_clear(q02); mpq_clear(q15); mpq_clear(q2); mpq_clear(rho_q); mpq_clear(r2_q); mpq_clear(tq);
}

/* Section 5.2: conserved index l transfer into the core (3*a = 1/100, 2.5*a = 1/120) */
static inline void s10_bar_eval(iv_t *L_out, const s11_ctx_t *ctx, int kind, const iv_t *J, const iv_t *R1) {
    if (kind == 0) {
        /* J * (J + 1) */
        iv_t t1; iv_init(&t1); iv_set_si(&t1, 1); iv_add(&t1, J, &t1); iv_mul(L_out, J, &t1); iv_clear(&t1);
        return;
    }
    iv_t x1, x1_2, one, four, c92, c23_2, coef, t1, t2;
    iv_init(&x1); iv_init(&x1_2); iv_init(&one); iv_init(&four); iv_init(&c92); iv_init(&c23_2); iv_init(&coef);
    iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&four, 4);
    iv_set_frac_si(&c92, 23, 25);   /* 1 - 0.08 = 0.92 */
    iv_set_frac_si(&c23_2, 23, 2);  /* 1/0.08 - 1 = 11.5 */

    s11_eh_x(&x1, ctx, R1); iv_sqr(&x1_2, &x1);
    iv_add(&t1, J, &one); iv_mul(&t1, J, &t1); iv_mul(&t1, &c92, &t1);

    iv_set_str(&coef, (kind == 2) ? "1.28" : "0.39");
    iv_mul(&t2, &c23_2, &coef); iv_mul(&t2, &t2, &x1_2);
    iv_sub(L_out, &t1, &t2);
    if (kind == 2) {
        iv_mul(&t2, &four, &x1);
        iv_sub(L_out, L_out, &t2);
    }

    iv_clear(&x1); iv_clear(&x1_2); iv_clear(&one); iv_clear(&four); iv_clear(&c92); iv_clear(&c23_2); iv_clear(&coef);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_trans(
    iv_t *out, const s11_ctx_t *ctx, const iv_t *L,
    const iv_t *R, const iv_t *R1, const iv_t *Rs
) {
    static const char *sig_tab[9] = {"1.1", "1.15", "1.2", "1.3", "1.4", "1.5", "1.6", "1.8", "2"};
    iv_require(mpfr_sgn(L->lo) > 0, "s10_trans: L > 0");
    iv_t x1, k, zero, one, two, four, C, sig, cur, t1, t2, t3;
    iv_init(&x1); iv_init(&k); iv_init(&zero); iv_init(&one); iv_init(&two); iv_init(&four);
    iv_init(&C); iv_init(&sig); iv_init(&cur); iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_si(&zero, 0); iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4);

    s11_eh_x(&x1, ctx, R1);
    iv_mul(&t1, &four, L); iv_add(&t2, &one, &t1); iv_sqrt(&t2, &t2); iv_sub(&k, &t2, &one);

    iv_add(&t2, &k, &two); iv_div(&t2, &four, &t2); iv_sub(&t2, &t2, &one);
    iv_set_str(&t3, "1e-9"); iv_add(&t2, &t2, &t3); iv_max(&t2, &zero, &t2);
    iv_set_str(&t3, "1.1"); iv_mul(&t2, &t2, &x1); iv_mul(&t2, &t2, &t3); iv_add(&t2, &one, &t2);
    iv_div(&t2, &t1, &t2); iv_add(&t2, &one, &t2); iv_sqrt(&t2, &t2); iv_sub(&k, &t2, &one);
    /* Exact point lower bound k = [k.lo, k.lo] nudged down 8 ulps so RNDU(k*(k+2)) <= 4*L */
    for (int u = 0; u < 8; u++) mpfr_nextbelow(k.lo);
    mpfr_set(k.hi, k.lo, MPFR_RNDU);

    iv_add(&t2, &k, &two); iv_div(&t3, &four, &t2); iv_sub(&t3, &t3, &one); iv_max(&t3, &zero, &t3);
    iv_mul(&t3, &t3, &x1); iv_add(&t3, &one, &t3);
    iv_mul(&t2, &k, &t2); iv_mul(&t2, &t2, &t3);
    iv_require(mpfr_sgn(k.lo) > 0 && mpfr_lessequal_p(t2.hi, t1.lo), "s10_trans exponent verified");

    int have_C = 0;
    for (int i = 0; i < 9; i++) {
        iv_set_str(&sig, sig_tab[i]);
        iv_mul(&t1, &sig, R1);
        if (mpfr_greater_p(t1.hi, Rs->lo)) continue;
        /* v = sig^k / (1 - sig^(-k - 2)) */
        iv_log(&t1, &sig);
        iv_mul(&t2, &k, &t1); iv_exp(&t2, &t2);
        iv_add(&t3, &k, &two); iv_neg(&t3, &t3); iv_mul(&t3, &t3, &t1); iv_exp(&t3, &t3);
        iv_sub(&t3, &one, &t3); iv_div(&cur, &t2, &t3);
        if (!have_C || mpfr_less_p(cur.hi, C.hi)) { iv_set(&C, &cur); have_C = 1; }
    }
    iv_require(have_C, "s10_trans: found valid sigma");

    /* up((R / Rs)^k * (1 + C * (R1 / R)^(2*k + 2))) */
    iv_div(&t1, R, Rs); iv_log(&t1, &t1); iv_mul(&t1, &k, &t1); iv_exp(&t1, &t1);
    iv_div(&t2, R1, R); iv_log(&t2, &t2);
    iv_mul(&t3, &two, &k); iv_add(&t3, &t3, &two); iv_mul(&t2, &t3, &t2); iv_exp(&t2, &t2);
    iv_mul(&t2, &C, &t2); iv_add(&t2, &one, &t2);
    iv_mul(out, &t1, &t2);
    iv_up_point(out, out);

    iv_clear(&x1); iv_clear(&k); iv_clear(&zero); iv_clear(&one); iv_clear(&two); iv_clear(&four);
    iv_clear(&C); iv_clear(&sig); iv_clear(&cur); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_best_l(
    iv_t *out, const s11_ctx_t *ctx, int kind, const iv_t *J,
    const iv_t *R, const iv_t *Rs
) {
    /* Candidate R1 grid {1.75a, 2.0a, 2.25a, 2.5a, 2.75a, 3.0a} at a = 1/300 */
    static const long r1_num[6] = {7, 1, 3, 1, 11, 1};
    static const long r1_den[6] = {1200, 150, 400, 120, 1200, 100};
    iv_t best, R1, L, lim, cur;
    iv_init(&best); iv_init(&R1); iv_init(&L); iv_init(&lim); iv_init(&cur);
    iv_set_str(&lim, "0.1");

    int have = 0;
    for (int i = 0; i < 6; i++) {
        iv_set_frac_si(&R1, r1_num[i], r1_den[i]);
        if (mpfr_greater_p(R1.hi, R->lo)) continue;
        s10_bar_eval(&L, ctx, kind, J, &R1);
        if (!mpfr_greater_p(L.lo, lim.hi)) continue;
        s10_trans(&cur, ctx, &L, R, &R1, Rs);
        if (!have || mpfr_less_p(cur.hi, best.hi)) { iv_set(&best, &cur); have = 1; }
    }
    iv_require(have, "s10_best_l found admissible R1");
    iv_set(out, &best);
    iv_clear(&best); iv_clear(&R1); iv_clear(&L); iv_clear(&lim); iv_clear(&cur);
}

static inline void s10_tail_l_bound(
    iv_t *out, const s11_ctx_t *ctx, const char *J24_s, long l24_si,
    const iv_t *R, const iv_t *Rs
) {
    iv_t R1_a, c11, q, J0, L24, k0, fac, r, l0, one, two, four, t1, t2, t3;
    iv_init(&R1_a); iv_init(&c11); iv_init(&q); iv_init(&J0); iv_init(&L24);
    iv_init(&k0); iv_init(&fac); iv_init(&r); iv_init(&l0);
    iv_init(&one); iv_init(&two); iv_init(&four); iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_frac_si(&R1_a, 1, 120); /* 2.5 * a = 1/120 < 3 * a = 1/100 */
    iv_set_str(&c11, "1.1"); iv_set_str(&J0, J24_s); iv_set_si(&l0, l24_si);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4);

    iv_mul(&t1, &c11, &R1_a);
    iv_require(mpfr_less_p(R1_a.hi, R->lo) && mpfr_less_p(t1.hi, Rs->lo), "tail_l_bound: R1 = 2.5a valid");
    iv_mul(&q, &c11, R); iv_div(&q, &q, Rs);
    iv_require_lt_exact(&q, "1/2", "tail_l_bound: q < 0.5");

    s10_bar_eval(&L24, ctx, 2, &J0, &R1_a);
    iv_mul(&t1, &four, &L24);
    iv_set_str(&t2, "1.9"); iv_mul(&t3, &t2, &J0); iv_sqr(&t2, &t3);
    iv_require(mpfr_greaterequal_p(t1.lo, t2.hi), "tail_l_bound: k_i >= 1.9*J_i - 1");
    iv_sub(&k0, &t3, &one);

    /* fac = 1 + 1 / (1 - 1.1^-2) = 1 + 121 / 21 = 142 / 21 */
    iv_set_frac_si(&fac, 142, 21);
    iv_pow_frac_si(&r, &q, 19, 10);
    iv_log(&t1, &q); iv_mul(&t1, &k0, &t1); iv_exp(&t1, &t1); /* q^k0 */

    iv_sub(&t2, &one, &r);
    iv_mul(&t3, &two, &l0); iv_add(&t3, &t3, &one); iv_div(&t3, &t3, &t2);
    iv_sqr(&t2, &t2); iv_mul(&L24, &two, &r); iv_div(&t2, &L24, &t2);
    iv_add(&t3, &t3, &t2);
    iv_mul(&t1, &fac, &t1); iv_mul(out, &t1, &t3);
    iv_up_point(out, out);

    iv_clear(&R1_a); iv_clear(&c11); iv_clear(&q); iv_clear(&J0); iv_clear(&L24);
    iv_clear(&k0); iv_clear(&fac); iv_clear(&r); iv_clear(&l0);
    iv_clear(&one); iv_clear(&two); iv_clear(&four); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

static inline void s10_rest210(
    iv_t *r2_out, iv_t *r1_out, iv_t *r0_out,
    const s11_ctx_t *ctx, const iv_t *R, const iv_t *Rs
) {
    iv_t s, J, b, mult, t1;
    iv_init(&s); iv_init(&J); iv_init(&b); iv_init(&mult); iv_init(&t1);

    /* rest2 */
    if (r2_out) {
        iv_set_si(&s, 0);
        for (int i = 0; i < 24; i++) {
            iv_set_si(&J, i + 2);
            s10_best_l(&b, ctx, 2, &J, R, Rs);
            iv_set_si(&mult, 2 * (i + 3) + 1);
            iv_mul(&t1, &mult, &b); iv_add(&s, &s, &t1);
        }
        iv_set_si(&J, 1); s10_best_l(&b, ctx, 2, &J, R, Rs);
        iv_set_si(&t1, 35); iv_sqrt(&t1, &t1); iv_mul(&t1, &t1, &b); iv_add(&s, &s, &t1);
        s10_tail_l_bound(&t1, ctx, "26", 27, R, Rs); iv_add(&s, &s, &t1);
        iv_up_point(r2_out, &s);
    }
    /* rest1 */
    if (r1_out) {
        iv_set_si(&s, 0);
        for (int i = 0; i < 24; i++) {
            iv_set_frac_si(&J, 2 * i + 3, 2);
            s10_best_l(&b, ctx, 1, &J, R, Rs);
            iv_set_si(&mult, 2 * (i + 2) + 1);
            iv_mul(&t1, &mult, &b); iv_add(&s, &s, &t1);
        }
        iv_set_frac_si(&J, 1, 2); s10_best_l(&b, ctx, 1, &J, R, Rs);
        iv_set_si(&t1, 10); iv_sqrt(&t1, &t1); iv_mul(&t1, &t1, &b); iv_add(&s, &s, &t1);
        s10_tail_l_bound(&t1, ctx, "25.5", 26, R, Rs); iv_add(&s, &s, &t1);
        iv_up_point(r1_out, &s);
    }
    /* rest0 */
    if (r0_out) {
        iv_set_si(&s, 0);
        for (int i = 0; i < 24; i++) {
            iv_set_si(&J, i + 1);
            s10_best_l(&b, ctx, 0, &J, R, Rs);
            iv_set_si(&mult, 2 * (i + 1) + 1);
            iv_mul(&t1, &mult, &b); iv_add(&s, &s, &t1);
        }
        s10_tail_l_bound(&t1, ctx, "25", 25, R, Rs); iv_add(&s, &s, &t1);
        iv_up_point(r0_out, &s);
    }

    iv_clear(&s); iv_clear(&J); iv_clear(&b); iv_clear(&mult); iv_clear(&t1);
}

static inline void s10_supy_and_ext3a(
    iv_t *cy_out, iv_t *cs_out, iv_t *ext3a_09_out, iv_t *ext3a_045_out,
    const s11_ctx_t *ctx, const s10_state_t *st
) {
    /* supy() on [3*a = 1/100, 1/20] in 200 subcells */
    const int n = 200;
    mpq_t lo_q, hi_q, step_q, u_q, v_q, qn;
    mpq_init(lo_q); mpq_init(hi_q); mpq_init(step_q); mpq_init(u_q); mpq_init(v_q); mpq_init(qn);
    mpq_set_si(lo_q, 1, 100); mpq_set_si(hi_q, 1, 20); mpq_set_si(qn, n, 1);
    mpq_sub(step_q, hi_q, lo_q); mpq_div(step_q, step_q, qn);

    iv_t cy, u_iv, v_iv, r01, r02, r10, r09, r045, x2, one, two, c24, c2400, t1, t2, t3;
    iv_init(&cy); iv_init(&u_iv); iv_init(&v_iv); iv_init(&r01); iv_init(&r02);
    iv_init(&r10); iv_init(&r09); iv_init(&r045); iv_init(&x2);
    iv_init(&one); iv_init(&two); iv_init(&c24); iv_init(&c2400);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);

    iv_set_si(&cy, 0); iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&c24, 24); iv_set_si(&c2400, 2400);
    iv_set_frac_si(&r01, 1, 100); iv_set_frac_si(&r02, 1, 50); iv_set_frac_si(&r10, 1, 10);
    iv_set_frac_si(&r09, 9, 100); iv_set_frac_si(&r045, 45, 1000);

    for (int i = 0; i < n; i++) {
        if (i == 0) mpq_set(u_q, lo_q);
        else mpq_set(u_q, v_q);
        if (i + 1 == n) mpq_set(v_q, hi_q);
        else mpq_add(v_q, u_q, step_q);
        iv_set_q(&u_iv, u_q); iv_set_q(&v_iv, v_q);

        s11_hp(&t1, ctx, &u_iv); iv_sqr(&t1, &t1);
        iv_div(&t2, &v_iv, &r10); iv_sqr(&t2, &t2); iv_mul(&t2, &two, &t2);
        s11_eh_x(&t3, ctx, &u_iv); iv_mul(&t3, &c2400, &t3); iv_mul(&t3, &t3, &st->M1);
        iv_add(&t2, &t2, &t3); iv_sqr(&t2, &t2);
        iv_add(&t1, &t1, &t2); iv_sqrt(&t1, &t1);
        iv_max(&cy, &cy, &t1);
    }
    iv_up_point(cy_out, &cy);

    s11_eh_x(&x2, ctx, &r02);
    /* z0 = 2 * 0.2^2 + 24 * x(0.02) * M1 / 0.01 = 2/25 + 2400 * x(0.02) * M1 */
    iv_set_frac_si(&t1, 2, 25);
    iv_mul(&t2, &c2400, &x2); iv_mul(&t2, &t2, &st->M1); iv_add(&t1, &t1, &t2);
    iv_add(&t2, &one, &x2); iv_sqr(&t2, &t2); iv_add(&t2, &one, &t2); iv_sqrt(&t2, &t2);
    iv_mul(&t2, &ctx->sq3, &t2);
    s10_rest210(&t3, NULL, NULL, ctx, &r02, &r10);
    iv_add(&t1, &t1, &t2); iv_add(&t1, &t1, &t3);
    iv_sqr(&t1, &t1); iv_add(&t1, &one, &t1); iv_sqrt(&t1, &t1);

    iv_sub(&t2, &one, &x2); iv_div(&t3, &x2, &t2); iv_mul(&t3, &two, &t3); iv_sub(&t3, &one, &t3);
    iv_div(cs_out, &t1, &t3); iv_up_point(cs_out, cs_out);

    /* ext3a(Rs) at 3*a = 1/100 for Rs in {0.09, 0.045} */
    const iv_t *Rs_list[2] = {&r09, &r045};
    iv_t *ext_out[2] = {ext3a_09_out, ext3a_045_out};
    s11_eh_x(&x2, ctx, &r01);
    for (int k = 0; k < 2; k++) {
        iv_t r2_, r1_, r0_; iv_init(&r2_); iv_init(&r1_); iv_init(&r0_);
        s10_rest210(&r2_, &r1_, &r0_, ctx, &r01, Rs_list[k]);
        iv_add(&t1, &one, &r0_); iv_sqr(&t1, &t1);
        iv_sqr(&t2, &r1_); iv_add(&t1, &t1, &t2);
        iv_add(&t2, &one, &x2); iv_sqr(&t2, &t2); iv_add(&t2, &one, &t2); iv_sqrt(&t2, &t2);
        iv_mul(&t2, &ctx->sq3, &t2); iv_add(&t2, &t2, &x2); iv_add(&t2, &t2, &r2_);
        iv_sqr(&t2, &t2); iv_add(&t1, &t1, &t2); iv_sqrt(ext_out[k], &t1);
        iv_up_point(ext_out[k], ext_out[k]);
        iv_clear(&r2_); iv_clear(&r1_); iv_clear(&r0_);
    }

    mpq_clear(lo_q); mpq_clear(hi_q); mpq_clear(step_q); mpq_clear(u_q); mpq_clear(v_q); mpq_clear(qn);
    iv_clear(&cy); iv_clear(&u_iv); iv_clear(&v_iv); iv_clear(&r01); iv_clear(&r02);
    iv_clear(&r10); iv_clear(&r09); iv_clear(&r045); iv_clear(&x2);
    iv_clear(&one); iv_clear(&two); iv_clear(&c24); iv_clear(&c2400);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

#endif /* G2_STEP10_TIY_TRANS_MPFR_H */
