#ifndef G2_STEP10_COLLAR_MPFR_H
#define G2_STEP10_COLLAR_MPFR_H

/*
 * Step 10 Outward-Rounded MPFR-192 Collar Corrector y_chi (core_repaired.py Sections 1.3-2.7)
 * at a = 1/300, s = 1/12000:
 *   - Energies Lu, Lx, Dq, Dq_clamp, Lg, Lgx, VX, Lxx, LgX, gV, EN = E(y_chi)^(1/2), L2V(0.195)
 *   - Mean-value kappa sweeps (values & all 10 gradient steps j = 0..9)
 *   - First positive zeros j_{5/2, 1} > 5.76 and j_{1, 1} > 3.82, Wigner-Poincare wV
 *   - Pointwise |dy_chi| at R = 0.0498 (ech), s*|grad dy_chi| on [0.04, 0.0499] (GC[0..4]),
 *     and orbit rms of dy_chi at R = 0.045 (rc).
 *
 * NEVER compile with -ffast-math.
 */

#include "step10_kapf_mpfr.h"

typedef struct {
    /* Certified Step 11 field envelopes */
    iv_t A1, A, B, AU;
    iv_t A1X, AX, BX;
    iv_t M1, zX0, zX1;
    /* Flattening, clamping, and potential constants */
    iv_t CCLAMP, e1, VP;
    iv_t C0m, C1m, EXf0, EXf1;
    /* Global & collar energies */
    iv_t Lu, Lx, one_v, Dq, Dq_clamp, sq8, Lg, Lgx, VX, Lxx, LgX;
    iv_t gV, h5, C1L, CV, EN, L2V_195;
    /* Ball & ladder constants */
    iv_t ka, kg, W5, W2, lam, l7, l35, tw, BS;
    iv_t ech, GC[5], rc;
    /* Section 3 kernel & mass constants */
    iv_t per[4], XR[4], Z[3], mi[3], mo[3], MA[3], gmm;
    iv_t cF, sF, sF1, cg1, cg0, tcop1, tcop2;
    /* Cached Bessel (0,0) & Yo tables */
    int kz_ready[2600];
    iv_t KZ[2600];
    int aa_ready[30001];
    iv_t aa_val[30001][3];
    int yo_ready[32];
    iv_t yo_val[32];
} s10_state_t;

/* vq(R1, R2) = pi^2 * (R2^4 - R1^4) / 32 */
static inline void s10_vq(iv_t *out, const s11_ctx_t *ctx, const iv_t *R1, const iv_t *R2) {
    iv_t t1, t2, c32;
    iv_init(&t1); iv_init(&t2); iv_init(&c32);
    iv_set_si(&c32, 32);
    iv_pow_ui(&t1, R2, 4); iv_pow_ui(&t2, R1, 4); iv_sub(&t1, &t1, &t2);
    iv_sqr(&t2, &ctx->pi_iv); iv_mul(&t1, &t2, &t1); iv_div(out, &t1, &c32);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&c32);
}

/* Max relative-to-EH cap (which=0: c0_rel, which=1: c1_rel) on [lo, hi] intersect [0.05, 0.15] */
static inline void s10_cmax(iv_t *out, const s11_ctx_t *ctx, const iv_t *lo, const iv_t *hi, int which) {
    iv_t r05; iv_init(&r05); iv_set_frac_si(&r05, 1, 20);
    iv_set_si(out, 0);
    if (mpfr_lessequal_p(hi->hi, r05.lo)) {
        iv_clear(&r05);
        return;
    }
    for (int i = 0; i < S11_N_CAPS_CELLS; i++) {
        const s11_rel_cell_t *rc = &ctx->rel_cells[i];
        if (mpfr_greater_p(rc->hi.hi, lo->lo) && mpfr_less_p(rc->lo.lo, hi->hi)) {
            const iv_t *v = (which == 0) ? &rc->c0_rel : &rc->c1_rel;
            iv_max(out, out, v);
        }
    }
    iv_up_point(out, out);
    iv_clear(&r05);
}

/* Max flat cap (which=0: d0_phi, which=1: d1_phi) on [lo, hi] subset [0.05, 0.12] */
static inline void s10_flat_max(iv_t *out, const s11_ctx_t *ctx, const char *lo_s, const char *hi_s, int which) {
    mpq_t lo_q, hi_q; mpq_init(lo_q); mpq_init(hi_q);
    mpq_set_exact_str(lo_q, lo_s); mpq_set_exact_str(hi_q, hi_s);
    iv_set_si(out, 0);
    for (int i = 0; i < S11_N_COLLAR_CELLS + 1; i++) {
        const s11_flat_cell_t *fc = (i < S11_N_COLLAR_CELLS) ? &ctx->flat_cells[i] : &ctx->outer_cells[0];
        if (mpq_cmp(fc->hi_q, lo_q) > 0 && mpq_cmp(fc->lo_q, hi_q) < 0) {
            const iv_t *v = (which == 0) ? &fc->d0_phi : &fc->d1_phi;
            iv_max(out, out, v);
        }
    }
    iv_up_point(out, out);
    mpq_clear(lo_q); mpq_clear(hi_q);
}

static inline void s10_Bv(iv_t *out, const s11_ctx_t *ctx, const iv_t *r) {
    iv_t t1, seven; iv_init(&t1); iv_init(&seven); iv_set_si(&seven, 7);
    iv_pow_ui(&t1, r, 7); iv_mul(&t1, &ctx->S6, &t1); iv_div(out, &t1, &seven);
    iv_clear(&t1); iv_clear(&seven);
}

static inline void s10_Mg(iv_t *out, const s10_state_t *st, const iv_t *p0, const iv_t *r) {
    iv_t one, r04, r005, r20, c20, c100, t1, t2;
    iv_init(&one); iv_init(&r04); iv_init(&r005); iv_init(&r20);
    iv_init(&c20); iv_init(&c100); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_frac_si(&r04, 1, 25); iv_set_frac_si(&r005, 1, 200);
    iv_set_frac_si(&r20, 1, 5); iv_set_si(&c20, 20); iv_set_si(&c100, 100);

    /* l35*(1 + AU*VP) + AU*l7/r */
    iv_mul(&t1, &st->AU, &st->VP); iv_add(&t1, &one, &t1); iv_mul(out, &st->l35, &t1);
    iv_mul(&t1, &st->AU, &st->l7); iv_div(&t1, &t1, r); iv_add(out, out, &t1);

    /* + (0 if 1.35*r <= p0 - 0.04 else AU*100*l35) */
    iv_mul(&t1, &st->lam, r); iv_sub(&t2, p0, &r04);
    if (!mpfr_lessequal_p(t1.hi, t2.lo)) {
        iv_mul(&t1, &st->AU, &c100); iv_mul(&t1, &t1, &st->l35);
        iv_add(out, out, &t1);
    }
    /* + (0 if p0 + 0.005 + 1.35*r <= 0.2 else AU*20*l35) */
    iv_mul(&t1, &st->lam, r); iv_add(&t1, p0, &t1); iv_add(&t1, &t1, &r005);
    if (!mpfr_lessequal_p(t1.hi, r20.lo)) {
        iv_mul(&t1, &st->AU, &c20); iv_mul(&t1, &t1, &st->l35);
        iv_add(out, out, &t1);
    }
    iv_clear(&one); iv_clear(&r04); iv_clear(&r005); iv_clear(&r20);
    iv_clear(&c20); iv_clear(&c100); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_wV(iv_t *out, const s11_ctx_t *ctx, const char *lo_s) {
    iv_t lo, R2, a2, L, ep, x, one, four, c16, t1, t2;
    iv_init(&lo); iv_init(&R2); iv_init(&a2); iv_init(&L); iv_init(&ep); iv_init(&x);
    iv_init(&one); iv_init(&four); iv_init(&c16); iv_init(&t1); iv_init(&t2);
    iv_set_str(&lo, lo_s); iv_set_si(&one, 1); iv_set_si(&four, 4); iv_set_si(&c16, 16);

    iv_sqr(&R2, &lo); iv_sqr(&a2, &ctx->a);
    iv_add(&t1, &R2, &a2); iv_sub(&t2, &R2, &a2);
    iv_require(mpfr_sgn(t2.lo) > 0, "s10_wV: R > a");
    iv_div(&t1, &t1, &t2); iv_log(&t1, &t1);
    iv_mul(&t2, &four, &a2); iv_div(&L, &t1, &t2);

    iv_div(&t1, &L, &ctx->pi_iv); iv_sqr(&t1, &t1);
    iv_sqr(&t2, &a2); iv_mul(&t2, &c16, &t2); iv_mul(&ep, &t2, &t1);
    iv_require(mpfr_less_p(ep.hi, one.lo), "s10_wV: ep < 1");

    s11_eh_x(&x, ctx, &lo);
    iv_sub(&t1, &one, &ep); iv_sqrt(&t1, &t1);
    iv_sub(&t2, &one, &x);  iv_sqrt(&t2, &t2);
    iv_mul(&t1, &t1, &t2);
    iv_div(out, &one, &t1);
    iv_up_point(out, out);

    iv_clear(&lo); iv_clear(&R2); iv_clear(&a2); iv_clear(&L); iv_clear(&ep); iv_clear(&x);
    iv_clear(&one); iv_clear(&four); iv_clear(&c16); iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_check_bessel_zeros(void) {
    const int n = 4000;
    iv_t lo1, span1, lo2, span2, three, z_lo, z_hi, z, sz, cz, j1, t1, t2;
    iv_init(&lo1); iv_init(&span1); iv_init(&lo2); iv_init(&span2); iv_init(&three);
    iv_init(&z_lo); iv_init(&z_hi); iv_init(&z); iv_init(&sz); iv_init(&cz); iv_init(&j1);
    iv_init(&t1); iv_init(&t2);
    iv_set_str(&lo1, "1.5"); iv_set_str(&span1, "4.26"); /* 5.76 - 1.5 */
    iv_set_str(&lo2, "0.5"); iv_set_str(&span2, "3.32"); /* 3.82 - 0.5 */
    iv_set_si(&three, 3);

    for (int i = 0; i < n; i++) {
        iv_set_frac_si(&t1, i, n);     iv_mul(&z_lo, &span1, &t1); iv_add(&z_lo, &lo1, &z_lo);
        iv_set_frac_si(&t1, i + 1, n); iv_mul(&z_hi, &span1, &t1); iv_add(&z_hi, &lo1, &z_hi);
        s11_iv_from_d_interval(&z, &z_lo, &z_hi);
        s11_sin(&sz, &z); s11_cos(&cz, &z);
        iv_sqr(&t1, &z); iv_sub(&t1, &three, &t1); iv_mul(&t1, &t1, &sz);
        iv_mul(&t2, &three, &z); iv_mul(&t2, &t2, &cz);
        iv_sub(&t1, &t1, &t2);
        iv_require(mpfr_sgn(t1.lo) > 0, "j_{5/2, 1} > 5.76");

        iv_set_frac_si(&t1, i, n);     iv_mul(&z_lo, &span2, &t1); iv_add(&z_lo, &lo2, &z_lo);
        iv_set_frac_si(&t1, i + 1, n); iv_mul(&z_hi, &span2, &t1); iv_add(&z_hi, &lo2, &z_hi);
        s11_iv_from_d_interval(&z, &z_lo, &z_hi);
        s11_bessel_j(&j1, 1, &z);
        iv_require(mpfr_sgn(j1.lo) > 0, "j_{1, 1} > 3.82");
    }

    iv_clear(&lo1); iv_clear(&span1); iv_clear(&lo2); iv_clear(&span2); iv_clear(&three);
    iv_clear(&z_lo); iv_clear(&z_hi); iv_clear(&z); iv_clear(&sz); iv_clear(&cz); iv_clear(&j1);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_Gj(
    iv_t *out, const s11_ctx_t *ctx, const s10_state_t *st,
    const iv_t *p0, const iv_t *p1, const iv_t *r
) {
    iv_t r05, r02, lo, hi, c0, c1, m, m1, one, c101, c576, t1, t2;
    iv_init(&r05); iv_init(&r02); iv_init(&lo); iv_init(&hi); iv_init(&c0); iv_init(&c1);
    iv_init(&m); iv_init(&m1); iv_init(&one); iv_init(&c101); iv_init(&c576);
    iv_init(&t1); iv_init(&t2);
    iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&r02, 1, 50);
    iv_set_si(&one, 1); iv_set_str(&c101, "1.01"); iv_set_str(&c576, "5.76");

    iv_sub(&t1, p0, r); iv_max(&lo, &r05, &t1);
    iv_add(&hi, p1, r);
    s10_cmax(&c0, ctx, &lo, &hi, 0);
    s10_cmax(&c1, ctx, &lo, &hi, 1);
    s10_Mg(&m, st, p0, r);
    iv_add(&m1, &m, &one);
    const iv_t *w = mpfr_less_p(t1.lo, r02.hi) ? &st->W5 : &st->W2;

    /* c0 * (C3*m + (C3 + CCLAMP) + C4b*m + C4b*(m+1)*w) */
    iv_add(&t1, &ctx->C3, &ctx->C4b); iv_mul(&t1, &t1, &m);
    iv_add(&t2, &ctx->C3, &st->CCLAMP); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4b, &m1); iv_mul(&t2, &t2, w); iv_add(&t1, &t1, &t2);
    iv_mul(out, &c0, &t1);

    /* + C4a*c1*AU + (r / 5.76)*C4a*c1*(m+1)*w */
    iv_mul(&t1, &ctx->C4a, &c1);
    iv_mul(&t2, &t1, &st->AU); iv_add(out, out, &t2);
    iv_div(&t2, r, &c576); iv_mul(&t2, &t2, &t1); iv_mul(&t2, &t2, &m1); iv_mul(&t2, &t2, w);
    iv_add(out, out, &t2);

    iv_mul(out, &st->e1, out); iv_mul(out, &c101, out);
    iv_up_point(out, out);

    iv_clear(&r05); iv_clear(&r02); iv_clear(&lo); iv_clear(&hi); iv_clear(&c0); iv_clear(&c1);
    iv_clear(&m); iv_clear(&m1); iv_clear(&one); iv_clear(&c101); iv_clear(&c576);
    iv_clear(&t1); iv_clear(&t2);
}

static inline int s10_ladder(
    iv_t L_r[12], iv_t L_q[12], const s11_ctx_t *ctx, const s10_state_t *st,
    long p0_n, long p0_d, long p1_n, long p1_d, long r0_n, long r0_d
) {
    mpq_t q_p0, q_p1, q_r, q_diff, q_sum, q_lim_p1, q_lim_lo, q_r05;
    mpq_init(q_p0); mpq_init(q_p1); mpq_init(q_r); mpq_init(q_diff); mpq_init(q_sum);
    mpq_init(q_lim_p1); mpq_init(q_lim_lo); mpq_init(q_r05);
    mpq_set_si(q_p0, p0_n, (unsigned long)p0_d); mpq_canonicalize(q_p0);
    mpq_set_si(q_p1, p1_n, (unsigned long)p1_d); mpq_canonicalize(q_p1);
    mpq_set_si(q_r,  r0_n, (unsigned long)r0_d); mpq_canonicalize(q_r);
    mpq_set_si(q_lim_p1, 499, 10000UL);
    mpq_set_si(q_lim_lo, 1, 200UL);
    mpq_set_si(q_r05,    1, 20UL);

    mpq_sub(q_diff, q_p0, q_r);
    iv_require(mpq_cmp(q_p1, q_lim_p1) <= 0 && mpq_cmp(q_diff, q_lim_lo) >= 0,
               "s10_ladder range check");

    iv_t p0, p1, r, bv, gj;
    iv_init(&p0); iv_init(&p1); iv_init(&r); iv_init(&bv); iv_init(&gj);
    iv_set_q(&p0, q_p0); iv_set_q(&p1, q_p1); iv_set_q(&r, q_r);

    int cnt = 0;
    iv_set(&L_r[0], &r);
    s10_Bv(&bv, ctx, &r); iv_sqrt(&bv, &bv);
    iv_div(&L_q[0], &st->EN, &bv);
    cnt = 1;

    for (;;) {
        mpq_add(q_sum, q_p1, q_r);
        if (mpq_cmp(q_sum, q_r05) <= 0) break;
        iv_require(cnt < 10, "s10_ladder length <= 10");
        s10_Gj(&gj, ctx, st, &p0, &p1, &r);
        mpq_div_2exp(q_r, q_r, 1);
        iv_set_q(&r, q_r);
        iv_set(&L_r[cnt], &r);
        iv_mul(&L_q[cnt], &st->tw, &gj);
        cnt++;
    }

    iv_clear(&p0); iv_clear(&p1); iv_clear(&r); iv_clear(&bv); iv_clear(&gj);
    mpq_clear(q_p0); mpq_clear(q_p1); mpq_clear(q_r); mpq_clear(q_diff); mpq_clear(q_sum);
    mpq_clear(q_lim_p1); mpq_clear(q_lim_lo); mpq_clear(q_r05);
    return cnt;
}

static inline void s10_cB(iv_t *out, const s11_ctx_t *ctx, const iv_t *Rm, const iv_t *rho) {
    iv_require(mpfr_greater_p(Rm->lo, ctx->a.hi), "s10_cB: Rm > a");
    iv_t a4, Rm6, th, dC, x_, F, de, c14_de, A_, c2, rho2, rho6;
    iv_t one, two, c10, c14, c24, c28, c32, c48, c152, t1, t2;
    iv_init(&a4); iv_init(&Rm6); iv_init(&th); iv_init(&dC); iv_init(&x_); iv_init(&F);
    iv_init(&de); iv_init(&c14_de); iv_init(&A_); iv_init(&c2); iv_init(&rho2); iv_init(&rho6);
    iv_init(&one); iv_init(&two); iv_init(&c10); iv_init(&c14); iv_init(&c24);
    iv_init(&c28); iv_init(&c32); iv_init(&c48); iv_init(&c152);
    iv_init(&t1); iv_init(&t2);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&c10, 10); iv_set_si(&c14, 14);
    iv_set_si(&c24, 24); iv_set_si(&c28, 28); iv_set_si(&c32, 32); iv_set_si(&c48, 48); iv_set_si(&c152, 152);

    iv_pow_ui(&a4, &ctx->a, 4); iv_pow_ui(&Rm6, Rm, 6);
    iv_div(&th, &a4, &Rm6);
    iv_mul(&t1, &c152, &th); iv_div(&dC, &t1, Rm);
    s11_eh_x(&x_, ctx, Rm);
    iv_sub(&F, &one, &x_);

    iv_mul(&t1, &two, &ctx->sq2); iv_mul(&t1, &t1, &ctx->sq7);
    iv_mul(&t2, &two, &x_); iv_mul(&t2, &t2, rho); iv_div(&t2, &t2, Rm);
    iv_add(&t1, &t1, &t2);
    iv_div(&t2, &x_, &F); iv_mul(&de, &t2, &t1);
    iv_sub(&c14_de, &c14, &de);
    iv_require(mpfr_sgn(c14_de.lo) > 0, "s10_cB: 14 - de > 0");

    iv_sqr(&rho2, rho); iv_pow_ui(&rho6, &rho2, 3);
    iv_div(&t1, &c24, &F);
    iv_mul(&t2, &two, &de); iv_add(&t2, &c28, &t2);
    iv_max(&t1, &t1, &t2);
    iv_mul(&t2, &c48, &th); iv_mul(&t2, &t2, &rho2); iv_add(&t1, &t1, &t2);
    iv_set_str(&t2, "0.1"); iv_add(&t1, &t1, &t2);
    iv_mul(&t1, &rho2, &t1); iv_div(&A_, &t1, &two);

    iv_mul(&t1, &c32, &A_); iv_mul(&t1, &t1, &th);
    iv_sqr(&t2, &dC); iv_mul(&t2, &rho6, &t2); iv_mul(&t2, &c10, &t2);
    iv_add(&t1, &t1, &t2); iv_div(&c2, &t1, &c14_de);

    iv_mul(&t1, &c2, &rho2); iv_add(&t1, &A_, &t1); iv_sqrt(&t1, &t1);
    iv_div(out, &t1, rho);
    iv_up_point(out, out);

    iv_clear(&a4); iv_clear(&Rm6); iv_clear(&th); iv_clear(&dC); iv_clear(&x_); iv_clear(&F);
    iv_clear(&de); iv_clear(&c14_de); iv_clear(&A_); iv_clear(&c2); iv_clear(&rho2); iv_clear(&rho6);
    iv_clear(&one); iv_clear(&two); iv_clear(&c10); iv_clear(&c14); iv_clear(&c24);
    iv_clear(&c28); iv_clear(&c32); iv_clear(&c48); iv_clear(&c152);
    iv_clear(&t1); iv_clear(&t2);
}

static inline void s10_init_collar(
    s10_state_t *st, const s11_ctx_t *ctx,
    const s11_ucert_t *u, const s11_field_caps_t *fc, const s11_annulus_t *ann
) {
    memset(st, 0, sizeof(*st));
    iv_init(&st->A1); iv_init(&st->A); iv_init(&st->B); iv_init(&st->AU);
    iv_init(&st->A1X); iv_init(&st->AX); iv_init(&st->BX);
    iv_init(&st->M1); iv_init(&st->zX0); iv_init(&st->zX1);
    iv_init(&st->CCLAMP); iv_init(&st->e1); iv_init(&st->VP);
    iv_init(&st->C0m); iv_init(&st->C1m); iv_init(&st->EXf0); iv_init(&st->EXf1);
    iv_init(&st->Lu); iv_init(&st->Lx); iv_init(&st->one_v); iv_init(&st->Dq);
    iv_init(&st->Dq_clamp); iv_init(&st->sq8); iv_init(&st->Lg); iv_init(&st->Lgx);
    iv_init(&st->VX); iv_init(&st->Lxx); iv_init(&st->LgX);
    iv_init(&st->gV); iv_init(&st->h5); iv_init(&st->C1L); iv_init(&st->CV);
    iv_init(&st->EN); iv_init(&st->L2V_195);
    iv_init(&st->ka); iv_init(&st->kg); iv_init(&st->W5); iv_init(&st->W2);
    iv_init(&st->lam); iv_init(&st->l7); iv_init(&st->l35); iv_init(&st->tw); iv_init(&st->BS);
    iv_init(&st->ech); for (int i = 0; i < 5; i++) iv_init(&st->GC[i]); iv_init(&st->rc);
    for (int j = 0; j < 4; j++) { iv_init(&st->per[j]); iv_init(&st->XR[j]); }
    for (int j = 0; j < 3; j++) { iv_init(&st->Z[j]); iv_init(&st->mi[j]); iv_init(&st->mo[j]); iv_init(&st->MA[j]); }
    iv_init(&st->gmm); iv_init(&st->cF); iv_init(&st->sF); iv_init(&st->sF1);
    iv_init(&st->cg1); iv_init(&st->cg0); iv_init(&st->tcop1); iv_init(&st->tcop2);

    iv_set(&st->A1, &fc->A1_M);
    iv_set(&st->A,  &ann->A_05_max);
    iv_set(&st->B,  &fc->Uc_M);
    iv_set(&st->AU, &ann->AU_04);
    iv_set(&st->A1X, &fc->A1_X);
    iv_set(&st->AX,  &fc->A_X);
    iv_set(&st->BX,  &fc->B_X);
    iv_set(&st->M1,  &u->M1);
    iv_set(&st->zX0, &u->zX0);
    iv_set(&st->zX1, &u->zX1);

    iv_set_str(&st->CCLAMP, "2.2");
    iv_set_str(&st->e1, "1.05");
    iv_set_str(&st->VP, "2.31");
    iv_t t1, t2, t3, one, two, four, r05, r15, pi2;
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&one); iv_init(&two); iv_init(&four);
    iv_init(&r05); iv_init(&r15); iv_init(&pi2);
    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&four, 4);
    iv_set_frac_si(&r05, 1, 20); iv_set_frac_si(&r15, 3, 20);
    iv_sqr(&pi2, &ctx->pi_iv);

    iv_sqr(&t1, &st->VP);
    iv_require(mpfr_less_p(ctx->vm_all.hi, t1.lo), "VM_all < VP^2");
    iv_require_lt_exact(&ctx->vex, "0.0813", "VEX < 0.0813");

    iv_set(&st->C0m, &ctx->S0_rel);
    iv_set(&st->C1m, &ctx->S1_rel);
    iv_set(&st->EXf0, &ctx->outer_cells[1].d0_phi);
    iv_set(&st->EXf1, &ctx->outer_cells[1].d1_phi);

    /* (1.4) Energies */
    iv_sqrt(&t1, &ctx->V7); iv_set_str(&t2, "1.001"); iv_mul(&st->Lu, &t1, &t2);
    iv_div(&st->Lx, &st->Lu, &ctx->sq2);
    s10_vq(&t1, ctx, &r05, &r15); iv_sqrt(&st->one_v, &t1);
    iv_add(&st->Dq, &st->Lx, &st->one_v);
    iv_div(&t1, &st->CCLAMP, &ctx->C3); iv_add(&t1, &one, &t1); iv_mul(&t1, &t1, &st->one_v);
    iv_add(&st->Dq_clamp, &st->Lx, &t1);
    iv_set_frac_si(&t1, 1, 8); iv_sqrt(&st->sq8, &t1);

    iv_mul(&t1, &two, &ctx->a); iv_sqr(&t1, &t1); iv_div(&t1, &one, &t1);
    iv_sqr(&t2, &r05); iv_div(&t2, &one, &t2); iv_sub(&t1, &t1, &t2);
    iv_div(&t2, &pi2, &two); iv_div(&t1, &t2, &t1); /* cap2 */
    iv_sqr(&t3, &ctx->a); iv_mul(&t3, &t2, &t3);    /* pot */
    iv_sqrt(&t1, &t1); iv_sqrt(&t3, &t3); iv_add(&t1, &t1, &t3);

    iv_t Vc; iv_init(&Vc); iv_set_si(&Vc, 0);
    iv_set_frac_si(&t3, 3, 16); iv_mul(&t3, &t3, &pi2);
    for (int i = 0; i < S11_N_COLLAR_CELLS + 1; i++) {
        const s11_flat_cell_t *fc_i = (i < S11_N_COLLAR_CELLS) ? &ctx->flat_cells[i] : &ctx->outer_cells[0];
        iv_pow_ui(&t2, &fc_i->hi, 4);
        iv_t lo4; iv_init(&lo4); iv_pow_ui(&lo4, &fc_i->lo, 4);
        iv_sub(&t2, &t2, &lo4); iv_clear(&lo4);
        iv_mul(&t2, &t3, &t2); iv_mul(&t2, &t2, &fc_i->vof);
        iv_add(&Vc, &Vc, &t2);
    }
    iv_mul(&t2, &ctx->vex, &ctx->V7); iv_add(&Vc, &Vc, &t2);
    iv_set_str(&t2, "1.001"); iv_mul(&Vc, &Vc, &t2);

    iv_mul(&t2, &ctx->sq3, &st->B); iv_mul(&t2, &t2, &t1);
    iv_sqrt(&t3, &Vc); iv_mul(&t3, &st->A, &t3);
    iv_add(&t2, &st->Lu, &t2); iv_add(&t2, &t2, &t3);
    iv_set_str(&t3, "1.01"); iv_mul(&st->Lg, &t3, &t2);
    iv_div(&st->Lgx, &st->Lg, &ctx->sq2);
    iv_clear(&Vc);

    iv_set_str(&t2, "0.6"); iv_pow_ui(&t2, &t2, 4); iv_mul(&t2, &pi2, &t2);
    iv_set_si(&t3, 32); iv_div(&st->VX, &t2, &t3);
    iv_sqrt(&st->Lxx, &st->VX);
    iv_mul(&t2, &two, &st->VX); iv_sqrt(&t2, &t2);
    iv_mul(&t3, &st->BX, &t1); iv_add(&t2, &t2, &t3);
    iv_pow_ui(&t3, &ctx->a, 4); iv_mul(&t3, &two, &t3); iv_mul(&t3, &pi2, &t3);
    iv_sqr(&t1, &r05); iv_div(&t3, &t3, &t1); iv_sqrt(&t3, &t3); iv_mul(&t3, &st->AX, &t3);
    iv_add(&t2, &t2, &t3);
    iv_set_str(&t3, "1.01"); iv_mul(&st->LgX, &t3, &t2);

    /* (2.1) Energy of y_chi */
    iv_set_str(&t1, "0.64"); /* 16 * 0.04 = 0.64 */
    iv_mul(&t1, &t1, &pi2); iv_set_si(&t2, 400); iv_div(&t1, &t2, &t1);
    iv_add(&t1, &one, &t1); iv_set_str(&t2, "0.02"); iv_add(&t1, &t1, &t2);
    iv_sqrt(&st->gV, &t1);

    s11_hp(&st->h5, ctx, &r05);
    iv_set_si(&st->C1L, 0);
    iv_set_si(&t3, 0);
    for (int i = 0; i < S11_N_CAPS_CELLS; i++) {
        const s11_rel_cell_t *rc = &ctx->rel_cells[i];
        s10_vq(&t1, ctx, &rc->lo, &rc->hi);
        iv_sqr(&t2, &rc->c1_rel); iv_mul(&t1, &t2, &t1);
        iv_add(&st->C1L, &st->C1L, &t1);
        iv_mul(&t2, &rc->c1_rel, &rc->hi);
        iv_max(&t3, &t3, &t2);
    }
    iv_sqrt(&st->C1L, &st->C1L);
    iv_mul(&t3, &t3, &st->h5);
    iv_mul(&t1, &four, &ctx->pi_iv); iv_div(&t1, &st->C1m, &t1);
    iv_max(&st->CV, &t3, &t1);

    /* EN = e1*(C3*C0m*Dq_clamp + C4a*CV*Dq + C4b*C0m*gV*Dq + C4a*A*C1L + C4b*C0m*Lgx) */
    iv_mul(&t1, &ctx->C3, &st->C0m); iv_mul(&t1, &t1, &st->Dq_clamp);
    iv_mul(&t2, &ctx->C4a, &st->CV); iv_mul(&t2, &t2, &st->Dq); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4b, &st->C0m); iv_mul(&t2, &t2, &st->gV); iv_mul(&t2, &t2, &st->Dq); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4a, &st->A); iv_mul(&t2, &t2, &st->C1L); iv_add(&t1, &t1, &t2);
    iv_mul(&t2, &ctx->C4b, &st->C0m); iv_mul(&t2, &t2, &st->Lgx); iv_add(&t1, &t1, &t2);
    iv_mul(&st->EN, &st->e1, &t1); iv_up_point(&st->EN, &st->EN);

    /* L2V(0.195) = sqrt((0.02 * hp(a))^2 + (0.195 * hp(0.02))^2) at a = 1/300! */
    s11_hp(&t1, ctx, &ctx->a); iv_set_str(&t2, "0.02"); iv_mul(&t1, &t2, &t1); iv_sqr(&t1, &t1);
    s11_hp(&t3, ctx, &t2); iv_set_str(&t2, "0.195"); iv_mul(&t3, &t2, &t3); iv_sqr(&t3, &t3);
    iv_add(&t1, &t1, &t3); iv_sqrt(&st->L2V_195, &t1); iv_up_point(&st->L2V_195, &st->L2V_195);

    /* (2.2)-(2.4) Verify value & gradient kappa sweeps (all 10 steps j = 0..9, incl. p = 0.09 j = 0..2) */
    iv_set_str(&st->ka, "1.11"); iv_set_str(&st->kg, "1.31");
    for (int idx = 0; idx < 22; idx++) {
        iv_t p, r, r1, s, kv;
        iv_init(&p); iv_init(&r); iv_init(&r1); iv_init(&s); iv_init(&kv);
        if (idx < 10) {
            iv_set_str(&p, "0.0498");
            iv_set_frac_si(&r, 448, 10000L << idx);
        } else if (idx == 10) {
            iv_set_frac_si(&p, 1, 20); iv_set_frac_si(&r, 45, 1000);
        } else if (idx == 11) {
            iv_set_frac_si(&p, 1, 20); iv_set_frac_si(&r, 45, 2000);
        } else if (idx < 19) {
            int j = idx - 12;
            iv_set_frac_si(&p, 1, 10);
            iv_set_frac_si(&r, 45, 1000L << j);
        } else {
            int j = idx - 19;
            iv_set_frac_si(&p, 9, 100);
            iv_set_frac_si(&r, 45, 1000L << j);
        }
        iv_set_str(&t1, "0.04");
        iv_set_str(&t2, mpfr_greater_p(r.lo, t1.hi) ? "0.28" : "0.24");
        iv_mul(&r1, &t2, &r);
        iv_set_str(&t2, "0.16"); iv_mul(&s, &t2, &r);
        iv_set_str(&t1, "0.02");
        int n_k = mpfr_greater_p(r.lo, t1.hi) ? 40 : 20;
        s10_kappa(&kv, ctx, &p, &r, &r1, &s, 16, n_k);
        iv_require(mpfr_less_p(kv.hi, st->ka.lo), "kappa (values) < 1.11");
        iv_clear(&p); iv_clear(&r); iv_clear(&r1); iv_clear(&s); iv_clear(&kv);
    }
    for (int i = 0; i < 5; i++) {
        long p0_e3 = 40 + 2 * i; /* 0.040 .. 0.048 */
        long diff_e3 = p0_e3 - 5;
        for (int j = 0; j < 10; j++) {
            iv_t q, r, r1, s, kv;
            iv_init(&q); iv_init(&r); iv_init(&r1); iv_init(&s); iv_init(&kv);
            iv_set_frac_si(&r, 3L * diff_e3, 4000L << j);
            iv_set_frac_si(&t1, p0_e3, 1000);
            iv_set_frac_si(&t2, diff_e3, 4000L << j);
            iv_sub(&q, &t1, &t2);
            if (j == 0) {
                s10_kbest(&kv, ctx, &q, &r, 16);
            } else {
                iv_set_str(&t1, "0.24"); iv_mul(&r1, &t1, &r);
                iv_set_str(&t1, "0.16"); iv_mul(&s, &t1, &r);
                s10_kappa(&kv, ctx, &q, &r, &r1, &s, 16, 20);
            }
            iv_require(mpfr_less_p(kv.hi, st->kg.lo), "kappa (gradients, j=0..9) < 1.31");
            iv_clear(&q); iv_clear(&r); iv_clear(&r1); iv_clear(&s); iv_clear(&kv);
        }
    }

    iv_set_str(&st->W5, "1.6"); iv_set_str(&st->W2, "1.05");
    s10_wV(&t1, ctx, "0.005"); iv_require(mpfr_less_p(t1.hi, st->W5.lo), "wV(0.005) < 1.6");
    s10_wV(&t1, ctx, "0.02");  iv_require(mpfr_less_p(t1.hi, st->W2.lo), "wV(0.02) < 1.05");
    s10_check_bessel_zeros();

    iv_set_str(&st->lam, "1.35");
    iv_pow_ui(&t1, &st->lam, 7); iv_sub(&t1, &t1, &one); iv_sqrt(&t1, &t1);
    iv_sub(&t2, &st->lam, &one); iv_div(&st->l7, &t1, &t2);
    iv_pow_frac_si(&st->l35, &st->lam, 7, 2);
    iv_set_si(&t1, 8); iv_mul(&st->tw, &t1, &ctx->sq2);
    iv_set_frac_si(&t1, 4, 3); iv_pow_frac_si(&st->BS, &t1, 7, 2);

    /* (2.5) |dy_chi| at R = 0.0498 */
    {
        iv_t p0, L_r[12], L_q[12];
        iv_init(&p0);
        for (int k = 0; k < 12; k++) { iv_init(&L_r[k]); iv_init(&L_q[k]); }
        int nL = s10_ladder(L_r, L_q, ctx, st, 498, 10000, 498, 10000, 448, 10000);
        iv_set_si(&t1, 0);
        for (int k = 0; k < nL; k++) iv_add(&t1, &t1, &L_q[k]);
        iv_mul(&st->ech, &st->ka, &t1); iv_up_point(&st->ech, &st->ech);

        /* (2.6) gradchi on 5 bands covering [0.04, 0.0499] */
        for (int i = 0; i < 5; i++) {
            iv_t r_q, rm, cb_v;
            iv_init(&r_q); iv_init(&rm); iv_init(&cb_v);
            long p0_n = 40 + 2 * i, p0_d = 1000;
            long p1_n = (i < 4) ? (42 + 2 * i) : 499;
            long p1_d = (i < 4) ? 1000 : 10000;
            long r0_n = 35 + 2 * i, r0_d = 1000;
            iv_set_frac_si(&p0, p0_n, p0_d);
            nL = s10_ladder(L_r, L_q, ctx, st, p0_n, p0_d, p1_n, p1_d, r0_n, r0_d);
            iv_set_si(&t1, 0);
            for (int k = 0; k < nL; k++) {
                iv_div(&r_q, &L_r[k], &four);
                iv_sub(&rm, &p0, &r_q);
                s10_cB(&cb_v, ctx, &rm, &r_q);
                iv_mul(&t2, &four, &cb_v); iv_div(&t2, &t2, &L_r[k]);
                iv_mul(&t2, &t2, &st->BS); iv_mul(&t2, &t2, &st->kg); iv_mul(&t2, &t2, &L_q[k]);
                iv_add(&t1, &t1, &t2);
            }
            iv_up_point(&st->GC[i], &t1);
            iv_clear(&r_q); iv_clear(&rm); iv_clear(&cb_v);
        }
        for (int k = 0; k < 12; k++) { iv_clear(&L_r[k]); iv_clear(&L_q[k]); }
        iv_clear(&p0);
    }

    /* (2.7) Orbit rms of dy_chi at R = 0.045 */
    {
        iv_t R0, tz, tau65, r0065, g1, V1, g2, V2, cst0, cst1, cst2;
        iv_init(&R0); iv_init(&tz); iv_init(&tau65); iv_init(&r0065);
        iv_init(&g1); iv_init(&V1); iv_init(&g2); iv_init(&V2);
        iv_init(&cst0); iv_init(&cst1); iv_init(&cst2);

        iv_set_str(&R0, "0.045"); iv_set_str(&tz, "0.0385"); iv_set_str(&r0065, "0.0065");
        s10_wV(&tau65, ctx, "0.0065");
        s11_eh_x(&t1, ctx, &r0065); iv_sub(&t1, &one, &t1); iv_sqrt(&t1, &t1); iv_mul(&t1, &tau65, &t1);
        iv_require_lt_exact(&t1, "1.05", "rms ball tau65*(1-x)^0.5 < 1.05");
        iv_set_str(&t1, "3.82"); iv_div(&t1, &tz, &t1); iv_mul(&t1, &t1, &tau65);
        iv_require_lt_exact(&t1, "1/75", "rms ball 0.0385/3.82*tau65 < 0.04/3");

        iv_set_str(&t1, "1.5"); iv_mul(&t1, &t1, &ctx->a); iv_sub(&t1, &R0, &t1);
        iv_require(mpfr_less_p(tz.hi, t1.lo), "rms ball 0.0385 < 0.045 - 1.5*a");

        /* Helper gz on (0.0615, 0.0855, 0.0215) and (0.05, 0.0615, 0.01) */
        const char *gz_tab[2][3] = {{"0.0615", "0.0855", "0.0215"}, {"0.05", "0.0615", "0.01"}};
        iv_t *g_out[2] = {&g1, &g2}, *V_out[2] = {&V1, &V2};
        for (int z = 0; z < 2; z++) {
            iv_t zlo, zhi, zde, n4, t3_v, ratio, m, m1, c0, c1;
            iv_init(&zlo); iv_init(&zhi); iv_init(&zde); iv_init(&n4); iv_init(&t3_v);
            iv_init(&ratio); iv_init(&m); iv_init(&m1); iv_init(&c0); iv_init(&c1);
            iv_set_str(&zlo, gz_tab[z][0]); iv_set_str(&zhi, gz_tab[z][1]); iv_set_str(&zde, gz_tab[z][2]);

            s10_vq(&t1, ctx, &zlo, &zhi);
            iv_pow_ui(&t2, &tz, 3); iv_set_frac_si(&t3, 32, 3); iv_mul(&t3, &t3, &ctx->pi_iv);
            iv_mul(&t3, &t3, &t2); iv_mul(V_out[z], &t1, &t3);

            iv_add(&t1, &zhi, &zde); iv_pow_ui(&t1, &t1, 4);
            iv_sub(&t3, &zlo, &zde); iv_pow_ui(&t3, &t3, 4); iv_sub(&n4, &t1, &t3);
            iv_add(&t1, &tz, &zde); iv_pow_ui(&t3_v, &t1, 3);

            iv_pow_ui(&t1, &zhi, 4); iv_pow_ui(&t3, &zlo, 4); iv_sub(&t1, &t1, &t3);
            iv_div(&ratio, &n4, &t1); iv_mul(&ratio, &ratio, &t3_v); iv_div(&ratio, &ratio, &t2);
            iv_sqrt(&ratio, &ratio);

            iv_mul(&t1, &st->AU, &st->VP); iv_add(&t1, &one, &t1);
            iv_mul(&t2, &st->AU, &ctx->sq2); iv_div(&t2, &t2, &zde); iv_add(&t1, &t1, &t2);
            iv_mul(&m, &ratio, &t1); iv_add(&m1, &m, &one);

            s10_cmax(&c0, ctx, &zlo, &zhi, 0);
            s10_cmax(&c1, ctx, &zlo, &zhi, 1);

            iv_add(&t1, &ctx->C3, &ctx->C4b); iv_mul(&t1, &t1, &m);
            iv_add(&t2, &ctx->C3, &st->CCLAMP); iv_add(&t1, &t1, &t2);
            iv_mul(&t2, &ctx->C4b, &m1); iv_mul(&t2, &t2, &st->W2); iv_add(&t1, &t1, &t2);
            iv_mul(&t1, &c0, &t1);

            iv_mul(&t2, &ctx->C4a, &c1); iv_mul(&t3, &t2, &st->AU); iv_add(&t1, &t1, &t3);
            iv_set_frac_si(&t3, 1, 75); iv_mul(&t2, &t2, &m1); iv_mul(&t2, &t2, &t3); iv_add(&t1, &t1, &t2);
            iv_set_str(&t2, "1.02"); iv_mul(&t2, &st->e1, &t2); iv_mul(g_out[z], &t2, &t1);
            iv_up_point(g_out[z], g_out[z]);

            iv_clear(&zlo); iv_clear(&zhi); iv_clear(&zde); iv_clear(&n4); iv_clear(&t3_v);
            iv_clear(&ratio); iv_clear(&m); iv_clear(&m1); iv_clear(&c0); iv_clear(&c1);
        }

        /* cst(r) = 1.001 * sqrt(2) / (pi^2 * r^2 * R0^(3/2)) */
        iv_pow_frac_si(&t1, &R0, 3, 2); iv_mul(&t1, &pi2, &t1);
        iv_set_str(&t2, "1.001"); iv_mul(&t2, &t2, &ctx->sq2);
        iv_sqr(&t3, &tz); iv_mul(&t3, &t1, &t3); iv_div(&cst0, &t2, &t3);
        iv_set_str(&t3, "0.0163"); iv_sqr(&t3, &t3); iv_mul(&t3, &t1, &t3); iv_div(&cst1, &t2, &t3);
        iv_set_str(&t3, "0.00499"); iv_sqr(&t3, &t3); iv_mul(&t3, &t1, &t3); iv_div(&cst2, &t2, &t3);

        iv_sqrt(&V1, &V1); iv_mul(&g1, &g1, &V1);
        iv_sqrt(&V2, &V2); iv_mul(&g2, &g2, &V2);
        iv_add(&t1, &st->EN, &g1); iv_add(&t1, &t1, &g2); iv_mul(&t1, &cst0, &t1);
        iv_mul(&t2, &cst1, &g1); iv_add(&t1, &t1, &t2);
        iv_mul(&t2, &cst2, &g2); iv_add(&t1, &t1, &t2);
        iv_up_point(&st->rc, &t1);

        iv_clear(&R0); iv_clear(&tz); iv_clear(&tau65); iv_clear(&r0065);
        iv_clear(&g1); iv_clear(&V1); iv_clear(&g2); iv_clear(&V2);
        iv_clear(&cst0); iv_clear(&cst1); iv_clear(&cst2);
    }

    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&one); iv_clear(&two); iv_clear(&four);
    iv_clear(&r05); iv_clear(&r15); iv_clear(&pi2);
}

#endif /* G2_STEP10_COLLAR_MPFR_H */
