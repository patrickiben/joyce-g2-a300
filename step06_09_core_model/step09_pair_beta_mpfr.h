#ifndef G2_STEP09_PAIR_BETA_MPFR_H
#define G2_STEP09_PAIR_BETA_MPFR_H

/*
 * Step 9 Clean-Room Core Model Pair Functional [du_X]_{1/2, s} & Physical-Volume Ball
 * Charge beta_b Certifier (a = 1, s = 1/40, b = 3/80, PER = 150, R_MAX_BOLT = 180):
 *  - Exact integer 35x35 & 245x245 G_2 contact matrices and Bochner commutator minimal
 *    polynomials ((Cw + 16)(Cw)(Cw - 8) = 0, (G7 + 24)(G7 + 8)(G7)(G7 - 16)(G7 - 24) = 0),
 *  - Outward-rounded 192-bit MPFR 35x35 LDL^T eigenvalue certifier (zero .mid() shortcut),
 *  - Zero-citation 192-bit MPFR EH scalar heat-kernel supremum (STEP06_FULL Section 24),
 *  - Consumes certified exact moments from data/step06_08_exact_a300.dat and N(0.005) from
 *    Step 8 comparison (zero P11.json, zero pair_inputs.json, zero s26_heatsup.json).
 */

#include "step09_alg_mpfr.h"

typedef struct {
    mb_t C3, C4, C5, c7, q2, r1, rho, chi1, lapchi, cH, ct;
} s9_short_consts_t;

static inline void s9_short_consts_init(s9_short_consts_t *S, const s8_mom_t *M) {
    mb_init(&S->C3); mb_init(&S->C4); mb_init(&S->C5); mb_init(&S->c7); mb_init(&S->q2);
    mb_init(&S->r1); mb_init(&S->rho); mb_init(&S->chi1); mb_init(&S->lapchi);
    mb_init(&S->cH); mb_init(&S->ct);

    mb_set(&S->c7, &M->c7); mb_set(&S->q2, &M->q2);
    mb_set_frac_si(&S->r1, 40, 100); mb_set_frac_si(&S->rho, 45, 100);

    /* Worst-case R_min = 1 lemma evaluation gives exact c_h, c_b, c_W, co[3], co[4], co5 */
    mb_t one, three, four, t1, t2, t3;
    mb_init(&one); mb_init(&three); mb_init(&four); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_set_si(&one, 1); mb_set_si(&three, 3); mb_set_si(&four, 4);

    s8_lemma_t L; s8_lemma_init(&L);
    iv_require(s8_lemma_eval(&L, &one, &S->rho), "s9_short_consts_init lemma at R=1 failed");

    mb_set_si(&S->C4, 0);
    for (int p = 0; p < 6; p++) mb_fma(&S->C4, &L.co[p], &M->FULL[p]);
    mb_up_point(&S->C4, &S->C4);
    mb_mul(&S->C5, &L.co5, &M->FULL[6]);
    mb_up_point(&S->C5, &S->C5);
    s8_lemma_clear(&L);

    /* C3 = M->C3c * sqrt((2/9) * (7/9)^{7/2}) */
    mb_set_frac_si(&t1, 7, 9);
    mb_mul(&t2, &t1, &t1); mb_mul(&t2, &t2, &t1);
    mb_sqrt(&t3, &t1); mb_mul(&t2, &t2, &t3);
    mb_set_frac_si(&t1, 2, 9); mb_mul(&t2, &t2, &t1);
    mb_sqrt(&t2, &t2);
    mb_mul(&S->C3, &M->C3c, &t2);
    mb_up_point(&S->C3, &S->C3);

    mb_sub(&t1, &S->rho, &S->r1);
    mb_set_frac_si(&t2, 15, 8); mb_div(&S->chi1, &t2, &t1);
    mb_sqrt(&t2, &three); mb_mul(&t3, &t1, &t1); mb_mul(&t2, &t2, &t3);
    mb_set_si(&t3, 10); mb_div(&S->lapchi, &t3, &t2);
    mb_div(&t2, &three, &S->r1); mb_fma(&S->lapchi, &t2, &S->chi1);

    /* cH = (1 - (2*rho)*cos(2*rho)/sin(2*rho))/rho^2, ct = 4*tan(rho)/rho */
    mb_t two, x2, sn, cs;
    mb_init(&two); mb_init(&x2); mb_init(&sn); mb_init(&cs);
    mb_set_si(&two, 2);
    mb_mul(&x2, &two, &S->rho);
    mb_sin(&sn, &x2); mb_cos(&cs, &x2);
    mb_mul(&t1, &x2, &cs); mb_div(&t1, &t1, &sn); mb_sub(&t1, &one, &t1);
    mb_mul(&t2, &S->rho, &S->rho); mb_div(&S->cH, &t1, &t2); mb_up_point(&S->cH, &S->cH);
    mb_sin(&sn, &S->rho); mb_cos(&cs, &S->rho);
    mb_div(&t1, &sn, &cs); mb_mul(&t1, &four, &t1);
    mb_div(&S->ct, &t1, &S->rho); mb_up_point(&S->ct, &S->ct);

    mb_clear(&two); mb_clear(&x2); mb_clear(&sn); mb_clear(&cs);
    mb_clear(&one); mb_clear(&three); mb_clear(&four); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

static inline void s9_short_consts_clear(s9_short_consts_t *S) {
    mb_clear(&S->C3); mb_clear(&S->C4); mb_clear(&S->C5); mb_clear(&S->c7); mb_clear(&S->q2);
    mb_clear(&S->r1); mb_clear(&S->rho); mb_clear(&S->chi1); mb_clear(&S->lapchi);
    mb_clear(&S->cH); mb_clear(&S->ct);
}

static inline void s9_cut_val(mb_t *out, const s9_short_consts_t *S, const s8_mom_t *M, const mb_t *t) {
    mb_t one, two, four, u, t1, t2, t3;
    mb_init(&one); mb_init(&two); mb_init(&four); mb_init(&u);
    mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_set_si(&one, 1); mb_set_si(&two, 2); mb_set_si(&four, 4);

    mb_mul(&t1, &S->r1, &S->r1); mb_mul(&t2, &four, t); mb_div(&u, &t1, &t2);
    mb_add(&t1, &one, &u); mb_sqrt(&t1, &t1);
    mb_div(&t2, &u, &two); mb_neg(&t2, &t2); mb_exp(&t2, &t2);
    mb_mul(&t3, &t1, &t2);

    mb_div(&t1, &M->mo_Q2, t); mb_add(&t1, &t1, &M->mo_Q0); mb_mul(&t1, &S->lapchi, &t1);
    mb_div(&t2, &M->mo_dQ2, t); mb_add(&t2, &t2, &M->mo_dQ0);
    mb_sqrt(&u, t); mb_div(&t2, &t2, &u);
    mb_mul(&u, &two, &S->chi1); mb_fma(&t1, &u, &t2);
    mb_mul(out, &t3, &t1);

    mb_clear(&one); mb_clear(&two); mb_clear(&four); mb_clear(&u);
    mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

/* Upper Riemann sums of int_0^t cut(x) dx and int_0^t (t - x) cut(x) dx for t <= 0.005 */
static inline void s9_cutint_mpfr(const s9_short_consts_t *S, const s8_mom_t *M,
                                  const mb_t *t, int n, mb_t *e0_out, mb_t *e1_out) {
    mb_t c005, lo, span, e0, e1, p, q, cq, t1, t2;
    mb_init(&c005); mb_init(&lo); mb_init(&span); mb_init(&e0); mb_init(&e1);
    mb_init(&p); mb_init(&q); mb_init(&cq); mb_init(&t1); mb_init(&t2);
    mb_set_frac_si(&c005, 5, 1000); mb_up_point(&c005, &c005);
    iv_require(mb_le_cert(t, &c005), "s9_cutint_mpfr t > 0.005");

    mb_set_si(&t1, 20); mb_div(&lo, t, &t1);
    mb_sub(&span, t, &lo);
    s9_cut_val(&cq, S, M, &lo);
    mb_mul(&e0, &lo, &cq);
    mb_mul(&e1, &e0, t);

    for (int i = 0; i < n; i++) {
        mb_set_frac_si(&t1, i, n); mb_mul(&t1, &span, &t1); mb_add(&p, &lo, &t1);
        mb_set_frac_si(&t1, i + 1, n); mb_mul(&t1, &span, &t1); mb_add(&q, &lo, &t1);
        s9_cut_val(&cq, S, M, &q);
        mb_sub(&t1, &q, &p);
        mb_fma(&e0, &t1, &cq);
        mb_sub(&t2, t, &p); mb_mul(&t1, &t1, &t2);
        mb_fma(&e1, &t1, &cq);
    }
    mb_up_point(e0_out, &e0);
    mb_up_point(e1_out, &e1);

    mb_clear(&c005); mb_clear(&lo); mb_clear(&span); mb_clear(&e0); mb_clear(&e1);
    mb_clear(&p); mb_clear(&q); mb_clear(&cq); mb_clear(&t1); mb_clear(&t2);
}

static inline void s9_rem_mpfr(mb_t *out, const s9_short_consts_t *S, const s8_mom_t *M,
                               const mb_t *t, int n_cut) {
    mb_t e0, e1, t1, t2, t3;
    mb_init(&e0); mb_init(&e1); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    s9_cutint_mpfr(S, M, t, n_cut, &e0, &e1);

    mb_set_frac_si(&t1, 4, 3); mb_mul(&t1, &t1, &S->C3);
    mb_sqrt(&t2, t); mb_mul(&t2, &t2, t); mb_mul(&t1, &t1, &t2);
    mb_mul(&t2, t, t);
    mb_set_si(&t3, 2); mb_div(&t3, &S->C4, &t3); mb_fma(&t1, &t3, &t2);
    mb_mul(&t2, &t2, t);
    mb_set_si(&t3, 6); mb_div(&t3, &S->C5, &t3); mb_fma(&t1, &t3, &t2);
    mb_add(&t1, &t1, &e1);

    mb_set_si(&t2, 16); mb_mul(&t2, &t2, t); mb_exp(&t2, &t2);
    mb_mul(&t1, &t1, &t2);
    mb_fma(&t1, &S->q2, t);
    mb_up_point(out, &t1);

    mb_clear(&e0); mb_clear(&e1); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

static inline void s9_kap_mpfr(mb_t *out, const s9_short_consts_t *S, const s8_mom_t *M,
                               const mb_t *t0, const mb_t *t1_in, int n_cut) {
    mb_t e0, e1, t1, t2, t3;
    mb_init(&e0); mb_init(&e1); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    s9_cutint_mpfr(S, M, t1_in, n_cut, &e0, &e1);

    mb_set_si(&t1, 2); mb_mul(&t1, &t1, &S->C3);
    mb_sqrt(&t2, t1_in); mb_mul(&t1, &t1, &t2);
    mb_fma(&t1, &S->C4, t1_in);
    mb_mul(&t2, t1_in, t1_in);
    mb_set_si(&t3, 2); mb_div(&t3, &S->C5, &t3); mb_fma(&t1, &t3, &t2);
    mb_add(&t1, &t1, &e0);

    mb_set_si(&t2, 16); mb_mul(&t2, &t2, t1_in); mb_exp(&t2, &t2);
    mb_mul(&t1, &t1, &t2);
    mb_add(&t1, &t1, &S->q2);
    mb_div(&t2, &S->c7, t0);
    mb_add(&t1, &t1, &t2);
    mb_up_point(out, &t1);

    mb_clear(&e0); mb_clear(&e1); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

static inline void s9_Gam7911(const mb_t *u, mb_t g_out[3]) {
    mb_t pi_b, sq_pi, em, u2, u3, u5, u7, u9, half, c32, c52, c72, c92, t1;
    mb_init(&pi_b); mb_init(&sq_pi); mb_init(&em); mb_init(&u2); mb_init(&u3);
    mb_init(&u5); mb_init(&u7); mb_init(&u9); mb_init(&half); mb_init(&c32);
    mb_init(&c52); mb_init(&c72); mb_init(&c92); mb_init(&t1);

    mb_pi(&pi_b); mb_sqrt(&sq_pi, &pi_b);
    mb_set_frac_si(&half, 1, 2); mb_set_frac_si(&c32, 3, 2); mb_set_frac_si(&c52, 5, 2);
    mb_set_frac_si(&c72, 7, 2); mb_set_frac_si(&c92, 9, 2);

    mb_mul(&u2, u, u); mb_mul(&u3, &u2, u); mb_mul(&u5, &u3, &u2);
    mb_mul(&u7, &u5, &u2); mb_mul(&u9, &u7, &u2);
    mb_neg(&t1, &u2); mb_exp(&em, &t1);
    s8_mb_erfc(&t1, u);
    mb_mul(&g_out[0], &sq_pi, &t1);
    mb_mul(&g_out[0], &g_out[0], &half); mb_fma(&g_out[0], u, &em);
    mb_mul(&g_out[0], &g_out[0], &c32);  mb_fma(&g_out[0], &u3, &em);
    mb_mul(&g_out[0], &g_out[0], &c52);  mb_fma(&g_out[0], &u5, &em);
    mb_mul(&g_out[1], &g_out[0], &c72);  mb_fma(&g_out[1], &u7, &em);
    mb_mul(&g_out[2], &g_out[1], &c92);  mb_fma(&g_out[2], &u9, &em);

    mb_clear(&pi_b); mb_clear(&sq_pi); mb_clear(&em); mb_clear(&u2); mb_clear(&u3);
    mb_clear(&u5); mb_clear(&u7); mb_clear(&u9); mb_clear(&half); mb_clear(&c32);
    mb_clear(&c52); mb_clear(&c72); mb_clear(&c92); mb_clear(&t1);
}

static inline void s9_corner_max(mb_t *out, const int64_t X[3][35][35], const long den[3],
                                 const mb_t p[2], const mb_t q[2]) {
    mb_t v; mb_init(&v);
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            s9_nrm_mpfr(&v, X, den, &p[i], &q[j]);
            if (i == 0 && j == 0) mb_set(out, &v);
            else mb_max(out, out, &v);
        }
    }
    mb_up_point(out, out);
    mb_clear(&v);
}

static inline void s9_contact_mpfr(const s9_alg_t *A, const mb_t *kp, int ny,
                                   mb_t *U_out, mb_t *UF_out, mb_t *Uq_out, mb_t *J_out) {
    mb_t pi_b, sq_pi, one, two, four, nine, W6, w_fac, sq_4kp, ymax, lgy, su[3];
    mb_t y0, y1, u_v, g0[3], g1[3], p0[3], p1[3], pa[2], qa[2], NM, NF, Nq, X1, tl, t1, t2, t3;
    mb_init(&pi_b); mb_init(&sq_pi); mb_init(&one); mb_init(&two); mb_init(&four); mb_init(&nine);
    mb_init(&W6); mb_init(&w_fac); mb_init(&sq_4kp); mb_init(&ymax); mb_init(&lgy);
    mb_init(&y0); mb_init(&y1); mb_init(&u_v); mb_init(&NM); mb_init(&NF); mb_init(&Nq);
    mb_init(&X1); mb_init(&tl); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    for (int i = 0; i < 3; i++) {
        mb_init(&su[i]); mb_set_si(&su[i], 0);
        mb_init(&g0[i]); mb_init(&g1[i]); mb_init(&p0[i]); mb_init(&p1[i]);
    }
    mb_init(&pa[0]); mb_init(&pa[1]); mb_init(&qa[0]); mb_init(&qa[1]);

    mb_pi(&pi_b); mb_sqrt(&sq_pi, &pi_b);
    mb_set_si(&one, 1); mb_set_si(&two, 2); mb_set_si(&four, 4); mb_set_si(&nine, 9);
    mb_mul(&t1, &pi_b, &pi_b); mb_mul(&t1, &t1, &pi_b);
    mb_set_frac_si(&t2, 16, 15); mb_mul(&W6, &t2, &t1);
    mb_div(&w_fac, &t2, &sq_pi); /* W6 * pi^{-7/2} = 16 / (15 * sqrt(pi)) */

    mb_mul(&t1, &four, kp); mb_sqrt(&sq_4kp, &t1);
    mb_mul(&t1, &two, kp); mb_sqrt(&t1, &t1); mb_mul(&ymax, &t1, &nine);
    mb_log(&lgy, &ymax);

    for (int i = 0; i < ny; i++) {
        mb_set_frac_si(&t1, i, ny); mb_mul(&t1, &lgy, &t1); mb_exp(&y0, &t1);
        mb_set_frac_si(&t1, i + 1, ny); mb_mul(&t1, &lgy, &t1); mb_exp(&y1, &t1);
        mb_div(&u_v, &y0, &sq_4kp); s9_Gam7911(&u_v, g0);
        mb_div(&u_v, &y1, &sq_4kp); s9_Gam7911(&u_v, g1);
        for (int k = 0; k < 3; k++) {
            mb_up_point(&p0[k], &g0[k]);
            s8_mb_lo_point(&p1[k], &g1[k]);
        }
        mb_set_si(&t1, -2);
        mb_mul(&pa[0], &t1, &p0[2]); mb_mul(&pa[1], &t1, &p1[2]);
        mb_set(&qa[0], &p0[1]); mb_set(&qa[1], &p1[1]);
        s9_corner_max(&NM, A->M_mat, A->M_den, pa, qa);
        s9_corner_max(&NF, A->F_mat, A->F_den, pa, qa);

        mb_set(&pa[0], &p0[1]); mb_set(&pa[1], &p1[1]);
        mb_set_frac_si(&t1, -1, 2);
        mb_mul(&qa[0], &t1, &p0[0]); mb_mul(&qa[1], &t1, &p1[0]);
        s9_corner_max(&Nq, A->q_mat, A->q_den, pa, qa);

        mb_div(&t1, &one, &y0); mb_div(&t2, &one, &y1); mb_sub(&t1, &t1, &t2);
        mb_fma(&su[0], &NM, &t1);
        mb_sub(&t1, &y1, &y0);
        mb_fma(&su[1], &NF, &t1);
        mb_fma(&su[2], &Nq, &t1);
    }

    mb_mul(&t1, &ymax, &ymax); mb_mul(&t2, &four, kp); mb_div(&X1, &t1, &t2);
    iv_require(mb_le_cert(&nine, &X1), "s9_contact_mpfr X1 < 9");
    mb_mul(&t1, &X1, &X1); mb_mul(&t1, &t1, &t1);
    mb_neg(&t2, &X1); mb_exp(&t2, &t2);
    mb_mul(&tl, &four, &sq_4kp); mb_mul(&tl, &tl, &t1); mb_mul(&tl, &tl, &t2);

    mb_t z_zero; mb_init(&z_zero); mb_set_si(&z_zero, 0);
    s9_nrm_mpfr(&t1, A->M_mat, A->M_den, &one, &z_zero);
    s9_nrm_mpfr(&t2, A->M_mat, A->M_den, &z_zero, &one);
    mb_mul(&t1, &two, &t1); mb_add(&t1, &t1, &t2); mb_fma(&su[0], &tl, &t1);

    s9_nrm_mpfr(&t1, A->F_mat, A->F_den, &one, &z_zero);
    s9_nrm_mpfr(&t2, A->F_mat, A->F_den, &z_zero, &one);
    mb_mul(&t1, &two, &t1); mb_add(&t1, &t1, &t2); mb_fma(&su[1], &tl, &t1);

    s9_nrm_mpfr(&t1, A->q_mat, A->q_den, &one, &z_zero);
    s9_nrm_mpfr(&t2, A->q_mat, A->q_den, &z_zero, &one);
    mb_add(&t1, &t1, &t2); mb_fma(&su[2], &tl, &t1);
    mb_clear(&z_zero);

    /* Jump at r = b using full 192-bit interval balls (al_, be_) */
    mb_t pf, al_, be_, c49_9;
    mb_init(&pf); mb_init(&al_); mb_init(&be_); mb_init(&c49_9);
    mb_div(&u_v, &one, &sq_4kp);
    s9_Gam7911(&u_v, g0);
    mb_mul(&t1, &pi_b, &pi_b); mb_mul(&t1, &t1, &pi_b); mb_mul(&t1, &t1, &sq_pi);
    mb_div(&pf, &one, &t1);
    mb_mul(&al_, &pf, &g0[1]);
    mb_set_frac_si(&t1, -1, 2); mb_mul(&t1, &t1, &pf); mb_mul(&be_, &t1, &g0[0]);

    s9_nrm_mpfr(&t1, A->q_mat, A->q_den, &al_, &be_);
    mb_mul(&t1, &t1, &t1);
    mb_set_frac_si(&c49_9, 49, 9);
    mb_mul(&t2, &W6, &W6); mb_div(&t2, &c49_9, &t2);
    mb_add(&t1, &t1, &t2);

    mb_set_si(&t2, 7); mb_div(&t3, &al_, &t2); mb_add(&t3, &t3, &be_); mb_abs(&t3, &t3);
    mb_mul(&t3, &two, &t3); mb_mul(&t3, &t3, &c49_9); mb_div(&t3, &t3, &W6);
    mb_add(&t1, &t1, &t3); mb_sqrt(&t1, &t1);
    mb_sqrt(&t2, &t2); mb_div(&t2, &W6, &t2); mb_mul(J_out, &t2, &t1);

    mb_mul(U_out,  &w_fac, &su[0]); mb_up_point(U_out, U_out);
    mb_mul(UF_out, &w_fac, &su[1]); mb_up_point(UF_out, UF_out);
    mb_mul(Uq_out, &w_fac, &su[2]); mb_up_point(Uq_out, Uq_out);
    mb_up_point(J_out, J_out);

    mb_clear(&pf); mb_clear(&al_); mb_clear(&be_); mb_clear(&c49_9);
    for (int i = 0; i < 3; i++) {
        mb_clear(&su[i]); mb_clear(&g0[i]); mb_clear(&g1[i]); mb_clear(&p0[i]); mb_clear(&p1[i]);
    }
    mb_clear(&pa[0]); mb_clear(&pa[1]); mb_clear(&qa[0]); mb_clear(&qa[1]);
    mb_clear(&pi_b); mb_clear(&sq_pi); mb_clear(&one); mb_clear(&two); mb_clear(&four); mb_clear(&nine);
    mb_clear(&W6); mb_clear(&w_fac); mb_clear(&sq_4kp); mb_clear(&ymax); mb_clear(&lgy);
    mb_clear(&y0); mb_clear(&y1); mb_clear(&u_v); mb_clear(&NM); mb_clear(&NF); mb_clear(&Nq);
    mb_clear(&X1); mb_clear(&tl); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

static inline void s9_G_semigroup(mb_t *out, const mb_t *Om, const mb_t *tstar, const mb_t *t) {
    iv_require(mb_gt_zero(t) && mb_le_cert(t, tstar), "s9_G_semigroup t out of (0, t*]");
    mb_t t1, t2, t3;
    mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_set_si(&t1, -2); mb_mul(&t1, &t1, Om); mb_mul(&t1, &t1, t); mb_exp(&t1, &t1);
    mb_set_si(&t2, -3); mb_mul(&t2, &t2, Om); mb_mul(&t2, &t2, t); mb_exp(&t2, &t2);
    mb_sub(&t1, &t1, &t2);
    mb_set_si(&t3, 2); mb_mul(&t1, &t3, &t1);
    iv_require(mb_gt_zero(&t1), "s9_G_semigroup denom <= 0");
    mb_div(&t1, Om, &t1);
    mb_sqrt(out, &t1);
    mb_up_point(out, out);
    mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

typedef struct {
    mb_t phi_eh;
    mb_t pair_model_core;
    mb_t outer_barrier;
    mb_t beta_ball_pt;
    mb_t beta_ball_pr;
} s9_res_t;

static inline void s9_res_init(s9_res_t *r) {
    mb_init(&r->phi_eh); mb_init(&r->pair_model_core); mb_init(&r->outer_barrier);
    mb_init(&r->beta_ball_pt); mb_init(&r->beta_ball_pr);
}

static inline void s9_res_clear(s9_res_t *r) {
    mb_clear(&r->phi_eh); mb_clear(&r->pair_model_core); mb_clear(&r->outer_barrier);
    mb_clear(&r->beta_ball_pt); mb_clear(&r->beta_ball_pr);
}

static inline void s9_certify_pair_and_beta(s9_res_t *res, const s8_mom_t *M,
                                            const mb_t *Nin_005, const mb_t *Rout_lo) {
    s9_alg_t *A = (s9_alg_t *)calloc(1, sizeof(*A));
    iv_require(A != NULL, "calloc s9_alg_t");
    s9_alg_init_and_verify(A);

    /* Self-check 28/9 identity from pair.py line 55 */
    {
        mb_t a7, bm1, k27, c28_9, diff, eps;
        mb_init(&a7); mb_init(&bm1); mb_init(&k27); mb_init(&c28_9); mb_init(&diff); mb_init(&eps);
        mb_set_si(&a7, 7); mb_set_si(&bm1, -1); mb_set_frac_si(&c28_9, 28, 9); mb_set_str(&eps, "1e-6");
        s9_nrm_mpfr(&k27, A->q_mat, A->q_den, &a7, &bm1);
        mb_sub(&diff, &k27, &c28_9); mb_abs(&diff, &diff);
        iv_require(mb_gt_strict(&eps, &diff), "s9 28/9 contact check failed");
        mb_clear(&a7); mb_clear(&bm1); mb_clear(&k27); mb_clear(&c28_9); mb_clear(&diff); mb_clear(&eps);
    }

    s9_eh_heatsup_phi_mpfr(&res->phi_eh);
    s9_short_consts_t S;
    s9_short_consts_init(&S, M);

    mb_t pi_b, sq_pi, W6, s_ch, b1, t2, two_t2, Om, tstar, Cp, L2, Y2, q_nrmsum, t1, u1, u2;
    mb_init(&pi_b); mb_init(&sq_pi); mb_init(&W6); mb_init(&s_ch); mb_init(&b1);
    mb_init(&t2); mb_init(&two_t2); mb_init(&Om); mb_init(&tstar); mb_init(&Cp);
    mb_init(&L2); mb_init(&Y2); mb_init(&q_nrmsum); mb_init(&t1); mb_init(&u1); mb_init(&u2);

    mb_pi(&pi_b); mb_sqrt(&sq_pi, &pi_b);
    mb_mul(&t1, &pi_b, &pi_b); mb_mul(&t1, &t1, &pi_b);
    mb_set_frac_si(&u1, 16, 15); mb_mul(&W6, &u1, &t1);
    mb_set_frac_si(&s_ch, 1, 40);
    mb_set_frac_si(&b1, 3, 80);
    mb_set_frac_si(&t2, 5, 1000);
    mb_set_frac_si(&two_t2, 1, 100);
    mb_set_frac_si(&Om, 171, 10); /* 16 + 11/10 */
    mb_set_frac_si(&t1, 3, 2); mb_log(&t1, &t1); mb_div(&tstar, &t1, &Om);

    /* Cp and L2 on X = EH_1 x T^3_{150}, truncated U = {R <= 180} x T^3_{150} */
    s9_pheat_X_mpfr(&u1, &two_t2, &res->phi_eh);
    mb_set_si(&t1, 32); mb_mul(&t1, &t1, &t2); mb_exp(&t1, &t1);
    mb_mul(&L2, &t1, &u1); mb_up_point(&L2, &L2);

    /* Yl = (180^4 * pi^2 / 4) * 150^3 */
    mb_mul(&t1, &pi_b, &pi_b);
    mb_set_si(&u1, ((180L * 180L * 180L * 180L) / 4L) * (150L * 150L * 150L));
    mb_mul(&t1, &t1, &u1);
    mb_mul(&Y2, &t1, &L2); mb_up_point(&Y2, &Y2);

    /* Cp = exp(16*t2) * phi_eh * (2*pi)^{-7/2} * (1 + 4*exp(-150^2/(4*t2)))^3 * 2 * t2 * kap(t2, t2) */
    s9_kap_mpfr(&u1, &S, M, &t2, &t2, 400);
    mb_mul(&u1, &u1, &t2);
    mb_set_si(&t1, 2); mb_mul(&u1, &u1, &t1);
    mb_mul(&u1, &u1, &res->phi_eh);
    mb_set_si(&t1, 16); mb_mul(&t1, &t1, &t2); mb_exp(&t1, &t1);
    mb_mul(&u1, &u1, &t1);
    mb_set_si(&t1, 2); mb_mul(&t1, &t1, &pi_b);
    mb_sqrt(&u2, &t1); mb_mul(&t1, &t1, &t1); mb_mul(&t1, &t1, &u2);
    mb_mul(&t1, &t1, &u2); mb_mul(&t1, &t1, &u2); /* (2*pi)^{7/2} */
    mb_div(&u1, &u1, &t1);
    mb_set_si(&t1, -(150L * 150L));
    mb_set_si(&u2, 4); mb_mul(&u2, &u2, &t2);
    mb_div(&t1, &t1, &u2); mb_exp(&t1, &t1);
    mb_set_si(&u2, 4); mb_mul(&t1, &u2, &t1);
    mb_set_si(&u2, 1); mb_add(&t1, &u2, &t1);
    mb_mul(&u2, &t1, &t1); mb_mul(&u2, &u2, &t1);
    mb_mul(&Cp, &u1, &u2); mb_up_point(&Cp, &Cp);

    {
        mb_t o1, z0; mb_init(&o1); mb_init(&z0); mb_set_si(&o1, 1); mb_set_si(&z0, 0);
        s9_nrm_mpfr(&t1, A->q_mat, A->q_den, &o1, &z0);
        s9_nrm_mpfr(&u1, A->q_mat, A->q_den, &z0, &o1);
        mb_add(&q_nrmsum, &t1, &u1);
        mb_clear(&o1); mb_clear(&z0);
    }

    /* 1. Core Model Pair functional across candidate (kp, tau) pairs (pout = 151/10 > 14.97 + 0.05) */
    static const long KP_P[4]  = {3,  2,  7,  5};
    static const long KP_Q[4]  = {2,  1,  4,  3};
    static const long TAU_P[4] = {1,  1,  1,  1};
    static const long TAU_Q[4] = {55, 50, 52, 54};
    int have_pair = 0;

    for (int ic = 0; ic < 4; ic++) {
        mb_t kp, tau, ts, tc, U, UF, Uq, J, flat, dH, dt, din, X4, tail, dchi, rm;
        mb_t rest, ghat, mis, A0, Gt, pout, bo, far_v, sm_v, tot_v;
        mb_init(&kp); mb_init(&tau); mb_init(&ts); mb_init(&tc);
        mb_init(&U); mb_init(&UF); mb_init(&Uq); mb_init(&J);
        mb_init(&flat); mb_init(&dH); mb_init(&dt); mb_init(&din);
        mb_init(&X4); mb_init(&tail); mb_init(&dchi); mb_init(&rm);
        mb_init(&rest); mb_init(&ghat); mb_init(&mis); mb_init(&A0);
        mb_init(&Gt); mb_init(&pout); mb_init(&bo); mb_init(&far_v); mb_init(&sm_v); mb_init(&tot_v);

        mb_set_frac_si(&kp, KP_P[ic], KP_Q[ic]);
        mb_set_frac_si(&tau, TAU_P[ic], TAU_Q[ic]);
        mb_mul(&t1, &b1, &b1); mb_mul(&ts, &kp, &t1);
        mb_add(&tc, &t2, &tau);
        iv_require(mb_le_cert(&tau, &tstar) && mb_gt_strict(&t2, &ts), "s9 kp/tau out of range");

        s9_contact_mpfr(A, &kp, 160, &U, &UF, &Uq, &J);
        mb_add(&t1, &U, &J); mb_set_frac_si(&u1, 2, 3); mb_mul(&flat, &u1, &t1);
        mb_mul(&t1, &s_ch, &b1);
        mb_mul(&u1, &S.cH, &UF); mb_mul(&dH, &t1, &u1);
        mb_mul(&u1, &S.ct, &Uq); mb_mul(&dt, &t1, &u1);
        mb_set_frac_si(&u1, 1, 3); mb_mul(&u1, &S.ct, &u1); mb_mul(&din, &t1, &u1);

        mb_mul(&t1, &S.r1, &S.r1);
        mb_set_si(&u1, 4); mb_mul(&u1, &u1, &ts); mb_div(&X4, &t1, &u1);
        mb_set_si(&u1, 9);
        iv_require(mb_le_cert(&u1, &X4), "s9 X4 < 9");

        mb_set_frac_si(&t1, 16, 15); mb_div(&t1, &t1, &sq_pi);
        mb_mul(&t1, &t1, &q_nrmsum);
        mb_mul(&u1, &X4, &X4); mb_sqrt(&u2, &X4); mb_mul(&u1, &u1, &u2);
        mb_set_si(&u2, 2); mb_mul(&u1, &u1, &u2);
        mb_neg(&u2, &X4); mb_exp(&u2, &u2); mb_mul(&u1, &u1, &u2);
        mb_mul(&tail, &t1, &u1); mb_up_point(&tail, &tail);

        mb_mul(&t1, &s_ch, &S.chi1); mb_mul(&dchi, &t1, &tail);
        s9_rem_mpfr(&t1, &S, M, &ts, 160);
        mb_add(&t1, &t1, &tail); mb_set_si(&u1, 2); mb_mul(&rm, &u1, &t1);

        /* Middle time integral [ts, tc] with N_m = 80 geometric intervals */
        const int Nm = 80;
        mb_div(&t1, &tc, &ts); mb_log(&u2, &t1);
        mb_set_si(&rest, 0);
        for (int i = 0; i < Nm; i++) {
            mb_t x0, x1, best_g, th_c[5];
            mb_init(&x0); mb_init(&x1); mb_init(&best_g);
            for (int q = 0; q < 5; q++) mb_init(&th_c[q]);
            mb_set_frac_si(&t1, i, Nm); mb_mul(&t1, &u2, &t1); mb_exp(&t1, &t1); mb_mul(&x0, &ts, &t1);
            mb_set_frac_si(&t1, i + 1, Nm); mb_mul(&t1, &u2, &t1); mb_exp(&t1, &t1); mb_mul(&x1, &ts, &t1);

            mb_set_frac_si(&t1, 1, 3); mb_mul(&th_c[0], &x0, &t1);
            mb_set_frac_si(&t1, 1, 4); mb_mul(&th_c[1], &x0, &t1);
            mb_set_frac_si(&t1, 45, 10000); mb_sub(&th_c[2], &x0, &t1);
            mb_set_frac_si(&t1, 4, 1000);   mb_sub(&th_c[3], &x0, &t1);
            mb_set_frac_si(&t1, 3, 1000);   mb_sub(&th_c[4], &x0, &t1);

            int got_th = 0;
            for (int q = 0; q < 5; q++) {
                mb_sub(&t1, &x1, &th_c[q]);
                if (mb_gt_zero(&th_c[q]) && mb_le_cert(&th_c[q], &tstar) && mb_le_cert(&t1, &t2)) {
                    mb_t gv, kv, d0;
                    mb_init(&gv); mb_init(&kv); mb_init(&d0);
                    mb_sub(&d0, &x0, &th_c[q]);
                    s9_G_semigroup(&gv, &Om, &tstar, &th_c[q]);
                    s9_kap_mpfr(&kv, &S, M, &d0, &t1, 60);
                    mb_mul(&gv, &gv, &kv); mb_up_point(&gv, &gv);
                    if (!got_th) { mb_set(&best_g, &gv); got_th = 1; }
                    else mb_min(&best_g, &best_g, &gv);
                    mb_clear(&gv); mb_clear(&kv); mb_clear(&d0);
                }
            }
            iv_require(got_th, "s9 middle integral no valid theta");
            mb_sub(&t1, &x1, &x0);
            mb_fma(&rest, &t1, &best_g);
            for (int q = 0; q < 5; q++) mb_clear(&th_c[q]);
            mb_clear(&x0); mb_clear(&x1); mb_clear(&best_g);
        }

        /* ghat = (3/2)^{3/2} * exp(Om*ts/2) * (c7 + (2/3)*ts*(kap(ts, ts) - c7/ts)) */
        s9_kap_mpfr(&t1, &S, M, &ts, &ts, 60);
        mb_div(&u1, &S.c7, &ts); mb_sub(&t1, &t1, &u1);
        mb_set_frac_si(&u1, 2, 3); mb_mul(&u1, &u1, &ts); mb_mul(&t1, &u1, &t1);
        mb_add(&t1, &S.c7, &t1);
        mb_mul(&u1, &Om, &ts); mb_set_frac_si(&u2, 1, 2); mb_mul(&u1, &u1, &u2); mb_exp(&u1, &u1);
        mb_mul(&t1, &t1, &u1);
        mb_set_frac_si(&u1, 3, 2); mb_sqrt(&u2, &u1); mb_mul(&u1, &u1, &u2);
        mb_mul(&ghat, &t1, &u1); mb_up_point(&ghat, &ghat);

        /* mis = (2/3)*W6*(5/16)*(2/7)*Cp*kp^{-7/2} + s*W6*b1^6*(5/16)*L2 */
        mb_sqrt(&u1, &kp); mb_mul(&t1, &kp, &kp); mb_mul(&t1, &t1, &kp); mb_mul(&t1, &t1, &u1);
        mb_div(&t1, &Cp, &t1);
        mb_set_frac_si(&u1, 5, 84); /* (2/3)*(5/16)*(2/7) = 20/336 = 5/84 */
        mb_mul(&t1, &t1, &u1); mb_mul(&mis, &W6, &t1);

        mb_mul(&t1, &b1, &b1); mb_mul(&u1, &t1, &t1); mb_mul(&t1, &u1, &t1); /* b1^6 */
        mb_mul(&t1, &t1, &s_ch); mb_mul(&t1, &t1, &W6); mb_mul(&t1, &t1, &L2);
        mb_set_frac_si(&u1, 5, 16); mb_fma(&mis, &t1, &u1);

        mb_add(&A0, &flat, &dH); mb_add(&A0, &A0, &dt); mb_add(&A0, &A0, &din);
        mb_add(&A0, &A0, &dchi); mb_add(&A0, &A0, &rm);
        s9_G_semigroup(&Gt, &Om, &tstar, &tau);

        /* Outer barrier bo for chord points <= pout = 151/10 (Core ends <= 14.97, length <= 0.025) */
        mb_set_frac_si(&pout, 151, 10);
        mb_sub(&t1, Rout_lo, &pout);
        iv_require(mb_gt_zero(&t1), "Rout_lo <= pout");
        mb_set_si(&u1, -80); mb_mul(&t1, &u1, &t1);
        mb_set_si(&u1, 80L * 80L + 4L * 80L); mb_fma(&t1, &u1, &tau);
        mb_exp(&t1, &t1); mb_mul(&bo, &Y2, &t1); mb_up_point(&bo, &bo);

        mb_mul(&t1, Nin_005, Nin_005); mb_add(&t1, &t1, &bo); mb_sqrt(&t1, &t1);
        mb_mul(&t1, &Gt, &t1); mb_add(&t1, &rest, &t1); mb_mul(&far_v, &s_ch, &t1);

        mb_set_frac_si(&u1, 4, 3); mb_sqrt(&u2, &kp);
        mb_mul(&t1, &ghat, &u1); mb_div(&sm_v, &t1, &u2);
        mb_max(&t1, &far_v, &sm_v);
        mb_add(&tot_v, &A0, &mis); mb_add(&tot_v, &tot_v, &t1);
        mb_up_point(&tot_v, &tot_v);

        if (!have_pair || mb_gt_strict(&res->pair_model_core, &tot_v)) {
            mb_set(&res->pair_model_core, &tot_v);
            mb_set(&res->outer_barrier, &bo);
            have_pair = 1;
        }

        mb_clear(&kp); mb_clear(&tau); mb_clear(&ts); mb_clear(&tc);
        mb_clear(&U); mb_clear(&UF); mb_clear(&Uq); mb_clear(&J);
        mb_clear(&flat); mb_clear(&dH); mb_clear(&dt); mb_clear(&din);
        mb_clear(&X4); mb_clear(&tail); mb_clear(&dchi); mb_clear(&rm);
        mb_clear(&rest); mb_clear(&ghat); mb_clear(&mis); mb_clear(&A0);
        mb_clear(&Gt); mb_clear(&pout); mb_clear(&bo); mb_clear(&far_v); mb_clear(&sm_v); mb_clear(&tot_v);
    }
    iv_require(have_pair, "s9 no pair candidate certified");

    /* 2. Physical-volume ball charge beta_b (STEP06_FULL Section 19.8-19.12 & 25, S0553.py) */
    {
        mb_t ball, m_, dens, four_pi_m72;
        mb_init(&ball); mb_init(&m_); mb_init(&dens); mb_init(&four_pi_m72);

        mb_set(&t1, &b1);
        for (int p = 0; p < 6; p++) mb_mul(&t1, &t1, &b1); /* b^7 */
        mb_mul(&t1, &W6, &t1); mb_set_si(&u1, 7); mb_div(&ball, &t1, &u1);

        mb_set_frac_si(&m_, 164, 100);
        mb_set_si(&t1, 24); mb_sqrt(&t1, &t1); mb_set_si(&u1, 3); mb_div(&t1, &t1, &u1);
        mb_mul(&u1, &m_, &m_); mb_mul(&u2, &b1, &b1); mb_mul(&u1, &u1, &u2);
        mb_set_si(&u2, 5); mb_div(&u1, &u1, &u2); mb_add(&t1, &t1, &u1);
        iv_require(mb_gt_strict(&m_, &t1), "s27_beta Riccati bootstrap failed");

        /* dens = (28/3) * (m_^2 / 20) * b^4 / 4 = (7/60) * m_^2 * b^4 */
        mb_mul(&t1, &b1, &b1); mb_mul(&t1, &t1, &t1);
        mb_mul(&u1, &m_, &m_); mb_mul(&t1, &t1, &u1);
        mb_set_frac_si(&u1, 7, 60); mb_mul(&dens, &u1, &t1);

        mb_set_si(&t1, 4); mb_mul(&t1, &t1, &pi_b);
        mb_sqrt(&u1, &t1); mb_mul(&t1, &t1, &t1); mb_mul(&t1, &t1, &u1);
        mb_mul(&t1, &t1, &u1); mb_mul(&t1, &t1, &u1);
        mb_set_si(&u1, 1); mb_div(&four_pi_m72, &u1, &t1);

        mb_t two_t2_m72; mb_init(&two_t2_m72);
        mb_sqrt(&u1, &two_t2); mb_mul(&t1, &two_t2, &two_t2); mb_mul(&t1, &t1, &u1);
        mb_mul(&t1, &t1, &u1); mb_mul(&t1, &t1, &u1);
        mb_set_si(&u1, 1); mb_div(&two_t2_m72, &u1, &t1);

        int have_beta = 0;
        for (long k = 9; k <= 15; k++) {
            mb_t t1_b, t1_m72, R_v, late_v, fl_v, sum_v, eight;
            mb_init(&t1_b); mb_init(&t1_m72); mb_init(&R_v); mb_init(&late_v);
            mb_init(&fl_v); mb_init(&sum_v); mb_init(&eight);
            mb_set_frac_si(&t1_b, k, 10000L);
            mb_set_si(&eight, 8);

            /* Verify (0.01 / t1)^{7/2} > 8 for pair monotonicity in d/s (Section 25(ii)) */
            mb_div(&t1, &two_t2, &t1_b);
            mb_sqrt(&u1, &t1); mb_mul(&t1, &t1, &t1); mb_mul(&t1, &t1, &u1);
            mb_mul(&t1, &t1, &u1); mb_mul(&t1, &t1, &u1);
            iv_require(mb_gt_strict(&t1, &eight), "s27_beta (0.01/t1)^{7/2} <= 8");

            mb_sqrt(&u1, &t1_b); mb_mul(&t1, &t1_b, &t1_b); mb_mul(&t1, &t1, &u1);
            mb_mul(&t1, &t1, &u1); mb_mul(&t1, &t1, &u1);
            mb_set_si(&u1, 1); mb_div(&t1_m72, &u1, &t1);

            s9_rem_mpfr(&R_v, &S, M, &t1_b, 400);
            mb_sub(&t1, &t1_m72, &two_t2_m72);
            mb_set_frac_si(&u1, 2, 7); mb_mul(&t1, &t1, &u1); mb_mul(&t1, &Cp, &t1);
            mb_add(&t1, &t1, &L2); mb_mul(&late_v, &ball, &t1);

            /* fl = ball * (4*pi)^{-7/2} * (7/6 + (49/81)*b^2/(4*t1)) * (2/7) * t1^{-7/2} */
            mb_mul(&t1, &b1, &b1);
            mb_set_si(&u2, 4); mb_mul(&u2, &u2, &t1_b); mb_div(&t1, &t1, &u2);
            mb_set_frac_si(&u2, 49, 81); mb_mul(&t1, &t1, &u2);
            mb_set_frac_si(&u2, 7, 6); mb_add(&t1, &u2, &t1);
            mb_mul(&t1, &t1, &u1); /* *(2/7) */
            mb_mul(&t1, &t1, &t1_m72);
            mb_mul(&t1, &t1, &four_pi_m72);
            mb_mul(&fl_v, &ball, &t1);

            mb_add(&sum_v, &R_v, &late_v);
            mb_add(&sum_v, &sum_v, &fl_v);
            mb_add(&sum_v, &sum_v, &dens);
            mb_up_point(&sum_v, &sum_v);

            if (!have_beta || mb_gt_strict(&res->beta_ball_pt, &sum_v)) {
                mb_set(&res->beta_ball_pt, &sum_v);
                have_beta = 1;
            }
            mb_clear(&t1_b); mb_clear(&t1_m72); mb_clear(&R_v); mb_clear(&late_v);
            mb_clear(&fl_v); mb_clear(&sum_v); mb_clear(&eight);
        }
        iv_require(have_beta, "s9 no beta certified");
        mb_set_si(&t1, 2);
        mb_mul(&res->beta_ball_pr, &t1, &res->beta_ball_pt);
        mb_up_point(&res->beta_ball_pr, &res->beta_ball_pr);

        mb_clear(&two_t2_m72);
        mb_clear(&ball); mb_clear(&m_); mb_clear(&dens); mb_clear(&four_pi_m72);
    }

    s9_short_consts_clear(&S);
    mb_clear(&pi_b); mb_clear(&sq_pi); mb_clear(&W6); mb_clear(&s_ch); mb_clear(&b1);
    mb_clear(&t2); mb_clear(&two_t2); mb_clear(&Om); mb_clear(&tstar); mb_clear(&Cp);
    mb_clear(&L2); mb_clear(&Y2); mb_clear(&q_nrmsum); mb_clear(&t1); mb_clear(&u1); mb_clear(&u2);
    free(A);
}

#endif /* G2_STEP09_PAIR_BETA_MPFR_H */
