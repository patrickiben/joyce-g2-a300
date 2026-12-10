#ifndef G2_SHARP_TORSION_H
#define G2_SHARP_TORSION_H

/*
 * Clean-Room Outward-Rounded MPFR-192 Sharp Continuum Torsion Evaluator for phi_a.
 *
 * Proved algebraic foundations (verified in exact Q in step04_trial/test_step04_identities_exact.py):
 *  1. Zero-cancellation radial coclosedness formula on R in [1/20, 11/100]:
 *       |dTheta(phi_rad)|_0 = (|delta_rat'(R)| / 3) * sqrt(2*(1+dC1)^2*(1+delta_rat)^(-8/3) + 4*(1+dC3)^2*(1+delta_rat)^(-2/3)),
 *     where dCi = 2 g_i, dAi = 2 g_i + R g_i', Ni = dAi + dCi + dAi*dCi, delta_rat = (N1 - N3)/(1 + N3).
 *  2. Exact linearized flat torsion PDE for u = chi(R) * beta_reg in Lambda^2_14(phi_0):
 *       *_0 d(DTheta_{phi_0}(du)) = Delta_0 u - (3/2) P_14(d delta_0 u),
 *     with Delta_0 beta_reg == 0, delta_0 beta_reg == 0, SU(2)_R S^3-invariance, and exact 14x14 operator norm:
 *       ||T_chi(R)||_{14->14} = max(|c2 + (3/2)c1r|, (5/2)|c1r|, (|c2 + 3 c1r| + sqrt(c2^2 + 3 c1r^2))/2),
 *     plus exact 7D first-derivative cross-term operator norm sqrt(7) * |chi'(R)| * |D_7D beta_reg|_0
 *     (proved in exact Q via C_1 C_1^* minimal polynomial G(G - 2I)(G - 7I) == 0 on Lambda^2_14(phi_0)).
 *  3. Exact 3-family Pythagorean foreign-pair distance enclosure across alpha, beta, gamma collars
 *     evaluated with sharp outward-rounded Gaussian Ewald kernels (valid for all d_min in (0, 1/2]):
 *       - alpha/gamma collars: d_for1 >= 1/4 - R_hi, d_for2 >= sqrt(2)/4 - R_hi
 *       - beta collar: partition delta = dist(x_5, {0,1/2}) in [0, 1/8] into 32 closed intervals.
 *  4. Exact harmonic-solenoidal vanishing on exterior {R >= 11/100}:
 *       d(DTheta_{phi_0}(d eta_B)) == 0  =>  |tau(phi_a)|_g <= sqrt(5) * k_g^5 * (sqrt(107/9) + (15/2)*d0) * d0 * d1.
 *
 * NEVER compile with -ffast-math.
 */

#include "../common/mpfr_jet3.h"
#include "ewald_bounds.h"

/* Exterior {R >= 11/100} sharp continuum torsion bound from certified (d0_phi, d1_phi, k_g) */
static inline void sharp_torsion_exterior(
    iv_t *tau_out, iv_t *tau2_out,
    const iv_t *d0_phi, const iv_t *d1_phi, const iv_t *k_g
) {
    iv_require_le_exact(d0_phi, "1/100", "sharp_torsion_exterior requires d0_phi <= 1/100");
    iv_t c0, h3_half, sq5, k5, m2, tmp;
    iv_init(&c0); iv_init(&h3_half); iv_init(&sq5); iv_init(&k5); iv_init(&m2); iv_init(&tmp);

    iv_set_frac_si(&tmp, 107, 9);
    iv_sqrt(&c0, &tmp);
    iv_set_frac_si(&h3_half, 15, 2);
    iv_set_si(&tmp, 5);
    iv_sqrt(&sq5, &tmp);
    iv_pow_ui(&k5, k_g, 5);

    iv_mul(&m2, &h3_half, d0_phi);
    iv_add(&m2, &c0, &m2);
    iv_mul(&tmp, &sq5, &k5);
    iv_mul(&tmp, &tmp, &m2);
    iv_mul(&tmp, &tmp, d0_phi);
    iv_mul(&tmp, &tmp, d1_phi);

    iv_up_point(tau_out, &tmp);
    iv_sqr(&tmp, tau_out);
    iv_up_point(tau2_out, &tmp);

    iv_clear(&c0); iv_clear(&h3_half); iv_clear(&sq5); iv_clear(&k5); iv_clear(&m2); iv_clear(&tmp);
}

/* Rigorous upper bound on sum_{sigma_2 != sigma_1} |D^k pot(F_fam(q^(sigma_2)))|_0 (k = 0, 1, WITHOUT Ba)
 * across all 3 home families sigma_1 in {alpha, beta, gamma} on {|q| <= R_hi}. */
static inline void sharp_foreign_pair_pot_bounds(
    iv_t *sum_k0_out, iv_t *sum_k1_out,
    const ewald_ctx_t *ew, const iv_t *R_hi
) {
    iv_t qtr, A, A2, d2, f1_0, f1_1, f2_0, f2_1, cur0, cur1, best0, best1, tmp, c4;
    iv_init(&qtr); iv_init(&A); iv_init(&A2); iv_init(&d2);
    iv_init(&f1_0); iv_init(&f1_1); iv_init(&f2_0); iv_init(&f2_1);
    iv_init(&cur0); iv_init(&cur1); iv_init(&best0); iv_init(&best1);
    iv_init(&tmp); iv_init(&c4);

    iv_set_frac_si(&qtr, 1, 4);
    iv_set_si(&c4, 4);
    iv_sub(&A, &qtr, R_hi);
    iv_require(mpfr_sgn(A.lo) > 0, "sharp_foreign_pair A = 1/4 - R_hi > 0");
    /* Use exact lower endpoint of A for conservative minimum distance! */
    mpfr_set(A.hi, A.lo, MPFR_RNDU);
    iv_sqr(&A2, &A);

    /* 1. Families alpha and gamma: d_for1 >= A, d_for2 >= sqrt(2)/4 - R_hi */
    iv_div(&tmp, &ew->sq2, &c4);
    iv_sub(&d2, &tmp, R_hi);
    mpfr_set(d2.hi, d2.lo, MPFR_RNDU);

    ewald_bound_Dk_pot_foreign_sharp(&f1_0, &f1_1, ew, &A);
    ewald_bound_Dk_pot_foreign_sharp(&f2_0, &f2_1, ew, &d2);
    iv_add(&best0, &f1_0, &f2_0); iv_up_point(&best0, &best0);
    iv_add(&best1, &f1_1, &f2_1); iv_up_point(&best1, &best1);

    /* 2. Family beta: x_5 is tangent, so delta = dist(x_5, {0, 1/2}) ranges over [0, 1/4], with
     *    d_alpha >= sqrt(delta^2 + A^2) and d_gamma >= sqrt((1/4 - delta)^2 + A^2).
     *    Because the sum f(d_alpha) + f(d_gamma) is invariant under delta <-> 1/4 - delta,
     *    partitioning [0, 1/8] into 32 closed intervals [m/256, (m+1)/256] covers all x_5 in R/Z. */
    iv_t dm_lo, dm_hi, s_a, s_g;
    iv_init(&dm_lo); iv_init(&dm_hi); iv_init(&s_a); iv_init(&s_g);
    for (int m = 0; m < 32; m++) {
        iv_set_frac_si(&dm_lo, m, 256);
        iv_set_frac_si(&dm_hi, m + 1, 256);

        /* d_alpha >= sqrt(dm_lo^2 + A^2) */
        iv_sqr(&tmp, &dm_lo);
        iv_add(&tmp, &tmp, &A2);
        iv_sqrt(&s_a, &tmp);

        /* d_gamma >= sqrt((1/4 - dm_hi)^2 + A^2) */
        iv_sub(&tmp, &qtr, &dm_hi);
        iv_require(mpfr_sgn(tmp.lo) >= 0, "1/4 - dm_hi >= 0");
        iv_sqr(&tmp, &tmp);
        iv_add(&tmp, &tmp, &A2);
        iv_sqrt(&s_g, &tmp);

        ewald_bound_Dk_pot_foreign_sharp(&f1_0, &f1_1, ew, &s_a);
        ewald_bound_Dk_pot_foreign_sharp(&f2_0, &f2_1, ew, &s_g);
        iv_add(&cur0, &f1_0, &f2_0); iv_up_point(&cur0, &cur0); iv_max(&best0, &best0, &cur0);
        iv_add(&cur1, &f1_1, &f2_1); iv_up_point(&cur1, &cur1); iv_max(&best1, &best1, &cur1);
    }
    iv_clear(&dm_lo); iv_clear(&dm_hi); iv_clear(&s_a); iv_clear(&s_g);

    iv_set(sum_k0_out, &best0);
    iv_set(sum_k1_out, &best1);

    iv_clear(&qtr); iv_clear(&A); iv_clear(&A2); iv_clear(&d2);
    iv_clear(&f1_0); iv_clear(&f1_1); iv_clear(&f2_0); iv_clear(&f2_1);
    iv_clear(&cur0); iv_clear(&cur1); iv_clear(&best0); iv_clear(&best1);
    iv_clear(&tmp); iv_clear(&c4);
}

/* Zero-cancellation radial coclosedness norm |dTheta(phi_rad)|_0 from tightened jet3 g1, g3 on R_iv */
static inline void sharp_radial_dtheta_norm(
    iv_t *out, const jet3_t *g1, const jet3_t *g3, const iv_t *R_iv
) {
    iv_t g1_0, g1_1, g1_2, g3_0, g3_1, g3_2;
    iv_t dC1, dC1p, dA1, dA1p, N1, N1p;
    iv_t dC3, dC3p, dA3, dA3p, N3, N3p;
    iv_t one, two, three, four, opN3, opN3_2, diffN, diffNp, drat, drat_p, op_drat;
    iv_t p_m83, p_m23, t1, t2, rad;

    iv_init(&g1_0); iv_init(&g1_1); iv_init(&g1_2);
    iv_init(&g3_0); iv_init(&g3_1); iv_init(&g3_2);
    iv_init(&dC1); iv_init(&dC1p); iv_init(&dA1); iv_init(&dA1p); iv_init(&N1); iv_init(&N1p);
    iv_init(&dC3); iv_init(&dC3p); iv_init(&dA3); iv_init(&dA3p); iv_init(&N3); iv_init(&N3p);
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four);
    iv_init(&opN3); iv_init(&opN3_2); iv_init(&diffN); iv_init(&diffNp);
    iv_init(&drat); iv_init(&drat_p); iv_init(&op_drat);
    iv_init(&p_m83); iv_init(&p_m23); iv_init(&t1); iv_init(&t2); iv_init(&rad);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);

    jet3_get_deriv(&g1_0, g1, 0); jet3_get_deriv(&g1_1, g1, 1); jet3_get_deriv(&g1_2, g1, 2);
    jet3_get_deriv(&g3_0, g3, 0); jet3_get_deriv(&g3_1, g3, 1); jet3_get_deriv(&g3_2, g3, 2);

    /* dCi = 2 g_i, dCi' = 2 g_i', dAi = 2 g_i + R g_i', dAi' = 3 g_i' + R g_i'' */
    iv_mul(&dC1, &two, &g1_0);
    iv_mul(&dC1p, &two, &g1_1);
    iv_mul(&t1, R_iv, &g1_1); iv_add(&dA1, &dC1, &t1);
    iv_mul(&t1, &three, &g1_1); iv_mul(&t2, R_iv, &g1_2); iv_add(&dA1p, &t1, &t2);

    iv_mul(&dC3, &two, &g3_0);
    iv_mul(&dC3p, &two, &g3_1);
    iv_mul(&t1, R_iv, &g3_1); iv_add(&dA3, &dC3, &t1);
    iv_mul(&t1, &three, &g3_1); iv_mul(&t2, R_iv, &g3_2); iv_add(&dA3p, &t1, &t2);

    /* Ni = dAi + dCi + dAi*dCi, Ni' = dAi' + dCi' + dAi'*dCi + dAi*dCi' */
    iv_mul(&t1, &dA1, &dC1); iv_add(&N1, &dA1, &dC1); iv_add(&N1, &N1, &t1);
    iv_mul(&t1, &dA1p, &dC1); iv_mul(&t2, &dA1, &dC1p);
    iv_add(&N1p, &dA1p, &dC1p); iv_add(&N1p, &N1p, &t1); iv_add(&N1p, &N1p, &t2);

    iv_mul(&t1, &dA3, &dC3); iv_add(&N3, &dA3, &dC3); iv_add(&N3, &N3, &t1);
    iv_mul(&t1, &dA3p, &dC3); iv_mul(&t2, &dA3, &dC3p);
    iv_add(&N3p, &dA3p, &dC3p); iv_add(&N3p, &N3p, &t1); iv_add(&N3p, &N3p, &t2);

    iv_add(&opN3, &one, &N3);
    iv_require(mpfr_sgn(opN3.lo) > 0, "1 + N3 > 0");
    iv_sqr(&opN3_2, &opN3);

    iv_sub(&diffN, &N1, &N3);
    iv_sub(&diffNp, &N1p, &N3p);
    iv_div(&drat, &diffN, &opN3);

    /* drat' = (diffNp * (1 + N3) - diffN * N3') / (1 + N3)^2 */
    iv_mul(&t1, &diffNp, &opN3);
    iv_mul(&t2, &diffN, &N3p);
    iv_sub(&t1, &t1, &t2);
    iv_div(&drat_p, &t1, &opN3_2);

    iv_add(&op_drat, &one, &drat);
    iv_require(mpfr_sgn(op_drat.lo) > 0, "1 + delta_rat > 0");
    iv_pow_frac_si(&p_m83, &op_drat, -8, 3);
    iv_pow_frac_si(&p_m23, &op_drat, -2, 3);

    /* rad = sqrt(2*(1+dC1)^2 * p_m83 + 4*(1+dC3)^2 * p_m23) */
    iv_add(&t1, &one, &dC1); iv_sqr(&t1, &t1); iv_mul(&t1, &two, &t1); iv_mul(&t1, &t1, &p_m83);
    iv_add(&t2, &one, &dC3); iv_sqr(&t2, &t2); iv_mul(&t2, &four, &t2); iv_mul(&t2, &t2, &p_m23);
    iv_add(&rad, &t1, &t2);
    iv_sqrt(&rad, &rad);

    iv_mag_up(&t1, &drat_p);
    iv_mul(&t1, &t1, &rad);
    iv_div(&t1, &t1, &three);
    iv_up_point(out, &t1);

    iv_clear(&g1_0); iv_clear(&g1_1); iv_clear(&g1_2);
    iv_clear(&g3_0); iv_clear(&g3_1); iv_clear(&g3_2);
    iv_clear(&dC1); iv_clear(&dC1p); iv_clear(&dA1); iv_clear(&dA1p); iv_clear(&N1); iv_clear(&N1p);
    iv_clear(&dC3); iv_clear(&dC3p); iv_clear(&dA3); iv_clear(&dA3p); iv_clear(&N3); iv_clear(&N3p);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four);
    iv_clear(&opN3); iv_clear(&opN3_2); iv_clear(&diffN); iv_clear(&diffNp);
    iv_clear(&drat); iv_clear(&drat_p); iv_clear(&op_drat);
    iv_clear(&p_m83); iv_clear(&p_m23); iv_clear(&t1); iv_clear(&t2); iv_clear(&rad);
}

/* Full sharp continuum collar torsion bound |tau(phi_a)|_g (and its square) on a closed collar cell [R_lo, R_hi] */
static inline void sharp_torsion_collar_cell(
    iv_t *tau_out, iv_t *tau2_out,
    const iv_t *Ba, const ewald_ctx_t *ew,
    const iv_t *R_iv, const iv_t *R_hi,
    const jet3_t *g1, const jet3_t *g3, const jet3_t *chi,
    const iv_t rad_norms[3], const iv_t *wreg_0, const iv_t *wreg_1, const iv_t *dw2_1,
    const iv_t *d0_phi, const iv_t *k_g
) {
    iv_require_le_exact(d0_phi, "1/100", "sharp_torsion_collar requires d0_phi <= 1/100");

    iv_t t_rad, t_w1, t_w2, t_nl;
    iv_init(&t_rad); iv_init(&t_w1); iv_init(&t_w2); iv_init(&t_nl);

    /* 1. Radial coclosedness |dTheta(phi_rad)|_0 */
    sharp_radial_dtheta_norm(&t_rad, g1, g3, R_iv);

    /* 2. Exact 14x14 operator norm ||T_chi(R)||_{14->14} and 7D first-derivative cutoff term */
    iv_t chi_1, chi_2, c1r, e1, e2, e3, disc, half, q32, q52, three, two;
    iv_t op_T, h_p0, h_p1, f_sum0, f_sum1, b_sharp0, b_sharp1, c_d1, abs_c1, tmp;
    iv_init(&chi_1); iv_init(&chi_2); iv_init(&c1r);
    iv_init(&e1); iv_init(&e2); iv_init(&e3); iv_init(&disc);
    iv_init(&half); iv_init(&q32); iv_init(&q52); iv_init(&three); iv_init(&two);
    iv_init(&op_T); iv_init(&h_p0); iv_init(&h_p1); iv_init(&f_sum0); iv_init(&f_sum1);
    iv_init(&b_sharp0); iv_init(&b_sharp1); iv_init(&c_d1); iv_init(&abs_c1); iv_init(&tmp);

    iv_set_frac_si(&half, 1, 2);
    iv_set_frac_si(&q32, 3, 2);
    iv_set_frac_si(&q52, 5, 2);
    iv_set_si(&two, 2);
    iv_set_si(&three, 3);

    jet3_get_deriv(&chi_1, chi, 1);
    jet3_get_deriv(&chi_2, chi, 2);
    iv_div(&c1r, &chi_1, R_iv);

    /* e1 = |chi'' + (3/2)*(chi'/R)| */
    iv_mul(&tmp, &q32, &c1r); iv_add(&tmp, &chi_2, &tmp); iv_mag_up(&e1, &tmp);
    /* e2 = (5/2) * |chi'/R| */
    iv_mag_up(&tmp, &c1r); iv_mul(&e2, &q52, &tmp); iv_up_point(&e2, &e2);
    /* e3 = (|chi'' + 3*(chi'/R)| + sqrt(chi''^2 + 3*(chi'/R)^2)) / 2 */
    iv_mul(&tmp, &three, &c1r); iv_add(&tmp, &chi_2, &tmp); iv_mag_up(&e3, &tmp);
    iv_sqr(&disc, &chi_2);
    iv_sqr(&tmp, &c1r); iv_mul(&tmp, &three, &tmp); iv_add(&disc, &disc, &tmp);
    iv_sqrt(&disc, &disc);
    iv_add(&e3, &e3, &disc);
    iv_mul(&e3, &half, &e3);
    iv_up_point(&e3, &e3);

    iv_max(&op_T, &e1, &e2);
    iv_max(&op_T, &op_T, &e3);
    iv_up_point(&op_T, &op_T);

    ewald_bound_Dk_pot_home_reg(&h_p0, ew, 0, R_hi);
    ewald_bound_Dk_pot_home_reg(&h_p1, ew, 1, R_hi);
    sharp_foreign_pair_pot_bounds(&f_sum0, &f_sum1, ew, R_hi);

    iv_add(&tmp, &h_p0, &f_sum0); iv_mul(&b_sharp0, Ba, &tmp); iv_up_point(&b_sharp0, &b_sharp0);
    iv_add(&tmp, &h_p1, &f_sum1); iv_mul(&b_sharp1, Ba, &tmp); iv_up_point(&b_sharp1, &b_sharp1);

    /* c_d1 = sqrt(7): exact proved operator norm of C_1 on R^7 x Lambda^2_14(phi_0) */
    iv_set_si(&tmp, 7);
    iv_sqrt(&c_d1, &tmp);
    iv_mag_up(&abs_c1, &chi_1);

    iv_mul(&t_w1, &op_T, &b_sharp0);
    iv_mul(&tmp, &c_d1, &abs_c1);
    iv_mul(&tmp, &tmp, &b_sharp1);
    iv_add(&t_w1, &t_w1, &tmp);
    iv_up_point(&t_w1, &t_w1);

    /* 3. Projection correction |d(DTheta_{phi_0}(w_2))|_0 <= (4*sqrt(5)/3) * |D w_2|_0 */
    iv_t c43;
    iv_init(&c43);
    iv_set_frac_si(&c43, 4, 3);
    iv_mul(&t_w2, &c43, &ew->sq5);
    iv_mul(&t_w2, &t_w2, dw2_1);
    iv_up_point(&t_w2, &t_w2);
    iv_clear(&c43);

    /* 4. Nonlinear interaction |d Delta_nl|_0 <= sqrt(5) * M2 * (rad1 * wreg0 + rad0 * wreg1 + wreg0 * wreg1) */
    iv_t c0, h3, m2, p1, p2, p3;
    iv_init(&c0); iv_init(&h3); iv_init(&m2); iv_init(&p1); iv_init(&p2); iv_init(&p3);
    iv_set_frac_si(&tmp, 107, 9); iv_sqrt(&c0, &tmp);
    iv_set_si(&h3, 15);
    iv_mul(&m2, &h3, d0_phi); iv_add(&m2, &c0, &m2);

    iv_mul(&p1, &rad_norms[1], wreg_0);
    iv_mul(&p2, &rad_norms[0], wreg_1);
    iv_mul(&p3, wreg_0, wreg_1);
    iv_add(&p1, &p1, &p2);
    iv_add(&p1, &p1, &p3);
    iv_mul(&t_nl, &ew->sq5, &m2);
    iv_mul(&t_nl, &t_nl, &p1);
    iv_up_point(&t_nl, &t_nl);

    /* 5. Sum all 4 pieces of |dTheta(phi_a)|_0 and multiply by k_g^5 for |tau(phi_a)|_g */
    iv_t k5, tot;
    iv_init(&k5); iv_init(&tot);
    iv_pow_ui(&k5, k_g, 5);
    iv_add(&tot, &t_rad, &t_w1);
    iv_add(&tot, &tot, &t_w2);
    iv_add(&tot, &tot, &t_nl);
    iv_mul(&tot, &k5, &tot);
    iv_up_point(tau_out, &tot);
    iv_sqr(&tot, tau_out);
    iv_up_point(tau2_out, &tot);

    iv_clear(&k5); iv_clear(&tot);
    iv_clear(&c0); iv_clear(&h3); iv_clear(&m2); iv_clear(&p1); iv_clear(&p2); iv_clear(&p3);
    iv_clear(&chi_1); iv_clear(&chi_2); iv_clear(&c1r);
    iv_clear(&e1); iv_clear(&e2); iv_clear(&e3); iv_clear(&disc);
    iv_clear(&half); iv_clear(&q32); iv_clear(&q52); iv_clear(&three); iv_clear(&two);
    iv_clear(&op_T); iv_clear(&h_p0); iv_clear(&h_p1); iv_clear(&f_sum0); iv_clear(&f_sum1);
    iv_clear(&b_sharp0); iv_clear(&b_sharp1); iv_clear(&c_d1); iv_clear(&abs_c1); iv_clear(&tmp);
    iv_clear(&t_rad); iv_clear(&t_w1); iv_clear(&t_w2); iv_clear(&t_nl);
}

#endif /* G2_SHARP_TORSION_H */
