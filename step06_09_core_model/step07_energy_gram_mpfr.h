#ifndef G2_STEP07_ENERGY_GRAM_MPFR_H
#define G2_STEP07_ENERGY_GRAM_MPFR_H

/*
 * Step 7 Outward-Rounded 192-bit MPFR R^3 Polynomial-Weight Gram Factorization
 * and Hermitian Matrix Spectral Radius Upper Bound (Cholesky + Gershgorin).
 */

#include "common/mpfr_ball.h"

static inline void s7_vphi_mpfr(mb_t *out, const mb_t *c_val, int m) {
    mb_t pi_b, pi2, sq_c, t1, t2;
    mb_init(&pi_b); mb_init(&pi2); mb_init(&sq_c); mb_init(&t1); mb_init(&t2);
    mb_pi(&pi_b); mb_mul(&pi2, &pi_b, &pi_b);
    mb_sqrt(&sq_c, c_val);
    if (m == 2) {
        mb_div(out, &pi2, &sq_c);
    } else if (m == 3) {
        mb_mul(&t1, c_val, &sq_c); mb_set_si(&t2, 4); mb_mul(&t1, &t1, &t2);
        mb_div(out, &pi2, &t1);
    } else {
        iv_require(m == 4, "Vphi m in {2,3,4}");
        mb_mul(&t1, c_val, c_val); mb_mul(&t1, &t1, &sq_c);
        mb_set_si(&t2, 8); mb_mul(&t1, &t1, &t2);
        mb_div(out, &pi2, &t1);
    }
    mb_clear(&pi_b); mb_clear(&pi2); mb_clear(&sq_c); mb_clear(&t1); mb_clear(&t2);
}

static inline void s7_gram_and_factor_mpfr(const mb_t t[8], const mb_t w[8],
                                           const mb_t *c_val, int m,
                                           mb_t K0[16][16], mb_t K1[8][8], mb_t K2[8][8],
                                           mb_t d0[16], mb_t d1[8], mb_t d2[8],
                                           mb_t F0[16][16], int *r0_out,
                                           mb_t F1[8][8], int *r1_out,
                                           mb_t F2[8][8], int *r2_out,
                                           mb_t *zm_out) {
    static const long COMB[5][5] = {
        {1,0,0,0,0}, {1,1,0,0,0}, {1,2,1,0,0}, {1,3,3,1,0}, {1,4,6,4,1}
    };
    mb_t pi_b, one_b, two_b, four_b, twlv_b, sxtn_b, cpow[5], t1, t2;
    mb_t sum_t, tau, I_arr[8], mom[3], Ai, Aj, Bi, Bj, z01, z10, z11;
    mb_init(&pi_b); mb_init(&one_b); mb_init(&two_b); mb_init(&four_b);
    mb_init(&twlv_b); mb_init(&sxtn_b); mb_init(&t1); mb_init(&t2);
    mb_init(&sum_t); mb_init(&tau);
    for (int p = 0; p < 8; p++) mb_init(&I_arr[p]);
    for (int p = 0; p < 3; p++) mb_init(&mom[p]);
    mb_init(&Ai); mb_init(&Aj); mb_init(&Bi); mb_init(&Bj);
    mb_init(&z01); mb_init(&z10); mb_init(&z11);
    mb_pi(&pi_b); mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&four_b, 4);
    mb_set_si(&twlv_b, 12); mb_set_si(&sxtn_b, 16);
    for (int r = 0; r <= m; r++) {
        mb_init(&cpow[r]);
        if (r == 0) mb_set_si(&cpow[0], 1);
        else mb_mul(&cpow[r], &cpow[r - 1], c_val);
    }

    for (int i = 0; i < 8; i++) {
        for (int j = i; j < 8; j++) {
            mb_add(&sum_t, &t[i], &t[j]);
            mb_mul(&t1, &t[i], &t[j]); mb_div(&tau, &t1, &sum_t);
            mb_mul(&t1, &four_b, &pi_b); mb_mul(&t1, &t1, &sum_t);
            mb_sqrt(&t2, &t1); mb_mul(&t1, &t1, &t2);
            mb_mul(&t2, &w[i], &w[j]); mb_div(&I_arr[0], &t2, &t1);
            for (int p = 1; p <= m + 2; p++) {
                mb_set_si(&t1, 2L * (2L * p + 1L));
                mb_mul(&t1, &t1, &tau);
                mb_mul(&I_arr[p], &I_arr[p - 1], &t1);
            }
            for (int p = 0; p < 3; p++) {
                mb_set_si(&mom[p], 0);
                for (int r = 0; r <= m; r++) {
                    mb_set_si(&t1, COMB[m][r]);
                    mb_mul(&t1, &t1, &cpow[m - r]);
                    mb_fma(&mom[p], &t1, &I_arr[p + r]);
                }
            }
            mb_mul(&t1, &t[i], &t[i]); mb_mul(&t1, &t1, &twlv_b); mb_div(&Ai, &one_b, &t1);
            mb_mul(&t1, &t[j], &t[j]); mb_mul(&t1, &t1, &twlv_b); mb_div(&Aj, &one_b, &t1);
            mb_mul(&t1, &two_b, &t[i]); mb_div(&Bi, &one_b, &t1); mb_neg(&Bi, &Bi);
            mb_mul(&t1, &two_b, &t[j]); mb_div(&Bj, &one_b, &t1); mb_neg(&Bj, &Bj);

            mb_mul(&z01, &Aj, &mom[1]); mb_fma(&z01, &Bj, &mom[0]);
            mb_mul(&z10, &Ai, &mom[1]); mb_fma(&z10, &Bi, &mom[0]);
            mb_mul(&t1, &Ai, &Aj); mb_mul(&z11, &t1, &mom[2]);
            mb_mul(&t1, &Ai, &Bj); mb_fma(&t1, &Bi, &Aj); mb_fma(&z11, &t1, &mom[1]);
            mb_mul(&t1, &Bi, &Bj); mb_fma(&z11, &t1, &mom[0]);

            mb_set(&K0[i][j], &mom[0]); mb_set(&K0[j][i], &mom[0]);
            mb_set(&K0[8 + i][8 + j], &z11); mb_set(&K0[8 + j][8 + i], &z11);
            mb_set(&K0[i][8 + j], &z01); mb_set(&K0[8 + j][i], &z01);
            mb_set(&K0[j][8 + i], &z10); mb_set(&K0[8 + i][j], &z10);

            mb_mul(&t1, &t[i], &t[j]); mb_mul(&t2, &four_b, &t1);
            mb_div(&K1[i][j], &mom[1], &t2); mb_set(&K1[j][i], &K1[i][j]);
            mb_mul(&t2, &t1, &t1); mb_mul(&t2, &t2, &sxtn_b);
            mb_div(&K2[i][j], &mom[2], &t2); mb_set(&K2[j][i], &K2[i][j]);
        }
    }
    for (int r = 0; r <= m; r++) mb_clear(&cpow[r]);

    mb_set_si(zm_out, 0);
    for (int which = 0; which < 3; which++) {
        int n = (which == 0) ? 16 : 8;
        mb_t *d_vec = (which == 0) ? d0 : ((which == 1) ? d1 : d2);
        int *rk_out = (which == 0) ? r0_out : ((which == 1) ? r1_out : r2_out);
        mpfr_t A[16][16], V[16][16], sc, cs, sn, tau_j, t_j, a_pp, a_qq, a_pq, v_ip, v_iq;
        mpfr_init2(sc, IV_PREC); mpfr_init2(cs, IV_PREC); mpfr_init2(sn, IV_PREC);
        mpfr_init2(tau_j, IV_PREC); mpfr_init2(t_j, IV_PREC);
        mpfr_init2(a_pp, IV_PREC); mpfr_init2(a_qq, IV_PREC); mpfr_init2(a_pq, IV_PREC);
        mpfr_init2(v_ip, IV_PREC); mpfr_init2(v_iq, IV_PREC);
        for (int i = 0; i < n; i++) {
            const mb_t *kii = (which == 0) ? &K0[i][i] : ((which == 1) ? &K1[i][i] : &K2[i][i]);
            iv_require(mb_gt_zero(kii), "Gram diagonal <= 0");
            mb_sqrt(&d_vec[i], kii);
            mb_up_point(&d_vec[i], &d_vec[i]);
            for (int j = 0; j < n; j++) {
                mpfr_init2(A[i][j], IV_PREC); mpfr_init2(V[i][j], IV_PREC);
                mpfr_set_si(V[i][j], (i == j) ? 1 : 0, MPFR_RNDN);
            }
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                const mb_t *kij = (which == 0) ? &K0[i][j] : ((which == 1) ? &K1[i][j] : &K2[i][j]);
                mpfr_mul(sc, d_vec[i].mid, d_vec[j].mid, MPFR_RNDN);
                mpfr_div(A[i][j], kij->mid, sc, MPFR_RNDN);
            }
        }
        for (int sw = 0; sw < 18; sw++) {
            for (int p = 0; p < n; p++) {
                for (int q = p + 1; q < n; q++) {
                    if (mpfr_zero_p(A[p][q])) continue;
                    mpfr_sub(tau_j, A[q][q], A[p][p], MPFR_RNDN);
                    mpfr_mul_2ui(sc, A[p][q], 1, MPFR_RNDN);
                    mpfr_div(tau_j, tau_j, sc, MPFR_RNDN);
                    mpfr_mul(sc, tau_j, tau_j, MPFR_RNDN);
                    mpfr_add_ui(sc, sc, 1, MPFR_RNDN);
                    mpfr_sqrt(sc, sc, MPFR_RNDN);
                    if (mpfr_sgn(tau_j) >= 0) mpfr_add(sc, tau_j, sc, MPFR_RNDN);
                    else { mpfr_neg(tau_j, tau_j, MPFR_RNDN); mpfr_add(sc, tau_j, sc, MPFR_RNDN); mpfr_neg(sc, sc, MPFR_RNDN); }
                    mpfr_ui_div(t_j, 1, sc, MPFR_RNDN);
                    mpfr_mul(sc, t_j, t_j, MPFR_RNDN); mpfr_add_ui(sc, sc, 1, MPFR_RNDN);
                    mpfr_sqrt(sc, sc, MPFR_RNDN);
                    mpfr_ui_div(cs, 1, sc, MPFR_RNDN);
                    mpfr_mul(sn, t_j, cs, MPFR_RNDN);

                    mpfr_set(a_pp, A[p][p], MPFR_RNDN); mpfr_set(a_qq, A[q][q], MPFR_RNDN);
                    mpfr_set(a_pq, A[p][q], MPFR_RNDN);
                    mpfr_mul(sc, t_j, a_pq, MPFR_RNDN);
                    mpfr_sub(A[p][p], a_pp, sc, MPFR_RNDN);
                    mpfr_add(A[q][q], a_qq, sc, MPFR_RNDN);
                    mpfr_set_si(A[p][q], 0, MPFR_RNDN); mpfr_set_si(A[q][p], 0, MPFR_RNDN);
                    for (int k = 0; k < n; k++) {
                        if (k != p && k != q) {
                            mpfr_set(v_ip, A[k][p], MPFR_RNDN); mpfr_set(v_iq, A[k][q], MPFR_RNDN);
                            mpfr_mul(A[k][p], cs, v_ip, MPFR_RNDN); mpfr_mul(sc, sn, v_iq, MPFR_RNDN);
                            mpfr_sub(A[k][p], A[k][p], sc, MPFR_RNDN); mpfr_set(A[p][k], A[k][p], MPFR_RNDN);
                            mpfr_mul(A[k][q], cs, v_iq, MPFR_RNDN);
                            mpfr_fma(A[k][q], sn, v_ip, A[k][q], MPFR_RNDN); mpfr_set(A[q][k], A[k][q], MPFR_RNDN);
                        }
                        mpfr_set(v_ip, V[k][p], MPFR_RNDN); mpfr_set(v_iq, V[k][q], MPFR_RNDN);
                        mpfr_mul(V[k][p], cs, v_ip, MPFR_RNDN); mpfr_mul(sc, sn, v_iq, MPFR_RNDN);
                        mpfr_sub(V[k][p], V[k][p], sc, MPFR_RNDN);
                        mpfr_mul(V[k][q], cs, v_iq, MPFR_RNDN); mpfr_fma(V[k][q], sn, v_ip, V[k][q], MPFR_RNDN);
                    }
                }
            }
        }
        mpfr_set_si(a_pp, 0, MPFR_RNDN);
        for (int k = 0; k < n; k++)
            if (mpfr_greater_p(A[k][k], a_pp)) mpfr_set(a_pp, A[k][k], MPFR_RNDN);
        mpfr_mul_2si(a_pp, a_pp, -53, MPFR_RNDN); /* tol = 2^-53 * lam_max (~1.1e-16), paid in zm */
        int rk = 0;
        for (int k = 0; k < n; k++) {
            if (mpfr_greater_p(A[k][k], a_pp) && mpfr_sgn(A[k][k]) > 0) {
                mpfr_sqrt(sc, A[k][k], MPFR_RNDN);
                for (int i = 0; i < n; i++) {
                    mb_t *fdst = (which == 0) ? &F0[i][rk] : ((which == 1) ? &F1[i][rk] : &F2[i][rk]);
                    mpfr_mul(v_ip, V[i][k], sc, MPFR_RNDN);
                    mpfr_mul(fdst->mid, v_ip, d_vec[i].mid, MPFR_RNDN);
                    mpfr_set_si(fdst->rad, 0, MPFR_RNDU);
                }
                rk++;
            }
        }
        *rk_out = rk;
        for (int i = 0; i < n; i++) {
            for (int j = i; j < n; j++) {
                mb_set_si(&t1, 0);
                for (int k = 0; k < rk; k++) {
                    const mb_t *fi = (which == 0) ? &F0[i][k] : ((which == 1) ? &F1[i][k] : &F2[i][k]);
                    const mb_t *fj = (which == 0) ? &F0[j][k] : ((which == 1) ? &F1[j][k] : &F2[j][k]);
                    mb_fma(&t1, fi, fj);
                }
                const mb_t *kij = (which == 0) ? &K0[i][j] : ((which == 1) ? &K1[i][j] : &K2[i][j]);
                mb_sub(&t1, &t1, kij); mb_abs_up(&t1, &t1);
                mb_mul(&t2, &d_vec[i], &d_vec[j]); mb_div(&t1, &t1, &t2);
                mb_mul(&t1, &t1, &two_b); mb_max(zm_out, zm_out, &t1);
            }
        }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) { mpfr_clear(A[i][j]); mpfr_clear(V[i][j]); }
        mpfr_clear(sc); mpfr_clear(cs); mpfr_clear(sn); mpfr_clear(tau_j); mpfr_clear(t_j);
        mpfr_clear(a_pp); mpfr_clear(a_qq); mpfr_clear(a_pq); mpfr_clear(v_ip); mpfr_clear(v_iq);
    }
    mb_up_point(zm_out, zm_out);
    mb_clear(&sum_t); mb_clear(&tau);
    for (int p = 0; p < 8; p++) mb_clear(&I_arr[p]);
    for (int p = 0; p < 3; p++) mb_clear(&mom[p]);
    mb_clear(&Ai); mb_clear(&Aj); mb_clear(&Bi); mb_clear(&Bj);
    mb_clear(&z01); mb_clear(&z10); mb_clear(&z11);
    mb_clear(&pi_b); mb_clear(&one_b); mb_clear(&two_b); mb_clear(&four_b);
    mb_clear(&twlv_b); mb_clear(&sxtn_b); mb_clear(&t1); mb_clear(&t2);
}

static inline int s7_chol_ok_mpfr(int n, mb_t A[32][32]) {
    mb_t L[32][32], d, x, t1;
    mb_init(&d); mb_init(&x); mb_init(&t1);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) mb_init(&L[i][j]);
    int ok = 1;
    for (int j = 0; j < n; j++) {
        mb_set(&d, &A[j][j]);
        for (int k = 0; k < j; k++) { mb_mul(&t1, &L[j][k], &L[j][k]); mb_sub(&d, &d, &t1); }
        if (!mb_gt_zero(&d)) { ok = 0; break; }
        mb_sqrt(&L[j][j], &d);
        for (int i = j + 1; i < n; i++) {
            mb_set(&x, &A[i][j]);
            for (int k = 0; k < j; k++) { mb_mul(&t1, &L[i][k], &L[j][k]); mb_sub(&x, &x, &t1); }
            mb_div(&L[i][j], &x, &L[j][j]);
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) mb_clear(&L[i][j]);
    mb_clear(&d); mb_clear(&x); mb_clear(&t1);
    return ok;
}

static inline double s7_jacobi_lmax_double(int n2, double Vd[32][32]) {
    for (int sw = 0; sw < 15; sw++) {
        for (int p = 0; p < n2; p++) {
            for (int q = p + 1; q < n2; q++) {
                double apq = Vd[p][q];
                if (fabs(apq) < 1e-300) continue;
                double tau_d = (Vd[q][q] - Vd[p][p]) / (2.0 * apq);
                double t_d = (tau_d >= 0.0) ? (1.0 / (tau_d + sqrt(1.0 + tau_d * tau_d)))
                                            : (-1.0 / (-tau_d + sqrt(1.0 + tau_d * tau_d)));
                double c_d = 1.0 / sqrt(1.0 + t_d * t_d), s_d = t_d * c_d;
                Vd[p][p] -= t_d * apq; Vd[q][q] += t_d * apq; Vd[p][q] = Vd[q][p] = 0.0;
                for (int k = 0; k < n2; k++) {
                    if (k != p && k != q) {
                        double vkp = Vd[k][p], vkq = Vd[k][q];
                        Vd[k][p] = Vd[p][k] = c_d * vkp - s_d * vkq;
                        Vd[k][q] = Vd[q][k] = c_d * vkq + s_d * vkp;
                    }
                }
            }
        }
    }
    double lmax_d = 0.0;
    for (int i = 0; i < n2; i++) if (Vd[i][i] > lmax_d) lmax_d = Vd[i][i];
    return lmax_d;
}

static inline void s7_lam_up_mpfr(mb_t *out, int nr, mcb_t Qs[16][16]) {
    const int n2 = 2 * nr;
    double Vd[32][32];
    mb_t Er_m[32][32], B[32][32], gersh_max, r_row, r_ij, half_b, lam0, tr_abs, step, t1;
    mb_t m_re_i, m_re_j, m_im_i, m_im_j, h_re, h_im;
    mpfr_t rr;
    mb_init(&gersh_max); mb_init(&r_row); mb_init(&r_ij); mb_init(&half_b);
    mb_init(&lam0); mb_init(&tr_abs); mb_init(&step); mb_init(&t1);
    mb_init(&m_re_i); mb_init(&m_re_j); mb_init(&m_im_i); mb_init(&m_im_j);
    mb_init(&h_re); mb_init(&h_im); mpfr_init2(rr, MB_RAD_PREC);
    mb_set_frac_si(&half_b, 1, 2); mb_set_si(&gersh_max, 0); mb_set_si(&tr_abs, 0);

    for (int i = 0; i < n2; i++)
        for (int j = 0; j < n2; j++) { mb_init(&Er_m[i][j]); mb_init(&B[i][j]); }

    for (int i = 0; i < nr; i++) {
        mb_set_si(&r_row, 0);
        for (int j = 0; j < nr; j++) {
            mpfr_set(m_re_i.mid, Qs[i][j].re.mid, MPFR_RNDN); mpfr_set_si(m_re_i.rad, 0, MPFR_RNDU);
            mpfr_set(m_re_j.mid, Qs[j][i].re.mid, MPFR_RNDN); mpfr_set_si(m_re_j.rad, 0, MPFR_RNDU);
            mpfr_set(m_im_i.mid, Qs[i][j].im.mid, MPFR_RNDN); mpfr_set_si(m_im_i.rad, 0, MPFR_RNDU);
            mpfr_set(m_im_j.mid, Qs[j][i].im.mid, MPFR_RNDN); mpfr_set_si(m_im_j.rad, 0, MPFR_RNDU);

            mb_add(&h_re, &m_re_i, &m_re_j); mb_mul(&h_re, &h_re, &half_b);
            if (i == j) mb_set_si(&h_im, 0);
            else { mb_sub(&h_im, &m_im_i, &m_im_j); mb_mul(&h_im, &h_im, &half_b); }

            mb_set(&Er_m[i][j], &h_re); mb_set(&Er_m[nr + i][nr + j], &h_re);
            mb_neg(&Er_m[i][nr + j], &h_im); mb_set(&Er_m[nr + i][j], &h_im);

            Vd[i][j] = Vd[nr + i][nr + j] = mpfr_get_d(h_re.mid, MPFR_RNDN);
            Vd[i][nr + j] = -mpfr_get_d(h_im.mid, MPFR_RNDN);
            Vd[nr + i][j] =  mpfr_get_d(h_im.mid, MPFR_RNDN);

            if (i == j) { mb_abs_up(&t1, &h_re); mb_add(&tr_abs, &tr_abs, &t1); }

            mpfr_add(rr, Qs[i][j].re.rad, Qs[i][j].im.rad, MPFR_RNDU);
            mpfr_add(rr, rr, Qs[j][i].re.rad, MPFR_RNDU);
            mpfr_add(rr, rr, Qs[j][i].im.rad, MPFR_RNDU);
            mpfr_div_2ui(rr, rr, 1, MPFR_RNDU);
            mpfr_set(r_ij.mid, rr, MPFR_RNDU); mpfr_set_si(r_ij.rad, 0, MPFR_RNDU);
            mb_add(&r_row, &r_row, &r_ij);
        }
        mb_max(&gersh_max, &gersh_max, &r_row);
    }

    double lmax_d = s7_jacobi_lmax_double(n2, Vd);
    double tr_d = mpfr_get_d(tr_abs.mid, MPFR_RNDU);
    mb_set_d_exact(&lam0, lmax_d * (1.0 + 1e-13) + 1e-14 * tr_d + 1e-290);
    mb_set_str(&t1, "1e-11"); mb_mul(&step, &tr_abs, &t1);
    mb_set_str(&t1, "1e-280"); mb_add(&step, &step, &t1);

    int tries = 0;
    while (1) {
        iv_require(tries++ < 80, "s7_lam_up_mpfr Cholesky did not converge");
        for (int i = 0; i < n2; i++)
            for (int j = 0; j < n2; j++) {
                if (i == j) mb_sub(&B[i][i], &lam0, &Er_m[i][i]);
                else mb_neg(&B[i][j], &Er_m[i][j]);
            }
        if (s7_chol_ok_mpfr(n2, B)) break;
        mb_set_frac_si(&t1, 100001, 100000);
        mb_mul(&lam0, &lam0, &t1); mb_add(&lam0, &lam0, &step); mb_up_point(&lam0, &lam0);
    }
    mb_add(out, &lam0, &gersh_max);
    mb_up_point(out, out);

    for (int i = 0; i < n2; i++)
        for (int j = 0; j < n2; j++) { mb_clear(&Er_m[i][j]); mb_clear(&B[i][j]); }
    mpfr_clear(rr);
    mb_clear(&m_re_i); mb_clear(&m_re_j); mb_clear(&m_im_i); mb_clear(&m_im_j);
    mb_clear(&h_re); mb_clear(&h_im);
    mb_clear(&gersh_max); mb_clear(&r_row); mb_clear(&r_ij); mb_clear(&half_b);
    mb_clear(&lam0); mb_clear(&tr_abs); mb_clear(&step); mb_clear(&t1);
}

#endif /* G2_STEP07_ENERGY_GRAM_MPFR_H */
