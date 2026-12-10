#ifndef G2_STEP09_ALG_MPFR_H
#define G2_STEP09_ALG_MPFR_H

/*
 * Step 9 Exact Integer 35x35 & 245x245 G_2 Contact/Bochner Algebra, Outward-Rounded
 * 192-bit MPFR 35x35 LDL^T Eigenvalue Certifier, and Zero-Citation EH Heat-Kernel Supremum.
 */

#include "step08_assemble_mpfr.h"

typedef struct {
    int64_t q_mat[3][35][35]; long q_den[3];
    int64_t M_mat[3][35][35]; long M_den[3];
    int64_t F_mat[3][35][35]; long F_den[3];
} s9_alg_t;

static inline int s9_sort_tuple(int k, int *u) {
    int sg = 1;
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < k - 1 - i; j++) {
            if (u[j] > u[j + 1]) {
                int sw = u[j]; u[j] = u[j + 1]; u[j + 1] = sw;
                sg = -sg;
            }
        }
    }
    return sg;
}

static inline void s9_alg_init_and_verify(s9_alg_t *A) {
    memset(A, 0, sizeof(*A));
    int idx2[21][2], pos2[7][7], n2 = 0;
    int pos3[7][7][7], n3 = 0;
    memset(pos2, -1, sizeof(pos2));
    memset(pos3, -1, sizeof(pos3));
    for (int i = 0; i < 7; i++)
        for (int j = i + 1; j < 7; j++) {
            idx2[n2][0] = i; idx2[n2][1] = j; pos2[i][j] = n2++;
        }
    for (int i = 0; i < 7; i++)
        for (int j = i + 1; j < 7; j++)
            for (int k = j + 1; k < 7; k++) {
                pos3[i][j][k] = n3++;
            }
    iv_require(n2 == 21 && n3 == 35, "s9_alg combinatorics");

    int64_t Wd[7][35][21] = {{{0}}}, I3[7][21][35] = {{{0}}};
    for (int a = 0; a < 7; a++) {
        for (int t = 0; t < 21; t++) {
            if (a == idx2[t][0] || a == idx2[t][1]) continue;
            int u[3] = {a, idx2[t][0], idx2[t][1]};
            int sg = s9_sort_tuple(3, u);
            int p3 = pos3[u[0]][u[1]][u[2]];
            Wd[a][p3][t] = sg;
            I3[a][t][p3] = sg;
        }
    }

    int64_t phi[35] = {0};
    phi[pos3[4][5][6]] += 1;
    static const int OM[3][2][2] = {
        {{0, 1}, {2, 3}}, {{0, 2}, {3, 1}}, {{0, 3}, {1, 2}}
    };
    for (int i = 0; i < 3; i++) {
        for (int p = 0; p < 2; p++) {
            int u[3] = {4 + i, OM[i][p][0], OM[i][p][1]};
            int sg = s9_sort_tuple(3, u);
            phi[pos3[u[0]][u[1]][u[2]]] -= sg;
        }
    }

    int64_t L[21][7] = {{0}}, P3[21][21] = {{0}};
    for (int v = 0; v < 7; v++)
        for (int r = 0; r < 21; r++)
            for (int c = 0; c < 35; c++) L[r][v] += I3[v][r][c] * phi[c];
    for (int u = 0; u < 7; u++)
        for (int v = 0; v < 7; v++) {
            int64_t s = 0;
            for (int r = 0; r < 21; r++) s += L[r][u] * L[r][v];
            iv_require(s == (u == v ? 3 : 0), "s9 L^T L != 3 I_7");
        }
    for (int r = 0; r < 21; r++)
        for (int c = 0; c < 21; c++) {
            int64_t s = (r == c) ? 3 : 0;
            for (int v = 0; v < 7; v++) s -= L[r][v] * L[c][v];
            P3[r][c] = s;
        }
    for (int r = 0; r < 21; r++)
        for (int c = 0; c < 21; c++) {
            int64_t s = 0;
            for (int k = 0; k < 21; k++) s += P3[r][k] * P3[k][c];
            iv_require(s == 3 * P3[r][c], "s9 P3^2 != 3 P3");
        }

    int64_t OP3[7][7][35][35] = {{{{0}}}}, S6[7][7][35][35] = {{{{0}}}}, T6[35][35] = {{0}};
    for (int a = 0; a < 7; a++) {
        for (int b = 0; b < 7; b++) {
            int64_t tmp[35][21] = {{0}};
            for (int i = 0; i < 35; i++)
                for (int k = 0; k < 21; k++)
                    for (int m = 0; m < 21; m++) tmp[i][k] += Wd[a][i][m] * P3[m][k];
            for (int i = 0; i < 35; i++)
                for (int j = 0; j < 35; j++)
                    for (int k = 0; k < 21; k++) OP3[a][b][i][j] += tmp[i][k] * I3[b][k][j];
        }
    }
    for (int a = 0; a < 7; a++)
        for (int b = 0; b < 7; b++)
            for (int i = 0; i < 35; i++)
                for (int j = 0; j < 35; j++)
                    S6[a][b][i][j] = OP3[a][b][i][j] + OP3[b][a][i][j];
    for (int a = 0; a < 7; a++)
        for (int i = 0; i < 35; i++)
            for (int j = 0; j < 35; j++) T6[i][j] += S6[a][a][i][j];
    for (int i = 0; i < 35; i++) {
        int64_t tp = 0;
        for (int j = 0; j < 35; j++) tp += T6[i][j] * phi[j];
        iv_require(tp == 0, "s9 T6 phi != 0");
    }

    for (int i = 0; i < 35; i++) {
        for (int j = 0; j < 35; j++) {
            int64_t tt = 0, ss = 0, sese = 0, tse = 0;
            for (int k = 0; k < 35; k++) {
                tt += T6[k][i] * T6[k][j];
                tse += T6[k][i] * S6[0][0][k][j] + T6[k][j] * S6[0][0][k][i];
                for (int a = 0; a < 7; a++) {
                    sese += S6[0][a][k][i] * S6[0][a][k][j];
                    for (int b = 0; b < 7; b++) ss += S6[a][b][k][i] * S6[a][b][k][j];
                }
            }
            A->q_mat[0][i][j] = tt + 2 * ss;
            A->q_mat[1][i][j] = 2 * tt;
            A->q_mat[2][i][j] = tt;
            A->M_mat[0][i][j] = tt + 2 * ss + 2 * tse + 8 * sese;
            A->M_mat[1][i][j] = 2 * (tt + tse) + 2 * (tse + 4 * sese);
            A->M_mat[2][i][j] = tt + 2 * tse + 4 * sese;
            A->F_mat[0][i][j] = tt + 2 * ss;
            A->F_mat[1][j][i] = A->F_mat[1][i][j] = 2 * (9 * tt + 2 * (tt + 2 * ss));
            A->F_mat[2][i][j] = 11 * tt + 4 * ss;
        }
    }
    A->q_den[0] = 63;  A->q_den[1] = 7;  A->q_den[2] = 1;
    A->M_den[0] = 693; A->M_den[1] = 63; A->M_den[2] = 7;
    A->F_den[0] = 63;  A->F_den[1] = 63; A->F_den[2] = 7;

    int64_t Bt[3][7][7] = {{{0}}}, Rm[7][7][7][7] = {{{{0}}}};
    for (int i = 0; i < 3; i++) {
        int p0 = OM[i][0][0], p1 = OM[i][0][1], m0 = OM[i][1][0], m1 = OM[i][1][1];
        Bt[i][p0][p1] = 1; Bt[i][p1][p0] = -1;
        Bt[i][m0][m1] = -1; Bt[i][m1][m0] = 1;
    }
    static const int64_t W_RM[3] = {4, -2, -2};
    int64_t rm_sq = 0;
    for (int a = 0; a < 7; a++)
        for (int b = 0; b < 7; b++)
            for (int c = 0; c < 7; c++)
                for (int d = 0; d < 7; d++) {
                    int64_t v = 0;
                    for (int k = 0; k < 3; k++) v += W_RM[k] * Bt[k][a][b] * Bt[k][c][d];
                    Rm[a][b][c][d] = v;
                    rm_sq += v * v;
                }
    iv_require(Rm[0][1][0][1] == 4 && rm_sq == 384, "s9 Rm Frobenius norm != 384");

    int64_t EI[7][7][35][35] = {{{{0}}}}, Fij[7][7][35][35] = {{{{0}}}}, Cw[35][35] = {{0}};
    for (int c = 0; c < 7; c++)
        for (int d = 0; d < 7; d++)
            for (int p = 0; p < 35; p++)
                for (int q = 0; q < 35; q++)
                    for (int t = 0; t < 21; t++) EI[c][d][p][q] += Wd[c][p][t] * I3[d][t][q];
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++)
            for (int c = 0; c < 7; c++)
                for (int d = 0; d < 7; d++) {
                    int64_t r = Rm[c][d][i][j];
                    if (!r) continue;
                    for (int p = 0; p < 35; p++)
                        for (int q = 0; q < 35; q++) Fij[i][j][p][q] += r * EI[c][d][p][q];
                }
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++)
            for (int p = 0; p < 35; p++)
                for (int q = 0; q < 35; q++)
                    for (int k = 0; k < 35; k++) Cw[p][q] -= EI[i][j][p][k] * Fij[i][j][k][q];

    int64_t (*G7)[245] = (int64_t (*)[245])calloc(245, sizeof(*G7));
    __int128 (*P)[245] = (__int128 (*)[245])calloc(245, sizeof(*P));
    __int128 (*Q_m)[245] = (__int128 (*)[245])calloc(245, sizeof(*Q_m));
    iv_require(G7 && P && Q_m, "calloc G7");
    for (int i = 0; i < 7; i++) {
        for (int j = 0; j < 7; j++)
            for (int p = 0; p < 35; p++)
                for (int q = 0; q < 35; q++)
                    G7[35 * i + p][35 * j + q] = 2 * Fij[i][j][p][q] - ((i == j) ? Cw[p][q] : 0);
    }
    for (int r = 0; r < 245; r++) P[r][r] = 1;
    static const int64_t EV5[5] = {-24, -8, 0, 16, 24};
    for (int ie = 0; ie < 5; ie++) {
        int64_t ev = EV5[ie];
        for (int r = 0; r < 245; r++) {
            for (int c = 0; c < 245; c++) {
                __int128 s = 0;
                for (int k = 0; k < 245; k++)
                    s += P[r][k] * (__int128)(G7[k][c] - (k == c ? ev : 0));
                Q_m[r][c] = s;
            }
        }
        memcpy(P, Q_m, 245 * sizeof(*P));
    }
    for (int r = 0; r < 245; r++)
        for (int c = 0; c < 245; c++)
            iv_require(P[r][c] == 0, "G7 = 2F - C minimal polynomial failed");
    free(G7); free(P); free(Q_m);
}

static inline void s9_nrm_mpfr(mb_t *out, const int64_t X[3][35][35], const long den[3],
                               const mb_t *al, const mb_t *be) {
    mb_t c[3], cm[3], cr_b[3], r_inf, r_row, t1, t2;
    for (int p = 0; p < 3; p++) { mb_init(&c[p]); mb_init(&cm[p]); mb_init(&cr_b[p]); }
    mb_init(&r_inf); mb_init(&r_row); mb_init(&t1); mb_init(&t2);

    mb_mul(&t1, al, al); mb_set_si(&t2, 36L * den[0]); mb_div(&c[0], &t1, &t2);
    mb_mul(&t1, al, be); mb_set_si(&t2, 36L * den[1]); mb_div(&c[1], &t1, &t2);
    mb_mul(&t1, be, be); mb_set_si(&t2, 36L * den[2]); mb_div(&c[2], &t1, &t2);

    /* Split M = M_mid + Delta_M: cm[p] has exact 192-bit mid with rad = 0; ||Delta_M||_2 <= ||Delta_M||_inf */
    double Mf[35][35], cf[3], scale = 0.0;
    for (int p = 0; p < 3; p++) {
        mpfr_set(cm[p].mid, c[p].mid, MPFR_RNDN);
        mpfr_set_si(cm[p].rad, 0, MPFR_RNDU);
        mpfr_set(cr_b[p].mid, c[p].rad, MPFR_RNDU);
        mpfr_set_si(cr_b[p].rad, 0, MPFR_RNDU);
        cf[p] = mpfr_get_d(cm[p].mid, MPFR_RNDN);
    }
    mb_set_si(&r_inf, 0);
    for (int i = 0; i < 35; i++) {
        mb_set_si(&r_row, 0);
        for (int j = 0; j < 35; j++) {
            double v = cf[0] * (double)X[0][i][j] + cf[1] * (double)X[1][i][j] + cf[2] * (double)X[2][i][j];
            Mf[i][j] = v;
            if (fabs(v) > scale) scale = fabs(v);
            for (int p = 0; p < 3; p++) {
                long xabs = (X[p][i][j] >= 0) ? (long)X[p][i][j] : -(long)X[p][i][j];
                if (xabs > 0) {
                    mb_set_si(&t2, xabs);
                    mb_fma(&r_row, &cr_b[p], &t2);
                }
            }
        }
        mb_up_point(&r_row, &r_row);
        mb_max(&r_inf, &r_inf, &r_row);
    }
    mb_up_point(&r_inf, &r_inf);

    if (scale == 0.0 && mpfr_zero_p(cm[0].mid) && mpfr_zero_p(cm[1].mid) && mpfr_zero_p(cm[2].mid)) {
        mb_sqrt(out, &r_inf);
        mb_up_point(out, out);
        goto done_s9_nrm;
    }
    double inv_sc = (scale > 0.0) ? (1.0 / scale) : 1.0;
    for (int i = 0; i < 35; i++)
        for (int j = 0; j < 35; j++) Mf[i][j] *= inv_sc;

    for (int sweep = 0; sweep < 45; sweep++) {
        double off = 0.0;
        for (int p = 0; p < 35; p++)
            for (int q = p + 1; q < 35; q++) off += Mf[p][q] * Mf[p][q];
        if (off < 1e-30) break;
        for (int p = 0; p < 35; p++) {
            for (int q = p + 1; q < 35; q++) {
                double apq = Mf[p][q];
                if (fabs(apq) < 1e-18) continue;
                double tau = (Mf[q][q] - Mf[p][p]) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
                double cs = 1.0 / sqrt(1.0 + t * t), sn = t * cs;
                Mf[p][p] -= t * apq; Mf[q][q] += t * apq; Mf[p][q] = Mf[q][p] = 0.0;
                for (int r = 0; r < 35; r++) {
                    if (r == p || r == q) continue;
                    double rp = Mf[r][p], rq = Mf[r][q];
                    Mf[r][p] = Mf[p][r] = cs * rp - sn * rq;
                    Mf[r][q] = Mf[q][r] = sn * rp + cs * rq;
                }
            }
        }
    }
    double g = 0.0;
    for (int i = 0; i < 35; i++) if (Mf[i][i] > g) g = Mf[i][i];
    g *= scale;

    mb_t l_ball, A[35][35], v;
    mb_init(&l_ball); mb_init(&v);
    for (int i = 0; i < 35; i++) for (int j = 0; j < 35; j++) mb_init(&A[i][j]);

    int certified = 0;
    static const double BUMPS[4] = {2e-9, 1e-7, 1e-5, 1e-3};
    for (int ib = 0; ib < 4 && !certified; ib++) {
        double ld = g * (1.0 + BUMPS[ib]) + scale * 1e-14 * (1.0 + (double)ib * 1e4) + 1e-300;
        mb_set_d_exact(&l_ball, ld);
        for (int i = 0; i < 35; i++) {
            for (int j = 0; j < 35; j++) {
                mb_set_si(&t1, 0);
                for (int p = 0; p < 3; p++) {
                    if (X[p][i][j] == 0) continue;
                    mb_set_si(&t2, (long)X[p][i][j]);
                    mb_fma(&t1, &cm[p], &t2);
                }
                if (i == j) mb_sub(&A[i][j], &l_ball, &t1);
                else mb_neg(&A[i][j], &t1);
            }
        }
        int ok = 1;
        for (int k = 0; k < 35; k++) {
            if (!mb_gt_zero(&A[k][k])) { ok = 0; break; }
            for (int i = k + 1; i < 35; i++) {
                if (mpfr_zero_p(A[i][k].mid) && mpfr_zero_p(A[i][k].rad)) continue;
                mb_div(&v, &A[i][k], &A[k][k]);
                for (int j = k; j < 35; j++) {
                    mb_mul(&t1, &v, &A[k][j]);
                    mb_sub(&A[i][j], &A[i][j], &t1);
                }
            }
        }
        if (ok) certified = 1;
    }
    iv_require(certified, "s9_nrm_mpfr 35x35 LDL^T failed");
    mb_add(&l_ball, &l_ball, &r_inf);
    mb_sqrt(out, &l_ball);
    mb_up_point(out, out);

    for (int i = 0; i < 35; i++) for (int j = 0; j < 35; j++) mb_clear(&A[i][j]);
    mb_clear(&l_ball); mb_clear(&v);

done_s9_nrm:
    for (int p = 0; p < 3; p++) { mb_clear(&c[p]); mb_clear(&cm[p]); mb_clear(&cr_b[p]); }
    mb_clear(&r_inf); mb_clear(&r_row); mb_clear(&t1); mb_clear(&t2);
}

static inline void s9_eh_heatsup_phi_mpfr(mb_t *phi_out) {
    mb_t r1, rho, m, one, two, three, four, five, D, c1, c2, lap, t, u, eu, al, b_v, t1, t2, t3;
    mb_init(&r1); mb_init(&rho); mb_init(&m); mb_init(&one); mb_init(&two); mb_init(&three);
    mb_init(&four); mb_init(&five); mb_init(&D); mb_init(&c1); mb_init(&c2); mb_init(&lap);
    mb_init(&t); mb_init(&u); mb_init(&eu); mb_init(&al); mb_init(&b_v);
    mb_init(&t1); mb_init(&t2); mb_init(&t3);

    mb_set_frac_si(&r1, 6, 10); mb_set_frac_si(&rho, 8, 10); mb_set_frac_si(&m, 234, 100);
    mb_set_si(&one, 1); mb_set_si(&two, 2); mb_set_si(&three, 3); mb_set_si(&four, 4); mb_set_si(&five, 5);

    mb_set_si(&t1, 24); mb_sqrt(&t1, &t1); mb_div(&t1, &t1, &three);
    mb_mul(&t2, &m, &m); mb_mul(&t3, &rho, &rho); mb_mul(&t2, &t2, &t3); mb_div(&t2, &t2, &five);
    mb_add(&t1, &t1, &t2);
    iv_require(mb_gt_strict(&m, &t1), "s26_heatsup Riccati bootstrap failed");
    mb_div(&t1, &three, &rho);
    mb_mul(&t2, &t2, &rho);
    mb_sub(&t1, &t1, &t2);
    iv_require(mb_gt_zero(&t1), "s26_heatsup Laplacian positivity failed");

    mb_sub(&D, &rho, &r1);
    mb_set_frac_si(&t1, 15, 8); mb_div(&c1, &t1, &D);
    mb_sqrt(&t1, &three); mb_mul(&t2, &D, &D); mb_mul(&t1, &t1, &t2);
    mb_set_si(&t2, 10); mb_div(&c2, &t2, &t1);
    mb_div(&t1, &three, &r1); mb_mul(&t1, &t1, &c1); mb_add(&lap, &c2, &t1);

    mb_set_frac_si(&t, 1, 100); mb_up_point(&t, &t);
    mb_mul(&t1, &r1, &r1); mb_mul(&t2, &four, &t); mb_div(&u, &t1, &t2);
    mb_neg(&t1, &u); mb_exp(&eu, &t1);

    mb_set_si(&t1, -2); mb_exp(&t1, &t1);
    mb_set_frac_si(&t2, 64, 10); mb_mul(&t1, &t1, &t2);
    mb_mul(&t2, &m, &m); mb_mul(&t1, &t1, &t2);
    mb_mul(&t2, &t, &t); mb_mul(&t1, &t1, &t2);
    mb_log(&t2, &two); mb_mul(&al, &t1, &t2);
    mb_mul(&t1, &two, &t); mb_mul(&t1, &t1, &eu); mb_fma(&al, &t1, &lap);
    mb_mul(&t1, &four, &c1); mb_mul(&t1, &t1, &rho); mb_mul(&t1, &t1, &t2); mb_fma(&al, &t1, &eu);

    mb_div(&t3, &t, &two);
    mb_mul(&t1, &r1, &r1); mb_mul(&t2, &four, &t3); mb_div(&u, &t1, &t2);
    iv_require(mb_gt_strict(&u, &two), "s26_heatsup u <= 2");
    mb_neg(&t1, &u); mb_exp(&eu, &t1);
    mb_set_frac_si(&t1, 96, 10); mb_mul(&t2, &m, &m); mb_mul(&t1, &t1, &t2);
    mb_mul(&t2, &t3, &t3); mb_mul(&t1, &t1, &t2); mb_div(&b_v, &t1, &two);
    mb_add(&t1, &one, &u); mb_mul(&t1, &t1, &t3); mb_mul(&t1, &t1, &eu);
    mb_mul(&t2, &c1, &rho); mb_div(&t2, &t2, &t3); mb_add(&t2, &lap, &t2);
    mb_fma(&b_v, &t1, &t2);

    mb_mul(&t1, &four, &b_v);
    iv_require(mb_gt_strict(&one, &t1), "s26_heatsup 4*b >= 1");
    mb_add(&t2, &one, &al);
    mb_sub(&t3, &one, &t1);
    mb_div(phi_out, &t2, &t3);
    mb_up_point(phi_out, phi_out);

    mb_clear(&r1); mb_clear(&rho); mb_clear(&m); mb_clear(&one); mb_clear(&two); mb_clear(&three);
    mb_clear(&four); mb_clear(&five); mb_clear(&D); mb_clear(&c1); mb_clear(&c2); mb_clear(&lap);
    mb_clear(&t); mb_clear(&u); mb_clear(&eu); mb_clear(&al); mb_clear(&b_v);
    mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

static inline void s9_pheat_X_mpfr(mb_t *out, const mb_t *t, const mb_t *phi_eh) {
    mb_t pi_b, one, four, c001, t1, t2;
    mb_init(&pi_b); mb_init(&one); mb_init(&four); mb_init(&c001); mb_init(&t1); mb_init(&t2);
    mb_pi(&pi_b); mb_set_si(&one, 1); mb_set_si(&four, 4); mb_set_frac_si(&c001, 1, 100); mb_up_point(&c001, &c001);
    iv_require(mb_gt_zero(t) && mb_le_cert(t, &c001), "s9_pheat_X_mpfr requires 0 < t <= 0.01");

    mb_mul(&t1, &four, &pi_b); mb_mul(&t1, &t1, t);
    mb_sqrt(&t2, &t1); mb_mul(&t1, &t1, &t1); mb_mul(&t1, &t1, &t2);
    mb_mul(&t1, &t1, &t2); mb_mul(&t1, &t1, &t2);
    mb_div(out, phi_eh, &t1);

    mb_set_si(&t1, -(150L * 150L));
    mb_mul(&t2, &four, t);
    mb_div(&t1, &t1, &t2);
    mb_exp(&t1, &t1);
    mb_mul(&t1, &four, &t1);
    mb_add(&t1, &one, &t1);
    mb_mul(&t2, &t1, &t1); mb_mul(&t2, &t2, &t1);
    mb_mul(out, out, &t2);
    mb_up_point(out, out);

    mb_clear(&pi_b); mb_clear(&one); mb_clear(&four); mb_clear(&c001); mb_clear(&t1); mb_clear(&t2);
}

#endif /* G2_STEP09_ALG_MPFR_H */
