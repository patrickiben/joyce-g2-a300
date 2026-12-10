#ifndef G2_STEP07_COL_MPFR_H
#define G2_STEP07_COL_MPFR_H

/*
 * Step 7 Elementwise Static-Condensation + Block-Tridiagonal Candidate Solver
 * and Cubic Jump Extension Bounds in 192-bit Outward-Rounded MPFR Ball Arithmetic.
 */

#include "step07_col_mesh_mpfr.h"

static inline void s7_cgauss_solve(int n, int nrhs, double complex *A, double complex *B) {
    for (int k = 0; k < n; k++) {
        int piv = k;
        double best = cabs(A[k * n + k]);
        for (int i = k + 1; i < n; i++) {
            double v = cabs(A[i * n + k]);
            if (v > best) { best = v; piv = i; }
        }
        iv_require(best > 0.0, "singular element condensation matrix");
        if (piv != k) {
            for (int j = k; j < n; j++) {
                double complex t = A[k * n + j]; A[k * n + j] = A[piv * n + j]; A[piv * n + j] = t;
            }
            for (int r = 0; r < nrhs; r++) {
                double complex t = B[k * nrhs + r]; B[k * nrhs + r] = B[piv * nrhs + r]; B[piv * nrhs + r] = t;
            }
        }
        double complex inv = 1.0 / A[k * n + k];
        for (int i = k + 1; i < n; i++) {
            double complex f = A[i * n + k] * inv;
            if (f == 0.0) continue;
            for (int j = k + 1; j < n; j++) A[i * n + j] -= f * A[k * n + j];
            for (int r = 0; r < nrhs; r++) B[i * nrhs + r] -= f * B[k * nrhs + r];
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        double complex inv = 1.0 / A[i * n + i];
        for (int r = 0; r < nrhs; r++) {
            double complex s = B[i * nrhs + r];
            for (int j = i + 1; j < n; j++) s -= A[i * n + j] * B[j * nrhs + r];
            B[i * nrhs + r] = s * inv;
        }
    }
}

static inline void s7_solve_candidates(const s7_mesh_t *P, const s7_block_t *bl,
                                       int has_P, double P_d, mcb_t *u_out) {
    const int nc = P->nc, ne = P->ne;
    const s7_tables_t *tb = P->tb;
    const double b = P->b_d, jump_d = 1.0 / (P->sp_d * (P->sp_d * P->sp_d + 2.0));

    for (int zk = 0; zk < S7_NZ; zk++) {
        double complex z = P->z_d[zk];
        int n0 = 16 * nc, nrhs0 = nc + 1;
        double complex A0[48 * 48], B0[48 * 4];
        memset(A0, 0, sizeof(A0)); memset(B0, 0, sizeof(B0));
        for (int p = 1; p < S7_N; p++) {
            double yn = 0.5 * (tb->p0_d[p] + 1.0);
            double s2 = b * b * yn, R2 = s2 + 1.0, s2p2 = s2 + 2.0;
            double al = s2p2 / R2, vm = (3.0 * s2 + 4.0) / (s2p2 * R2);
            double r2 = 1.0 / R2, f = s2 * s2p2 / (R2 * R2 * R2), r6 = 1.0 / (R2 * R2 * R2);
            double hd = b * sqrt(s2p2) / (R2 * R2), hu = yn * hd;
            for (int c = 0; c < nc; c++) {
                int row = c * 16 + (p - 1);
                double v0c = (double)(bl->m[c] * bl->m[c]) * vm + (double)bl->A[c] * r2
                           + (double)bl->B[c] * f + (double)bl->C[c] * r6;
                double complex c_x0 = z + 2.0 * (double)bl->m[c] * r2 - v0c - (bl->live[c] ? 0.0 : 100.0);
                double c_x1 = (8.0 * (double)bl->m[c] + 8.0) * al / (b * b) + 8.0 * yn * r2;
                double c_x2 = 16.0 * al * yn / (b * b);
                for (int n = 0; n < S7_N; n++) {
                    double complex val = c_x0 * tb->dp0_d[0][p][n] + c_x1 * tb->dp0_d[1][p][n]
                                       + c_x2 * tb->dp0_d[2][p][n];
                    if (n == 0) B0[row * nrhs0 + c] -= val;
                    else A0[row * n0 + (c * 16 + (n - 1))] += val;
                }
                for (int d = 0; d < nc; d++) {
                    if (bl->H_d[c][d] != 0.0 && bl->live[c] && bl->live[d]) {
                        double hh = bl->H_d[c][d] * (bl->m[d] > bl->m[c] ? hu : hd);
                        for (int n = 0; n < S7_N; n++) {
                            double val = -hh * tb->dp0_d[0][p][n];
                            if (n == 0) B0[row * nrhs0 + d] -= val;
                            else A0[row * n0 + (d * 16 + (n - 1))] += val;
                        }
                    }
                }
                if (has_P && c == 0) B0[row * nrhs0 + nc] = -P_d / (R2 * R2);
            }
        }
        s7_cgauss_solve(n0, nrhs0, A0, B0);
        double complex *C0_save = (double complex *)calloc((size_t)(n0 * nrhs0), sizeof(double complex));
        double complex *Ce_save = (double complex *)calloc((size_t)((ne - 1) * 45 * 7), sizeof(double complex));
        iv_require(C0_save && Ce_save, "calloc condensation");
        memcpy(C0_save, B0, (size_t)(n0 * nrhs0) * sizeof(double complex));

        int n_int = ne - 1, tot_if = n_int * nc;
        double complex *M_if = (double complex *)calloc((size_t)(tot_if * tot_if), sizeof(double complex));
        double complex *R_if = (double complex *)calloc((size_t)(tot_if * nc), sizeof(double complex));
        iv_require(M_if && R_if, "calloc interface");

        for (int c = 0; c < nc; c++) {
            M_if[c * tot_if + c] -= ((double)bl->m[c] + 4.0 * tb->dn_d[1][0][0]) / b;
            for (int n = 1; n < S7_N; n++) {
                double w = -4.0 * tb->dn_d[1][0][n] / b;
                int r0 = c * 16 + (n - 1);
                for (int d = 0; d < nc; d++) M_if[c * tot_if + d] += w * C0_save[r0 * nrhs0 + d];
                if (has_P) R_if[c * nc + 0] -= w * C0_save[r0 * nrhs0 + nc];
            }
        }

        double complex U_out_bc = (has_P) ? (-P_d / ((P->ed_d[ne] * P->ed_d[ne] + 1.0) * (P->ed_d[ne] * P->ed_d[ne] + 1.0) * z)) : 0.0;

        for (int e = 1; e < ne; e++) {
            int ni = 15 * nc, nrhs = 2 * nc + 1;
            double complex Ae[45 * 45], Be[45 * 7];
            memset(Ae, 0, sizeof(Ae)); memset(Be, 0, sizeof(Be));
            double a_e = P->ed_d[e], hw_e = P->hw_d[e - 1], ke = P->k_d[e - 1], ke2 = ke * ke;
            for (int q = 1; q < S7_N - 1; q++) {
                double s = a_e + (tb->xn_d[q] + 1.0) * hw_e;
                double s2 = s * s, R2 = s2 + 1.0, s2p2 = s2 + 2.0;
                double al = s2p2 / R2, be = (3.0 * s2 + 2.0) / (R2 * s);
                double qv = 4.0 * R2 / (s2 * s2p2), r2 = 1.0 / R2;
                double fv = s2 * s2p2 / (R2 * R2 * R2), r6 = 1.0 / (R2 * R2 * R2);
                double hv = s * sqrt(s2p2) / (R2 * R2);
                for (int c = 0; c < nc; c++) {
                    int row = c * 15 + (q - 1);
                    double vc = (double)(bl->m[c] * bl->m[c]) * qv + (double)bl->A[c] * r2
                              + (double)bl->B[c] * fv + (double)bl->C[c] * r6;
                    for (int n = 0; n < S7_N; n++) {
                        double complex val = al * ke2 * tb->dn_d[2][q][n] + be * ke * tb->dn_d[1][q][n];
                        if (n == q) val += z - vc - (bl->live[c] ? 0.0 : 100.0 * r2);
                        if (n == S7_N - 1) Be[row * nrhs + c] -= val;
                        else if (n == 0)   Be[row * nrhs + nc + c] -= val;
                        else               Ae[row * ni + (c * 15 + (n - 1))] += val;
                    }
                    for (int d = 0; d < nc; d++) {
                        if (bl->H_d[c][d] != 0.0 && bl->live[c] && bl->live[d]) {
                            Ae[row * ni + (d * 15 + (q - 1))] -= bl->H_d[c][d] * hv;
                        }
                    }
                    if (has_P && c == 0) Be[row * nrhs + 2 * nc] = -P_d / (R2 * R2);
                }
            }
            s7_cgauss_solve(ni, nrhs, Ae, Be);
            double complex *Ce = &Ce_save[(e - 1) * 45 * 7];
            memcpy(Ce, Be, (size_t)(ni * nrhs) * sizeof(double complex));

            int rb_left = (e - 1) * nc;
            for (int c = 0; c < nc; c++) {
                M_if[(rb_left + c) * tot_if + (rb_left + c)] += ke * tb->dn_d[1][S7_N - 1][S7_N - 1];
                if (e < ne - 1) {
                    M_if[(rb_left + c) * tot_if + (e * nc + c)] += ke * tb->dn_d[1][S7_N - 1][0];
                } else if (has_P && c == 0) {
                    R_if[(rb_left + c) * nc + 0] -= ke * tb->dn_d[1][S7_N - 1][0] * U_out_bc;
                }
                for (int n = 1; n < S7_N - 1; n++) {
                    double w = ke * tb->dn_d[1][S7_N - 1][n];
                    int ri = c * 15 + (n - 1);
                    for (int d = 0; d < nc; d++) {
                        M_if[(rb_left + c) * tot_if + (rb_left + d)] += w * Ce[ri * nrhs + d];
                        if (e < ne - 1) {
                            M_if[(rb_left + c) * tot_if + (e * nc + d)] += w * Ce[ri * nrhs + nc + d];
                        } else if (has_P && d == 0) {
                            R_if[(rb_left + c) * nc + 0] -= w * Ce[ri * nrhs + nc + 0] * U_out_bc;
                        }
                    }
                    if (has_P) R_if[(rb_left + c) * nc + 0] -= w * Ce[ri * nrhs + 2 * nc];
                }
            }

            if (e < ne - 1) {
                int rb_right = e * nc;
                for (int c = 0; c < nc; c++) {
                    M_if[(rb_right + c) * tot_if + (rb_left + c)] -= ke * tb->dn_d[1][0][S7_N - 1];
                    M_if[(rb_right + c) * tot_if + (rb_right + c)] -= ke * tb->dn_d[1][0][0];
                    for (int n = 1; n < S7_N - 1; n++) {
                        double w = -ke * tb->dn_d[1][0][n];
                        int ri = c * 15 + (n - 1);
                        for (int d = 0; d < nc; d++) {
                            M_if[(rb_right + c) * tot_if + (rb_left + d)] += w * Ce[ri * nrhs + d];
                            M_if[(rb_right + c) * tot_if + (rb_right + d)] += w * Ce[ri * nrhs + nc + d];
                        }
                        if (has_P) R_if[(rb_right + c) * nc + 0] -= w * Ce[ri * nrhs + 2 * nc];
                    }
                }
            }
        }

        for (int c = 0; c < nc; c++) R_if[((P->ip - 1) * nc + c) * nc + c] += jump_d;
        s7_cgauss_solve(tot_if, nc, M_if, R_if);

        size_t base_zk = (size_t)zk * (size_t)(ne * nc * S7_N * nc);
        for (int c0 = 0; c0 < nc; c0++) {
            for (int c = 0; c < nc; c++) {
                for (int n = 0; n < S7_N; n++) {
                    double complex val = 0.0;
                    if (bl->live[c] && bl->live[c0]) {
                        if (n == 0) {
                            val = R_if[c * nc + c0];
                        } else {
                            int r0 = c * 16 + (n - 1);
                            for (int d = 0; d < nc; d++)
                                val += C0_save[r0 * nrhs0 + d] * R_if[d * nc + c0];
                            if (has_P && c0 == 0) val += C0_save[r0 * nrhs0 + nc];
                        }
                    }
                    mcb_t *dst = &u_out[base_zk + ((0 * nc + c) * S7_N + n) * nc + c0];
                    mb_set_d_exact(&dst->re, creal(val));
                    mb_set_d_exact(&dst->im, cimag(val));
                }
                for (int e = 1; e < ne; e++) {
                    const double complex *Ce = &Ce_save[(e - 1) * 45 * 7];
                    int nrhs = 2 * nc + 1;
                    for (int n = 0; n < S7_N; n++) {
                        double complex val = 0.0;
                        if (bl->live[c] && bl->live[c0]) {
                            if (n == S7_N - 1) {
                                val = R_if[((e - 1) * nc + c) * nc + c0];
                            } else if (n == 0) {
                                if (e < ne - 1) val = R_if[(e * nc + c) * nc + c0];
                                else if (has_P && c == 0 && c0 == 0) val = U_out_bc;
                            } else {
                                int ri = c * 15 + (n - 1);
                                for (int d = 0; d < nc; d++) {
                                    val += Ce[ri * nrhs + d] * R_if[((e - 1) * nc + d) * nc + c0];
                                    if (e < ne - 1) val += Ce[ri * nrhs + nc + d] * R_if[(e * nc + d) * nc + c0];
                                    else if (has_P && d == 0 && c0 == 0) val += Ce[ri * nrhs + nc + 0] * U_out_bc;
                                }
                                if (has_P && c0 == 0) val += Ce[ri * nrhs + 2 * nc];
                            }
                        }
                        mcb_t *dst = &u_out[base_zk + ((e * nc + c) * S7_N + n) * nc + c0];
                        mb_set_d_exact(&dst->re, creal(val));
                        mb_set_d_exact(&dst->im, cimag(val));
                    }
                }
            }
        }
        free(C0_save); free(Ce_save); free(M_if); free(R_if);
    }
}

typedef struct {
    int ready;
    mb_t acc_L, acc_0, f0, f1, f2, c015, c15, two_b, four_b, six_b, t1, t2, w2;
} s7_ext_ws_t;

static _Thread_local s7_ext_ws_t g_s7_ext_ws = {0};

static inline void s7_ext_ws_clear(void) {
    if (g_s7_ext_ws.ready) {
        mb_clear(&g_s7_ext_ws.acc_L); mb_clear(&g_s7_ext_ws.acc_0);
        mb_clear(&g_s7_ext_ws.f0); mb_clear(&g_s7_ext_ws.f1); mb_clear(&g_s7_ext_ws.f2);
        mb_clear(&g_s7_ext_ws.c015); mb_clear(&g_s7_ext_ws.c15);
        mb_clear(&g_s7_ext_ws.two_b); mb_clear(&g_s7_ext_ws.four_b); mb_clear(&g_s7_ext_ws.six_b);
        mb_clear(&g_s7_ext_ws.t1); mb_clear(&g_s7_ext_ws.t2); mb_clear(&g_s7_ext_ws.w2);
        g_s7_ext_ws.ready = 0;
    }
}

static inline void s7_ext_bound(const s7_mesh_t *P, const mb_t *j0, const mb_t *j1,
                                const mb_t *zabs, const mb_t *Vs, int part,
                                mb_t *out_L, mb_t *out_0) {
    if (!g_s7_ext_ws.ready) {
        g_s7_ext_ws.ready = 1;
        mb_init(&g_s7_ext_ws.acc_L); mb_init(&g_s7_ext_ws.acc_0);
        mb_init(&g_s7_ext_ws.f0); mb_init(&g_s7_ext_ws.f1); mb_init(&g_s7_ext_ws.f2);
        mb_init(&g_s7_ext_ws.c015); mb_init(&g_s7_ext_ws.c15);
        mb_init(&g_s7_ext_ws.two_b); mb_init(&g_s7_ext_ws.four_b); mb_init(&g_s7_ext_ws.six_b);
        mb_init(&g_s7_ext_ws.t1); mb_init(&g_s7_ext_ws.t2); mb_init(&g_s7_ext_ws.w2);
        mb_set_frac_si(&g_s7_ext_ws.c015, 3, 20);
        mb_set_frac_si(&g_s7_ext_ws.c15, 3, 2);
        mb_set_si(&g_s7_ext_ws.two_b, 2);
        mb_set_si(&g_s7_ext_ws.four_b, 4);
        mb_set_si(&g_s7_ext_ws.six_b, 6);
    }
    s7_ext_ws_t *ew = &g_s7_ext_ws;
    mb_set_si(&ew->acc_L, 0); mb_set_si(&ew->acc_0, 0);

    for (int e = 0; e < P->ne; e++) {
        if (mpfr_zero_p(j0[e].mid) && mpfr_zero_p(j0[e].rad) &&
            mpfr_zero_p(j1[e].mid) && mpfr_zero_p(j1[e].rad)) continue;
        const mb_t *w = &P->zw[part][e], *v = &P->zv[part][e];
        mb_mul(&ew->w2, w, w);
        mb_mul(&ew->t1, &ew->c015, w); mb_mul(&ew->t1, &ew->t1, &j1[e]); mb_add(&ew->f0, &j0[e], &ew->t1);
        mb_mul(&ew->t1, &ew->c15, &j0[e]); mb_div(&ew->t1, &ew->t1, w); mb_add(&ew->f1, &ew->t1, &j1[e]);
        mb_mul(&ew->t1, &ew->six_b, &j0[e]); mb_div(&ew->t1, &ew->t1, &ew->w2);
        mb_mul(&ew->t2, &ew->four_b, &j1[e]); mb_div(&ew->t2, &ew->t2, w); mb_add(&ew->f2, &ew->t1, &ew->t2);

        mb_fma(&ew->acc_0, v, &ew->f0);
        mb_mul(&ew->t1, Vs, &P->zi2[part][e]); mb_add(&ew->t1, &ew->t1, zabs); mb_mul(&ew->t1, &ew->t1, &ew->f0);
        mb_fma(&ew->t1, &ew->two_b, &ew->f2);
        mb_fma(&ew->t1, &P->zbe[part][e], &ew->f1);
        mb_fma(&ew->acc_L, v, &ew->t1);
    }
    mb_up_point(out_L, &ew->acc_L);
    mb_up_point(out_0, &ew->acc_0);
}

#endif /* G2_STEP07_COL_MPFR_H */
