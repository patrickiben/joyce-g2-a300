#ifndef G2_STEP07_ENERGY_FORMS_MPFR_H
#define G2_STEP07_ENERGY_FORMS_MPFR_H

/*
 * Step 7 Zero-Malloc Outward-Rounded 192-bit MPFR Energy Quadratic Forms:
 *  - Early R^3 polynomial-weight form (s7_en_form_point) + 4-node candidate selector
 *  - Late torus lattice-shell Parseval form (s7_en_tor_point) + lattice tail bounds
 *  - Bernstein / Gauss trace majorant (s7_en_absform)
 */

#include "step07_energy_mpfr.h"

/* Active-row compressed sparse word contraction C[n_act * nc_cols] = S * z */
static inline void s7_en_eval_C(const s7_en_pack_op_t *pk, const mb_t *z,
                                mcb_t *C_out, mb_t *tr, mb_t *ti) {
    int len = pk->n_act * pk->nc_cols;
    for (int i = 0; i < len; i++) {
        mb_set_si(&C_out[i].re, 0); mb_set_si(&C_out[i].im, 0);
    }
    for (int q = 0; q < pk->nnz; q++) {
        int pos = pk->sp_pos[q], w = pk->sp_word[q];
        mb_mul(tr, &pk->sp_val[q].re, &z[w]);
        mb_mul(ti, &pk->sp_val[q].im, &z[w]);
        mb_add(&C_out[pos].re, &C_out[pos].re, tr);
        mb_add(&C_out[pos].im, &C_out[pos].im, ti);
    }
}

static inline void s7_en_eval_Ca(const s7_en_pack_op_t *pk, const mb_t *za, mb_t *Ca_out) {
    int len = pk->n_act * pk->nc_cols;
    for (int i = 0; i < len; i++) mb_set_si(&Ca_out[i], 0);
    for (int q = 0; q < pk->nnz; q++) {
        mb_fma(&Ca_out[pk->sp_pos[q]], &pk->sp_abs[q], &za[pk->sp_word[q]]);
    }
}

/* Accumulate fac * conj(C * Z) * C^T into Q[nr][nr] for real symmetric Z[nc * nc] */
static inline void s7_en_acc_realZ(s7_en_panel_t *E, const s7_en_pack_op_t *pk,
                                   const mb_t *z, const mb_t *Z_sym,
                                   const mb_t *fac, mcb_t Q[16][16]) {
    s7_en_ws_t *ws = &E->ws;
    int nc = pk->nc_cols, n_act = pk->n_act, sub_n = pk->nx * 35, nr = E->kop->nr;
    mcb_t *C = ws->C_buf, *Y = ws->Y_buf;
    s7_en_eval_C(pk, z, C, &ws->tr, &ws->ti);

    for (int ar = 0; ar < n_act; ar++) {
        int p0 = pk->row_off[ar], p1 = pk->row_off[ar + 1];
        for (int col = 0; col < nc; col++) {
            mb_t *yr = &Y[ar * nc + col].re, *yi = &Y[ar * nc + col].im;
            mb_set_si(yr, 0); mb_set_si(yi, 0);
            for (int p = p0; p < p1; p++) {
                int k = pk->row_cols[p];
                mb_fma(yr, &C[ar * nc + k].re, &Z_sym[col * nc + k]);
                mb_fma(yi, &C[ar * nc + k].im, &Z_sym[col * nc + k]);
            }
        }
    }

    for (int r1 = 0; r1 < nr; r1++) {
        for (int r2 = r1; r2 < nr; r2++) {
            mb_set_si(&ws->sr, 0); mb_set_si(&ws->si, 0);
            for (int s = 0; s < sub_n; s++) {
                int ar1 = pk->row_slot[r1 * sub_n + s];
                if (ar1 < 0) continue;
                int ar2 = pk->row_slot[r2 * sub_n + s];
                if (ar2 < 0) continue;
                int p0 = pk->row_off[ar2], p1 = pk->row_off[ar2 + 1];
                for (int p = p0; p < p1; p++) {
                    int k = pk->row_cols[p];
                    const mcb_t *y1 = &Y[ar1 * nc + k], *c2 = &C[ar2 * nc + k];
                    mb_fma(&ws->sr, &y1->re, &c2->re);
                    mb_fma(&ws->sr, &y1->im, &c2->im);
                    if (r1 != r2) {
                        mb_fma(&ws->si, &y1->re, &c2->im);
                        mb_mul(&ws->t1, &y1->im, &c2->re);
                        mb_sub(&ws->si, &ws->si, &ws->t1);
                    }
                }
            }
            mb_fma(&Q[r1][r2].re, fac, &ws->sr);
            if (r1 != r2) {
                mb_fma(&Q[r1][r2].im, fac, &ws->si);
                mb_fma(&Q[r2][r1].re, fac, &ws->sr);
                mb_mul(&ws->t1, fac, &ws->si);
                mb_sub(&Q[r2][r1].im, &Q[r2][r1].im, &ws->t1);
            }
        }
    }
}

/* Early R^3 polynomial-weight form Q(R_g) at one Gauss point (zero heap allocs) */
static inline void s7_en_form_point(s7_en_panel_t *E, const mb_t *R_g, const mb_t *q_g,
                                    const mb_t *X_g, /* [n_rows * N_la * 3 * 8] */
                                    const mb_t F0[16][16], int rk0,
                                    const mb_t F1[8][8], int rk1,
                                    const mb_t F2[8][8], int rk2,
                                    const mb_t *wt_g, mcb_t Q_acc[16][16]) {
    const s7_en_kind_op_t *kop = E->kop;
    s7_en_ws_t *ws = &E->ws;
    int N = E->N_la, nrw = kop->n_rows;
    s7_eval_word_scalars(kop->dop, R_g, q_g, ws->z, ws->za);

    int len0 = (rk0 > 0 ? rk0 : 1), len1 = (rk1 > 0 ? rk1 : 1), len2 = (rk2 > 0 ? rk2 : 1);
    for (int ri = 0; ri < nrw; ri++) {
        for (int i = 0; i < N; i++) {
            const mb_t *wi = &E->w_la[i];
            for (int ro = 0; ro < 3; ro++)
                for (int t = 0; t < 8; t++)
                    mb_mul(&ws->xw[ro][t], &X_g[(((ri * N + i) * 3 + ro) * 8) + t], wi);

            for (int k = 0; k < rk0; k++) {
                for (int ro = 0; ro < 3; ro++)
                    mb_dot_balls(&ws->G0[((ri * 4 + ro) * N + i) * len0 + k], 8, ws->xw[ro], 1, &F0[0][k], 16);
                mb_dot_balls(&ws->G0[((ri * 4 + 3) * N + i) * len0 + k], 8, ws->xw[0], 1, &F0[8][k], 16);
            }
            for (int k = 0; k < rk1; k++)
                for (int ro = 0; ro < 2; ro++)
                    mb_dot_balls(&ws->G1[((ri * 2 + ro) * N + i) * len1 + k], 8, ws->xw[ro], 1, &F1[0][k], 8);
            for (int k = 0; k < rk2; k++)
                mb_dot_balls(&ws->G2[(ri * N + i) * len2 + k], 8, ws->xw[0], 1, &F2[0][k], 8);
        }
    }

    mb_set(&ws->f_deg[0], wt_g);
    mb_set_frac_si(&ws->t1, 1, 3);  mb_mul(&ws->f_deg[1], wt_g, &ws->t1);
    mb_set_frac_si(&ws->t1, 2, 15); mb_mul(&ws->f_deg[2], wt_g, &ws->t1);

    for (int bi = 0; bi < 3; bi++) {
        int rk = (bi == 0) ? rk0 : ((bi == 1) ? rk1 : rk2);
        int ldf = (bi == 0) ? len0 : ((bi == 1) ? len1 : len2);
        int mult = (bi == 0) ? 4 : ((bi == 1) ? 2 : 1);
        if (rk == 0) continue;
        const mb_t *G_bi = (bi == 0) ? ws->G0 : ((bi == 1) ? ws->G1 : ws->G2);

        int uu_slot[48][48];
        for (int a = 0; a < 48; a++)
            for (int b = 0; b < 48; b++) uu_slot[a][b] = -1;
        int n_slots = 0;
        for (int di = 0; di < kop->n_ds; di++) {
            const s7_en_pack_op_t *pk = &kop->blk[di][bi];
            for (int c1 = 0; c1 < pk->nc_cols; c1++) {
                int u1 = pk->r_idx[c1] * mult + pk->aux_idx[c1];
                for (int c2 = c1; c2 < pk->nc_cols; c2++) {
                    int u2 = pk->r_idx[c2] * mult + pk->aux_idx[c2];
                    int a = (u1 <= u2) ? u1 : u2, b = (u1 <= u2) ? u2 : u1;
                    if (uu_slot[a][b] < 0) uu_slot[a][b] = n_slots++;
                }
            }
        }
        if (n_slots == 0) continue;
        iv_require((size_t)n_slots * (size_t)N <= ws->n_p, "s7_en_form_point H_buf overflow");
        for (int a = 0; a < mult * nrw; a++) {
            for (int b = a; b < mult * nrw; b++) {
                int sl = uu_slot[a][b];
                if (sl < 0) continue;
                mb_t *hdst = &ws->P_buf[(size_t)sl * (size_t)N];
                const mb_t *ga = &G_bi[(a * N) * ldf], *gb = &G_bi[(b * N) * ldf];
                for (int i = 0; i < N; i++)
                    mb_dot_balls(&hdst[i], rk, &ga[i * ldf], 1, &gb[i * ldf], 1);
            }
        }

        for (int di = 0; di < kop->n_ds; di++) {
            const s7_en_pack_op_t *pk = &kop->blk[di][bi];
            int nc = pk->nc_cols;
            if (nc == 0) continue;
            const mb_t *V_mat = E->V_mat[di][bi];
            for (int c1 = 0; c1 < nc; c1++) {
                int u1 = pk->r_idx[c1] * mult + pk->aux_idx[c1];
                const mb_t *v1 = &V_mat[c1 * N];
                for (int c2 = c1; c2 < nc; c2++) {
                    int u2 = pk->r_idx[c2] * mult + pk->aux_idx[c2];
                    int sl = (u1 <= u2) ? uu_slot[u1][u2] : uu_slot[u2][u1];
                    const mb_t *hv = &ws->P_buf[(size_t)sl * (size_t)N], *v2 = &V_mat[c2 * N];
                    mb_t *zd = &ws->Z_buf[c1 * nc + c2];
                    mb_set_si(zd, 0);
                    for (int i = 0; i < N; i++) {
                        if ((mpfr_zero_p(v1[i].mid) && mpfr_zero_p(v1[i].rad)) ||
                            (mpfr_zero_p(v2[i].mid) && mpfr_zero_p(v2[i].rad))) continue;
                        mb_mul(&ws->t1, &v1[i], &v2[i]);
                        mb_fma(zd, &ws->t1, &hv[i]);
                    }
                    if (c1 != c2) mb_set(&ws->Z_buf[c2 * nc + c1], zd);
                }
            }
            s7_en_acc_realZ(E, pk, ws->z, ws->Z_buf, &ws->f_deg[bi], Q_acc);
        }
    }
}

/* Pack U_elem_g[nb][3][nc][nc][8] into X_rows[n_rows * N_la * 3 * 8] via E->b_map */
static inline void s7_en_prep_X(const s7_en_panel_t *E, int nc_blk,
                                const mb_t *U_g, mb_t *X_out, int take_abs) {
    const s7_en_kind_op_t *kop = E->kop;
    int N = E->N_la, nb = E->nb;
    for (int ri = 0; ri < kop->n_rows; ri++) {
        int c0 = kop->rows[ri].c0, k0 = kop->rows[ri].k0, k = kop->rows[ri].k;
        const int *bmap = E->b_map[c0];
        for (int i = 0; i < N; i++) {
            int b = bmap[i];
            for (int ro = 0; ro < 3; ro++) {
                for (int t = 0; t < 8; t++) {
                    mb_t *dst = &X_out[(((ri * N + i) * 3 + ro) * 8) + t];
                    if (b >= nb) {
                        mb_set_si(dst, 0);
                    } else {
                        const mb_t *src = &U_g[((((b * 3 + ro) * nc_blk + k) * nc_blk + k0) * 8) + t];
                        if (take_abs) mb_abs_up(dst, src);
                        else mb_set(dst, src);
                    }
                }
            }
        }
    }
}

/*
 * Fast uncertified 4-coarse-node double selector for best_ic in {0..5}.
 * The selected candidate (c_cands[best_ic], m_cands[best_ic]) is subsequently
 * converted to an exact zero-radius 192-bit MPFR ball via mb_set_d_exact and
 * certified from scratch across all NG Gauss nodes in 192-bit MPFR.
 */
static inline int s7_en_pick_cm_double(s7_en_panel_t *E, int NG, size_t ug_stride, int nc_blk,
                                       const mb_t *U_all, const mb_t *R_v, const mb_t *q_v,
                                       const mb_t *wt, const mb_t t_nodes[8], const mb_t w_nodes[8],
                                       const double c_cands[6], const int m_cands[6],
                                       mb_t *X_g_tmp) {
    const s7_en_kind_op_t *kop = E->kop;
    s7_en_ws_t *ws = &E->ws;
    int N = E->N_la, nrw = kop->n_rows, nr = kop->nr, W = kop->dop->n_words;
    size_t x_sz = (size_t)(nrw * N * 3 * 8);
    int g_list[10], n_cg = 0;
    for (int g = 2; g < NG; g += 6) g_list[n_cg++] = g;

    double z_cg[10][S7_MAX_WORDS], wt_cg[10];
    double *X_cg = (double *)malloc((size_t)n_cg * x_sz * sizeof(double));
    iv_require(X_cg != NULL, "malloc X_cg");
    for (int cg = 0; cg < n_cg; cg++) {
        int g = g_list[cg];
        wt_cg[cg] = mpfr_get_d(wt[g].mid, MPFR_RNDN);
        s7_eval_word_scalars(kop->dop, &R_v[g], &q_v[g], ws->z, ws->za);
        for (int w = 0; w < W; w++) z_cg[cg][w] = mpfr_get_d(ws->z[w].mid, MPFR_RNDN);
        s7_en_prep_X(E, nc_blk, &U_all[(size_t)g * ug_stride], X_g_tmp, 0);
        double *xd = &X_cg[(size_t)cg * x_sz];
        for (size_t i = 0; i < x_sz; i++) xd[i] = mpfr_get_d(X_g_tmp[i].mid, MPFR_RNDN);
    }

    mb_t c_try, Vy_try, zm_try, K0[16][16], K1[8][8], K2[8][8], d0[16], d1[8], d2[8];
    mb_t F0[16][16], F1[8][8], F2[8][8];
    mb_init(&c_try); mb_init(&Vy_try); mb_init(&zm_try);
    for (int i = 0; i < 16; i++) {
        mb_init(&d0[i]);
        for (int j = 0; j < 16; j++) { mb_init(&K0[i][j]); mb_init(&F0[i][j]); }
    }
    for (int i = 0; i < 8; i++) {
        mb_init(&d1[i]); mb_init(&d2[i]);
        for (int j = 0; j < 8; j++) {
            mb_init(&K1[i][j]); mb_init(&K2[i][j]); mb_init(&F1[i][j]); mb_init(&F2[i][j]);
        }
    }

    int best_ic = 0;
    double best_score = 1e300;
    for (int ic = 0; ic < 6; ic++) {
        mb_set_d_exact(&c_try, c_cands[ic]);
        s7_vphi_mpfr(&Vy_try, &c_try, m_cands[ic]);
        int rk0 = 0, rk1 = 0, rk2 = 0;
        s7_gram_and_factor_mpfr(t_nodes, w_nodes, &c_try, m_cands[ic],
                                K0, K1, K2, d0, d1, d2, F0, &rk0, F1, &rk1, F2, &rk2, &zm_try);
        double F0_d[16][16], F1_d[8][8], F2_d[8][8], Q_re[16][16], Q_im[16][16], Vd[32][32];
        for (int i = 0; i < 16; i++)
            for (int k = 0; k < rk0; k++) F0_d[i][k] = mpfr_get_d(F0[i][k].mid, MPFR_RNDN);
        for (int i = 0; i < 8; i++) {
            for (int k = 0; k < rk1; k++) F1_d[i][k] = mpfr_get_d(F1[i][k].mid, MPFR_RNDN);
            for (int k = 0; k < rk2; k++) F2_d[i][k] = mpfr_get_d(F2[i][k].mid, MPFR_RNDN);
        }
        memset(Q_re, 0, sizeof(Q_re)); memset(Q_im, 0, sizeof(Q_im));
        int l0 = (rk0 > 0 ? rk0 : 1), l1 = (rk1 > 0 ? rk1 : 1), l2 = (rk2 > 0 ? rk2 : 1);

        for (int cg = 0; cg < n_cg; cg++) {
            const double *xd = &X_cg[(size_t)cg * x_sz], *zd = z_cg[cg];
            double fac_d[3] = {wt_cg[cg], wt_cg[cg] / 3.0, wt_cg[cg] * (2.0 / 15.0)};
            for (int ri = 0; ri < nrw; ri++) {
                for (int i = 0; i < N; i++) {
                    double wi = E->w_la_d[i], xw_d[3][8];
                    for (int ro = 0; ro < 3; ro++)
                        for (int t = 0; t < 8; t++) xw_d[ro][t] = xd[(((ri * N + i) * 3 + ro) * 8) + t] * wi;
                    for (int k = 0; k < rk0; k++) {
                        for (int ro = 0; ro < 3; ro++) {
                            double s = 0.0;
                            for (int t = 0; t < 8; t++) s += xw_d[ro][t] * F0_d[t][k];
                            ws->G0_d[((ri * 4 + ro) * N + i) * l0 + k] = s;
                        }
                        double s3 = 0.0;
                        for (int t = 0; t < 8; t++) s3 += xw_d[0][t] * F0_d[8 + t][k];
                        ws->G0_d[((ri * 4 + 3) * N + i) * l0 + k] = s3;
                    }
                    for (int k = 0; k < rk1; k++)
                        for (int ro = 0; ro < 2; ro++) {
                            double s = 0.0;
                            for (int t = 0; t < 8; t++) s += xw_d[ro][t] * F1_d[t][k];
                            ws->G1_d[((ri * 2 + ro) * N + i) * l1 + k] = s;
                        }
                    for (int k = 0; k < rk2; k++) {
                        double s = 0.0;
                        for (int t = 0; t < 8; t++) s += xw_d[0][t] * F2_d[t][k];
                        ws->G2_d[(ri * N + i) * l2 + k] = s;
                    }
                }
            }
            for (int di = 0; di < kop->n_ds; di++) {
                for (int bi = 0; bi < 3; bi++) {
                    const s7_en_pack_op_t *pk = &kop->blk[di][bi];
                    int nc = pk->nc_cols, rk = (bi == 0) ? rk0 : ((bi == 1) ? rk1 : rk2);
                    int ldf = (bi == 0) ? l0 : ((bi == 1) ? l1 : l2);
                    if (nc == 0 || rk == 0) continue;
                    int M_len = N * rk, n_act = pk->n_act, sub_n = pk->nx * 35;
                    const double *Vd_mat = E->V_mat_d[di][bi];
                    for (int col = 0; col < nc; col++) {
                        int ri = pk->r_idx[col], aux = pk->aux_idx[col];
                        const double *gb = (bi == 0) ? &ws->G0_d[((ri * 4 + aux) * N) * ldf]
                                         : ((bi == 1) ? &ws->G1_d[((ri * 2 + aux) * N) * ldf]
                                                      : &ws->G2_d[(ri * N) * ldf]);
                        for (int i = 0; i < N; i++) {
                            double vi = Vd_mat[col * N + i];
                            for (int k = 0; k < rk; k++) ws->P_d[col * M_len + i * rk + k] = gb[i * ldf + k] * vi;
                        }
                    }
                    for (int c1 = 0; c1 < nc; c1++)
                        for (int c2 = c1; c2 < nc; c2++) {
                            double s = 0.0;
                            for (int m = 0; m < M_len; m++) s += ws->P_d[c1 * M_len + m] * ws->P_d[c2 * M_len + m];
                            ws->Z_d[c1 * nc + c2] = ws->Z_d[c2 * nc + c1] = s;
                        }
                    memset(ws->C_re_d, 0, (size_t)(n_act * nc) * sizeof(double));
                    memset(ws->C_im_d, 0, (size_t)(n_act * nc) * sizeof(double));
                    for (int q = 0; q < pk->nnz; q++) {
                        int pos = pk->sp_pos[q]; double zw = zd[pk->sp_word[q]];
                        ws->C_re_d[pos] += pk->sp_re_d[q] * zw;
                        ws->C_im_d[pos] += pk->sp_im_d[q] * zw;
                    }
                    for (int ar = 0; ar < n_act; ar++)
                        for (int col = 0; col < nc; col++) {
                            double sr = 0.0, si = 0.0;
                            for (int k = 0; k < nc; k++) {
                                sr += ws->C_re_d[ar * nc + k] * ws->Z_d[col * nc + k];
                                si += ws->C_im_d[ar * nc + k] * ws->Z_d[col * nc + k];
                            }
                            ws->Y_re_d[ar * nc + col] = sr; ws->Y_im_d[ar * nc + col] = si;
                        }
                    for (int r1 = 0; r1 < nr; r1++)
                        for (int r2 = r1; r2 < nr; r2++) {
                            double sr = 0.0, si = 0.0;
                            for (int s = 0; s < sub_n; s++) {
                                int a1 = pk->row_slot[r1 * sub_n + s], a2 = pk->row_slot[r2 * sub_n + s];
                                if (a1 < 0 || a2 < 0) continue;
                                for (int k = 0; k < nc; k++) {
                                    sr += ws->Y_re_d[a1 * nc + k] * ws->C_re_d[a2 * nc + k]
                                        + ws->Y_im_d[a1 * nc + k] * ws->C_im_d[a2 * nc + k];
                                    if (r1 != r2)
                                        si += ws->Y_re_d[a1 * nc + k] * ws->C_im_d[a2 * nc + k]
                                            - ws->Y_im_d[a1 * nc + k] * ws->C_re_d[a2 * nc + k];
                                }
                            }
                            Q_re[r1][r2] += fac_d[bi] * sr;
                            if (r1 != r2) {
                                Q_im[r1][r2] += fac_d[bi] * si;
                                Q_re[r2][r1] += fac_d[bi] * sr;
                                Q_im[r2][r1] -= fac_d[bi] * si;
                            }
                        }
                }
            }
        }
        for (int i = 0; i < nr; i++)
            for (int j = 0; j < nr; j++) {
                double hr = 0.5 * (Q_re[i][j] + Q_re[j][i]);
                double hi = (i == j) ? 0.0 : 0.5 * (Q_im[i][j] - Q_im[j][i]);
                Vd[i][j] = Vd[nr + i][nr + j] = hr;
                Vd[i][nr + j] = -hi; Vd[nr + i][j] = hi;
            }
        double lmax_d = s7_jacobi_lmax_double(2 * nr, Vd);
        double sc = sqrt(mpfr_get_d(Vy_try.mid, MPFR_RNDU) * (lmax_d > 0.0 ? lmax_d : 0.0));
        if (sc < best_score) { best_score = sc; best_ic = ic; }
    }

    for (int i = 0; i < 16; i++) {
        mb_clear(&d0[i]);
        for (int j = 0; j < 16; j++) { mb_clear(&K0[i][j]); mb_clear(&F0[i][j]); }
    }
    for (int i = 0; i < 8; i++) {
        mb_clear(&d1[i]); mb_clear(&d2[i]);
        for (int j = 0; j < 8; j++) {
            mb_clear(&K1[i][j]); mb_clear(&K2[i][j]); mb_clear(&F1[i][j]); mb_clear(&F2[i][j]);
        }
    }
    mb_clear(&c_try); mb_clear(&Vy_try); mb_clear(&zm_try);
    free(X_cg);
    return best_ic;
}

/* Torus lattice shells |n|^2 <= mmax, exact shell moment matrices M[15][15], and (SA, ST) at PER = 150 */
typedef struct {
    int m_norm2, count;
    int (*n_vec)[3];
    mb_t M[S7_NJ][S7_NJ];
    unsigned char M_nz[S7_NJ][S7_NJ];
} s7_shell_t;

static inline int s7_build_shells(int mmax, const s7_dop_t *dop, s7_shell_t *shells, int max_shells) {
    int r = (int)sqrt((double)mmax) + 1, ns = 0;
    mb_t pi_b, q_u, q_pow[3], t1;
    mb_init(&pi_b); mb_init(&q_u); mb_init(&t1);
    for (int p = 0; p < 3; p++) mb_init(&q_pow[p]);
    mb_pi(&pi_b);
    mb_set_frac_si(&t1, 2, S7_PER_BOLT); mb_mul(&q_u, &t1, &pi_b);
    mb_set_si(&q_pow[0], 1);
    mb_mul(&q_pow[1], &q_u, &q_u);
    mb_mul(&q_pow[2], &q_pow[1], &q_pow[1]);

    for (int m = 0; m <= mmax; m++) {
        int cnt = 0;
        for (int i = -r; i <= r; i++)
            for (int j = -r; j <= r; j++)
                for (int k = -r; k <= r; k++)
                    if (i * i + j * j + k * k == m) cnt++;
        if (cnt == 0) continue;
        iv_require(ns < max_shells, "shells overflow");
        shells[ns].m_norm2 = m; shells[ns].count = cnt;
        shells[ns].n_vec = (int (*)[3])malloc((size_t)cnt * sizeof(int[3]));
        iv_require(shells[ns].n_vec != NULL, "malloc shell n_vec");
        int p = 0;
        for (int i = -r; i <= r; i++)
            for (int j = -r; j <= r; j++)
                for (int k = -r; k <= r; k++)
                    if (i * i + j * j + k * k == m) {
                        shells[ns].n_vec[p][0] = i;
                        shells[ns].n_vec[p][1] = j;
                        shells[ns].n_vec[p][2] = k;
                        p++;
                    }
        for (int j1 = 0; j1 < S7_NJ; j1++) {
            for (int j2 = 0; j2 < S7_NJ; j2++) {
                mb_init(&shells[ns].M[j1][j2]);
                shells[ns].M_nz[j1][j2] = 0;
                int d1 = dop->jet_tlen[j1], d2 = dop->jet_tlen[j2];
                if (((d1 + d2) & 1) != 0) { mb_set_si(&shells[ns].M[j1][j2], 0); continue; }
                long isum = 0;
                for (int qi = 0; qi < cnt; qi++) {
                    const int *nv = shells[ns].n_vec[qi];
                    long v1 = (d1 == 0) ? 1L : ((d1 == 1) ? nv[dop->jet_t0[j1]]
                                                          : -(long)nv[dop->jet_t0[j1]] * nv[dop->jet_t1[j1]]);
                    long v2 = (d2 == 0) ? 1L : ((d2 == 1) ? nv[dop->jet_t0[j2]]
                                                          : -(long)nv[dop->jet_t0[j2]] * nv[dop->jet_t1[j2]]);
                    /* When d1==1 && d2==1, conj(i*q_a)*(i*q_b) = +q_a*q_b = v1*v2*q_u^2 */
                    isum += v1 * v2;
                }
                if (isum == 0) { mb_set_si(&shells[ns].M[j1][j2], 0); continue; }
                mb_set_si(&t1, isum);
                mb_mul(&shells[ns].M[j1][j2], &t1, &q_pow[(d1 + d2) / 2]);
                shells[ns].M_nz[j1][j2] = 1;
            }
        }
        ns++;
    }
    for (int p = 0; p < 3; p++) mb_clear(&q_pow[p]);
    mb_clear(&pi_b); mb_clear(&q_u); mb_clear(&t1);
    return ns;
}

static inline void s7_free_shells(s7_shell_t *shells, int ns) {
    for (int s = 0; s < ns; s++) {
        for (int j1 = 0; j1 < S7_NJ; j1++)
            for (int j2 = 0; j2 < S7_NJ; j2++) mb_clear(&shells[s].M[j1][j2]);
        free(shells[s].n_vec);
    }
}

static inline void s7_lattice_sums_mpfr(const mb_t *t1_min, int mmax,
                                        const s7_shell_t *shells, int ns,
                                        mb_t *SA_out, mb_t *ST_out) {
    mb_t pi_b, q1_2, q1_4, ka, exp_mka, one_b, two_b, half_b, S, tail, eps_rel, t1, t2, t3;
    mb_init(&pi_b); mb_init(&q1_2); mb_init(&q1_4); mb_init(&ka); mb_init(&exp_mka);
    mb_init(&one_b); mb_init(&two_b); mb_init(&half_b); mb_init(&S); mb_init(&tail);
    mb_init(&eps_rel); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_pi(&pi_b); mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_frac_si(&half_b, 1, 2);
    mb_set_str(&eps_rel, "1e-32");

    mb_set_frac_si(&t1, 2, S7_PER_BOLT); mb_mul(&t1, &t1, &pi_b);
    mb_mul(&q1_2, &t1, &t1); mb_mul(&q1_4, &q1_2, &q1_2);
    mb_mul(&ka, &two_b, t1_min); mb_mul(&ka, &ka, &q1_2);
    mb_neg(&t1, &ka); mb_exp(&exp_mka, &t1);

    mb_set_si(&S, 0);
    for (int s = 0; s < ns; s++) {
        long m = shells[s].m_norm2;
        mb_set_si(&t1, m * m); mb_mul(&t1, &t1, &q1_4); mb_max(&t1, &one_b, &t1);
        mb_set_si(&t2, m); mb_mul(&t2, &t2, &ka); mb_neg(&t2, &t2); mb_exp(&t2, &t2);
        mb_mul(&t1, &t1, &t2); mb_set_si(&t2, shells[s].count); mb_fma(&S, &t2, &t1);
    }

    mb_set_si(&tail, 0);
    for (long m = (long)mmax + 1L; ; m++) {
        iv_require(m <= 200000L, "s7_lattice_sums_mpfr did not converge");
        mb_set_si(&t1, m * m); mb_mul(&t1, &t1, &q1_4); mb_max(&t1, &one_b, &t1);
        mb_set_si(&t2, m); mb_mul(&t2, &t2, &ka); mb_neg(&t2, &t2); mb_exp(&t2, &t2);
        mb_mul(&t1, &t1, &t2); mb_set_si(&t2, 18L * m); mb_mul(&t1, &t1, &t2);

        mb_set_frac_si(&t2, m + 1L, m);
        mb_mul(&t3, &t2, &t2); mb_mul(&t3, &t3, &t2); mb_mul(&t3, &t3, &exp_mka);
        if (mb_gt_strict(&half_b, &t3)) {
            mb_sub(&t2, &one_b, &t3); mb_div(&t2, &t1, &t2);
            mb_mul(&t3, &eps_rel, &S);
            if (mb_gt_strict(&t3, &t2) || m >= (long)mmax + 120L) {
                mb_add(&tail, &tail, &t2); break;
            }
        }
        mb_add(&tail, &tail, &t1);
    }
    mb_up_point(ST_out, &tail);
    mb_add(SA_out, &S, &tail);
    mb_up_point(SA_out, SA_out);

    mb_clear(&pi_b); mb_clear(&q1_2); mb_clear(&q1_4); mb_clear(&ka); mb_clear(&exp_mka);
    mb_clear(&one_b); mb_clear(&two_b); mb_clear(&half_b); mb_clear(&S); mb_clear(&tail);
    mb_clear(&eps_rel); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

/* Late torus form Q(R_g) via collapsed 15x15x8x8 octahedral shell-time Gram contraction */
static inline void s7_en_tor_point(s7_en_panel_t *E, const mb_t *R_g, const mb_t *q_g,
                                   const mb_t *X_g, const mb_t t_nodes[8], const mb_t w_nodes[8],
                                   const s7_shell_t *shells, int ns,
                                   const mb_t *wt_g, mcb_t Q_acc[16][16]) {
    const s7_en_kind_op_t *kop = E->kop;
    s7_en_ws_t *ws = &E->ws;
    int N = E->N_la, nrw = kop->n_rows;
    mb_t pi_b, q1_2, p_wt[8], pp[8][8], K_tor[S7_NJ][S7_NJ][8][8], kx[8];
    unsigned char K_nz[S7_NJ][S7_NJ] = {{0}};
    mb_init(&pi_b); mb_init(&q1_2);
    for (int t = 0; t < 8; t++) {
        mb_init(&p_wt[t]); mb_init(&kx[t]);
        for (int t2 = 0; t2 < 8; t2++) mb_init(&pp[t][t2]);
    }
    for (int j1 = 0; j1 < S7_NJ; j1++)
        for (int j2 = j1; j2 < S7_NJ; j2++)
            for (int t1 = 0; t1 < 8; t1++)
                for (int t2 = 0; t2 < 8; t2++) {
                    mb_init(&K_tor[j1][j2][t1][t2]);
                    mb_set_si(&K_tor[j1][j2][t1][t2], 0);
                }

    mb_pi(&pi_b);
    mb_set_frac_si(&ws->t1, 2, S7_PER_BOLT); mb_mul(&ws->t1, &ws->t1, &pi_b);
    mb_mul(&q1_2, &ws->t1, &ws->t1);
    s7_eval_word_scalars(kop->dop, R_g, q_g, ws->z, ws->za);

    for (int s = 0; s < ns; s++) {
        long m = shells[s].m_norm2;
        for (int t = 0; t < 8; t++) {
            mb_set_si(&ws->t1, m); mb_mul(&ws->t1, &ws->t1, &q1_2); mb_mul(&ws->t1, &ws->t1, &t_nodes[t]);
            mb_neg(&ws->t1, &ws->t1); mb_exp(&ws->t1, &ws->t1);
            mb_mul(&p_wt[t], &w_nodes[t], &ws->t1);
        }
        for (int t1 = 0; t1 < 8; t1++)
            for (int t2 = t1; t2 < 8; t2++) {
                mb_mul(&pp[t1][t2], &p_wt[t1], &p_wt[t2]);
                if (t1 != t2) mb_set(&pp[t2][t1], &pp[t1][t2]);
            }
        for (int j1 = 0; j1 < S7_NJ; j1++) {
            for (int j2 = j1; j2 < S7_NJ; j2++) {
                if (!shells[s].M_nz[j1][j2]) continue;
                K_nz[j1][j2] = K_nz[j2][j1] = 1;
                for (int t1 = 0; t1 < 8; t1++)
                    for (int t2 = t1; t2 < 8; t2++)
                        mb_fma(&K_tor[j1][j2][t1][t2], &shells[s].M[j1][j2], &pp[t1][t2]);
            }
        }
    }
    for (int j1 = 0; j1 < S7_NJ; j1++)
        for (int j2 = j1; j2 < S7_NJ; j2++)
            if (K_nz[j1][j2])
                for (int t1 = 0; t1 < 8; t1++)
                    for (int t2 = t1 + 1; t2 < 8; t2++)
                        mb_set(&K_tor[j1][j2][t2][t1], &K_tor[j1][j2][t1][t2]);

    /* Scale X_g by w_la[i] once into ws->G0 (capacity nrw*4*N*16 >= nrw*3*N*8) */
    for (int ri = 0; ri < nrw; ri++)
        for (int i = 0; i < N; i++)
            for (int ro = 0; ro < 3; ro++)
                for (int t = 0; t < 8; t++)
                    mb_mul(&ws->G0[(((ri * 3 + ro) * N + i) * 8) + t],
                           &X_g[(((ri * N + i) * 3 + ro) * 8) + t], &E->w_la[i]);

    /* Identify unique active ((ri1, j1), (ri2, j2)) pairs with K_nz[j1][j2] across all di */
    const int n_rj = nrw * S7_NJ; /* <= 12 * 15 = 180 */
    short rj_slot[180][180];
    for (int a = 0; a < n_rj; a++)
        for (int b = 0; b < n_rj; b++) rj_slot[a][b] = -1;
    int n_slots = 0;
    for (int di = 0; di < kop->n_ds; di++) {
        const s7_en_pack_op_t *pk = &kop->blk[di][3];
        for (int c1 = 0; c1 < pk->nc_cols; c1++) {
            int j1 = pk->aux_idx[c1], a0 = pk->r_idx[c1] * S7_NJ + j1;
            for (int c2 = c1; c2 < pk->nc_cols; c2++) {
                int j2 = pk->aux_idx[c2], b0 = pk->r_idx[c2] * S7_NJ + j2;
                if (!K_nz[j1][j2]) continue;
                int a = (a0 <= b0) ? a0 : b0, b = (a0 <= b0) ? b0 : a0;
                if (rj_slot[a][b] < 0) rj_slot[a][b] = (short)(n_slots++);
            }
        }
    }
    iv_require((size_t)n_slots * (size_t)N <= ws->n_p, "s7_en_tor_point H_buf overflow");

    for (int a = 0; a < n_rj; a++) {
        int ri1 = a / S7_NJ, j1 = a % S7_NJ, ro1 = kop->dop->jet_ro[j1];
        for (int b = a; b < n_rj; b++) {
            int sl = rj_slot[a][b];
            if (sl < 0) continue;
            int ri2 = b / S7_NJ, j2 = b % S7_NJ, ro2 = kop->dop->jet_ro[j2];
            int ja = (j1 <= j2) ? j1 : j2, jb = (j1 <= j2) ? j2 : j1;
            mb_t *hdst = &ws->P_buf[(size_t)sl * (size_t)N];
            for (int i = 0; i < N; i++) {
                const mb_t *x1 = &ws->G0[(((ri1 * 3 + ro1) * N + i) * 8)];
                const mb_t *x2 = &ws->G0[(((ri2 * 3 + ro2) * N + i) * 8)];
                for (int t1 = 0; t1 < 8; t1++)
                    mb_dot_balls(&kx[t1], 8, K_tor[ja][jb][t1], 1, x2, 1);
                mb_dot_balls(&hdst[i], 8, x1, 1, kx, 1);
            }
        }
    }

    for (int di = 0; di < kop->n_ds; di++) {
        const s7_en_pack_op_t *pk = &kop->blk[di][3];
        int nc = pk->nc_cols;
        if (nc == 0) continue;
        const mb_t *V_mat = E->V_mat[di][3];
        for (int c1 = 0; c1 < nc; c1++) {
            int j1 = pk->aux_idx[c1], a0 = pk->r_idx[c1] * S7_NJ + j1;
            const mb_t *v1 = &V_mat[c1 * N];
            for (int c2 = c1; c2 < nc; c2++) {
                int j2 = pk->aux_idx[c2], b0 = pk->r_idx[c2] * S7_NJ + j2;
                mb_t *zd = &ws->Z_buf[c1 * nc + c2];
                mb_set_si(zd, 0);
                if (K_nz[j1][j2]) {
                    int a = (a0 <= b0) ? a0 : b0, b = (a0 <= b0) ? b0 : a0;
                    const mb_t *hv = &ws->P_buf[(size_t)rj_slot[a][b] * (size_t)N], *v2 = &V_mat[c2 * N];
                    for (int i = 0; i < N; i++) {
                        if ((mpfr_zero_p(v1[i].mid) && mpfr_zero_p(v1[i].rad)) ||
                            (mpfr_zero_p(v2[i].mid) && mpfr_zero_p(v2[i].rad))) continue;
                        mb_mul(&ws->t1, &v1[i], &v2[i]);
                        mb_fma(zd, &ws->t1, &hv[i]);
                    }
                }
                if (c1 != c2) mb_set(&ws->Z_buf[c2 * nc + c1], zd);
            }
        }
        s7_en_acc_realZ(E, pk, ws->z, ws->Z_buf, wt_g, Q_acc);
    }

    for (int j1 = 0; j1 < S7_NJ; j1++)
        for (int j2 = j1; j2 < S7_NJ; j2++)
            for (int t1 = 0; t1 < 8; t1++)
                for (int t2 = 0; t2 < 8; t2++) mb_clear(&K_tor[j1][j2][t1][t2]);
    for (int t = 0; t < 8; t++) {
        mb_clear(&p_wt[t]); mb_clear(&kx[t]);
        for (int t2 = 0; t2 < 8; t2++) mb_clear(&pp[t][t2]);
    }
    mb_clear(&pi_b); mb_clear(&q1_2);
}

/* Trace majorant absform for both ellipse (Qh) and Gauss-node (Qr) (zero heap allocs) */
static inline void s7_en_absform(mb_t *out, s7_en_panel_t *E,
                                 const mb_t *za_in, const mb_t *X_abs, int is_torus,
                                 const mb_t d0[16], const mb_t d1[8], const mb_t d2[8],
                                 const mb_t pT[8]) {
    const s7_en_kind_op_t *kop = E->kop;
    s7_en_ws_t *ws = &E->ws;
    int N = E->N_la, nrw = kop->n_rows;
    mb_t tot, sub_tot;
    mb_init(&tot); mb_init(&sub_tot); mb_set_si(&tot, 0);
    mb_set_si(&ws->f_deg[0], 1); mb_set_frac_si(&ws->f_deg[1], 1, 3);
    mb_set_frac_si(&ws->f_deg[2], 2, 15); mb_set_si(&ws->f_deg[3], 1);

    if (!is_torus) {
        for (int ri = 0; ri < nrw; ri++) {
            for (int i = 0; i < N; i++) {
                const mb_t *wi = &E->w_la[i];
                for (int ro = 0; ro < 3; ro++) {
                    mb_dot_balls(&ws->t1, 8, &X_abs[((ri * N + i) * 3 + ro) * 8], 1, d0, 1);
                    mb_mul(&ws->g0[(ri * 4 + ro) * N + i], &ws->t1, wi);
                }
                mb_dot_balls(&ws->t1, 8, &X_abs[((ri * N + i) * 3 + 0) * 8], 1, &d0[8], 1);
                mb_mul(&ws->g0[(ri * 4 + 3) * N + i], &ws->t1, wi);
                for (int ro = 0; ro < 2; ro++) {
                    mb_dot_balls(&ws->t1, 8, &X_abs[((ri * N + i) * 3 + ro) * 8], 1, d1, 1);
                    mb_mul(&ws->g1[(ri * 2 + ro) * N + i], &ws->t1, wi);
                }
                mb_dot_balls(&ws->t1, 8, &X_abs[((ri * N + i) * 3 + 0) * 8], 1, d2, 1);
                mb_mul(&ws->g2[ri * N + i], &ws->t1, wi);
            }
        }
    } else {
        for (int ri = 0; ri < nrw; ri++)
            for (int i = 0; i < N; i++)
                for (int ro = 0; ro < 3; ro++) {
                    mb_dot_balls(&ws->t1, 8, &X_abs[((ri * N + i) * 3 + ro) * 8], 1, pT, 1);
                    mb_mul(&ws->yt[(ri * 3 + ro) * N + i], &ws->t1, &E->w_la[i]);
                }
    }

    int bi_lo = is_torus ? 3 : 0, bi_hi = is_torus ? 3 : 2;
    for (int di = 0; di < kop->n_ds; di++) {
        for (int bi = bi_lo; bi <= bi_hi; bi++) {
            const s7_en_pack_op_t *pk = &kop->blk[di][bi];
            int nc = pk->nc_cols, n_act = pk->n_act;
            if (nc == 0) continue;
            const mb_t *Va_mat = E->Va_mat[di][bi];
            s7_en_eval_Ca(pk, za_in, ws->Ca_buf);

            for (int col = 0; col < nc; col++) {
                int ri = pk->r_idx[col], aux = pk->aux_idx[col];
                const mb_t *gb = is_torus ? &ws->yt[(ri * 3 + kop->dop->jet_ro[aux]) * N]
                               : ((bi == 0) ? &ws->g0[(ri * 4 + aux) * N]
                               : ((bi == 1) ? &ws->g1[(ri * 2 + aux) * N] : &ws->g2[ri * N]));
                for (int i = 0; i < N; i++)
                    mb_mul(&ws->P_buf[col * N + i], &gb[i], &Va_mat[col * N + i]);
            }

            mb_set_si(&sub_tot, 0);
            for (int ar = 0; ar < n_act; ar++) {
                int p0 = pk->row_off[ar], p1 = pk->row_off[ar + 1];
                if (p0 == p1) continue;
                for (int i = 0; i < N; i++) {
                    mb_set_si(&ws->t1, 0);
                    for (int p = p0; p < p1; p++) {
                        int k = pk->row_cols[p];
                        mb_fma(&ws->t1, &ws->Ca_buf[ar * nc + k], &ws->P_buf[k * N + i]);
                    }
                    mb_fma(&sub_tot, &ws->t1, &ws->t1);
                }
            }
            mb_fma(&tot, &ws->f_deg[bi], &sub_tot);
        }
    }
    mb_up_point(out, &tot);
    mb_clear(&tot); mb_clear(&sub_tot);
}

#endif /* G2_STEP07_ENERGY_FORMS_MPFR_H */
