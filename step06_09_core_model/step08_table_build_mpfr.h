#ifndef G2_STEP08_TABLE_BUILD_MPFR_H
#define G2_STEP08_TABLE_BUILD_MPFR_H

/*
 * Step 8 Clean-Room Growth & Late Supersolution Table Builder (a = 1):
 * Builds and certifies the complete stage table s8_table_t across all 141 R cells
 * and all 23 time stages t in [0.005, 12.5] using:
 *  - s8_linprog_min_ub (self-contained C11 Dual Simplex candidate generator),
 *  - Exact GMP mpz_t Bernstein positivity provers (s8_cert_growth, s8_cert_step, s8_cert_ge),
 *  - 192-bit outward-rounded MPFR ball certification (zero scipy, zero 3.935/787 receipt).
 */

#include "step08_growth_lp_mpfr.h"

static inline int s8_mb_ge_strict0(const mb_t *a, const mb_t *b) {
    mb_t d; mb_init(&d); mb_sub(&d, a, b);
    iv_t iv; iv_init(&iv); mb_to_iv(&iv, &d);
    int ok = (mpfr_sgn(iv.lo) >= 0);
    iv_clear(&iv); mb_clear(&d);
    return ok;
}

static inline double s8_ratioB_flt(int k, int c, double u) {
    double v = 1.0 / (1.0 + (double)(c * c) * u);
    return (1.0 - u * u) * (4.0 * k * (k + 1) * u * v * v - 2.0 * k * u * v)
           - 6.0 * k * u * v - 2.0 * k * u * u * u * v;
}

static inline double s8_ratioP_flt(double kap, double q, double y) {
    double S = kap + q * y, y2 = y * y, y4 = y2 * y2;
    return (1.0 - y4) * (S * S + q * y2) - (3.0 * y + y4 * y) * S;
}

static inline void s8_data_at_stage_mpfr(const s8_table_t *T, int k, mb_t *d_out) {
    for (int i = 0; i < T->nR; i++) {
        int have = 0;
        if (T->has_D[k][i]) { mb_set(&d_out[i], &T->D_val[k][i]); have = 1; }
        if (k > 0 && k <= T->n_growth_stages && T->has_growth[k - 1]) {
            const mb_t *prev = &T->n_sub[k - 1][T->NS[k - 1] - 1][i];
            if (!have) { mb_set(&d_out[i], prev); have = 1; }
            else mb_min(&d_out[i], &d_out[i], prev);
        }
        iv_require(have, "s8_data_at_stage_mpfr missing cell bound");
    }
    for (int i = T->nR - 2; i >= 0; i--) {
        mb_max(&d_out[i], &d_out[i], &d_out[i + 1]);
        mb_up_point(&d_out[i], &d_out[i]);
    }
}

static inline void s8_build_growth_and_late_table(s8_table_t *T, const s8_mom_t *M) {
    s8_table_init(T);
    s8_lp_grid_t *G = (s8_lp_grid_t *)calloc(1, sizeof(*G));
    iv_require(G != NULL, "calloc s8_lp_grid_t");
    s8_lp_grid_build(G, T);

    /* 1. Growth library LIB: M_tau(q) <= 1 + e^{lam tau} g(R) */
    static const long LAM_P[10] = {12, 13, 3, 4, 5, 7, 10, 16, 30, 70};
    static const long LAM_Q[10] = { 5,  5, 1, 1, 1, 1,  1,  1,  1,  1};
    static const double RT_LIST[8] = {1.0, 1.3, 1.6, 2.0, 2.6, 3.5, 5.0, 8.0};
    T->n_lib = 0;
    for (int il = 0; il < 10; il++) {
        double lam_d = (double)LAM_P[il] / (double)LAM_Q[il];
        for (int ir = 0; ir < 8; ir++) {
            int64_t bc[31];
            if (s8_lp_lib_cand(G, lam_d, RT_LIST[ir], bc) &&
                s8_cert_growth(LAM_P[il], LAM_Q[il], bc, S8_DEN)) {
                iv_require(T->n_lib < S8_MAX_LIB, "S8_MAX_LIB overflow");
                T->lib_lam_p[T->n_lib] = LAM_P[il];
                T->lib_lam_q[T->n_lib] = LAM_Q[il];
                memcpy(T->lib_b[T->n_lib], bc, sizeof(bc));
                T->n_lib++;
            }
        }
    }
    iv_require(T->n_lib >= 25, "growth library too small");

    /* 2. Precompute time-independent per-cell cache once, then run 19 Bernstein growth stages */
    const int nR = T->nR;
    s8_cell_cache_t *CC = (s8_cell_cache_t *)calloc((size_t)nR, sizeof(*CC));
    iv_require(CC != NULL, "calloc s8_cell_cache_t");
    for (int i = 0; i < nR; i++) s8_cell_cache_init(&CC[i], M, T, i);

    int64_t b_old[31] = {0};
    int have_bold = 0;
    double carried[S8_MAX_NR] = {0.0};
    mb_t t1, t2, gv, exp_16t, exp_lam[S8_MAX_LIB];
    mb_init(&t1); mb_init(&t2); mb_init(&gv); mb_init(&exp_16t);
    for (int il = 0; il < T->n_lib; il++) mb_init(&exp_lam[il]);

    for (int k = 0; k <= T->n_growth_stages; k++) {
        mb_set_si(&t1, 16); mb_mul(&t1, &t1, &T->t_ball[k]); mb_exp(&exp_16t, &t1);
        mb_up_point(&exp_16t, &exp_16t);
        for (int il = 0; il < T->n_lib; il++) {
            mb_set_frac_si(&t1, T->lib_lam_p[il], T->lib_lam_q[il]);
            mb_mul(&t1, &t1, &T->t_ball[k]);
            mb_exp(&exp_lam[il], &t1);
        }
        for (int i = 0; i < nR; i++) {
            if (s8_direct_cell_cached(M, T, &CC[i], exp_lam, &exp_16t, i, &T->t_ball[k],
                                      &T->I_val[k][i], &T->J_val[k][i])) {
                T->has_IJ[k][i] = 1;
                mb_div(&t1, &M->c7, &T->t_ball[k]);
                mb_mul(&t2, &T->R_ball[i], &T->R_ball[i]);
                mb_mul(&gv, &t2, &t2); mb_mul(&gv, &gv, &t2);
                mb_div(&t2, &M->q2, &gv);
                mb_add(&t1, &t1, &t2);
                mb_add(&T->D_val[k][i], &t1, &T->I_val[k][i]);
                mb_up_point(&T->D_val[k][i], &T->D_val[k][i]);
                T->has_D[k][i] = 1;
            }
        }
        if (k == T->n_growth_stages) break;

        double fl_D[S8_MAX_NR], data[S8_MAX_NR];
        for (int i = 0; i < nR; i++)
            fl_D[i] = T->has_D[k][i] ? mpfr_get_d(T->D_val[k][i].mid, MPFR_RNDU) : 1e300;

        int ix = 0;
        if (k == 0) {
            for (int i = 0; i < nR; i++) data[i] = fl_D[i];
        } else {
            ix = nR;
            while (ix > 0 && fl_D[ix - 1] < carried[ix - 1]) ix--;
            for (int i = 0; i < nR; i++) data[i] = (i < ix) ? carried[i] : fl_D[i];
        }
        for (int i = nR - 2; i >= 0; i--) if (data[i + 1] > data[i]) data[i] = data[i + 1];

        int64_t b0[31];
        if (ix < nR) {
            static const double TIES[4] = {1e-4, 1e-3, 5e-3, 2e-2};
            int ok_st = 0;
            for (int it = 0; it < 4; it++) {
                if (!s8_lp_start_cand(G, data, ix, have_bold ? b_old : NULL, TIES[it], b0)) continue;
                if (!s8_mono_ok(b0)) continue;
                int cells_ok = 1;
                for (int i = ix; i < nR - 1; i++) {
                    if (!T->has_D[k][i]) { cells_ok = 0; break; }
                    s8_bern_val_mpfr(&gv, b0, &T->R_ball[i + 1]);
                    if (!s8_mb_ge_strict0(&gv, &T->D_val[k][i])) { cells_ok = 0; break; }
                }
                if (!cells_ok || !T->has_D[k][nR - 1]) continue;
                mb_set_frac_si(&gv, (long)b0[0], (long)S8_DEN);
                if (!s8_mb_ge_strict0(&gv, &T->D_val[k][nR - 1])) continue;
                if (ix > 0) {
                    long yp = 1000000L, yq = T->R_milli[ix] * T->R_milli[ix];
                    long gd = s8_gcd_long(yp, yq);
                    if (!s8_cert_ge(b0, b_old, yp / gd, yq / gd)) continue;
                }
                ok_st = 1;
                break;
            }
            if (!ok_st) {
                iv_require(have_bold, "growth stage 0 start failed");
                memcpy(b0, b_old, sizeof(b0));
            }
        } else {
            memcpy(b0, b_old, sizeof(b0));
        }

        long dt_mic = T->t_micro[k + 1] - T->t_micro[k];
        int NS = (int)((dt_mic + 39999L) / 40000L);
        if (NS < 3) NS = 3;
        iv_require(NS < S8_MAX_NS, "NS >= S8_MAX_NS");
        long de_num = dt_mic, de_den = 1000000L * (long)NS;
        long gd = s8_gcd_long(de_num, de_den);
        long de_p = de_num / gd, de_q = de_den / gd;
        double de_d = (double)de_p / (double)de_q;

        double wt[S8_MAX_NR];
        for (int i = 0; i < nR; i++) {
            s8_bern_val_mpfr(&gv, b0, &T->R_ball[i]);
            double vb = mpfr_get_d(gv.mid, MPFR_RNDU);
            double m_v = (data[i] < vb) ? data[i] : vb;
            wt[i] = 1.0 / (m_v > 1e-12 ? m_v : 1e-12);
        }

        int64_t bs[S8_MAX_NS + 1][31];
        memcpy(bs[0], b0, sizeof(b0));
        for (int s = 0; s < NS; s++) {
            static const double MGS[5] = {4e-4, 2e-3, 8e-3, 3e-2, 1e-1};
            int ok_sp = 0;
            for (int im = 0; im < 5; im++) {
                if (!s8_lp_step_cand(G, bs[s], de_d, wt, MGS[im], bs[s + 1])) continue;
                if (s8_mono_ok(bs[s + 1]) && s8_cert_step(bs[s], bs[s + 1], de_p, de_q)) {
                    ok_sp = 1; break;
                }
            }
            iv_require(ok_sp, "s8_cert_step failed");
        }

        mb_t vals[S8_MAX_NS + 1][S8_MAX_NR];
        for (int s = 0; s <= NS; s++) {
            for (int i = 0; i < nR; i++) {
                mb_init(&vals[s][i]);
                s8_bern_val_mpfr(&vals[s][i], bs[s], &T->R_ball[i]);
            }
        }
        for (int s = 0; s < NS; s++) {
            for (int i = 0; i < nR; i++) {
                mb_max(&T->n_sub[k][s][i], &vals[s][i], &vals[s + 1][i]);
                mb_up_point(&T->n_sub[k][s][i], &T->n_sub[k][s][i]);
            }
        }
        for (int i = 0; i < nR; i++) carried[i] = mpfr_get_d(vals[NS][i].mid, MPFR_RNDU) * (1.0 + 1e-12);
        for (int s = 0; s <= NS; s++)
            for (int i = 0; i < nR; i++) mb_clear(&vals[s][i]);

        T->has_growth[k] = 1;
        T->NS[k] = NS;
        memcpy(b_old, bs[NS], sizeof(b_old));
        have_bold = 1;
    }

    for (int i = 0; i < nR; i++) s8_cell_cache_clear(&CC[i], T->n_lib);
    free(CC);
    for (int il = 0; il < T->n_lib; il++) mb_clear(&exp_lam[il]);
    mb_clear(&exp_16t);

    /* 3. Late supersolution basis & certified MPFR bounds for t_j >= 0.15 */
    s8_lfun_t cand_fn[80], FN[80];
    int n_cand = 0;
    static const int CS[6] = {3, 5, 8, 12, 18, 26};
    static const int KS[9] = {1, 2, 3, 4, 6, 8, 12, 16, 24};
    for (int ic = 0; ic < 6; ic++) {
        for (int ik = 0; ik < 9; ik++) {
            double mx = 0.0;
            for (int q = 0; q <= 4000; q++) {
                double u = (1.0 / 16.0) * (double)q / 4000.0;
                double v = s8_ratioB_flt(KS[ik], CS[ic], u) + 16.0 * u * u * u;
                if (v > mx) mx = v;
            }
            s8_lfun_t *f = &cand_fn[n_cand++];
            memset(f, 0, sizeof(*f));
            f->type = 1; f->k = KS[ik]; f->c = CS[ic];
            f->rate_u = lrint((mx + 0.0015) * 100000.0);
            mb_init(&f->rate_b); mb_set_frac_si(&f->rate_b, f->rate_u, 100000L);
        }
    }
    {
        s8_lfun_t *f = &cand_fn[n_cand++];
        memset(f, 0, sizeof(*f));
        f->type = 0; f->rate_u = 450L;
        mb_init(&f->rate_b); mb_set_frac_si(&f->rate_b, f->rate_u, 100000L);
    }
    static const long KAPS_M[9] = {1450, 1550, 1700, 2000, 2500, 3200, 4200, 6000, 9000};
    static const long QS_M[3] = {1500, 1750, 2000};
    for (int ik = 0; ik < 9; ik++) {
        int nq = (KAPS_M[ik] < 3000) ? 3 : 1;
        for (int iq = 0; iq < nq; iq++) {
            double kap = (double)KAPS_M[ik] / 1000.0, qv = (double)QS_M[iq] / 1000.0, mx = -1e300;
            for (int m = 0; m <= 4000; m++) {
                double y = (double)m / 4000.0;
                double v = s8_ratioP_flt(kap, qv, y) + 16.0 * pow(y, 6);
                if (v > mx) mx = v;
            }
            s8_lfun_t *f = &cand_fn[n_cand++];
            memset(f, 0, sizeof(*f));
            f->type = 2; f->kap_m = KAPS_M[ik]; f->q_m = QS_M[iq];
            f->rate_u = 10L * lrint((mx + 0.12) * 10000.0);
            mb_init(&f->rate_b); mb_set_frac_si(&f->rate_b, f->rate_u, 100000L);
        }
    }

    int ok_fn[80];
    long lmin_psi = 1000000000L;
    for (int f = 0; f < n_cand; f++) {
        ok_fn[f] = s8_check_lfun_mpfr(&cand_fn[f]);
        if (ok_fn[f] && cand_fn[f].type == 2 && cand_fn[f].rate_u < lmin_psi)
            lmin_psi = cand_fn[f].rate_u;
    }
    int nF = 0;
    for (int f = 0; f < n_cand; f++) {
        if (ok_fn[f] && (cand_fn[f].type == 2 || cand_fn[f].rate_u <= lmin_psi)) {
            FN[nF] = cand_fn[f];
            mb_init(&FN[nF].rate_b);
            mb_set(&FN[nF].rate_b, &cand_fn[f].rate_b);
            nF++;
        }
    }
    for (int f = 0; f < n_cand; f++) mb_clear(&cand_fn[f].rate_b);
    iv_require(nF >= 40 && nF <= 80, "late basis nF out of range");

    /* Precompute 192-bit MPFR VAL[nR][nF] and 240-box lower bounds GL[240][nF] on [1, 4] */
    const int NB = 240;
    mb_t (*VAL)[80] = (mb_t (*)[80])calloc((size_t)nR, sizeof(*VAL));
    mb_t (*GL)[80]  = (mb_t (*)[80])calloc((size_t)NB, sizeof(*GL));
    double (*VALf)[80] = (double (*)[80])calloc((size_t)nR, sizeof(*VALf));
    double (*GLf)[80]  = (double (*)[80])calloc((size_t)NB, sizeof(*GLf));
    double RT[80];
    iv_require(VAL && GL && VALf && GLf, "calloc late tables");
    for (int f = 0; f < nF; f++) RT[f] = (double)FN[f].rate_u / 100000.0;
    for (int i = 0; i < nR; i++) {
        for (int f = 0; f < nF; f++) {
            mb_init(&VAL[i][f]);
            s8_lfun_val_mpfr(&VAL[i][f], &FN[f], &T->R_ball[i]);
            VALf[i][f] = mpfr_get_d(VAL[i][f].mid, MPFR_RNDN);
        }
    }

    mb_t one_b, sxtn_b, c005_b, ba, bb_bx, Rbx, Ubx;
    mb_init(&one_b); mb_init(&sxtn_b); mb_init(&c005_b);
    mb_init(&ba); mb_init(&bb_bx); mb_init(&Rbx); mb_init(&Ubx);
    mb_set_si(&one_b, 1); mb_set_si(&sxtn_b, 16); mb_set_frac_si(&c005_b, 1, 20);
    for (int bx = 0; bx < NB; bx++) {
        mb_set_frac_si(&ba, NB + 3 * bx, NB);
        mb_set_frac_si(&bb_bx, NB + 3 * (bx + 1), NB);
        iv_t riv; iv_init(&riv);
        mb_to_iv(&riv, &ba);
        iv_t biv; iv_init(&biv); mb_to_iv(&biv, &bb_bx);
        mpfr_set(riv.hi, biv.hi, MPFR_RNDU);
        mb_from_iv(&Rbx, &riv);
        mb_mul(&t1, &Rbx, &Rbx); mb_div(&Ubx, &one_b, &t1);
        for (int f = 0; f < nF; f++) {
            mb_init(&GL[bx][f]);
            if (FN[f].type == 2) {
                s8_lfun_val_mpfr(&t1, &FN[f], &bb_bx);
                mb_mul(&t1, &c005_b, &t1);
                s8_mb_lo_point(&GL[bx][f], &t1);
            } else {
                mb_mul(&t2, &Ubx, &Ubx); mb_mul(&t2, &t2, &Ubx); mb_mul(&t2, &t2, &sxtn_b);
                if (FN[f].type == 1) {
                    s8_ratioB_mpfr(&t1, FN[f].k, FN[f].c, &Ubx);
                    mb_sub(&gv, &FN[f].rate_b, &t1); mb_sub(&gv, &gv, &t2);
                } else {
                    mb_sub(&gv, &FN[f].rate_b, &t2);
                }
                iv_t giv, fiv; iv_init(&giv); iv_init(&fiv);
                mb_to_iv(&giv, &gv);
                if (mpfr_sgn(giv.lo) >= 0) {
                    mb_set_si(&GL[bx][f], 0);
                } else {
                    s8_lfun_val_mpfr(&t1, &FN[f], &ba);
                    mb_to_iv(&fiv, &t1);
                    mpfr_mul(GL[bx][f].mid, giv.lo, fiv.hi, MPFR_RNDD);
                    mpfr_set_si(GL[bx][f].rad, 0, MPFR_RNDU);
                }
                iv_clear(&giv); iv_clear(&fiv);
            }
            GLf[bx][f] = mpfr_get_d(GL[bx][f].mid, MPFR_RNDD);
        }
        iv_clear(&riv); iv_clear(&biv);
    }
    mb_clear(&one_b); mb_clear(&sxtn_b); mb_clear(&c005_b);
    mb_clear(&ba); mb_clear(&bb_bx); mb_clear(&Rbx); mb_clear(&Ubx);

    /* Precompute certified data_b[k][i] for k in K0 (t_k >= 0.1) */
    int K0[24], nK0 = 0;
    mb_t data_b[24][S8_MAX_NR];
    double data_f[24][S8_MAX_NR];
    for (int k = 0; k <= T->n_growth_stages; k++) {
        if (T->t_micro[k] >= 100000L) {
            K0[nK0++] = k;
            for (int i = 0; i < nR; i++) mb_init(&data_b[k][i]);
            s8_data_at_stage_mpfr(T, k, data_b[k]);
            for (int i = 0; i < nR; i++) data_f[k][i] = mpfr_get_d(data_b[k][i].mid, MPFR_RNDU);
        }
    }

    static const double TG_R[10] = {3.0, 5.0, 6.5, 8.0, 10.0, 12.5, 16.0, 20.0, 25.0, 29.0};
    int tg_idx[10];
    for (int t = 0; t < 10; t++) {
        int best_i = 0; double best_d = 1e300;
        for (int i = 0; i < nR; i++) {
            if (T->R_milli[i] < 2900L) continue;
            double d = fabs(G->Rg[i] - TG_R[t]);
            if (d < best_d) { best_d = d; best_i = i; }
        }
        tg_idx[t] = best_i;
    }

    typedef struct { double obj; int k; double x[80]; } s8_late_cand_t;
    double *A_lt = (double *)calloc((size_t)((nR + NB) * nF), sizeof(double));
    double *b_lt = (double *)calloc((size_t)(nR + NB), sizeof(double));
    iv_require(A_lt && b_lt, "calloc late LP");

    for (int j = 0; j < T->n_stages; j++) {
        if (T->t_micro[j] < 150000L) continue;
        for (int itg = 0; itg < 10; itg++) {
            int i_tg = tg_idx[itg];
            s8_late_cand_t cands[24];
            int nc_lt = 0;
            for (int ik = 0; ik < nK0; ik++) {
                int k = K0[ik];
                if (k > j) continue;
                double tau_d = (double)(T->t_micro[j + 1] - T->t_micro[k]) / 1000000.0;
                const double *d = data_f[k];
                double min_d = d[0];
                for (int i = 1; i < nR; i++) if (d[i] < min_d) min_d = d[i];

                int zero_v[80];
                double ob[80], cs[80], c_lp[80], u_lp[80];
                for (int f = 0; f < nF; f++) {
                    zero_v[f] = (RT[f] * tau_d > 60.0) ? 1 : 0;
                    double ex = (RT[f] * tau_d < 60.0) ? (RT[f] * tau_d) : 60.0;
                    ob[f] = VALf[i_tg][f] * exp(ex);
                    double mx_col = 1e-290;
                    for (int i = 0; i < nR; i++) {
                        double a_if = (i + 1 < nR) ? VALf[i + 1][f] : (FN[f].type == 0 ? 1.0 : 0.0);
                        double r = a_if / d[i];
                        if (r > mx_col) mx_col = r;
                    }
                    double c1 = 1.0 / mx_col, c2 = min_d / (ob[f] > 1e-290 ? ob[f] : 1e-290);
                    cs[f] = (c1 < c2) ? c1 : c2;
                    c_lp[f] = (ob[f] * cs[f]) / min_d;
                }
                for (int i = 0; i < nR; i++) {
                    for (int f = 0; f < nF; f++) {
                        double a_if = (i + 1 < nR) ? VALf[i + 1][f] : (FN[f].type == 0 ? 1.0 : 0.0);
                        A_lt[i * nF + f] = -(a_if * cs[f]) / d[i];
                    }
                    b_lt[i] = -(1.0 + 1e-6);
                }
                for (int bx = 0; bx < NB; bx++) {
                    double mx_r = 1e-300;
                    for (int f = 0; f < nF; f++) {
                        double g2 = (GLf[bx][f] < 0.0 ? 1.5 * GLf[bx][f] : GLf[bx][f]) * cs[f];
                        A_lt[(nR + bx) * nF + f] = g2;
                        if (fabs(g2) > mx_r) mx_r = fabs(g2);
                    }
                    for (int f = 0; f < nF; f++) A_lt[(nR + bx) * nF + f] = -A_lt[(nR + bx) * nF + f] / mx_r;
                    b_lt[nR + bx] = 0.0;
                }
                if (!s8_linprog_min_ub(nF, nR + NB, c_lp, A_lt, b_lt, zero_v, u_lp)) continue;

                double x_v[80], mx_rat = 1.0;
                for (int f = 0; f < nF; f++) x_v[f] = zero_v[f] ? 0.0 : (u_lp[f] * cs[f]);
                for (int i = 0; i < nR; i++) {
                    double ax = 0.0;
                    for (int f = 0; f < nF; f++) {
                        double a_if = (i + 1 < nR) ? VALf[i + 1][f] : (FN[f].type == 0 ? 1.0 : 0.0);
                        ax += a_if * x_v[f];
                    }
                    double rat = d[i] / (ax > 1e-290 ? ax : 1e-290);
                    if (rat > mx_rat) mx_rat = rat;
                }
                double o_val = 0.0;
                for (int f = 0; f < nF; f++) {
                    x_v[f] *= mx_rat * (1.0 + 1e-7);
                    o_val += ob[f] * x_v[f];
                }
                cands[nc_lt].obj = o_val;
                cands[nc_lt].k = k;
                memcpy(cands[nc_lt].x, x_v, (size_t)nF * sizeof(double));
                nc_lt++;
            }

            /* Sort candidates by objective value ascending and pick first 100% MPFR-certified one */
            for (int a = 0; a < nc_lt; a++)
                for (int b = a + 1; b < nc_lt; b++)
                    if (cands[b].obj < cands[a].obj) {
                        s8_late_cand_t sw = cands[a]; cands[a] = cands[b]; cands[b] = sw;
                    }

            for (int ic = 0; ic < nc_lt; ic++) {
                int k = cands[ic].k;
                const double *xv = cands[ic].x;
                mb_t X[80];
                int ok_c = 1;
                for (int f = 0; f < nF; f++) {
                    mb_init(&X[f]);
                    if (!(xv[f] >= 0.0 && isfinite(xv[f]))) { ok_c = 0; mb_set_si(&X[f], 0); }
                    else mb_set_d_exact(&X[f], xv[f]);
                }
                for (int i = 0; i < nR && ok_c; i++) {
                    mb_set_si(&gv, 0);
                    if (i + 1 < nR) {
                        for (int f = 0; f < nF; f++) if (xv[f] > 0.0) mb_fma(&gv, &X[f], &VAL[i + 1][f]);
                    } else {
                        for (int f = 0; f < nF; f++) if (FN[f].type == 0 && xv[f] > 0.0) mb_add(&gv, &gv, &X[f]);
                    }
                    if (!s8_mb_ge_strict0(&gv, &data_b[k][i])) ok_c = 0;
                }
                mb_t z_zero; mb_init(&z_zero); mb_set_si(&z_zero, 0);
                for (int bx = 0; bx < NB && ok_c; bx++) {
                    mb_set_si(&gv, 0);
                    for (int f = 0; f < nF; f++) if (xv[f] > 0.0) mb_fma(&gv, &X[f], &GL[bx][f]);
                    if (!s8_mb_ge_strict0(&gv, &z_zero)) ok_c = 0;
                }
                mb_clear(&z_zero);

                if (ok_c) {
                    mb_t tau_b, E_f[80];
                    mb_init(&tau_b);
                    mb_sub(&tau_b, &T->t_ball[j + 1], &T->t_ball[k]);
                    for (int f = 0; f < nF; f++) {
                        mb_init(&E_f[f]);
                        if (xv[f] > 0.0) {
                            mb_mul(&t1, &FN[f].rate_b, &tau_b);
                            mb_exp(&t1, &t1);
                            mb_mul(&E_f[f], &X[f], &t1);
                        } else mb_set_si(&E_f[f], 0);
                    }
                    for (int m = 0; m < nR; m++) {
                        if (T->R_milli[m] < 2900L) continue;
                        mb_set_si(&gv, 0);
                        for (int f = 0; f < nF; f++) if (xv[f] > 0.0) mb_fma(&gv, &E_f[f], &VAL[m][f]);
                        mb_up_point(&gv, &gv);
                        if (!T->has_late[j][m]) { mb_set(&T->n_late[j][m], &gv); T->has_late[j][m] = 1; }
                        else mb_min(&T->n_late[j][m], &T->n_late[j][m], &gv);
                    }
                    for (int f = 0; f < nF; f++) mb_clear(&E_f[f]);
                    mb_clear(&tau_b);
                    for (int f = 0; f < nF; f++) mb_clear(&X[f]);
                    break;
                }
                for (int f = 0; f < nF; f++) mb_clear(&X[f]);
            }
        }
    }

    free(A_lt); free(b_lt);
    for (int ik = 0; ik < nK0; ik++) {
        int k = K0[ik];
        for (int i = 0; i < nR; i++) mb_clear(&data_b[k][i]);
    }
    for (int i = 0; i < nR; i++) for (int f = 0; f < nF; f++) mb_clear(&VAL[i][f]);
    for (int bx = 0; bx < NB; bx++) for (int f = 0; f < nF; f++) mb_clear(&GL[bx][f]);
    for (int f = 0; f < nF; f++) mb_clear(&FN[f].rate_b);
    free(VAL); free(GL); free(VALf); free(GLf);
    mb_clear(&t1); mb_clear(&t2); mb_clear(&gv);
    free(G);
}

#endif /* G2_STEP08_TABLE_BUILD_MPFR_H */
