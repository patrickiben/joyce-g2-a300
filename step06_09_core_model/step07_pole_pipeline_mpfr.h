#ifndef G2_STEP07_POLE_PIPELINE_MPFR_H
#define G2_STEP07_POLE_PIPELINE_MPFR_H

/*
 * Step 7 Streaming Single-Panel Pole-and-Kind Certifier (ROW-COLUMNS + ROW-ENERGIES).
 * Certifies one (pole q, kind) row on EH_1 x (R / 150 Z)^3 truncated to R <= 180
 * in 100% outward-rounded 192-bit MPFR ball arithmetic with < 16 MB RAM per thread
 * and zero .npz / archived receipt files.
 */

#include "step07_col_mt_mpfr.h"
#include "step07_energy_eval_mpfr.h"

#define S7_MAX_BLOCKS 3600
#define S7_MAX_PANELS 16

typedef struct {
    mb_t energy;
    mb_t col_columns;
    mb_t col_spin;
    mb_t col_time_rule;
    mb_t col_distance;
    mb_t col_late;
    mb_t col_total;
    mb_t row_total; /* energy + col_total */
    mb_t sp_exact;
    mb_t Rp_ball;
    int lcut_hist[S7_MAX_PANELS];
    int n_panels_used;
} s7_pole_kind_res_t;

static inline void s7_pole_kind_res_init(s7_pole_kind_res_t *r) {
    memset(r, 0, sizeof(*r));
    mb_init(&r->energy); mb_init(&r->col_columns); mb_init(&r->col_spin);
    mb_init(&r->col_time_rule); mb_init(&r->col_distance); mb_init(&r->col_late);
    mb_init(&r->col_total); mb_init(&r->row_total);
    mb_init(&r->sp_exact); mb_init(&r->Rp_ball);
}

static inline void s7_pole_kind_res_clear(s7_pole_kind_res_t *r) {
    mb_clear(&r->energy); mb_clear(&r->col_columns); mb_clear(&r->col_spin);
    mb_clear(&r->col_time_rule); mb_clear(&r->col_distance); mb_clear(&r->col_late);
    mb_clear(&r->col_total); mb_clear(&r->row_total);
    mb_clear(&r->sp_exact); mb_clear(&r->Rp_ball);
}

/* Max component sum: pi^2 * max_{c in 0..ncomp-1} sum_{b: sel(b)} (2*l_b + 1) * sum_{k: comp==c} X[b][k]^2 */
static inline void s7_comp_max_sq(mb_t *out, int kind, int nb, const s7_bkey_t *blist,
                                  const int *sel, mb_t (*X)[3], const mb_t *pi2) {
    int ncomp = s7_kind_ncomp(kind), nc = s7_kind_nc(kind);
    mb_t best, acc, w_b, t1;
    mb_init(&best); mb_init(&acc); mb_init(&w_b); mb_init(&t1);
    mb_set_si(&best, 0);
    for (int c = 0; c < ncomp; c++) {
        mb_set_si(&acc, 0);
        for (int b = 0; b < nb; b++) {
            if (!sel[b]) continue;
            mb_set_si(&w_b, 2L * blist[b].l + 1L);
            for (int k = 0; k < nc; k++) {
                if (s7_comp_idx(kind, blist[b].ib, k) == c) {
                    mb_mul(&t1, &X[b][k], &X[b][k]);
                    mb_fma(&acc, &w_b, &t1);
                }
            }
        }
        mb_max(&best, &best, &acc);
    }
    mb_mul(out, &best, pi2);
    mb_up_point(out, out);
    mb_clear(&best); mb_clear(&acc); mb_clear(&w_b); mb_clear(&t1);
}

static inline void s7_certify_pole_kind_mpfr(s7_pole_kind_res_t *res,
                                             const s7_tables_t *tb,
                                             const s7_en_kind_op_t *kop,
                                             long q_num, long q_den, int kind,
                                             long tc_num, long tc_den, int NP, int js,
                                             int n_threads) {
    iv_require(kop->kind == kind, "kop->kind mismatch");
    const int nc = s7_kind_nc(kind), ncomp = s7_kind_ncomp(kind);
    mb_t pi_b, pi2, sq_pi, c_d1, one_b, two_b, three_b, four_b, e_b, SM, V4U, tc_b, t1, t2, t3;
    mb_init(&pi_b); mb_init(&pi2); mb_init(&sq_pi); mb_init(&c_d1);
    mb_init(&one_b); mb_init(&two_b); mb_init(&three_b); mb_init(&four_b); mb_init(&e_b);
    mb_init(&SM); mb_init(&V4U); mb_init(&tc_b); mb_init(&t1); mb_init(&t2); mb_init(&t3);

    mb_pi(&pi_b); mb_mul(&pi2, &pi_b, &pi_b); mb_sqrt(&sq_pi, &pi_b);
    mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&three_b, 3); mb_set_si(&four_b, 4);
    mb_div(&c_d1, &four_b, &sq_pi); /* exact 4 / sqrt(pi) = 2.256758334... */
    mb_exp(&e_b, &one_b);
    mb_set_si(&t1, S7_SMAX2_BOLT); mb_sqrt(&SM, &t1);
    mb_set_si(&t1, (S7_RMAX_BOLT * S7_RMAX_BOLT * S7_RMAX_BOLT * S7_RMAX_BOLT) / 4L);
    mb_mul(&V4U, &pi2, &t1);
    mb_set_frac_si(&tc_b, tc_num, tc_den);

    double q_d = (double)q_num / (double)q_den;
    double sp_d = sqrt(q_d * q_d - 1.0);
    mb_set_d_exact(&res->sp_exact, sp_d);
    mb_mul(&t1, &res->sp_exact, &res->sp_exact); mb_add(&t1, &t1, &one_b);
    mb_sqrt(&res->Rp_ball, &t1);

    /* Monotone norm tracker BEST[(l, M, ib)][k] across panels j = js .. NP - 1 */
    s7_bkey_t *best_keys = (s7_bkey_t *)calloc(S7_MAX_BLOCKS, sizeof(s7_bkey_t));
    mb_t (*best_vals)[3] = (mb_t (*)[3])calloc(S7_MAX_BLOCKS, sizeof(*best_vals));
    unsigned char (*best_has)[3] = (unsigned char (*)[3])calloc(S7_MAX_BLOCKS, sizeof(*best_has));
    iv_require(best_keys && best_vals && best_has, "calloc best");
    int n_best = 0;

    /* Per-panel saved norms[j][9], t_nodes[j][8], v4[j] for time_rule & late assembly */
    mb_t pan_norms[S7_MAX_PANELS][9], pan_times[S7_MAX_PANELS][8], pan_v4[S7_MAX_PANELS];
    mb_t pan_t0[S7_MAX_PANELS], last_late_q0;
    mb_init(&last_late_q0);
    for (int j = 0; j < NP; j++) {
        mb_init(&pan_v4[j]); mb_init(&pan_t0[j]);
        for (int i = 0; i < 9; i++) mb_init(&pan_norms[j][i]);
        for (int i = 0; i < 8; i++) mb_init(&pan_times[j][i]);
    }

    mb_set_si(&res->energy, 0);
    mb_set_si(&res->col_columns, 0);
    mb_set_si(&res->col_spin, 0);
    mb_set_si(&res->col_time_rule, 0);
    mb_set_si(&res->col_distance, 0);
    res->n_panels_used = 0;

    /* Index i8 = max{i in 0..7 : sup(tau[i]) <= 2 * inf(tau[0])} for scalar kernel k_T */
    int i8_idx = 0;
    {
        iv_t t0_iv, ti_iv; iv_init(&t0_iv); iv_init(&ti_iv);
        mb_to_iv(&t0_iv, &tb->ct.tau[0]);
        mpfr_t two_t0_lo; mpfr_init2(two_t0_lo, IV_PREC);
        mpfr_mul_2ui(two_t0_lo, t0_iv.lo, 1, MPFR_RNDD);
        for (int i = 0; i < 8; i++) {
            mb_to_iv(&ti_iv, &tb->ct.tau[i]);
            if (mpfr_lessequal_p(ti_iv.hi, two_t0_lo)) i8_idx = i;
        }
        mpfr_clear(two_t0_lo); iv_clear(&t0_iv); iv_clear(&ti_iv);
    }

    for (int j = js; j < NP; j++) {
        /* t0 = tc * 4^j, t1_p = 4 * t0 */
        mb_set(&pan_t0[j], &tc_b);
        for (int p = 0; p < j; p++) mb_mul(&pan_t0[j], &pan_t0[j], &four_b);
        const mb_t *t0 = &pan_t0[j];
        mb_t t1_p, reach_r, lo_s, hi_s, v4, CL, z_zero;
        mb_init(&t1_p); mb_init(&reach_r); mb_init(&lo_s); mb_init(&hi_s);
        mb_init(&v4); mb_init(&CL); mb_init(&z_zero);
        mb_set_si(&z_zero, 0);
        mb_mul(&t1_p, &four_b, t0);
        mb_sqrt(&t1, &t1_p); mb_set_si(&t2, 11); mb_mul(&reach_r, &t2, &t1);
        mb_sub(&t1, &res->sp_exact, &reach_r); mb_max(&lo_s, &z_zero, &t1);
        mb_add(&t1, &res->sp_exact, &reach_r); mb_min(&hi_s, &SM, &t1);
        s7_vol_prim(&t1, &hi_s); s7_vol_prim(&t2, &lo_s); mb_sub(&t1, &t1, &t2);
        mb_mul(&v4, &pi2, &t1); mb_up_point(&v4, &v4);
        mb_set(&pan_v4[j], &v4);

        for (int i = 0; i < 8; i++) mb_mul(&pan_times[j][i], &tb->ct.tau[i], t0);

        /* CL = ln(4) * sqrt(v4) * (1/(0.2*e) + (4/sqrt(pi))/sqrt(0.2*e) + 3) (PROOF.md 5(e)) */
        mb_log(&t1, &four_b);
        mb_sqrt(&t2, &v4); mb_mul(&CL, &t1, &t2);
        mb_set_frac_si(&t1, 1, 5); mb_mul(&t1, &t1, &e_b); /* 0.2 * e */
        mb_div(&t2, &one_b, &t1);
        mb_sqrt(&t3, &t2); mb_fma(&t2, &c_d1, &t3); mb_add(&t2, &t2, &three_b);
        mb_mul(&CL, &CL, &t2);

        /* 1. Certify radial scalar kernel k_T(Rp, Rp), k_{T/2}(Rp, Rp) at T = 1.6 * t0 */
        mb_t T_sp, half_T, t0_Pk, kT, kT2;
        mb_init(&T_sp); mb_init(&half_T); mb_init(&t0_Pk); mb_init(&kT); mb_init(&kT2);
        mb_set_frac_si(&t1, 8, 5); mb_mul(&T_sp, &t1, t0);
        mb_set_frac_si(&t1, 4, 5); mb_mul(&half_T, &t1, t0);
        {
            iv_t tau0_iv; iv_init(&tau0_iv); mb_to_iv(&tau0_iv, &tb->ct.tau[0]);
            double t0_d = mpfr_get_d(t0->mid, MPFR_RNDD);
            double tau0_hi = mpfr_get_d(tau0_iv.hi, MPFR_RNDU);
            double pk_d = ldexp(floor(ldexp(0.4 * t0_d / tau0_hi * (1.0 - 1e-11), 40)), -40);
            mb_set_d_exact(&t0_Pk, pk_d);
            iv_clear(&tau0_iv);

            /* Verify 2 * t0_Pk * tau[0] < T/2 and 2 * t0_Pk * tau[i8] < T strictly */
            mb_mul(&t1, &two_b, &t0_Pk); mb_mul(&t2, &t1, &tb->ct.tau[0]);
            iv_require(mb_gt_strict(&half_T, &t2), "Pk tau[0] > T/4");
            mb_mul(&t2, &t1, &tb->ct.tau[i8_idx]);
            iv_require(mb_gt_strict(&T_sp, &t2), "Pk tau[i8] > T/2");

            s7_mesh_t *Pk = (s7_mesh_t *)calloc(1, sizeof(*Pk));
            iv_require(Pk != NULL, "calloc Pk");
            s7_mesh_init(Pk, tb, &res->sp_exact, &t0_Pk, 1, 0, 0);
            s7_block_t bl0; s7_block_init(&bl0, 0, 0, 0, 0);
            size_t n_u0 = (size_t)S7_NZ * (size_t)(Pk->ne * S7_N);
            size_t n_U0 = (size_t)(Pk->ne * S7_N * 9);
            mcb_t *u0 = (mcb_t *)calloc(n_u0, sizeof(mcb_t));
            mb_t *U0 = (mb_t *)calloc(n_U0, sizeof(mb_t));
            for (size_t q = 0; q < n_u0; q++) mcb_init(&u0[q]);
            for (size_t q = 0; q < n_U0; q++) mb_init(&U0[q]);
            mb_t e0_0[3][9], eL_0[3][9], nrm_0[3][9];
            for (int c = 0; c < 3; c++)
                for (int i = 0; i < 9; i++) { mb_init(&e0_0[c][i]); mb_init(&eL_0[c][i]); mb_init(&nrm_0[c][i]); }

            s7_solve_candidates(Pk, &bl0, 0, 0.0, u0);
            s7_certify_block_cols(Pk, &bl0, u0, 0, NULL, NULL, NULL, NULL, U0, e0_0, eL_0, nrm_0, NULL);
            mb_add(&t1, &nrm_0[0][0], &e0_0[0][0]); mb_mul(&t1, &t1, &t1); mb_mul(&kT2, &pi2, &t1);
            mb_add(&t1, &nrm_0[0][i8_idx], &e0_0[0][i8_idx]); mb_mul(&t1, &t1, &t1); mb_mul(&kT, &pi2, &t1);
            mb_up_point(&kT2, &kT2); mb_up_point(&kT, &kT);

            for (int c = 0; c < 3; c++)
                for (int i = 0; i < 9; i++) { mb_clear(&e0_0[c][i]); mb_clear(&eL_0[c][i]); mb_clear(&nrm_0[c][i]); }
            for (size_t q = 0; q < n_u0; q++) mcb_clear(&u0[q]);
            for (size_t q = 0; q < n_U0; q++) mb_clear(&U0[q]);
            free(u0); free(U0);
            s7_block_clear(&bl0); s7_mesh_clear(Pk); free(Pk);
        }

        /* 2. Choose computed spin cutoff lc so CL * sqrt(S) < 3/100 */
        int lc = (kind == 2) ? 5 : ((kind == 1) ? 3 : 1);
        mb_t S_spin, c003; mb_init(&S_spin); mb_init(&c003); mb_set_frac_si(&c003, 3, 100);
        while (1) {
            iv_require(lc <= 55, "lc exceeded S7_MAX_BLOCKS cap");
            s7_spin_tail_mpfr(&S_spin, kind, lc, &res->Rp_ball, &T_sp, &kT, &kT2);
            mb_sqrt(&t1, &S_spin); mb_mul(&t1, &t1, &CL);
            if (mb_gt_strict(&c003, &t1)) break;
            lc++;
        }

        /* 3. Build panel mesh P and solve + certify all blocks up to lc */
        mb_t c03, c2000; mb_init(&c03); mb_init(&c2000);
        mb_set_frac_si(&c03, 3, 10); mb_set_si(&c2000, 2000);
        int fine = mb_gt_strict(&t0[0], &c03) ? ((kind == 2 && mb_gt_strict(&t0[0], &c2000)) ? 2 : 1) : 0;
        mb_clear(&c03); mb_clear(&c2000);

        s7_mesh_t *P = (s7_mesh_t *)calloc(1, sizeof(*P));
        iv_require(P != NULL, "calloc P");
        s7_mesh_init(P, tb, &res->sp_exact, t0, nc, lc, fine);

        int nst = P->ne;
        for (int e = 0; e < P->ne; e++) {
            if (mb_le_cert(&hi_s, &P->ed[e])) { nst = e; break; }
        }
        if (nst < 1) nst = 1;
        if (nst > P->ne) nst = P->ne;

        s7_bkey_t *blist = (s7_bkey_t *)malloc(S7_MAX_BLOCKS * sizeof(s7_bkey_t));
        iv_require(blist != NULL, "malloc blist");
        int nb = s7_build_blist(kind, lc, blist, S7_MAX_BLOCKS);

        size_t u_blk_stride = (size_t)(nst * nc * S7_N * nc * 8);
        mb_t *US = (mb_t *)calloc((size_t)nb * u_blk_stride, sizeof(mb_t));
        mb_t (*EPS)[3][9] = (mb_t (*)[3][9])calloc((size_t)nb, sizeof(*EPS));
        mb_t (*EPD)[3][9] = (mb_t (*)[3][9])calloc((size_t)nb, sizeof(*EPD));
        mb_t (*NRM)[3][9] = (mb_t (*)[3][9])calloc((size_t)nb, sizeof(*NRM));
        int *MU_all = (int *)calloc((size_t)(nb * nc), sizeof(int));
        int *LIVE_all = (int *)calloc((size_t)(nb * nc), sizeof(int));
        iv_require(US && EPS && EPD && NRM && MU_all && LIVE_all, "calloc panel arrays");
        for (size_t q = 0; q < (size_t)nb * u_blk_stride; q++) mb_init(&US[q]);
        for (int b = 0; b < nb; b++)
            for (int c = 0; c < 3; c++)
                for (int i = 0; i < 9; i++) {
                    mb_init(&EPS[b][c][i]); mb_init(&EPD[b][c][i]); mb_init(&NRM[b][c][i]);
                }

        mb_t P_coeff, h_l2, h_lam, harm_off;
        mb_init(&P_coeff); mb_init(&h_l2); mb_init(&h_lam); mb_init(&harm_off);
        mb_t (*h_val)[S7_N] = NULL;
        if (kind == 2) {
            h_val = (mb_t (*)[S7_N])calloc((size_t)S7_MAX_NE, sizeof(*h_val));
            iv_require(h_val != NULL, "calloc h_val");
            for (int e = 0; e < S7_MAX_NE; e++)
                for (int n = 0; n < S7_N; n++) mb_init(&h_val[e][n]);
            s7_certify_harmonic(P, &P_coeff, h_val, &h_l2, &h_lam);
        }

        s7_panel_blocks_mt(P, kind, nb, blist, nst, u_blk_stride,
                           &P_coeff, h_val, &h_l2, &h_lam, &harm_off,
                           US, EPS, EPD, NRM, MU_all, LIVE_all, n_threads);
        if (h_val) {
            for (int e = 0; e < S7_MAX_NE; e++)
                for (int n = 0; n < S7_N; n++) mb_clear(&h_val[e][n]);
            free(h_val);
        }

        /* 4. Monotone tot9 update from BEST, choose lcut, spin_L1, blocksum columns_L1, norms, late_q0 */
        mb_t (*tot9)[3] = (mb_t (*)[3])calloc((size_t)nb, sizeof(*tot9));
        int *sel_arr = (int *)malloc((size_t)nb * sizeof(int));
        iv_require(tot9 && sel_arr, "alloc tot9 sel");
        for (int b = 0; b < nb; b++) {
            int bi_best = -1;
            for (int q = 0; q < n_best; q++)
                if (best_keys[q].l == blist[b].l && best_keys[q].M == blist[b].M && best_keys[q].ib == blist[b].ib) {
                    bi_best = q; break;
                }
            if (bi_best < 0) {
                iv_require(n_best < S7_MAX_BLOCKS, "best_keys overflow");
                bi_best = n_best++;
                best_keys[bi_best] = blist[b];
                for (int k = 0; k < 3; k++) mb_init(&best_vals[bi_best][k]);
            }
            for (int k = 0; k < 3; k++) {
                mb_init(&tot9[b][k]);
                if (k < nc && LIVE_all[b * nc + k]) {
                    mb_add(&tot9[b][k], &NRM[b][k][8], &EPS[b][k][8]);
                    if (best_has[bi_best][k]) mb_min(&tot9[b][k], &tot9[b][k], &best_vals[bi_best][k]);
                } else {
                    mb_set_si(&tot9[b][k], 0);
                }
            }
        }

        mb_t tgt; mb_init(&tgt);
        mb_set_frac_si(&tgt, (j == 0) ? 12 : ((j == 1) ? 8 : 5), 100);
        int lcut = lc;
        while (lcut > 0) {
            for (int b = 0; b < nb; b++) sel_arr[b] = (blist[b].l > lcut - 1) ? 1 : 0;
            s7_comp_max_sq(&t1, kind, nb, blist, sel_arr, tot9, &pi2);
            mb_add(&t1, &t1, &S_spin); mb_sqrt(&t1, &t1); mb_mul(&t1, &t1, &CL);
            if (mb_gt_strict(&tgt, &t1)) lcut--;
            else break;
        }
        mb_clear(&tgt);
        res->lcut_hist[res->n_panels_used++] = lcut;

        for (int b = 0; b < nb; b++) sel_arr[b] = (blist[b].l > lcut) ? 1 : 0;
        s7_comp_max_sq(&t1, kind, nb, blist, sel_arr, tot9, &pi2);
        mb_add(&t1, &t1, &S_spin); mb_sqrt(&t1, &t1); mb_mul(&t1, &t1, &CL);
        mb_add(&res->col_spin, &res->col_spin, &t1);

        /* Full column L2(EH) norms[0..8] */
        mb_t (*tmp_ne)[3] = (mb_t (*)[3])calloc((size_t)nb, sizeof(*tmp_ne));
        for (int b = 0; b < nb; b++) {
            sel_arr[b] = 1;
            for (int k = 0; k < 3; k++) mb_init(&tmp_ne[b][k]);
        }
        for (int i = 0; i < 9; i++) {
            for (int b = 0; b < nb; b++)
                for (int k = 0; k < nc; k++)
                    mb_add(&tmp_ne[b][k], &NRM[b][k][i], &EPS[b][k][i]);
            s7_comp_max_sq(&t1, kind, nb, blist, sel_arr, tmp_ne, &pi2);
            mb_add(&t1, &t1, &S_spin); mb_sqrt(&pan_norms[j][i], &t1);
            mb_up_point(&pan_norms[j][i], &pan_norms[j][i]);
        }

        /* Update BEST for later panels using tau[a] <= 16/5 (3.2) */
        mb_t c32; mb_init(&c32); mb_set_frac_si(&c32, 16, 5);
        for (int b = 0; b < nb; b++) {
            int bi_best = -1;
            for (int q = 0; q < n_best; q++)
                if (best_keys[q].l == blist[b].l && best_keys[q].M == blist[b].M && best_keys[q].ib == blist[b].ib) {
                    bi_best = q; break;
                }
            for (int k = 0; k < nc; k++) {
                if (!LIVE_all[b * nc + k]) continue;
                mb_set(&best_vals[bi_best][k], &tot9[b][k]);
                for (int a = 0; a < 8; a++) {
                    if (mb_le_cert(&tb->ct.tau[a], &c32)) {
                        mb_add(&t1, &NRM[b][k][a], &EPS[b][k][a]);
                        mb_min(&best_vals[bi_best][k], &best_vals[bi_best][k], &t1);
                    }
                }
                best_has[bi_best][k] = 1;
            }
        }
        mb_clear(&c32);

        if (j == NP - 1) {
            for (int b = 0; b < nb; b++) {
                for (int k = 0; k < nc; k++) {
                    if (!LIVE_all[b * nc + k]) { mb_set_si(&tmp_ne[b][k], 0); continue; }
                    if (kind == 2 && blist[b].l == 0 && blist[b].M == 0 && s7_comp_idx(kind, blist[b].ib, k) == 0) {
                        mb_set(&tmp_ne[b][k], &harm_off);
                    } else {
                        mb_add(&t1, &NRM[b][k][7], &EPS[b][k][7]);
                        mb_min(&tmp_ne[b][k], &tot9[b][k], &t1);
                    }
                }
            }
            s7_comp_max_sq(&t1, kind, nb, blist, sel_arr, tmp_ne, &pi2);
            mb_add(&t1, &t1, &S_spin); mb_sqrt(&last_late_q0, &t1);
            mb_up_point(&last_late_q0, &last_late_q0);
        }
        for (int b = 0; b < nb; b++)
            for (int k = 0; k < 3; k++) mb_clear(&tmp_ne[b][k]);
        free(tmp_ne);

        /* Exact blocksum.py row-sum bound over c0 on M_L and M_0 across kept blocks l <= lcut */
        {
            int n_la_keep = (lcut + 1) * (lcut + 1);
            mb_t (*g0_la)[4] = (mb_t (*)[4])calloc((size_t)n_la_keep, sizeof(*g0_la));
            mb_t (*gL_la)[4] = (mb_t (*)[4])calloc((size_t)n_la_keep, sizeof(*gL_la));
            iv_require(g0_la && gL_la, "calloc g_la");
            for (int q = 0; q < n_la_keep; q++)
                for (int c = 0; c < 4; c++) { mb_init(&g0_la[q][c]); mb_init(&gL_la[q][c]); }

            mb_t col_j, sq_v4;
            mb_init(&col_j); mb_init(&sq_v4);
            mb_set_si(&col_j, 0); mb_sqrt(&sq_v4, &v4);

            for (int i = 0; i < 8; i++) {
                for (int q = 0; q < n_la_keep; q++)
                    for (int c = 0; c < ncomp; c++) {
                        mb_set_si(&g0_la[q][c], 0); mb_set_si(&gL_la[q][c], 0);
                    }
                for (int b = 0; b < nb; b++) {
                    int lv = blist[b].l;
                    if (lv > lcut) continue;
                    for (int k = 0; k < nc; k++) {
                        if (!LIVE_all[b * nc + k]) continue;
                        int c0 = s7_comp_idx(kind, blist[b].ib, k);
                        int av = blist[b].M - s7_spin_val(kind, c0);
                        iv_require(abs(av) <= lv, "blocksum |a| > l");
                        int q_idx = lv * lv + (av + lv);
                        mb_add(&g0_la[q_idx][c0], &g0_la[q_idx][c0], &EPS[b][k][i]);
                        mb_add(&gL_la[q_idx][c0], &gL_la[q_idx][c0], &EPD[b][k][i]);
                    }
                }
                mb_t M0[4][4], ML[4][4], rs0, rsL, E0_i, EL_i, w_i;
                for (int c1 = 0; c1 < ncomp; c1++)
                    for (int c2 = 0; c2 < ncomp; c2++) {
                        mb_init(&M0[c1][c2]); mb_init(&ML[c1][c2]);
                        mb_set_si(&M0[c1][c2], 0); mb_set_si(&ML[c1][c2], 0);
                    }
                mb_init(&rs0); mb_init(&rsL); mb_init(&E0_i); mb_init(&EL_i); mb_init(&w_i);
                for (int lv = 0; lv <= lcut; lv++) {
                    mb_set_si(&t1, 2L * lv + 1L);
                    for (int av = -lv; av <= lv; av++) {
                        int q_idx = lv * lv + (av + lv);
                        for (int c1 = 0; c1 < ncomp; c1++) {
                            for (int c2 = 0; c2 < ncomp; c2++) {
                                mb_mul(&t2, &g0_la[q_idx][c1], &g0_la[q_idx][c2]);
                                mb_fma(&M0[c1][c2], &t1, &t2);
                                mb_mul(&t2, &gL_la[q_idx][c1], &gL_la[q_idx][c2]);
                                mb_fma(&ML[c1][c2], &t1, &t2);
                            }
                        }
                    }
                }
                mb_set_si(&rs0, 0); mb_set_si(&rsL, 0);
                for (int c1 = 0; c1 < ncomp; c1++) {
                    mb_set_si(&t1, 0); mb_set_si(&t2, 0);
                    for (int c2 = 0; c2 < ncomp; c2++) {
                        mb_add(&t1, &t1, &M0[c1][c2]);
                        mb_add(&t2, &t2, &ML[c1][c2]);
                    }
                    mb_max(&rs0, &rs0, &t1);
                    mb_max(&rsL, &rsL, &t2);
                }
                mb_sqrt(&t1, &rs0); mb_mul(&E0_i, &pi_b, &t1);
                mb_sqrt(&t1, &rsL); mb_mul(&EL_i, &pi_b, &t1);

                mb_mul(&w_i, &tb->ct.omt[i], t0);
                mb_mul(&t1, &EL_i, &E0_i); mb_div(&t1, &t1, &pan_times[j][i]);
                mb_sqrt(&t1, &t1); mb_mul(&t1, &t1, &c_d1);
                mb_add(&t1, &t1, &EL_i);
                mb_div(&t2, &three_b, &pan_times[j][i]); mb_fma(&t1, &t2, &E0_i);
                mb_mul(&t1, &t1, &sq_v4); mb_fma(&col_j, &w_i, &t1);

                for (int c1 = 0; c1 < ncomp; c1++)
                    for (int c2 = 0; c2 < ncomp; c2++) {
                        mb_clear(&M0[c1][c2]); mb_clear(&ML[c1][c2]);
                    }
                mb_clear(&rs0); mb_clear(&rsL); mb_clear(&E0_i); mb_clear(&EL_i); mb_clear(&w_i);
            }
            mb_add(&res->col_columns, &res->col_columns, &col_j);
            mb_clear(&col_j); mb_clear(&sq_v4);
            for (int q = 0; q < n_la_keep; q++)
                for (int c = 0; c < 4; c++) { mb_clear(&g0_la[q][c]); mb_clear(&gL_la[q][c]); }
            free(g0_la); free(gL_la);
        }

        /* Geodesic distance cut L1 bound */
        mb_t dist_j; mb_init(&dist_j);
        s7_dist_cut_mpfr(&dist_j, &res->sp_exact, t0);
        mb_add(&res->col_distance, &res->col_distance, &dist_j);
        mb_clear(&dist_j);

        /* 5. Extract kept l <= lcut blocks and immediately stream into ROW-ENERGIES */
        int nb_keep = 0;
        for (int b = 0; b < nb; b++) if (blist[b].l <= lcut) nb_keep++;
        int *kl = (int *)malloc((size_t)nb_keep * sizeof(int));
        int *kM = (int *)malloc((size_t)nb_keep * sizeof(int));
        int *kib = (int *)malloc((size_t)nb_keep * sizeof(int));
        int *kmu = (int *)malloc((size_t)(nb_keep * nc) * sizeof(int));
        mb_t *U_keep = (mb_t *)calloc((size_t)nb_keep * u_blk_stride, sizeof(mb_t));
        iv_require(kl && kM && kib && kmu && U_keep, "alloc U_keep");

        int pk_i = 0;
        for (int b = 0; b < nb; b++) {
            if (blist[b].l > lcut) continue;
            kl[pk_i] = blist[b].l; kM[pk_i] = blist[b].M; kib[pk_i] = blist[b].ib;
            for (int c = 0; c < nc; c++) kmu[pk_i * nc + c] = MU_all[b * nc + c];
            for (size_t q = 0; q < u_blk_stride; q++) {
                mb_init(&U_keep[(size_t)pk_i * u_blk_stride + q]);
                mb_set(&U_keep[(size_t)pk_i * u_blk_stride + q], &US[(size_t)b * u_blk_stride + q]);
            }
            pk_i++;
        }

        mb_t w_nodes[8], Sj;
        mb_init(&Sj);
        for (int i = 0; i < 8; i++) { mb_init(&w_nodes[i]); mb_mul(&w_nodes[i], &tb->ct.omt[i], t0); }
        s7_certify_panel_energy_mpfr(&Sj, tb, kop, &res->sp_exact,
                                     nb_keep, kl, kM, kib, kmu,
                                     nst, P->ed, pan_times[j], w_nodes, U_keep, n_threads);
        mb_add(&res->energy, &res->energy, &Sj);

        for (int i = 0; i < 8; i++) mb_clear(&w_nodes[i]);
        mb_clear(&Sj);
        for (size_t q = 0; q < (size_t)nb_keep * u_blk_stride; q++) mb_clear(&U_keep[q]);
        free(U_keep); free(kl); free(kM); free(kib); free(kmu);

        for (int b = 0; b < nb; b++) {
            for (int k = 0; k < 3; k++) mb_clear(&tot9[b][k]);
            for (int c = 0; c < 3; c++)
                for (int i = 0; i < 9; i++) {
                    mb_clear(&EPS[b][c][i]); mb_clear(&EPD[b][c][i]); mb_clear(&NRM[b][c][i]);
                }
        }
        for (size_t q = 0; q < (size_t)nb * u_blk_stride; q++) mb_clear(&US[q]);
        free(tot9); free(sel_arr); free(US); free(EPS); free(EPD); free(NRM);
        free(MU_all); free(LIVE_all); free(blist);
        mb_clear(&P_coeff); mb_clear(&h_l2); mb_clear(&h_lam); mb_clear(&harm_off);
        mb_clear(&S_spin); mb_clear(&c003);
        mb_clear(&T_sp); mb_clear(&half_T); mb_clear(&t0_Pk); mb_clear(&kT); mb_clear(&kT2);
        mb_clear(&t1_p); mb_clear(&reach_r); mb_clear(&lo_s); mb_clear(&hi_s);
        mb_clear(&v4); mb_clear(&CL); mb_clear(&z_zero);
        s7_mesh_clear(P); free(P);
    }

    /* 6. Time-rule L1 error across panels j = js .. NP - 1 (final.py lines 46-52) */
    {
        static const long SG_NUM[4] = {2, 10, 30, 50}; /* / 100 */
        mb_t L3_b, c005, c1e8, inv_L;
        mb_init(&L3_b); mb_init(&c005); mb_init(&c1e8); mb_init(&inv_L);
        mb_set_si(&L3_b, S7_PER_BOLT * S7_PER_BOLT * S7_PER_BOLT);
        mb_set_frac_si(&c005, 1, 20);
        mb_set_str(&c1e8, "1e-8");
        mb_set_frac_si(&inv_L, 1, S7_PER_BOLT);

        for (int j = js; j < NP; j++) {
            mb_t Y, vy, best_tr;
            mb_init(&Y); mb_init(&vy); mb_init(&best_tr);
            mb_mul(&t1, &four_b, &pan_t0[j]); mb_sqrt(&t1, &t1);
            mb_set_si(&t2, 11); mb_mul(&Y, &t2, &t1);
            mb_mul(&t1, &Y, &Y); mb_mul(&t1, &t1, &Y);
            mb_mul(&t1, &t1, &four_b); mb_mul(&t1, &t1, &pi_b); mb_div(&t1, &t1, &three_b);
            mb_min(&vy, &t1, &L3_b);

            for (int isg = 0; isg < 4; isg++) {
                mb_t sg, sgt0, tau_dom, n0_dom, cand_v;
                mb_init(&sg); mb_init(&sgt0); mb_init(&tau_dom); mb_init(&n0_dom); mb_init(&cand_v);
                mb_set_frac_si(&sg, SG_NUM[isg], 100);
                mb_mul(&sgt0, &sg, &pan_t0[j]);
                mb_min(&tau_dom, &sgt0, &c005);
                s7_N0_dom(&n0_dom, &tau_dom);
                mb_mul(&cand_v, &tb->ct.time_err[isg], &n0_dom);
                mb_up_point(&cand_v, &cand_v);
                if (isg == 0) mb_set(&best_tr, &cand_v);
                else mb_min(&best_tr, &best_tr, &cand_v);

                for (int ip = js; ip < j; ip++) {
                    for (int k = 0; k < 8; k++) {
                        if (mb_le_cert(&pan_times[ip][k], &sgt0)) {
                            /* norms[ip][k] * ((8*pi*t_{ip,k})^{-1/2} + 1/150)^{3/2} */
                            mb_set_si(&t1, 8); mb_mul(&t1, &t1, &pi_b);
                            mb_mul(&t1, &t1, &pan_times[ip][k]); mb_sqrt(&t1, &t1);
                            mb_div(&t1, &one_b, &t1); mb_add(&t1, &t1, &inv_L);
                            mb_sqrt(&t2, &t1); mb_mul(&t1, &t1, &t2);
                            mb_mul(&t1, &t1, &pan_norms[ip][k]);
                            mb_mul(&cand_v, &tb->ct.time_err[isg], &t1);
                            mb_up_point(&cand_v, &cand_v);
                            mb_min(&best_tr, &best_tr, &cand_v);
                        }
                    }
                }
                mb_clear(&sg); mb_clear(&sgt0); mb_clear(&tau_dom); mb_clear(&n0_dom); mb_clear(&cand_v);
            }
            mb_mul(&t1, &pan_v4[j], &vy); mb_sqrt(&t1, &t1); mb_mul(&t1, &t1, &best_tr);
            mb_sqrt(&t2, &pan_v4[j]); mb_mul(&t2, &t2, &c1e8);
            mb_fma(&t1, &t2, &pan_norms[j][8]);
            mb_add(&res->col_time_rule, &res->col_time_rule, &t1);
            mb_clear(&Y); mb_clear(&vy); mb_clear(&best_tr);
        }
        mb_clear(&L3_b); mb_clear(&c005); mb_clear(&c1e8); mb_clear(&inv_L);
    }

    /* 7. Late-time L1 error at Te = tc * 4^NP (final.py line 53, exact geometric tail n >= 5) */
    {
        mb_t Te, qmin2, alpha, sig, e_ma, out_tail, tor_nz;
        mb_init(&Te); mb_init(&qmin2); mb_init(&alpha); mb_init(&sig);
        mb_init(&e_ma); mb_init(&out_tail); mb_init(&tor_nz);

        mb_mul(&Te, &four_b, &pan_t0[NP - 1]);
        mb_set_frac_si(&t1, 2, S7_PER_BOLT); mb_mul(&t1, &t1, &pi_b);
        mb_mul(&qmin2, &t1, &t1);
        mb_mul(&alpha, &two_b, &Te); mb_mul(&alpha, &alpha, &qmin2);
        iv_require(mb_gt_zero(&alpha), "late alpha <= 0");

        mb_set_si(&sig, 0);
        for (long n = 1; n <= 4; n++) {
            mb_set_si(&t1, n * n); mb_mul(&t1, &t1, &alpha);
            mb_neg(&t1, &t1); mb_exp(&t1, &t1);
            mb_add(&sig, &sig, &t1);
        }
        mb_neg(&t1, &alpha); mb_exp(&e_ma, &t1);
        iv_require(mb_gt_strict(&one_b, &e_ma), "exp(-alpha) >= 1");
        mb_set_si(&t1, 25); mb_mul(&t1, &t1, &alpha); mb_neg(&t1, &t1); mb_exp(&t1, &t1);
        mb_sub(&t2, &one_b, &e_ma); mb_div(&t1, &t1, &t2);
        mb_add(&sig, &sig, &t1);

        mb_mul(&t1, &two_b, &sig); mb_add(&t1, &t1, &one_b);
        mb_mul(&t2, &t1, &t1); mb_mul(&t2, &t2, &t1);
        mb_sub(&tor_nz, &t2, &one_b);

        if (kind == 2) {
            mb_sqrt(&t1, &V4U); mb_mul(&t1, &t1, &two_b); mb_div(&t1, &t1, &pi_b);
            mb_mul(&t2, &res->Rp_ball, &res->Rp_ball); mb_mul(&t2, &t2, &t2);
            mb_div(&t1, &t1, &t2);
            mb_set_si(&t2, 6400); mb_mul(&t2, &t2, &pan_t0[NP - 1]);
            mb_div(&out_tail, &t1, &t2);
        } else {
            mb_set_si(&out_tail, 0);
        }

        mb_mul(&t1, &last_late_q0, &last_late_q0);
        mb_mul(&t2, &pan_norms[NP - 1][7], &pan_norms[NP - 1][7]);
        mb_fma(&t1, &t2, &tor_nz);
        mb_mul(&t1, &t1, &V4U); mb_sqrt(&t1, &t1);
        mb_add(&res->col_late, &out_tail, &t1);
        mb_up_point(&res->col_late, &res->col_late);

        mb_clear(&Te); mb_clear(&qmin2); mb_clear(&alpha); mb_clear(&sig);
        mb_clear(&e_ma); mb_clear(&out_tail); mb_clear(&tor_nz);
    }

    mb_up_point(&res->energy, &res->energy);
    mb_up_point(&res->col_columns, &res->col_columns);
    mb_up_point(&res->col_spin, &res->col_spin);
    mb_up_point(&res->col_time_rule, &res->col_time_rule);
    mb_up_point(&res->col_distance, &res->col_distance);

    mb_add(&res->col_total, &res->col_columns, &res->col_spin);
    mb_add(&res->col_total, &res->col_total, &res->col_time_rule);
    mb_add(&res->col_total, &res->col_total, &res->col_distance);
    mb_add(&res->col_total, &res->col_total, &res->col_late);
    mb_up_point(&res->col_total, &res->col_total);

    mb_add(&res->row_total, &res->energy, &res->col_total);
    mb_up_point(&res->row_total, &res->row_total);

    for (int q = 0; q < n_best; q++)
        for (int k = 0; k < 3; k++) mb_clear(&best_vals[q][k]);
    free(best_keys); free(best_vals); free(best_has);
    mb_clear(&last_late_q0);
    for (int j = 0; j < NP; j++) {
        mb_clear(&pan_v4[j]); mb_clear(&pan_t0[j]);
        for (int i = 0; i < 9; i++) mb_clear(&pan_norms[j][i]);
        for (int i = 0; i < 8; i++) mb_clear(&pan_times[j][i]);
    }
    mb_clear(&pi_b); mb_clear(&pi2); mb_clear(&sq_pi); mb_clear(&c_d1);
    mb_clear(&one_b); mb_clear(&two_b); mb_clear(&three_b); mb_clear(&four_b); mb_clear(&e_b);
    mb_clear(&SM); mb_clear(&V4U); mb_clear(&tc_b); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

#endif /* G2_STEP07_POLE_PIPELINE_MPFR_H */
