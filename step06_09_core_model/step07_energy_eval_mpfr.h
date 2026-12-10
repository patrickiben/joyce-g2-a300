#ifndef G2_STEP07_ENERGY_EVAL_MPFR_H
#define G2_STEP07_ENERGY_EVAL_MPFR_H

/*
 * Step 7 Outward-Rounded 192-bit MPFR Panel Energy Evaluator (Early R^3 Polynomial
 * Weights + Late Torus Parseval Shells, Bernstein Ellipse Remainder, Zero region Error).
 * Supports deterministic POSIX multi-threading over independent radial elements e = 0..nst-1.
 */

#include <pthread.h>
#include "step07_energy_forms_mpfr.h"

typedef struct {
    const s7_tables_t *tb;
    const s7_en_kind_op_t *kop;
    const mb_t *sp;
    int nb, nst, is_late, ns, use_48, NG;
    const int *blk_l, *blk_M, *blk_ib, *blk_mu;
    const mb_t *ed, *t_nodes, *w_nodes, *U_keep, *GX_base, *GW_base;
    const s7_shell_t *shells;
    mb_t SM, SA, ST, REM_b, w_p0[S7_N], w_p1[S7_N], w_p2[S7_N];
    mb_t val_e_arr[S7_MAX_NE];
    pthread_mutex_t mtx;
    int next_e;
} s7_en_mt_ctx_t;

static inline void *s7_en_mt_worker(void *arg) {
    s7_en_mt_ctx_t *ctx = (s7_en_mt_ctx_t *)arg;
    const s7_tables_t *tb = ctx->tb;
    const s7_en_kind_op_t *kop = ctx->kop;
    const s7_dop_t *dop = kop->dop;
    const int kind = kop->kind, nb = ctx->nb, nst = ctx->nst, NG = ctx->NG;
    const int nc_blk = s7_kind_nc(kind), nrw = kop->n_rows;

    s7_en_panel_t *E = (s7_en_panel_t *)calloc(1, sizeof(*E));
    iv_require(E != NULL, "calloc s7_en_panel_t");
    s7_en_panel_init(E, kop, nb, ctx->blk_l, ctx->blk_M, ctx->blk_ib);
    const int N = E->N_la;

    mb_t pi_b, pi2, one_b, two_b, four_b, half_b, t1, t2, t3;
    mb_init(&pi_b); mb_init(&pi2); mb_init(&one_b); mb_init(&two_b);
    mb_init(&four_b); mb_init(&half_b); mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_pi(&pi_b); mb_mul(&pi2, &pi_b, &pi_b);
    mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&four_b, 4); mb_set_frac_si(&half_b, 1, 2);

    size_t ug_stride = (size_t)(nb * 3 * nc_blk * nc_blk * 8);
    size_t x_sz = (size_t)(nrw * N * 3 * 8);
    mb_t *U_all = NULL, *XH_ug = NULL, *X_g = NULL, *Xa_g = NULL;
    s7_alloc_mb_arr(&U_all, (size_t)NG * ug_stride);
    s7_alloc_mb_arr(&XH_ug, ug_stride);
    s7_alloc_mb_arr(&X_g, x_sz);
    s7_alloc_mb_arr(&Xa_g, x_sz);

    mb_t tab_cut[3][S7_G48][S7_N], sv[S7_G48], R_v[S7_G48], q_v[S7_G48], wt[S7_G48];
    for (int g = 0; g < NG; g++) {
        mb_init(&sv[g]); mb_init(&R_v[g]); mb_init(&q_v[g]); mb_init(&wt[g]);
        for (int o = 0; o < 3; o++)
            for (int n = 0; n < S7_N; n++) mb_init(&tab_cut[o][g][n]);
    }
    mb_t u_n[S7_N], w_n[S7_N], co_k[S7_N], zE[S7_MAX_WORDS], z_nd[S7_MAX_WORDS], za_nd[S7_MAX_WORDS];
    for (int n = 0; n < S7_N; n++) { mb_init(&u_n[n]); mb_init(&w_n[n]); mb_init(&co_k[n]); }
    for (int w = 0; w < S7_MAX_WORDS; w++) { mb_init(&zE[w]); mb_init(&z_nd[w]); mb_init(&za_nd[w]); }

    mcb_t Qs[16][16];
    mb_t K0[16][16], K1[8][8], K2[8][8], d0[16], d1[8], d2[8], F0[16][16], F1[8][8], F2[8][8];
    for (int i = 0; i < 16; i++) {
        mb_init(&d0[i]);
        for (int j = 0; j < 16; j++) { mcb_init(&Qs[i][j]); mb_init(&K0[i][j]); mb_init(&F0[i][j]); }
    }
    for (int i = 0; i < 8; i++) {
        mb_init(&d1[i]); mb_init(&d2[i]);
        for (int j = 0; j < 8; j++) {
            mb_init(&K1[i][j]); mb_init(&K2[i][j]); mb_init(&F1[i][j]); mb_init(&F2[i][j]);
        }
    }

    mb_t bc, ke_b, ke2_b, b2, jac, th, R_ov_s, R2_ov_s2, inv_s3, pw, f0, f1, f2;
    mb_t vy, vyy, vs, vss, two_th_b, four_th_b, p0, p1, p2, F0_m, F1_m, F2_m;
    mb_t smin_e, smax_e, Rmin_e, Rmax_e, cmin_e, cmax_e, qmin_e, qmax_e, EL_meas;
    mb_t Rmax_smin, Rmax_smin2, inv_smin3, th_e, Qh, Qr, Vy, err1, lf, up, vol_e, qr_g, c_best, zm;
    mb_init(&bc); mb_init(&ke_b); mb_init(&ke2_b); mb_init(&b2); mb_init(&jac); mb_init(&th);
    mb_init(&R_ov_s); mb_init(&R2_ov_s2); mb_init(&inv_s3); mb_init(&pw);
    mb_init(&f0); mb_init(&f1); mb_init(&f2); mb_init(&vy); mb_init(&vyy); mb_init(&vs);
    mb_init(&vss); mb_init(&two_th_b); mb_init(&four_th_b); mb_init(&p0); mb_init(&p1); mb_init(&p2);
    mb_init(&F0_m); mb_init(&F1_m); mb_init(&F2_m);
    mb_init(&smin_e); mb_init(&smax_e); mb_init(&Rmin_e); mb_init(&Rmax_e);
    mb_init(&cmin_e); mb_init(&cmax_e); mb_init(&qmin_e); mb_init(&qmax_e); mb_init(&EL_meas);
    mb_init(&Rmax_smin); mb_init(&Rmax_smin2); mb_init(&inv_smin3); mb_init(&th_e);
    mb_init(&Qh); mb_init(&Qr); mb_init(&Vy); mb_init(&err1); mb_init(&lf); mb_init(&up);
    mb_init(&vol_e); mb_init(&qr_g); mb_init(&c_best); mb_init(&zm);

    while (1) {
        int e = -1;
        pthread_mutex_lock(&ctx->mtx);
        if (ctx->next_e < nst) e = ctx->next_e++;
        pthread_mutex_unlock(&ctx->mtx);
        if (e < 0) break;

        const mb_t *a_e = &ctx->ed[e], *b_e = &ctx->ed[e + 1];
        if (mb_le_cert(&ctx->SM, a_e)) continue;
        int any_u = 0;
        for (int b = 0; b < nb && !any_u; b++) {
            const mb_t *ub = &ctx->U_keep[((size_t)(b * nst + e)) * (size_t)(nc_blk * S7_N * nc_blk * 8)];
            for (int q = 0; q < nc_blk * S7_N * nc_blk * 8; q++)
                if (!mpfr_zero_p(ub[q].mid)) { any_u = 1; break; }
        }
        if (!any_u) continue;

        mb_min(&bc, b_e, &ctx->SM);
        int is_cut = mb_gt_strict(b_e, &bc);
        if (e == 0) iv_require(!is_cut, "first element cut by SM");

        if (is_cut) {
            mb_t xm[S7_G48], x1p1;
            mb_init(&x1p1);
            mb_sub(&t1, &bc, a_e); mb_sub(&t2, b_e, a_e);
            mb_div(&t1, &t1, &t2); mb_mul(&x1p1, &two_b, &t1);
            for (int g = 0; g < NG; g++) {
                mb_init(&xm[g]);
                mb_add(&t1, &ctx->GX_base[g], &one_b); mb_mul(&t1, &t1, &half_b);
                mb_mul(&t1, &t1, &x1p1); mb_sub(&xm[g], &t1, &one_b);
            }
            s7_cheb_interp_table(NG, xm, tb->dct, tab_cut[0], tab_cut[1], tab_cut[2]);
            for (int g = 0; g < NG; g++) mb_clear(&xm[g]);
            mb_clear(&x1p1);
        } else {
            for (int o = 0; o < 3; o++)
                for (int g = 0; g < NG; g++)
                    for (int n = 0; n < S7_N; n++)
                        mb_set(&tab_cut[o][g][n], ctx->use_48 ? &tb->E48[o][g][n] : &tb->E24[o][g][n]);
        }

        if (e > 0) {
            mb_sub(&t1, b_e, a_e); mb_div(&ke_b, &two_b, &t1); mb_mul(&ke2_b, &ke_b, &ke_b);
        } else {
            mb_mul(&b2, b_e, b_e);
        }

        for (int g = 0; g < NG; g++) {
            if (e > 0) {
                mb_sub(&t1, &bc, a_e); mb_mul(&jac, &t1, &half_b);
                mb_add(&t2, &ctx->GX_base[g], &one_b); mb_mul(&t2, &t2, &jac);
                mb_add(&sv[g], a_e, &t2);
            } else {
                mb_add(&t1, &ctx->GX_base[g], &one_b); mb_mul(&t1, &t1, &half_b);
                mb_sqrt(&th, &t1);
                mb_mul(&sv[g], b_e, &th);
                mb_mul(&t2, &four_b, &th); mb_div(&jac, b_e, &t2);
            }
            mb_mul(&t1, &sv[g], &sv[g]);
            mb_add(&t2, &t1, &one_b); mb_sqrt(&R_v[g], &t2);
            mb_add(&t3, &t1, &two_b); mb_sqrt(&t3, &t3); mb_mul(&q_v[g], &sv[g], &t3);
            mb_mul(&wt[g], &pi2, &t2); mb_mul(&wt[g], &wt[g], &sv[g]);
            mb_mul(&wt[g], &wt[g], &jac); mb_mul(&wt[g], &wt[g], &ctx->GW_base[g]);

            mb_div(&R_ov_s, &R_v[g], &sv[g]);
            mb_mul(&R2_ov_s2, &R_ov_s, &R_ov_s);
            mb_mul(&t1, &sv[g], &sv[g]); mb_mul(&t1, &t1, &sv[g]); mb_div(&inv_s3, &one_b, &t1);

            mb_t *Ug = &U_all[(size_t)g * ug_stride];
            for (int b = 0; b < nb; b++) {
                const mb_t *ub = &ctx->U_keep[((size_t)(b * nst + e)) * (size_t)(nc_blk * S7_N * nc_blk * 8)];
                for (int c = 0; c < nc_blk; c++) {
                    int mu_c = ctx->blk_mu[b * nc_blk + c];
                    mb_set_si(&pw, 1);
                    if (e == 0) for (int p = 0; p < mu_c; p++) mb_mul(&pw, &pw, &th);
                    for (int k0 = 0; k0 < nc_blk; k0++) {
                        for (int t = 0; t < 8; t++) {
                            int nz_u = 0;
                            for (int n = 0; n < S7_N; n++) {
                                const mb_t *src_u = &ub[(((c * S7_N + n) * nc_blk + k0) * 8) + t];
                                mb_set(&u_n[n], src_u);
                                if (!mpfr_zero_p(src_u->mid) || !mpfr_zero_p(src_u->rad)) nz_u = 1;
                            }
                            if (!nz_u) {
                                for (int ro = 0; ro < 3; ro++)
                                    mb_set_si(&Ug[((((b * 3 + ro) * nc_blk + c) * nc_blk + k0) * 8) + t], 0);
                                continue;
                            }
                            for (int n = 0; n < S7_N; n++) mb_sub(&w_n[n], &u_n[n], &u_n[8]);

                            mb_dot_balls(&f0, S7_N, tab_cut[0][g], 1, u_n, 1);
                            mb_dot_balls(&f1, S7_N, tab_cut[1][g], 1, w_n, 1);
                            mb_dot_balls(&f2, S7_N, tab_cut[2][g], 1, w_n, 1);
                            if (e > 0) {
                                mb_mul(&f1, &f1, &ke_b); mb_mul(&f2, &f2, &ke2_b);
                            } else {
                                mb_mul(&vy, &two_b, &f1); mb_mul(&vyy, &four_b, &f2);
                                mb_mul(&t1, &two_b, &th); mb_div(&two_th_b, &t1, b_e);
                                mb_mul(&vs, &vy, &two_th_b);
                                mb_mul(&t1, &two_th_b, &two_th_b); mb_mul(&vss, &vyy, &t1);
                                mb_div(&t1, &two_b, &b2); mb_fma(&vss, &vy, &t1);

                                mb_set_si(&t1, mu_c); mb_div(&t1, &t1, &sv[g]);
                                mb_mul(&t2, &f0, &t1); mb_add(&f1, &vs, &t2); mb_mul(&f1, &f1, &pw);

                                mb_mul(&t2, &two_b, &vs); mb_mul(&t2, &t2, &t1); mb_add(&f2, &vss, &t2);
                                mb_set_si(&t2, (long)mu_c * (mu_c - 1));
                                mb_mul(&t3, &sv[g], &sv[g]); mb_div(&t2, &t2, &t3);
                                mb_fma(&f2, &f0, &t2); mb_mul(&f2, &f2, &pw);
                                mb_mul(&f0, &f0, &pw);
                            }
                            mb_set(&Ug[((((b * 3 + 0) * nc_blk + c) * nc_blk + k0) * 8) + t], &f0);
                            mb_mul(&Ug[((((b * 3 + 1) * nc_blk + c) * nc_blk + k0) * 8) + t], &f1, &R_ov_s);
                            mb_mul(&t1, &f2, &R2_ov_s2); mb_mul(&t2, &f1, &inv_s3);
                            mb_sub(&Ug[((((b * 3 + 2) * nc_blk + c) * nc_blk + k0) * 8) + t], &t1, &t2);
                        }
                    }
                }
            }
        }

        if (e > 0) {
            mb_t m_c, h_c, al_c, be_c, ax_b, bx_b, c005;
            mb_init(&m_c); mb_init(&h_c); mb_init(&al_c); mb_init(&be_c);
            mb_init(&ax_b); mb_init(&bx_b); mb_init(&c005);
            mb_set_frac_si(&ax_b, 5, 4); mb_set_frac_si(&bx_b, 3, 4); mb_set_frac_si(&c005, 1, 20);
            mb_add(&t1, a_e, &bc); mb_mul(&m_c, &t1, &half_b);
            mb_sub(&t1, &bc, a_e); mb_mul(&h_c, &t1, &half_b);
            mb_mul(&t1, &ax_b, &h_c); mb_sub(&al_c, &m_c, &t1);
            mb_mul(&be_c, &bx_b, &h_c);
            iv_require(mb_gt_zero(&al_c), "ell al <= 0");
            mb_mul(&t2, &al_c, &al_c); mb_add(&t2, &t2, &one_b);
            mb_mul(&t3, &be_c, &be_c); mb_sub(&t2, &t2, &t3);
            iv_require(mb_gt_strict(&t2, &c005), "ell 1 + al^2 - be^2 <= 0.05");

            mb_set(&smin_e, &al_c); mb_add(&smax_e, &m_c, &t1);
            mb_sqrt(&Rmin_e, &t2); mb_add(&t3, &t2, &one_b); mb_sqrt(&cmin_e, &t3);
            mb_mul(&t1, &smax_e, &smax_e);
            mb_add(&t2, &t1, &one_b); mb_sqrt(&Rmax_e, &t2);
            mb_add(&t3, &t1, &two_b); mb_sqrt(&cmax_e, &t3);
            mb_mul(&EL_meas, &pi2, &t2); mb_mul(&EL_meas, &EL_meas, &smax_e); mb_mul(&EL_meas, &EL_meas, &h_c);
            mb_clear(&m_c); mb_clear(&h_c); mb_clear(&al_c); mb_clear(&be_c);
            mb_clear(&ax_b); mb_clear(&bx_b); mb_clear(&c005);
        } else {
            mb_t c095, s2max, s2min;
            mb_init(&c095); mb_init(&s2max); mb_init(&s2min);
            mb_set_frac_si(&c095, 19, 20);
            mb_set_frac_si(&t1, 1, 8); mb_mul(&s2min, &b2, &t1);
            iv_require(mb_gt_strict(&c095, &s2min), "ell0 b^2/8 >= 0.95");
            mb_set_frac_si(&t1, 9, 8); mb_mul(&s2max, &b2, &t1);
            mb_sqrt(&smin_e, &s2min); mb_sqrt(&smax_e, &s2max);
            mb_sub(&t1, &one_b, &s2min); mb_sqrt(&Rmin_e, &t1);
            mb_sub(&t1, &two_b, &s2min); mb_sqrt(&cmin_e, &t1);
            mb_add(&t1, &one_b, &s2max); mb_sqrt(&Rmax_e, &t1);
            mb_add(&t2, &two_b, &s2max); mb_sqrt(&cmax_e, &t2);
            mb_set_frac_si(&t2, 1, 4); mb_mul(&EL_meas, &pi2, &t1);
            mb_mul(&EL_meas, &EL_meas, &b2); mb_mul(&EL_meas, &EL_meas, &t2);
            mb_clear(&c095); mb_clear(&s2max); mb_clear(&s2min);
        }
        mb_mul(&qmin_e, &smin_e, &cmin_e);
        mb_mul(&qmax_e, &smax_e, &cmax_e);
        s7_eval_word_scalars_ellipse(dop, &Rmin_e, &Rmax_e, &qmin_e, &qmax_e, zE);

        mb_div(&Rmax_smin, &Rmax_e, &smin_e);
        mb_mul(&Rmax_smin2, &Rmax_smin, &Rmax_smin);
        mb_mul(&t1, &smin_e, &smin_e); mb_mul(&t1, &t1, &smin_e); mb_div(&inv_smin3, &one_b, &t1);
        if (e == 0) mb_div(&th_e, &smax_e, b_e);

        for (int b = 0; b < nb; b++) {
            const mb_t *ub = &ctx->U_keep[((size_t)(b * nst + e)) * (size_t)(nc_blk * S7_N * nc_blk * 8)];
            for (int c = 0; c < nc_blk; c++) {
                int mu_c = ctx->blk_mu[b * nc_blk + c];
                mb_set_si(&pw, 1);
                if (e == 0) {
                    mb_max(&t1, &one_b, &th_e);
                    for (int p = 0; p < mu_c; p++) mb_mul(&pw, &pw, &t1);
                }
                for (int k0 = 0; k0 < nc_blk; k0++) {
                    for (int t = 0; t < 8; t++) {
                        int nz_u = 0;
                        for (int n = 0; n < S7_N; n++) {
                            const mb_t *src_u = &ub[(((c * S7_N + n) * nc_blk + k0) * 8) + t];
                            mb_set(&u_n[n], src_u);
                            if (!mpfr_zero_p(src_u->mid) || !mpfr_zero_p(src_u->rad)) nz_u = 1;
                        }
                        if (!nz_u) {
                            for (int ro = 0; ro < 3; ro++)
                                mb_set_si(&XH_ug[((((b * 3 + ro) * nc_blk + c) * nc_blk + k0) * 8) + t], 0);
                            continue;
                        }
                        for (int k = 0; k < S7_N; k++) {
                            mb_dot_balls(&t1, S7_N, tb->dct[k], 1, u_n, 1);
                            mb_abs_up(&co_k[k], &t1);
                        }
                        mb_dot_balls(&p0, S7_N, co_k, 1, ctx->w_p0, 1);
                        mb_dot_balls(&p1, S7_N, co_k, 1, ctx->w_p1, 1);
                        mb_dot_balls(&p2, S7_N, co_k, 1, ctx->w_p2, 1);
                        if (e > 0) {
                            mb_set(&F0_m, &p0); mb_mul(&F1_m, &p1, &ke_b); mb_mul(&F2_m, &p2, &ke2_b);
                        } else {
                            mb_mul(&t1, &four_b, &th_e); mb_div(&four_th_b, &t1, b_e);
                            mb_mul(&vs, &p1, &four_th_b);
                            mb_mul(&t1, &four_th_b, &four_th_b); mb_mul(&vss, &p2, &t1);
                            mb_div(&t1, &four_b, &b2); mb_fma(&vss, &p1, &t1);

                            mb_mul(&F0_m, &p0, &pw);
                            mb_set_si(&t1, mu_c); mb_div(&t1, &t1, &smin_e);
                            mb_mul(&t2, &p0, &t1); mb_add(&F1_m, &vs, &t2); mb_mul(&F1_m, &F1_m, &pw);

                            mb_mul(&t2, &two_b, &vs); mb_mul(&t2, &t2, &t1); mb_add(&F2_m, &vss, &t2);
                            mb_set_si(&t2, (long)mu_c * abs(mu_c - 1));
                            mb_mul(&t3, &smin_e, &smin_e); mb_div(&t2, &t2, &t3);
                            mb_fma(&F2_m, &p0, &t2); mb_mul(&F2_m, &F2_m, &pw);
                        }
                        mb_set(&XH_ug[((((b * 3 + 0) * nc_blk + c) * nc_blk + k0) * 8) + t], &F0_m);
                        mb_mul(&XH_ug[((((b * 3 + 1) * nc_blk + c) * nc_blk + k0) * 8) + t], &F1_m, &Rmax_smin);
                        mb_mul(&t1, &F2_m, &Rmax_smin2); mb_fma(&t1, &F1_m, &inv_smin3);
                        mb_set(&XH_ug[((((b * 3 + 2) * nc_blk + c) * nc_blk + k0) * 8) + t], &t1);
                    }
                }
            }
        }

        for (int i = 0; i < 16; i++)
            for (int j = 0; j < 16; j++) { mb_set_si(&Qs[i][j].re, 0); mb_set_si(&Qs[i][j].im, 0); }
        mb_set_si(&Qr, 0);

        if (ctx->is_late) {
            mb_set_si(&Vy, 1);
            s7_en_prep_X(E, nc_blk, XH_ug, Xa_g, 1);
            s7_en_absform(&Qh, E, zE, Xa_g, 1, NULL, NULL, NULL, ctx->w_nodes);

            for (int g = 0; g < NG; g++) {
                const mb_t *Ug = &U_all[(size_t)g * ug_stride];
                s7_en_prep_X(E, nc_blk, Ug, X_g, 0);
                s7_en_tor_point(E, &R_v[g], &q_v[g], X_g, ctx->t_nodes, ctx->w_nodes,
                                ctx->shells, ctx->ns, &wt[g], Qs);

                s7_eval_word_scalars(dop, &R_v[g], &q_v[g], z_nd, za_nd);
                s7_en_prep_X(E, nc_blk, Ug, Xa_g, 1);
                s7_en_absform(&qr_g, E, za_nd, Xa_g, 1, NULL, NULL, NULL, ctx->w_nodes);
                mb_fma(&Qr, &wt[g], &qr_g);
            }
            mb_mul(&t1, &ctx->REM_b, &ctx->SA); mb_add(&t1, &t1, &ctx->ST);
            mb_mul(&t2, &two_b, &EL_meas); mb_mul(&t2, &t2, &Qh);
            mb_mul(&err1, &t2, &t1); mb_fma(&err1, &Qr, &ctx->ST);
        } else {
            double d2_mean = 0.0, sp_d = mpfr_get_d(ctx->sp->mid, MPFR_RNDN);
            for (int g = 0; g < NG; g++) {
                double df = mpfr_get_d(sv[g].mid, MPFR_RNDN) - sp_d;
                d2_mean += df * df;
            }
            d2_mean /= (double)NG;
            double t1_d = mpfr_get_d(ctx->t_nodes[0].mid, MPFR_RNDN);
            const double c_cands[6] = {
                15.0 * t1_d, 25.0 * t1_d, 40.0 * t1_d,
                6.0 * t1_d + 0.5 * d2_mean, 15.0 * t1_d + d2_mean, 70.0 * t1_d
            };
            const int m_cands[6] = {3, 3, 4, 2, 4, 4};
            int best_ic = s7_en_pick_cm_double(E, NG, ug_stride, nc_blk, U_all, R_v, q_v, wt,
                                               ctx->t_nodes, ctx->w_nodes, c_cands, m_cands, X_g);

            mb_set_d_exact(&c_best, c_cands[best_ic]);
            s7_vphi_mpfr(&Vy, &c_best, m_cands[best_ic]);
            int rk0 = 0, rk1 = 0, rk2 = 0;
            s7_gram_and_factor_mpfr(ctx->t_nodes, ctx->w_nodes, &c_best, m_cands[best_ic],
                                    K0, K1, K2, d0, d1, d2, F0, &rk0, F1, &rk1, F2, &rk2, &zm);

            s7_en_prep_X(E, nc_blk, XH_ug, Xa_g, 1);
            s7_en_absform(&Qh, E, zE, Xa_g, 0, d0, d1, d2, NULL);

            for (int g = 0; g < NG; g++) {
                const mb_t *Ug = &U_all[(size_t)g * ug_stride];
                s7_en_prep_X(E, nc_blk, Ug, X_g, 0);
                s7_en_form_point(E, &R_v[g], &q_v[g], X_g, F0, rk0, F1, rk1, F2, rk2, &wt[g], Qs);

                s7_eval_word_scalars(dop, &R_v[g], &q_v[g], z_nd, za_nd);
                s7_en_prep_X(E, nc_blk, Ug, Xa_g, 1);
                s7_en_absform(&qr_g, E, za_nd, Xa_g, 0, d0, d1, d2, NULL);
                mb_fma(&Qr, &wt[g], &qr_g);
            }
            mb_mul(&t1, &two_b, &EL_meas); mb_mul(&t1, &t1, &Qh);
            mb_mul(&err1, &t1, &ctx->REM_b); mb_fma(&err1, &Qr, &zm);
        }

        s7_lam_up_mpfr(&lf, kop->nr, Qs);
        mb_add(&up, &lf, &err1);
        s7_vol_prim(&t1, &bc); s7_vol_prim(&t2, a_e); mb_sub(&t1, &t1, &t2);
        mb_mul(&vol_e, &pi2, &t1);
        mb_mul(&t1, &vol_e, &Vy); mb_mul(&t1, &t1, &up);
        mb_sqrt(&ctx->val_e_arr[e], &t1);
    }

    mb_clear(&bc); mb_clear(&ke_b); mb_clear(&ke2_b); mb_clear(&b2); mb_clear(&jac); mb_clear(&th);
    mb_clear(&R_ov_s); mb_clear(&R2_ov_s2); mb_clear(&inv_s3); mb_clear(&pw);
    mb_clear(&f0); mb_clear(&f1); mb_clear(&f2); mb_clear(&vy); mb_clear(&vyy); mb_clear(&vs);
    mb_clear(&vss); mb_clear(&two_th_b); mb_clear(&four_th_b); mb_clear(&p0); mb_clear(&p1); mb_clear(&p2);
    mb_clear(&F0_m); mb_clear(&F1_m); mb_clear(&F2_m);
    mb_clear(&smin_e); mb_clear(&smax_e); mb_clear(&Rmin_e); mb_clear(&Rmax_e);
    mb_clear(&cmin_e); mb_clear(&cmax_e); mb_clear(&qmin_e); mb_clear(&qmax_e); mb_clear(&EL_meas);
    mb_clear(&Rmax_smin); mb_clear(&Rmax_smin2); mb_clear(&inv_smin3); mb_clear(&th_e);
    mb_clear(&Qh); mb_clear(&Qr); mb_clear(&Vy); mb_clear(&err1); mb_clear(&lf); mb_clear(&up);
    mb_clear(&vol_e); mb_clear(&qr_g); mb_clear(&c_best); mb_clear(&zm);

    for (int i = 0; i < 16; i++) {
        mb_clear(&d0[i]);
        for (int j = 0; j < 16; j++) { mcb_clear(&Qs[i][j]); mb_clear(&K0[i][j]); mb_clear(&F0[i][j]); }
    }
    for (int i = 0; i < 8; i++) {
        mb_clear(&d1[i]); mb_clear(&d2[i]);
        for (int j = 0; j < 8; j++) {
            mb_clear(&K1[i][j]); mb_clear(&K2[i][j]); mb_clear(&F1[i][j]); mb_clear(&F2[i][j]);
        }
    }
    for (int w = 0; w < S7_MAX_WORDS; w++) { mb_clear(&zE[w]); mb_clear(&z_nd[w]); mb_clear(&za_nd[w]); }
    for (int n = 0; n < S7_N; n++) { mb_clear(&u_n[n]); mb_clear(&w_n[n]); mb_clear(&co_k[n]); }
    for (int g = 0; g < NG; g++) {
        mb_clear(&sv[g]); mb_clear(&R_v[g]); mb_clear(&q_v[g]); mb_clear(&wt[g]);
        for (int o = 0; o < 3; o++)
            for (int n = 0; n < S7_N; n++) mb_clear(&tab_cut[o][g][n]);
    }
    s7_free_mb_arr(U_all, (size_t)NG * ug_stride);
    s7_free_mb_arr(XH_ug, ug_stride);
    s7_free_mb_arr(X_g, x_sz);
    s7_free_mb_arr(Xa_g, x_sz);
    mb_clear(&pi_b); mb_clear(&pi2); mb_clear(&one_b); mb_clear(&two_b);
    mb_clear(&four_b); mb_clear(&half_b); mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
    s7_en_panel_clear(E);
    free(E);
    return NULL;
}

static inline void *s7_en_mt_thread_entry(void *arg) {
    s7_en_mt_worker(arg);
    mb_ws_clear();
    return NULL;
}

static inline void s7_certify_panel_energy_mpfr(mb_t *Sj_out,
                                                const s7_tables_t *tb,
                                                const s7_en_kind_op_t *kop,
                                                const mb_t *sp,
                                                int nb, const int *blk_l, const int *blk_M, const int *blk_ib,
                                                const int *blk_mu,
                                                int nst, const mb_t *ed,
                                                const mb_t t_nodes[8], const mb_t w_nodes[8],
                                                const mb_t *U_keep,
                                                int n_threads) {
    s7_en_mt_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.tb = tb; ctx.kop = kop; ctx.sp = sp; ctx.nb = nb; ctx.nst = nst;
    ctx.blk_l = blk_l; ctx.blk_M = blk_M; ctx.blk_ib = blk_ib; ctx.blk_mu = blk_mu;
    ctx.ed = ed; ctx.t_nodes = t_nodes; ctx.w_nodes = w_nodes; ctx.U_keep = U_keep;

    mb_t tor_thr, half_b, Sj, t1;
    mb_init(&tor_thr); mb_init(&half_b); mb_init(&Sj); mb_init(&t1);
    mb_init(&ctx.SM); mb_init(&ctx.SA); mb_init(&ctx.ST); mb_init(&ctx.REM_b);
    mb_set_frac_si(&half_b, 1, 2);
    mb_set_si(&t1, S7_SMAX2_BOLT); mb_sqrt(&ctx.SM, &t1);
    mb_set_si(&tor_thr, S7_TORUS_T0);
    mb_set_si(&ctx.SA, 1); mb_set_si(&ctx.ST, 0);

    s7_shell_t shells[80];
    ctx.is_late = mb_gt_strict(&t_nodes[0], &tor_thr);
    if (ctx.is_late) {
        double t1_d = mpfr_get_d(t_nodes[0].mid, MPFR_RNDN);
        double ka_d = 2.0 * t1_d * (2.0 * 3.141592653589793 / (double)S7_PER_BOLT)
                                 * (2.0 * 3.141592653589793 / (double)S7_PER_BOLT);
        int mmax = (int)(40.0 / ka_d);
        if (mmax < 2) mmax = 2;
        if (mmax > 60) mmax = 60;
        ctx.ns = s7_build_shells(mmax, kop->dop, shells, 80);
        s7_lattice_sums_mpfr(&t_nodes[0], mmax, shells, ctx.ns, &ctx.SA, &ctx.ST);
        ctx.use_48 = (mmax <= 10) ? 1 : 0;
        ctx.shells = shells;
    }

    ctx.NG = ctx.use_48 ? S7_G48 : S7_G;
    ctx.GX_base = ctx.use_48 ? tb->gx48 : tb->gx24;
    ctx.GW_base = ctx.use_48 ? tb->gw48 : tb->gw24;
    mb_set_frac_si(&ctx.REM_b, 256, 45);
    for (int i = 0; i < 2 * ctx.NG; i++) mb_mul(&ctx.REM_b, &ctx.REM_b, &half_b);
    for (int k = 0; k < S7_N; k++) {
        mb_init(&ctx.w_p0[k]); mb_init(&ctx.w_p1[k]); mb_init(&ctx.w_p2[k]);
        long p2k = 1L << k;
        mb_set_si(&ctx.w_p0[k], p2k);
        mb_set_frac_si(&ctx.w_p1[k], 2L * k * p2k, 3L);
        mb_set_frac_si(&ctx.w_p2[k], 8L * k * (k - 1L) * p2k, 9L);
    }
    for (int e = 0; e < nst; e++) { mb_init(&ctx.val_e_arr[e]); mb_set_si(&ctx.val_e_arr[e], 0); }

    ctx.next_e = 0;
    pthread_mutex_init(&ctx.mtx, NULL);
    int nt = (n_threads > nst) ? nst : n_threads;
    if (nt <= 1) {
        s7_en_mt_worker(&ctx);
    } else {
        if (nt > 32) nt = 32;
        pthread_t th[32];
        pthread_attr_t attr;
        pthread_attr_init(&attr);
        pthread_attr_setstacksize(&attr, 16U * 1024U * 1024U);
        for (int t = 0; t < nt; t++) {
            int rc = pthread_create(&th[t], &attr, s7_en_mt_thread_entry, &ctx);
            iv_require(rc == 0, "pthread_create s7_certify_panel_energy_mpfr");
        }
        pthread_attr_destroy(&attr);
        for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);
    }
    pthread_mutex_destroy(&ctx.mtx);

    /* Deterministic element summation in exact e = 0 .. nst - 1 order */
    mb_set_si(&Sj, 0);
    for (int e = 0; e < nst; e++) {
        mb_add(&Sj, &Sj, &ctx.val_e_arr[e]);
        mb_clear(&ctx.val_e_arr[e]);
    }
    mb_up_point(Sj_out, &Sj);

    for (int k = 0; k < S7_N; k++) {
        mb_clear(&ctx.w_p0[k]); mb_clear(&ctx.w_p1[k]); mb_clear(&ctx.w_p2[k]);
    }
    if (ctx.is_late) s7_free_shells(shells, ctx.ns);
    mb_clear(&ctx.SM); mb_clear(&ctx.SA); mb_clear(&ctx.ST); mb_clear(&ctx.REM_b);
    mb_clear(&tor_thr); mb_clear(&half_b); mb_clear(&Sj); mb_clear(&t1);
}

#endif /* G2_STEP07_ENERGY_EVAL_MPFR_H */
