#ifndef G2_STEP07_COL_CERT_MPFR_H
#define G2_STEP07_COL_CERT_MPFR_H

/*
 * Step 7 Outward-Rounded 192-bit MPFR Column Residual, Contour Sum, and L2 Norm
 * Certifier (Zero Per-Gauss-Point Heap Allocations, Zero Binary64 Heuristics).
 */

#include "step07_harmonic_tails_mpfr.h"

static inline void s7_certify_block_cols(const s7_mesh_t *P, const s7_block_t *bl,
                                         const mcb_t *u_cand,
                                         int has_P, const mb_t *P_coeff,
                                         const mb_t h_val[S7_MAX_NE][S7_N],
                                         const mb_t *h_l2, const mb_t *h_lam,
                                         mb_t *U_out,
                                         mb_t e0[3][9], mb_t eL[3][9], mb_t nrm[3][9],
                                         mb_t *harm_off_out) {
    const int nc = P->nc, ne = P->ne;
    const s7_tables_t *tb = P->tb;

    mb_t R_res[S7_NZ][3], X_br[S7_NZ][3], X0_br[S7_NZ][3];
    mb_t *um = (mb_t *)calloc((size_t)(S7_NZ * ne * nc * nc), sizeof(mb_t));
    iv_require(um != NULL, "calloc um");
    for (size_t i = 0; i < (size_t)(S7_NZ * ne * nc * nc); i++) mb_init(&um[i]);
    for (int zk = 0; zk < S7_NZ; zk++)
        for (int c0 = 0; c0 < 3; c0++) {
            mb_init(&R_res[zk][c0]); mb_init(&X_br[zk][c0]); mb_init(&X0_br[zk][c0]);
            mb_set_si(&R_res[zk][c0], 0); mb_set_si(&X_br[zk][c0], 0); mb_set_si(&X0_br[zk][c0], 0);
        }

    long mm = 0, Amax = 0, Bmax = 0, Cmax = 0;
    for (int c = 0; c < nc; c++) {
        if (bl->m[c] > mm) mm = bl->m[c];
        if (labs(bl->A[c]) > Amax) Amax = labs(bl->A[c]);
        if (labs(bl->B[c]) > Bmax) Bmax = labs(bl->B[c]);
        if (labs(bl->C[c]) > Cmax) Cmax = labs(bl->C[c]);
    }
    mb_t Hmax, Vs, one_b, two_b, three_b, four_b, pi_b, pi2, b2, c18, t1, t2, t3;
    mb_init(&Hmax); mb_init(&Vs);
    mb_init(&one_b); mb_init(&two_b); mb_init(&three_b); mb_init(&four_b);
    mb_init(&pi_b); mb_init(&pi2); mb_init(&b2); mb_init(&c18);
    mb_init(&t1); mb_init(&t2); mb_init(&t3);
    mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&three_b, 3); mb_set_si(&four_b, 4);
    mb_set_frac_si(&c18, 9, 5);
    mb_pi(&pi_b); mb_mul(&pi2, &pi_b, &pi_b);
    mb_mul(&b2, &P->b, &P->b);
    mb_set_si(&Hmax, 0);
    for (int c = 0; c < nc; c++) {
        mb_set_si(&t1, 0);
        for (int d = 0; d < nc; d++) {
            mb_abs_up(&t2, &bl->H[c][d]); mb_add(&t1, &t1, &t2);
        }
        mb_max(&Hmax, &Hmax, &t1);
    }
    long lp2 = (long)bl->l + 2L;
    mb_set_si(&Vs, 8L * lp2 * lp2 + 20L * lp2 + 24L);

    for (int zk = 0; zk < S7_NZ; zk++) {
        size_t base_zk = (size_t)zk * (size_t)(ne * nc * S7_N * nc);
        for (int e = 0; e < ne; e++) {
            for (int c = 0; c < nc; c++) {
                for (int c0 = 0; c0 < nc; c0++) {
                    mb_t *dst = &um[((zk * ne + e) * nc + c) * nc + c0];
                    mb_set_si(dst, 0);
                    if (!bl->live[c] || !bl->live[c0]) continue;
                    for (int n = 0; n < S7_N; n++) {
                        const mcb_t *un = &u_cand[base_zk + ((e * nc + c) * S7_N + n) * nc + c0];
                        mcb_abs_up(&t1, un);
                        mb_max(dst, dst, &t1);
                    }
                }
            }
        }
    }

    mb_t Vm_e[S7_MAX_NE], kin_e[S7_MAX_NE], Vm0, kin0, rem0_fac;
    for (int m = 0; m < ne - 1; m++) {
        mb_init(&Vm_e[m]); mb_init(&kin_e[m]);
        mb_set_si(&t1, 4L * mm * mm); mb_mul(&Vm_e[m], &t1, &P->ell_q[m]);
        mb_set_si(&t1, Amax); mb_fma(&Vm_e[m], &t1, &P->ell_r2[m]);
        mb_set_si(&t1, Bmax); mb_fma(&Vm_e[m], &t1, &P->ell_f[m]);
        mb_set_si(&t1, Cmax); mb_fma(&Vm_e[m], &t1, &P->ell_r6[m]);
        mb_fma(&Vm_e[m], &Hmax, &P->ell_h[m]);

        mb_mul(&t1, &P->k[m], &P->k[m]); mb_mul(&t1, &t1, &P->ell_al[m]); mb_mul(&kin_e[m], &t1, &P->P2_b);
        mb_mul(&t1, &P->ell_be[m], &P->k[m]); mb_fma(&kin_e[m], &t1, &P->P1_b);
    }
    mb_init(&Vm0); mb_init(&kin0); mb_init(&rem0_fac);
    {
        mb_t R2_3, by;
        mb_init(&R2_3); mb_init(&by);
        mb_mul(&t2, &P->el0_R2, &P->el0_R2); mb_mul(&R2_3, &t2, &P->el0_R2);
        mb_mul(&by, &b2, &P->el0_y);

        mb_mul(&t1, &three_b, &by); mb_add(&t1, &t1, &four_b);
        mb_set_si(&t3, mm * mm); mb_mul(&t1, &t1, &t3);
        mb_mul(&t3, &P->el0_R22, &P->el0_R2); mb_div(&Vm0, &t1, &t3);

        mb_set_si(&t1, Amax + 2L * mm); mb_div(&t1, &t1, &P->el0_R2); mb_add(&Vm0, &Vm0, &t1);
        mb_add(&t1, &two_b, &by); mb_mul(&t1, &t1, &by);
        mb_set_si(&t3, Bmax); mb_mul(&t1, &t1, &t3);
        mb_set_si(&t3, Cmax); mb_add(&t1, &t1, &t3);
        mb_div(&t1, &t1, &R2_3); mb_add(&Vm0, &Vm0, &t1);

        mb_max(&t1, &one_b, &P->el0_y); mb_mul(&t1, &t1, &P->b); mb_mul(&t1, &t1, &Hmax);
        mb_add(&t3, &two_b, &by); mb_sqrt(&t3, &t3); mb_mul(&t1, &t1, &t3);
        mb_div(&t1, &t1, &t2); mb_add(&Vm0, &Vm0, &t1);

        mb_set_si(&t1, 8L * mm + 8L); mb_mul(&t1, &t1, &P->el0_al); mb_div(&t1, &t1, &b2);
        mb_set_si(&t3, 8); mb_mul(&t3, &t3, &P->el0_y); mb_div(&t3, &t3, &P->el0_R2);
        mb_add(&t1, &t1, &t3); mb_mul(&kin0, &t1, &P->P1_b);
        mb_set_si(&t1, 16); mb_mul(&t1, &t1, &P->el0_al); mb_mul(&t1, &t1, &P->el0_y);
        mb_div(&t1, &t1, &b2); mb_fma(&kin0, &t1, &P->P2_b);

        mb_set_frac_si(&t1, 1, 4); mb_mul(&t1, &t1, &b2); mb_mul(&t1, &t1, &P->QREM_b);
        mb_add(&t3, &one_b, &by); mb_mul(&t1, &t1, &t3);
        mb_max(&t3, &one_b, &P->el0_y);
        for (long p = 0; p < mm; p++) mb_mul(&t1, &t1, &t3);
        mb_sqrt(&t1, &t1); mb_mul(&rem0_fac, &c18, &t1);
        mb_clear(&R2_3); mb_clear(&by);
    }

    mb_t (*V_eg)[S7_G48][3] = (mb_t (*)[S7_G48][3])calloc((size_t)(ne - 1), sizeof(*V_eg));
    mb_t V0_eff[S7_G48][3], yw0[S7_G48][3];
    iv_require(V_eg != NULL, "calloc V_eg");
    for (int m = 0; m < ne - 1; m++) {
        for (int g = 0; g < S7_G48; g++) {
            for (int c = 0; c < nc; c++) {
                mb_init(&V_eg[m][g][c]);
                mb_set_si(&t1, bl->m[c] * bl->m[c]); mb_mul(&V_eg[m][g][c], &t1, &P->fg_q[m][g]);
                mb_set_si(&t1, bl->A[c]); mb_fma(&V_eg[m][g][c], &t1, &P->fg_r2[m][g]);
                mb_set_si(&t1, bl->B[c]); mb_fma(&V_eg[m][g][c], &t1, &P->fg_f[m][g]);
                mb_set_si(&t1, bl->C[c]); mb_fma(&V_eg[m][g][c], &t1, &P->fg_r6[m][g]);
            }
        }
    }
    for (int g = 0; g < S7_G48; g++) {
        for (int c = 0; c < nc; c++) {
            mb_init(&V0_eff[g][c]); mb_init(&yw0[g][c]);
            mb_set_si(&t1, bl->m[c] * bl->m[c]); mb_mul(&t2, &t1, &P->f0_vm[g]);
            mb_set_si(&t1, bl->A[c]); mb_fma(&t2, &t1, &P->f0_r2[g]);
            mb_set_si(&t1, bl->B[c]); mb_fma(&t2, &t1, &P->f0_f[g]);
            mb_set_si(&t1, bl->C[c]); mb_fma(&t2, &t1, &P->f0_r6[g]);
            mb_set_si(&t1, 2L * bl->m[c]); mb_mul(&t1, &t1, &P->f0_r2[g]);
            mb_sub(&V0_eff[g][c], &t1, &t2);
            mb_set(&yw0[g][c], &P->W0[g]);
            for (long p = 0; p < bl->m[c]; p++) mb_mul(&yw0[g][c], &yw0[g][c], &P->yg[g]);
        }
    }

    /* Hoisted reusable workspace for Panel.bound across all (zk, c0, e, g) */
    mb_t u_re[3][S7_N], u_im[3][S7_N], r2_acc, rem_sq, eg_r2, rem0, rem_e;
    mb_t j0_arr[S7_MAX_NE], j1_arr[S7_MAX_NE], rl, dummy0, z0_b, xL0, x00, xL1, x01;
    mcb_t U0[3], K_u[3], Y0[3], K0_u[3], Km_u[3], z_m_V, rc, lv, rv, ld, rd, dj0, dj1, num_c;
    for (int c = 0; c < 3; c++) {
        mcb_init(&U0[c]); mcb_init(&K_u[c]);
        mcb_init(&Y0[c]); mcb_init(&K0_u[c]); mcb_init(&Km_u[c]);
        for (int n = 0; n < S7_N; n++) { mb_init(&u_re[c][n]); mb_init(&u_im[c][n]); }
    }
    mb_init(&r2_acc); mb_init(&rem_sq); mb_init(&eg_r2); mb_init(&rem0); mb_init(&rem_e);
    mb_init(&rl); mb_init(&dummy0); mb_init(&z0_b); mb_set_si(&z0_b, 0);
    mb_init(&xL0); mb_init(&x00); mb_init(&xL1); mb_init(&x01);
    for (int e = 0; e < ne; e++) { mb_init(&j0_arr[e]); mb_init(&j1_arr[e]); }
    mcb_init(&z_m_V); mcb_init(&rc); mcb_init(&lv); mcb_init(&rv);
    mcb_init(&ld); mcb_init(&rd); mcb_init(&dj0); mcb_init(&dj1); mcb_init(&num_c);

    for (int zk = 0; zk < S7_NZ; zk++) {
        size_t base_zk = (size_t)zk * (size_t)(ne * nc * S7_N * nc);
        for (int c0 = 0; c0 < nc; c0++) {
            if (!bl->live[c0]) continue;
            mb_set_si(&r2_acc, 0); mb_set_si(&rem_sq, 0);

            for (int e = 1; e < ne; e++) {
                int m = e - 1;
                for (int c = 0; c < nc; c++) {
                    if (!bl->live[c]) continue;
                    for (int n = 0; n < S7_N; n++) {
                        const mcb_t *un = &u_cand[base_zk + ((e * nc + c) * S7_N + n) * nc + c0];
                        mb_set(&u_re[c][n], &un->re);
                        mb_set(&u_im[c][n], &un->im);
                    }
                }
                for (int g = 0; g < S7_G48; g++) {
                    for (int c = 0; c < nc; c++) {
                        if (bl->live[c]) {
                            mb_dot_balls(&U0[c].re, S7_N, tb->E48[0][g], 1, u_re[c], 1);
                            mb_dot_balls(&U0[c].im, S7_N, tb->E48[0][g], 1, u_im[c], 1);
                            mb_dot_balls(&K_u[c].re, S7_N, P->Ke[m][g], 1, u_re[c], 1);
                            mb_dot_balls(&K_u[c].im, S7_N, P->Ke[m][g], 1, u_im[c], 1);
                        }
                    }
                    mb_set_si(&eg_r2, 0);
                    for (int c = 0; c < nc; c++) {
                        if (!bl->live[c]) continue;
                        mb_sub(&z_m_V.re, &P->z[zk].re, &V_eg[m][g][c]);
                        mb_set(&z_m_V.im, &P->z[zk].im);
                        mcb_mul(&rc, &z_m_V, &U0[c]);
                        mcb_add(&rc, &rc, &K_u[c]);
                        for (int d = 0; d < nc; d++) {
                            if (bl->H_d[c][d] != 0.0 && bl->live[d]) {
                                mb_mul(&t1, &bl->H[c][d], &P->fg_h[m][g]);
                                mb_mul(&t2, &t1, &U0[d].re); mb_sub(&rc.re, &rc.re, &t2);
                                mb_mul(&t2, &t1, &U0[d].im); mb_sub(&rc.im, &rc.im, &t2);
                            }
                        }
                        if (has_P && c == 0 && c0 == 0) {
                            mb_mul(&t1, &P->fg_r2[m][g], &P->fg_r2[m][g]);
                            mb_fma(&rc.re, P_coeff, &t1);
                        }
                        mb_abs_up(&t1, &rc.re); mb_fma(&eg_r2, &t1, &t1);
                        mb_abs_up(&t1, &rc.im); mb_fma(&eg_r2, &t1, &t1);
                    }
                    mb_fma(&r2_acc, &P->W[m][g], &eg_r2);
                }
                mb_set_si(&t1, 0);
                for (int c = 0; c < nc; c++) mb_add(&t1, &t1, &um[((zk * ne + e) * nc + c) * nc + c0]);
                mb_add(&t2, &P->z_abs[zk], &Vm_e[m]);
                mb_mul(&t2, &t2, &P->P0_b);
                mb_add(&t2, &t2, &kin_e[m]);
                mb_mul(&t2, &t2, &t1);
                if (has_P && c0 == 0) {
                    mb_mul(&t3, &P->ell_r2[m], &P->ell_r2[m]);
                    mb_fma(&t2, P_coeff, &t3);
                }
                mb_mul(&t2, &t2, &t2);
                mb_mul(&t3, &P->hw[m], &P->ell_w[m]);
                mb_mul(&t3, &t3, &P->QREM_b);
                mb_fma(&rem_sq, &t3, &t2);
            }

            for (int c = 0; c < nc; c++) {
                if (!bl->live[c]) continue;
                for (int n = 0; n < S7_N; n++) {
                    const mcb_t *un = &u_cand[base_zk + ((0 * nc + c) * S7_N + n) * nc + c0];
                    mb_set(&u_re[c][n], &un->re);
                    mb_set(&u_im[c][n], &un->im);
                }
            }
            for (int g = 0; g < S7_G48; g++) {
                for (int c = 0; c < nc; c++) {
                    if (bl->live[c]) {
                        mb_dot_balls(&Y0[c].re, S7_N, tb->E48[0][g], 1, u_re[c], 1);
                        mb_dot_balls(&Y0[c].im, S7_N, tb->E48[0][g], 1, u_im[c], 1);
                        mb_dot_balls(&K0_u[c].re, S7_N, P->K0_base[g], 1, u_re[c], 1);
                        mb_dot_balls(&K0_u[c].im, S7_N, P->K0_base[g], 1, u_im[c], 1);
                        if (bl->m[c] != 0) {
                            mb_dot_balls(&Km_u[c].re, S7_N, P->K0_m[g], 1, u_re[c], 1);
                            mb_dot_balls(&Km_u[c].im, S7_N, P->K0_m[g], 1, u_im[c], 1);
                        }
                    }
                }
                for (int c = 0; c < nc; c++) {
                    if (!bl->live[c]) continue;
                    mb_add(&z_m_V.re, &P->z[zk].re, &V0_eff[g][c]);
                    mb_set(&z_m_V.im, &P->z[zk].im);
                    mcb_mul(&rc, &z_m_V, &Y0[c]);
                    mcb_add(&rc, &rc, &K0_u[c]);
                    if (bl->m[c] != 0) {
                        mb_set_si(&t1, bl->m[c]);
                        mb_fma(&rc.re, &t1, &Km_u[c].re);
                        mb_fma(&rc.im, &t1, &Km_u[c].im);
                    }
                    for (int d = 0; d < nc; d++) {
                        if (bl->H_d[c][d] != 0.0 && bl->live[d]) {
                            iv_require(labs(bl->m[c] - bl->m[d]) == 1, "|m_c - m_d| != 1");
                            const mb_t *hf = (bl->m[d] > bl->m[c]) ? &P->f0_hu[g] : &P->f0_hd[g];
                            mb_mul(&t1, &bl->H[c][d], hf);
                            mb_mul(&t2, &t1, &Y0[d].re); mb_sub(&rc.re, &rc.re, &t2);
                            mb_mul(&t2, &t1, &Y0[d].im); mb_sub(&rc.im, &rc.im, &t2);
                        }
                    }
                    if (has_P && c == 0 && c0 == 0) {
                        mb_mul(&t1, &P->f0_r2[g], &P->f0_r2[g]);
                        mb_fma(&rc.re, P_coeff, &t1);
                    }
                    mb_abs_up(&t1, &rc.re); mb_mul(&t1, &t1, &t1);
                    mb_abs_up(&t2, &rc.im); mb_fma(&t1, &t2, &t2);
                    mb_fma(&r2_acc, &yw0[g][c], &t1);
                }
            }

            mb_sqrt(&rem_e, &rem_sq); mb_mul(&rem_e, &rem_e, &c18);
            mb_set_si(&t1, 0);
            for (int c = 0; c < nc; c++) mb_add(&t1, &t1, &um[((zk * ne + 0) * nc + c) * nc + c0]);
            mb_add(&t2, &P->z_abs[zk], &Vm0);
            mb_mul(&t2, &t2, &P->P0_b);
            mb_add(&t2, &t2, &kin0);
            mb_mul(&t2, &t2, &t1);
            if (has_P && c0 == 0) {
                mb_mul(&t3, &P->el0_R2, &P->el0_R2);
                mb_div(&t3, P_coeff, &t3);
                mb_add(&t2, &t2, &t3);
            }
            mb_mul(&rem0, &rem0_fac, &t2);

            for (int e = 0; e < ne; e++) {
                mb_set_si(&j0_arr[e], 0); mb_set_si(&j1_arr[e], 0);
                for (int c = 0; c < nc; c++) {
                    if (!bl->live[c]) continue;
                    mcb_set(&lv, &u_cand[base_zk + ((e * nc + c) * S7_N + 0) * nc + c0]);
                    for (int n = 0; n < S7_N; n++) {
                        const mcb_t *un = &u_cand[base_zk + ((e * nc + c) * S7_N + n) * nc + c0];
                        mb_set(&u_re[0][n], &un->re); mb_set(&u_im[0][n], &un->im);
                    }
                    mb_dot_balls(&ld.re, S7_N, tb->dn[1][0], 1, u_re[0], 1);
                    mb_dot_balls(&ld.im, S7_N, tb->dn[1][0], 1, u_im[0], 1);
                    if (e == 0) {
                        mb_mul(&ld.re, &ld.re, &four_b);
                        mb_mul(&ld.im, &ld.im, &four_b);
                        mb_set_si(&t1, bl->m[c]);
                        mb_fma(&ld.re, &t1, &lv.re);
                        mb_fma(&ld.im, &t1, &lv.im);
                        mb_div(&ld.re, &ld.re, &P->b);
                        mb_div(&ld.im, &ld.im, &P->b);
                    } else {
                        mb_mul(&ld.re, &ld.re, &P->k[e - 1]);
                        mb_mul(&ld.im, &ld.im, &P->k[e - 1]);
                    }
                    mb_set_si(&rv.re, 0); mb_set_si(&rv.im, 0);
                    mb_set_si(&rd.re, 0); mb_set_si(&rd.im, 0);
                    if (e < ne - 1) {
                        mcb_set(&rv, &u_cand[base_zk + (((e + 1) * nc + c) * S7_N + (S7_N - 1)) * nc + c0]);
                        for (int n = 0; n < S7_N; n++) {
                            const mcb_t *un = &u_cand[base_zk + (((e + 1) * nc + c) * S7_N + n) * nc + c0];
                            mb_set(&u_re[0][n], &un->re); mb_set(&u_im[0][n], &un->im);
                        }
                        mb_dot_balls(&rd.re, S7_N, tb->dn[1][S7_N - 1], 1, u_re[0], 1);
                        mb_dot_balls(&rd.im, S7_N, tb->dn[1][S7_N - 1], 1, u_im[0], 1);
                        mb_mul(&rd.re, &rd.re, &P->k[e]);
                        mb_mul(&rd.im, &rd.im, &P->k[e]);
                    } else if (has_P && c == 0 && c0 == 0) {
                        mb_mul(&t1, &P->ed[ne], &P->ed[ne]); mb_add(&t1, &t1, &one_b);
                        mb_mul(&t2, &t1, &t1);
                        mb_div(&num_c.re, P_coeff, &t2); mb_neg(&num_c.re, &num_c.re);
                        mb_set_si(&num_c.im, 0);
                        mcb_div(&rv, &num_c, &P->z[zk]);
                        mb_mul(&t2, &t2, &t1);
                        mb_mul(&t3, &four_b, P_coeff); mb_mul(&t3, &t3, &P->ed[ne]);
                        mb_div(&num_c.re, &t3, &t2);
                        mcb_div(&rd, &num_c, &P->z[zk]);
                    }
                    mcb_sub(&dj0, &rv, &lv);
                    mcb_sub(&dj1, &rd, &ld);
                    if (e == P->ip - 1 && c == c0) mb_sub(&dj1.re, &dj1.re, &P->jump);
                    mcb_abs_up(&t1, &dj0); mb_add(&j0_arr[e], &j0_arr[e], &t1);
                    mcb_abs_up(&t1, &dj1); mb_add(&j1_arr[e], &j1_arr[e], &t1);
                }
            }
            s7_ext_bound(P, j0_arr, j1_arr, &P->z_abs[zk], &Vs, 0, &rl, &dummy0);
            s7_ext_bound(P, j0_arr, j1_arr, &z0_b, &Vs, 0, &xL0, &x00);
            s7_ext_bound(P, j0_arr, j1_arr, &z0_b, &Vs, 1, &xL1, &x01);

            mb_sqrt(&t1, &r2_acc);
            mb_add(&t1, &t1, &rem_e); mb_add(&t1, &t1, &rem0); mb_add(&t1, &t1, &rl);
            mb_up_point(&R_res[zk][c0], &t1);
            mb_add(&t1, &xL0, &xL1); mb_up_point(&X_br[zk][c0], &t1);
            mb_add(&t1, &x00, &x01); mb_up_point(&X0_br[zk][c0], &t1);
        }
    }

    for (int c = 0; c < 3; c++) {
        mcb_clear(&U0[c]); mcb_clear(&K_u[c]);
        mcb_clear(&Y0[c]); mcb_clear(&K0_u[c]); mcb_clear(&Km_u[c]);
    }
    mb_clear(&r2_acc); mb_clear(&rem_sq); mb_clear(&eg_r2); mb_clear(&rem0); mb_clear(&rem_e);
    mb_clear(&rl); mb_clear(&dummy0); mb_clear(&xL0); mb_clear(&x00); mb_clear(&xL1); mb_clear(&x01);
    for (int e = 0; e < ne; e++) { mb_clear(&j0_arr[e]); mb_clear(&j1_arr[e]); }
    mcb_clear(&z_m_V); mcb_clear(&rc); mcb_clear(&lv); mcb_clear(&rv);
    mcb_clear(&ld); mcb_clear(&rd); mcb_clear(&dj0); mcb_clear(&dj1); mcb_clear(&num_c);

    /* Panel.finish */
    mcb_t ck[S7_NK][9], om_t0, zt, ezt;
    mb_t ac[S7_NK][9], dist_z[S7_NK], Cz[S7_NK], two_ov_pi2;
    mb_init(&two_ov_pi2); mb_div(&two_ov_pi2, &two_b, &pi2);
    mcb_init(&om_t0); mcb_init(&zt); mcb_init(&ezt);
    for (int k = 0; k < S7_NK; k++) {
        mb_init(&dist_z[k]); mb_init(&Cz[k]);
        iv_t zr_iv; iv_init(&zr_iv); mb_to_iv(&zr_iv, &P->z[k].re);
        if (mpfr_sgn(zr_iv.hi) < 0) {
            mcb_abs_lo(&dist_z[k], &P->z[k]);
            mb_set_si(&Cz[k], 1);
        } else {
            mb_abs_lo(&dist_z[k], &P->z[k].im);
            mb_div(&Cz[k], &P->z_abs[k], &dist_z[k]);
        }
        iv_require(mb_gt_zero(&dist_z[k]), "dist(z_k, [0,inf)) <= 0");
        iv_clear(&zr_iv);

        mb_div(&om_t0.re, &tb->ct.OM[k].re, &P->t0);
        mb_div(&om_t0.im, &tb->ct.OM[k].im, &P->t0);
        for (int i = 0; i < 9; i++) {
            mcb_init(&ck[k][i]); mb_init(&ac[k][i]);
            mb_mul(&zt.re, &tb->ct.Z[k].re, &tb->ct.tau[i]);
            mb_mul(&zt.im, &tb->ct.Z[k].im, &tb->ct.tau[i]);
            mcb_exp(&ezt, &zt);
            mcb_mul(&ck[k][i], &om_t0, &ezt);
            mcb_abs_up(&t1, &ck[k][i]);
            mb_mul(&ac[k][i], &two_ov_pi2, &t1);
            mb_up_point(&ac[k][i], &ac[k][i]);
        }
    }
    mcb_clear(&om_t0); mcb_clear(&zt); mcb_clear(&ezt);

    mb_t (*eta)[3][9] = (mb_t (*)[3][9])calloc((size_t)ne, sizeof(*eta));
    iv_require(eta != NULL, "calloc eta");
    for (int e = 0; e < ne; e++)
        for (int c0 = 0; c0 < 3; c0++)
            for (int i = 0; i < 9; i++) { mb_init(&eta[e][c0][i]); mb_set_si(&eta[e][c0][i], 0); }

    mb_t max_rad_c, acc_u;
    mb_init(&max_rad_c); mb_init(&acc_u);
    for (int e = 0; e < ne; e++) {
        for (int c = 0; c < nc; c++) {
            for (int c0 = 0; c0 < nc; c0++) {
                for (int i = 0; i < 9; i++) {
                    mb_set_si(&max_rad_c, 0);
                    for (int n = 0; n < S7_N; n++) {
                        mb_set_si(&acc_u, 0);
                        if (bl->live[c] && bl->live[c0]) {
                            for (int k = 0; k < S7_NK; k++) {
                                size_t bzk = (size_t)k * (size_t)(ne * nc * S7_N * nc);
                                const mcb_t *uk = &u_cand[bzk + ((e * nc + c) * S7_N + n) * nc + c0];
                                mb_mul(&t1, &ck[k][i].im, &uk->im);
                                mb_mul(&t2, &ck[k][i].re, &uk->re);
                                mb_sub(&t1, &t1, &t2);
                                mb_add(&acc_u, &acc_u, &t1);
                            }
                            mb_mul(&acc_u, &acc_u, &two_ov_pi2);
                        }
                        mb_t *dst = &U_out[(((e * nc + c) * S7_N + n) * nc + c0) * 9 + i];
                        mpfr_set(dst->mid, acc_u.mid, MPFR_RNDN);
                        mpfr_set_si(dst->rad, 0, MPFR_RNDU);
                        mpfr_set(t1.mid, acc_u.rad, MPFR_RNDU);
                        mpfr_set_si(t1.rad, 0, MPFR_RNDU);
                        mb_max(&max_rad_c, &max_rad_c, &t1);
                    }
                    mb_add(&eta[e][c0][i], &eta[e][c0][i], &max_rad_c);
                }
            }
        }
    }
    mb_clear(&max_rad_c); mb_clear(&acc_u);

    mb_t j1_kink[S7_MAX_NE], z_zero[S7_MAX_NE], p0_L0, p0_00, p1_L0, p1_00, pL_tot, p0_tot;
    for (int e = 0; e < ne; e++) {
        mb_init(&j1_kink[e]); mb_init(&z_zero[e]);
        mb_set_si(&j1_kink[e], 0); mb_set_si(&z_zero[e], 0);
    }
    mb_set(&j1_kink[P->ip - 1], &P->jump);
    mb_init(&p0_L0); mb_init(&p0_00); mb_init(&p1_L0); mb_init(&p1_00);
    mb_init(&pL_tot); mb_init(&p0_tot);
    s7_ext_bound(P, z_zero, j1_kink, &z0_b, &Vs, 0, &p0_L0, &p0_00);
    s7_ext_bound(P, z_zero, j1_kink, &z0_b, &Vs, 1, &p1_L0, &p1_00);
    mb_add(&pL_tot, &p0_L0, &p1_L0); mb_div(&pL_tot, &pL_tot, &pi2);
    mb_add(&p0_tot, &p0_00, &p1_00); mb_div(&p0_tot, &p0_tot, &pi2);
    for (int e = 0; e < ne; e++) { mb_clear(&j1_kink[e]); mb_clear(&z_zero[e]); }

    mb_t fac_e[S7_MAX_NE], k2_e[S7_MAX_NE];
    for (int e = 0; e < ne; e++) { mb_init(&fac_e[e]); mb_init(&k2_e[e]); }
    {
        long ml = (long)bl->l + 2L;
        mb_set_si(&t1, 2L * ml * ml + 40L * ml * ml + 60L); mb_mul(&fac_e[0], &t1, &P->RW0[0]);
        mb_set_si(&t1, (8L * ml + 8L) * 2L); mb_div(&t1, &t1, &b2);
        mb_set_si(&t2, 8); mb_add(&t1, &t1, &t2); mb_fma(&fac_e[0], &t1, &P->RW0[1]);
        mb_set_si(&t1, 32); mb_div(&t1, &t1, &b2); mb_fma(&fac_e[0], &t1, &P->RW0[2]);
        mb_set_si(&t1, ml + 4L); mb_div(&k2_e[0], &t1, &P->b);
        for (int e = 1; e < ne; e++) {
            int m = e - 1;
            mb_mul(&t1, &P->k[m], &P->k[m]); mb_mul(&t1, &t1, &two_b); mb_mul(&fac_e[e], &t1, &P->RW[2][m]);
            mb_mul(&t1, &three_b, &P->k[m]); mb_div(&t1, &t1, &P->ed[e]); mb_fma(&fac_e[e], &t1, &P->RW[1][m]);
            mb_mul(&t1, &P->ed[e], &P->ed[e]); mb_div(&t1, &Vs, &t1); mb_fma(&fac_e[e], &t1, &P->RW[0][m]);
            mb_set(&k2_e[e], &P->k[m]);
        }
    }

    mb_t j0r[S7_MAX_NE], j1r[S7_MAX_NE], j0b[S7_MAX_NE], j1b[S7_MAX_NE];
    for (int e = 0; e < ne; e++) {
        mb_init(&j0r[e]); mb_init(&j1r[e]); mb_init(&j0b[e]); mb_init(&j1b[e]);
    }
    mb_t xrL0, xr00, xrL1, xr01, xbL0, xb00, xbL1, xb01, acc0, accL, g_q, vsum;
    mb_init(&xrL0); mb_init(&xr00); mb_init(&xrL1); mb_init(&xr01);
    mb_init(&xbL0); mb_init(&xb00); mb_init(&xbL1); mb_init(&xb01);
    mb_init(&acc0); mb_init(&accL); mb_init(&g_q); mb_init(&vsum);

    for (int c0 = 0; c0 < nc; c0++) {
        for (int i = 0; i < 9; i++) {
            mb_set_si(&e0[c0][i], 0); mb_set_si(&eL[c0][i], 0); mb_set_si(&nrm[c0][i], 0);
        }
        if (!bl->live[c0]) continue;
        mb_set_si(&vsum, 0);
        for (int e = 0; e < ne; e++) {
            mb_set_si(&t1, 0);
            for (int c = 0; c < nc; c++) {
                const mb_t *u_ec = &um[((S7_NK * ne + e) * nc + c) * nc + c0];
                mb_fma(&t1, u_ec, u_ec);
            }
            mb_fma(&vsum, &P->vol[e], &t1);
        }
        mb_sqrt(&t1, &vsum); mb_mul(&g_q, &three_b, &t1);
        mb_add(&g_q, &g_q, &X0_br[S7_NK][c0]);
        mb_fma(&g_q, &R_res[S7_NK][c0], &P->t0);
        if (has_P && c0 == 0) {
            mb_mul(&t1, &P->ed[ne], &P->ed[ne]); mb_add(&t1, &t1, &one_b); mb_mul(&t1, &t1, &two_b);
            mb_mul(&t2, P_coeff, &P->t0); mb_div(&t2, &t2, &t1);
            mb_add(&g_q, &g_q, &t2);
        }
        mb_div(&g_q, &g_q, &pi2);

        for (int i = 0; i < 9; i++) {
            mb_set_si(&acc0, 0); mb_set_si(&accL, 0);
            for (int k = 0; k < S7_NK; k++) {
                mb_div(&t1, &R_res[k][c0], &dist_z[k]); mb_add(&t1, &t1, &X0_br[k][c0]);
                mb_fma(&acc0, &ac[k][i], &t1);
                mb_mul(&t1, &R_res[k][c0], &Cz[k]); mb_add(&t1, &t1, &X_br[k][c0]);
                mb_fma(&accL, &ac[k][i], &t1);
            }
            mb_mul(&t1, &g_q, &tb->ct.S1[i]); mb_div(&t1, &t1, &P->t0); mb_add(&acc0, &acc0, &t1);
            mb_mul(&t1, &tb->ct.cinf[i], &p0_tot); mb_div(&t1, &t1, &P->t0); mb_add(&acc0, &acc0, &t1);

            mb_mul(&t2, &P->t0, &P->t0);
            mb_mul(&t1, &g_q, &tb->ct.S2[i]); mb_div(&t1, &t1, &t2); mb_add(&accL, &accL, &t1);
            mb_div(&t1, &g_q, &P->t0); mb_add(&t1, &t1, &pL_tot);
            mb_mul(&t1, &t1, &tb->ct.cinf[i]); mb_div(&t1, &t1, &P->t0); mb_add(&accL, &accL, &t1);

            for (int e = 0; e < ne; e++) {
                const mb_t *et = &eta[e][c0][i];
                if (e == 0) mb_fma(&acc0, &P->RW0[0], et);
                else mb_fma(&acc0, &P->RW[0][e - 1], et);
                mb_fma(&accL, &fac_e[e], et);
                mb_set(&j0r[e], et);
                mb_mul(&t1, &P->d1_max, &k2_e[e]); mb_mul(&j1r[e], &t1, et);
            }
            for (int e = 0; e < ne; e++) {
                if (e + 1 < ne) { mb_set(&j0b[e], &j0r[e + 1]); mb_set(&j1b[e], &j1r[e + 1]); }
                else { mb_set_si(&j0b[e], 0); mb_set_si(&j1b[e], 0); }
            }
            s7_ext_bound(P, j0r, j1r, &z0_b, &Vs, 0, &xrL0, &xr00);
            s7_ext_bound(P, j0r, j1r, &z0_b, &Vs, 1, &xrL1, &xr01);
            s7_ext_bound(P, j0b, j1b, &z0_b, &Vs, 0, &xbL0, &xb00);
            s7_ext_bound(P, j0b, j1b, &z0_b, &Vs, 1, &xbL1, &xb01);
            mb_add(&acc0, &acc0, &xr00); mb_add(&acc0, &acc0, &xr01);
            mb_add(&acc0, &acc0, &xb00); mb_add(&acc0, &acc0, &xb01);
            mb_add(&accL, &accL, &xrL0); mb_add(&accL, &accL, &xrL1);
            mb_add(&accL, &accL, &xbL0); mb_add(&accL, &accL, &xbL1);
            mb_up_point(&e0[c0][i], &acc0);
            mb_up_point(&eL[c0][i], &accL);
        }
    }
    mb_clear(&xrL0); mb_clear(&xr00); mb_clear(&xrL1); mb_clear(&xr01);
    mb_clear(&xbL0); mb_clear(&xb00); mb_clear(&xbL1); mb_clear(&xb01);
    mb_clear(&acc0); mb_clear(&accL); mb_clear(&g_q); mb_clear(&vsum);
    for (int e = 0; e < ne; e++) {
        mb_clear(&j0r[e]); mb_clear(&j1r[e]); mb_clear(&j0b[e]); mb_clear(&j1b[e]);
    }

    /* Certified L2 norms[c0][i] of U_out (hoisted workspace) */
    mb_t a_quad, rem_n, um_e, mc, s_add;
    mb_init(&a_quad); mb_init(&rem_n); mb_init(&um_e); mb_init(&mc); mb_init(&s_add);
    for (int pass = 0; pass < (has_P ? 2 : 1); pass++) {
        for (int c0 = 0; c0 < nc; c0++) {
            if (!bl->live[c0]) continue;
            for (int i = 0; i < 9; i++) {
                if (pass == 1 && c0 != 0) continue;
                mb_set_si(&a_quad, 0); mb_set_si(&rem_n, 0);
                for (int e = 1; e < ne; e++) {
                    int m = e - 1;
                    mb_set_si(&um_e, 0);
                    for (int c = 0; c < nc; c++) {
                        if (!bl->live[c]) continue;
                        mb_set_si(&mc, 0);
                        for (int n = 0; n < S7_N; n++) {
                            mb_set(&u_re[0][n], &U_out[(((e * nc + c) * S7_N + n) * nc + c0) * 9 + i]);
                            mb_abs_up(&t1, &u_re[0][n]); mb_max(&mc, &mc, &t1);
                        }
                        mb_add(&um_e, &um_e, &mc);
                        for (int g = 0; g < S7_G48; g++) {
                            mb_dot_balls(&t1, S7_N, tb->E48[0][g], 1, u_re[0], 1);
                            mb_mul(&t1, &t1, &t1);
                            mb_fma(&a_quad, &P->W[m][g], &t1);
                        }
                    }
                    mb_mul(&t1, &P->P0_b, &um_e); mb_mul(&t1, &t1, &t1);
                    mb_mul(&t2, &P->hw[m], &P->ell_w[m]); mb_mul(&t2, &t2, &P->QREM_b);
                    mb_fma(&rem_n, &t2, &t1);
                }
                mb_set_si(&um_e, 0);
                for (int c = 0; c < nc; c++) {
                    if (!bl->live[c]) continue;
                    mb_set_si(&mc, 0);
                    for (int n = 0; n < S7_N; n++) {
                        mb_set(&u_re[0][n], &U_out[(((0 * nc + c) * S7_N + n) * nc + c0) * 9 + i]);
                        mb_abs_up(&t1, &u_re[0][n]); mb_max(&mc, &mc, &t1);
                    }
                    mb_add(&um_e, &um_e, &mc);
                    for (int g = 0; g < S7_G48; g++) {
                        mb_dot_balls(&t1, S7_N, tb->E48[0][g], 1, u_re[0], 1);
                        mb_mul(&t1, &t1, &t1);
                        mb_fma(&a_quad, &yw0[g][c], &t1);
                    }
                }
                mb_mul(&t1, &P->P0_b, &um_e); mb_mul(&t1, &t1, &rem0_fac);
                mb_fma(&rem_n, &t1, &t1);
                mb_sqrt(&t1, &a_quad); mb_sqrt(&t2, &rem_n); mb_add(&t1, &t1, &t2);
                mb_up_point(&nrm[c0][i], &t1);
            }
        }
        if (has_P && pass == 0) {
            if (harm_off_out) {
                mb_add(harm_off_out, &nrm[0][7], &e0[0][7]);
                mb_up_point(harm_off_out, harm_off_out);
            }
            for (int i = 0; i < 9; i++) {
                mb_t dl_max[S7_MAX_NE], r0_h, rL_h;
                mb_init(&r0_h); mb_init(&rL_h);
                for (int e = 0; e < ne; e++) {
                    mb_init(&dl_max[e]); mb_set_si(&dl_max[e], 0);
                    for (int n = 0; n < S7_N; n++) {
                        mb_t *dst = &U_out[(((e * nc + 0) * S7_N + n) * nc + 0) * 9 + i];
                        mb_add(&s_add, dst, &h_val[e][n]);
                        mpfr_set(dst->mid, s_add.mid, MPFR_RNDN);
                        mpfr_set_si(dst->rad, 0, MPFR_RNDU);
                        mpfr_set(t1.mid, s_add.rad, MPFR_RNDU);
                        mpfr_set_si(t1.rad, 0, MPFR_RNDU);
                        mb_max(&dl_max[e], &dl_max[e], &t1);
                    }
                }
                s7_hnorm_rad(P, dl_max, &r0_h, &rL_h);
                mb_add(&e0[0][i], &e0[0][i], h_l2); mb_add(&e0[0][i], &e0[0][i], &r0_h);
                mb_up_point(&e0[0][i], &e0[0][i]);
                mb_add(&eL[0][i], &eL[0][i], h_lam); mb_add(&eL[0][i], &eL[0][i], &rL_h);
                mb_up_point(&eL[0][i], &eL[0][i]);
                for (int e = 0; e < ne; e++) mb_clear(&dl_max[e]);
                mb_clear(&r0_h); mb_clear(&rL_h);
            }
        }
    }
    mb_clear(&a_quad); mb_clear(&rem_n); mb_clear(&um_e); mb_clear(&mc); mb_clear(&s_add);

    for (int e = 0; e < ne; e++) {
        mb_clear(&fac_e[e]); mb_clear(&k2_e[e]);
        for (int c0 = 0; c0 < 3; c0++)
            for (int i = 0; i < 9; i++) mb_clear(&eta[e][c0][i]);
    }
    free(eta);
    mb_clear(&z0_b); mb_clear(&p0_L0); mb_clear(&p0_00); mb_clear(&p1_L0); mb_clear(&p1_00);
    mb_clear(&pL_tot); mb_clear(&p0_tot);
    for (int k = 0; k < S7_NK; k++) {
        mb_clear(&dist_z[k]); mb_clear(&Cz[k]);
        for (int i = 0; i < 9; i++) { mcb_clear(&ck[k][i]); mb_clear(&ac[k][i]); }
    }
    mb_clear(&two_ov_pi2);
    for (int c = 0; c < 3; c++)
        for (int n = 0; n < S7_N; n++) { mb_clear(&u_re[c][n]); mb_clear(&u_im[c][n]); }
    for (int g = 0; g < S7_G48; g++)
        for (int c = 0; c < nc; c++) { mb_clear(&V0_eff[g][c]); mb_clear(&yw0[g][c]); }
    for (int m = 0; m < ne - 1; m++) {
        mb_clear(&Vm_e[m]); mb_clear(&kin_e[m]);
        for (int g = 0; g < S7_G48; g++)
            for (int c = 0; c < nc; c++) mb_clear(&V_eg[m][g][c]);
    }
    free(V_eg);
    mb_clear(&Vm0); mb_clear(&kin0); mb_clear(&rem0_fac);
    for (int zk = 0; zk < S7_NZ; zk++)
        for (int c0 = 0; c0 < 3; c0++) {
            mb_clear(&R_res[zk][c0]); mb_clear(&X_br[zk][c0]); mb_clear(&X0_br[zk][c0]);
        }
    for (size_t i = 0; i < (size_t)(S7_NZ * ne * nc * nc); i++) mb_clear(&um[i]);
    free(um);
    mb_clear(&Hmax); mb_clear(&Vs);
    mb_clear(&one_b); mb_clear(&two_b); mb_clear(&three_b); mb_clear(&four_b);
    mb_clear(&pi_b); mb_clear(&pi2); mb_clear(&b2); mb_clear(&c18);
    mb_clear(&t1); mb_clear(&t2); mb_clear(&t3);
}

#endif /* G2_STEP07_COL_CERT_MPFR_H */
