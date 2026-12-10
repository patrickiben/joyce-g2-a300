#ifndef G2_STEP07_COL_MESH_MPFR_H
#define G2_STEP07_COL_MESH_MPFR_H

/*
 * Step 7 Clean-Room 1D Radial Block Algebra and Spectral-Element Mesh / Bernstein
 * Ellipse Precomputation in 192-bit Outward-Rounded MPFR Ball Arithmetic (a = 1).
 */

#include <complex.h>
#include <stdlib.h>
#include <string.h>
#include "../common/mpfr_ball.h"
#include "step07_tables_mpfr.h"

#define S7_MAX_NE 96
#define S7_NZ (S7_NK + 1)

typedef struct {
    int kind, ib, l, M, nc;
    long m[3], A[3], B[3], C[3];
    int live[3];
    mb_t H[3][3];
    double H_d[3][3];
} s7_block_t;

static inline int s7_kind_nc(int kind) {
    return (kind == 2) ? 3 : ((kind == 1) ? 2 : 1);
}

static inline int s7_kind_ncomp(int kind) {
    return (kind == 2) ? 3 : ((kind == 1) ? 4 : 1);
}

static inline int s7_kind_nb_ib(int kind) {
    return (kind == 1) ? 2 : 1;
}

static inline int s7_comp_idx(int kind, int ib, int k) {
    static const int C2[1][3] = {{0, 1, 2}};
    static const int C1[2][2] = {{3, 1}, {0, 2}};
    if (kind == 2) return C2[0][k];
    if (kind == 1) return C1[ib][k];
    return 0;
}

static inline int s7_spin_val(int kind, int c) {
    static const int S2[3] = {0, 1, -1};
    static const int S1[4] = {0, 0, 1, -1};
    if (kind == 2) return S2[c];
    if (kind == 1) return S1[c];
    return 0;
}

static inline int s7_block_solved(int kind, int ib, int M) {
    return (kind == 1) ? (ib == 0) : (M >= 0);
}

static inline void s7_block_mirror(int kind, int ib, int M,
                                   int *ib2, int *M2, int perm[3], int sg[3]) {
    *M2 = -M;
    if (kind == 2) {
        *ib2 = 0;
        perm[0] = 0; perm[1] = 2; perm[2] = 1;
        sg[0] = 1; sg[1] = -1; sg[2] = -1;
    } else if (kind == 1) {
        *ib2 = 1 - ib;
        perm[0] = 1; perm[1] = 0; perm[2] = 0;
        sg[0] = 1; sg[1] = -1; sg[2] = 1;
    } else {
        *ib2 = 0;
        perm[0] = 0; perm[1] = 0; perm[2] = 0;
        sg[0] = 1; sg[1] = 1; sg[2] = 1;
    }
}

static inline void s7_block_init(s7_block_t *bl, int kind, int ib, int l, int M) {
    bl->kind = kind; bl->ib = ib; bl->l = l; bl->M = M;
    bl->nc = s7_kind_nc(kind);
    for (int i = 0; i < 3; i++) {
        bl->m[i] = bl->A[i] = bl->B[i] = bl->C[i] = 0;
        bl->live[i] = 0;
        for (int j = 0; j < 3; j++) {
            mb_init(&bl->H[i][j]);
            bl->H_d[i][j] = 0.0;
        }
    }
    long la = (long)l * (long)(l + 1);
    long v_hm = la - (long)M * (long)(M - 1);
    long v_hp = la - (long)M * (long)(M + 1);
    mb_t hm, hp, tmp, two_b;
    mb_init(&hm); mb_init(&hp); mb_init(&tmp); mb_init(&two_b);
    mb_set_si(&tmp, v_hm > 0 ? v_hm : 0); mb_sqrt(&hm, &tmp);
    mb_set_si(&tmp, v_hp > 0 ? v_hp : 0); mb_sqrt(&hp, &tmp);

    if (kind == 2) {
        long mr[3] = {M, M + 1, M - 1};
        long nr[3] = {M, M - 1, M + 1};
        bl->A[0] = 4L * (la - (long)M * M);
        bl->A[1] = -8L * (M + 1) + 4L * (la - (long)(M - 1) * (M - 1));
        bl->A[2] =  8L * (M - 1) + 4L * (la - (long)(M + 1) * (M + 1));
        bl->B[0] = bl->B[1] = bl->B[2] = 8;
        bl->C[0] = -16; bl->C[1] = 8; bl->C[2] = 8;
        for (int c = 0; c < 3; c++) {
            bl->m[c] = mr[c] >= 0 ? mr[c] : -mr[c];
            bl->live[c] = (labs(nr[c]) <= l) ? 1 : 0;
        }
        mb_set_si(&two_b, 32); /* 4 * sqrt(2) = sqrt(32) */
        mb_sqrt(&two_b, &two_b);
        mb_mul(&tmp, &two_b, &hm); mb_neg(&bl->H[0][1], &tmp); mb_neg(&bl->H[1][0], &tmp);
        mb_mul(&tmp, &two_b, &hp); mb_set(&bl->H[0][2], &tmp); mb_set(&bl->H[2][0], &tmp);
    } else if (kind == 1 && ib == 0) {
        long mr[2] = {M, M + 1}, nr[2] = {M + 1, M};
        bl->A[0] =  4L * M + 4L * (la - (long)(M + 1) * (M + 1));
        bl->A[1] = -4L * (M + 1) + 4L * (la - (long)M * M);
        bl->B[0] = bl->B[1] = 3;
        for (int c = 0; c < 2; c++) {
            bl->m[c] = labs(mr[c]);
            bl->live[c] = (labs(nr[c]) <= l) ? 1 : 0;
        }
        mb_set_si(&two_b, 4);
        mb_mul(&tmp, &two_b, &hp);
        mb_set(&bl->H[0][1], &tmp); mb_set(&bl->H[1][0], &tmp);
    } else if (kind == 1) {
        long mr[2] = {M - 1, M}, nr[2] = {M, M - 1};
        bl->A[0] =  4L * (M - 1) + 4L * (la - (long)M * M);
        bl->A[1] = -4L * M + 4L * (la - (long)(M - 1) * (M - 1));
        bl->B[0] = bl->B[1] = 3;
        for (int c = 0; c < 2; c++) {
            bl->m[c] = labs(mr[c]);
            bl->live[c] = (labs(nr[c]) <= l) ? 1 : 0;
        }
        mb_set_si(&two_b, -4);
        mb_mul(&tmp, &two_b, &hm);
        mb_set(&bl->H[0][1], &tmp); mb_set(&bl->H[1][0], &tmp);
    } else {
        bl->m[0] = labs((long)M);
        bl->A[0] = 4L * (la - (long)M * M);
        bl->live[0] = (labs((long)M) <= l) ? 1 : 0;
    }
    for (int i = 0; i < bl->nc; i++)
        for (int j = 0; j < bl->nc; j++)
            bl->H_d[i][j] = mpfr_get_d(bl->H[i][j].mid, MPFR_RNDN);
    mb_clear(&hm); mb_clear(&hp); mb_clear(&tmp); mb_clear(&two_b);
}

static inline void s7_block_clear(s7_block_t *bl) {
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) mb_clear(&bl->H[i][j]);
}

typedef struct { int l, M, ib; } s7_bkey_t;

static inline int s7_build_blist(int kind, int L, s7_bkey_t *out, int max_out) {
    int n = 0, nib = s7_kind_nb_ib(kind), nc = s7_kind_nc(kind);
    for (int l = 0; l <= L; l++) {
        for (int M = -l - 1; M <= l + 1; M++) {
            for (int ib = 0; ib < nib; ib++) {
                int any = 0;
                for (int k = 0; k < nc; k++) {
                    int c = s7_comp_idx(kind, ib, k);
                    if (abs(M - s7_spin_val(kind, c)) <= l) { any = 1; break; }
                }
                if (any) {
                    iv_require(n < max_out, "s7_build_blist overflow");
                    out[n].l = l; out[n].M = M; out[n].ib = ib;
                    n++;
                }
            }
        }
    }
    return n;
}

typedef struct {
    const s7_tables_t *tb;
    int nc, ne, ip;
    double sp_d, t0_d, b_d;
    double ed_d[S7_MAX_NE + 1];
    double k_d[S7_MAX_NE], hw_d[S7_MAX_NE];
    double complex z_d[S7_NZ];

    mb_t sp, t0, b, jump;
    mb_t ed[S7_MAX_NE + 1];
    mb_t k[S7_MAX_NE], hw[S7_MAX_NE], vol[S7_MAX_NE];
    mcb_t z[S7_NZ];
    mb_t z_abs[S7_NZ];

    mb_t Sg[S7_MAX_NE][S7_G48], W[S7_MAX_NE][S7_G48];
    mb_t fg_q[S7_MAX_NE][S7_G48], fg_r2[S7_MAX_NE][S7_G48], fg_f[S7_MAX_NE][S7_G48];
    mb_t fg_r6[S7_MAX_NE][S7_G48], fg_h[S7_MAX_NE][S7_G48];
    mb_t Ke[S7_MAX_NE][S7_G48][S7_N];

    mb_t yg[S7_G48], W0[S7_G48];
    mb_t f0_al[S7_G48], f0_vm[S7_G48], f0_r2[S7_G48], f0_f[S7_G48], f0_r6[S7_G48];
    mb_t f0_hd[S7_G48], f0_hu[S7_G48];
    mb_t K0_base[S7_G48][S7_N];
    mb_t K0_m[S7_G48][S7_N];

    mb_t ell_al[S7_MAX_NE], ell_be[S7_MAX_NE], ell_q[S7_MAX_NE], ell_r2[S7_MAX_NE];
    mb_t ell_r6[S7_MAX_NE], ell_f[S7_MAX_NE], ell_h[S7_MAX_NE], ell_w[S7_MAX_NE];
    mb_t el0_R2, el0_R22, el0_y, el0_al;
    mb_t P0_b, P1_b, P2_b, QREM_b;

    mb_t zw[2][S7_MAX_NE], zv[2][S7_MAX_NE], zbe[2][S7_MAX_NE], zi2[2][S7_MAX_NE];
    mb_t RW0[3], RW[3][S7_MAX_NE], d1_max;
} s7_mesh_t;

static inline void s7_vol_prim(mb_t *out, const mb_t *x) {
    mb_t x2, x4, t1, t2;
    mb_init(&x2); mb_init(&x4); mb_init(&t1); mb_init(&t2);
    mb_mul(&x2, x, x);
    mb_mul(&x4, &x2, &x2);
    mb_set_frac_si(&t1, 1, 4); mb_mul(&t1, &x4, &t1);
    mb_set_frac_si(&t2, 1, 2); mb_mul(&t2, &x2, &t2);
    mb_add(out, &t1, &t2);
    mb_clear(&x2); mb_clear(&x4); mb_clear(&t1); mb_clear(&t2);
}

static inline void s7_mesh_init(s7_mesh_t *P, const s7_tables_t *tb,
                                const mb_t *sp_exact, const mb_t *t0_in,
                                int nc, int lv, int fine) {
    memset(P, 0, sizeof(*P));
    P->tb = tb; P->nc = nc;
    mb_init(&P->sp); mb_set(&P->sp, sp_exact);
    iv_require(mpfr_zero_p(P->sp.rad), "sp must be exact zero-radius dyadic");
    mb_init(&P->t0); mb_set(&P->t0, t0_in);
    P->sp_d = mpfr_get_d(P->sp.mid, MPFR_RNDN);
    P->t0_d = mpfr_get_d(P->t0.mid, MPFR_RNDN);

    double zmax_d = 0.0;
    for (int k = 0; k < S7_NK; k++) {
        mcb_init(&P->z[k]); mb_init(&P->z_abs[k]);
        mb_div(&P->z[k].re, &tb->ct.Z[k].re, &P->t0); mb_neg(&P->z[k].re, &P->z[k].re);
        mb_div(&P->z[k].im, &tb->ct.Z[k].im, &P->t0); mb_neg(&P->z[k].im, &P->z[k].im);
        mcb_abs_up(&P->z_abs[k], &P->z[k]);
        P->z_d[k] = mpfr_get_d(P->z[k].re.mid, MPFR_RNDN) + I * mpfr_get_d(P->z[k].im.mid, MPFR_RNDN);
        if (cabs(P->z_d[k]) > zmax_d) zmax_d = cabs(P->z_d[k]);
    }
    mcb_init(&P->z[S7_NK]); mb_init(&P->z_abs[S7_NK]);
    mb_t one_b, two_b, three_b, four_b, half_b, tmp, tmp2, tmp3;
    mb_init(&one_b); mb_init(&two_b); mb_init(&three_b); mb_init(&four_b);
    mb_init(&half_b); mb_init(&tmp); mb_init(&tmp2); mb_init(&tmp3);
    mb_set_si(&one_b, 1); mb_set_si(&two_b, 2); mb_set_si(&three_b, 3); mb_set_si(&four_b, 4);
    mb_set_frac_si(&half_b, 1, 2);

    mb_div(&P->z[S7_NK].re, &one_b, &P->t0); mb_neg(&P->z[S7_NK].re, &P->z[S7_NK].re);
    mb_set_si(&P->z[S7_NK].im, 0);
    mcb_abs_up(&P->z_abs[S7_NK], &P->z[S7_NK]);
    P->z_d[S7_NK] = mpfr_get_d(P->z[S7_NK].re.mid, MPFR_RNDN);
    if (cabs(P->z_d[S7_NK]) > zmax_d) zmax_d = cabs(P->z_d[S7_NK]);

    const double fine_c0[3] = {0.5, 0.4, (P->sp_d < 0.6 ? 0.7 : 0.3)};
    const double gr_tab[3] = {1.6, 1.45, 1.35};
    const double lcut_tab[3] = {0.8, 0.4, 0.4};
    const double ldiv_tab[3] = {2.25, 2.8, 3.5};
    double h0 = 8.0 / sqrt(zmax_d + 4.0 * (double)lv * (double)lv / (P->sp_d * P->sp_d + 1.0));
    if (fine_c0[fine] * P->sp_d < h0) h0 = fine_c0[fine] * P->sp_d;
    double gr = gr_tab[fine];
    double r_arr[S7_MAX_NE], l_arr[S7_MAX_NE];
    int nr = 1, nl = 1;
    r_arr[0] = P->sp_d;
    double h = h0;
    while (r_arr[nr - 1] < P->sp_d + 80.0 * sqrt(P->t0_d)) {
        iv_require(nr < S7_MAX_NE / 2, "mesh r overflow");
        r_arr[nr] = r_arr[nr - 1] + h; nr++; h *= gr;
    }
    l_arr[0] = P->sp_d; h = h0;
    while (l_arr[nl - 1] - h > 1.2 * h || l_arr[nl - 1] > lcut_tab[fine]) {
        iv_require(nl < S7_MAX_NE / 2, "mesh l overflow");
        if (l_arr[nl - 1] / ldiv_tab[fine] < h) h = l_arr[nl - 1] / ldiv_tab[fine];
        l_arr[nl] = l_arr[nl - 1] - h; nl++; h *= gr;
    }
    P->ip = nl;
    P->ne = nl + nr - 1;
    iv_require(P->ne >= 2 && P->ne < S7_MAX_NE, "mesh ne bounds");
    P->ed_d[0] = 0.0;
    for (int i = 0; i < nl; i++) P->ed_d[1 + i] = l_arr[nl - 1 - i];
    for (int i = 1; i < nr; i++) P->ed_d[nl + i] = r_arr[i];

    for (int e = 0; e <= P->ne; e++) {
        mb_init(&P->ed[e]);
        if (e == P->ip) {
            mb_set(&P->ed[e], &P->sp);
            P->ed_d[e] = P->sp_d;
        } else {
            mb_set_d_exact(&P->ed[e], P->ed_d[e]);
        }
        if (e > 0) iv_require(mpfr_less_p(P->ed[e - 1].mid, P->ed[e].mid), "mesh ed not increasing");
    }
    mb_init(&P->b); mb_set(&P->b, &P->ed[1]); P->b_d = P->ed_d[1];
    mb_init(&P->jump);
    mb_mul(&tmp, &P->sp, &P->sp); mb_add(&tmp, &tmp, &two_b); mb_mul(&tmp, &tmp, &P->sp);
    mb_div(&P->jump, &one_b, &tmp);

    for (int e = 0; e < P->ne; e++) {
        mb_init(&P->vol[e]);
        s7_vol_prim(&tmp, &P->ed[e + 1]);
        s7_vol_prim(&tmp2, &P->ed[e]);
        mb_sub(&P->vol[e], &tmp, &tmp2);
        mb_up_point(&P->vol[e], &P->vol[e]);
    }
    for (int m = 0; m < P->ne - 1; m++) {
        mb_init(&P->k[m]); mb_init(&P->hw[m]);
        mb_sub(&tmp, &P->ed[m + 2], &P->ed[m + 1]);
        mb_div(&P->k[m], &two_b, &tmp);
        mb_mul(&P->hw[m], &tmp, &half_b);
        P->k_d[m] = mpfr_get_d(P->k[m].mid, MPFR_RNDN);
        P->hw_d[m] = mpfr_get_d(P->hw[m].mid, MPFR_RNDN);
        mb_mul(&tmp2, &four_b, &P->ed[m + 1]);
        iv_require(mb_gt_strict(&tmp2, &P->ed[m + 2]), "Bernstein ellipse Re(s) <= 0");
    }
    mb_mul(&tmp, &P->b, &P->b);
    iv_require(mb_gt_strict(&three_b, &tmp), "First element b^2 >= 3");

    mb_t s2, R2, R6, s2p2, sq_s2p2, al, be;
    mb_init(&s2); mb_init(&R2); mb_init(&R6); mb_init(&s2p2); mb_init(&sq_s2p2);
    mb_init(&al); mb_init(&be);
    for (int m = 0; m < P->ne - 1; m++) {
        mb_t k2; mb_init(&k2); mb_mul(&k2, &P->k[m], &P->k[m]);
        for (int g = 0; g < S7_G48; g++) {
            mb_init(&P->Sg[m][g]); mb_init(&P->W[m][g]);
            mb_init(&P->fg_q[m][g]); mb_init(&P->fg_r2[m][g]); mb_init(&P->fg_f[m][g]);
            mb_init(&P->fg_r6[m][g]); mb_init(&P->fg_h[m][g]);
            mb_add(&tmp, &tb->gx48[g], &one_b);
            mb_mul(&tmp, &tmp, &P->hw[m]);
            mb_add(&P->Sg[m][g], &P->ed[m + 1], &tmp);

            mb_mul(&s2, &P->Sg[m][g], &P->Sg[m][g]);
            mb_add(&R2, &s2, &one_b);
            mb_add(&s2p2, &s2, &two_b);
            mb_sqrt(&sq_s2p2, &s2p2);
            mb_mul(&tmp, &R2, &R2); mb_mul(&R6, &tmp, &R2);

            mb_mul(&tmp, &tb->gw48[g], &P->hw[m]);
            mb_mul(&tmp, &tmp, &R2);
            mb_mul(&P->W[m][g], &tmp, &P->Sg[m][g]);

            mb_div(&al, &s2p2, &R2);
            mb_mul(&tmp, &three_b, &s2); mb_add(&tmp, &tmp, &two_b);
            mb_mul(&tmp2, &R2, &P->Sg[m][g]); mb_div(&be, &tmp, &tmp2);

            mb_mul(&tmp, &four_b, &R2); mb_mul(&tmp2, &s2, &s2p2);
            mb_div(&P->fg_q[m][g], &tmp, &tmp2);
            mb_div(&P->fg_r2[m][g], &one_b, &R2);
            mb_div(&P->fg_f[m][g], &tmp2, &R6);
            mb_div(&P->fg_r6[m][g], &one_b, &R6);
            mb_mul(&tmp, &P->Sg[m][g], &sq_s2p2);
            mb_mul(&tmp2, &R2, &R2);
            mb_div(&P->fg_h[m][g], &tmp, &tmp2);

            mb_mul(&tmp, &be, &P->k[m]);
            mb_mul(&tmp2, &al, &k2);
            for (int n = 0; n < S7_N; n++) {
                mb_init(&P->Ke[m][g][n]);
                mb_mul(&P->Ke[m][g][n], &tmp, &tb->E48[1][g][n]);
                mb_fma(&P->Ke[m][g][n], &tmp2, &tb->E48[2][g][n]);
            }
        }
        mb_clear(&k2);
    }

    mb_t b2, inv_b2, eight_b, sixteen_b;
    mb_init(&b2); mb_init(&inv_b2); mb_init(&eight_b); mb_init(&sixteen_b);
    mb_mul(&b2, &P->b, &P->b); mb_div(&inv_b2, &one_b, &b2);
    mb_set_si(&eight_b, 8); mb_set_si(&sixteen_b, 16);
    for (int g = 0; g < S7_G48; g++) {
        mb_init(&P->yg[g]); mb_init(&P->W0[g]);
        mb_init(&P->f0_al[g]); mb_init(&P->f0_vm[g]); mb_init(&P->f0_r2[g]);
        mb_init(&P->f0_f[g]); mb_init(&P->f0_r6[g]); mb_init(&P->f0_hd[g]); mb_init(&P->f0_hu[g]);
        mb_add(&tmp, &tb->gx48[g], &one_b);
        mb_mul(&P->yg[g], &tmp, &half_b);
        mb_mul(&s2, &b2, &P->yg[g]);
        mb_add(&R2, &s2, &one_b);
        mb_add(&s2p2, &s2, &two_b);
        mb_sqrt(&sq_s2p2, &s2p2);
        mb_mul(&tmp, &R2, &R2); mb_mul(&R6, &tmp, &R2);

        mb_set_frac_si(&tmp, 1, 4); mb_mul(&tmp, &tmp, &b2);
        mb_mul(&tmp, &tmp, &tb->gw48[g]); mb_mul(&P->W0[g], &tmp, &R2);

        mb_div(&P->f0_al[g], &s2p2, &R2);
        mb_mul(&tmp, &three_b, &s2); mb_add(&tmp, &tmp, &four_b);
        mb_mul(&tmp2, &s2p2, &R2); mb_div(&P->f0_vm[g], &tmp, &tmp2);
        mb_div(&P->f0_r2[g], &one_b, &R2);
        mb_mul(&tmp, &s2, &s2p2); mb_div(&P->f0_f[g], &tmp, &R6);
        mb_div(&P->f0_r6[g], &one_b, &R6);
        mb_mul(&tmp2, &R2, &R2);
        mb_mul(&tmp, &P->b, &sq_s2p2); mb_div(&P->f0_hd[g], &tmp, &tmp2);
        mb_mul(&P->f0_hu[g], &P->f0_hd[g], &P->yg[g]);

        mb_mul(&al, &eight_b, &P->f0_al[g]); mb_mul(&al, &al, &inv_b2);
        mb_mul(&tmp, &eight_b, &P->yg[g]); mb_mul(&tmp, &tmp, &P->f0_r2[g]);
        mb_add(&be, &al, &tmp);
        mb_mul(&tmp2, &sixteen_b, &P->f0_al[g]); mb_mul(&tmp2, &tmp2, &P->yg[g]);
        mb_mul(&tmp2, &tmp2, &inv_b2);
        for (int n = 0; n < S7_N; n++) {
            mb_init(&P->K0_m[g][n]); mb_init(&P->K0_base[g][n]);
            mb_mul(&P->K0_m[g][n], &al, &tb->E48[1][g][n]);
            mb_mul(&P->K0_base[g][n], &be, &tb->E48[1][g][n]);
            mb_fma(&P->K0_base[g][n], &tmp2, &tb->E48[2][g][n]);
        }
    }

    for (int p = 0; p < 2; p++) {
        for (int e = 0; e < P->ne; e++) {
            mb_init(&P->zw[p][e]); mb_init(&P->zv[p][e]);
            mb_init(&P->zbe[p][e]); mb_init(&P->zi2[p][e]);
            mb_t lo_z, hi_z; mb_init(&lo_z); mb_init(&hi_z);
            if (p == 0) {
                mb_set(&lo_z, &P->ed[e + 1]);
                if (e < P->ne - 1) mb_sub(&P->zw[p][e], &P->ed[e + 2], &P->ed[e + 1]);
                else mb_sub(&P->zw[p][e], &P->ed[P->ne], &P->ed[P->ne - 1]);
            } else {
                mb_sub(&tmp, &P->ed[e + 1], &P->ed[e]);
                mb_mul(&tmp2, &P->ed[e + 1], &half_b);
                mb_min(&P->zw[p][e], &tmp, &tmp2);
                mb_sub(&lo_z, &P->ed[e + 1], &P->zw[p][e]);
            }
            mb_add(&hi_z, &lo_z, &P->zw[p][e]);
            s7_vol_prim(&tmp, &hi_z); s7_vol_prim(&tmp2, &lo_z);
            mb_sub(&tmp, &tmp, &tmp2); mb_sqrt(&P->zv[p][e], &tmp);
            mb_div(&P->zbe[p][e], &three_b, &lo_z);
            mb_mul(&tmp, &lo_z, &lo_z); mb_div(&P->zi2[p][e], &one_b, &tmp);
            mb_clear(&lo_z); mb_clear(&hi_z);
        }
    }

    mb_init(&P->P0_b); mb_init(&P->P1_b); mb_init(&P->P2_b); mb_init(&P->QREM_b);
    mb_set_si(&P->P0_b, (3L * 43046721L - 1L));
    mb_set_si(&P->P1_b, 0); mb_set_si(&P->P2_b, 0);
    long rpow = 1;
    for (int k = 0; k < S7_N; k++) {
        mb_set_frac_si(&tmp, 42L * k * rpow, 50L);
        mb_add(&P->P1_b, &P->P1_b, &tmp);
        mb_set_frac_si(&tmp, (32L * k + 45L * k * k) * rpow, 40L);
        mb_add(&P->P2_b, &P->P2_b, &tmp);
        rpow *= 3L;
    }
    mb_set_frac_si(&P->QREM_b, 24, 5);
    mb_set_frac_si(&tmp, 1, 3);
    for (int i = 0; i < 2 * S7_G48; i++) mb_mul(&P->QREM_b, &P->QREM_b, &tmp);

    mb_t pi_b, dl, el_re[720], el_im[720];
    mb_init(&pi_b); mb_init(&dl); mb_pi(&pi_b);
    mb_set_frac_si(&tmp, 1, 432); mb_mul(&dl, &pi_b, &tmp);
    for (int j = 0; j < 720; j++) {
        mb_init(&el_re[j]); mb_init(&el_im[j]);
        mb_set_frac_si(&tmp, 2L * j + 1L, 720L); mb_mul(&tmp, &tmp, &pi_b);
        mb_cos(&tmp2, &tmp); mb_set_frac_si(&tmp3, 5, 3); mb_mul(&el_re[j], &tmp3, &tmp2);
        mb_sin(&tmp2, &tmp); mb_set_frac_si(&tmp3, 4, 3); mb_mul(&el_im[j], &tmp3, &tmp2);
    }

    mcb_t sc, sc2, f1, f2, y_c;
    mb_t asc_up, asc_lo, f1_lo, f2_lo, df;
    mcb_init(&sc); mcb_init(&sc2); mcb_init(&f1); mcb_init(&f2); mcb_init(&y_c);
    mb_init(&asc_up); mb_init(&asc_lo); mb_init(&f1_lo); mb_init(&f2_lo); mb_init(&df);

    for (int m = 0; m < P->ne - 1; m++) {
        mb_init(&P->ell_al[m]); mb_init(&P->ell_be[m]); mb_init(&P->ell_q[m]);
        mb_init(&P->ell_r2[m]); mb_init(&P->ell_r6[m]); mb_init(&P->ell_f[m]);
        mb_init(&P->ell_h[m]);  mb_init(&P->ell_w[m]);
        mb_t mid_s, dd, smx, as0, as1, as2;
        mb_init(&mid_s); mb_init(&dd); mb_init(&smx);
        mb_init(&as0); mb_init(&as1); mb_init(&as2);
        mb_add(&mid_s, &P->ed[m + 1], &P->hw[m]);
        mb_mul(&dd, &P->hw[m], &dl);
        for (int j = 0; j < 720; j++) {
            mb_mul(&tmp, &P->hw[m], &el_re[j]); mb_add(&sc.re, &mid_s, &tmp);
            mb_mul(&sc.im, &P->hw[m], &el_im[j]);
            mcb_mul(&sc2, &sc, &sc);
            mb_add(&f1.re, &sc2.re, &one_b); mb_set(&f1.im, &sc2.im);
            mb_add(&f2.re, &sc2.re, &two_b); mb_set(&f2.im, &sc2.im);

            mcb_abs_up(&asc_up, &sc); mb_add(&tmp, &asc_up, &dd);
            if (j == 0) mb_set(&smx, &tmp); else mb_max(&smx, &smx, &tmp);

            mcb_abs_lo(&asc_lo, &sc); mb_sub(&tmp, &asc_lo, &dd);
            if (j == 0) mb_set(&as0, &tmp); else mb_min(&as0, &as0, &tmp);

            mb_mul(&df, &two_b, &asc_up); mb_add(&df, &df, &dd); mb_mul(&df, &df, &dd);
            mcb_abs_lo(&f1_lo, &f1); mb_sub(&tmp, &f1_lo, &df);
            if (j == 0) mb_set(&as1, &tmp); else mb_min(&as1, &as1, &tmp);

            mcb_abs_lo(&f2_lo, &f2); mb_sub(&tmp, &f2_lo, &df);
            if (j == 0) mb_set(&as2, &tmp); else mb_min(&as2, &as2, &tmp);
        }
        iv_require(mb_gt_zero(&as0) && mb_gt_zero(&as1) && mb_gt_zero(&as2), "Bernstein ell min <= 0");
        mb_mul(&s2, &smx, &smx);
        mb_add(&tmp, &s2, &two_b); mb_div(&P->ell_al[m], &tmp, &as1);
        mb_mul(&tmp, &three_b, &s2); mb_add(&tmp, &tmp, &two_b);
        mb_mul(&tmp2, &as0, &as1); mb_div(&P->ell_be[m], &tmp, &tmp2);
        mb_add(&tmp, &s2, &one_b);
        mb_mul(&tmp2, &as0, &as0); mb_mul(&tmp2, &tmp2, &as2);
        mb_div(&P->ell_q[m], &tmp, &tmp2);
        mb_div(&P->ell_r2[m], &one_b, &as1);
        mb_mul(&tmp2, &as1, &as1); mb_mul(&tmp3, &tmp2, &as1);
        mb_div(&P->ell_r6[m], &one_b, &tmp3);
        mb_add(&P->ell_f[m], &P->ell_r2[m], &P->ell_r6[m]);
        mb_add(&tmp, &s2, &two_b); mb_sqrt(&tmp, &tmp); mb_mul(&tmp, &tmp, &smx);
        mb_div(&P->ell_h[m], &tmp, &tmp2);
        mb_add(&tmp, &s2, &one_b); mb_mul(&P->ell_w[m], &tmp, &smx);
        mb_clear(&mid_s); mb_clear(&dd); mb_clear(&smx);
        mb_clear(&as0); mb_clear(&as1); mb_clear(&as2);
    }

    mb_init(&P->el0_R2); mb_init(&P->el0_R22); mb_init(&P->el0_y); mb_init(&P->el0_al);
    mb_t dy, b2dy; mb_init(&dy); mb_init(&b2dy);
    mb_mul(&dy, &dl, &half_b); mb_mul(&b2dy, &b2, &dy);
    for (int j = 0; j < 720; j++) {
        mb_add(&tmp, &el_re[j], &one_b); mb_mul(&y_c.re, &tmp, &half_b);
        mb_mul(&y_c.im, &el_im[j], &half_b);
        mcb_abs_up(&tmp, &y_c); mb_add(&tmp, &tmp, &dy);
        if (j == 0) mb_set(&P->el0_y, &tmp); else mb_max(&P->el0_y, &P->el0_y, &tmp);

        mb_mul(&tmp, &b2, &y_c.re); mb_add(&f1.re, &one_b, &tmp); mb_mul(&f1.im, &b2, &y_c.im);
        mb_add(&f2.re, &two_b, &tmp); mb_set(&f2.im, &f1.im);
        mcb_abs_lo(&tmp2, &f1); mb_sub(&tmp2, &tmp2, &b2dy);
        if (j == 0) mb_set(&P->el0_R2, &tmp2); else mb_min(&P->el0_R2, &P->el0_R2, &tmp2);
        mcb_abs_lo(&tmp2, &f2); mb_sub(&tmp2, &tmp2, &b2dy);
        if (j == 0) mb_set(&P->el0_R22, &tmp2); else mb_min(&P->el0_R22, &P->el0_R22, &tmp2);
    }
    iv_require(mb_gt_zero(&P->el0_R2) && mb_gt_zero(&P->el0_R22), "el0 R2 <= 0");
    mb_mul(&tmp, &b2, &P->el0_y); mb_add(&tmp, &tmp, &two_b);
    mb_div(&P->el0_al, &tmp, &P->el0_R2);
    mb_clear(&dy); mb_clear(&b2dy);
    mb_clear(&asc_up); mb_clear(&asc_lo); mb_clear(&f1_lo); mb_clear(&f2_lo); mb_clear(&df);
    mcb_clear(&sc); mcb_clear(&sc2); mcb_clear(&f1); mcb_clear(&f2); mcb_clear(&y_c);
    for (int j = 0; j < 720; j++) { mb_clear(&el_re[j]); mb_clear(&el_im[j]); }
    mb_clear(&pi_b); mb_clear(&dl);

    mb_t esum[3][S7_G48];
    for (int o = 0; o < 3; o++) {
        mb_init(&P->RW0[o]);
        for (int g = 0; g < S7_G48; g++) {
            mb_init(&esum[o][g]); mb_set_si(&esum[o][g], 0);
            for (int n = 0; n < S7_N; n++) {
                mb_abs_up(&tmp, &tb->E48[o][g][n]);
                mb_add(&esum[o][g], &esum[o][g], &tmp);
            }
            mb_mul(&esum[o][g], &esum[o][g], &esum[o][g]);
        }
        mb_set_si(&tmp, 0);
        for (int g = 0; g < S7_G48; g++) mb_fma(&tmp, &P->W0[g], &esum[o][g]);
        mb_sqrt(&P->RW0[o], &tmp);
        for (int m = 0; m < P->ne - 1; m++) {
            mb_init(&P->RW[o][m]); mb_set_si(&tmp, 0);
            for (int g = 0; g < S7_G48; g++) mb_fma(&tmp, &P->W[m][g], &esum[o][g]);
            mb_sqrt(&P->RW[o][m], &tmp);
        }
        for (int g = 0; g < S7_G48; g++) mb_clear(&esum[o][g]);
    }
    mb_init(&P->d1_max); mb_set_si(&P->d1_max, 0);
    for (int i = 0; i < S7_N; i++) {
        mb_set_si(&tmp, 0);
        for (int j = 0; j < S7_N; j++) {
            mb_abs_up(&tmp2, &tb->dn[1][i][j]);
            mb_add(&tmp, &tmp, &tmp2);
        }
        mb_max(&P->d1_max, &P->d1_max, &tmp);
    }

    mb_clear(&s2); mb_clear(&R2); mb_clear(&R6); mb_clear(&s2p2); mb_clear(&sq_s2p2);
    mb_clear(&al); mb_clear(&be); mb_clear(&b2); mb_clear(&inv_b2);
    mb_clear(&eight_b); mb_clear(&sixteen_b);
    mb_clear(&one_b); mb_clear(&two_b); mb_clear(&three_b); mb_clear(&four_b);
    mb_clear(&half_b); mb_clear(&tmp); mb_clear(&tmp2); mb_clear(&tmp3);
}

static inline void s7_mesh_clear(s7_mesh_t *P) {
    mb_clear(&P->sp); mb_clear(&P->t0); mb_clear(&P->b); mb_clear(&P->jump);
    for (int k = 0; k < S7_NZ; k++) { mcb_clear(&P->z[k]); mb_clear(&P->z_abs[k]); }
    for (int e = 0; e <= P->ne; e++) mb_clear(&P->ed[e]);
    for (int e = 0; e < P->ne; e++) {
        mb_clear(&P->vol[e]);
        for (int p = 0; p < 2; p++) {
            mb_clear(&P->zw[p][e]); mb_clear(&P->zv[p][e]);
            mb_clear(&P->zbe[p][e]); mb_clear(&P->zi2[p][e]);
        }
    }
    for (int m = 0; m < P->ne - 1; m++) {
        mb_clear(&P->k[m]); mb_clear(&P->hw[m]);
        mb_clear(&P->ell_al[m]); mb_clear(&P->ell_be[m]); mb_clear(&P->ell_q[m]);
        mb_clear(&P->ell_r2[m]); mb_clear(&P->ell_r6[m]); mb_clear(&P->ell_f[m]);
        mb_clear(&P->ell_h[m]);  mb_clear(&P->ell_w[m]);
        for (int o = 0; o < 3; o++) mb_clear(&P->RW[o][m]);
        for (int g = 0; g < S7_G48; g++) {
            mb_clear(&P->Sg[m][g]); mb_clear(&P->W[m][g]);
            mb_clear(&P->fg_q[m][g]); mb_clear(&P->fg_r2[m][g]); mb_clear(&P->fg_f[m][g]);
            mb_clear(&P->fg_r6[m][g]); mb_clear(&P->fg_h[m][g]);
            for (int n = 0; n < S7_N; n++) mb_clear(&P->Ke[m][g][n]);
        }
    }
    for (int g = 0; g < S7_G48; g++) {
        mb_clear(&P->yg[g]); mb_clear(&P->W0[g]);
        mb_clear(&P->f0_al[g]); mb_clear(&P->f0_vm[g]); mb_clear(&P->f0_r2[g]);
        mb_clear(&P->f0_f[g]); mb_clear(&P->f0_r6[g]); mb_clear(&P->f0_hd[g]); mb_clear(&P->f0_hu[g]);
        for (int n = 0; n < S7_N; n++) { mb_clear(&P->K0_m[g][n]); mb_clear(&P->K0_base[g][n]); }
    }
    mb_clear(&P->el0_R2); mb_clear(&P->el0_R22); mb_clear(&P->el0_y); mb_clear(&P->el0_al);
    mb_clear(&P->P0_b); mb_clear(&P->P1_b); mb_clear(&P->P2_b); mb_clear(&P->QREM_b);
    for (int o = 0; o < 3; o++) mb_clear(&P->RW0[o]);
    mb_clear(&P->d1_max);
}

#endif /* G2_STEP07_COL_MESH_MPFR_H */
