#ifndef G2_STEP08_GROWTH_LP_MPFR_H
#define G2_STEP08_GROWTH_LP_MPFR_H

/*
 * Step 8 Stage Table Grids (141 R cells, 23 time stages) & Uncertified Dual-Simplex
 * LP Candidate Generators (every candidate is certified downstream in exact GMP mpz_t
 * or 192-bit outward-rounded MPFR balls).
 */

#include <math.h>
#include "step08_growth_late_mpfr.h"

static inline long s8_gcd_long(long a, long b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b != 0) { long t = a % b; a = b; b = t; }
    return (a > 0) ? a : 1L;
}

static inline int s8_cmp_long(const void *a, const void *b) {
    long va = *(const long *)a, vb = *(const long *)b;
    return (va > vb) - (va < vb);
}

static inline int s8_cmp_dbl(const void *a, const void *b) {
    double va = *(const double *)a, vb = *(const double *)b;
    return (va > vb) - (va < vb);
}

static inline double s8_interp1d(double x, int n, const double *xp, const double *fp) {
    if (x <= xp[0]) return fp[0];
    if (x >= xp[n - 1]) return fp[n - 1];
    int lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) >> 1;
        if (xp[mid] <= x) lo = mid; else hi = mid;
    }
    double dx = xp[hi] - xp[lo];
    if (dx <= 0.0) return fp[lo];
    return fp[lo] + ((x - xp[lo]) / dx) * (fp[hi] - fp[lo]);
}

static inline void s8_table_init(s8_table_t *T) {
    memset(T, 0, sizeof(*T));
    /* Build exact 141-point R_milli grid matching growth.py lines 42-44 */
    long tmp_R[256];
    int nr = 0;
    long rm = 1000L;
    tmp_R[nr++] = rm;
    while (rm < 40000L) {
        long mult = (rm < 1500L) ? 102L : 103L;
        long prod = rm * mult;
        long q = prod / 100L, rem = prod % 100L;
        if (rem > 50L || (rem == 50L && (q & 1L))) q++;
        rm = q;
        tmp_R[nr++] = rm;
    }
    static const long EXTRA_R[8] = {1500, 2000, 3000, 5000, 8000, 12500, 20000, 36000};
    for (int i = 0; i < 8; i++) tmp_R[nr++] = EXTRA_R[i];
    qsort(tmp_R, (size_t)nr, sizeof(long), s8_cmp_long);
    int u_nr = 0;
    for (int i = 0; i < nr; i++) {
        if (i == 0 || tmp_R[i] != tmp_R[i - 1]) {
            iv_require(u_nr < S8_MAX_NR, "S8_MAX_NR exceeded");
            T->R_milli[u_nr++] = tmp_R[i];
        }
    }
    T->nR = u_nr;
    for (int i = 0; i < T->nR; i++) {
        mb_init(&T->R_ball[i]);
        mb_set_frac_si(&T->R_ball[i], T->R_milli[i], 1000L);
    }

    /* Exact 24-point stage grid t_micro / 10^6 covering [0.005, 12.5] */
    static const long T_MICRO[24] = {
        5000, 7070, 10000, 14100, 19900, 28100, 39700, 56100, 79300, 112000,
        158000, 223000, 315000, 445000, 629000, 890000, 1260000, 1780000, 2520000,
        3560000, 5030000, 7110000, 10100000, 12500000
    };
    T->n_stages = 23;
    T->n_growth_stages = 19;
    for (int k = 0; k <= T->n_stages; k++) {
        T->t_micro[k] = T_MICRO[k];
        mb_init(&T->t_ball[k]);
        mb_set_frac_si(&T->t_ball[k], T_MICRO[k], 1000000L);
        for (int i = 0; i < S8_MAX_NR; i++) {
            mb_init(&T->D_val[k][i]);
            mb_init(&T->I_val[k][i]);
            mb_init(&T->J_val[k][i]);
        }
    }
    for (int k = 0; k < T->n_stages; k++) {
        for (int s = 0; s < S8_MAX_NS; s++)
            for (int i = 0; i < S8_MAX_NR; i++) mb_init(&T->n_sub[k][s][i]);
        for (int i = 0; i < S8_MAX_NR; i++) mb_init(&T->n_late[k][i]);
    }
}

static inline void s8_table_clear(s8_table_t *T) {
    for (int i = 0; i < T->nR; i++) mb_clear(&T->R_ball[i]);
    for (int k = 0; k <= T->n_stages; k++) {
        mb_clear(&T->t_ball[k]);
        for (int i = 0; i < S8_MAX_NR; i++) {
            mb_clear(&T->D_val[k][i]);
            mb_clear(&T->I_val[k][i]);
            mb_clear(&T->J_val[k][i]);
        }
    }
    for (int k = 0; k < T->n_stages; k++) {
        for (int s = 0; s < S8_MAX_NS; s++)
            for (int i = 0; i < S8_MAX_NR; i++) mb_clear(&T->n_sub[k][s][i]);
        for (int i = 0; i < S8_MAX_NR; i++) mb_clear(&T->n_late[k][i]);
    }
}

typedef struct {
    int ny, nR;
    double y[900], V[900], SC[900];
    double BB[900][31], LB[900][31];
    double yc[S8_MAX_NR], BC[S8_MAX_NR][31], BR[S8_MAX_NR][31], Rg[S8_MAX_NR];
} s8_lp_grid_t;

static inline void s8_lp_grid_build(s8_lp_grid_t *G, const s8_table_t *T) {
    double raw[900];
    int n = 0;
    for (int i = 0; i < 400; i++) raw[n++] = (double)i / 399.0;
    for (int i = 0; i < 420; i++) raw[n++] = pow(10.0, -5.0 + 5.0 * (double)i / 419.0);
    for (int i = 0; i < 40; i++)  raw[n++] = 1.0 - pow(10.0, -5.0 + 4.0 * (double)i / 39.0);
    qsort(raw, (size_t)n, sizeof(double), s8_cmp_dbl);
    int ny = 0;
    for (int i = 0; i < n; i++) {
        if (i == 0 || raw[i] - raw[ny - 1] > 1e-13) {
            raw[ny++] = raw[i];
        }
    }
    G->ny = ny;
    G->nR = T->nR;

    double MONO[31][31];
    for (int k = 0; k <= S8_DEG; k++) {
        long c_nk = s8_comb_small(S8_DEG, k);
        for (int j = 0; j <= S8_DEG; j++) {
            if (j < k) MONO[k][j] = 0.0;
            else MONO[k][j] = (double)(c_nk * s8_comb_small(S8_DEG - k, j - k) * (((j - k) & 1) ? -1L : 1L));
        }
    }

    for (int m = 0; m < ny; m++) {
        double ym = raw[m], zm = 1.0 - ym;
        G->y[m] = ym;
        G->V[m] = 16.0 * ym * ym * ym;
        double y2 = ym * ym;
        G->SC[m] = (y2 < 1.0 ? (y2 > 1e-6 ? y2 : 1e-6) : 1.0);
        double ypow[36];
        ypow[0] = 1.0;
        for (int p = 1; p <= 35; p++) ypow[p] = ypow[p - 1] * ym;
        for (int k = 0; k <= S8_DEG; k++) {
            G->BB[m][k] = (double)s8_comb_small(S8_DEG, k) * pow(ym, k) * pow(zm, S8_DEG - k);
            double lb = 0.0;
            for (int j = 0; j <= S8_DEG; j++) {
                double lm = 4.0 * j * (j - 1) * ypow[j + 1] - 4.0 * j * (j + 1) * ypow[j + 3];
                lb += lm * MONO[k][j];
            }
            G->LB[m][k] = lb;
        }
    }

    for (int i = 0; i < T->nR; i++) {
        G->Rg[i] = (double)T->R_milli[i] / 1000.0;
        double wr = 1.0 / (G->Rg[i] * G->Rg[i]);
        double yc = (i + 1 < T->nR) ? (1.0 / (((double)T->R_milli[i + 1] / 1000.0) * ((double)T->R_milli[i + 1] / 1000.0))) : 0.0;
        G->yc[i] = yc;
        for (int k = 0; k <= S8_DEG; k++) {
            double ck = (double)s8_comb_small(S8_DEG, k);
            G->BR[i][k] = ck * pow(wr, k) * pow(1.0 - wr, S8_DEG - k);
            G->BC[i][k] = ck * pow(yc, k) * pow(1.0 - yc, S8_DEG - k);
        }
    }
}

static inline void s8_toint_monotone(const double x[31], double mult, int64_t b_out[31]) {
    for (int k = 0; k <= S8_DEG; k++) {
        double v = x[k] * mult * (double)S8_DEN;
        if (!(v >= 0.0)) v = 0.0;
        b_out[k] = (int64_t)v + 1;
        if (k > 0 && b_out[k] < b_out[k - 1]) b_out[k] = b_out[k - 1];
    }
}

static inline int s8_lp_solve_scaled(const double ob[31], int m_rows,
                                     const double *A_in, const double *b_in,
                                     const double cs[31], double x_out[31]) {
    const int nv = 31, m_tot = m_rows + S8_DEG;
    double *A_ub = (double *)calloc((size_t)(m_tot * nv), sizeof(double));
    double *b_ub = (double *)calloc((size_t)m_tot, sizeof(double));
    iv_require(A_ub && b_ub, "calloc s8_lp_solve_scaled");
    for (int r = 0; r < m_rows; r++) {
        for (int k = 0; k < nv; k++) A_ub[r * nv + k] = A_in[r * nv + k] * cs[k];
        b_ub[r] = b_in[r];
    }
    for (int k = 0; k < S8_DEG; k++) {
        A_ub[(m_rows + k) * nv + k] = cs[k] / cs[k + 1];
        A_ub[(m_rows + k) * nv + k + 1] = -1.0;
        b_ub[m_rows + k] = 0.0;
    }
    double c_ob[31], cmax = 0.0, u[31];
    for (int k = 0; k < nv; k++) {
        c_ob[k] = ob[k] * cs[k];
        if (fabs(c_ob[k]) > cmax) cmax = fabs(c_ob[k]);
    }
    if (cmax <= 0.0) cmax = 1.0;
    for (int k = 0; k < nv; k++) c_ob[k] /= cmax;
    int ok = s8_linprog_min_ub(nv, m_tot, c_ob, A_ub, b_ub, NULL, u);
    if (ok) {
        for (int k = 0; k < nv; k++) x_out[k] = u[k] * cs[k];
    }
    free(A_ub); free(b_ub);
    return ok;
}

static inline int s8_lp_lib_cand(const s8_lp_grid_t *G, double lam, double Rt, int64_t b_out[31]) {
    const int nv = 31, m_tot = G->ny + S8_DEG;
    double *A_ub = (double *)calloc((size_t)(m_tot * nv), sizeof(double));
    double *b_ub = (double *)calloc((size_t)m_tot, sizeof(double));
    iv_require(A_ub && b_ub, "calloc s8_lp_lib_cand");
    for (int m = 0; m < G->ny; m++) {
        double sum_g = 0.0;
        for (int k = 0; k < nv; k++) {
            double g_mk = lam * 0.998 * G->BB[m][k] - G->LB[m][k] - 1.002 * G->V[m] * G->BB[m][k];
            A_ub[m * nv + k] = -g_mk / G->SC[m];
            sum_g += g_mk;
        }
        b_ub[m] = (-1.002 * G->V[m] + 1e-9 * sum_g) / G->SC[m];
    }
    for (int k = 0; k < S8_DEG; k++) {
        A_ub[(G->ny + k) * nv + k] = 1.0;
        A_ub[(G->ny + k) * nv + k + 1] = -1.0;
        b_ub[G->ny + k] = 0.0;
    }
    double yt = 1.0 / (Rt * Rt), c_ob[31], u[31], x[31];
    for (int k = 0; k < nv; k++)
        c_ob[k] = (double)s8_comb_small(S8_DEG, k) * pow(yt, k) * pow(1.0 - yt, S8_DEG - k);
    int ok = s8_linprog_min_ub(nv, m_tot, c_ob, A_ub, b_ub, NULL, u);
    free(A_ub); free(b_ub);
    if (!ok) return 0;
    for (int k = 0; k < nv; k++) x[k] = 1e-9 + u[k];
    s8_toint_monotone(x, 1.0 + 1e-6, b_out);
    return 1;
}

static inline int s8_lp_start_cand(const s8_lp_grid_t *G, const double *data, int ix,
                                   const int64_t *b_old, double tie, int64_t b_out[31]) {
    const int nv = 31, nR = G->nR;
    int m_max = (nR - ix) + G->ny + 2;
    double *A_in = (double *)calloc((size_t)(m_max * nv), sizeof(double));
    double *b_in = (double *)calloc((size_t)m_max, sizeof(double));
    iv_require(A_in && b_in, "calloc s8_lp_start_cand");
    int mr = 0;
    for (int i = ix; i < nR; i++) {
        for (int k = 0; k < nv; k++) A_in[mr * nv + k] = -G->BC[i][k] / data[i];
        b_in[mr] = -(1.0 + 1e-6);
        mr++;
    }
    if (ix > 0 && b_old != NULL) {
        double o[31];
        for (int k = 0; k < nv; k++) o[k] = (double)b_old[k] / (double)S8_DEN;
        double y_cut = (1.0 - 1e-9) / (G->Rg[ix] * G->Rg[ix]);
        for (int m = 0; m < G->ny; m++) {
            if (G->y[m] < y_cut) continue;
            double go = 0.0;
            for (int k = 0; k < nv; k++) go += G->BB[m][k] * o[k];
            for (int k = 0; k < nv; k++) A_in[mr * nv + k] = -G->BB[m][k] / go;
            b_in[mr] = -(1.0 + tie);
            mr++;
        }
        double go_c = 0.0;
        for (int k = 0; k < nv; k++) go_c += G->BC[ix - 1][k] * o[k];
        for (int k = 0; k < nv; k++) A_in[mr * nv + k] = -G->BC[ix - 1][k] / go_c;
        b_in[mr] = -(1.0 + tie);
        mr++;
    }
    double xp[S8_MAX_NR], fp[S8_MAX_NR], cs[31], ob[31], x[31];
    for (int i = 0; i < nR; i++) {
        int j = nR - 1 - i;
        xp[i] = 1.0 / (G->Rg[j] * G->Rg[j]);
        fp[i] = data[j];
    }
    for (int k = 0; k < nv; k++) {
        cs[k] = s8_interp1d((double)k / (double)S8_DEG, nR, xp, fp);
        if (cs[k] < 1e-12) cs[k] = 1e-12;
        ob[k] = 0.0;
        for (int i = 0; i < nR; i++) ob[k] += G->BR[i][k] / data[i];
    }
    int ok = s8_lp_solve_scaled(ob, mr, A_in, b_in, cs, x);
    free(A_in); free(b_in);
    if (!ok) return 0;
    s8_toint_monotone(x, 1.0 + 1e-7, b_out);
    return 1;
}

static inline int s8_lp_step_cand(const s8_lp_grid_t *G, const int64_t b0[31], double de,
                                  const double *wt, double mg, int64_t b_out[31]) {
    const int nv = 31, ny = G->ny, mr = 2 * ny;
    double *A_in = (double *)calloc((size_t)(mr * nv), sizeof(double));
    double *b_in = (double *)calloc((size_t)mr, sizeof(double));
    double g0[900], o[31];
    iv_require(A_in && b_in, "calloc s8_lp_step_cand");
    for (int k = 0; k < nv; k++) o[k] = (double)b0[k] / (double)S8_DEN;
    for (int m = 0; m < ny; m++) {
        double gm = 0.0, lm = 0.0;
        for (int k = 0; k < nv; k++) { gm += G->BB[m][k] * o[k]; lm += G->LB[m][k] * o[k]; }
        g0[m] = gm;
        double L0 = lm + G->V[m] * gm, sc = gm / de;
        for (int k = 0; k < nv; k++) {
            A_in[m * nv + k] = -(G->BB[m][k] / de - G->LB[m][k] - G->V[m] * G->BB[m][k]) / sc;
            A_in[(ny + m) * nv + k] = -(G->BB[m][k] / de) / sc;
        }
        b_in[m] = -(gm / de) / sc - mg;
        b_in[ny + m] = -(gm / de + L0) / sc - mg;
    }
    double cs[31], ob[31], x[31];
    for (int k = 0; k < nv; k++) {
        cs[k] = s8_interp1d((double)k / (double)S8_DEG, ny, G->y, g0);
        if (cs[k] < 1e-12) cs[k] = 1e-12;
        ob[k] = 0.0;
        for (int i = 0; i < G->nR; i++) ob[k] += G->BR[i][k] * wt[i];
    }
    int ok = s8_lp_solve_scaled(ob, mr, A_in, b_in, cs, x);
    free(A_in); free(b_in);
    if (!ok) return 0;
    s8_toint_monotone(x, 1.0 + 1e-9, b_out);
    return 1;
}

#endif /* G2_STEP08_GROWTH_LP_MPFR_H */
