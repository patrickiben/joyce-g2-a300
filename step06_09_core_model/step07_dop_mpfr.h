#ifndef G2_STEP07_DOP_MPFR_H
#define G2_STEP07_DOP_MPFR_H

/*
 * Step 7 Exact Integer G2 Frame Calculus and 132-Word Operator D = d P_14 d^*
 * on EH_1 x T^3 in 192-bit Outward-Rounded MPFR Ball Arithmetic.
 */

#include "step07_tables_mpfr.h"

#define S7_MAX_WORDS 140
#define S7_NJ 15
#define S7_NF 10

typedef struct {
    int a;
    int b;
    int is_der;
    int jet;
    int ang_re[S7_NF];
    int ang_im[S7_NF];
} s7_word_key_t;

typedef struct {
    int n_words;
    s7_word_key_t words[S7_MAX_WORDS];
    /* Exact integer 3 * M_{a,b}[35][35] */
    int M3[11][11][35][35];
    /* Precomputed 192-bit complex ball action v[kind][ib][k][w][o][35] = (th * M3^T / 3) */
    /* kind 0: ib=0 (1), k=0 (1), no=10; kind 1: ib=0..1 (2), k=0..1 (2), no=4; kind 2: ib=0 (1), k=0..2 (3), no=3 */
    mcb_t V0[1][S7_MAX_WORDS][10][35];
    mcb_t V1[2][2][S7_MAX_WORDS][4][35];
    mcb_t V2[3][S7_MAX_WORDS][3][35];

    /* Jet metadata: ro[j] in {0,1,2}, tor_len[j] in {0,1,2}, tor_idx[j][0..1] */
    int jet_ro[S7_NJ];
    int jet_tlen[S7_NJ];
    int jet_t0[S7_NJ];
    int jet_t1[S7_NJ];
} s7_dop_t;

static inline int s7_sort_tuple(const int *in_arr, int len, int *out_arr) {
    for (int i = 0; i < len; i++) out_arr[i] = in_arr[i];
    int sgn = 1;
    for (int i = 0; i < len; i++) {
        for (int j = 0; j < len - 1 - i; j++) {
            if (out_arr[j] == out_arr[j + 1]) return 0;
            if (out_arr[j] > out_arr[j + 1]) {
                int t = out_arr[j];
                out_arr[j] = out_arr[j + 1];
                out_arr[j + 1] = t;
                sgn = -sgn;
            }
        }
    }
    for (int i = 0; i + 1 < len; i++) {
        if (out_arr[i] == out_arr[i + 1]) return 0;
    }
    return sgn;
}

static inline int s7_find_comb(int forms[][7], int n_forms, int p, const int *tup) {
    for (int i = 0; i < n_forms; i++) {
        int match = 1;
        for (int k = 0; k < p; k++) {
            if (forms[i][k] != tup[k]) { match = 0; break; }
        }
        if (match) return i;
    }
    iv_require(0, "s7_find_comb tuple not found");
    return -1;
}

static inline int s7_gen_combs(int p, int out[][7]) {
    int cnt = 0;
    int idx[7];
    if (p == 0) return 1;
    for (int i = 0; i < p; i++) idx[i] = i;
    while (1) {
        for (int i = 0; i < p; i++) out[cnt][i] = idx[i];
        cnt++;
        int pos = p - 1;
        while (pos >= 0 && idx[pos] == 7 - p + pos) pos--;
        if (pos < 0) break;
        idx[pos]++;
        for (int j = pos + 1; j < p; j++) idx[j] = idx[j - 1] + 1;
    }
    return cnt;
}

static inline int s7_lookup_jet(const s7_dop_t *dop, int ro, int tlen, int t0, int t1) {
    if (tlen == 2 && t0 > t1) { int tmp = t0; t0 = t1; t1 = tmp; }
    for (int j = 0; j < S7_NJ; j++) {
        if (dop->jet_ro[j] == ro && dop->jet_tlen[j] == tlen) {
            if (tlen == 0) return j;
            if (tlen == 1 && dop->jet_t0[j] == t0) return j;
            if (tlen == 2 && dop->jet_t0[j] == t0 && dop->jet_t1[j] == t1) return j;
        }
    }
    iv_require(0, "s7_lookup_jet invalid jet");
    return -1;
}

static inline void s7_dop_init(s7_dop_t *dop) {
    /* 1. Build 15 jet descriptors matching frame.py line 35 */
    int jidx = 0;
    for (int r = 0; r < 3; r++) {
        dop->jet_ro[jidx] = r; dop->jet_tlen[jidx] = 0;
        dop->jet_t0[jidx] = -1; dop->jet_t1[jidx] = -1; jidx++;
    }
    for (int i = 0; i < 3; i++) {
        dop->jet_ro[jidx] = 0; dop->jet_tlen[jidx] = 1;
        dop->jet_t0[jidx] = i; dop->jet_t1[jidx] = -1; jidx++;
    }
    for (int i = 0; i < 3; i++) {
        dop->jet_ro[jidx] = 1; dop->jet_tlen[jidx] = 1;
        dop->jet_t0[jidx] = i; dop->jet_t1[jidx] = -1; jidx++;
    }
    for (int i = 0; i < 3; i++) {
        for (int k = i; k < 3; k++) {
            dop->jet_ro[jidx] = 0; dop->jet_tlen[jidx] = 2;
            dop->jet_t0[jidx] = i; dop->jet_t1[jidx] = k; jidx++;
        }
    }
    iv_require(jidx == S7_NJ, "S7_NJ == 15");

    /* 2. Build combinations for p = 2, 3, 4, 5 */
    int F2[21][7], F3[35][7], F4[35][7], F5[21][7];
    iv_require(s7_gen_combs(2, F2) == 21, "C(7,2)==21");
    iv_require(s7_gen_combs(3, F3) == 35, "C(7,3)==35");
    iv_require(s7_gen_combs(4, F4) == 35, "C(7,4)==35");
    iv_require(s7_gen_combs(5, F5) == 21, "C(7,5)==21");

    /* Wedge matrices WED2[7][35][21], WED4[7][21][35] */
    int WED2[7][35][21];
    int WED4[7][21][35];
    memset(WED2, 0, sizeof(WED2));
    memset(WED4, 0, sizeof(WED4));
    for (int A = 0; A < 7; A++) {
        for (int a = 0; a < 21; a++) {
            int tmp[3] = {A, F2[a][0], F2[a][1]}, srt[3];
            int s = s7_sort_tuple(tmp, 3, srt);
            if (s != 0) WED2[A][s7_find_comb(F3, 35, 3, srt)][a] = s;
        }
        for (int a = 0; a < 35; a++) {
            int tmp[5] = {A, F4[a][0], F4[a][1], F4[a][2], F4[a][3]}, srt[5];
            int s = s7_sort_tuple(tmp, 5, srt);
            if (s != 0) WED4[A][s7_find_comb(F5, 21, 5, srt)][a] = s;
        }
    }

    /* Structure matrices STR2[4][35][21] and STR4[4][21][35] (frame.py lines 15-26) */
    /* DE entries: (q, i, pr0, pr1, coef) */
    static const int de_list[6][5] = {
        {0, 1, 0, 1,  1},
        {1, 1, 2, 3,  1},
        {2, 2, 0, 2,  1},
        {2, 3, 0, 3,  1},
        {3, 2, 1, 3, -1},
        {3, 3, 1, 2,  1}
    };
    int STR2[4][35][21];
    int STR4[4][21][35];
    memset(STR2, 0, sizeof(STR2));
    memset(STR4, 0, sizeof(STR4));
    for (int a = 0; a < 21; a++) {
        for (int k = 0; k < 2; k++) {
            int ik = F2[a][k];
            for (int d = 0; d < 6; d++) {
                if (de_list[d][1] == ik) {
                    int q = de_list[d][0], c = de_list[d][4];
                    int tmp[3], srt[3], pos = 0;
                    for (int m = 0; m < k; m++) tmp[pos++] = F2[a][m];
                    tmp[pos++] = de_list[d][2];
                    tmp[pos++] = de_list[d][3];
                    for (int m = k + 1; m < 2; m++) tmp[pos++] = F2[a][m];
                    int s = s7_sort_tuple(tmp, 3, srt);
                    if (s != 0) {
                        int k_sgn = (k % 2 == 0) ? 1 : -1;
                        STR2[q][s7_find_comb(F3, 35, 3, srt)][a] += k_sgn * c * s;
                    }
                }
            }
        }
    }
    for (int a = 0; a < 35; a++) {
        for (int k = 0; k < 4; k++) {
            int ik = F4[a][k];
            for (int d = 0; d < 6; d++) {
                if (de_list[d][1] == ik) {
                    int q = de_list[d][0], c = de_list[d][4];
                    int tmp[5], srt[5], pos = 0;
                    for (int m = 0; m < k; m++) tmp[pos++] = F4[a][m];
                    tmp[pos++] = de_list[d][2];
                    tmp[pos++] = de_list[d][3];
                    for (int m = k + 1; m < 4; m++) tmp[pos++] = F4[a][m];
                    int s = s7_sort_tuple(tmp, 5, srt);
                    if (s != 0) {
                        int k_sgn = (k % 2 == 0) ? 1 : -1;
                        STR4[q][s7_find_comb(F5, 21, 5, srt)][a] += k_sgn * c * s;
                    }
                }
            }
        }
    }

    /* Hodge star STAR3[35][35] (*: Lambda^3 -> Lambda^4) and STAR5[21][21] (*: Lambda^5 -> Lambda^2) */
    int STAR3[35][35], STAR5[21][21];
    memset(STAR3, 0, sizeof(STAR3));
    memset(STAR5, 0, sizeof(STAR5));
    for (int a = 0; a < 35; a++) {
        int comp[4], cp = 0, full[7], srt[7];
        for (int x = 0; x < 7; x++) {
            int in_f = 0;
            for (int k = 0; k < 3; k++) if (F3[a][k] == x) in_f = 1;
            if (!in_f) comp[cp++] = x;
        }
        for (int k = 0; k < 3; k++) full[k] = F3[a][k];
        for (int k = 0; k < 4; k++) full[3 + k] = comp[k];
        STAR3[s7_find_comb(F4, 35, 4, comp)][a] = s7_sort_tuple(full, 7, srt);
    }
    for (int a = 0; a < 21; a++) {
        int comp[2], cp = 0, full[7], srt[7];
        for (int x = 0; x < 7; x++) {
            int in_f = 0;
            for (int k = 0; k < 5; k++) if (F5[a][k] == x) in_f = 1;
            if (!in_f) comp[cp++] = x;
        }
        for (int k = 0; k < 5; k++) full[k] = F5[a][k];
        for (int k = 0; k < 2; k++) full[5 + k] = comp[k];
        STAR5[s7_find_comb(F2, 21, 2, comp)][a] = s7_sort_tuple(full, 7, srt);
    }

    /* G2 three-form phi = e^456 - sum_{i=0..2} e^{4+i} ^ OM[i] and exact integer P14_3 = 3 * P14 */
    int OM[3][21];
    int BB_num[3][21]; /* sqrt(2) * BB[i] */
    memset(OM, 0, sizeof(OM));
    memset(BB_num, 0, sizeof(BB_num));
    const int pairs_sd[3][2][3] = {
        {{0, 1, 1}, {2, 3,  1}},
        {{0, 2, 1}, {1, 3, -1}},
        {{0, 3, 1}, {1, 2,  1}}
    };
    const int pairs_asd[3][2][3] = {
        {{0, 1, 1}, {2, 3, -1}},
        {{0, 2, 1}, {1, 3,  1}},
        {{0, 3, 1}, {1, 2, -1}}
    };
    for (int i = 0; i < 3; i++) {
        for (int t = 0; t < 2; t++) {
            int p_sd[2] = {pairs_sd[i][t][0], pairs_sd[i][t][1]};
            OM[i][s7_find_comb(F2, 21, 2, p_sd)] = pairs_sd[i][t][2];
            int p_asd[2] = {pairs_asd[i][t][0], pairs_asd[i][t][1]};
            BB_num[i][s7_find_comb(F2, 21, 2, p_asd)] = pairs_asd[i][t][2];
        }
    }

    int phi[35];
    memset(phi, 0, sizeof(phi));
    {
        int t456[3] = {4, 5, 6};
        phi[s7_find_comb(F3, 35, 3, t456)] = 1;
        for (int i = 0; i < 3; i++) {
            for (int r = 0; r < 35; r++) {
                for (int c = 0; c < 21; c++) {
                    phi[r] -= WED2[4 + i][r][c] * OM[i][c];
                }
            }
        }
    }
    int phi_n2 = 0;
    for (int r = 0; r < 35; r++) phi_n2 += phi[r] * phi[r];
    iv_require(phi_n2 == 7, "phi norm^2 == 7");

    int Y3[7][21][35];
    for (int m = 0; m < 7; m++)
        for (int c = 0; c < 21; c++)
            for (int r = 0; r < 35; r++) Y3[m][c][r] = WED2[m][r][c];

    int phiv[7][21];
    memset(phiv, 0, sizeof(phiv));
    for (int v = 0; v < 7; v++)
        for (int c = 0; c < 21; c++)
            for (int r = 0; r < 35; r++) phiv[v][c] += Y3[v][c][r] * phi[r];

    int P14_3[21][21];
    for (int i = 0; i < 21; i++) {
        for (int j = 0; j < 21; j++) {
            int s = 0;
            for (int v = 0; v < 7; v++) s += phiv[v][i] * phiv[v][j];
            P14_3[i][j] = (i == j ? 3 : 0) - s;
        }
    }

    /* W2_11[11][35][21] and V4_11[11][21][35] = - STAR5 * W4_11 * STAR3 */
    int W2_11[11][35][21], W4_11[11][21][35], V4_11[11][21][35];
    for (int a = 0; a < 7; a++) {
        memcpy(W2_11[a], WED2[a], sizeof(WED2[a]));
        memcpy(W4_11[a], WED4[a], sizeof(WED4[a]));
    }
    for (int q = 0; q < 4; q++) {
        memcpy(W2_11[7 + q], STR2[q], sizeof(STR2[q]));
        memcpy(W4_11[7 + q], STR4[q], sizeof(STR4[q]));
    }
    for (int b = 0; b < 11; b++) {
        int tmp[21][35];
        memset(tmp, 0, sizeof(tmp));
        for (int i = 0; i < 21; i++)
            for (int k = 0; k < 35; k++)
                if (W4_11[b][i][k] != 0)
                    for (int j = 0; j < 35; j++)
                        tmp[i][j] += W4_11[b][i][k] * STAR3[k][j];
        memset(V4_11[b], 0, sizeof(V4_11[b]));
        for (int i = 0; i < 21; i++)
            for (int k = 0; k < 21; k++)
                if (STAR5[i][k] != 0)
                    for (int j = 0; j < 35; j++)
                        V4_11[b][i][j] -= STAR5[i][k] * tmp[k][j];
    }

    /* M3[a][b] = W2_11[a] * P14_3 * V4_11[b] (35 x 35 exact integers) */
    for (int a = 0; a < 11; a++) {
        int wp[35][21];
        memset(wp, 0, sizeof(wp));
        for (int i = 0; i < 35; i++)
            for (int k = 0; k < 21; k++)
                if (W2_11[a][i][k] != 0)
                    for (int j = 0; j < 21; j++)
                        wp[i][j] += W2_11[a][i][k] * P14_3[k][j];
        for (int b = 0; b < 11; b++) {
            for (int i = 0; i < 35; i++) {
                for (int j = 0; j < 35; j++) {
                    int s = 0;
                    for (int k = 0; k < 21; k++) s += wp[i][k] * V4_11[b][k][j];
                    dop->M3[a][b][i][j] = s;
                }
            }
            /* For a in 0..6 (e^a ^ P14), phi . M3[a][b] == 0 individually */
            if (a < 7) {
                for (int j = 0; j < 35; j++) {
                    int dot_p = 0;
                    for (int i = 0; i < 35; i++) dot_p += phi[i] * dop->M3[a][b][i][j];
                    iv_require(dot_p == 0, "phi . M3[a<7] != 0");
                }
            }
        }
    }
    /* For structure terms a in 7..10, g_7 = g_10 - g_9 and g_8 = 2*g_9 for all R > 1,
     * so d(*phi) = 0 <=> phi.(M3[7]+M3[10]) == 0 and phi.(-M3[7]+2*M3[8]+M3[9]) == 0 */
    for (int b = 0; b < 11; b++) {
        for (int j = 0; j < 35; j++) {
            int d1 = 0, d2 = 0;
            for (int i = 0; i < 35; i++) {
                d1 += phi[i] * (dop->M3[7][b][i][j] + dop->M3[10][b][i][j]);
                d2 += phi[i] * (-dop->M3[7][b][i][j] + 2 * dop->M3[8][b][i][j] + dop->M3[9][b][i][j]);
            }
            iv_require(d1 == 0 && d2 == 0, "phi . D_struct != 0");
        }
    }

    /* 3. Enumerate exact words (a, b, is_der) with M3[a][b] != 0 (dop.py lines 18-46) */
    dop->n_words = 0;
    for (int pass = 0; pass < 2; pass++) {
        for (int a = 0; a < (pass == 0 ? 11 : 1); a++) {
            for (int b = 0; b < 11; b++) {
                int nz = 0;
                for (int i = 0; i < 35 && !nz; i++)
                    for (int j = 0; j < 35; j++)
                        if (dop->M3[a][b][i][j] != 0) { nz = 1; break; }
                if (!nz) continue;
                iv_require(dop->n_words < S7_MAX_WORDS, "S7_MAX_WORDS overflow");
                s7_word_key_t *wk = &dop->words[dop->n_words++];
                wk->a = a;
                wk->b = b;
                wk->is_der = pass;

                int eff_a = (pass == 1) ? 7 : a;
                char ka = (eff_a == 0) ? 'R' : (eff_a <= 3 ? 'X' : (eff_a <= 6 ? 'T' : 'I'));
                char kb = (b == 0) ? 'R' : (b <= 3 ? 'X' : (b <= 6 ? 'T' : 'I'));
                int ro = (ka == 'R' ? 1 : 0) + (kb == 'R' ? 1 : 0);
                int tlen = 0, t0 = -1, t1 = -1;
                if (ka == 'T') { t0 = eff_a - 4; tlen++; }
                if (kb == 'T') {
                    if (tlen == 0) t0 = b - 4;
                    else t1 = b - 4;
                    tlen++;
                }
                wk->jet = s7_lookup_jet(dop, ro, tlen, t0, t1);
                memset(wk->ang_re, 0, sizeof(wk->ang_re));
                memset(wk->ang_im, 0, sizeof(wk->ang_im));

                if (ka == 'X' && kb == 'X') {
                    if (eff_a == 1 && b == 1) { wk->ang_re[2] = -1; }
                    else if (eff_a == 1 && b == 2) { wk->ang_re[5] = -1; wk->ang_re[4] = -1; wk->ang_re[7] = -1; wk->ang_re[6] = 1; }
                    else if (eff_a == 2 && b == 1) { wk->ang_re[5] = -1; wk->ang_re[7] = -1; }
                    else if (eff_a == 1 && b == 3) { wk->ang_im[5] = 1; wk->ang_im[4] = 1; wk->ang_im[7] = -1; wk->ang_im[6] = 1; }
                    else if (eff_a == 3 && b == 1) { wk->ang_im[5] = 1; wk->ang_im[7] = -1; }
                    else if (eff_a == 2 && b == 2) { wk->ang_re[8] = -1; wk->ang_re[9] = -1; wk->ang_re[3] = -2; wk->ang_re[2] = 2; }
                    else if (eff_a == 3 && b == 3) { wk->ang_re[8] = 1; wk->ang_re[9] = 1; wk->ang_re[3] = -2; wk->ang_re[2] = 2; }
                    else if (eff_a == 2 && b == 3) { wk->ang_im[8] = 1; wk->ang_im[9] = -1; wk->ang_im[1] = -2; }
                    else if (eff_a == 3 && b == 2) { wk->ang_im[8] = 1; wk->ang_im[9] = -1; wk->ang_im[1] = 2; }
                } else if (ka == 'X' || kb == 'X') {
                    int xid = (ka == 'X') ? eff_a : b;
                    if (xid == 1) { wk->ang_im[1] = 1; }
                    else if (xid == 2) { wk->ang_im[4] = 1; wk->ang_im[6] = 1; }
                    else if (xid == 3) { wk->ang_re[4] = 1; wk->ang_re[6] = -1; }
                } else {
                    wk->ang_re[0] = 1;
                }
            }
        }
    }
    iv_require(dop->n_words == 132, "expected exactly 132 words in D = d P_14 d^*");

    /* 4. Precompute 192-bit complex balls V0, V1, V2 = (th * M3^T / 3) */
    mb_t two_b, three_b, s2_b, inv_s2, half_b, coef_b;
    mb_init(&two_b); mb_init(&three_b); mb_init(&s2_b);
    mb_init(&inv_s2); mb_init(&half_b); mb_init(&coef_b);
    mb_set_si(&two_b, 2);
    mb_set_si(&three_b, 3);
    mb_sqrt(&s2_b, &two_b);
    mb_set_si(&coef_b, 1);
    mb_div(&inv_s2, &coef_b, &s2_b);
    mb_set_frac_si(&half_b, 1, 2);

    /* Kind 0: 10 forms VF[:, o], ib = 0, k = 0, PHS = 1 */
    mcb_t th0[10][35];
    for (int o = 0; o < 10; o++)
        for (int x = 0; x < 35; x++) mcb_init(&th0[o][x]);
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            int o = 3 * i + j;
            for (int x = 0; x < 35; x++) {
                int s = 0;
                for (int c = 0; c < 21; c++) s += WED2[4 + i][x][c] * OM[j][c];
                mb_set_si(&coef_b, s);
                mb_mul(&th0[o][x].re, &coef_b, &inv_s2);
                mb_set_si(&th0[o][x].im, 0);
            }
        }
    }
    {
        int t456[3] = {4, 5, 6};
        for (int x = 0; x < 35; x++) { mb_set_si(&th0[9][x].re, 0); mb_set_si(&th0[9][x].im, 0); }
        mb_set_si(&th0[9][s7_find_comb(F3, 35, 3, t456)].re, 1);
    }

    for (int w = 0; w < dop->n_words; w++) {
        int a = dop->words[w].a, b = dop->words[w].b;
        for (int o = 0; o < 10; o++) {
            for (int y = 0; y < 35; y++) {
                mcb_init(&dop->V0[0][w][o][y]);
                for (int x = 0; x < 35; x++) {
                    int m_yx = dop->M3[a][b][y][x];
                    if (m_yx != 0) {
                        mb_set_frac_si(&coef_b, m_yx, 3);
                        mb_fma(&dop->V0[0][w][o][y].re, &th0[o][x].re, &coef_b);
                    }
                }
            }
        }
    }
    for (int o = 0; o < 10; o++)
        for (int x = 0; x < 35; x++) mcb_clear(&th0[o][x]);

    /* Kind 1: XI1[35][4][4], BLK[1] = {{3, 1}, {0, 2}}, PHS[1] = {{1, i}, {1, i}},
     * U1 = 1/sqrt(2) * [[1,1,0,0],[i,-i,0,0],[0,0,1,1],[0,0,i,-i]] */
    int XI1[4][4][35]; /* [o][c_frame][35] */
    memset(XI1, 0, sizeof(XI1));
    static const int tor_pairs[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    for (int o = 0; o < 3; o++) {
        for (int cf = 0; cf < 4; cf++) {
            int tmp[3] = {4 + tor_pairs[o][0], 4 + tor_pairs[o][1], cf}, srt[3];
            int s = s7_sort_tuple(tmp, 3, srt);
            XI1[o][cf][s7_find_comb(F3, 35, 3, srt)] = s;
        }
    }
    static const int eh_triples[4][4] = {
        {1, 2, 3,  1}, {0, 2, 3, -1}, {0, 1, 3,  1}, {0, 1, 2, -1}
    };
    for (int cf = 0; cf < 4; cf++) {
        int srt[3] = {eh_triples[cf][0], eh_triples[cf][1], eh_triples[cf][2]};
        XI1[3][cf][s7_find_comb(F3, 35, 3, srt)] = eh_triples[cf][3];
    }
    /* U1[cf][c]: Re and Im in {-1, 0, 1} * (1/sqrt(2)) */
    static const int U1_re[4][4] = {{1, 1, 0, 0}, {0,  0, 0, 0}, {0, 0, 1, 1}, {0, 0, 0,  0}};
    static const int U1_im_exact[4][4] = {{0, 0, 0, 0}, {1, -1, 0, 0}, {0, 0, 0, 0}, {0, 0, 1, -1}};
    static const int BLK1[2][2] = {{3, 1}, {0, 2}};

    for (int ib = 0; ib < 2; ib++) {
        for (int k = 0; k < 2; k++) {
            int c = BLK1[ib][k];
            mcb_t th1[4][35];
            for (int o = 0; o < 4; o++) {
                for (int x = 0; x < 35; x++) {
                    mcb_init(&th1[o][x]);
                    int sr = 0, si = 0;
                    for (int cf = 0; cf < 4; cf++) {
                        sr += XI1[o][cf][x] * U1_re[cf][c];
                        si += XI1[o][cf][x] * U1_im_exact[cf][c];
                    }
                    /* Multiply by PHS = 1 (k==0) or +i (k==1): (sr + i*si)*i = -si + i*sr */
                    int fr = (k == 0) ? sr : -si;
                    int fi = (k == 0) ? si : sr;
                    mb_set_si(&coef_b, fr);
                    mb_mul(&th1[o][x].re, &coef_b, &inv_s2);
                    mb_set_si(&coef_b, fi);
                    mb_mul(&th1[o][x].im, &coef_b, &inv_s2);
                }
            }
            for (int w = 0; w < dop->n_words; w++) {
                int a = dop->words[w].a, b = dop->words[w].b;
                for (int o = 0; o < 4; o++) {
                    for (int y = 0; y < 35; y++) {
                        mcb_init(&dop->V1[ib][k][w][o][y]);
                        for (int x = 0; x < 35; x++) {
                            int m_yx = dop->M3[a][b][y][x];
                            if (m_yx != 0) {
                                mb_set_frac_si(&coef_b, m_yx, 3);
                                mb_fma(&dop->V1[ib][k][w][o][y].re, &th1[o][x].re, &coef_b);
                                mb_fma(&dop->V1[ib][k][w][o][y].im, &th1[o][x].im, &coef_b);
                            }
                        }
                    }
                }
            }
            for (int o = 0; o < 4; o++)
                for (int x = 0; x < 35; x++) mcb_clear(&th1[o][x]);
        }
    }

    /* Kind 2: BLK[2] = {{0, 1, 2}}, PHS = {{1, 1, 1}},
     * oform(2, o, c) = W2[4 + o] @ (BB @ U2[:, c]), where BB = BB_num / sqrt(2),
     * U2 = [[1, 0, 0], [0, 1/sqrt(2), 1/sqrt(2)], [0, i/sqrt(2), -i/sqrt(2)]]
     * => c=0: BB_num[0]/sqrt(2); c=1: (BB_num[1] + i*BB_num[2])/2; c=2: (BB_num[1] - i*BB_num[2])/2! */
    for (int k = 0; k < 3; k++) {
        mcb_t th2[3][35];
        for (int o = 0; o < 3; o++) {
            for (int x = 0; x < 35; x++) {
                mcb_init(&th2[o][x]);
                int wbb[3] = {0, 0, 0};
                for (int bi = 0; bi < 3; bi++)
                    for (int p = 0; p < 21; p++) wbb[bi] += WED2[4 + o][x][p] * BB_num[bi][p];
                if (k == 0) {
                    mb_set_si(&coef_b, wbb[0]);
                    mb_mul(&th2[o][x].re, &coef_b, &inv_s2);
                    mb_set_si(&th2[o][x].im, 0);
                } else if (k == 1) {
                    mb_set_si(&coef_b, wbb[1]);
                    mb_mul(&th2[o][x].re, &coef_b, &half_b);
                    mb_set_si(&coef_b, wbb[2]);
                    mb_mul(&th2[o][x].im, &coef_b, &half_b);
                } else {
                    mb_set_si(&coef_b, wbb[1]);
                    mb_mul(&th2[o][x].re, &coef_b, &half_b);
                    mb_set_si(&coef_b, -wbb[2]);
                    mb_mul(&th2[o][x].im, &coef_b, &half_b);
                }
            }
        }
        for (int w = 0; w < dop->n_words; w++) {
            int a = dop->words[w].a, b = dop->words[w].b;
            for (int o = 0; o < 3; o++) {
                for (int y = 0; y < 35; y++) {
                    mcb_init(&dop->V2[k][w][o][y]);
                    for (int x = 0; x < 35; x++) {
                        int m_yx = dop->M3[a][b][y][x];
                        if (m_yx != 0) {
                            mb_set_frac_si(&coef_b, m_yx, 3);
                            mb_fma(&dop->V2[k][w][o][y].re, &th2[o][x].re, &coef_b);
                            mb_fma(&dop->V2[k][w][o][y].im, &th2[o][x].im, &coef_b);
                        }
                    }
                }
            }
        }
        for (int o = 0; o < 3; o++)
            for (int x = 0; x < 35; x++) mcb_clear(&th2[o][x]);
    }

    mb_clear(&two_b); mb_clear(&three_b); mb_clear(&s2_b);
    mb_clear(&inv_s2); mb_clear(&half_b); mb_clear(&coef_b);
}

/* Integer power R^i for i in [-6, 2] */
static inline void s7_mb_ipow(mb_t *out, const mb_t *x, int p) {
    if (p == 0) { mb_set_si(out, 1); return; }
    mb_t base, acc;
    mb_init(&base); mb_init(&acc);
    if (p > 0) {
        mb_set(&base, x);
    } else {
        mb_set_si(&acc, 1);
        mb_div(&base, &acc, x);
        p = -p;
    }
    mb_set_si(&acc, 1);
    for (int k = 0; k < p; k++) mb_mul(&acc, &acc, &base);
    mb_set(out, &acc);
    mb_clear(&base); mb_clear(&acc);
}

typedef struct { int c; int i; int j; } s7_mon_t;

/* Exact monomial tables GM[0..10] and DM[0..10] from cert_en.py lines 56-59 */
static inline int s7_get_gm_mon(int idx, const s7_mon_t **out) {
    static const s7_mon_t g0[] = {{1, -2, 1}};
    static const s7_mon_t g1[] = {{2,  1, -1}};
    static const s7_mon_t g2[] = {{1, -1, 0}};
    static const s7_mon_t g4[] = {{1,  0, 0}};
    static const s7_mon_t g7[] = {{1,  1, -1}, {1, -3, -1}};
    static const s7_mon_t g8[] = {{2, -3, 1}};
    static const s7_mon_t g9[] = {{1, -3, 1}};
    switch (idx) {
        case 0: *out = g0; return 1;
        case 1: case 10: *out = g1; return 1;
        case 2: case 3:  *out = g2; return 1;
        case 4: case 5: case 6: *out = g4; return 1;
        case 7: *out = g7; return 2;
        case 8: *out = g8; return 1;
        case 9: *out = g9; return 1;
        default: *out = NULL; return 0;
    }
}

static inline int s7_get_dm_mon(int idx, const s7_mon_t **out) {
    static const s7_mon_t d0[] = {{2, -5, 0}};
    static const s7_mon_t d1[] = {{2, -2, 0}, {-4, 2, -2}};
    static const s7_mon_t d2[] = {{-1, -4, 1}};
    static const s7_mon_t d7[] = {{1, -2, 0}, {-3, -6, 0}, {-2, 2, -2}, {-2, -2, -2}};
    static const s7_mon_t d8[] = {{-2, -2, 0}, {6, -6, 0}};
    static const s7_mon_t d9[] = {{-1, -2, 0}, {3, -6, 0}};
    switch (idx) {
        case 0: *out = d0; return 1;
        case 1: case 10: *out = d1; return 2;
        case 2: case 3:  *out = d2; return 1;
        case 4: case 5: case 6: *out = NULL; return 0;
        case 7: *out = d7; return 4;
        case 8: *out = d8; return 2;
        case 9: *out = d9; return 2;
        default: *out = NULL; return 0;
    }
}

/* Evaluate signed word scalars z[0..131] and absolute-monomial majorants za[0..131] at (R, q) */
static inline void s7_eval_word_scalars(const s7_dop_t *dop, const mb_t *R, const mb_t *q,
                                 mb_t *z_out, mb_t *za_out) {
    mb_t g_s[11], g_a[11], h_s[11], h_a[11], rp, qp, prod, c_b;
    for (int i = 0; i < 11; i++) {
        mb_init(&g_s[i]); mb_init(&g_a[i]); mb_init(&h_s[i]); mb_init(&h_a[i]);
    }
    mb_init(&rp); mb_init(&qp); mb_init(&prod); mb_init(&c_b);

    for (int idx = 0; idx < 11; idx++) {
        const s7_mon_t *mons = NULL;
        int nm = s7_get_gm_mon(idx, &mons);
        mb_set_si(&g_s[idx], 0); mb_set_si(&g_a[idx], 0);
        for (int m = 0; m < nm; m++) {
            s7_mb_ipow(&rp, R, mons[m].i);
            s7_mb_ipow(&qp, q, mons[m].j);
            mb_mul(&prod, &rp, &qp);
            mb_set_si(&c_b, mons[m].c);
            mb_fma(&g_s[idx], &c_b, &prod);
            mb_set_si(&c_b, abs(mons[m].c));
            mb_fma(&g_a[idx], &c_b, &prod);
        }
        nm = s7_get_dm_mon(idx, &mons);
        mb_set_si(&h_s[idx], 0); mb_set_si(&h_a[idx], 0);
        for (int m = 0; m < nm; m++) {
            s7_mb_ipow(&rp, R, mons[m].i);
            s7_mb_ipow(&qp, q, mons[m].j);
            mb_mul(&prod, &rp, &qp);
            mb_set_si(&c_b, mons[m].c);
            mb_fma(&h_s[idx], &c_b, &prod);
            mb_set_si(&c_b, abs(mons[m].c));
            mb_fma(&h_a[idx], &c_b, &prod);
        }
    }

    for (int w = 0; w < dop->n_words; w++) {
        int a = dop->words[w].a, b = dop->words[w].b;
        if (dop->words[w].is_der) {
            mb_set(&z_out[w], &h_s[b]);
            mb_set(&za_out[w], &h_a[b]);
        } else {
            mb_mul(&z_out[w], &g_s[a], &g_s[b]);
            mb_mul(&za_out[w], &g_a[a], &g_a[b]);
        }
        mb_up_point(&za_out[w], &za_out[w]);
    }

    for (int i = 0; i < 11; i++) {
        mb_clear(&g_s[i]); mb_clear(&g_a[i]); mb_clear(&h_s[i]); mb_clear(&h_a[i]);
    }
    mb_clear(&rp); mb_clear(&qp); mb_clear(&prod); mb_clear(&c_b);
}

/* Evaluate Bernstein-ellipse scalar majorants zE[0..131] given Rmin, Rmax, qmin, qmax */
static inline void s7_eval_word_scalars_ellipse(const s7_dop_t *dop,
                                         const mb_t *Rmin, const mb_t *Rmax,
                                         const mb_t *qmin, const mb_t *qmax,
                                         mb_t *zE_out) {
    mb_t g_e[11], h_e[11], rp, qp, prod, c_b;
    for (int i = 0; i < 11; i++) { mb_init(&g_e[i]); mb_init(&h_e[i]); }
    mb_init(&rp); mb_init(&qp); mb_init(&prod); mb_init(&c_b);

    for (int idx = 0; idx < 11; idx++) {
        const s7_mon_t *mons = NULL;
        int nm = s7_get_gm_mon(idx, &mons);
        mb_set_si(&g_e[idx], 0);
        for (int m = 0; m < nm; m++) {
            s7_mb_ipow(&rp, (mons[m].i > 0) ? Rmax : Rmin, mons[m].i);
            s7_mb_ipow(&qp, (mons[m].j > 0) ? qmax : qmin, mons[m].j);
            mb_mul(&prod, &rp, &qp);
            mb_set_si(&c_b, abs(mons[m].c));
            mb_fma(&g_e[idx], &c_b, &prod);
        }
        nm = s7_get_dm_mon(idx, &mons);
        mb_set_si(&h_e[idx], 0);
        for (int m = 0; m < nm; m++) {
            s7_mb_ipow(&rp, (mons[m].i > 0) ? Rmax : Rmin, mons[m].i);
            s7_mb_ipow(&qp, (mons[m].j > 0) ? qmax : qmin, mons[m].j);
            mb_mul(&prod, &rp, &qp);
            mb_set_si(&c_b, abs(mons[m].c));
            mb_fma(&h_e[idx], &c_b, &prod);
        }
    }

    for (int w = 0; w < dop->n_words; w++) {
        int a = dop->words[w].a, b = dop->words[w].b;
        if (dop->words[w].is_der) mb_set(&zE_out[w], &h_e[b]);
        else mb_mul(&zE_out[w], &g_e[a], &g_e[b]);
        mb_up_point(&zE_out[w], &zE_out[w]);
    }

    for (int i = 0; i < 11; i++) { mb_clear(&g_e[i]); mb_clear(&h_e[i]); }
    mb_clear(&rp); mb_clear(&qp); mb_clear(&prod); mb_clear(&c_b);
}

#endif /* G2_STEP07_DOP_MPFR_H */
