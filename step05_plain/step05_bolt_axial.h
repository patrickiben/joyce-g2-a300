/*
 * Clean-Room Outward-Rounded MPFR-192 Step 5 Bolt & Global Axial Certifier (a = 1/300).
 *
 * Certifies 100% from scratch (ZERO archived inputs):
 *   1. Positive-angular rank-9 source & homogeneous face transfer on [1/300, 7/1500]
 *      with outer face B = 1/25 and intermediate faces (103/12000, 67/4800, 59/4800).
 *   2. Global (0,0) axial budget ax(P_K, H_K, T_face):
 *        - Zero-torus-mode radial + face bound (AXIAL_MEAN),
 *        - Positive-mode Hopf mixed Dirichlet volume volM (MIXED_FACE),
 *        - Positive-mode torus-derivative Dirichlet volume volN (AXIAL / TORUS_VOLUME),
 *        - Positive-mode compact bounded 2-form flux ordin (FACE_PLAIN / PLAIN_JOIN,
 *          splitting -(1/3) L_g dq into bounded flux Q_1 and closed-form bolt_scalar from Q_0),
 *        - Positive-mode interior EH metric bulk met_inner * P_K (METRIC_FACE / bulk),
 *        - Positive-mode nonbulk exterior first-metric & principal (DEGREE_ONE / PRINCIPAL, N=150),
 *        - Positive-mode signed inner excision ex_P * P_K (EXCISION_FACE via exact 7-bit wedge algebra).
 *   3. Exact GMP rational de Casteljau evaluation of the 97 contiguous bolt cells on w in [1, 49/25]
 *      (w_b = 144) using the scale-universal degree-12 Bernstein polynomials A_UNIV_COEFF, B_UNIV_COEFF
 *      proved on all of [0, 1] in step05_plain/test_step05_exact.py.
 */

#ifndef G2_A300_STEP05_BOLT_AXIAL_H
#define G2_A300_STEP05_BOLT_AXIAL_H

#include "step05_noncore_eval.h"

static const long S5_A_UNIV[26] = {
    59052979L, 59052979L, 56349564L, 50944493L, 43447548L, 35146228L, 27503670L,
    20904309L, 15231198L, 10669701L,  6664667L,  3273307L,        0L,
           0L,  4589670L,  8700726L, 12045931L, 14333515L, 15372050L, 15199342L,
    14025285L, 12043169L,  9471389L,  6497104L,  3273307L,        0L
};

static const long S5_B_UNIV[26] = {
    45908645L, 45908645L, 43797670L, 39585327L, 33723392L, 27279110L, 21290268L,
    16195744L, 11759378L,  8239259L,  5135750L,  2519332L,        0L,
           0L,  3506202L,  6660694L,  9236820L, 11004583L, 11812547L, 11686417L,
    10788389L,  9266666L,  7288714L,  5001216L,  2519332L,        0L
};

typedef struct {
    iv_t pos_src, pos_T;
    iv_t Tg_torus, mu_radial, volM, volN, ordin_Mc, bolt_scalar, met_bulk_P, met_nonbulk_Mc, met_contact_T, ex_P;
    iv_t cells[97][4]; /* (A_c, B_c, sA_c, sB_c) outward-rounded intervals on each of 97 bolt cells */
} s5_bolt_pre_t;

static inline void s5_bolt_pre_init(s5_bolt_pre_t *bp) {
    iv_init(&bp->pos_src); iv_init(&bp->pos_T);
    iv_init(&bp->Tg_torus); iv_init(&bp->mu_radial);
    iv_init(&bp->volM); iv_init(&bp->volN); iv_init(&bp->ordin_Mc); iv_init(&bp->bolt_scalar);
    iv_init(&bp->met_bulk_P); iv_init(&bp->met_nonbulk_Mc);
    iv_init(&bp->met_contact_T); iv_init(&bp->ex_P);
    for (int i = 0; i < 97; i++)
        for (int j = 0; j < 4; j++) iv_init(&bp->cells[i][j]);
}

static inline void s5_bolt_pre_clear(s5_bolt_pre_t *bp) {
    iv_clear(&bp->pos_src); iv_clear(&bp->pos_T);
    iv_clear(&bp->Tg_torus); iv_clear(&bp->mu_radial);
    iv_clear(&bp->volM); iv_clear(&bp->volN); iv_clear(&bp->ordin_Mc); iv_clear(&bp->bolt_scalar);
    iv_clear(&bp->met_bulk_P); iv_clear(&bp->met_nonbulk_Mc);
    iv_clear(&bp->met_contact_T); iv_clear(&bp->ex_P);
    for (int i = 0; i < 97; i++)
        for (int j = 0; j < 4; j++) iv_clear(&bp->cells[i][j]);
}

/* Exact GMP de Casteljau Bernstein upper cap on [l, r] subset [0, 1] for degree 12 */
static inline void s5_split_b12(mpq_t L_out[13], mpq_t R_out[13], const mpq_t v[13], const mpq_t t) {
    mpq_t rows[13][13], omt, t1, t2;
    mpq_init(omt); mpq_init(t1); mpq_init(t2);
    mpq_set_ui(t1, 1, 1); mpq_sub(omt, t1, t);
    for (int i = 0; i < 13; i++) { mpq_init(rows[0][i]); mpq_set(rows[0][i], v[i]); }
    for (int r = 1; r < 13; r++) {
        for (int i = 0; i < 13 - r; i++) {
            mpq_init(rows[r][i]);
            mpq_mul(t1, omt, rows[r - 1][i]);
            mpq_mul(t2, t, rows[r - 1][i + 1]);
            mpq_add(rows[r][i], t1, t2);
        }
    }
    for (int r = 0; r < 13; r++) {
        mpq_set(L_out[r], rows[r][0]);
        mpq_set(R_out[r], rows[12 - r][r]);
    }
    for (int r = 0; r < 13; r++)
        for (int i = 0; i < 13 - r; i++) mpq_clear(rows[r][i]);
    mpq_clear(omt); mpq_clear(t1); mpq_clear(t2);
}

static inline void s5_cap_b12(mpq_t out, const mpq_t v[13], const mpq_t l, const mpq_t r) {
    mpq_t L1[13], R1[13], L2[13], R2[13], t2, one, num, den;
    for (int i = 0; i < 13; i++) { mpq_init(L1[i]); mpq_init(R1[i]); mpq_init(L2[i]); mpq_init(R2[i]); }
    mpq_init(t2); mpq_init(one); mpq_init(num); mpq_init(den);
    mpq_set_ui(one, 1, 1);
    s5_split_b12(L1, R1, v, l);
    mpq_sub(num, r, l); mpq_sub(den, one, l); mpq_div(t2, num, den);
    s5_split_b12(L2, R2, R1, t2);
    mpq_set(out, L2[0]);
    for (int i = 1; i < 13; i++) if (mpq_cmp(L2[i], out) > 0) mpq_set(out, L2[i]);
    for (int i = 0; i < 13; i++) { mpq_clear(L1[i]); mpq_clear(R1[i]); mpq_clear(L2[i]); mpq_clear(R2[i]); }
    mpq_clear(t2); mpq_clear(one); mpq_clear(num); mpq_clear(den);
}

static inline void s5_z_bef(iv_t *out, const iv_t *w) {
    iv_t one, three, five, eight, p, den;
    iv_init(&one); iv_init(&three); iv_init(&five); iv_init(&eight); iv_init(&p); iv_init(&den);
    iv_set_si(&one, 1); iv_set_si(&three, 3); iv_set_si(&five, 5); iv_set_si(&eight, 8);
    iv_add(&p, &one, w);
    iv_mul(&p, w, &p); iv_add(&p, &one, &p);
    iv_mul(&p, w, &p); iv_add(&p, &one, &p);
    iv_mul(&p, w, &p); iv_mul(&p, &three, &p); iv_add(&p, &eight, &p);
    iv_add(&den, w, &one); iv_mul(&den, w, &den); iv_mul(&den, &five, &den);
    iv_div(out, &p, &den);
    iv_clear(&one); iv_clear(&three); iv_clear(&five); iv_clear(&eight); iv_clear(&p); iv_clear(&den);
}

static inline void s5_v_bef(iv_t *out, const iv_t *w) {
    iv_t one, four, five, wp1, t1, t2, t3;
    iv_init(&one); iv_init(&four); iv_init(&five); iv_init(&wp1);
    iv_init(&t1); iv_init(&t2); iv_init(&t3);
    iv_set_si(&one, 1); iv_set_si(&four, 4); iv_set_si(&five, 5);
    iv_add(&wp1, w, &one);
    iv_sqr(&t1, w);
    iv_log(&t2, &wp1); iv_mul(&t2, &four, &t2);
    iv_div(&t3, &four, &wp1);
    iv_add(&t1, &t1, &t2); iv_sub(&t1, &t1, &t3);
    iv_div(&t1, &t1, &five); iv_neg(out, &t1);
    iv_clear(&one); iv_clear(&four); iv_clear(&five); iv_clear(&wp1);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3);
}

/* 7D exterior-algebra helper on bitmasks 0..127 for signed inner excision (excision_face.py lines 40-76) */
static inline int s5_popcnt7(int m) {
    int c = 0;
    for (int b = 0; b < 7; b++) if (m & (1 << b)) c++;
    return c;
}

static inline int s5_wedge_sign7(int m1, int m2) {
    if (m1 & m2) return 0;
    int inv = 0;
    for (int i = 0; i < 7; i++) {
        if (m1 & (1 << i)) {
            for (int j = 0; j < i; j++) if (m2 & (1 << j)) inv++;
        }
    }
    return (inv & 1) ? -1 : 1;
}

static inline void s5_form_wedge(iv_t out[128], const iv_t A[128], const iv_t B[128]) {
    iv_t t; iv_init(&t);
    for (int m = 0; m < 128; m++) iv_set_si(&out[m], 0);
    for (int i = 0; i < 128; i++) {
        if (mpfr_zero_p(A[i].lo) && mpfr_zero_p(A[i].hi)) continue;
        for (int j = 0; j < 128; j++) {
            int s = s5_wedge_sign7(i, j);
            if (s == 0 || (mpfr_zero_p(B[j].lo) && mpfr_zero_p(B[j].hi))) continue;
            iv_mul(&t, &A[i], &B[j]);
            if (s < 0) iv_sub(&out[i | j], &out[i | j], &t);
            else iv_add(&out[i | j], &out[i | j], &t);
        }
    }
    iv_clear(&t);
}

static inline void s5_form_iota(iv_t out[128], int idx, const iv_t A[128]) {
    for (int m = 0; m < 128; m++) iv_set_si(&out[m], 0);
    int bit = 1 << idx;
    for (int m = 0; m < 128; m++) {
        if (!(m & bit)) continue;
        int pos = 0;
        for (int j = 0; j < idx; j++) if (m & (1 << j)) pos++;
        if (pos & 1) iv_neg(&out[m ^ bit], &A[m]);
        else iv_set(&out[m ^ bit], &A[m]);
    }
}

/* Compute Gershgorin Gram operator norm of cols[0..ncols-1] on the 35 three-form masks */
static inline void s5_gershgorin_3form(iv_t *out, iv_t (*cols)[128], int ncols, const int i3[35]) {
    iv_t max_row, row_sum, dot, t, ab;
    iv_init(&max_row); iv_init(&row_sum); iv_init(&dot); iv_init(&t); iv_init(&ab);
    iv_set_si(&max_row, 0);
    for (int r = 0; r < ncols; r++) {
        iv_set_si(&row_sum, 0);
        for (int c = 0; c < ncols; c++) {
            iv_set_si(&dot, 0);
            for (int k = 0; k < 35; k++) {
                int m = i3[k];
                iv_mul(&t, &cols[r][m], &cols[c][m]);
                iv_add(&dot, &dot, &t);
            }
            iv_abs(&ab, &dot);
            iv_add(&row_sum, &row_sum, &ab);
        }
        iv_max_ab(&max_row, &max_row, &row_sum);
    }
    iv_sqrt(out, &max_row);
    iv_clear(&max_row); iv_clear(&row_sum); iv_clear(&dot); iv_clear(&t); iv_clear(&ab);
}

static inline void s5_excision_panel_norms(
    iv_t *c0_out, iv_t *c1_out, iv_t *ct_out,
    int eps_sgn, const iv_t *L_iv, const iv_t *U_iv, const iv_t *a_iv, const iv_t *b_iv,
    const int i3[35]
) {
    /* Implements excision_face.py proof(eps, L, U) in outward-rounded MPFR-192 */
    iv_t one, fb, sfb, isfb, siB, sB, FL, FU, sFL, sFU, Sr, iSr, fr, t1, t2;
    iv_init(&one); iv_init(&fb); iv_init(&sfb); iv_init(&isfb); iv_init(&siB); iv_init(&sB);
    iv_init(&FL); iv_init(&FU); iv_init(&sFL); iv_init(&sFU); iv_init(&Sr); iv_init(&iSr); iv_init(&fr);
    iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1);

    iv_div(&t1, a_iv, b_iv); iv_pow_ui(&t1, &t1, 4); iv_sub(&fb, &one, &t1);
    iv_sqrt(&sfb, &fb); iv_div(&isfb, &one, &sfb);
    iv_set(&siB, &sfb); iv_set(&sB, &isfb);

    iv_div(&t1, a_iv, L_iv); iv_pow_ui(&t1, &t1, 4); iv_sub(&FL, &one, &t1); iv_sqrt(&sFL, &FL);
    iv_div(&t1, a_iv, U_iv); iv_pow_ui(&t1, &t1, 4); iv_sub(&FU, &one, &t1); iv_sqrt(&sFU, &FU);
    iv_union(&fr, &FL, &FU);
    iv_union(&Sr, &sFL, &sFU);
    iv_div(&t1, &one, &sFU); iv_div(&t2, &one, &sFL); iv_union(&iSr, &t1, &t2);

    /* Build Om[0..2] and phi */
    iv_t Om[3][128], phi[128], e0[128];
    for (int m = 0; m < 128; m++) {
        for (int k = 0; k < 3; k++) { iv_init(&Om[k][m]); iv_set_si(&Om[k][m], 0); }
        iv_init(&phi[m]); iv_init(&e0[m]);
        iv_set_si(&phi[m], 0); iv_set_si(&e0[m], 0);
    }
    iv_set_si(&e0[1 << 0], 1);
    iv_set_si(&Om[0][(1 << 0) | (1 << 1)], 1); iv_set_si(&Om[0][(1 << 2) | (1 << 3)], eps_sgn);
    iv_set_si(&Om[1][(1 << 0) | (1 << 2)], 1); iv_set_si(&Om[1][(1 << 1) | (1 << 3)], -eps_sgn);
    iv_set_si(&Om[2][(1 << 0) | (1 << 3)], 1); iv_set_si(&Om[2][(1 << 1) | (1 << 2)], eps_sgn);
    iv_set_si(&phi[(1 << 4) | (1 << 5) | (1 << 6)], -eps_sgn);
    for (int k = 0; k < 3; k++) {
        for (int m = 0; m < 128; m++) {
            if (!mpfr_zero_p(Om[k][m].lo) || !mpfr_zero_p(Om[k][m].hi)) {
                int s = s5_wedge_sign7(m, 1 << (k + 4));
                if (s > 0) iv_add(&phi[m | (1 << (k + 4))], &phi[m | (1 << (k + 4))], &Om[k][m]);
                else iv_sub(&phi[m | (1 << (k + 4))], &phi[m | (1 << (k + 4))], &Om[k][m]);
            }
        }
    }

    /* Bop(e_m) for each 3-form mask m = i3[k]: -*_0(phi ^ e_m) (1-form!) */
    iv_t (*Bop_tbl)[128] = (iv_t (*)[128])calloc(35, sizeof(*Bop_tbl));
    iv_require(Bop_tbl != NULL, "alloc Bop_tbl");
    for (int k = 0; k < 35; k++) {
        for (int m = 0; m < 128; m++) { iv_init(&Bop_tbl[k][m]); iv_set_si(&Bop_tbl[k][m], 0); }
        int ym = i3[k];
        for (int pm = 0; pm < 128; pm++) {
            if (mpfr_zero_p(phi[pm].lo) && mpfr_zero_p(phi[pm].hi)) continue;
            int sw = s5_wedge_sign7(pm, ym);
            if (sw == 0) continue;
            int six = pm | ym;
            int comp = 127 ^ six; /* single bit! */
            int ss = s5_wedge_sign7(six, comp);
            if (sw * ss > 0) iv_sub(&Bop_tbl[k][comp], &Bop_tbl[k][comp], &phi[pm]);
            else iv_add(&Bop_tbl[k][comp], &Bop_tbl[k][comp], &phi[pm]);
        }
    }

    /* K0[0..3]: sc + 3 transverse (3,4,5), (3,4,6), (3,5,6), converted by (sB, siB) */
    iv_t K0[4][128];
    for (int r = 0; r < 4; r++) for (int m = 0; m < 128; m++) { iv_init(&K0[r][m]); iv_set_si(&K0[r][m], 0); }
    for (int k = 0; k < 35; k++) {
        int m = i3[k];
        iv_set(&K0[0][m], &Bop_tbl[k][1 << 3]);
        if (m == ((1 << 0) | (1 << 1) | (1 << 2))) {
            iv_set_si(&t1, eps_sgn); iv_add(&K0[0][m], &K0[0][m], &t1);
        }
    }
    iv_set_si(&K0[1][(1 << 3) | (1 << 4) | (1 << 5)], 1);
    iv_set_si(&K0[2][(1 << 3) | (1 << 4) | (1 << 6)], 1);
    iv_set_si(&K0[3][(1 << 3) | (1 << 5) | (1 << 6)], 1);
    for (int r = 0; r < 4; r++) {
        for (int m = 0; m < 128; m++) {
            int has0 = (m & 1) != 0, has3 = (m & 8) != 0;
            if (has0 && !has3) iv_mul(&K0[r][m], &K0[r][m], &siB);
            else if (has3 && !has0) iv_mul(&K0[r][m], &K0[r][m], &sB);
        }
    }

    /* inputY[35][128] and inputB[35][128] converted by (Sr, iSr) */
    iv_t (*inY)[128] = (iv_t (*)[128])calloc(35, sizeof(*inY));
    iv_t (*inB)[128] = (iv_t (*)[128])calloc(35, sizeof(*inB));
    iv_t (*full_c)[128] = (iv_t (*)[128])calloc(4, sizeof(*full_c));
    iv_t (*rad_c)[128]  = (iv_t (*)[128])calloc(4, sizeof(*rad_c));
    iv_t (*tor_c)[128]  = (iv_t (*)[128])calloc(12, sizeof(*tor_c));
    iv_require(inY && inB && full_c && rad_c && tor_c, "alloc excision forms");

    for (int k = 0; k < 35; k++) {
        for (int m = 0; m < 128; m++) { iv_init(&inY[k][m]); iv_init(&inB[k][m]); iv_set_si(&inY[k][m], 0); iv_set_si(&inB[k][m], 0); }
        int ym = i3[k];
        int h0 = (ym & 1) != 0, h3 = (ym & 8) != 0;
        if (h0 && !h3) iv_set(&inY[k][ym], &iSr);
        else if (h3 && !h0) iv_set(&inY[k][ym], &Sr);
        else iv_set_si(&inY[k][ym], 1);

        iv_t convB[128];
        for (int m = 0; m < 128; m++) {
            iv_init(&convB[m]);
            int b0 = (m & 1) != 0, b3 = (m & 8) != 0;
            if (b0 && !b3) iv_mul(&convB[m], &Bop_tbl[k][m], &iSr);
            else if (b3 && !b0) iv_mul(&convB[m], &Bop_tbl[k][m], &Sr);
            else iv_set(&convB[m], &Bop_tbl[k][m]);
        }
        s5_form_wedge(inB[k], e0, convB);
        for (int m = 0; m < 128; m++) iv_clear(&convB[m]);
    }
    for (int r = 0; r < 4; r++) for (int m = 0; m < 128; m++) { iv_init(&full_c[r][m]); iv_init(&rad_c[r][m]); }
    for (int r = 0; r < 12; r++) for (int m = 0; m < 128; m++) iv_init(&tor_c[r][m]);

    for (int r = 0; r < 4; r++) {
        /* Rotate K0[r] along j = 0..3 and build dK, delK */
        iv_t dK[128], delK[128], tmpA[128], tmpB[128];
        for (int m = 0; m < 128; m++) { iv_init(&dK[m]); iv_init(&delK[m]); iv_init(&tmpA[m]); iv_init(&tmpB[m]); iv_set_si(&dK[m], 0); iv_set_si(&delK[m], 0); }

        for (int j = 0; j < 4; j++) {
            iv_t bas[7][128], rotK[128], ej[128];
            for (int b = 0; b < 7; b++) for (int m = 0; m < 128; m++) { iv_init(&bas[b][m]); iv_set_si(&bas[b][m], 0); }
            for (int m = 0; m < 128; m++) { iv_init(&rotK[m]); iv_init(&ej[m]); iv_set_si(&rotK[m], 0); iv_set_si(&ej[m], 0); }
            iv_set_si(&bas[0][1 << j], 1);
            iv_set_si(&ej[1 << j], 1);
            for (int o = 0; o < 3; o++) s5_form_iota(bas[1 + o], j, Om[o]);
            for (int t = 4; t < 7; t++) iv_set_si(&bas[t][1 << t], 1);

            for (int k = 0; k < 35; k++) {
                int m = i3[k];
                if (mpfr_zero_p(K0[r][m].lo) && mpfr_zero_p(K0[r][m].hi)) continue;
                int idxs[3], p = 0;
                for (int bit = 0; bit < 7; bit++) if (m & (1 << bit)) idxs[p++] = bit;
                s5_form_wedge(tmpA, bas[idxs[0]], bas[idxs[1]]);
                s5_form_wedge(tmpB, tmpA, bas[idxs[2]]);
                for (int mm = 0; mm < 128; mm++) {
                    iv_mul(&t1, &K0[r][m], &tmpB[mm]);
                    iv_add(&rotK[mm], &rotK[mm], &t1);
                }
            }
            s5_form_wedge(tmpA, ej, rotK);
            s5_form_iota(tmpB, j, rotK);
            for (int mm = 0; mm < 128; mm++) {
                iv_add(&dK[mm], &dK[mm], &tmpA[mm]);
                iv_sub(&delK[mm], &delK[mm], &tmpB[mm]);
            }
            for (int b = 0; b < 7; b++) for (int m = 0; m < 128; m++) iv_clear(&bas[b][m]);
            for (int m = 0; m < 128; m++) { iv_clear(&rotK[m]); iv_clear(&ej[m]); }
        }

        /* Helper macro-like loop for comm(d_arg, del_arg) -> target_col */
        for (int mode = 0; mode < 5; mode++) {
            iv_t d_use[128], del_use[128], src[128];
            for (int m = 0; m < 128; m++) { iv_init(&d_use[m]); iv_init(&del_use[m]); iv_init(&src[m]); }
            if (mode == 0) {
                for (int m = 0; m < 128; m++) { iv_set(&d_use[m], &dK[m]); iv_set(&del_use[m], &delK[m]); }
            } else {
                int ax = (mode == 1) ? 0 : (mode + 2); /* 0, 4, 5, 6 */
                iv_t eax[128];
                for (int m = 0; m < 128; m++) { iv_init(&eax[m]); iv_set_si(&eax[m], 0); }
                iv_set_si(&eax[1 << ax], 1);
                s5_form_wedge(d_use, eax, K0[r]);
                s5_form_iota(tmpA, ax, K0[r]);
                for (int m = 0; m < 128; m++) { iv_neg(&del_use[m], &tmpA[m]); iv_clear(&eax[m]); }
            }
            s5_form_wedge(tmpA, e0, del_use);
            s5_form_iota(tmpB, 0, d_use);
            for (int m = 0; m < 128; m++) {
                iv_mul(&t1, &fr, &tmpA[m]);
                iv_sub(&src[m], &tmpB[m], &t1);
            }
            iv_t *dst = (mode == 0) ? full_c[r] : (mode == 1) ? rad_c[r] : tor_c[3 * r + (mode - 2)];
            for (int m = 0; m < 128; m++) iv_set_si(&dst[m], 0);
            for (int k = 0; k < 35; k++) {
                int ym = i3[k];
                iv_t acc; iv_init(&acc); iv_set_si(&acc, 0);
                for (int m = 0; m < 128; m++) {
                    iv_mul(&t1, &inY[k][m], &src[m]); iv_add(&acc, &acc, &t1);
                    iv_mul(&t1, &inB[k][m], &del_use[m]); iv_add(&acc, &acc, &t1);
                }
                iv_set(&dst[ym], &acc);
                iv_clear(&acc);
            }
            for (int m = 0; m < 128; m++) { iv_clear(&d_use[m]); iv_clear(&del_use[m]); iv_clear(&src[m]); }
        }

        for (int m = 0; m < 128; m++) { iv_clear(&dK[m]); iv_clear(&delK[m]); iv_clear(&tmpA[m]); iv_clear(&tmpB[m]); }
    }

    s5_gershgorin_3form(c0_out, full_c, 4, i3);
    s5_gershgorin_3form(c1_out, rad_c, 4, i3);
    s5_gershgorin_3form(ct_out, tor_c, 12, i3);

    for (int k = 0; k < 35; k++) for (int m = 0; m < 128; m++) { iv_clear(&inY[k][m]); iv_clear(&inB[k][m]); iv_clear(&Bop_tbl[k][m]); }
    for (int r = 0; r < 4; r++) for (int m = 0; m < 128; m++) { iv_clear(&full_c[r][m]); iv_clear(&rad_c[r][m]); iv_clear(&K0[r][m]); }
    for (int r = 0; r < 12; r++) for (int m = 0; m < 128; m++) iv_clear(&tor_c[r][m]);
    for (int m = 0; m < 128; m++) {
        for (int k = 0; k < 3; k++) iv_clear(&Om[k][m]);
        iv_clear(&phi[m]); iv_clear(&e0[m]);
    }
    free(Bop_tbl); free(inY); free(inB); free(full_c); free(rad_c); free(tor_c);

    iv_clear(&one); iv_clear(&fb); iv_clear(&sfb); iv_clear(&isfb); iv_clear(&siB); iv_clear(&sB);
    iv_clear(&FL); iv_clear(&FU); iv_clear(&sFL); iv_clear(&sFU); iv_clear(&Sr); iv_clear(&iSr); iv_clear(&fr);
    iv_clear(&t1); iv_clear(&t2);
}

#endif /* G2_A300_STEP05_BOLT_AXIAL_H */
