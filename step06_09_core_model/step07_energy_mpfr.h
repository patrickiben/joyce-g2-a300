#ifndef G2_STEP07_ENERGY_MPFR_H
#define G2_STEP07_ENERGY_MPFR_H

/*
 * Step 7 Outward-Rounded 192-bit MPFR ROW-ENERGIES Operator & Panel Workspace
 * (Zero .npz Blobs, Zero Incomplete-Gamma Shell Tables, region = 0 Identically).
 * Bolt units a = 1 at a = 1/300: PER = 150, R_MAX_BOLT = 180, SMAX2 = 32399, TORUS_T0 = 216.
 *
 * Architecture:
 *  - s7_en_kind_op_t is built ONCE per kind in {0, 1, 2} at startup with active-row
 *    compression (only rows with >= 1 non-zero word entry are materialized).
 *  - s7_en_panel_t binds a panel's kept block list (l <= lcut) to s7_en_kind_op_t
 *    and preallocates one reusable s7_en_ws_t scratch buffer so all Gauss-node and
 *    torus-shell evaluations execute with ZERO inner-loop heap allocations.
 */

#include "step07_dop_mpfr.h"
#include "step07_col_cert_mpfr.h"

#define S7_TORUS_T0 216L

typedef struct {
    int nc_cols, nx;
    int *r_idx;    /* [nc_cols] row meta index in 0..n_rows-1 */
    int *aux_idx;  /* [nc_cols] */
    int *f_idx;    /* [nc_cols] angular feature index in 0..9 */

    /* Active-row compressed sparse word-to-(act_row, col) operator + CSR active columns */
    int n_rows_out; /* nr * nx * 35 */
    int n_act;      /* number of active rows (<= n_rows_out) */
    int *row_slot;  /* [n_rows_out] -> ar in 0..n_act-1, or -1 if identically zero */
    int *row_off;   /* [n_act + 1] CSR offsets into row_cols */
    int *row_cols;  /* [row_off[n_act]] distinct active columns per ar */
    int nnz;
    int *sp_pos;    /* [nnz] = ar * nc_cols + col in 0 .. n_act * nc_cols - 1 */
    int *sp_word;   /* [nnz] in 0 .. n_words - 1 */
    mcb_t *sp_val;  /* [nnz] exact 192-bit complex ball */
    mb_t *sp_abs;   /* [nnz] |sp_val| upper ball */
    double *sp_re_d;/* [nnz] midpoint double for uncertified (c, m) candidate pick */
    double *sp_im_d;/* [nnz] midpoint double for uncertified (c, m) candidate pick */
} s7_en_pack_op_t;

typedef struct {
    int c0, k0, ib, k, c;
} s7_en_row_meta_t;

typedef struct {
    const s7_dop_t *dop;
    int kind, nco, no, nr, n_rows, n_ds;
    int ds[32];
    s7_en_row_meta_t rows[16];
    s7_en_pack_op_t blk[32][4]; /* [di][0:deg0, 1:deg1, 2:deg2, 3:tor] */
    int max_nc, max_act_nc, max_act_tor, sum_tor_c;
} s7_en_kind_op_t;

typedef struct {
    int spec_id, orig_row, w;
    mcb_t val;
} s7_en_trip_t;

static inline int s7_trip_cmp(const void *pa, const void *pb) {
    const s7_en_trip_t *a = (const s7_en_trip_t *)pa;
    const s7_en_trip_t *b = (const s7_en_trip_t *)pb;
    if (a->spec_id != b->spec_id) return (a->spec_id < b->spec_id) ? -1 : 1;
    if (a->orig_row != b->orig_row) return (a->orig_row < b->orig_row) ? -1 : 1;
    return (a->w < b->w) ? -1 : (a->w > b->w ? 1 : 0);
}

static inline const mcb_t *s7_dop_V_ptr(const s7_dop_t *dop, int kind, int ib, int k, int w, int o, int y) {
    if (kind == 0) return &dop->V0[0][w][o][y];
    if (kind == 1) return &dop->V1[ib][k][w][o][y];
    return &dop->V2[k][w][o][y];
}

static inline void s7_pack_triplets(s7_en_pack_op_t *pk, int nr, int nx,
                                    const int *sp_ri, const int *sp_aux, const int *sp_f,
                                    int n_specs, s7_en_trip_t *trips, int n_trips) {
    memset(pk, 0, sizeof(*pk));
    pk->nx = nx;
    pk->n_rows_out = nr * nx * 35;
    if (n_trips == 0 || n_specs == 0) return;

    qsort(trips, (size_t)n_trips, sizeof(s7_en_trip_t), s7_trip_cmp);

    int *spec_col = (int *)malloc((size_t)n_specs * sizeof(int));
    int *row_slot = (int *)malloc((size_t)pk->n_rows_out * sizeof(int));
    iv_require(spec_col && row_slot, "malloc pack maps");
    for (int s = 0; s < n_specs; s++) spec_col[s] = -1;
    for (int r = 0; r < pk->n_rows_out; r++) row_slot[r] = -1;

    int nk = 0, n_act = 0;
    for (int t = 0; t < n_trips; t++) {
        int s = trips[t].spec_id;
        if (spec_col[s] < 0) spec_col[s] = nk++;
    }
    /* Assign active row slots in increasing orig_row order to preserve row order */
    for (int t = 0; t < n_trips; t++) row_slot[trips[t].orig_row] = 0;
    for (int r = 0; r < pk->n_rows_out; r++) {
        if (row_slot[r] == 0) row_slot[r] = n_act++;
    }

    pk->nc_cols = nk;
    pk->n_act = n_act;
    pk->row_slot = row_slot;
    pk->nnz = n_trips;
    pk->r_idx = (int *)malloc((size_t)nk * sizeof(int));
    pk->aux_idx = (int *)malloc((size_t)nk * sizeof(int));
    pk->f_idx = (int *)malloc((size_t)nk * sizeof(int));
    pk->sp_pos = (int *)malloc((size_t)n_trips * sizeof(int));
    pk->sp_word = (int *)malloc((size_t)n_trips * sizeof(int));
    pk->sp_val = (mcb_t *)calloc((size_t)n_trips, sizeof(mcb_t));
    pk->sp_abs = (mb_t *)calloc((size_t)n_trips, sizeof(mb_t));
    pk->sp_re_d = (double *)malloc((size_t)n_trips * sizeof(double));
    pk->sp_im_d = (double *)malloc((size_t)n_trips * sizeof(double));
    iv_require(pk->r_idx && pk->aux_idx && pk->f_idx && pk->sp_pos && pk->sp_word &&
               pk->sp_val && pk->sp_abs && pk->sp_re_d && pk->sp_im_d, "alloc pack_op");

    for (int s = 0; s < n_specs; s++) {
        int c = spec_col[s];
        if (c >= 0) {
            pk->r_idx[c] = sp_ri[s];
            pk->aux_idx[c] = sp_aux[s];
            pk->f_idx[c] = sp_f[s];
        }
    }
    for (int t = 0; t < n_trips; t++) {
        int col = spec_col[trips[t].spec_id];
        int ar = row_slot[trips[t].orig_row];
        iv_require(col >= 0 && ar >= 0, "pack_op invalid index");
        pk->sp_pos[t] = ar * nk + col;
        pk->sp_word[t] = trips[t].w;
        mcb_init(&pk->sp_val[t]);
        mb_init(&pk->sp_abs[t]);
        mcb_set(&pk->sp_val[t], &trips[t].val);
        mcb_abs_up(&pk->sp_abs[t], &trips[t].val);
        pk->sp_re_d[t] = mpfr_get_d(trips[t].val.re.mid, MPFR_RNDN);
        pk->sp_im_d[t] = mpfr_get_d(trips[t].val.im.mid, MPFR_RNDN);
    }

    /* Build CSR list of distinct active columns per active row ar in 0..n_act-1 */
    unsigned char *rc_hit = (unsigned char *)calloc((size_t)(n_act * nk), 1);
    pk->row_off = (int *)malloc((size_t)(n_act + 1) * sizeof(int));
    iv_require(rc_hit && pk->row_off, "alloc row_off");
    for (int t = 0; t < n_trips; t++) rc_hit[pk->sp_pos[t]] = 1;
    int rc_tot = 0;
    for (int ar = 0; ar < n_act; ar++) {
        pk->row_off[ar] = rc_tot;
        for (int c = 0; c < nk; c++) if (rc_hit[ar * nk + c]) rc_tot++;
    }
    pk->row_off[n_act] = rc_tot;
    pk->row_cols = (int *)malloc((size_t)(rc_tot > 0 ? rc_tot : 1) * sizeof(int));
    iv_require(pk->row_cols != NULL, "alloc row_cols");
    int rc_p = 0;
    for (int ar = 0; ar < n_act; ar++)
        for (int c = 0; c < nk; c++)
            if (rc_hit[ar * nk + c]) pk->row_cols[rc_p++] = c;
    free(rc_hit);
    free(spec_col);
}

static inline void s7_trip_push(s7_en_trip_t **arr, int *cnt, int *cap,
                                int spec_id, int orig_row, int w, const mcb_t *v) {
    if (mpfr_zero_p(v->re.mid) && mpfr_zero_p(v->re.rad) &&
        mpfr_zero_p(v->im.mid) && mpfr_zero_p(v->im.rad)) return;
    if (*cnt >= *cap) {
        *cap = (*cap == 0) ? 1024 : (*cap * 2);
        *arr = (s7_en_trip_t *)realloc(*arr, (size_t)(*cap) * sizeof(s7_en_trip_t));
        iv_require(*arr != NULL, "realloc s7_en_trip_t");
    }
    s7_en_trip_t *dst = &(*arr)[(*cnt)++];
    dst->spec_id = spec_id;
    dst->orig_row = orig_row;
    dst->w = w;
    mcb_init(&dst->val);
    mcb_set(&dst->val, v);
}

static inline void s7_en_kind_op_init(s7_en_kind_op_t *K, const s7_dop_t *dop, int kind) {
    static const int OFF[10] = {0, 0, 0, 0, 1, 1, -1, -1, 2, -2};
    memset(K, 0, sizeof(*K));
    K->dop = dop;
    K->kind = kind;
    K->nco = s7_kind_ncomp(kind);
    K->no = (kind == 0) ? 10 : ((kind == 1) ? 4 : 3);
    K->nr = K->no * K->nco;

    int nc_blk = s7_kind_nc(kind), nib = s7_kind_nb_ib(kind);
    K->n_rows = 0;
    for (int c0 = 0; c0 < K->nco; c0++) {
        int ib_found = -1, k0_found = -1;
        for (int ib = 0; ib < nib; ib++)
            for (int k = 0; k < nc_blk; k++)
                if (s7_comp_idx(kind, ib, k) == c0) { ib_found = ib; k0_found = k; }
        iv_require(ib_found >= 0, "ibk lookup");
        for (int k = 0; k < nc_blk; k++) {
            s7_en_row_meta_t *rw = &K->rows[K->n_rows++];
            rw->c0 = c0; rw->k0 = k0_found; rw->ib = ib_found; rw->k = k;
            rw->c = s7_comp_idx(kind, ib_found, k);
        }
    }

    K->n_ds = 0;
    for (int d_cand = -6; d_cand <= 6; d_cand++) {
        int hit = 0;
        for (int r = 0; r < K->n_rows && !hit; r++) {
            int base = s7_spin_val(kind, K->rows[r].c0) - s7_spin_val(kind, K->rows[r].c);
            if (abs(d_cand - base) <= 2) hit = 1;
        }
        if (hit) K->ds[K->n_ds++] = d_cand;
    }

    mb_t r2_b, r6_b, two_r6_b, one_b, tmp;
    mcb_t ang_c, prod, scaled;
    mb_init(&r2_b); mb_init(&r6_b); mb_init(&two_r6_b); mb_init(&one_b); mb_init(&tmp);
    mcb_init(&ang_c); mcb_init(&prod); mcb_init(&scaled);
    mb_set_si(&one_b, 1);
    mb_set_si(&tmp, 2); mb_sqrt(&tmp, &tmp); mb_div(&r2_b, &one_b, &tmp);
    mb_set_si(&tmp, 6); mb_sqrt(&tmp, &tmp); mb_div(&r6_b, &one_b, &tmp);
    mb_set_si(&tmp, 2); mb_mul(&two_r6_b, &tmp, &r6_b);

    int W = dop->n_words, no = K->no, nco = K->nco;
    for (int di = 0; di < K->n_ds; di++) {
        int d = K->ds[di];
        int ri_0[640], aux_0[640], f_0[640], n0 = 0;
        int ri_1[320], aux_1[320], f_1[320], n1 = 0;
        int ri_2[160], aux_2[160], f_2[160], n2 = 0;
        int ri_t[2400], aux_t[2400], f_t[2400], nt = 0;
        s7_en_trip_t *tr0 = NULL, *tr1 = NULL, *tr2 = NULL, *trt = NULL;
        int c0_n = 0, c0_cap = 0, c1_n = 0, c1_cap = 0, c2_n = 0, c2_cap = 0, ct_n = 0, ct_cap = 0;

        for (int ri = 0; ri < K->n_rows; ri++) {
            const s7_en_row_meta_t *rw = &K->rows[ri];
            int off = d - s7_spin_val(kind, rw->c0) + s7_spin_val(kind, rw->c);
            for (int f = 0; f < 10; f++) {
                if (OFF[f] != off) continue;
                int b0 = n0, b1 = n1, b2 = n2, bt = nt, has_nz = 0;
                for (int al = 0; al < 4; al++) { ri_0[n0] = ri; aux_0[n0] = al; f_0[n0] = f; n0++; }
                for (int al = 0; al < 2; al++) { ri_1[n1] = ri; aux_1[n1] = al; f_1[n1] = f; n1++; }
                ri_2[n2] = ri; aux_2[n2] = 0; f_2[n2] = f; n2++;
                for (int j = 0; j < S7_NJ; j++) { ri_t[nt] = ri; aux_t[nt] = j; f_t[nt] = f; nt++; }

                for (int w = 0; w < W; w++) {
                    int ar = dop->words[w].ang_re[f], ai = dop->words[w].ang_im[f];
                    if (ar == 0 && ai == 0) continue;
                    int j = dop->words[w].jet;
                    mb_set_si(&ang_c.re, ar); mb_set_si(&ang_c.im, ai);
                    for (int o = 0; o < no; o++) {
                        int base_r = o * nco + rw->c0;
                        for (int y = 0; y < 35; y++) {
                            const mcb_t *vp = s7_dop_V_ptr(dop, kind, rw->ib, rw->k, w, o, y);
                            if (mpfr_zero_p(vp->re.mid) && mpfr_zero_p(vp->im.mid)) continue;
                            mcb_mul(&prod, vp, &ang_c);
                            has_nz = 1;

                            /* bi = 3 (torus): nx = 1, spec = bt + j */
                            s7_trip_push(&trt, &ct_n, &ct_cap, bt + j, base_r * 35 + y, w, &prod);

                            /* bi = 0 (deg 0): nx = 1, J0 = {0,1,2}, JD = {9,12,14} */
                            if (j < 3) {
                                s7_trip_push(&tr0, &c0_n, &c0_cap, b0 + j, base_r * 35 + y, w, &prod);
                            } else if (j == 9 || j == 12 || j == 14) {
                                s7_trip_push(&tr0, &c0_n, &c0_cap, b0 + 3, base_r * 35 + y, w, &prod);
                            }

                            /* bi = 1 (deg 1): nx = 3, J1 = {{3,6},{4,7},{5,8}} */
                            if (j >= 3 && j <= 5) {
                                int x = j - 3;
                                s7_trip_push(&tr1, &c1_n, &c1_cap, b1 + 0, (base_r * 3 + x) * 35 + y, w, &prod);
                            } else if (j >= 6 && j <= 8) {
                                int x = j - 6;
                                s7_trip_push(&tr1, &c1_n, &c1_cap, b1 + 1, (base_r * 3 + x) * 35 + y, w, &prod);
                            }

                            /* bi = 2 (deg 2): nx = 5, T5 basis on {9..14} */
                            if (j == 10 || j == 11 || j == 13) {
                                int x = (j == 10) ? 0 : ((j == 11) ? 1 : 2);
                                mb_mul(&scaled.re, &prod.re, &r2_b);
                                mb_mul(&scaled.im, &prod.im, &r2_b);
                                s7_trip_push(&tr2, &c2_n, &c2_cap, b2, (base_r * 5 + x) * 35 + y, w, &scaled);
                            } else if (j == 9) {
                                mb_mul(&scaled.re, &prod.re, &r2_b);
                                mb_mul(&scaled.im, &prod.im, &r2_b);
                                s7_trip_push(&tr2, &c2_n, &c2_cap, b2, (base_r * 5 + 3) * 35 + y, w, &scaled);
                                mb_mul(&scaled.re, &prod.re, &r6_b);
                                mb_mul(&scaled.im, &prod.im, &r6_b);
                                s7_trip_push(&tr2, &c2_n, &c2_cap, b2, (base_r * 5 + 4) * 35 + y, w, &scaled);
                            } else if (j == 12) {
                                mb_mul(&scaled.re, &prod.re, &r2_b); mb_neg(&scaled.re, &scaled.re);
                                mb_mul(&scaled.im, &prod.im, &r2_b); mb_neg(&scaled.im, &scaled.im);
                                s7_trip_push(&tr2, &c2_n, &c2_cap, b2, (base_r * 5 + 3) * 35 + y, w, &scaled);
                                mb_mul(&scaled.re, &prod.re, &r6_b);
                                mb_mul(&scaled.im, &prod.im, &r6_b);
                                s7_trip_push(&tr2, &c2_n, &c2_cap, b2, (base_r * 5 + 4) * 35 + y, w, &scaled);
                            } else if (j == 14) {
                                mb_mul(&scaled.re, &prod.re, &two_r6_b); mb_neg(&scaled.re, &scaled.re);
                                mb_mul(&scaled.im, &prod.im, &two_r6_b); mb_neg(&scaled.im, &scaled.im);
                                s7_trip_push(&tr2, &c2_n, &c2_cap, b2, (base_r * 5 + 4) * 35 + y, w, &scaled);
                            }
                        }
                    }
                }
                if (!has_nz) { n0 = b0; n1 = b1; n2 = b2; nt = bt; }
            }
        }
        s7_pack_triplets(&K->blk[di][0], K->nr, 1, ri_0, aux_0, f_0, n0, tr0, c0_n);
        s7_pack_triplets(&K->blk[di][1], K->nr, 3, ri_1, aux_1, f_1, n1, tr1, c1_n);
        s7_pack_triplets(&K->blk[di][2], K->nr, 5, ri_2, aux_2, f_2, n2, tr2, c2_n);
        s7_pack_triplets(&K->blk[di][3], K->nr, 1, ri_t, aux_t, f_t, nt, trt, ct_n);

        for (int t = 0; t < c0_n; t++) mcb_clear(&tr0[t].val);
        for (int t = 0; t < c1_n; t++) mcb_clear(&tr1[t].val);
        for (int t = 0; t < c2_n; t++) mcb_clear(&tr2[t].val);
        for (int t = 0; t < ct_n; t++) mcb_clear(&trt[t].val);
        free(tr0); free(tr1); free(tr2); free(trt);

        for (int bi = 0; bi < 4; bi++) {
            const s7_en_pack_op_t *pk = &K->blk[di][bi];
            if (pk->nc_cols > K->max_nc) K->max_nc = pk->nc_cols;
            if (pk->n_act * pk->nc_cols > K->max_act_nc) K->max_act_nc = pk->n_act * pk->nc_cols;
            if (bi == 3) {
                if (pk->n_act > K->max_act_tor) K->max_act_tor = pk->n_act;
                K->sum_tor_c += pk->n_act * pk->nc_cols;
            }
        }
    }
    if (K->max_nc < 1) K->max_nc = 1;
    if (K->max_act_nc < 1) K->max_act_nc = 1;
    if (K->max_act_tor < 1) K->max_act_tor = 1;
    if (K->sum_tor_c < 1) K->sum_tor_c = 1;

    mcb_clear(&ang_c); mcb_clear(&prod); mcb_clear(&scaled);
    mb_clear(&r2_b); mb_clear(&r6_b); mb_clear(&two_r6_b); mb_clear(&one_b); mb_clear(&tmp);
}

static inline void s7_en_kind_op_clear(s7_en_kind_op_t *K) {
    for (int di = 0; di < K->n_ds; di++) {
        for (int bi = 0; bi < 4; bi++) {
            s7_en_pack_op_t *pk = &K->blk[di][bi];
            if (pk->nc_cols == 0) continue;
            for (int q = 0; q < pk->nnz; q++) {
                mcb_clear(&pk->sp_val[q]); mb_clear(&pk->sp_abs[q]);
            }
            free(pk->r_idx); free(pk->aux_idx); free(pk->f_idx); free(pk->row_slot);
            free(pk->row_off); free(pk->row_cols);
            free(pk->sp_pos); free(pk->sp_word); free(pk->sp_val); free(pk->sp_abs);
            free(pk->sp_re_d); free(pk->sp_im_d);
        }
    }
}

/* Preallocated per-panel scratch workspace for zero-malloc Gauss/shell evaluation */
typedef struct {
    size_t n_cy, n_p, n_z, n_g0, n_g1, n_g2, n_g0s, n_g1s, n_g2s, n_yt, n_cs, n_aamp, n_cq;
    mcb_t *C_buf, *Y_buf, *Cs_buf, *A_amp, *Cq;
    mb_t *Ca_buf, *P_buf, *Z_buf, *G0, *G1, *G2, *g0, *g1, *g2, *yt, *y_mat;
    mb_t z[S7_MAX_WORDS], za[S7_MAX_WORDS], xw[3][8], f_deg[4];
    mb_t t1, t2, sr, si, tr, ti;
    /* Double scratch for fast 4-node (c, m) candidate selection */
    double *C_re_d, *C_im_d, *Y_re_d, *Y_im_d, *P_d, *Z_d, *G0_d, *G1_d, *G2_d;
} s7_en_ws_t;

typedef struct {
    const s7_en_kind_op_t *kop;
    int L, N_la, nb;
    int *la_l, *la_a;      /* [N_la] */
    mb_t *w_la;            /* [N_la] sqrt(2*l + 1) */
    double *w_la_d;        /* [N_la] */
    int *b_map[4];         /* [nco][N_la] -> block index in 0..nb (nb = zero sentinel) */
    mb_t *ft[16];          /* [n_rows][N_la * 10] */
    mb_t *V_mat[32][4];    /* [di][bi][nc_cols * N_la] */
    mb_t *Va_mat[32][4];   /* [di][bi][nc_cols * N_la] */
    double *V_mat_d[32][3];/* [di][bi=0..2][nc_cols * N_la] */
    mcb_t *Cs_ptr[32];     /* pointers into ws.Cs_buf */
    s7_en_ws_t ws;
} s7_en_panel_t;

static inline void s7_lad_vals(int l, int n, mb_t *lp, mb_t *lm) {
    mb_t tmp; mb_init(&tmp);
    if (abs(n) <= l && abs(n + 1) <= l) {
        long v = (long)l * (l + 1) - (long)n * (n + 1);
        mb_set_si(&tmp, v > 0 ? v : 0); mb_sqrt(lp, &tmp);
    } else mb_set_si(lp, 0);
    if (abs(n) <= l && abs(n - 1) <= l) {
        long v = (long)l * (l + 1) - (long)n * (n - 1);
        mb_set_si(&tmp, v > 0 ? v : 0); mb_sqrt(lm, &tmp);
    } else mb_set_si(lm, 0);
    mb_clear(&tmp);
}

static inline void s7_alloc_mb_arr(mb_t **p, size_t n) {
    *p = (mb_t *)calloc(n, sizeof(mb_t));
    iv_require(*p != NULL, "calloc mb_arr");
    for (size_t i = 0; i < n; i++) mb_init(&(*p)[i]);
}

static inline void s7_free_mb_arr(mb_t *p, size_t n) {
    if (!p) return;
    for (size_t i = 0; i < n; i++) mb_clear(&p[i]);
    free(p);
}

static inline void s7_alloc_mcb_arr(mcb_t **p, size_t n) {
    *p = (mcb_t *)calloc(n, sizeof(mcb_t));
    iv_require(*p != NULL, "calloc mcb_arr");
    for (size_t i = 0; i < n; i++) mcb_init(&(*p)[i]);
}

static inline void s7_free_mcb_arr(mcb_t *p, size_t n) {
    if (!p) return;
    for (size_t i = 0; i < n; i++) mcb_clear(&p[i]);
    free(p);
}

static inline void s7_en_panel_init(s7_en_panel_t *E, const s7_en_kind_op_t *kop,
                                    int nb, const int *blk_l, const int *blk_M, const int *blk_ib) {
    memset(E, 0, sizeof(*E));
    E->kop = kop; E->nb = nb;
    int Lmax = 0;
    for (int b = 0; b < nb; b++) if (blk_l[b] > Lmax) Lmax = blk_l[b];
    E->L = Lmax;
    E->N_la = (Lmax + 1) * (Lmax + 1);
    int N = E->N_la, kind = kop->kind, nrw = kop->n_rows;

    E->la_l = (int *)malloc((size_t)N * sizeof(int));
    E->la_a = (int *)malloc((size_t)N * sizeof(int));
    s7_alloc_mb_arr(&E->w_la, (size_t)N);
    E->w_la_d = (double *)malloc((size_t)N * sizeof(double));
    iv_require(E->la_l && E->la_a && E->w_la_d, "alloc panel la");

    int idx = 0;
    mb_t tmp, lp0, lm0, lp1, lm1, d_dummy, nb_b;
    mb_init(&tmp); mb_init(&lp0); mb_init(&lm0); mb_init(&lp1);
    mb_init(&lm1); mb_init(&d_dummy); mb_init(&nb_b);
    for (int x = 0; x <= Lmax; x++) {
        for (int a = -x; a <= x; a++) {
            E->la_l[idx] = x; E->la_a[idx] = a;
            mb_set_si(&tmp, 2L * x + 1L); mb_sqrt(&E->w_la[idx], &tmp);
            E->w_la_d[idx] = mpfr_get_d(E->w_la[idx].mid, MPFR_RNDN);
            idx++;
        }
    }

    for (int c0 = 0; c0 < kop->nco; c0++) {
        int ib_c0 = -1;
        for (int r = 0; r < nrw; r++) if (kop->rows[r].c0 == c0) { ib_c0 = kop->rows[r].ib; break; }
        E->b_map[c0] = (int *)malloc((size_t)N * sizeof(int));
        iv_require(E->b_map[c0] != NULL, "alloc b_map");
        int sp_c0 = s7_spin_val(kind, c0);
        for (int i = 0; i < N; i++) {
            int wl = E->la_l[i], wM = E->la_a[i] + sp_c0, found = nb;
            for (int b = 0; b < nb; b++) {
                if (blk_l[b] == wl && blk_M[b] == wM && blk_ib[b] == ib_c0) { found = b; break; }
            }
            E->b_map[c0][i] = found;
        }
    }

    for (int r = 0; r < nrw; r++) {
        int sp_c0 = s7_spin_val(kind, kop->rows[r].c0), sp_c = s7_spin_val(kind, kop->rows[r].c);
        s7_alloc_mb_arr(&E->ft[r], (size_t)(N * 10));
        for (int i = 0; i < N; i++) {
            int lv = E->la_l[i], nv = E->la_a[i] + sp_c0 - sp_c;
            if (abs(nv) > lv) continue;
            s7_lad_vals(lv, nv, &lp0, &lm0);
            s7_lad_vals(lv, nv + 1, &lp1, &d_dummy);
            s7_lad_vals(lv, nv - 1, &d_dummy, &lm1);
            mb_set_si(&nb_b, nv);
            mb_set_si(&E->ft[r][i * 10 + 0], 1);
            mb_set_si(&E->ft[r][i * 10 + 1], nv);
            mb_set_si(&E->ft[r][i * 10 + 2], (long)nv * nv);
            mb_set_si(&E->ft[r][i * 10 + 3], (long)lv * (lv + 1));
            mb_set(&E->ft[r][i * 10 + 4], &lp0);
            mb_mul(&E->ft[r][i * 10 + 5], &lp0, &nb_b);
            mb_set(&E->ft[r][i * 10 + 6], &lm0);
            mb_mul(&E->ft[r][i * 10 + 7], &lm0, &nb_b);
            mb_mul(&E->ft[r][i * 10 + 8], &lp0, &lp1);
            mb_mul(&E->ft[r][i * 10 + 9], &lm0, &lm1);
        }
    }
    mb_clear(&tmp); mb_clear(&lp0); mb_clear(&lm0); mb_clear(&lp1);
    mb_clear(&lm1); mb_clear(&d_dummy); mb_clear(&nb_b);

    for (int di = 0; di < kop->n_ds; di++) {
        for (int bi = 0; bi < 4; bi++) {
            const s7_en_pack_op_t *pk = &kop->blk[di][bi];
            if (pk->nc_cols == 0) continue;
            size_t sz = (size_t)(pk->nc_cols * N);
            s7_alloc_mb_arr(&E->V_mat[di][bi], sz);
            s7_alloc_mb_arr(&E->Va_mat[di][bi], sz);
            if (bi < 3) {
                E->V_mat_d[di][bi] = (double *)malloc(sz * sizeof(double));
                iv_require(E->V_mat_d[di][bi] != NULL, "malloc V_mat_d");
            }
            for (int col = 0; col < pk->nc_cols; col++) {
                int ri = pk->r_idx[col], fi = pk->f_idx[col];
                for (int i = 0; i < N; i++) {
                    const mb_t *src = &E->ft[ri][i * 10 + fi];
                    mb_set(&E->V_mat[di][bi][col * N + i], src);
                    mb_abs_up(&E->Va_mat[di][bi][col * N + i], src);
                    if (bi < 3) E->V_mat_d[di][bi][col * N + i] = mpfr_get_d(src->mid, MPFR_RNDN);
                }
            }
        }
    }

    s7_en_ws_t *ws = &E->ws;
    ws->n_cy = (size_t)kop->max_act_nc;
    ws->n_p = (size_t)kop->max_nc * (size_t)N * 16U;
    ws->n_z = (size_t)kop->max_nc * (size_t)kop->max_nc;
    ws->n_g0 = (size_t)(nrw * 4 * N * 16);
    ws->n_g1 = (size_t)(nrw * 2 * N * 8);
    ws->n_g2 = (size_t)(nrw * 1 * N * 8);
    ws->n_g0s = (size_t)(nrw * 4 * N);
    ws->n_g1s = (size_t)(nrw * 2 * N);
    ws->n_g2s = (size_t)(nrw * 1 * N);
    ws->n_yt = (size_t)(nrw * 3 * N);
    ws->n_cs = (size_t)kop->sum_tor_c;
    ws->n_aamp = (size_t)kop->max_act_tor * (size_t)N;
    ws->n_cq = (size_t)kop->max_nc;

    s7_alloc_mcb_arr(&ws->C_buf, ws->n_cy);
    s7_alloc_mcb_arr(&ws->Y_buf, ws->n_cy);
    s7_alloc_mb_arr(&ws->Ca_buf, ws->n_cy);
    s7_alloc_mb_arr(&ws->P_buf, ws->n_p);
    s7_alloc_mb_arr(&ws->Z_buf, ws->n_z);
    s7_alloc_mb_arr(&ws->G0, ws->n_g0);
    s7_alloc_mb_arr(&ws->G1, ws->n_g1);
    s7_alloc_mb_arr(&ws->G2, ws->n_g2);
    s7_alloc_mb_arr(&ws->g0, ws->n_g0s);
    s7_alloc_mb_arr(&ws->g1, ws->n_g1s);
    s7_alloc_mb_arr(&ws->g2, ws->n_g2s);
    s7_alloc_mb_arr(&ws->yt, ws->n_yt);
    s7_alloc_mb_arr(&ws->y_mat, ws->n_yt);
    s7_alloc_mcb_arr(&ws->Cs_buf, ws->n_cs);
    s7_alloc_mcb_arr(&ws->A_amp, ws->n_aamp);
    s7_alloc_mcb_arr(&ws->Cq, ws->n_cq);

    size_t cs_off = 0;
    for (int di = 0; di < kop->n_ds; di++) {
        const s7_en_pack_op_t *pk = &kop->blk[di][3];
        if (pk->nc_cols == 0) E->Cs_ptr[di] = NULL;
        else { E->Cs_ptr[di] = &ws->Cs_buf[cs_off]; cs_off += (size_t)(pk->n_act * pk->nc_cols); }
    }

    for (int w = 0; w < S7_MAX_WORDS; w++) { mb_init(&ws->z[w]); mb_init(&ws->za[w]); }
    for (int ro = 0; ro < 3; ro++)
        for (int t = 0; t < 8; t++) mb_init(&ws->xw[ro][t]);
    for (int b = 0; b < 4; b++) mb_init(&ws->f_deg[b]);
    mb_init(&ws->t1); mb_init(&ws->t2); mb_init(&ws->sr);
    mb_init(&ws->si); mb_init(&ws->tr); mb_init(&ws->ti);

    ws->C_re_d = (double *)malloc(ws->n_cy * sizeof(double));
    ws->C_im_d = (double *)malloc(ws->n_cy * sizeof(double));
    ws->Y_re_d = (double *)malloc(ws->n_cy * sizeof(double));
    ws->Y_im_d = (double *)malloc(ws->n_cy * sizeof(double));
    ws->P_d = (double *)malloc(ws->n_p * sizeof(double));
    ws->Z_d = (double *)malloc(ws->n_z * sizeof(double));
    ws->G0_d = (double *)malloc(ws->n_g0 * sizeof(double));
    ws->G1_d = (double *)malloc(ws->n_g1 * sizeof(double));
    ws->G2_d = (double *)malloc(ws->n_g2 * sizeof(double));
    iv_require(ws->C_re_d && ws->C_im_d && ws->Y_re_d && ws->Y_im_d && ws->P_d &&
               ws->Z_d && ws->G0_d && ws->G1_d && ws->G2_d, "malloc double ws");
}

static inline void s7_en_panel_clear(s7_en_panel_t *E) {
    const s7_en_kind_op_t *kop = E->kop;
    int N = E->N_la;
    s7_free_mb_arr(E->w_la, (size_t)N);
    free(E->la_l); free(E->la_a); free(E->w_la_d);
    for (int c0 = 0; c0 < kop->nco; c0++) free(E->b_map[c0]);
    for (int r = 0; r < kop->n_rows; r++) s7_free_mb_arr(E->ft[r], (size_t)(N * 10));
    for (int di = 0; di < kop->n_ds; di++) {
        for (int bi = 0; bi < 4; bi++) {
            const s7_en_pack_op_t *pk = &kop->blk[di][bi];
            if (pk->nc_cols == 0) continue;
            size_t sz = (size_t)(pk->nc_cols * N);
            s7_free_mb_arr(E->V_mat[di][bi], sz);
            s7_free_mb_arr(E->Va_mat[di][bi], sz);
            if (bi < 3) free(E->V_mat_d[di][bi]);
        }
    }
    s7_en_ws_t *ws = &E->ws;
    s7_free_mcb_arr(ws->C_buf, ws->n_cy);
    s7_free_mcb_arr(ws->Y_buf, ws->n_cy);
    s7_free_mb_arr(ws->Ca_buf, ws->n_cy);
    s7_free_mb_arr(ws->P_buf, ws->n_p);
    s7_free_mb_arr(ws->Z_buf, ws->n_z);
    s7_free_mb_arr(ws->G0, ws->n_g0);
    s7_free_mb_arr(ws->G1, ws->n_g1);
    s7_free_mb_arr(ws->G2, ws->n_g2);
    s7_free_mb_arr(ws->g0, ws->n_g0s);
    s7_free_mb_arr(ws->g1, ws->n_g1s);
    s7_free_mb_arr(ws->g2, ws->n_g2s);
    s7_free_mb_arr(ws->yt, ws->n_yt);
    s7_free_mb_arr(ws->y_mat, ws->n_yt);
    s7_free_mcb_arr(ws->Cs_buf, ws->n_cs);
    s7_free_mcb_arr(ws->A_amp, ws->n_aamp);
    s7_free_mcb_arr(ws->Cq, ws->n_cq);
    for (int w = 0; w < S7_MAX_WORDS; w++) { mb_clear(&ws->z[w]); mb_clear(&ws->za[w]); }
    for (int ro = 0; ro < 3; ro++)
        for (int t = 0; t < 8; t++) mb_clear(&ws->xw[ro][t]);
    for (int b = 0; b < 4; b++) mb_clear(&ws->f_deg[b]);
    mb_clear(&ws->t1); mb_clear(&ws->t2); mb_clear(&ws->sr);
    mb_clear(&ws->si); mb_clear(&ws->tr); mb_clear(&ws->ti);
    free(ws->C_re_d); free(ws->C_im_d); free(ws->Y_re_d); free(ws->Y_im_d);
    free(ws->P_d); free(ws->Z_d); free(ws->G0_d); free(ws->G1_d); free(ws->G2_d);
}

#include "step07_energy_gram_mpfr.h"

#endif /* G2_STEP07_ENERGY_MPFR_H */
