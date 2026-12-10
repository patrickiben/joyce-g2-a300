#ifndef G2_STEP07_COL_MT_MPFR_H
#define G2_STEP07_COL_MT_MPFR_H

/*
 * Step 7 Deterministic Multi-Threaded Panel Block Solver & Certifier.
 * Distributes independent (l, M, ib) blocks across POSIX threads with zero
 * shared mutable state (each solved block writes disjointly to b and mirror b2).
 */

#include <pthread.h>
#include "step07_col_cert_mpfr.h"

typedef struct {
    const s7_mesh_t *P;
    int kind, nb, nst;
    const s7_bkey_t *blist;
    const mb_t *P_coeff, *h_l2, *h_lam;
    mb_t (*h_val)[S7_N];
    mb_t *harm_off;
    size_t u_blk_stride;
    mb_t *US;
    mb_t (*EPS)[3][9], (*EPD)[3][9], (*NRM)[3][9];
    int *MU_all, *LIVE_all;
    pthread_mutex_t mtx;
    int next_b;
} s7_blk_mt_ctx_t;

static inline void *s7_blk_mt_worker(void *arg) {
    s7_blk_mt_ctx_t *ctx = (s7_blk_mt_ctx_t *)arg;
    const s7_mesh_t *P = ctx->P;
    const int nc = P->nc, kind = ctx->kind, nb = ctx->nb, nst = ctx->nst;
    size_t u_cand_sz = (size_t)S7_NZ * (size_t)(P->ne * nc * S7_N * nc);
    size_t U_full_sz = (size_t)(P->ne * nc * S7_N * nc * 9);
    mcb_t *u_cand = (mcb_t *)calloc(u_cand_sz, sizeof(mcb_t));
    mb_t *U_full = (mb_t *)calloc(U_full_sz, sizeof(mb_t));
    iv_require(u_cand && U_full, "calloc mt u_cand U_full");
    for (size_t q = 0; q < u_cand_sz; q++) mcb_init(&u_cand[q]);
    for (size_t q = 0; q < U_full_sz; q++) mb_init(&U_full[q]);
    mb_t e0[3][9], eL[3][9], nrm[3][9];
    for (int c = 0; c < 3; c++)
        for (int i = 0; i < 9; i++) { mb_init(&e0[c][i]); mb_init(&eL[c][i]); mb_init(&nrm[c][i]); }

    while (1) {
        int b = -1;
        pthread_mutex_lock(&ctx->mtx);
        while (ctx->next_b < nb) {
            int cand = ctx->next_b++;
            if (s7_block_solved(kind, ctx->blist[cand].ib, ctx->blist[cand].M)) { b = cand; break; }
        }
        pthread_mutex_unlock(&ctx->mtx);
        if (b < 0) break;

        int l = ctx->blist[b].l, M = ctx->blist[b].M, ib = ctx->blist[b].ib;
        int hb = (kind == 2 && l == 0 && M == 0);
        s7_block_t bl; s7_block_init(&bl, kind, ib, l, M);
        double P_d = hb ? mpfr_get_d(ctx->P_coeff->mid, MPFR_RNDN) : 0.0;
        s7_solve_candidates(P, &bl, hb, P_d, u_cand);
        s7_certify_block_cols(P, &bl, u_cand, hb,
                              hb ? ctx->P_coeff : NULL,
                              (const mb_t (*)[S7_N])ctx->h_val,
                              hb ? ctx->h_l2 : NULL, hb ? ctx->h_lam : NULL,
                              U_full, e0, eL, nrm, hb ? ctx->harm_off : NULL);

        for (int c = 0; c < nc; c++) {
            ctx->MU_all[b * nc + c] = (int)bl.m[c];
            ctx->LIVE_all[b * nc + c] = bl.live[c];
            for (int i = 0; i < 9; i++) {
                if (bl.live[c]) {
                    mb_set(&ctx->EPS[b][c][i], &e0[c][i]);
                    mb_set(&ctx->EPD[b][c][i], &eL[c][i]);
                    mb_set(&ctx->NRM[b][c][i], &nrm[c][i]);
                }
            }
        }
        mb_t *dst_u = &ctx->US[(size_t)b * ctx->u_blk_stride];
        for (int e = 0; e < nst; e++)
            for (int c = 0; c < nc; c++)
                for (int n = 0; n < S7_N; n++)
                    for (int c0 = 0; c0 < nc; c0++)
                        for (int t = 0; t < 8; t++)
                            mb_set(&dst_u[((((e * nc + c) * S7_N + n) * nc + c0) * 8) + t],
                                   &U_full[((((e * nc + c) * S7_N + n) * nc + c0) * 9) + t]);

        int ib2, M2, perm[3], sg[3];
        s7_block_mirror(kind, ib, M, &ib2, &M2, perm, sg);
        if (ib2 != ib || M2 != M) {
            int b2 = -1;
            for (int q = 0; q < nb; q++)
                if (ctx->blist[q].l == l && ctx->blist[q].M == M2 && ctx->blist[q].ib == ib2) { b2 = q; break; }
            if (b2 >= 0) {
                for (int c = 0; c < nc; c++) {
                    int pc = perm[c];
                    ctx->MU_all[b2 * nc + c] = (int)bl.m[pc];
                    ctx->LIVE_all[b2 * nc + c] = bl.live[pc];
                    for (int i = 0; i < 9; i++) {
                        if (bl.live[pc]) {
                            mb_set(&ctx->EPS[b2][c][i], &e0[pc][i]);
                            mb_set(&ctx->EPD[b2][c][i], &eL[pc][i]);
                            mb_set(&ctx->NRM[b2][c][i], &nrm[pc][i]);
                        }
                    }
                }
                mb_t *dst2 = &ctx->US[(size_t)b2 * ctx->u_blk_stride];
                for (int e = 0; e < nst; e++)
                    for (int c = 0; c < nc; c++)
                        for (int n = 0; n < S7_N; n++)
                            for (int c0 = 0; c0 < nc; c0++) {
                                int s_prod = sg[c] * sg[c0];
                                for (int t = 0; t < 8; t++) {
                                    const mb_t *sv = &U_full[((((e * nc + perm[c]) * S7_N + n) * nc + perm[c0]) * 9) + t];
                                    mb_t *dv = &dst2[((((e * nc + c) * S7_N + n) * nc + c0) * 8) + t];
                                    if (s_prod > 0) mb_set(dv, sv); else mb_neg(dv, sv);
                                }
                            }
            }
        }
        s7_block_clear(&bl);
    }

    for (int c = 0; c < 3; c++)
        for (int i = 0; i < 9; i++) { mb_clear(&e0[c][i]); mb_clear(&eL[c][i]); mb_clear(&nrm[c][i]); }
    for (size_t q = 0; q < u_cand_sz; q++) mcb_clear(&u_cand[q]);
    for (size_t q = 0; q < U_full_sz; q++) mb_clear(&U_full[q]);
    free(u_cand); free(U_full);
    return NULL;
}

static inline void *s7_blk_mt_thread_entry(void *arg) {
    s7_blk_mt_worker(arg);
    s7_ext_ws_clear();
    mb_ws_clear();
    return NULL;
}

static inline void s7_panel_blocks_mt(const s7_mesh_t *P, int kind, int nb, const s7_bkey_t *blist,
                                      int nst, size_t u_blk_stride,
                                      const mb_t *P_coeff, mb_t (*h_val)[S7_N],
                                      const mb_t *h_l2, const mb_t *h_lam, mb_t *harm_off,
                                      mb_t *US, mb_t (*EPS)[3][9], mb_t (*EPD)[3][9], mb_t (*NRM)[3][9],
                                      int *MU_all, int *LIVE_all, int n_threads) {
    s7_blk_mt_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.P = P; ctx.kind = kind; ctx.nb = nb; ctx.nst = nst; ctx.blist = blist;
    ctx.P_coeff = P_coeff; ctx.h_val = h_val; ctx.h_l2 = h_l2; ctx.h_lam = h_lam;
    ctx.harm_off = harm_off; ctx.u_blk_stride = u_blk_stride;
    ctx.US = US; ctx.EPS = EPS; ctx.EPD = EPD; ctx.NRM = NRM;
    ctx.MU_all = MU_all; ctx.LIVE_all = LIVE_all; ctx.next_b = 0;
    pthread_mutex_init(&ctx.mtx, NULL);
    if (n_threads <= 1) {
        s7_blk_mt_worker(&ctx);
    } else {
        int nt = (n_threads > 32) ? 32 : n_threads;
        pthread_t th[32];
        pthread_attr_t attr;
        pthread_attr_init(&attr);
        pthread_attr_setstacksize(&attr, 16U * 1024U * 1024U);
        for (int t = 0; t < nt; t++) {
            int rc = pthread_create(&th[t], &attr, s7_blk_mt_thread_entry, &ctx);
            iv_require(rc == 0, "pthread_create s7_panel_blocks_mt");
        }
        pthread_attr_destroy(&attr);
        for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);
    }
    pthread_mutex_destroy(&ctx.mtx);
}

#endif /* G2_STEP07_COL_MT_MPFR_H */
