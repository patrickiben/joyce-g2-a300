#ifndef G2_STEP11_ANNULUS_MPFR_H
#define G2_STEP11_ANNULUS_MPFR_H

/*
 * Step 11 Outward-Rounded MPFR-192 Periodic Annulus Envelope on [1/100, 1/10]
 * and 7D Physical Geometry Lookup on M at a = 1/300.
 *
 * Uses zero-receipt inputs from s11_ctx_t (step02_jets_a300.dat + collar coeffs)
 * and certified (FAR_FIELD = A1_M, CI_FIELD = Bin_M) from s11_field_caps_t.
 * NEVER compile with -ffast-math.
 */

#include "step11_xu_close_mpfr.h"

typedef struct {
    iv_t ri, rs, r5, rb, g_ret80;
    iv_t ann_c, ann_k, hm, particular, interior, outer, a05, inner_base;
    iv_t AU_04; /* Certified sup_{|u|} on R >= 0.04 */
    iv_t A_05_max; /* max(fc->A_M, a05) */
} s11_annulus_t;

static inline void s11_radial_bar(iv_t *out, const s11_annulus_t *ann, const iv_t *r) {
    iv_t r2, rb2, t1, t2, t3, c200, one;
    iv_init(&r2); iv_init(&rb2); iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&c200); iv_init(&one);
    iv_set_si(&one, 1); iv_set_si(&c200, 200);
    iv_sqr(&r2, r); iv_sqr(&rb2, &ann->rb);
    iv_div(&t1, &one, &r2); iv_div(&t2, &one, &rb2); iv_sub(&t1, &t1, &t2);
    iv_sub(&t3, &rb2, &r2); iv_mul(&t3, &c200, &t3);
    iv_add(out, &t1, &t3);
    iv_clear(&r2); iv_clear(&rb2); iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&c200); iv_clear(&one);
}

static inline void s11_h_gs(iv_t *out, const s11_ctx_t *ctx, const s11_annulus_t *ann, const iv_t *r) {
    iv_t xr, r2, one, two, t1, t2;
    iv_init(&xr); iv_init(&r2); iv_init(&one); iv_init(&two); iv_init(&t1); iv_init(&t2);
    iv_set_si(&one, 1); iv_set_si(&two, 2);
    s11_eh_x(&xr, ctx, r); iv_sqr(&r2, r);
    iv_mul(&t1, &ann->ann_c, &xr);
    iv_div(&t2, &r2, &two);
    iv_sub(out, &one, &t1); iv_sub(out, out, &t2);
    iv_clear(&xr); iv_clear(&r2); iv_clear(&one); iv_clear(&two); iv_clear(&t1); iv_clear(&t2);
}

static inline void s11_H_hom(iv_t *out, const s11_ctx_t *ctx, const s11_annulus_t *ann, const iv_t *r) {
    iv_t xr, one, t1;
    iv_init(&xr); iv_init(&one); iv_init(&t1);
    iv_set_si(&one, 1);
    s11_eh_x(&xr, ctx, r);
    iv_mul(&t1, &ann->ann_c, &xr);
    iv_sub(out, &one, &t1);
    iv_clear(&xr); iv_clear(&one); iv_clear(&t1);
}

static inline void s11_f0(iv_t *out, const s11_ctx_t *ctx, const iv_t *r) {
    iv_t r2, xr, one, two, t;
    iv_init(&r2); iv_init(&xr); iv_init(&one); iv_init(&two); iv_init(&t);
    iv_set_si(&one, 1); iv_set_si(&two, 2);
    iv_sqr(&r2, r); s11_eh_x(&xr, ctx, r);
    iv_div(&t, &xr, &two); iv_sub(&t, &one, &t); iv_div(out, &t, &r2);
    iv_clear(&r2); iv_clear(&xr); iv_clear(&one); iv_clear(&two); iv_clear(&t);
}

static inline void s11_collar_at(
    iv_t *out, const s11_annulus_t *ann, const s11_field_caps_t *fc, const mpq_t lq
) {
    iv_t l, rad_l, rad_rs, t1;
    iv_init(&l); iv_init(&rad_l); iv_init(&rad_rs); iv_init(&t1);
    iv_set_q(&l, lq);
    s11_radial_bar(&rad_l, ann, &l);
    s11_radial_bar(&rad_rs, ann, &ann->rs);
    iv_div(&t1, &rad_l, &rad_rs);
    iv_mul(&t1, &t1, &ann->interior);
    iv_add(&t1, &t1, &ann->outer);
    iv_add(&t1, &t1, &ann->particular);
    iv_max(out, &t1, &fc->A1_M);
    iv_clear(&l); iv_clear(&rad_l); iv_clear(&rad_rs); iv_clear(&t1);
}

static inline void s11_field_at(
    iv_t *out, const s11_ctx_t *ctx, const s11_annulus_t *ann,
    const s11_field_caps_t *fc, const mpq_t zq
) {
    mpq_t q01, q04, q05, q10;
    mpq_init(q01); mpq_init(q04); mpq_init(q05); mpq_init(q10);
    mpq_set_si(q01, 1, 100); mpq_set_si(q04, 1, 25);
    mpq_set_si(q05, 1, 20);  mpq_set_si(q10, 1, 10);
    iv_require(mpq_cmp(zq, q01) > 0, "s11_field_at z > 0.01");

    iv_t upper; iv_init(&upper);
    if (mpq_cmp(zq, q05) >= 0) {
        iv_set(&upper, &ann->a05);
    } else {
        iv_t lo, y, one, xlo, xi, t1, t2, t3, t4, coeff;
        iv_init(&lo); iv_init(&y); iv_init(&one); iv_init(&xlo); iv_init(&xi);
        iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&t4); iv_init(&coeff);
        iv_set_q(&lo, zq); iv_set_si(&one, 1);
        iv_div(&y, &ann->ri, &lo); iv_sqr(&y, &y);
        s11_eh_x(&xlo, ctx, &lo); s11_eh_x(&xi, ctx, &ann->ri);

        iv_sqr(&t1, &lo); iv_div(&t1, &one, &t1);
        iv_sqr(&t2, &ann->r5); iv_div(&t2, &one, &t2);
        iv_sub(&t1, &t1, &t2);
        iv_sqr(&t3, &ann->ri); iv_div(&t3, &one, &t3);
        iv_sub(&t3, &t3, &t2);
        iv_sub(&t4, &one, &xlo); iv_mul(&t3, &t3, &t4);
        iv_mul(&t4, &ann->g_ret80, &xi); iv_sub(&t4, &one, &t4); iv_mul(&t3, &t3, &t4);
        iv_div(&coeff, &t1, &t3);

        iv_add(&t1, &one, &y); iv_sub(&t2, &one, &y); iv_sqr(&t2, &t2);
        iv_div(&t1, &t1, &t2); iv_sub(&t1, &t1, &one); iv_mul(&t1, &y, &t1);
        iv_add(&coeff, &coeff, &t1);
        iv_mul(&t1, &fc->Bin_M, &coeff);
        iv_add(&t1, &ann->inner_base, &t1);
        iv_max(&upper, &ann->a05, &t1);
        iv_clear(&lo); iv_clear(&y); iv_clear(&one); iv_clear(&xlo); iv_clear(&xi);
        iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&t4); iv_clear(&coeff);
    }

    if (mpq_cmp(zq, q10) >= 0) {
        iv_min(out, &upper, &fc->A1_M);
    } else if (mpq_cmp(zq, q04) >= 0) {
        iv_t col; iv_init(&col);
        s11_collar_at(&col, ann, fc, zq);
        iv_min(out, &upper, &col);
        iv_clear(&col);
    } else {
        iv_set(out, &upper);
    }
    iv_up_point(out, out);
    iv_clear(&upper);
    mpq_clear(q01); mpq_clear(q04); mpq_clear(q05); mpq_clear(q10);
}

static inline void s11_init_annulus(
    s11_annulus_t *ann, const s11_ctx_t *ctx, const s11_field_caps_t *fc
) {
    iv_init(&ann->ri); iv_init(&ann->rs); iv_init(&ann->r5); iv_init(&ann->rb); iv_init(&ann->g_ret80);
    iv_init(&ann->ann_c); iv_init(&ann->ann_k); iv_init(&ann->hm);
    iv_init(&ann->particular); iv_init(&ann->interior); iv_init(&ann->outer);
    iv_init(&ann->a05); iv_init(&ann->inner_base);
    iv_init(&ann->AU_04); iv_init(&ann->A_05_max);

    iv_set_frac_si(&ann->ri, 1, 100);
    iv_set_frac_si(&ann->rs, 1, 25);
    iv_set_frac_si(&ann->r5, 1, 20);
    iv_set_frac_si(&ann->rb, 1, 10);
    iv_set_frac_si(&ann->g_ret80, 103, 50);

    iv_t one, two, three, four, eight, c16, c400, c1600, xi, k2, k7, k9, aa, bb, pot;
    iv_t xr5, d1, d2, er, hmin, hi_v, hb_v, s_fl, b_rs, b_r5, v_core, c_mar, bd1, bd2, b_er, o_mar;
    iv_t t1, t2, t3, t4;
    iv_init(&one); iv_init(&two); iv_init(&three); iv_init(&four); iv_init(&eight);
    iv_init(&c16); iv_init(&c400); iv_init(&c1600); iv_init(&xi);
    iv_init(&k2); iv_init(&k7); iv_init(&k9); iv_init(&aa); iv_init(&bb); iv_init(&pot);
    iv_init(&xr5); iv_init(&d1); iv_init(&d2); iv_init(&er); iv_init(&hmin);
    iv_init(&hi_v); iv_init(&hb_v); iv_init(&s_fl); iv_init(&b_rs); iv_init(&b_r5);
    iv_init(&v_core); iv_init(&c_mar); iv_init(&bd1); iv_init(&bd2); iv_init(&b_er); iv_init(&o_mar);
    iv_init(&t1); iv_init(&t2); iv_init(&t3); iv_init(&t4);

    iv_set_si(&one, 1); iv_set_si(&two, 2); iv_set_si(&three, 3); iv_set_si(&four, 4);
    iv_set_si(&eight, 8); iv_set_si(&c16, 16); iv_set_si(&c400, 400); iv_set_si(&c1600, 1600);

    s11_eh_x(&xi, ctx, &ann->ri);
    iv_sub(&t1, &one, &xi); iv_div(&ann->ann_c, &two, &t1);

    iv_mul(&t1, &three, &ctx->c_home); iv_div(&t1, &t1, &ctx->sq2);
    iv_sub(&t1, &one, &t1);
    iv_pow_frac_si(&ann->ann_k, &t1, -1, 3);
    iv_sqr(&k2, &ann->ann_k); iv_pow_ui(&k7, &ann->ann_k, 7); iv_pow_ui(&k9, &ann->ann_k, 9);

    iv_mul(&aa, &ctx->sq2, &k7); iv_mul(&aa, &aa, &ctx->c_home);
    iv_mul(&bb, &ctx->sq7, &k2); iv_mul(&bb, &bb, &three); iv_div(&bb, &bb, &ctx->sq2);
    iv_mul(&bb, &bb, &k7); iv_mul(&bb, &bb, &ctx->j_home);
    iv_set_frac_si(&t1, 5, 2); iv_sqrt(&t1, &t1); iv_mul(&t1, &t1, &ctx->rm_336);
    iv_div(&t2, &ctx->tau2_336, &three); iv_add(&pot, &t1, &t2);

    s11_eh_x(&xr5, ctx, &ann->r5);
    iv_mul(&t1, &four, &ann->ann_c); iv_mul(&t1, &t1, &xr5); iv_div(&t1, &t1, &ann->r5);
    iv_add(&d1, &t1, &ann->rb);
    iv_set_si(&t1, 20); iv_mul(&t1, &t1, &ann->ann_c); iv_mul(&t1, &t1, &xr5);
    iv_sqr(&t2, &ann->r5); iv_div(&t1, &t1, &t2); iv_add(&d2, &t1, &one);
    iv_mul(&t1, &three, &d1); iv_div(&t1, &t1, &ann->r5); iv_add(&t1, &d2, &t1);
    iv_mul(&t1, &aa, &t1); iv_mul(&t2, &bb, &d1); iv_add(&er, &t1, &t2);
    iv_sub(&ann->hm, &four, &er); iv_sub(&ann->hm, &ann->hm, &pot);

    s11_h_gs(&hi_v, ctx, ann, &ann->ri);
    s11_h_gs(&hb_v, ctx, ann, &ann->rb);
    iv_min(&hmin, &hi_v, &hb_v);
    iv_require(mpfr_sgn(ann->hm.lo) > 0 && mpfr_sgn(hmin.lo) > 0, "annulus hm > 0 & hmin > 0");

    /* Verify remaining 3 Kato barrier margins */
    iv_mul(&t1, &two, &ann->rb);
    iv_mul(&t2, &three, &t1); iv_div(&t2, &t2, &ann->r5); iv_add(&t2, &two, &t2);
    iv_mul(&t2, &aa, &t2); iv_mul(&t3, &bb, &t1); iv_add(&t2, &t2, &t3);
    iv_sub(&t2, &eight, &t2); iv_mul(&t2, &hmin, &t2);
    iv_sqr(&t3, &ann->rb); iv_mul(&t3, &four, &t3); iv_mul(&t3, &t3, &k2);
    iv_sub(&s_fl, &t2, &t3);
    iv_require_ge_exact(&s_fl, "7", "annulus source_floor >= 7");

    s11_radial_bar(&b_rs, ann, &ann->rs);
    iv_pow_ui(&t1, &ctx->a, 4); iv_mul(&t1, &c16, &t1);
    iv_pow_ui(&t2, &ann->rs, 6); iv_div(&v_core, &t1, &t2);
    iv_mul(&t1, &v_core, &b_rs); iv_sub(&c_mar, &c1600, &t1);
    iv_require(mpfr_sgn(c_mar.lo) > 0, "annulus core_margin > 0");

    s11_radial_bar(&b_r5, ann, &ann->r5);
    iv_pow_ui(&t1, &ann->r5, 3); iv_div(&t1, &two, &t1);
    iv_mul(&t2, &c400, &ann->rb); iv_add(&bd1, &t1, &t2);
    iv_pow_ui(&t1, &ann->r5, 4); iv_set_si(&t2, 6); iv_div(&t1, &t2, &t1);
    iv_add(&bd2, &t1, &c400);
    iv_mul(&t1, &three, &bd1); iv_div(&t1, &t1, &ann->r5); iv_add(&t1, &bd2, &t1);
    iv_mul(&t1, &aa, &t1); iv_mul(&t2, &bb, &bd1); iv_add(&b_er, &t1, &t2);
    iv_mul(&t1, &pot, &b_r5); iv_sub(&o_mar, &c1600, &b_er); iv_sub(&o_mar, &o_mar, &t1);
    iv_require(mpfr_sgn(o_mar.lo) > 0, "annulus outside_margin > 0");

    /* Step 11 periodic annulus: alpha, forcing, particular */
    iv_t alpha, forcing, c_iso, normal_v, cut_v, turn, vol, small_t, large_t;
    iv_init(&alpha); iv_init(&forcing); iv_init(&c_iso); iv_init(&normal_v);
    iv_init(&cut_v); iv_init(&turn); iv_init(&vol); iv_init(&small_t); iv_init(&large_t);

    iv_sqr(&t1, &hmin); iv_sub(&t2, &one, &xi); iv_mul(&t1, &t1, &t2); iv_div(&alpha, &t1, &k9);
    iv_mul(&t1, &two, &ann->rb); iv_sqr(&t1, &t1);
    iv_sqr(&t2, &ctx->tau_global); iv_mul(&t2, &t2, &k7); iv_mul(&t2, &t2, &t1);
    iv_mul(&t3, &three, &alpha); iv_div(&t2, &t2, &t3); iv_add(&t2, &one, &t2);
    iv_mul(&t2, &k7, &t2); iv_div(&t2, &t2, &alpha); iv_sqrt(&forcing, &t2);

    iv_pow_frac_si(&t1, &ctx->om7, 1, 7); iv_set_si(&t2, 7); iv_mul(&c_iso, &t2, &t1);
    iv_div(&normal_v, &four, &ann->rb); iv_set_si(&cut_v, 12);
    iv_add(&t1, &cut_v, &normal_v); iv_div(&t1, &c_iso, &t1); iv_pow_ui(&turn, &t1, 7);
    iv_sqr(&t1, &ctx->pi_iv); iv_div(&t1, &t1, &c16);
    iv_pow_ui(&t2, &ann->rb, 4); iv_pow_ui(&t3, &ann->ri, 4); iv_sub(&t2, &t2, &t3);
    iv_mul(&vol, &t1, &t2);
    iv_require(mpfr_sgn(turn.lo) > 0 && mpfr_less_p(turn.hi, vol.lo), "0 < turn < vol");

    iv_div(&t1, &cut_v, &normal_v); iv_add(&t1, &one, &t1); iv_log(&t1, &t1);
    iv_set_si(&t2, 7); iv_div(&t2, &t2, &cut_v); iv_mul(&small_t, &t2, &t1);
    iv_div(&t1, &vol, &turn); iv_log(&t1, &t1); iv_div(&large_t, &t1, &normal_v);
    iv_add(&t1, &small_t, &large_t); iv_mul(&ann->particular, &forcing, &t1);

    /* interior, outer, a05, inner_base */
    iv_t f0_rs, f0_r5, f0_ri, zero_m, y_rat, rest_m, c1_v, H_rs, H_r5, out_in, rad_rs, rad_r5, t_rat, den, hlo;
    iv_init(&f0_rs); iv_init(&f0_r5); iv_init(&f0_ri); iv_init(&zero_m); iv_init(&y_rat);
    iv_init(&rest_m); iv_init(&c1_v); iv_init(&H_rs); iv_init(&H_r5); iv_init(&out_in);
    iv_init(&rad_rs); iv_init(&rad_r5); iv_init(&t_rat); iv_init(&den); iv_init(&hlo);

    s11_f0(&f0_rs, ctx, &ann->rs); s11_f0(&f0_r5, ctx, &ann->r5); s11_f0(&f0_ri, ctx, &ann->ri);
    iv_sub(&t1, &f0_rs, &f0_r5); iv_sub(&t2, &f0_ri, &f0_r5); iv_div(&zero_m, &t1, &t2);
    iv_div(&y_rat, &ann->ri, &ann->rs); iv_sqr(&y_rat, &y_rat);
    iv_sqr(&t1, &y_rat); iv_sub(&t2, &three, &y_rat); iv_mul(&t1, &t1, &t2);
    iv_sub(&t3, &one, &y_rat); iv_sqr(&t3, &t3); iv_div(&rest_m, &t1, &t3);
    iv_add(&c1_v, &zero_m, &rest_m);

    s11_H_hom(&H_rs, ctx, ann, &ann->rs); s11_H_hom(&H_r5, ctx, ann, &ann->r5); iv_div(&out_in, &H_rs, &H_r5);
    s11_radial_bar(&rad_rs, ann, &ann->rs); s11_radial_bar(&rad_r5, ann, &ann->r5); iv_div(&t_rat, &rad_r5, &rad_rs);
    iv_mul(&t1, &out_in, &t_rat); iv_sub(&den, &one, &t1);
    iv_require(mpfr_sgn(den.lo) > 0, "annulus den > 0");

    iv_mul(&t1, &c1_v, &fc->Bin_M); iv_div(&ann->interior, &t1, &den);
    iv_div(&ann->outer, &fc->A1_M, &hb_v);

    iv_mul(&t1, &t_rat, &ann->interior);
    iv_add(&t2, &ann->outer, &ann->particular); iv_add(&t2, &t2, &t1);
    iv_max(&ann->a05, &t2, &fc->A1_M);
    iv_up_point(&ann->a05, &ann->a05);

    iv_mul(&t3, &ann->g_ret80, &xr5); iv_sub(&hlo, &one, &t3);
    iv_div(&t4, &t1, &hlo);
    iv_add(&ann->inner_base, &ann->outer, &ann->particular);
    iv_add(&ann->inner_base, &ann->inner_base, &t4);
    iv_up_point(&ann->inner_base, &ann->inner_base);

    /* Certify AU_04 = sup_{R >= 0.04} |u| and A_05_max = max(A_M, ANN_A05) */
    mpq_t q04; mpq_init(q04); mpq_set_si(q04, 1, 25);
    s11_field_at(&t1, ctx, ann, fc, q04);
    s11_collar_at(&t2, ann, fc, q04);
    iv_max(&t1, &t1, &t2);
    iv_set_str(&t3, "1.001"); iv_mul(&ann->AU_04, &t1, &t3); iv_up_point(&ann->AU_04, &ann->AU_04);
    iv_max(&ann->A_05_max, &fc->A_M, &ann->a05); iv_up_point(&ann->A_05_max, &ann->A_05_max);
    mpq_clear(q04);

    iv_clear(&f0_rs); iv_clear(&f0_r5); iv_clear(&f0_ri); iv_clear(&zero_m); iv_clear(&y_rat);
    iv_clear(&rest_m); iv_clear(&c1_v); iv_clear(&H_rs); iv_clear(&H_r5); iv_clear(&out_in);
    iv_clear(&rad_rs); iv_clear(&rad_r5); iv_clear(&t_rat); iv_clear(&den); iv_clear(&hlo);
    iv_clear(&alpha); iv_clear(&forcing); iv_clear(&c_iso); iv_clear(&normal_v);
    iv_clear(&cut_v); iv_clear(&turn); iv_clear(&vol); iv_clear(&small_t); iv_clear(&large_t);
    iv_clear(&one); iv_clear(&two); iv_clear(&three); iv_clear(&four); iv_clear(&eight);
    iv_clear(&c16); iv_clear(&c400); iv_clear(&c1600); iv_clear(&xi);
    iv_clear(&k2); iv_clear(&k7); iv_clear(&k9); iv_clear(&aa); iv_clear(&bb); iv_clear(&pot);
    iv_clear(&xr5); iv_clear(&d1); iv_clear(&d2); iv_clear(&er); iv_clear(&hmin);
    iv_clear(&hi_v); iv_clear(&hb_v); iv_clear(&s_fl); iv_clear(&b_rs); iv_clear(&b_r5);
    iv_clear(&v_core); iv_clear(&c_mar); iv_clear(&bd1); iv_clear(&bd2); iv_clear(&b_er); iv_clear(&o_mar);
    iv_clear(&t1); iv_clear(&t2); iv_clear(&t3); iv_clear(&t4);
}

static inline void s11_physical_geom(
    iv_t *rm_out, iv_t *W_out, iv_t *c0_out, iv_t *c1_out,
    const s11_ctx_t *ctx, const mpq_t loq
) {
    mpq_t q05, q12;
    mpq_init(q05); mpq_init(q12);
    mpq_set_si(q05, 1, 20); mpq_set_si(q12, 3, 25);

    iv_set(c0_out, &ctx->outer_cells[1].d0_phi);
    iv_set(c1_out, &ctx->outer_cells[1].d1_phi);
    iv_set(rm_out, &ctx->outer_cells[1].rm);
    if (mpq_cmp(loq, q12) <= 0) {
        iv_max(c0_out, c0_out, &ctx->outer_cells[0].d0_phi);
        iv_max(c1_out, c1_out, &ctx->outer_cells[0].d1_phi);
        iv_max(rm_out, rm_out, &ctx->outer_cells[0].rm);
    }
    for (int i = 0; i < S11_N_COLLAR_CELLS; i++) {
        if (mpq_cmp(ctx->flat_cells[i].hi_q, loq) >= 0) {
            iv_max(c0_out, c0_out, &ctx->flat_cells[i].d0_phi);
            iv_max(c1_out, c1_out, &ctx->flat_cells[i].d1_phi);
            iv_max(rm_out, rm_out, &ctx->flat_cells[i].rm);
        }
    }
    iv_t one, t1, t2, c49;
    iv_init(&one); iv_init(&t1); iv_init(&t2); iv_init(&c49);
    iv_set_si(&one, 1); iv_set_frac_si(&c49, 4, 9);
    iv_add(&t1, &ctx->sq6, &one); iv_mul(&t1, &t1, rm_out);
    iv_sqr(&t2, &ctx->tau_global); iv_mul(&t2, &c49, &t2);
    iv_add(W_out, &t1, &t2);

    if (mpq_cmp(loq, q05) < 0) {
        iv_t R, x, R2, c2, c6, c53, c16, s384, v;
        iv_init(&R); iv_init(&x); iv_init(&R2); iv_init(&c2); iv_init(&c6);
        iv_init(&c53); iv_init(&c16); iv_init(&s384); iv_init(&v);
        iv_set_q(&R, loq); s11_eh_x(&x, ctx, &R); iv_sqr(&R2, &R);
        iv_set_si(&c2, 2); iv_set_si(&c6, 6); iv_set_str(&c53, "5.3");
        iv_set_si(&c16, 16); iv_set_si(&s384, 384); iv_sqrt(&s384, &s384);

        iv_mul(&v, &c2, &x); iv_add(&v, &one, &v); iv_mul(&v, &x, &v);
        iv_max(c0_out, c0_out, &v);

        iv_mul(&v, &c6, &x); iv_add(&v, &one, &v);
        iv_mul(&t1, &c53, &x); iv_div(&t1, &t1, &R); iv_mul(&v, &t1, &v);
        iv_max(c1_out, c1_out, &v);

        iv_mul(&v, &s384, &x); iv_div(&v, &v, &R2);
        iv_max(rm_out, rm_out, &v);

        iv_mul(&v, &c16, &x); iv_div(&v, &v, &R2);
        iv_max(W_out, W_out, &v);

        iv_clear(&R); iv_clear(&x); iv_clear(&R2); iv_clear(&c2); iv_clear(&c6);
        iv_clear(&c53); iv_clear(&c16); iv_clear(&s384); iv_clear(&v);
    }
    iv_clear(&one); iv_clear(&t1); iv_clear(&t2); iv_clear(&c49);
    mpq_clear(q05); mpq_clear(q12);
}

#endif /* G2_STEP11_ANNULUS_MPFR_H */
