#ifndef G2_MPFR_BALL_H
#define G2_MPFR_BALL_H

/*
 * Outward-Rounded MPFR Midpoint-Radius Ball Arithmetic (Zero-Shortcut).
 * Built strictly on GNU MPFR directed rounding (MPFR_RNDD / MPFR_RNDU).
 * Zero IEEE-754 float arithmetic enters any certified bound.
 * Every ball x = (mid, rad) with rad >= 0 represents [mid - rad, mid + rad].
 */

#include <math.h>
#include "mpfr_iv.h"

#ifndef MB_RAD_PREC
#define MB_RAD_PREC 64
#endif

typedef struct {
    mpfr_t mid;
    mpfr_t rad;
} mb_t;

typedef struct {
    mb_t re;
    mb_t im;
} mcb_t;

/* Reusable scratch workspace avoiding per-operation heap allocation. */
typedef struct {
    int ready;
    mpfr_t lo, hi, t1, t2;
    mpfr_t r1, r2, r3, am, bm;
    mb_t cb[10];
    iv_t civ[3];
} mb_ws_t;

static _Thread_local mb_ws_t g_mb_ws = {0};

static inline void mb_ws_init_ptr(mb_ws_t *w) {
    w->ready = 1;
    mpfr_init2(w->lo, IV_PREC);
    mpfr_init2(w->hi, IV_PREC);
    mpfr_init2(w->t1, IV_PREC);
    mpfr_init2(w->t2, IV_PREC);
    mpfr_init2(w->r1, MB_RAD_PREC);
    mpfr_init2(w->r2, MB_RAD_PREC);
    mpfr_init2(w->r3, MB_RAD_PREC);
    mpfr_init2(w->am, MB_RAD_PREC);
    mpfr_init2(w->bm, MB_RAD_PREC);
    for (int i = 0; i < 10; i++) {
        mpfr_init2(w->cb[i].mid, IV_PREC);
        mpfr_init2(w->cb[i].rad, MB_RAD_PREC);
        mpfr_set_si(w->cb[i].mid, 0, MPFR_RNDN);
        mpfr_set_si(w->cb[i].rad, 0, MPFR_RNDU);
    }
    for (int i = 0; i < 3; i++) iv_init(&w->civ[i]);
}

static inline mb_ws_t *mb_ws_get(void) {
    mb_ws_t *w = &g_mb_ws;
    if (__builtin_expect(!w->ready, 0)) mb_ws_init_ptr(w);
    return w;
}

static inline void mb_ws_ensure(void) { (void)mb_ws_get(); }

static inline void mb_ws_clear(void) {
    if (g_mb_ws.ready) {
        mpfr_clear(g_mb_ws.lo); mpfr_clear(g_mb_ws.hi);
        mpfr_clear(g_mb_ws.t1); mpfr_clear(g_mb_ws.t2);
        mpfr_clear(g_mb_ws.r1); mpfr_clear(g_mb_ws.r2);
        mpfr_clear(g_mb_ws.r3); mpfr_clear(g_mb_ws.am);
        mpfr_clear(g_mb_ws.bm);
        for (int i = 0; i < 10; i++) {
            mpfr_clear(g_mb_ws.cb[i].mid);
            mpfr_clear(g_mb_ws.cb[i].rad);
        }
        for (int i = 0; i < 3; i++) iv_clear(&g_mb_ws.civ[i]);
        g_mb_ws.ready = 0;
    }
}

static inline void mb_check(const mb_t *x, const char *ctx) {
    iv_require(mpfr_number_p(x->mid) && mpfr_number_p(x->rad), ctx);
    iv_require(mpfr_sgn(x->rad) >= 0, ctx);
}

static inline void mb_init(mb_t *x) {
    mb_ws_ensure();
    mpfr_init2(x->mid, IV_PREC);
    mpfr_init2(x->rad, MB_RAD_PREC);
    mpfr_set_si(x->mid, 0, MPFR_RNDN);
    mpfr_set_si(x->rad, 0, MPFR_RNDU);
}

static inline void mb_clear(mb_t *x) {
    mpfr_clear(x->mid);
    mpfr_clear(x->rad);
}

static inline void mb_set(mb_t *r, const mb_t *a) {
    mb_check(a, "mb_set");
    mpfr_set(r->mid, a->mid, MPFR_RNDN);
    mpfr_set(r->rad, a->rad, MPFR_RNDU);
}

static inline void mb_set_si(mb_t *r, long v) {
    mpfr_set_si(r->mid, v, MPFR_RNDN);
    mpfr_set_si(r->rad, 0, MPFR_RNDU);
}

/* Exact conversion of a finite dyadic double candidate into a zero-radius 192-bit ball. */
static inline void mb_set_d_exact(mb_t *r, double d) {
    iv_require(isfinite(d), "mb_set_d_exact non-finite candidate");
    int inex = mpfr_set_d(r->mid, d, MPFR_RNDN);
    iv_require(inex == 0, "mb_set_d_exact inexact");
    mpfr_set_si(r->rad, 0, MPFR_RNDU);
}

static inline void mb_from_iv(mb_t *r, const iv_t *x) {
    mb_ws_t *w = mb_ws_get();
    iv_check(x, "mb_from_iv");
    mpfr_add(w->t1, x->lo, x->hi, MPFR_RNDN);
    mpfr_div_2ui(w->t1, w->t1, 1, MPFR_RNDN);
    mpfr_sub(w->t2, w->t1, x->lo, MPFR_RNDU);
    mpfr_set(w->r1, w->t2, MPFR_RNDU);
    mpfr_sub(w->t2, x->hi, w->t1, MPFR_RNDU);
    mpfr_set(w->r2, w->t2, MPFR_RNDU);
    mpfr_set(r->mid, w->t1, MPFR_RNDN);
    mpfr_max(r->rad, w->r1, w->r2, MPFR_RNDU);
}

static inline void mb_to_iv(iv_t *r, const mb_t *a) {
    mb_check(a, "mb_to_iv");
    mpfr_sub(r->lo, a->mid, a->rad, MPFR_RNDD);
    mpfr_add(r->hi, a->mid, a->rad, MPFR_RNDU);
    iv_check(r, "mb_to_iv out");
}

static inline void mb_set_frac_si(mb_t *r, long num, long den) {
    iv_t tmp;
    iv_init(&tmp);
    iv_set_frac_si(&tmp, num, den);
    mb_from_iv(r, &tmp);
    iv_clear(&tmp);
}

static inline void mb_set_str(mb_t *r, const char *s) {
    iv_t tmp;
    iv_init(&tmp);
    iv_set_str(&tmp, s);
    mb_from_iv(r, &tmp);
    iv_clear(&tmp);
}

static inline void mb_pi(mb_t *r) {
    iv_t tmp;
    iv_init(&tmp);
    iv_pi(&tmp);
    mb_from_iv(r, &tmp);
    iv_clear(&tmp);
}

static inline void mb_neg(mb_t *r, const mb_t *a) {
    mb_check(a, "mb_neg");
    mpfr_neg(r->mid, a->mid, MPFR_RNDN);
    mpfr_set(r->rad, a->rad, MPFR_RNDU);
}

static inline void mb_abs(mb_t *r, const mb_t *a) {
    mb_ws_t *w = mb_ws_get();
    mb_to_iv(&w->civ[0], a);
    iv_abs(&w->civ[1], &w->civ[0]);
    mb_from_iv(r, &w->civ[1]);
}

/* Soundness: lo <= a.mid + b.mid <= hi => |(a.mid + b.mid) - hi| <= hi - lo. */
static inline void mb_add(mb_t *r, const mb_t *a, const mb_t *b) {
    mb_ws_t *w = mb_ws_get();
    mpfr_add(w->lo, a->mid, b->mid, MPFR_RNDD);
    mpfr_add(w->hi, a->mid, b->mid, MPFR_RNDU);
    mpfr_sub(w->t1, w->hi, w->lo, MPFR_RNDU);
    mpfr_set(w->r1, w->t1, MPFR_RNDU);
    mpfr_add(w->r2, a->rad, b->rad, MPFR_RNDU);
    mpfr_add(r->rad, w->r1, w->r2, MPFR_RNDU);
    mpfr_set(r->mid, w->hi, MPFR_RNDN);
}

static inline void mb_sub(mb_t *r, const mb_t *a, const mb_t *b) {
    mb_ws_t *w = mb_ws_get();
    mpfr_sub(w->lo, a->mid, b->mid, MPFR_RNDD);
    mpfr_sub(w->hi, a->mid, b->mid, MPFR_RNDU);
    mpfr_sub(w->t1, w->hi, w->lo, MPFR_RNDU);
    mpfr_set(w->r1, w->t1, MPFR_RNDU);
    mpfr_add(w->r2, a->rad, b->rad, MPFR_RNDU);
    mpfr_add(r->rad, w->r1, w->r2, MPFR_RNDU);
    mpfr_set(r->mid, w->hi, MPFR_RNDN);
}

static inline void mb_mul(mb_t *r, const mb_t *a, const mb_t *b) {
    mb_ws_t *w = mb_ws_get();
    mpfr_abs(w->am, a->mid, MPFR_RNDU);
    mpfr_abs(w->bm, b->mid, MPFR_RNDU);
    mpfr_mul(w->lo, a->mid, b->mid, MPFR_RNDD);
    mpfr_mul(w->hi, a->mid, b->mid, MPFR_RNDU);
    mpfr_sub(w->t1, w->hi, w->lo, MPFR_RNDU);
    mpfr_set(w->r1, w->t1, MPFR_RNDU);
    mpfr_add(w->r2, w->bm, b->rad, MPFR_RNDU);
    mpfr_mul(w->r2, w->r2, a->rad, MPFR_RNDU);
    mpfr_fma(w->r2, w->am, b->rad, w->r2, MPFR_RNDU);
    mpfr_add(r->rad, w->r1, w->r2, MPFR_RNDU);
    mpfr_set(r->mid, w->hi, MPFR_RNDN);
}

static inline void mb_fma(mb_t *acc, const mb_t *a, const mb_t *b) {
    if (mpfr_zero_p(b->mid) && mpfr_zero_p(b->rad)) return;
    if (mpfr_zero_p(a->mid) && mpfr_zero_p(a->rad)) return;
    mb_ws_t *w = mb_ws_get();
    mpfr_abs(w->am, a->mid, MPFR_RNDU);
    mpfr_abs(w->bm, b->mid, MPFR_RNDU);
    mpfr_fma(w->lo, a->mid, b->mid, acc->mid, MPFR_RNDD);
    mpfr_fma(w->hi, a->mid, b->mid, acc->mid, MPFR_RNDU);
    mpfr_sub(w->t1, w->hi, w->lo, MPFR_RNDU);
    mpfr_set(w->r1, w->t1, MPFR_RNDU);
    mpfr_add(w->r2, w->bm, b->rad, MPFR_RNDU);
    mpfr_mul(w->r2, w->r2, a->rad, MPFR_RNDU);
    mpfr_fma(w->r2, w->am, b->rad, w->r2, MPFR_RNDU);
    mpfr_add(w->r1, w->r1, w->r2, MPFR_RNDU);
    mpfr_add(acc->rad, acc->rad, w->r1, MPFR_RNDU);
    mpfr_set(acc->mid, w->hi, MPFR_RNDN);
}

static inline void mb_div(mb_t *r, const mb_t *a, const mb_t *b) {
    mb_ws_ensure();
    mb_to_iv(&g_mb_ws.civ[0], a);
    mb_to_iv(&g_mb_ws.civ[1], b);
    iv_div(&g_mb_ws.civ[2], &g_mb_ws.civ[0], &g_mb_ws.civ[1]);
    mb_from_iv(r, &g_mb_ws.civ[2]);
}

static inline void mb_sqrt(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_to_iv(&g_mb_ws.civ[0], a);
    iv_sqrt(&g_mb_ws.civ[1], &g_mb_ws.civ[0]);
    mb_from_iv(r, &g_mb_ws.civ[1]);
}

static inline void mb_exp(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_to_iv(&g_mb_ws.civ[0], a);
    iv_exp(&g_mb_ws.civ[1], &g_mb_ws.civ[0]);
    mb_from_iv(r, &g_mb_ws.civ[1]);
}

static inline void mb_log(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_to_iv(&g_mb_ws.civ[0], a);
    iv_log(&g_mb_ws.civ[1], &g_mb_ws.civ[0]);
    mb_from_iv(r, &g_mb_ws.civ[1]);
}

/* |sin(x) - sin(mid)| <= |x - mid| <= rad for all real x */
static inline void mb_sin(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_check(a, "mb_sin");
    mpfr_sin(g_mb_ws.lo, a->mid, MPFR_RNDD);
    mpfr_sin(g_mb_ws.hi, a->mid, MPFR_RNDU);
    mpfr_sub(g_mb_ws.t1, g_mb_ws.hi, g_mb_ws.lo, MPFR_RNDU);
    mpfr_set(g_mb_ws.r1, g_mb_ws.t1, MPFR_RNDU);
    mpfr_add(r->rad, g_mb_ws.r1, a->rad, MPFR_RNDU);
    mpfr_set(r->mid, g_mb_ws.hi, MPFR_RNDN);
}

/* |cos(x) - cos(mid)| <= |x - mid| <= rad for all real x */
static inline void mb_cos(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_check(a, "mb_cos");
    mpfr_cos(g_mb_ws.lo, a->mid, MPFR_RNDD);
    mpfr_cos(g_mb_ws.hi, a->mid, MPFR_RNDU);
    mpfr_sub(g_mb_ws.t1, g_mb_ws.hi, g_mb_ws.lo, MPFR_RNDU);
    mpfr_set(g_mb_ws.r1, g_mb_ws.t1, MPFR_RNDU);
    mpfr_add(r->rad, g_mb_ws.r1, a->rad, MPFR_RNDU);
    mpfr_set(r->mid, g_mb_ws.hi, MPFR_RNDN);
}

static inline void mb_sinh(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_to_iv(&g_mb_ws.civ[0], a);
    mpfr_sinh(g_mb_ws.civ[1].lo, g_mb_ws.civ[0].lo, MPFR_RNDD);
    mpfr_sinh(g_mb_ws.civ[1].hi, g_mb_ws.civ[0].hi, MPFR_RNDU);
    mb_from_iv(r, &g_mb_ws.civ[1]);
}

static inline void mb_cosh(mb_t *r, const mb_t *a) {
    mb_t ep, em, na, s, two;
    mb_init(&ep); mb_init(&em); mb_init(&na); mb_init(&s); mb_init(&two);
    mb_exp(&ep, a);
    mb_neg(&na, a);
    mb_exp(&em, &na);
    mb_add(&s, &ep, &em);
    mb_set_si(&two, 2);
    mb_div(r, &s, &two);
    mb_clear(&ep); mb_clear(&em); mb_clear(&na); mb_clear(&s); mb_clear(&two);
}

/* Zero-radius upward point ball [ub, ub] with ub >= sup(a) */
static inline void mb_up_point(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_check(a, "mb_up_point");
    mpfr_add(g_mb_ws.hi, a->mid, a->rad, MPFR_RNDU);
    mpfr_set(r->mid, g_mb_ws.hi, MPFR_RNDU);
    mpfr_set_si(r->rad, 0, MPFR_RNDU);
}

/* Zero-radius point ball >= sup(|a|) */
static inline void mb_abs_up(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_check(a, "mb_abs_up");
    mpfr_abs(g_mb_ws.t1, a->mid, MPFR_RNDU);
    mpfr_add(r->mid, g_mb_ws.t1, a->rad, MPFR_RNDU);
    mpfr_set_si(r->rad, 0, MPFR_RNDU);
}

/* Zero-radius point ball <= inf(|a|) (>= 0) */
static inline void mb_abs_lo(mb_t *r, const mb_t *a) {
    mb_ws_ensure();
    mb_check(a, "mb_abs_lo");
    mpfr_abs(g_mb_ws.t1, a->mid, MPFR_RNDD);
    mpfr_sub(g_mb_ws.t2, g_mb_ws.t1, a->rad, MPFR_RNDD);
    if (mpfr_sgn(g_mb_ws.t2) <= 0) {
        mpfr_set_si(r->mid, 0, MPFR_RNDD);
    } else {
        mpfr_set(r->mid, g_mb_ws.t2, MPFR_RNDD);
    }
    mpfr_set_si(r->rad, 0, MPFR_RNDU);
}

/* Strict certified inequalities: mb_gt_zero(a) <=> inf(a) > 0; mb_gt_strict(a,b) <=> inf(a) > sup(b) */
static inline int mb_gt_zero(const mb_t *a) {
    mb_ws_ensure();
    mb_check(a, "mb_gt_zero");
    mpfr_sub(g_mb_ws.lo, a->mid, a->rad, MPFR_RNDD);
    return mpfr_sgn(g_mb_ws.lo) > 0;
}

static inline int mb_gt_strict(const mb_t *a, const mb_t *b) {
    mb_ws_ensure();
    mb_check(a, "mb_gt_strict a");
    mb_check(b, "mb_gt_strict b");
    mpfr_sub(g_mb_ws.lo, a->mid, a->rad, MPFR_RNDD);
    mpfr_add(g_mb_ws.hi, b->mid, b->rad, MPFR_RNDU);
    return mpfr_greater_p(g_mb_ws.lo, g_mb_ws.hi);
}

/* Certified non-strict inequality: mb_le_cert(a, b) <=> sup(a) <= inf(b). */
static inline int mb_le_cert(const mb_t *a, const mb_t *b) {
    mb_ws_ensure();
    mb_check(a, "mb_le_cert a");
    mb_check(b, "mb_le_cert b");
    mpfr_add(g_mb_ws.hi, a->mid, a->rad, MPFR_RNDU);
    mpfr_sub(g_mb_ws.lo, b->mid, b->rad, MPFR_RNDD);
    return mpfr_lessequal_p(g_mb_ws.hi, g_mb_ws.lo);
}

/* Outward-rounded interval min and max of two balls (always sound even when balls overlap) */
static inline void mb_min(mb_t *r, const mb_t *a, const mb_t *b) {
    mb_ws_ensure();
    mb_to_iv(&g_mb_ws.civ[0], a);
    mb_to_iv(&g_mb_ws.civ[1], b);
    mpfr_min(g_mb_ws.civ[2].lo, g_mb_ws.civ[0].lo, g_mb_ws.civ[1].lo, MPFR_RNDD);
    mpfr_min(g_mb_ws.civ[2].hi, g_mb_ws.civ[0].hi, g_mb_ws.civ[1].hi, MPFR_RNDU);
    mb_from_iv(r, &g_mb_ws.civ[2]);
}

static inline void mb_max(mb_t *r, const mb_t *a, const mb_t *b) {
    mb_ws_ensure();
    mb_to_iv(&g_mb_ws.civ[0], a);
    mb_to_iv(&g_mb_ws.civ[1], b);
    mpfr_max(g_mb_ws.civ[2].lo, g_mb_ws.civ[0].lo, g_mb_ws.civ[1].lo, MPFR_RNDD);
    mpfr_max(g_mb_ws.civ[2].hi, g_mb_ws.civ[0].hi, g_mb_ws.civ[1].hi, MPFR_RNDU);
    mb_from_iv(r, &g_mb_ws.civ[2]);
}

/* Complex ball helpers */
static inline void mcb_init(mcb_t *z) { mb_init(&z->re); mb_init(&z->im); }
static inline void mcb_clear(mcb_t *z) { mb_clear(&z->re); mb_clear(&z->im); }
static inline void mcb_set(mcb_t *r, const mcb_t *a) { mb_set(&r->re, &a->re); mb_set(&r->im, &a->im); }

static inline void mcb_add(mcb_t *r, const mcb_t *a, const mcb_t *b) {
    mb_add(&r->re, &a->re, &b->re);
    mb_add(&r->im, &a->im, &b->im);
}

static inline void mcb_sub(mcb_t *r, const mcb_t *a, const mcb_t *b) {
    mb_sub(&r->re, &a->re, &b->re);
    mb_sub(&r->im, &a->im, &b->im);
}

static inline void mcb_mul(mcb_t *r, const mcb_t *a, const mcb_t *b) {
    mb_ws_ensure();
    mb_mul(&g_mb_ws.cb[0], &a->re, &b->re);
    mb_mul(&g_mb_ws.cb[1], &a->im, &b->im);
    mb_mul(&g_mb_ws.cb[2], &a->re, &b->im);
    mb_mul(&g_mb_ws.cb[3], &a->im, &b->re);
    mb_sub(&g_mb_ws.cb[4], &g_mb_ws.cb[0], &g_mb_ws.cb[1]);
    mb_add(&g_mb_ws.cb[5], &g_mb_ws.cb[2], &g_mb_ws.cb[3]);
    mb_set(&r->re, &g_mb_ws.cb[4]);
    mb_set(&r->im, &g_mb_ws.cb[5]);
}

static inline void mcb_div(mcb_t *r, const mcb_t *a, const mcb_t *b) {
    mb_ws_ensure();
    mb_mul(&g_mb_ws.cb[0], &b->re, &b->re);
    mb_mul(&g_mb_ws.cb[1], &b->im, &b->im);
    mb_add(&g_mb_ws.cb[2], &g_mb_ws.cb[0], &g_mb_ws.cb[1]);
    mb_mul(&g_mb_ws.cb[3], &a->re, &b->re);
    mb_mul(&g_mb_ws.cb[4], &a->im, &b->im);
    mb_add(&g_mb_ws.cb[5], &g_mb_ws.cb[3], &g_mb_ws.cb[4]);
    mb_mul(&g_mb_ws.cb[3], &a->im, &b->re);
    mb_mul(&g_mb_ws.cb[4], &a->re, &b->im);
    mb_sub(&g_mb_ws.cb[6], &g_mb_ws.cb[3], &g_mb_ws.cb[4]);
    mb_div(&g_mb_ws.cb[7], &g_mb_ws.cb[5], &g_mb_ws.cb[2]);
    mb_div(&g_mb_ws.cb[8], &g_mb_ws.cb[6], &g_mb_ws.cb[2]);
    mb_set(&r->re, &g_mb_ws.cb[7]);
    mb_set(&r->im, &g_mb_ws.cb[8]);
}

static inline void mcb_exp(mcb_t *r, const mcb_t *a) {
    mb_ws_ensure();
    mb_exp(&g_mb_ws.cb[0], &a->re);
    mb_cos(&g_mb_ws.cb[1], &a->im);
    mb_sin(&g_mb_ws.cb[2], &a->im);
    mb_mul(&r->re, &g_mb_ws.cb[0], &g_mb_ws.cb[1]);
    mb_mul(&r->im, &g_mb_ws.cb[0], &g_mb_ws.cb[2]);
}

static inline void mcb_abs_up(mb_t *r, const mcb_t *a) {
    mb_ws_ensure();
    mb_abs_up(&g_mb_ws.cb[0], &a->re);
    mb_abs_up(&g_mb_ws.cb[1], &a->im);
    mb_mul(&g_mb_ws.cb[2], &g_mb_ws.cb[0], &g_mb_ws.cb[0]);
    mb_mul(&g_mb_ws.cb[3], &g_mb_ws.cb[1], &g_mb_ws.cb[1]);
    mb_add(&g_mb_ws.cb[4], &g_mb_ws.cb[2], &g_mb_ws.cb[3]);
    mb_sqrt(r, &g_mb_ws.cb[4]);
    mb_up_point(r, r);
}

static inline void mcb_abs_lo(mb_t *r, const mcb_t *a) {
    mb_ws_ensure();
    mb_abs_lo(&g_mb_ws.cb[0], &a->re);
    mb_abs_lo(&g_mb_ws.cb[1], &a->im);
    mb_mul(&g_mb_ws.cb[2], &g_mb_ws.cb[0], &g_mb_ws.cb[0]);
    mb_mul(&g_mb_ws.cb[3], &g_mb_ws.cb[1], &g_mb_ws.cb[1]);
    mb_add(&g_mb_ws.cb[4], &g_mb_ws.cb[2], &g_mb_ws.cb[3]);
    mb_to_iv(&g_mb_ws.civ[0], &g_mb_ws.cb[4]);
    if (mpfr_sgn(g_mb_ws.civ[0].lo) <= 0) {
        mb_set_si(r, 0);
    } else {
        mpfr_sqrt(r->mid, g_mb_ws.civ[0].lo, MPFR_RNDD);
        mpfr_set_si(r->rad, 0, MPFR_RNDU);
    }
}

/*
 * Fast 192-bit outward-rounded dot product out = sum_{i=0}^{n-1} a[i*sa] * b[i*sb].
 * Uses directed MPFR_RNDD / MPFR_RNDU FMA on midpoints plus outward-rounded MPFR_RNDU
 * radius accumulation: |delta_i * mu_i + (m_i + delta_i) * eta_i| <= r_i*|mu_i| + (|m_i|+r_i)*rho_i.
 */
static inline void mb_dot_balls(mb_t *out, int n,
                                const mb_t *a, int sa,
                                const mb_t *b, int sb) {
    mb_ws_t *w = mb_ws_get();
    mpfr_set_si(w->lo, 0, MPFR_RNDD);
    mpfr_set_si(w->hi, 0, MPFR_RNDU);
    mpfr_set_si(w->r1, 0, MPFR_RNDU); /* max_i a_i.rad */
    mpfr_set_si(w->r2, 0, MPFR_RNDU); /* sum_i |b_i.mid| (only when a_i.rad != 0) */
    mpfr_set_si(w->r3, 0, MPFR_RNDU);
    for (int i = 0; i < n; i++) {
        const mb_t *bi = &b[i * sb];
        if (mpfr_zero_p(bi->mid) && mpfr_zero_p(bi->rad)) continue;
        const mb_t *ai = &a[i * sa];
        if (mpfr_zero_p(ai->mid) && mpfr_zero_p(ai->rad)) continue;
        mpfr_fma(w->lo, ai->mid, bi->mid, w->lo, MPFR_RNDD);
        mpfr_fma(w->hi, ai->mid, bi->mid, w->hi, MPFR_RNDU);
        if (!mpfr_zero_p(ai->rad)) {
            if (mpfr_greater_p(ai->rad, w->r1)) mpfr_set(w->r1, ai->rad, MPFR_RNDU);
            mpfr_abs(w->bm, bi->mid, MPFR_RNDU);
            mpfr_add(w->r2, w->r2, w->bm, MPFR_RNDU);
        }
        if (!mpfr_zero_p(bi->rad)) {
            mpfr_abs(w->am, ai->mid, MPFR_RNDU);
            mpfr_add(w->am, w->am, ai->rad, MPFR_RNDU);
            mpfr_fma(w->r3, w->am, bi->rad, w->r3, MPFR_RNDU);
        }
    }
    if (!mpfr_zero_p(w->r1)) mpfr_fma(w->r3, w->r1, w->r2, w->r3, MPFR_RNDU);
    mpfr_sub(w->civ[0].lo, w->lo, w->r3, MPFR_RNDD);
    mpfr_add(w->civ[0].hi, w->hi, w->r3, MPFR_RNDU);
    mb_from_iv(out, &w->civ[0]);
}

#endif /* G2_MPFR_BALL_H */
