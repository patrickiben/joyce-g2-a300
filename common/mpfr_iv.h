#ifndef G2_MPFR_IV_H
#define G2_MPFR_IV_H

/*
 * Audited Outward-Rounded MPFR Interval Arithmetic Header (Zero-Shortcut).
 * Compile with: clang -O3 -Wall -Wextra -Werror -I/opt/homebrew/include ... -L/opt/homebrew/lib -lmpfr -lgmp
 * NEVER compile with -ffast-math.
 */

#include <ctype.h>
#include <errno.h>
#include <gmp.h>
#include <limits.h>
#include <mpfr.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef IV_PREC
#define IV_PREC 192
#endif

typedef struct {
    mpfr_t lo;
    mpfr_t hi;
} iv_t;

static inline void iv_require(int cond, const char *msg) {
    if (!cond) {
        fprintf(stderr, "FATAL INTERVAL INVARIANT FAILURE: %s\n", msg);
        exit(2);
    }
}

static inline void iv_check(const iv_t *x, const char *ctx) {
    iv_require(mpfr_number_p(x->lo) && mpfr_number_p(x->hi), ctx);
    iv_require(mpfr_lessequal_p(x->lo, x->hi), ctx);
}

/* Leaves MPFR default NaN (zero silent zero-initialization) so any read before write fails loud in iv_check. */
static inline void iv_init(iv_t *x) {
    mpfr_init2(x->lo, IV_PREC);
    mpfr_init2(x->hi, IV_PREC);
}

static inline void iv_clear(iv_t *x) {
    mpfr_clear(x->lo);
    mpfr_clear(x->hi);
}

static inline void iv_set(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_set input");
    mpfr_set(r->lo, a->lo, MPFR_RNDD);
    mpfr_set(r->hi, a->hi, MPFR_RNDU);
}

static inline void iv_set_si(iv_t *r, long v) {
    mpfr_set_si(r->lo, v, MPFR_RNDD);
    mpfr_set_si(r->hi, v, MPFR_RNDU);
}

static inline void iv_set_q(iv_t *r, const mpq_t q) {
    mpfr_set_q(r->lo, q, MPFR_RNDD);
    mpfr_set_q(r->hi, q, MPFR_RNDU);
    iv_check(r, "iv_set_q");
}

static inline void iv_set_frac_si(iv_t *r, long num, long den) {
    iv_require(den > 0, "iv_set_frac_si den > 0");
    mpq_t q;
    mpq_init(q);
    mpq_set_si(q, num, (unsigned long)den);
    mpq_canonicalize(q);
    iv_set_q(r, q);
    mpq_clear(q);
}

/* Parse exact rational string: "a/b", "1.2345", ".0498", "-1e-6", "3.5e-4" into exact mpq_t.
 * Fails closed on empty tokens, embedded/trailing garbage, invalid signs, or exponent overflow. */
static inline void mpq_set_exact_str(mpq_t q, const char *s) {
    iv_require(s != NULL, "mpq_set_exact_str NULL");
    while (isspace((unsigned char)*s)) s++;
    iv_require(*s != '\0', "mpq_set_exact_str empty");
    const char *slash = strchr(s, '/');
    if (slash) {
        iv_require(strchr(slash + 1, '/') == NULL, "duplicate slash");
        size_t nlen = (size_t)(slash - s);
        iv_require(nlen > 0, "empty rational num");
        const char *p = s;
        if (*p == '+' || *p == '-') {
            p++;
            iv_require(p < slash, "sign-only rational num");
        }
        while (p < slash) {
            iv_require(isdigit((unsigned char)*p), "invalid char in rational num");
            p++;
        }
        const char *dstart = slash + 1;
        iv_require(*dstart != '\0', "empty rational den");
        const char *dend = dstart;
        if (*dend == '+') dend++;
        iv_require(isdigit((unsigned char)*dend), "invalid rational den start");
        while (isdigit((unsigned char)*dend)) dend++;
        const char *trail = dend;
        while (*trail) {
            iv_require(isspace((unsigned char)*trail), "trailing garbage after rational");
            trail++;
        }
        size_t dlen = (size_t)(dend - dstart);
        char *nbuf = (char *)malloc(nlen + 1);
        char *dbuf = (char *)malloc(dlen + 1);
        iv_require(nbuf != NULL && dbuf != NULL, "malloc");
        memcpy(nbuf, s, nlen);
        nbuf[nlen] = '\0';
        memcpy(dbuf, dstart, dlen);
        dbuf[dlen] = '\0';
        mpz_t num, den;
        mpz_init(num);
        mpz_init(den);
        iv_require(mpz_set_str(num, nbuf, 10) == 0, "mpz_set_str num");
        iv_require(mpz_set_str(den, dbuf, 10) == 0, "mpz_set_str den");
        iv_require(mpz_sgn(den) > 0, "rational den > 0");
        mpq_set_num(q, num);
        mpq_set_den(q, den);
        mpq_canonicalize(q);
        mpz_clear(num);
        mpz_clear(den);
        free(nbuf);
        free(dbuf);
        return;
    }
    int neg = 0;
    if (*s == '-') { neg = 1; s++; }
    else if (*s == '+') { s++; }
    size_t len = strlen(s);
    char *digits = (char *)malloc(len + 2);
    iv_require(digits != NULL, "malloc digits");
    size_t di = 0;
    int seen_dot = 0;
    long frac_digits = 0;
    long exp10 = 0;
    while (*s && !isspace((unsigned char)*s)) {
        if (*s == '.') {
            iv_require(!seen_dot, "duplicate dot");
            seen_dot = 1;
            s++;
        } else if (*s == 'e' || *s == 'E') {
            s++;
            iv_require(*s != '\0' && !isspace((unsigned char)*s), "empty exponent");
            char *endp = NULL;
            errno = 0;
            exp10 = strtol(s, &endp, 10);
            iv_require(endp != s && errno != ERANGE, "bad exponent");
            s = endp;
            break;
        } else {
            iv_require(isdigit((unsigned char)*s), "invalid digit");
            digits[di++] = *s++;
            if (seen_dot) {
                iv_require(frac_digits < 1000000L, "frac_digits overflow");
                frac_digits++;
            }
        }
    }
    while (*s) {
        iv_require(isspace((unsigned char)*s), "trailing garbage after decimal");
        s++;
    }
    iv_require(di > 0, "empty decimal");
    iv_require(exp10 > -1000000L && exp10 < 1000000L, "exponent range");
    digits[di] = '\0';
    mpz_t num, den, p10;
    mpz_init(num);
    mpz_init_set_ui(den, 1);
    mpz_init(p10);
    iv_require(mpz_set_str(num, digits, 10) == 0, "mpz_set_str dec");
    if (neg) mpz_neg(num, num);
    long net_exp = exp10 - frac_digits;
    if (net_exp >= 0) {
        mpz_ui_pow_ui(p10, 10, (unsigned long)net_exp);
        mpz_mul(num, num, p10);
    } else {
        mpz_ui_pow_ui(den, 10, (unsigned long)(-net_exp));
    }
    mpq_set_num(q, num);
    mpq_set_den(q, den);
    mpq_canonicalize(q);
    mpz_clear(num);
    mpz_clear(den);
    mpz_clear(p10);
    free(digits);
}

/* Exact acceptance predicates comparing outward-rounded MPFR endpoints against exact mpq_t caps/floors. */
static inline void iv_require_le_exact(const iv_t *x, const char *cap_str, const char *msg) {
    iv_check(x, msg);
    mpq_t cap_q;
    mpq_init(cap_q);
    mpq_set_exact_str(cap_q, cap_str);
    int ok = (mpfr_cmp_q(x->hi, cap_q) <= 0);
    mpq_clear(cap_q);
    iv_require(ok, msg);
}

static inline void iv_require_lt_exact(const iv_t *x, const char *cap_str, const char *msg) {
    iv_check(x, msg);
    mpq_t cap_q;
    mpq_init(cap_q);
    mpq_set_exact_str(cap_q, cap_str);
    int ok = (mpfr_cmp_q(x->hi, cap_q) < 0);
    mpq_clear(cap_q);
    iv_require(ok, msg);
}

static inline void iv_require_ge_exact(const iv_t *x, const char *floor_str, const char *msg) {
    iv_check(x, msg);
    mpq_t fl_q;
    mpq_init(fl_q);
    mpq_set_exact_str(fl_q, floor_str);
    int ok = (mpfr_cmp_q(x->lo, fl_q) >= 0);
    mpq_clear(fl_q);
    iv_require(ok, msg);
}

static inline void iv_set_str(iv_t *r, const char *s) {
    mpq_t q;
    mpq_init(q);
    mpq_set_exact_str(q, s);
    iv_set_q(r, q);
    mpq_clear(q);
}

static inline void iv_pi(iv_t *r) {
    mpfr_const_pi(r->lo, MPFR_RNDD);
    mpfr_const_pi(r->hi, MPFR_RNDU);
    iv_check(r, "iv_pi");
}

static inline void iv_neg(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_neg");
    mpfr_t tmp;
    mpfr_init2(tmp, IV_PREC);
    mpfr_neg(tmp, a->hi, MPFR_RNDD);
    mpfr_neg(r->hi, a->lo, MPFR_RNDU);
    mpfr_set(r->lo, tmp, MPFR_RNDD);
    mpfr_clear(tmp);
}

static inline void iv_add(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_check(a, "iv_add a");
    iv_check(b, "iv_add b");
    mpfr_add(r->lo, a->lo, b->lo, MPFR_RNDD);
    mpfr_add(r->hi, a->hi, b->hi, MPFR_RNDU);
    iv_check(r, "iv_add out");
}

static inline void iv_sub(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_check(a, "iv_sub a");
    iv_check(b, "iv_sub b");
    mpfr_t tlo, thi;
    mpfr_init2(tlo, IV_PREC);
    mpfr_init2(thi, IV_PREC);
    mpfr_sub(tlo, a->lo, b->hi, MPFR_RNDD);
    mpfr_sub(thi, a->hi, b->lo, MPFR_RNDU);
    mpfr_set(r->lo, tlo, MPFR_RNDD);
    mpfr_set(r->hi, thi, MPFR_RNDU);
    mpfr_clear(tlo);
    mpfr_clear(thi);
    iv_check(r, "iv_sub out");
}

static inline void iv_mul(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_check(a, "iv_mul a");
    iv_check(b, "iv_mul b");
    mpfr_t p[4], q[4];
    for (int i = 0; i < 4; i++) {
        mpfr_init2(p[i], IV_PREC);
        mpfr_init2(q[i], IV_PREC);
    }
    mpfr_mul(p[0], a->lo, b->lo, MPFR_RNDD); mpfr_mul(q[0], a->lo, b->lo, MPFR_RNDU);
    mpfr_mul(p[1], a->lo, b->hi, MPFR_RNDD); mpfr_mul(q[1], a->lo, b->hi, MPFR_RNDU);
    mpfr_mul(p[2], a->hi, b->lo, MPFR_RNDD); mpfr_mul(q[2], a->hi, b->lo, MPFR_RNDU);
    mpfr_mul(p[3], a->hi, b->hi, MPFR_RNDD); mpfr_mul(q[3], a->hi, b->hi, MPFR_RNDU);
    mpfr_set(r->lo, p[0], MPFR_RNDD);
    mpfr_set(r->hi, q[0], MPFR_RNDU);
    for (int i = 1; i < 4; i++) {
        if (mpfr_less_p(p[i], r->lo)) mpfr_set(r->lo, p[i], MPFR_RNDD);
        if (mpfr_greater_p(q[i], r->hi)) mpfr_set(r->hi, q[i], MPFR_RNDU);
    }
    for (int i = 0; i < 4; i++) {
        mpfr_clear(p[i]);
        mpfr_clear(q[i]);
    }
    iv_check(r, "iv_mul out");
}

static inline void iv_div(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_check(a, "iv_div a");
    iv_check(b, "iv_div b");
    iv_require(mpfr_sgn(b->lo) > 0 || mpfr_sgn(b->hi) < 0, "iv_div by interval containing zero");
    mpfr_t p[4], q[4];
    for (int i = 0; i < 4; i++) {
        mpfr_init2(p[i], IV_PREC);
        mpfr_init2(q[i], IV_PREC);
    }
    mpfr_div(p[0], a->lo, b->lo, MPFR_RNDD); mpfr_div(q[0], a->lo, b->lo, MPFR_RNDU);
    mpfr_div(p[1], a->lo, b->hi, MPFR_RNDD); mpfr_div(q[1], a->lo, b->hi, MPFR_RNDU);
    mpfr_div(p[2], a->hi, b->lo, MPFR_RNDD); mpfr_div(q[2], a->hi, b->lo, MPFR_RNDU);
    mpfr_div(p[3], a->hi, b->hi, MPFR_RNDD); mpfr_div(q[3], a->hi, b->hi, MPFR_RNDU);
    mpfr_set(r->lo, p[0], MPFR_RNDD);
    mpfr_set(r->hi, q[0], MPFR_RNDU);
    for (int i = 1; i < 4; i++) {
        if (mpfr_less_p(p[i], r->lo)) mpfr_set(r->lo, p[i], MPFR_RNDD);
        if (mpfr_greater_p(q[i], r->hi)) mpfr_set(r->hi, q[i], MPFR_RNDU);
    }
    for (int i = 0; i < 4; i++) {
        mpfr_clear(p[i]);
        mpfr_clear(q[i]);
    }
    iv_check(r, "iv_div out");
}

static inline void iv_sqr(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_sqr");
    mpfr_t tlo, thi, a2, b2;
    mpfr_init2(tlo, IV_PREC); mpfr_init2(thi, IV_PREC);
    mpfr_init2(a2, IV_PREC);  mpfr_init2(b2, IV_PREC);
    if (mpfr_sgn(a->lo) >= 0) {
        mpfr_mul(tlo, a->lo, a->lo, MPFR_RNDD);
        mpfr_mul(thi, a->hi, a->hi, MPFR_RNDU);
    } else if (mpfr_sgn(a->hi) <= 0) {
        mpfr_mul(tlo, a->hi, a->hi, MPFR_RNDD);
        mpfr_mul(thi, a->lo, a->lo, MPFR_RNDU);
    } else {
        mpfr_set_si(tlo, 0, MPFR_RNDD);
        mpfr_mul(a2, a->lo, a->lo, MPFR_RNDU);
        mpfr_mul(b2, a->hi, a->hi, MPFR_RNDU);
        mpfr_max(thi, a2, b2, MPFR_RNDU);
    }
    mpfr_set(r->lo, tlo, MPFR_RNDD);
    mpfr_set(r->hi, thi, MPFR_RNDU);
    mpfr_clear(tlo); mpfr_clear(thi); mpfr_clear(a2); mpfr_clear(b2);
}

static inline void iv_sqrt(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_sqrt");
    iv_require(mpfr_sgn(a->lo) >= 0, "iv_sqrt negative lower bound");
    mpfr_sqrt(r->lo, a->lo, MPFR_RNDD);
    mpfr_sqrt(r->hi, a->hi, MPFR_RNDU);
    iv_check(r, "iv_sqrt out");
}

static inline void iv_exp(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_exp");
    mpfr_exp(r->lo, a->lo, MPFR_RNDD);
    mpfr_exp(r->hi, a->hi, MPFR_RNDU);
    iv_check(r, "iv_exp out");
}

static inline void iv_log(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_log");
    iv_require(mpfr_sgn(a->lo) > 0, "iv_log nonpositive lower bound");
    mpfr_log(r->lo, a->lo, MPFR_RNDD);
    mpfr_log(r->hi, a->hi, MPFR_RNDU);
    iv_check(r, "iv_log out");
}

/* acos is strictly decreasing on [-1, 1] */
static inline void iv_acos(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_acos");
    iv_require(mpfr_cmp_si(a->lo, -1) >= 0 && mpfr_cmp_si(a->hi, 1) <= 0, "iv_acos domain");
    mpfr_t tlo, thi;
    mpfr_init2(tlo, IV_PREC); mpfr_init2(thi, IV_PREC);
    mpfr_acos(tlo, a->hi, MPFR_RNDD);
    mpfr_acos(thi, a->lo, MPFR_RNDU);
    mpfr_set(r->lo, tlo, MPFR_RNDD);
    mpfr_set(r->hi, thi, MPFR_RNDU);
    mpfr_clear(tlo); mpfr_clear(thi);
    iv_check(r, "iv_acos out");
}

static inline void iv_pow_ui(iv_t *r, const iv_t *a, unsigned long n) {
    iv_check(a, "iv_pow_ui");
    if (n == 0) { iv_set_si(r, 1); return; }
    if (n == 1) { iv_set(r, a); return; }
    if (n == 2) { iv_sqr(r, a); return; }
    if (mpfr_sgn(a->lo) >= 0) {
        mpfr_pow_ui(r->lo, a->lo, n, MPFR_RNDD);
        mpfr_pow_ui(r->hi, a->hi, n, MPFR_RNDU);
        return;
    }
    iv_t acc, base;
    iv_init(&acc); iv_init(&base);
    iv_set_si(&acc, 1); iv_set(&base, a);
    unsigned long e = n;
    while (e > 0) {
        if (e & 1UL) iv_mul(&acc, &acc, &base);
        e >>= 1;
        if (e > 0) iv_sqr(&base, &base);
    }
    iv_set(r, &acc);
    iv_clear(&acc); iv_clear(&base);
}

/* Exact union [min(a.lo, b.lo), max(a.hi, b.hi)] */
static inline void iv_union(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_check(a, "iv_union a");
    iv_check(b, "iv_union b");
    mpfr_min(r->lo, a->lo, b->lo, MPFR_RNDD);
    mpfr_max(r->hi, a->hi, b->hi, MPFR_RNDU);
}

/* Pointwise max(a, b) on intervals: [max(a.lo,b.lo), max(a.hi,b.hi)] */
static inline void iv_max(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_check(a, "iv_max a");
    iv_check(b, "iv_max b");
    mpfr_max(r->lo, a->lo, b->lo, MPFR_RNDD);
    mpfr_max(r->hi, a->hi, b->hi, MPFR_RNDU);
}

/* Pointwise min(a, b) on intervals: [min(a.lo,b.lo), min(a.hi,b.hi)] */
static inline void iv_min(iv_t *r, const iv_t *a, const iv_t *b) {
    iv_check(a, "iv_min a");
    iv_check(b, "iv_min b");
    mpfr_min(r->lo, a->lo, b->lo, MPFR_RNDD);
    mpfr_min(r->hi, a->hi, b->hi, MPFR_RNDU);
}

/* Certified upward-rounded scalar upper bound as an exact point interval [hi, hi] */
static inline void iv_up_point(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_up_point");
    mpfr_set(r->lo, a->hi, MPFR_RNDD);
    mpfr_set(r->hi, a->hi, MPFR_RNDU);
}

/* Certified downward-rounded scalar lower bound as an exact point interval [lo, lo] */
static inline void iv_lo_point(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_lo_point");
    mpfr_set(r->lo, a->lo, MPFR_RNDD);
    mpfr_set(r->hi, a->lo, MPFR_RNDU);
}

/* Exact upward ceiling to `places` decimal digits (prints to buf) using exact mpz scaling. */
static inline void iv_format_ceil(const iv_t *x, int places, char *buf, size_t bufsz) {
    iv_check(x, "iv_format_ceil");
    /* Convert x->hi (exact binary floating-point m * 2^e) to exact mpq_t! */
    mpq_t q;
    mpz_t m, scale, num, rem;
    mpq_init(q); mpz_init(m); mpz_init(scale); mpz_init(num); mpz_init(rem);
    if (mpfr_zero_p(x->hi)) {
        mpq_set_ui(q, 0, 1);
    } else {
        mpfr_exp_t e = mpfr_get_z_2exp(m, x->hi);
        mpq_set_z(q, m);
        if (e >= 0) mpq_mul_2exp(q, q, (mp_bitcnt_t)e);
        else mpq_div_2exp(q, q, (mp_bitcnt_t)(-e));
    }
    mpz_ui_pow_ui(scale, 10, (unsigned long)places);
    mpz_mul(num, mpq_numref(q), scale);
    /* Ceiling division num / den */
    mpz_cdiv_q(num, num, mpq_denref(q));
    int neg = mpz_sgn(num) < 0;
    if (neg) mpz_neg(num, num);
    mpz_t ipart, fpart;
    mpz_init(ipart); mpz_init(fpart);
    mpz_tdiv_qr(ipart, fpart, num, scale);
    char *is = mpz_get_str(NULL, 10, ipart);
    char *fs = mpz_get_str(NULL, 10, fpart);
    size_t flen = strlen(fs);
    int pad = places - (int)flen;
    if (pad < 0) pad = 0;
    /* Format integer and fractional parts with exact zero padding (fail-loud, zero truncation) */
    size_t ilen = strlen(is);
    size_t need = (neg ? 1u : 0u) + ilen + 1u + (size_t)pad + flen + 1u;
    iv_require(need <= bufsz, "iv_format_ceil buffer");
    size_t off = 0;
    if (neg) buf[off++] = '-';
    memcpy(buf + off, is, ilen); off += ilen;
    buf[off++] = '.';
    if (pad > 0) {
        memset(buf + off, '0', (size_t)pad);
        off += (size_t)pad;
    }
    memcpy(buf + off, fs, flen); off += flen;
    buf[off] = '\0';
    free(is); free(fs);
    mpz_clear(ipart); mpz_clear(fpart);
    mpz_clear(m); mpz_clear(scale); mpz_clear(num); mpz_clear(rem);
    mpq_clear(q);
}

/* Format lower bound floored to `places` decimal digits. */
static inline void iv_format_floor(const iv_t *x, int places, char *buf, size_t bufsz) {
    iv_t nx;
    iv_init(&nx);
    iv_neg(&nx, x);
    /* floor(x.lo) = -ceil(-x.lo) = -ceil(nx.hi) */
    char tmp[128];
    iv_format_ceil(&nx, places, tmp, sizeof(tmp));
    if (tmp[0] == '-') {
        size_t len = strlen(tmp + 1);
        iv_require(len + 1u <= bufsz, "iv_format_floor buffer");
        memcpy(buf, tmp + 1, len + 1u);
    } else {
        int all_zero = 1;
        for (const char *p = tmp; *p; p++) {
            if (*p != '0' && *p != '.') { all_zero = 0; break; }
        }
        size_t len = strlen(tmp);
        size_t pre = all_zero ? 0u : 1u;
        iv_require(pre + len + 1u <= bufsz, "iv_format_floor buffer");
        if (!all_zero) buf[0] = '-';
        memcpy(buf + pre, tmp, len + 1u);
    }
    iv_clear(&nx);
}

/* Interval absolute value |a| = [min(|x|), max(|x|)] */
static inline void iv_abs(iv_t *r, const iv_t *a) {
    iv_check(a, "iv_abs");
    mpfr_t a1, a2, tlo, thi;
    mpfr_init2(a1, IV_PREC); mpfr_init2(a2, IV_PREC);
    mpfr_init2(tlo, IV_PREC); mpfr_init2(thi, IV_PREC);
    mpfr_abs(a1, a->lo, MPFR_RNDU);
    mpfr_abs(a2, a->hi, MPFR_RNDU);
    mpfr_max(thi, a1, a2, MPFR_RNDU);
    if (mpfr_sgn(a->lo) >= 0) {
        mpfr_set(tlo, a->lo, MPFR_RNDD);
    } else if (mpfr_sgn(a->hi) <= 0) {
        mpfr_neg(tlo, a->hi, MPFR_RNDD);
    } else {
        mpfr_set_si(tlo, 0, MPFR_RNDD);
    }
    mpfr_set(r->lo, tlo, MPFR_RNDD);
    mpfr_set(r->hi, thi, MPFR_RNDU);
    mpfr_clear(a1); mpfr_clear(a2); mpfr_clear(tlo); mpfr_clear(thi);
    iv_check(r, "iv_abs out");
}

/* Point upper bound [max(|a.lo|, |a.hi|), max(|a.lo|, |a.hi|)] */
static inline void iv_mag_up(iv_t *r, const iv_t *a) {
    iv_t ab;
    iv_init(&ab);
    iv_abs(&ab, a);
    iv_up_point(r, &ab);
    iv_clear(&ab);
}

/* Rigorous outward-rounded base^(p/q) for base > 0 */
static inline void iv_pow_frac_si(iv_t *r, const iv_t *base, long p, long q) {
    iv_require(q > 0 && mpfr_sgn(base->lo) > 0, "iv_pow_frac_si domain");
    iv_t lg, ex, tmp;
    iv_init(&lg); iv_init(&ex); iv_init(&tmp);
    iv_log(&lg, base);
    iv_set_frac_si(&ex, p, q);
    iv_mul(&tmp, &lg, &ex);
    iv_exp(r, &tmp);
    iv_clear(&lg); iv_clear(&ex); iv_clear(&tmp);
}

/* Print exact canonical rational string "num/den" equal to ceil(x->hi * 10^places) / 10^places,
 * guaranteed >= x->hi via exact mpfr_cmp_q self-check! */
static inline void iv_format_q_ceil(const iv_t *x, int places, char *buf, size_t bufsz) {
    iv_check(x, "iv_format_q_ceil");
    mpq_t q, qout;
    mpz_t m, scale, num;
    mpq_init(q); mpq_init(qout);
    mpz_init(m); mpz_init(scale); mpz_init(num);
    if (mpfr_zero_p(x->hi)) {
        mpq_set_ui(q, 0, 1);
    } else {
        mpfr_exp_t e = mpfr_get_z_2exp(m, x->hi);
        mpq_set_z(q, m);
        if (e >= 0) mpq_mul_2exp(q, q, (mp_bitcnt_t)e);
        else mpq_div_2exp(q, q, (mp_bitcnt_t)(-e));
    }
    mpz_ui_pow_ui(scale, 10, (unsigned long)places);
    mpz_mul(num, mpq_numref(q), scale);
    mpz_cdiv_q(num, num, mpq_denref(q));
    mpq_set_num(qout, num);
    mpq_set_den(qout, scale);
    mpq_canonicalize(qout);
    iv_require(mpfr_cmp_q(x->hi, qout) <= 0, "iv_format_q_ceil soundness");
    char *ns = mpz_get_str(NULL, 10, mpq_numref(qout));
    char *ds = mpz_get_str(NULL, 10, mpq_denref(qout));
    int n = snprintf(buf, bufsz, "%s/%s", ns, ds);
    iv_require(n > 0 && (size_t)n < bufsz, "iv_format_q_ceil buffer");
    free(ns); free(ds);
    mpz_clear(m); mpz_clear(scale); mpz_clear(num);
    mpq_clear(q); mpq_clear(qout);
}

#endif /* G2_MPFR_IV_H */
