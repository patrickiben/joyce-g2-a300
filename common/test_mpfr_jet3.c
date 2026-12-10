/*
 * Fast unit tests (< 1s) for common/mpfr_iv.h, common/mpfr_jet3.h, and common/mpfr_jet4.h.
 * Compile: clang -O3 -Wall -Wextra -Werror -std=c11 -I/opt/homebrew/include \
 *          common/test_mpfr_jet3.c -o /tmp/test_mpfr_jet3 -L/opt/homebrew/lib -lmpfr -lgmp
 */
#define _POSIX_C_SOURCE 200809L
#include "mpfr_jet4.h"

static void require_contains_str(const iv_t *x, const char *exact_str, const char *msg) {
    iv_check(x, msg);
    mpq_t q;
    mpq_init(q);
    mpq_set_exact_str(q, exact_str);
    int ok = (mpfr_cmp_q(x->lo, q) <= 0) && (mpfr_cmp_q(x->hi, q) >= 0);
    mpq_clear(q);
    iv_require(ok, msg);
}

int main(void) {
    /* 1. Exact polynomial & division check: f(x) = (1 + 2x^2) / (1 + x) at x = 1/2
     * Exact: f(1/2) = 1, f'(1/2) = 2/3, f''(1/2) = 16/9, f'''(1/2) = -32/9
     * Check: f(x) = 2x - 2 + 3/(1+x)
     *   f(1/2)   = 1 - 2 + 2 = 1
     *   f'(1/2)  = 2 - 3/(3/2)^2 = 2 - 4/3 = 2/3
     *   f''(1/2) = 6/(3/2)^3 = 6*8/27 = 16/9
     *   f'''(1/2)= -18/(3/2)^4 = -18*16/81 = -32/9
     */
    jet3_t xj, num, den, res, one, two, x2;
    jet3_init(&xj); jet3_init(&num); jet3_init(&den); jet3_init(&res);
    jet3_init(&one); jet3_init(&two); jet3_init(&x2);
    iv_t xval, d0, d1, d2, d3;
    iv_init(&xval); iv_init(&d0); iv_init(&d1); iv_init(&d2); iv_init(&d3);

    iv_set_frac_si(&xval, 1, 2);
    jet3_set_var(&xj, &xval);
    jet3_set_const_si(&one, 1);
    jet3_set_const_si(&two, 2);
    jet3_mul(&x2, &xj, &xj);
    jet3_mul(&num, &two, &x2);
    jet3_add(&num, &one, &num);
    jet3_add(&den, &one, &xj);
    jet3_div(&res, &num, &den);

    jet3_get_deriv(&d0, &res, 0); require_contains_str(&d0, "1", "div f(1/2)");
    jet3_get_deriv(&d1, &res, 1); require_contains_str(&d1, "2/3", "div f'(1/2)");
    jet3_get_deriv(&d2, &res, 2); require_contains_str(&d2, "16/9", "div f''(1/2)");
    jet3_get_deriv(&d3, &res, 3); require_contains_str(&d3, "-32/9", "div f'''(1/2)");

    /* 2. Exact fractional power check: f(x) = (x^2)^(1/2) = x at x = 3/2 */
    iv_set_frac_si(&xval, 3, 2);
    jet3_set_var(&xj, &xval);
    jet3_mul(&x2, &xj, &xj);
    jet3_sqrt(&res, &x2);
    jet3_get_deriv(&d0, &res, 0); require_contains_str(&d0, "3/2", "sqrt(x^2) d0");
    jet3_get_deriv(&d1, &res, 1); require_contains_str(&d1, "1", "sqrt(x^2) d1");
    jet3_get_deriv(&d2, &res, 2); require_contains_str(&d2, "0", "sqrt(x^2) d2");
    jet3_get_deriv(&d3, &res, 3); require_contains_str(&d3, "0", "sqrt(x^2) d3");

    /* 3. Exact 1/6 power check: ((1+x)^6)^(1/6) = 1+x at x = 1/3 */
    jet3_t p2, p3, p6;
    jet3_init(&p2); jet3_init(&p3); jet3_init(&p6);
    iv_set_frac_si(&xval, 1, 3);
    jet3_set_var(&xj, &xval);
    jet3_add(&den, &one, &xj);
    jet3_mul(&p2, &den, &den);
    jet3_mul(&p3, &p2, &den);
    jet3_mul(&p6, &p3, &p3);
    jet3_pow_frac_si(&res, &p6, 1, 6);
    jet3_get_deriv(&d0, &res, 0); require_contains_str(&d0, "4/3", "pow(1/6) d0");
    jet3_get_deriv(&d1, &res, 1); require_contains_str(&d1, "1", "pow(1/6) d1");
    jet3_get_deriv(&d2, &res, 2); require_contains_str(&d2, "0", "pow(1/6) d2");
    jet3_get_deriv(&d3, &res, 3); require_contains_str(&d3, "0", "pow(1/6) d3");

    /* 4. Exact exp check: exp(2x) at x = 0 -> (1, 2, 4, 8) */
    iv_set_si(&xval, 0);
    jet3_set_var(&xj, &xval);
    jet3_mul(&num, &two, &xj);
    jet3_exp(&res, &num);
    jet3_get_deriv(&d0, &res, 0); require_contains_str(&d0, "1", "exp(2x) d0");
    jet3_get_deriv(&d1, &res, 1); require_contains_str(&d1, "2", "exp(2x) d1");
    jet3_get_deriv(&d2, &res, 2); require_contains_str(&d2, "4", "exp(2x) d2");
    jet3_get_deriv(&d3, &res, 3); require_contains_str(&d3, "8", "exp(2x) d3");

    /* 5. Smooth step S(t) exact midpoint check at t = 1/2:
     * g(1/2) = 0 -> S(1/2) = 1/2; -g'(1/2) = 8 -> S'(1/2) = (1/4)*8 = 2;
     * S''(1/2) = 0 by antisymmetry; -g'''(1/2) = 6*(16+16) = 192;
     * S'''(1/2) = sigma'''(0)*8^3 + sigma'(0)*192 = (-1/8)*512 + (1/4)*192 = -64 + 48 = -16.
     */
    iv_set_frac_si(&xval, 1, 2);
    jet3_smooth_step_unit(&res, &xval);
    jet3_get_deriv(&d0, &res, 0); require_contains_str(&d0, "1/2", "S(1/2)");
    jet3_get_deriv(&d1, &res, 1); require_contains_str(&d1, "2", "S'(1/2)");
    jet3_get_deriv(&d2, &res, 2); require_contains_str(&d2, "0", "S''(1/2)");
    jet3_get_deriv(&d3, &res, 3); require_contains_str(&d3, "-16", "S'''(1/2)");

    /* 6. Endpoint touch check for S(t) on [0, 1/400] and [399/400, 1] (zero division by zero!) */
    iv_t iv_end; iv_init(&iv_end);
    mpfr_set_si(iv_end.lo, 0, MPFR_RNDD);
    iv_set_frac_si(&xval, 1, 400);
    mpfr_set(iv_end.hi, xval.hi, MPFR_RNDU);
    jet3_smooth_step_unit(&res, &iv_end);
    jet3_get_deriv(&d0, &res, 0); iv_require_le_exact(&d0, "1e-100", "S([0, 1/400]) <= 1e-100");
    jet3_get_deriv(&d3, &res, 3); iv_require_le_exact(&d3, "1e-100", "S'''([0, 1/400]) <= 1e-100");

    iv_set_frac_si(&xval, 399, 400);
    mpfr_set(iv_end.lo, xval.lo, MPFR_RNDD);
    mpfr_set_si(iv_end.hi, 1, MPFR_RNDU);
    jet3_smooth_step_unit(&res, &iv_end);
    jet3_get_deriv(&d0, &res, 0); iv_require_ge_exact(&d0, "0.999999999999999999", "S([399/400, 1]) ~ 1");
    jet3_get_deriv(&d1, &res, 1); iv_require_le_exact(&d1, "1e-100", "S'([399/400, 1]) <= 1e-100");

    /* 7. Smooth bump B(x) exact check at x = 0: B(0)=1, B'(0)=0, B''(0)=-2, B'''(0)=0
     * Check: B(x) = exp(-x^2/(1-x^2)) = 1 - x^2 + O(x^4) -> B''(0) = -2! */
    iv_set_si(&xval, 0);
    jet3_smooth_bump_unit(&res, &xval);
    jet3_get_deriv(&d0, &res, 0); require_contains_str(&d0, "1", "B(0)");
    jet3_get_deriv(&d1, &res, 1); require_contains_str(&d1, "0", "B'(0)");
    jet3_get_deriv(&d2, &res, 2); require_contains_str(&d2, "-2", "B''(0)");
    jet3_get_deriv(&d3, &res, 3); require_contains_str(&d3, "0", "B'''(0)");

    /* 8. Endpoint touch check for B(x) on [299/300, 1] (zero division by zero!) */
    iv_set_frac_si(&xval, 299, 300);
    mpfr_set(iv_end.lo, xval.lo, MPFR_RNDD);
    mpfr_set_si(iv_end.hi, 1, MPFR_RNDU);
    jet3_smooth_bump_unit(&res, &iv_end);
    jet3_get_deriv(&d0, &res, 0); iv_require_le_exact(&d0, "1e-50", "B([299/300, 1]) <= 1e-50");
    jet3_get_deriv(&d3, &res, 3); iv_require_le_exact(&d3, "1e-40", "B'''([299/300, 1]) <= 1e-40");

    /* 9. Chebyshev T_3(x) = 4x^3 - 3x at x = 1/2: T_3(1/2) = -1, T_3'(1/2) = 0, T_3''(1/2) = 12, T_3'''(1/2) = 24 */
    iv_t c[4];
    for (int i = 0; i < 4; i++) { iv_init(&c[i]); iv_set_si(&c[i], i == 3 ? 1 : 0); }
    iv_set_frac_si(&xval, 1, 2);
    jet3_chebyshev_unit(&res, &xval, c, 4);
    jet3_get_deriv(&d0, &res, 0); require_contains_str(&d0, "-1", "T_3(1/2)");
    jet3_get_deriv(&d1, &res, 1); require_contains_str(&d1, "0", "T_3'(1/2)");
    jet3_get_deriv(&d2, &res, 2); require_contains_str(&d2, "12", "T_3''(1/2)");
    jet3_get_deriv(&d3, &res, 3); require_contains_str(&d3, "24", "T_3'''(1/2)");
    for (int i = 0; i < 4; i++) iv_clear(&c[i]);

    /* 10. Order-4 jet4 checks: f(x) = (1 + x)^(-1/2) at x = 3 (1+x = 4):
     *   f(3) = 1/2, f'(3) = -1/16, f''(3) = 3/128, f'''(3) = -15/1024, f^(4)(3) = 105/8192
     *   => c[4] = f^(4)/24 = 35/65536, and jet4_deriv_to_jet3 gives c_deriv[3] = 4*c[4] = 35/16384.
     *   Also check jet4_smooth_step_unit at t = 1/2 (S^(4)(1/2) = 0 by antisymmetry) and endpoints [0, 1/400], [399/400, 1].
     */
    jet4_t x4, one4, u4, f4, s4;
    jet4_init(&x4); jet4_init(&one4); jet4_init(&u4); jet4_init(&f4); jet4_init(&s4);
    iv_set_si(&xval, 3);
    jet4_set_var(&x4, &xval);
    jet4_set_const_si(&one4, 1);
    jet4_add(&u4, &one4, &x4);
    jet4_pow_frac_si(&f4, &u4, -1, 2);
    require_contains_str(&f4.c[0], "1/2", "jet4 pow c0");
    require_contains_str(&f4.c[1], "-1/16", "jet4 pow c1");
    require_contains_str(&f4.c[2], "3/256", "jet4 pow c2");
    require_contains_str(&f4.c[3], "-5/2048", "jet4 pow c3");
    require_contains_str(&f4.c[4], "35/65536", "jet4 pow c4");
    jet4_deriv_to_jet3(&res, &f4);
    require_contains_str(&res.c[0], "-1/16", "jet4_deriv c0");
    require_contains_str(&res.c[3], "35/16384", "jet4_deriv c3");

    iv_set_frac_si(&xval, 1, 2);
    jet4_smooth_step_unit(&s4, &xval);
    require_contains_str(&s4.c[0], "1/2", "jet4 S(1/2) c0");
    require_contains_str(&s4.c[3], "-8/3", "jet4 S(1/2) c3 = -16/6");
    require_contains_str(&s4.c[4], "0", "jet4 S^(4)(1/2) == 0");

    mpfr_set_si(iv_end.lo, 0, MPFR_RNDD);
    iv_set_frac_si(&xval, 1, 400);
    mpfr_set(iv_end.hi, xval.hi, MPFR_RNDU);
    jet4_smooth_step_unit(&s4, &iv_end);
    iv_require_le_exact(&s4.c[4], "1e-100", "jet4 S^(4)([0, 1/400])/24 <= 1e-100");

    iv_set_frac_si(&xval, 399, 400);
    mpfr_set(iv_end.lo, xval.lo, MPFR_RNDD);
    mpfr_set_si(iv_end.hi, 1, MPFR_RNDU);
    jet4_smooth_step_unit(&s4, &iv_end);
    iv_require_ge_exact(&s4.c[0], "0.999999999999999999", "jet4 S([399/400, 1]) ~ 1");
    iv_require_le_exact(&s4.c[4], "1e-100", "jet4 S^(4)([399/400, 1])/24 <= 1e-100");

    jet4_clear(&x4); jet4_clear(&one4); jet4_clear(&u4); jet4_clear(&f4); jet4_clear(&s4);

    printf("TEST_MPFR_JET3_JET4=PASS (all 10 exact interval & endpoint jet3/jet4 tests certified!)\n");

    iv_clear(&iv_end);
    jet3_clear(&p2); jet3_clear(&p3); jet3_clear(&p6);
    jet3_clear(&xj); jet3_clear(&num); jet3_clear(&den); jet3_clear(&res);
    jet3_clear(&one); jet3_clear(&two); jet3_clear(&x2);
    iv_clear(&xval); iv_clear(&d0); iv_clear(&d1); iv_clear(&d2); iv_clear(&d3);
    return 0;
}
